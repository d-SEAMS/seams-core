//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
//-----------------------------------------------------------------------------------

#include <cutoff_frame.hpp>
#include <cutoff_rows.hpp>
#include <exact_predicate.hpp>
#include <neighbours.hpp>
#include <omp_tsan.hpp>
#include <region_errors.hpp>
#include <team_run.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

#include <linkcell.h>

namespace {

using seams::exact::CutoffTest;
using seams::exact::Lattice;
using seams::rows::Cloud;
using seams::rows::kMostCells;
using seams::rows::Outcome;

// The fewest atoms and the fewest cells that are worth a chunk of their own.
constexpr int kAtomGrain = 256;
constexpr int kCellGrain = 512;

// Stride of the slots beside each atom. A row holds at most kLongest ids; the
// last entry takes the stores of candidates that missed, so the walk does not
// branch on the distance test.
constexpr int kSlotRow = 48;
constexpr int kLongest = kSlotRow - 1;

// Numbers that stay unset when a buffer grows, so that the team and not the
// caller touches its pages first.
struct UninitD {
  double v;
  UninitD() noexcept {}
};

struct UninitI {
  int v;
  UninitI() noexcept {}
};

struct alignas(64) TeamSum {
  long long v = 0;
};

struct Scratch {
  // Places in the order of the input, then sorted by cell.
  std::vector<UninitD> px, py, pz;
  std::vector<UninitD> xs, ys, zs;
  std::vector<int> cellOf;
  std::vector<int> ids;
  std::vector<int> cellStart;
  std::vector<int> hist;
  std::vector<int> counts;
  // Neighbour ids of each packed slot, stride kSlotRow, and the slot of
  // each cloud index (-1 outside the subset).
  std::vector<UninitI> stash;
  std::vector<UninitI> slotCount;
  std::vector<UninitI> slotOf;
  std::vector<TeamSum> part;
};

Scratch &scratch() {
  // One buffer per calling thread. A trial pool outside OpenMP used to
  // share this scratch and tear the neighbour list.
  thread_local Scratch s;
  return s;
}

bool profileOn() {
  const char *e = std::getenv("SEAMS_NEIGH_PROFILE");
  return e != nullptr && e[0] != '\0' && e[0] != '0';
}

struct Phase {
  double bin = 0;
  double count = 0;
  double prefix = 0;
  double fill = 0;
  double rows = 0;
  int threads = 1;
  int n = 0;
  int pairs = 0;
};

Phase &phase() {
  thread_local Phase p;
  return p;
}

using Clock = std::chrono::steady_clock;

double msBetween(Clock::time_point from, Clock::time_point to) {
  return std::chrono::duration<double, std::milli>(to - from).count();
}

double msSince(Clock::time_point t0) { return msBetween(t0, Clock::now()); }

void publishProfile() {
  if (!profileOn()) {
    return;
  }
  const Phase &p = phase();
  std::fprintf(stderr,
               "neigh_profile n=%d threads=%d pairs=%d bin_ms=%.4f "
               "count_ms=%.4f prefix_ms=%.4f fill_ms=%.4f rows_ms=%.4f\n",
               p.n, p.threads, p.pairs, p.bin, p.count, p.prefix, p.fill,
               p.rows);
}

void sortRow(int *a, int n) {
  for (int i = 1; i < n; ++i) {
    const int v = a[i];
    int j = i;
    while (j > 0 && a[j - 1] > v) {
      a[j] = a[j - 1];
      --j;
    }
    a[j] = v;
  }
}

double norm2(const std::array<double, 3> &d) {
  return d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
}

double minImage2(double dx, double dy, double dz, const Lattice &h) {
  dx -= h.lx * std::floor(dx / h.lx + 0.5);
  dy -= h.ly * std::floor(dy / h.ly + 0.5);
  dz -= h.lz * std::floor(dz / h.lz + 0.5);
  return norm2({dx, dy, dz});
}

// The largest coordinate without its sign.
double sizeOf(const double (&r)[3]) {
  return std::max({std::fabs(r[0]), std::fabs(r[1]), std::fabs(r[2])});
}

// The vector with these multiples of the edges.
std::array<double, 3> alongEdges(const Lattice &h, double a, double b,
                                 double c) {
  return {h.lx * a + h.xy * b + h.xz * c, h.ly * b + h.yz * c, h.lz * c};
}

// Shares of the edges in [0, 1). NaN when the point is not finite, so that it
// is in no pair.
void sharesOf(const Lattice &h, const double (&r)[3], double (&share)[3]) {
  share[2] = r[2] / h.lz;
  share[1] = (r[1] - h.yz * share[2]) / h.ly;
  share[0] = (r[0] - h.xy * share[1] - h.xz * share[2]) / h.lx;
  for (double &s : share) {
    s -= std::floor(s);
    if (s >= 1.0) {
      s = 0.0;
    }
  }
}

// A stretch of slots, and the image of the box in which their atoms are meant.
struct Run {
  int begin;
  int end;
  double sx, sy, sz;
};

// The cell at place c along an edge of n cells, where c is at most one cell
// outside. image counts the box that it lies in.
int wrapCell(int c, int n, int &image) {
  image = c < 0 ? -1 : (c < n ? 0 : 1);
  return c - image * n;
}

// Cells next to each other along an edge, and the box that they lie in.
struct Stretch {
  int first;
  int cells;
  int image;
};

// The cell at place c along an edge of two cells or more, with the one below
// and the one above it: one stretch, or two at an end of the edge. With
// single they come one by one.
int stretchesAbout(int c, int n, bool single, Stretch (&out)[3]) {
  if (single) {
    for (int d = 0; d < 3; ++d) {
      out[d].first = wrapCell(c + d - 1, n, out[d].image);
      out[d].cells = 1;
    }
    return 3;
  }
  if (c == 0) {
    out[0] = {n - 1, 1, -1};
    out[1] = {0, 2, 0};
    return 2;
  }
  if (c + 1 == n) {
    out[0] = {n - 2, 2, 0};
    out[1] = {0, 1, 1};
    return 2;
  }
  out[0] = {c - 1, 3, 0};
  return 1;
}

// The cells of a walk, those along c next to each other, the atoms sorted into
// them, and the 27 images of the box in and about it.
struct Grid {
  int n[3];
  const int *start; // first slot of each cell, and the end of the last
  const int *ids;   // atom of each slot
  const double *x;  // its place
  const double *y;
  const double *z;
  double sx[27];
  double sy[27];
  double sz[27];

  static int imageAt(int ix, int iy, int iz) {
    return (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
  }

  void setImages(const Lattice &h) {
    for (int ix = -1; ix <= 1; ++ix) {
      for (int iy = -1; iy <= 1; ++iy) {
        for (int iz = -1; iz <= 1; ++iz) {
          const auto shift = alongEdges(h, ix, iy, iz);
          const int k = imageAt(ix, iy, iz);
          sx[k] = shift[0];
          sy[k] = shift[1];
          sz[k] = shift[2];
        }
      }
    }
  }

  Run run(int cell, int cells, int image) const {
    return {start[cell], start[cell + cells], sx[image], sy[image], sz[image]};
  }

  // The occupied cells in and about cell c. With `images` they are the 27 about
  // it in space, each with its image. Otherwise each cell comes once, for a
  // caller that takes the image of every pair itself.
  int about(int c, bool images, Run (&runs)[27]) const {
    const int at[3] = {c / (n[1] * n[2]), c / n[2] % n[1], c % n[2]};
    int low[3];
    int high[3];
    for (int d = 0; d < 3; ++d) {
      low[d] = images || n[d] > 2 ? -1 : 0;
      high[d] = images || n[d] > 1 ? 1 : 0;
    }
    int found = 0;
    for (int ox = low[0]; ox <= high[0]; ++ox) {
      int ix = 0;
      const int cx = wrapCell(at[0] + ox, n[0], ix);
      for (int oy = low[1]; oy <= high[1]; ++oy) {
        int iy = 0;
        const int cy = wrapCell(at[1] + oy, n[1], iy);
        for (int oz = low[2]; oz <= high[2]; ++oz) {
          int iz = 0;
          const int cz = wrapCell(at[2] + oz, n[2], iz);
          const Run r =
              run((cx * n[1] + cy) * n[2] + cz, 1, imageAt(ix, iy, iz));
          if (r.begin != r.end) {
            runs[found++] = r;
          }
        }
      }
    }
    return found;
  }
};

// Column range [k0, k1) of part tid of nt when the slots are split evenly.
void slotBalancedColumns(const Grid &grid, int tid, int nt, int &k0, int &k1) {
  const int nCols = grid.n[0] * grid.n[1];
  const auto firstSlot = [&](int column) {
    return grid.start[static_cast<std::size_t>(column) *
                      static_cast<std::size_t>(grid.n[2])];
  };
  const long long nSlots = firstSlot(nCols);
  const auto firstColumn = [&](int t) {
    if (t <= 0) {
      return 0;
    }
    if (t >= nt) {
      return nCols;
    }
    const long long want = nSlots * t / nt;
    int lo = 0;
    int hi = nCols;
    while (lo < hi) {
      const int mid = lo + (hi - lo) / 2;
      if (firstSlot(mid) < want) {
        lo = mid + 1;
      } else {
        hi = mid;
      }
    }
    return lo;
  };
  k0 = firstColumn(tid);
  k1 = firstColumn(tid + 1);
}

void raise(std::atomic<int> &most, int value) {
  int seen = most.load(std::memory_order_relaxed);
  while (value > seen &&
         !most.compare_exchange_weak(seen, value, std::memory_order_relaxed)) {
  }
}

// Rows of the slots in columns [k0, k1), for a grid with two cells or more
// along every edge. A pair whose two columns both lie in the range is tested
// once, from the lower column or the lower z cell, and lands in both rows. A
// pair that crosses the range edge is tested from each side, and each side
// writes only its own row. The two sides may round the separation differently;
// outside the band that cannot change the answer, and inside it CutoffTest
// settles both from the same stored points. The longest row of all ranges goes
// to longest. Unless the walk may be done `again` it ends at the first row that
// does not fit the slots, and in the other ranges after their column.
template <bool Half>
void pairedRows(const Grid &grid, const CutoffTest &test, int k0, int k1,
                bool branchy, bool again, int *slotCount, int *stash,
                std::atomic<int> &longest) {
  const int ncx = grid.n[0];
  const int ncy = grid.n[1];
  const int ncz = grid.n[2];
  const int *cellStart = grid.start;
  const int *ids = grid.ids;
  const double *xs = grid.x;
  const double *ys = grid.y;
  const double *zs = grid.z;
  const int s0 = cellStart[static_cast<std::size_t>(k0) * static_cast<std::size_t>(ncz)];
  const int s1 = cellStart[static_cast<std::size_t>(k1) * static_cast<std::size_t>(ncz)];
  for (int s = s0; s < s1; ++s) {
    slotCount[s] = 0;
  }
  constexpr int kLast = kLongest;
  // A column about another one: its lowest cell, and the image of the box in
  // which it lies there.
  struct Beside {
    int cell;
    int image;
  };
  for (int col = k0; col < k1; ++col) {
    const int cx = col / ncy;
    const int cy = col - cx * ncy;
    // The columns of the range that come after this one, and those outside the
    // range.
    Beside later[8];
    Beside outside[8];
    int nLater = 0;
    int nOutside = 0;
    for (int ox = -1; ox <= 1; ++ox) {
      int ix = 0;
      const int nx = wrapCell(cx + ox, ncx, ix);
      for (int oy = -1; oy <= 1; ++oy) {
        int iy = 0;
        const int ny = wrapCell(cy + oy, ncy, iy);
        const int other = nx * ncy + ny;
        const Beside next{other * ncz, Grid::imageAt(ix, iy, 0)};
        if (other < k0 || other >= k1) {
          outside[nOutside++] = next;
        } else if (other > col) {
          later[nLater++] = next;
        }
      }
    }
    for (int cz = 0; cz < ncz; ++cz) {
      const int c = col * ncz + cz;
      const int b = cellStart[c];
      const int e = cellStart[c + 1];
      if (b == e) {
        continue;
      }
      // The slots about the cell: first those whose pairs land in both rows.
      Run runs[27];
      int nRuns = 0;
      const auto add = [&](int cell, int cells, int image) {
        const Run r = grid.run(cell, cells, image);
        runs[nRuns] = r;
        nRuns += static_cast<int>(r.begin != r.end);
      };
      Stretch levels[3];
      const int nLevels = stretchesAbout(cz, ncz, branchy, levels);
      const auto addColumns = [&](const Beside *columns, int count) {
        for (int k = 0; k < count; ++k) {
          for (int t = 0; t < nLevels; ++t) {
            add(columns[k].cell + levels[t].first, levels[t].cells,
                columns[k].image + levels[t].image);
          }
        }
      };
      // Of its own column only the cell above. The one below it has taken the
      // pairs between the two.
      int iz = 0;
      const int above = wrapCell(cz + 1, ncz, iz);
      add(col * ncz + above, 1, Grid::imageAt(0, 0, iz));
      addColumns(later, nLater);
      const int nBoth = nRuns;
      addColumns(outside, nOutside);
      for (int i = b; i < e; ++i) {
        const int ii = ids[i];
        const double xi = xs[i];
        const double yi = ys[i];
        const double zi = zs[i];
        int *row = stash + static_cast<std::size_t>(i) * static_cast<std::size_t>(kSlotRow);
        int n = slotCount[i];
        for (int j = i + 1; j < e; ++j) {
          const double dx = xi - xs[j];
          const double dy = yi - ys[j];
          const double dz = zi - zs[j];
          const int jj = ids[j];
          const int hit = static_cast<int>(test(dx * dx + dy * dy + dz * dz, ii, jj));
          const int hitI = Half ? hit & static_cast<int>(jj > ii) : hit;
          const int hitJ = Half ? hit & static_cast<int>(ii > jj) : hit;
          int *rowJ = stash + static_cast<std::size_t>(j) * static_cast<std::size_t>(kSlotRow);
          const int m = slotCount[j];
          row[n < kLast ? n : kLast] = jj;
          rowJ[m < kLast ? m : kLast] = ii;
          n += hitI;
          slotCount[j] = m + hitJ;
        }
        for (int t = 0; t < nBoth; ++t) {
          const Run r = runs[t];
          // The point of i as seen from the box of the run.
          const double px = xi - r.sx;
          const double py = yi - r.sy;
          const double pz = zi - r.sz;
          for (int j = r.begin; j < r.end; ++j) {
            const double dx = px - xs[j];
            const double dy = py - ys[j];
            const double dz = pz - zs[j];
            const int jj = ids[j];
            const int hit = static_cast<int>(test(dx * dx + dy * dy + dz * dz, ii, jj));
            const int hitI = Half ? hit & static_cast<int>(jj > ii) : hit;
            const int hitJ = Half ? hit & static_cast<int>(ii > jj) : hit;
            int *rowJ = stash + static_cast<std::size_t>(j) * static_cast<std::size_t>(kSlotRow);
            const int m = slotCount[j];
            row[n < kLast ? n : kLast] = jj;
            rowJ[m < kLast ? m : kLast] = ii;
            n += hitI;
            slotCount[j] = m + hitJ;
          }
        }
        for (int t = nBoth; t < nRuns; ++t) {
          const Run r = runs[t];
          const double px = xi - r.sx;
          const double py = yi - r.sy;
          const double pz = zi - r.sz;
          for (int j = r.begin; j < r.end; ++j) {
            const double dx = px - xs[j];
            const double dy = py - ys[j];
            const double dz = pz - zs[j];
            const int jj = ids[j];
            int hit = static_cast<int>(test(dx * dx + dy * dy + dz * dz, ii, jj));
            if (Half) {
              hit &= static_cast<int>(jj > ii);
            }
            row[n < kLast ? n : kLast] = jj;
            n += hit;
          }
        }
        slotCount[i] = n;
        if (!again && n > kLongest) {
          raise(longest, n);
          return;
        }
      }
    }
    if (!again && longest.load(std::memory_order_relaxed) > kLongest) {
      return;
    }
  }
  // Read at the end, because the first cell of a column lies above its last
  // one: a row can grow after its own turn.
  int most = 0;
  for (int s = s0; s < s1; ++s) {
    most = slotCount[s] > most ? slotCount[s] : most;
  }
  raise(longest, most);
}

// Rows of the slots [from, to) of any grid, each from the cells about its own.
// inside(i, j, run) tells whether the atom of slot j is a neighbour of that of
// slot i. The sorted rows go to their places in cols, or without cols their
// lengths to slotCount.
template <typename Inside>
void cellRows(const Grid &grid, bool images, bool half, int from, int to,
              Inside &&inside, int *slotCount, const int *offsets, int *cols) {
  const int *ends = grid.start + 1;
  int cell = static_cast<int>(
      std::upper_bound(ends, ends + grid.n[0] * grid.n[1] * grid.n[2], from) -
      ends);
  for (int i = from; i < to; ++cell) {
    const int stop = std::min(to, ends[cell]);
    if (i >= stop) {
      continue;
    }
    Run runs[27];
    const int nRuns = grid.about(cell, images, runs);
    for (; i < stop; ++i) {
      const int ii = grid.ids[i];
      int *row = cols == nullptr ? nullptr : cols + offsets[ii];
      int n = 0;
      for (int t = 0; t < nRuns; ++t) {
        const Run r = runs[t];
        for (int j = r.begin; j < r.end; ++j) {
          if (j == i || (half && grid.ids[j] < ii) || !inside(i, j, r)) {
            continue;
          }
          if (row != nullptr) {
            row[n] = grid.ids[j];
          }
          ++n;
        }
      }
      if (row != nullptr) {
        std::sort(row, row + n);
      } else {
        slotCount[i] = n;
      }
    }
  }
}

} // namespace

double seams::rows::pairEstimate(const Cloud &yCloud, const gen::FracBox &box,
                                 double rcutoff, const std::vector<int> &mask,
                                 bool half) {
  const auto nop = static_cast<std::uint64_t>(std::max(yCloud.nop, 0));
  const auto listed = static_cast<double>(
      mask.empty() ? nop
                   : nop - static_cast<std::uint64_t>(
                               std::count(mask.begin(), mask.end(), 0)));
  const double all = (half ? 0.5 : 1.0) * listed * (listed - 1.0);
  if (all <= std::numeric_limits<int>::max()) {
    return all;
  }
  // Cells wider than the cutoff by more than the rounding of a share. Both
  // atoms of a pair lie in one of them or in two that touch. Between cells of p
  // and q atoms there are p q pairs, at most half of p^2 + q^2, so the pairs
  // within each cell, times the number of cells about it, bound them all.
  const double width[3] = {box.wx, box.wy, box.wz};
  double n[3];
  double about = 1.0;
  for (int d = 0; d < 3; ++d) {
    const double fit = width[d] / (rcutoff * (1.0 + 0x1p-10));
    n[d] = fit > 1.0 ? std::floor(std::min(fit, 0x1p20)) : 1.0;
    about *= std::min(n[d], 3.0);
  }
  // The cells of atoms picked by a congruential generator. Programs write
  // neighbours one after the other, so atoms at equal steps through the cloud
  // would seldom share a cell.
  const Lattice h = seams::exact::latticeOf(box);
  std::vector<std::pair<std::uint64_t, std::uint64_t>> sample;
  std::uint64_t state = 0;
  for (std::uint64_t k = 0; k < nop / 500; ++k) {
    state = state * 0x5851f42d4c957f2dU + 0x14057b7ef767814fU;
    const std::uint64_t i = ((state >> 32) * nop) >> 32;
    if (!mask.empty() && mask[i] == 0) {
      continue;
    }
    const auto &point = yCloud.pts[i];
    double r[3] = {point.x, point.y, point.z};
    if (seams::exact::farOut(sizeOf(r), h)) {
      seams::exact::bringNear(h, r);
    }
    double share[3];
    sharesOf(h, r, share);
    std::uint64_t cell = 0;
    for (int d = 0; d < 3; ++d) {
      // A point that is not finite is in no pair, so any cell will do.
      const double place = std::min(share[d] * n[d], n[d] - 1.0);
      cell = cell * static_cast<std::uint64_t>(n[d]) +
             (place > 0.0 ? static_cast<std::uint64_t>(place) : 0);
    }
    sample.emplace_back(cell, i);
  }
  std::sort(sample.begin(), sample.end());
  sample.erase(std::unique(sample.begin(), sample.end()), sample.end());
  if (sample.size() < 2) {
    return all;
  }
  double together = 0.0;
  for (auto first = sample.begin(); first != sample.end();) {
    const auto next = std::find_if(
        first, sample.end(),
        [cell = first->first](const auto &atom) { return atom.first != cell; });
    const auto count = static_cast<double>(next - first);
    together += count * (count - 1.0);
    first = next;
  }
  const auto seen = static_cast<double>(sample.size());
  return all * std::min(1.0, about * together / (seen * (seen - 1.0)));
}

Outcome seams::rows::walked(const Cloud &yCloud, const std::vector<int> *subset,
                            double rcutoff, std::vector<int> &offsets,
                            std::vector<int> &cols, bool half, bool branchy,
                            bool again, int most) {
  const int nop = yCloud.nop;
  const gen::FracBox box = gen::makeFracBox(yCloud);
  if (!usable(yCloud, box, rcutoff)) {
    return Outcome::Refused;
  }
  // The rows go by atom: neither the order of the names nor a name that comes
  // twice makes a difference.
  std::vector<int> named;
  if (subset != nullptr) {
    if (std::adjacent_find(subset->begin(), subset->end(),
                           std::greater_equal<int>()) != subset->end()) {
      named = *subset;
      std::sort(named.begin(), named.end());
      named.erase(std::unique(named.begin(), named.end()), named.end());
      subset = &named;
    }
    if (!subset->empty() && (subset->front() < 0 || subset->back() >= nop)) {
      return Outcome::Refused;
    }
  }
  const int listed = subset == nullptr ? nop : static_cast<int>(subset->size());
  if (listed == 0) {
    offsets.assign(static_cast<std::size_t>(nop) + 1, 0);
    cols.clear();
    return Outcome::Listed;
  }
  // No walk is needed to tell that there are too many pairs when the cutoff
  // takes them all.
  const std::int64_t pairs =
      std::int64_t{listed} * (listed - 1) / (half ? 2 : 1);
  if (pairs > most && takesAll(box, rcutoff)) {
    return Outcome::Refused;
  }

  const seams::CallerOnly alone(seams::solo::cutoffWalk({yCloud, {}, listed}));
#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  const int maxThreads = std::max(1, omp_get_max_threads());
  const bool nested = omp_in_parallel();
#else
  const int maxThreads = 1;
  const bool nested = false;
#endif
  // An unsized Rayon pool keeps a worker on every cpu. Size it to this
  // OpenMP width before the stencil so those workers are not a second team.
  // Inside a live team the pool stays at one: the team already owns the cpus.
  lc_set_threads(nested ? 1 : seams::poolWidth(maxThreads));

  const Lattice h = seams::exact::latticeOf(box);
  const bool tilted = h.tilted();
  const auto atomAt = [&](int k) {
    return subset == nullptr ? k : (*subset)[static_cast<std::size_t>(k)];
  };
  // Points far outside a tilted cell are replaced by images near zero.
  // CutoffTest still settles a pair from the stored points.
  bool distant = false;
  const auto pointOf = [&](int id, double (&r)[3]) {
    const auto &p = yCloud.pts[static_cast<std::size_t>(id)];
    r[0] = p.x;
    r[1] = p.y;
    r[2] = p.z;
    if (distant) {
      seams::exact::bringNear(h, r);
    }
  };
  const auto largest = [&] {
    std::vector<double> peaks(static_cast<std::size_t>(seams::team::width()));
    const auto scan = [&](std::size_t from, std::size_t to, int worker) {
      double found = 0.0;
      for (std::size_t k = from; k < to; ++k) {
        double r[3];
        pointOf(atomAt(static_cast<int>(k)), r);
        const double size = sizeOf(r);
        if (std::isfinite(size)) {
          found = std::max(found, size);
        }
      }
      double &mine = peaks[static_cast<std::size_t>(worker)];
      mine = std::max(mine, found);
    };
    seams::team::forRange(static_cast<std::size_t>(listed), 8192, scan);
    return *std::max_element(peaks.begin(), peaks.end());
  };
  // At right angles the points are folded into the box below, so its edges
  // bound every working coordinate however far out the stored one lies.
  double peak = tilted ? largest() : 0.0;
  if (tilted && seams::exact::farOut(peak, h)) {
    distant = true;
    peak = largest();
  }
  const CutoffTest test(rcutoff, h, peak + h.longest(), yCloud.pts.data());
  // A long edge makes the low bits of a share meaningless. The stored points
  // then settle every pair.
  const bool certain = !tilted || gen::plainWrapCertifies(box, peak);

  Grid grid{};
  const double width[3] = {box.wx, box.wy, box.wz};
  for (int d = 0; d < 3; ++d) {
    grid.n[d] = width[d] > 0.0 ? test.cellsAlong(width[d], kMostCells) : 1;
  }
  while (std::int64_t{grid.n[0]} * grid.n[1] * grid.n[2] > kMostCells) {
    --*std::max_element(grid.n, grid.n + 3);
  }
  // Two cells along an edge are enough for the images of the cells to be those
  // of the pairs: two images of a pair lie at least two cell widths apart, so
  // at most one of them reaches the cutoff or its band and the pair is listed
  // once. One cell would list several images of the same atom.
  const bool paired = certain && *std::min_element(grid.n, grid.n + 3) >= 2;
  if (!paired && !again) {
    return Outcome::Unfinished;
  }
  grid.setImages(h);

  Scratch local;
  Scratch &sc = nested ? local : scratch();
  const auto grow = [](auto &v, std::size_t n) {
    if (v.size() < n) {
      v.resize(n);
    }
  };
  // The scatter keeps the atoms of a cell in ascending input order for
  // any split of the input into contiguous chunks, so the chunk counts
  // follow the team (seams::team::parts) without changing the list. Each
  // bin chunk has its own histogram row.
  const auto parts = [](long long items, long long grain, long long limit) {
    return static_cast<int>(std::clamp<long long>(items / grain, 1, limit));
  };
  const int nCells = grid.n[0] * grid.n[1] * grid.n[2];
  const int workers = seams::team::width();
  const int spread = seams::team::parts(workers);
  const int binChunks = parts(listed, kAtomGrain, spread);
  const int cellRanges = parts(nCells, kCellGrain, spread);
  const int rowRanges = parts(nop, kAtomGrain, spread);
  // A pair across the edge of a part is tested from both sides.
  const int walkParts =
      std::clamp(spread, 1, paired ? grid.n[0] * grid.n[1] : listed);
  const auto nPacked = static_cast<std::size_t>(listed);
  for (auto *v : {&sc.px, &sc.py, &sc.pz, &sc.xs, &sc.ys, &sc.zs}) {
    grow(*v, nPacked);
  }
  grow(sc.cellOf, nPacked);
  grow(sc.ids, nPacked);
  grow(sc.slotCount, nPacked);
  if (paired) {
    grow(sc.stash, nPacked * static_cast<std::size_t>(kSlotRow));
  }
  grow(sc.slotOf, static_cast<std::size_t>(nop));
  grow(sc.counts, static_cast<std::size_t>(nop));
  grow(sc.part, static_cast<std::size_t>(std::max(cellRanges, rowRanges)));
  // Every entry of cellStart and of each chunk's histogram row is written
  // inside the team, so neither is cleared here.
  grow(sc.cellStart, static_cast<std::size_t>(nCells) + 1);
  grow(sc.hist, static_cast<std::size_t>(binChunks) * static_cast<std::size_t>(nCells));
  offsets.resize(static_cast<std::size_t>(nop) + 1);
  grid.start = sc.cellStart.data();
  grid.ids = sc.ids.data();
  grid.x = &sc.xs[0].v;
  grid.y = &sc.ys[0].v;
  grid.z = &sc.zs[0].v;
  int *stash = paired ? &sc.stash[0].v : nullptr;
  int *slotCount = &sc.slotCount[0].v;
  const auto span = [](int items, int chunk, int count, int &lo, int &hi) {
    lo = static_cast<int>(static_cast<long long>(items) * chunk / count);
    hi = static_cast<int>(static_cast<long long>(items) * (chunk + 1) / count);
  };

  const double edge[3] = {h.lx, h.ly, h.lz};
  const double perEdge[3] = {1.0 / h.lx, 1.0 / h.ly, 1.0 / h.lz};
  // Where an atom lies in the box: its shares of the edges, and what the walk
  // works on, its place, or in a tilted cell whose images are taken pair by
  // pair the shares themselves. The box origin does not change who is a
  // neighbour, so it is left out rather than rounded in.
  const auto locateUpright = [&](int id, double (&at)[3], double (&share)[3]) {
    const auto &p = yCloud.pts[static_cast<std::size_t>(id)];
    const double r[3] = {p.x, p.y, p.z};
    for (int d = 0; d < 3; ++d) {
      at[d] = seams::exact::fold(r[d], edge[d]);
      share[d] = at[d] * perEdge[d];
    }
  };
  const auto locateTilted = [&](int id, double (&at)[3], double (&share)[3]) {
    double r[3];
    pointOf(id, r);
    sharesOf(h, r, share);
    const std::array<double, 3> place =
        paired ? alongEdges(h, share[0], share[1], share[2])
               : std::array<double, 3>{share[0], share[1], share[2]};
    for (std::size_t d = 0; d < 3; ++d) {
      at[d] = place[d];
    }
  };
  // The walk that takes any grid, over some of the slots. It counts the rows,
  // or writes them where `out` is given.
  const auto walkCells = [&](int from, int to, int *out) {
    const auto rowsWith = [&](auto &&inside) {
      cellRows(grid, paired, half, from, to, inside, slotCount, offsets.data(),
               out);
    };
    const double *x = grid.x;
    const double *y = grid.y;
    const double *z = grid.z;
    const int *ids = grid.ids;
    if (paired) {
      rowsWith([&](int i, int j, const Run &r) {
        const double dx = x[i] - x[j] - r.sx;
        const double dy = y[i] - y[j] - r.sy;
        const double dz = z[i] - z[j] - r.sz;
        return test.hit(dx * dx + dy * dy + dz * dz, ids, ids[i], j);
      });
    } else if (!certain) {
      rowsWith([&](int i, int j, const Run &) {
        return test.stored(ids[i], ids[j]);
      });
    } else if (!tilted) {
      rowsWith([&](int i, int j, const Run &) {
        return test(minImage2(x[i] - x[j], y[i] - y[j], z[i] - z[j], h), ids[i],
                    ids[j]);
      });
    } else {
      rowsWith([&](int i, int j, const Run &) {
        const double a = x[i] - x[j];
        const double b = y[i] - y[j];
        const double c = z[i] - z[j];
        const auto wrapped =
            alongEdges(h, a - std::floor(a + 0.5), b - std::floor(b + 0.5),
                       c - std::floor(c + 0.5));
        // Past half the smallest width of the cell another image can be nearer
        // than the wrapped one. The reducer starts from the separation of the
        // two points, not from the wrapped vector.
        return test.nearest(norm2(wrapped), ids[i], ids[j], [&] {
          return norm2(gen::refineEuclidean(h.lx, h.ly, h.lz, h.xy, h.xz, h.yz,
                                            alongEdges(h, a, b, c), wrapped));
        });
      });
    }
  };

  std::atomic<int> longest{0};
  const auto overlong = [&] {
    return longest.load(std::memory_order_relaxed) > kLongest;
  };
  int nnz = 0;
  bool tooMany = false;
  const auto tBin = Clock::now();
  auto tCount = tBin;
  auto tPrefix = tBin;
  auto tFill = tBin;
  enum Stage { Count, Sum, Scan, Scatter, Pairs, Degree, Total, Fill };
  const auto times = [](int count) { return static_cast<std::size_t>(count); };
  seams::team::run(
      {times(binChunks), times(cellRanges), times(cellRanges), times(binChunks),
       times(walkParts), times(rowRanges), 1, times(rowRanges)},
      [&](std::size_t stage, std::size_t chunk, int) {
        const int c = static_cast<int>(chunk);
        int lo = 0;
        int hi = 0;
        switch (static_cast<Stage>(stage)) {
        case Count: {
          int *hist = sc.hist.data() + static_cast<std::size_t>(c) *
                                           static_cast<std::size_t>(nCells);
          std::fill(hist, hist + nCells, 0);
          if (subset != nullptr) {
            span(nop, c, binChunks, lo, hi);
            for (int i = lo; i < hi; ++i) {
              sc.slotOf[static_cast<std::size_t>(i)].v = -1;
            }
          }
          span(listed, c, binChunks, lo, hi);
          const auto bin = [&](const auto &locate) {
            for (int k = lo; k < hi; ++k) {
              double at[3];
              double share[3];
              locate(atomAt(k), at, share);
              int cell[3];
              for (int d = 0; d < 3; ++d) {
                // The far boundary stays in the last cell, and NaN goes to the
                // first.
                const double place =
                    std::min(share[d] * static_cast<double>(grid.n[d]),
                             static_cast<double>(grid.n[d] - 1));
                cell[d] = place > 0.0 ? static_cast<int>(place) : 0;
              }
              const int cid =
                  (cell[0] * grid.n[1] + cell[1]) * grid.n[2] + cell[2];
              sc.cellOf[static_cast<std::size_t>(k)] = cid;
              sc.px[static_cast<std::size_t>(k)].v = at[0];
              sc.py[static_cast<std::size_t>(k)].v = at[1];
              sc.pz[static_cast<std::size_t>(k)].v = at[2];
              ++hist[cid];
            }
          };
          if (tilted) {
            bin(locateTilted);
          } else {
            bin(locateUpright);
          }
          break;
        }
        case Sum: {
          span(nCells, c, cellRanges, lo, hi);
          long long sum = 0;
          for (int b = 0; b < binChunks; ++b) {
            const int *hist =
                sc.hist.data() +
                static_cast<std::size_t>(b) * static_cast<std::size_t>(nCells);
            for (int cell = lo; cell < hi; ++cell) {
              sum += hist[cell];
            }
          }
          sc.part[chunk].v = sum;
          break;
        }
        case Scan: {
          // Afterwards hist[b * nCells + cell] is the first slot of chunk b's
          // atoms in that cell.
          span(nCells, c, cellRanges, lo, hi);
          int acc = 0;
          for (int r = 0; r < c; ++r) {
            acc += static_cast<int>(sc.part[static_cast<std::size_t>(r)].v);
          }
          for (int cell = lo; cell < hi; ++cell) {
            sc.cellStart[static_cast<std::size_t>(cell)] = acc;
            for (int b = 0; b < binChunks; ++b) {
              int &first = sc.hist[static_cast<std::size_t>(b) *
                                       static_cast<std::size_t>(nCells) +
                                   static_cast<std::size_t>(cell)];
              const int take = first;
              first = acc;
              acc += take;
            }
          }
          if (c == cellRanges - 1) {
            sc.cellStart[static_cast<std::size_t>(nCells)] = acc;
          }
          break;
        }
        case Scatter: {
          int *hist = sc.hist.data() + static_cast<std::size_t>(c) *
                                           static_cast<std::size_t>(nCells);
          span(listed, c, binChunks, lo, hi);
          for (int k = lo; k < hi; ++k) {
            const int slot = hist[sc.cellOf[static_cast<std::size_t>(k)]]++;
            const int id = atomAt(k);
            sc.ids[static_cast<std::size_t>(slot)] = id;
            sc.slotOf[static_cast<std::size_t>(id)].v = slot;
            sc.xs[static_cast<std::size_t>(slot)].v =
                sc.px[static_cast<std::size_t>(k)].v;
            sc.ys[static_cast<std::size_t>(slot)].v =
                sc.py[static_cast<std::size_t>(k)].v;
            sc.zs[static_cast<std::size_t>(slot)].v =
                sc.pz[static_cast<std::size_t>(k)].v;
          }
          break;
        }
        case Pairs: {
          if (c == 0) {
            tCount = Clock::now();
          }
          if (!paired) {
            span(listed, c, walkParts, lo, hi);
            walkCells(lo, hi, nullptr);
            break;
          }
          // Each part takes the cell columns of an even share of the slots
          // and writes only those rows.
          slotBalancedColumns(grid, c, walkParts, lo, hi);
          if (half) {
            pairedRows<true>(grid, test, lo, hi, branchy, again, slotCount,
                             stash, longest);
          } else {
            pairedRows<false>(grid, test, lo, hi, branchy, again, slotCount,
                              stash, longest);
          }
          break;
        }
        case Degree: {
          if (!again && overlong()) {
            break;
          }
          span(nop, c, rowRanges, lo, hi);
          long long sum = 0;
          for (int i = lo; i < hi; ++i) {
            const int s = sc.slotOf[static_cast<std::size_t>(i)].v;
            const int deg = s < 0 ? 0 : slotCount[s];
            sc.counts[static_cast<std::size_t>(i)] = deg;
            sum += deg;
          }
          sc.part[chunk].v = sum;
          break;
        }
        case Total: {
          if (!again && overlong()) {
            break;
          }
          tPrefix = Clock::now();
          long long total = 0;
          for (int r = 0; r < rowRanges; ++r) {
            total += sc.part[static_cast<std::size_t>(r)].v;
          }
          tooMany = total > most;
          nnz = tooMany ? 0 : static_cast<int>(total);
          offsets[static_cast<std::size_t>(nop)] = nnz;
          cols.resize(static_cast<std::size_t>(nnz));
          tFill = Clock::now();
          break;
        }
        case Fill: {
          if (tooMany || (!again && overlong())) {
            break;
          }
          // Rows that are not in the slots are filled by a second walk.
          const bool inSlots = paired && !overlong();
          span(nop, c, rowRanges, lo, hi);
          long long run = 0;
          for (int r = 0; r < c; ++r) {
            run += sc.part[static_cast<std::size_t>(r)].v;
          }
          int *out = cols.data();
          for (int i = lo; i < hi; ++i) {
            offsets[static_cast<std::size_t>(i)] = static_cast<int>(run);
            const int deg = sc.counts[static_cast<std::size_t>(i)];
            if (inSlots && deg > 0) {
              const int *src =
                  stash + static_cast<std::size_t>(
                              sc.slotOf[static_cast<std::size_t>(i)].v) *
                              static_cast<std::size_t>(kSlotRow);
              int *dst = out + run;
              for (int k = 0; k < deg; ++k) {
                dst[k] = src[k];
              }
              sortRow(dst, deg);
            }
            run += deg;
          }
          break;
        }
        }
      });
  if (!again && overlong()) {
    return Outcome::Unfinished;
  }
  if (tooMany) {
    return Outcome::Refused;
  }
  if (nnz > 0 && (!paired || overlong())) {
    const int rewalkParts = std::clamp(spread, 1, listed);
    seams::team::run(
        {times(rewalkParts)}, [&](std::size_t, std::size_t chunk, int) {
          int lo = 0;
          int hi = 0;
          span(listed, static_cast<int>(chunk), rewalkParts, lo, hi);
          walkCells(lo, hi, cols.data());
        });
  }
  Phase &spent = phase();
  spent.bin = msBetween(tBin, tCount);
  spent.count = msBetween(tCount, tPrefix);
  spent.prefix = msBetween(tPrefix, tFill);
  spent.fill = msSince(tFill);
  spent.threads = workers;
  spent.n = listed;
  spent.pairs = nnz;
  publishProfile();
  return Outcome::Listed;
}

namespace nneigh {

bool orthoFullCsr(const Cloud &yCloud, const std::vector<int> *subset,
                  double rcutoff, std::vector<int> &offsets,
                  std::vector<int> &cols, bool half,
                  std::vector<std::vector<int>> * /*directRows*/,
                  const int * /*indexToID*/, bool * /*wroteRows*/,
                  bool branchy) {
  const auto walk = [&](bool again) {
    return seams::rows::walked(yCloud, subset, rcutoff, offsets, cols, half,
                               branchy, again);
  };
  // The quicker search goes first. The walk has the last word, because linkcell
  // refuses some frames that have a list.
  Outcome found = Outcome::Unfinished;
  if (!branchy) {
    const seams::solo::Atoms atoms{
        yCloud,
        {},
        subset == nullptr ? yCloud.nop : static_cast<int>(subset->size())};
    if (seams::solo::walkFirst(atoms, rcutoff, seams::team::width())) {
      found = walk(false);
    }
    if (found == Outcome::Unfinished) {
      const seams::CallerOnly alone(seams::solo::cutoffList(atoms, rcutoff));
      found =
          seams::rows::searched(yCloud, subset, rcutoff, offsets, cols, half);
    }
  }
  if (found == Outcome::Unfinished) {
    found = walk(true);
  }
  return found == Outcome::Listed;
}

std::vector<std::vector<int>> idRowsFromCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> &indexToID, const std::vector<int> &offsets,
    const std::vector<int> &cols) {
  const auto t0 = Clock::now();
  const int nop = yCloud.nop;
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(std::max(nop, 0)));
  auto fillRow = [&](int i) {
    if (static_cast<int>(indexToID.size()) <= i ||
        indexToID[static_cast<std::size_t>(i)] == -1) {
      return;
    }
    const int a = offsets[static_cast<std::size_t>(i)];
    const int b = offsets[static_cast<std::size_t>(i) + 1];
    auto &row = rows[static_cast<std::size_t>(i)];
    row.reserve(static_cast<std::size_t>(1 + b - a));
    row.push_back(indexToID[static_cast<std::size_t>(i)]);
    for (int k = a; k < b; ++k) {
      const int j = cols[static_cast<std::size_t>(k)];
      if (j >= 0 && j < static_cast<int>(indexToID.size()) &&
          indexToID[static_cast<std::size_t>(j)] != -1) {
        row.push_back(indexToID[static_cast<std::size_t>(j)]);
      }
    }
  };
  seams::RegionErrors errors;
#if defined(SEAMS_TSAN_JOIN)
  {
    // The caller destroys offsets and cols when this function returns.
    // The OpenMP join already orders that; ThreadSanitizer needs the
    // same edge in instrumented code.
    seams::tsan::Slot rowSlot;
#pragma omp parallel if (nop >= 256 && !omp_in_parallel())
    {
#pragma omp for schedule(static)
      for (int i = 0; i < nop; ++i) {
        errors.run([&] { fillRow(i); });
      }
      seams::tsan::arrive_and_wait(rowSlot, omp_get_num_threads());
    }
  }
#else
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nop >= 256 && !omp_in_parallel())
#endif
  for (int i = 0; i < nop; ++i) {
    errors.run([&] { fillRow(i); });
  }
#endif
  errors.rethrow();
  phase().rows = msSince(t0);
  if (profileOn()) {
    publishProfile();
  }
  return rows;
}

nneigh::CutoffSkin::CutoffSkin(double cutoff, double skin)
    : cutoff_(cutoff), skin_(skin > 0.0 ? skin : 0.0) {}

bool nneigh::CutoffSkin::moved(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) const {
  // Atoms outside the subset count as well. update() compares subsets.
  return !seams::exact::skinCovers({x0_, y0_, z0_, cell0_}, yCloud, cutoff_, skin_,
                                   [](const auto &) { return true; });
}

void nneigh::CutoffSkin::filter(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  const int nop = yCloud.nop;
  const gen::FracBox frame = gen::makeFracBox(yCloud);
  const CutoffTest test(cutoff_, seams::exact::latticeOf(frame),
                        seams::exact::spanOf(yCloud, frame), yCloud.pts.data());
  // A row keeps its partners at the start of its own candidates' stretch of
  // cols_. The gaps are closed afterwards.
  offsets_.assign(static_cast<std::size_t>(nop) + 1, 0);
  cols_.resize(wideCols_.size());
  [[maybe_unused]] const bool team = !seams::solo::candidates(wideCols_.size());
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (team)
#endif
  for (int i = 0; i < nop; ++i) {
    errors.run([&] {
      const int from = wideOff_[static_cast<std::size_t>(i)];
      const int to = wideOff_[static_cast<std::size_t>(i) + 1];
      int at = from;
      for (int k = from; k < to; ++k) {
        const int j = wideCols_[static_cast<std::size_t>(k)];
        if (seams::exact::pairInside(test, frame, yCloud, i, j)) {
          cols_[static_cast<std::size_t>(at++)] = j;
        }
      }
      offsets_[static_cast<std::size_t>(i) + 1] = at - from;
    });
  }
  errors.rethrow();
  int at = 0;
  for (int i = 0; i < nop; ++i) {
    const int from = wideOff_[static_cast<std::size_t>(i)];
    const int kept = offsets_[static_cast<std::size_t>(i) + 1];
    if (from != at) {
      std::copy_n(cols_.begin() + from, kept, cols_.begin() + at);
    }
    at += kept;
    offsets_[static_cast<std::size_t>(i) + 1] = at;
  }
  cols_.resize(static_cast<std::size_t>(at));
}

bool nneigh::CutoffSkin::update(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> *subset, bool half) {
  const bool sameRows = half_ == half && every_ == (subset == nullptr) &&
                        (subset == nullptr || subset_ == *subset);
  reused_ = have_ && sameRows && !moved(yCloud);
  // A build or a filter that fails leaves the list empty.
  struct Emptied {
    CutoffSkin &skin;
    bool filled = false;
    ~Emptied() {
      if (!filled) {
        skin.offsets_.clear();
        skin.cols_.clear();
      }
    }
  } emptied{*this};
  if (!reused_) {
    // Nor does a build that fails leave candidates to use again.
    have_ = false;
    if (!(cutoff_ > 0.0)) {
      return false;
    }
    if (!orthoFullCsr(yCloud, subset, cutoff_ + skin_, wideOff_, wideCols_, half)) {
      // The shell out to the skin can hold more pairs than an offset counts
      // when the cutoff does not. The list is then built without candidates,
      // so the next frame builds it again.
      emptied.filled =
          skin_ > 0.0 && orthoFullCsr(yCloud, subset, cutoff_, offsets_, cols_, half);
      return emptied.filled;
    }
    x0_.resize(static_cast<std::size_t>(yCloud.nop));
    y0_.resize(static_cast<std::size_t>(yCloud.nop));
    z0_.resize(static_cast<std::size_t>(yCloud.nop));
    for (int i = 0; i < yCloud.nop; ++i) {
      x0_[static_cast<std::size_t>(i)] = yCloud.pts[static_cast<std::size_t>(i)].x;
      y0_[static_cast<std::size_t>(i)] = yCloud.pts[static_cast<std::size_t>(i)].y;
      z0_[static_cast<std::size_t>(i)] = yCloud.pts[static_cast<std::size_t>(i)].z;
    }
    cell0_ = gen::makeFracBox(yCloud);
    half_ = half;
    every_ = subset == nullptr;
    subset_ = every_ ? std::vector<int>{} : *subset;
    have_ = true;
  }
  filter(yCloud);
  emptied.filled = true;
  return true;
}

} // namespace nneigh
