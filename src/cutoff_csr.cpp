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

#include <cpu_features.hpp>
#include <index_range.hpp>
#include <neighbours.hpp>
#include <omp_tsan.hpp>
#include <region_errors.hpp>
#include <team_run.hpp>
#include <thread_team.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <vector>

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define SEAMS_CUTOFF_X86 1
#endif

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

#include <linkcell.h>

namespace {

constexpr int kMaxCells = 262144;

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

int teamRank() {
#ifdef SEAMS_HAS_OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

int teamSize() {
#ifdef SEAMS_HAS_OPENMP
  return omp_get_num_threads();
#else
  return 1;
#endif
}

double minImage2(double dx, double dy, double dz, double lx, double ly,
                 double lz) {
  dx -= lx * std::floor(dx / lx + 0.5);
  dy -= ly * std::floor(dy / ly + 0.5);
  dz -= lz * std::floor(dz / lz + 0.5);
  return dx * dx + dy * dy + dz * dz;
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

struct Scratch {
  std::vector<UninitD> px, py, pz;
  std::vector<UninitD> xs, ys, zs;
  std::vector<int> cellOf;
  std::vector<int> ids;
  std::vector<int> cellStart;
  std::vector<int> hist;
  std::vector<int> counts;
  std::vector<int> cursor;
  // Neighbour ids of each packed slot, stride kSlotRow, and the slot of
  // each cloud index (-1 outside the subset). Left uninitialised so the
  // team, not the caller, first touches the pages it writes.
  std::vector<UninitI> stash;
  std::vector<UninitI> slotCount;
  std::vector<UninitI> slotOf;
  std::vector<TeamSum> part;
  // Neighbour ids captured during the tilted count walk, stride
  // kStashCap. The fill then copies this instead of walking the cells again.
  std::vector<int> tiltStash;
  int overflowed = 0;
};

// Slots kept beside each molecule during the half-stencil walk. Ice at
// the 3.5 A cutoff has four neighbours, and a stride of 48 ints touched
// three cache lines per molecule to store those four. Eight slots keep a
// molecular shell on this path. A longer shell sets the overflow flag and
// the caller recounts with the full stencil, which writes the same CSR.
constexpr int kStashCap = 8;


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

double msSince(Clock::time_point t0) {
  return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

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

// Both ratios are clamped before the cast: an edge many orders of magnitude
// longer or shorter than the cutoff would not fit an int. Past kMaxCells
// the count is cut back anyway, and a reach of ncell already visits every
// cell once.
int chooseCount(double length, double cutoff) {
  const double n = std::min(std::floor(length / cutoff), static_cast<double>(kMaxCells));
  return n < 1.0 ? 1 : static_cast<int>(n);
}

int reachOf(double length, int ncell, double cutoff) {
  const double width = length / static_cast<double>(ncell);
  const double r =
      std::min(std::ceil(cutoff / width - 1e-12), static_cast<double>(ncell));
  return r < 1.0 ? 1 : static_cast<int>(r);
}

// shx/shy/shz hold the cartesian image of fractional shift (ix,iy,iz),
// indexed by (ix+1)*9 + (iy+1)*3 + (iz+1), ix,iy,iz in {-1,0,1}.
void fillOrthoShift(double lx, double ly, double lz, double *shx, double *shy,
                   double *shz) {
  for (int ix = -1; ix <= 1; ++ix) {
    for (int iy = -1; iy <= 1; ++iy) {
      for (int iz = -1; iz <= 1; ++iz) {
        const int k = (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
        shx[k] = lx * static_cast<double>(ix);
        shy[k] = ly * static_cast<double>(iy);
        shz[k] = lz * static_cast<double>(iz);
      }
    }
  }
}

template <bool Write, bool Half>
void passFast(const double *xs, const double *ys, const double *zs,
              const int *ids, const int *cellStart, int ncx, int ncy, int ncz,
              const double *shx, const double *shy, const double *shz, double rc2,
              int *counts, int *offsets, int *cols, bool branchy = false) {
  const int nCells = ncx * ncy * ncz;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nCells >= 64)
#endif
  for (int c = 0; c < nCells; ++c) {
    const int b = cellStart[c];
    const int e = cellStart[c + 1];
    if (b == e) {
      continue;
    }
    const int cz = c % ncz;
    const int cy = (c / ncz) % ncy;
    const int cx = c / (ncy * ncz);
    // Interior cells have a zero image shift. The wrap tests stay on the
    // boundary, which is the same shortcut as the orthorhombic stash.
    if (!branchy && cx > 0 && cx + 1 < ncx && cy > 0 && cy + 1 < ncy && cz > 0 &&
        cz + 1 < ncz) {
      int begin[27];
      int endn[27];
      int nn = 0;
      begin[nn] = b;
      endn[nn] = e;
      ++nn;
      for (int ox = -1; ox <= 1; ++ox) {
        for (int oy = -1; oy <= 1; ++oy) {
          for (int oz = -1; oz <= 1; ++oz) {
            if (ox == 0 && oy == 0 && oz == 0) {
              continue;
            }
            const int ncid = ((cx + ox) * ncy + (cy + oy)) * ncz + (cz + oz);
            const int jb = cellStart[ncid];
            const int je = cellStart[ncid + 1];
            if (jb == je) {
              continue;
            }
            begin[nn] = jb;
            endn[nn] = je;
            ++nn;
          }
        }
      }
      for (int i = b; i < e; ++i) {
        const int ii = ids[i];
        const double xi = xs[i];
        const double yi = ys[i];
        const double zi = zs[i];
        const int base = Write ? offsets[ii] : 0;
        int n = 0;
        for (int t = 0; t < nn; ++t) {
          for (int j = begin[t]; j < endn[t]; ++j) {
            if (j == i || (Half && ids[j] < ii)) {
              continue;
            }
            const double dx = xi - xs[j];
            const double dy = yi - ys[j];
            const double dz = zi - zs[j];
            if (dx * dx + dy * dy + dz * dz < rc2) {
              if (Write) {
                cols[base + n] = ids[j];
              }
              ++n;
            }
          }
        }
        if (Write) {
          sortRow(cols + base, n);
        } else {
          counts[ii] = n;
        }
      }
      continue;
    }
    struct Nbr {
      int begin;
      int end;
      double sx, sy, sz;
    };
    Nbr nbr[27];
    int nn = 0;
    for (int ox = -1; ox <= 1; ++ox) {
      int nx = cx + ox;
      int ix = 0;
      if (nx >= ncx) {
        nx -= ncx;
        ix = 1;
      } else if (nx < 0) {
        nx += ncx;
        ix = -1;
      }
      for (int oy = -1; oy <= 1; ++oy) {
        int ny = cy + oy;
        int iy = 0;
        if (ny >= ncy) {
          ny -= ncy;
          iy = 1;
        } else if (ny < 0) {
          ny += ncy;
          iy = -1;
        }
        const int row = nx * ncy + ny;
        for (int oz = -1; oz <= 1; ++oz) {
          int nz = cz + oz;
          int iz = 0;
          if (nz >= ncz) {
            nz -= ncz;
            iz = 1;
          } else if (nz < 0) {
            nz += ncz;
            iz = -1;
          }
          const int ncid = row * ncz + nz;
          const int jb = cellStart[ncid];
          const int je = cellStart[ncid + 1];
          if (jb == je) {
            continue;
          }
          const int k = (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
          nbr[nn++] = {jb, je, shx[k], shy[k], shz[k]};
        }
      }
    }
    for (int i = b; i < e; ++i) {
      const int ii = ids[i];
      const double xi = xs[i];
      const double yi = ys[i];
      const double zi = zs[i];
      const int base = Write ? offsets[ii] : 0;
      int n = 0;
      for (int t = 0; t < nn; ++t) {
        const Nbr nb = nbr[t];
#pragma GCC unroll 1
        for (int j = nb.begin; j < nb.end; ++j) {
          // Slot identity: each atom is stored once, so j == i is the self pair.
          // The full-list count then does not touch the id stream.
          if (j == i || (Half && ids[j] < ii)) {
            continue;
          }
          const double dx = xi - xs[j] - nb.sx;
          const double dy = yi - ys[j] - nb.sy;
          const double dz = zi - zs[j] - nb.sz;
          if (dx * dx + dy * dy + dz * dz < rc2) {
            if (Write) {
              cols[base + n] = ids[j];
            }
            ++n;
          }
        }
      }
      if (Write) {
        sortRow(cols + base, n);
      } else {
        counts[ii] = n;
      }
    }
  }
}

// Stride of one slot row. A row holds at most kSlotRow - 1 ids; the last
// entry takes the stores of candidates that missed, so the walk does not
// branch on the distance test.
constexpr int kSlotRow = 48;

// Column range [k0, k1) of part tid of nt when the slots are split evenly.
void slotBalancedColumns(const int *cellStart, int nCols, int ncz, int tid, int nt, int &k0,
                         int &k1) {
  const long long nSlots =
      cellStart[static_cast<std::size_t>(nCols) * static_cast<std::size_t>(ncz)];
  auto firstColumn = [&](int t) {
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
      if (cellStart[static_cast<std::size_t>(mid) * static_cast<std::size_t>(ncz)] < want) {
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

// Rows of the slots in columns [k0, k1). A pair whose two columns both lie
// in the range is tested once, from the lower column or the lower z cell,
// and lands in both rows. A pair that crosses the range edge is tested from
// each side, and each side writes only its own row. The two tests of a pair
// negate every component of the separation, so every decision matches the
// single test of a half stencil bit for bit. Returns the largest row
// length in the range.
template <bool Half>
int pairedRows(const double *xs, const double *ys, const double *zs, const int *ids,
               const int *cellStart, int ncx, int ncy, int ncz, const double *shx,
               const double *shy, const double *shz, double rc2, int k0, int k1,
               int *slotCount, int *stash, bool branchy) {
  struct Run {
    int begin;
    int end;
    double sx, sy, sz;
  };
  const int s0 = cellStart[static_cast<std::size_t>(k0) * static_cast<std::size_t>(ncz)];
  const int s1 = cellStart[static_cast<std::size_t>(k1) * static_cast<std::size_t>(ncz)];
  for (int s = s0; s < s1; ++s) {
    slotCount[s] = 0;
  }
  constexpr int kLast = kSlotRow - 1;
  for (int col = k0; col < k1; ++col) {
    const int cx = col / ncy;
    const int cy = col - cx * ncy;
    for (int cz = 0; cz < ncz; ++cz) {
      const int c = col * ncz + cz;
      const int b = cellStart[c];
      const int e = cellStart[c + 1];
      if (b == e) {
        continue;
      }
      const bool zInside = !branchy && cz > 0 && cz + 1 < ncz;
      Run own[27];
      Run both[27];
      int nOwn = 0;
      int nBoth = 0;
      auto addColumn = [&](Run *runs, int &nr, int column, int ix, int iy) {
        if (zInside) {
          const int jb = cellStart[column + cz - 1];
          const int je = cellStart[column + cz + 2];
          if (jb != je) {
            const int k = (ix + 1) * 9 + (iy + 1) * 3 + 1;
            runs[nr++] = {jb, je, shx[k], shy[k], shz[k]};
          }
          return;
        }
        for (int oz = -1; oz <= 1; ++oz) {
          int nz = cz + oz;
          int iz = 0;
          if (nz >= ncz) {
            nz -= ncz;
            iz = 1;
          } else if (nz < 0) {
            nz += ncz;
            iz = -1;
          }
          const int jb = cellStart[column + nz];
          const int je = cellStart[column + nz + 1];
          if (jb != je) {
            const int k = (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
            runs[nr++] = {jb, je, shx[k], shy[k], shz[k]};
          }
        }
      };
      for (int ox = -1; ox <= 1; ++ox) {
        int nx = cx + ox;
        int ix = 0;
        if (nx >= ncx) {
          nx -= ncx;
          ix = 1;
        } else if (nx < 0) {
          nx += ncx;
          ix = -1;
        }
        for (int oy = -1; oy <= 1; ++oy) {
          int ny = cy + oy;
          int iy = 0;
          if (ny >= ncy) {
            ny -= ncy;
            iy = 1;
          } else if (ny < 0) {
            ny += ncy;
            iy = -1;
          }
          const int other = nx * ncy + ny;
          if (ox == 0 && oy == 0) {
            // Own column: the cell above, then the cell itself below.
            int nz = cz + 1;
            int iz = 0;
            if (nz >= ncz) {
              nz -= ncz;
              iz = 1;
            }
            const int jb = cellStart[col * ncz + nz];
            const int je = cellStart[col * ncz + nz + 1];
            if (jb != je) {
              const int k = 9 + 3 + (iz + 1);
              both[nBoth++] = {jb, je, shx[k], shy[k], shz[k]};
            }
          } else if (other < k0 || other >= k1) {
            addColumn(own, nOwn, other * ncz, ix, iy);
          } else if (other > col) {
            addColumn(both, nBoth, other * ncz, ix, iy);
          }
        }
      }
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
          const int hit = static_cast<int>(dx * dx + dy * dy + dz * dz < rc2);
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
          const Run r = both[t];
          for (int j = r.begin; j < r.end; ++j) {
            const double dx = xi - xs[j] - r.sx;
            const double dy = yi - ys[j] - r.sy;
            const double dz = zi - zs[j] - r.sz;
            const int jj = ids[j];
            const int hit = static_cast<int>(dx * dx + dy * dy + dz * dz < rc2);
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
        for (int t = 0; t < nOwn; ++t) {
          const Run r = own[t];
          for (int j = r.begin; j < r.end; ++j) {
            const double dx = xi - xs[j] - r.sx;
            const double dy = yi - ys[j] - r.sy;
            const double dz = zi - zs[j] - r.sz;
            const int jj = ids[j];
            int hit = static_cast<int>(dx * dx + dy * dy + dz * dz < rc2);
            if (Half) {
              hit &= static_cast<int>(jj > ii);
            }
            row[n < kLast ? n : kLast] = jj;
            n += hit;
          }
        }
        slotCount[i] = n;
      }
    }
  }
  int longest = 0;
  for (int s = s0; s < s1; ++s) {
    longest = slotCount[s] > longest ? slotCount[s] : longest;
  }
  return longest;
}

#ifdef SEAMS_HAS_OPENMP
// One z layer of the half stencil. The pair is stored only on the atom
// in this layer. A forward step in x reaches back one z layer, so two
// layers of the same parity both touch the atoms between them; the
// partner row is filled after those layers have stopped.
void halfZLayer(int cz, const double *xs, const double *ys, const double *zs,
                const int *ids, const int *cellStart, int ncx, int ncy, int ncz,
                const double *shx, const double *shy, const double *shz, double rc2,
                int *counts, int *stash, int *overflowed) {
  for (int cy = 0; cy < ncy; ++cy) {
    for (int cx = 0; cx < ncx; ++cx) {
      const int c = (cx * ncy + cy) * ncz + cz;
      const int b = cellStart[c];
      const int e = cellStart[c + 1];
      if (b == e) {
        continue;
      }
      // Interior cells have no periodic image. The thirteen forward
      // neighbours are plain index steps, and the shift is zero.
      if (cx > 0 && cx + 1 < ncx && cy > 0 && cy + 1 < ncy && cz > 0 && cz + 1 < ncz) {
        struct Step {
          int begin;
          int end;
        };
        Step nbr[14];
        int nn = 0;
        nbr[nn++] = {b, e};
        const int delta[13][3] = {
            {1, -1, -1}, {1, -1, 0}, {1, -1, 1}, {1, 0, -1}, {1, 0, 0},
            {1, 0, 1},   {1, 1, -1}, {1, 1, 0},  {1, 1, 1},  {0, 1, -1},
            {0, 1, 0},   {0, 1, 1},   {0, 0, 1},
        };
        for (const auto &d : delta) {
          const int ncid = ((cx + d[0]) * ncy + (cy + d[1])) * ncz + (cz + d[2]);
          const int jb = cellStart[ncid];
          const int je = cellStart[ncid + 1];
          if (jb != je) {
            nbr[nn++] = {jb, je};
          }
        }
        for (int i = b; i < e; ++i) {
          const int ii = ids[i];
          const double xi = xs[i];
          const double yi = ys[i];
          const double zi = zs[i];
          int *rowI = stash + static_cast<std::size_t>(ii) * static_cast<std::size_t>(kStashCap);
          for (int t = 0; t < nn; ++t) {
            const int j0 = (t == 0) ? i + 1 : nbr[t].begin;
            for (int j = j0; j < nbr[t].end; ++j) {
              const double dx = xi - xs[j];
              const double dy = yi - ys[j];
              const double dz = zi - zs[j];
              if (!(dx * dx + dy * dy + dz * dz < rc2)) {
                continue;
              }
              const int jj = ids[j];
              int &ni = counts[ii];
              if (ni < kStashCap) {
                rowI[ni] = jj;
              } else {
#pragma omp atomic write
                *overflowed = 1;
              }
              ++ni;
            }
          }
        }
        continue;
      }
      struct Nbr {
        int begin;
        int end;
        double sx, sy, sz;
      };
      Nbr nbr[14];
      int nn = 0;
      nbr[nn++] = {b, e, 0.0, 0.0, 0.0};
      for (int ox = -1; ox <= 1; ++ox) {
        for (int oy = -1; oy <= 1; ++oy) {
          for (int oz = -1; oz <= 1; ++oz) {
            if (!(ox > 0 || (ox == 0 && oy > 0) || (ox == 0 && oy == 0 && oz > 0))) {
              continue;
            }
            int nx = cx + ox;
            int ix = 0;
            if (nx >= ncx) {
              nx -= ncx;
              ix = 1;
            } else if (nx < 0) {
              nx += ncx;
              ix = -1;
            }
            int ny = cy + oy;
            int iy = 0;
            if (ny >= ncy) {
              ny -= ncy;
              iy = 1;
            } else if (ny < 0) {
              ny += ncy;
              iy = -1;
            }
            int nz = cz + oz;
            int iz = 0;
            if (nz >= ncz) {
              nz -= ncz;
              iz = 1;
            } else if (nz < 0) {
              nz += ncz;
              iz = -1;
            }
            const int ncid = (nx * ncy + ny) * ncz + nz;
            const int jb = cellStart[ncid];
            const int je = cellStart[ncid + 1];
            if (jb == je) {
              continue;
            }
            const int k = (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
            nbr[nn++] = {jb, je, shx[k], shy[k], shz[k]};
          }
        }
      }
      for (int i = b; i < e; ++i) {
        const int ii = ids[i];
        const double xi = xs[i];
        const double yi = ys[i];
        const double zi = zs[i];
        int *rowI = stash + static_cast<std::size_t>(ii) * static_cast<std::size_t>(kStashCap);
        for (int t = 0; t < nn; ++t) {
          const Nbr nb = nbr[t];
          const int j0 = (t == 0) ? i + 1 : nb.begin;
          for (int j = j0; j < nb.end; ++j) {
            const double dx = xi - xs[j] - nb.sx;
            const double dy = yi - ys[j] - nb.sy;
            const double dz = zi - zs[j] - nb.sz;
            if (!(dx * dx + dy * dy + dz * dz < rc2)) {
              continue;
            }
            const int jj = ids[j];
            int &ni = counts[ii];
            if (ni < kStashCap) {
              rowI[ni] = jj;
            } else {
#pragma omp atomic write
              *overflowed = 1;
            }
            ++ni;
          }
        }
      }
    }
  }
}

// Copy each one-sided pair onto its partner. counts[] still holds the
// one-sided lengths and is updated as the reverse rows grow.
void mirrorStash(const int *ids, int nPacked, int *counts, int *stash, int *overflowed) {
  std::vector<int> oneSided(static_cast<std::size_t>(nPacked));
  for (int s = 0; s < nPacked; ++s) {
    oneSided[static_cast<std::size_t>(s)] = counts[ids[s]];
  }
  for (int s = 0; s < nPacked; ++s) {
    const int ii = ids[s];
    const int n = oneSided[static_cast<std::size_t>(s)];
    if (n <= 0) {
      continue;
    }
    const int nUse = n < kStashCap ? n : kStashCap;
    const int *row = stash + static_cast<std::size_t>(ii) * static_cast<std::size_t>(kStashCap);
    for (int k = 0; k < nUse; ++k) {
      const int jj = row[k];
      int &nj = counts[jj];
      if (nj < kStashCap) {
        stash[static_cast<std::size_t>(jj) * static_cast<std::size_t>(kStashCap) +
              static_cast<std::size_t>(nj)] = ii;
      } else {
        *overflowed = 1;
      }
      ++nj;
    }
  }
}
#endif

void passFastStashHalf(const double *xs, const double *ys, const double *zs, const int *ids,
                       const int *cellStart, int ncx, int ncy, int ncz, const double *shx,
                       const double *shy, const double *shz, double rc2, int *counts, int *stash,
                       int *overflowed, bool branchy = false);

// Count pass that also keeps the neighbour ids. A shell longer than
// kStashCap sets *overflowed and the caller repeats the geometry fill.
// Several threads take the half stencil a z layer at a time. The full
// stencil visited every pair twice and did not beat one thread. One pair
// is recorded from the cell of its lower packed slot, and the fill sorts
// the row so the CSR matches the one-thread half walk.

void passFastStash(const double *xs, const double *ys, const double *zs,
                   const int *ids, const int *cellStart, int ncx, int ncy, int ncz,
                   const double *shx, const double *shy, const double *shz, double rc2,
                   int *counts, int *stash, int *overflowed) {
  *overflowed = 0;
#ifdef SEAMS_HAS_OPENMP
  if (ncz >= 1 && omp_get_max_threads() > 1) {
    // One team over consecutive z layers. Each layer stores a pair only on
    // its own atoms and only reads the neighbouring cells, and mirrorStash
    // fills the partner rows after the team has stopped. Splitting even
    // and odd layers made neighbouring molecules, whose ids follow z,
    // bounce a cache line between cores.
#pragma omp parallel for schedule(static)
    for (int cz = 0; cz < ncz; ++cz) {
      halfZLayer(cz, xs, ys, zs, ids, cellStart, ncx, ncy, ncz, shx, shy, shz, rc2,
                 counts, stash, overflowed);
    }
    mirrorStash(ids, cellStart[ncx * ncy * ncz], counts, stash, overflowed);
    return;
  }
#endif
  passFastStashHalf(xs, ys, zs, ids, cellStart, ncx, ncy, ncz, shx, shy, shz, rc2, counts,
                    stash, overflowed);
}

#ifdef SEAMS_CUTOFF_X86
inline __attribute__((target("avx2,fma"))) void stashScanAvx(
    double xi, double yi, double zi, const double *xs, const double *ys, const double *zs,
    const int *ids, const int *begin, const int *endn, int nn, double rc2, int ii, int *rowI,
    int *counts, int *stash, int *overflowed) {
  const __m256d xi4 = _mm256_set1_pd(xi);
  const __m256d yi4 = _mm256_set1_pd(yi);
  const __m256d zi4 = _mm256_set1_pd(zi);
  const __m256d rc = _mm256_set1_pd(rc2);
  for (int t = 0; t < nn; ++t) {
    int j = begin[t];
    const int j1 = endn[t];
    for (; j + 4 <= j1; j += 4) {
      const __m256d dx = _mm256_sub_pd(xi4, _mm256_loadu_pd(xs + j));
      const __m256d dy = _mm256_sub_pd(yi4, _mm256_loadu_pd(ys + j));
      const __m256d dz = _mm256_sub_pd(zi4, _mm256_loadu_pd(zs + j));
      const __m256d d2 = _mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx)));
      const int mask = _mm256_movemask_pd(_mm256_cmp_pd(d2, rc, _CMP_LT_OQ));
      if (mask == 0) {
        continue;
      }
      for (int lane = 0; lane < 4; ++lane) {
        if ((mask & (1 << lane)) == 0) {
          continue;
        }
        const int jj = ids[j + lane];
        int &ni = counts[ii];
        if (ni < kStashCap) {
          rowI[ni] = jj;
        } else {
#ifdef SEAMS_HAS_OPENMP
#pragma omp atomic write
#endif
          *overflowed = 1;
        }
        ++ni;
        int &nj = counts[jj];
        int *rowJ = stash + static_cast<std::size_t>(jj) * static_cast<std::size_t>(kStashCap);
        if (nj < kStashCap) {
          rowJ[nj] = ii;
        } else {
#ifdef SEAMS_HAS_OPENMP
#pragma omp atomic write
#endif
          *overflowed = 1;
        }
        ++nj;
      }
    }
    for (; j < j1; ++j) {
      const double dx = xi - xs[j];
      const double dy = yi - ys[j];
      const double dz = zi - zs[j];
      if (!(dx * dx + dy * dy + dz * dz < rc2)) {
        continue;
      }
      const int jj = ids[j];
      int &ni = counts[ii];
      if (ni < kStashCap) {
        rowI[ni] = jj;
      } else {
#ifdef SEAMS_HAS_OPENMP
#pragma omp atomic write
#endif
        *overflowed = 1;
      }
      ++ni;
      int &nj = counts[jj];
      int *rowJ = stash + static_cast<std::size_t>(jj) * static_cast<std::size_t>(kStashCap);
      if (nj < kStashCap) {
        rowJ[nj] = ii;
      } else {
#ifdef SEAMS_HAS_OPENMP
#pragma omp atomic write
#endif
        *overflowed = 1;
      }
      ++nj;
    }
  }
}
#endif

// Avx is true only inside passFastStashHalfAvx, whose target the body
// inherits once inlined.
template <bool Avx>
SEAMS_ALWAYS_INLINE void stashHalf(const double *xs, const double *ys, const double *zs,
                                   const int *ids, const int *cellStart, int ncx, int ncy,
                                   int ncz, const double *shx, const double *shy,
                                   const double *shz, double rc2, int *counts, int *stash,
                                   int *overflowed, bool branchy) {
  const int nCells = ncx * ncy * ncz;
  *overflowed = 0;
  for (int c = 0; c < nCells; ++c) {
    const int b = cellStart[c];
    const int e = cellStart[c + 1];
    if (b == e) {
      continue;
    }
    const int cz = c % ncz;
    const int cy = (c / ncz) % ncy;
    const int cx = c / (ncy * ncz);
    // An interior cell has no periodic image. The forward neighbours are
    // index steps and the shift is zero, so the wrap tests stay on the
    // boundary layer. branchy keeps those tests on every cell.
    if (!branchy && cx > 0 && cx + 1 < ncx && cy > 0 && cy + 1 < ncy && cz > 0 &&
        cz + 1 < ncz) {
      int begin[14];
      int end[14];
      int nn = 0;
      begin[nn] = b;
      end[nn] = e;
      ++nn;
      const int delta[13][3] = {
          {1, -1, -1}, {1, -1, 0}, {1, -1, 1}, {1, 0, -1}, {1, 0, 0},
          {1, 0, 1},   {1, 1, -1}, {1, 1, 0},  {1, 1, 1},  {0, 1, -1},
          {0, 1, 0},   {0, 1, 1},   {0, 0, 1},
      };
      for (const auto &d : delta) {
        const int ncid = ((cx + d[0]) * ncy + (cy + d[1])) * ncz + (cz + d[2]);
        const int jb = cellStart[ncid];
        const int je = cellStart[ncid + 1];
        if (jb != je) {
          begin[nn] = jb;
          end[nn] = je;
          ++nn;
        }
      }
      for (int i = b; i < e; ++i) {
        const int ii = ids[i];
        const double xi = xs[i];
        const double yi = ys[i];
        const double zi = zs[i];
        int *rowI = stash + static_cast<std::size_t>(ii) * static_cast<std::size_t>(kStashCap);
        begin[0] = i + 1;
#ifdef SEAMS_CUTOFF_X86
        if constexpr (Avx) {
          stashScanAvx(xi, yi, zi, xs, ys, zs, ids, begin, end, nn, rc2, ii, rowI, counts, stash,
                       overflowed);
          continue;
        }
#endif
        for (int t = 0; t < nn; ++t) {
          for (int j = begin[t]; j < end[t]; ++j) {
            const double dx = xi - xs[j];
            const double dy = yi - ys[j];
            const double dz = zi - zs[j];
            if (!(dx * dx + dy * dy + dz * dz < rc2)) {
              continue;
            }
            const int jj = ids[j];
            int &ni = counts[ii];
            int &nj = counts[jj];
            if (ni < kStashCap) {
              rowI[ni] = jj;
            } else {
              *overflowed = 1;
            }
            ++ni;
            int *rowJ = stash + static_cast<std::size_t>(jj) * static_cast<std::size_t>(kStashCap);
            if (nj < kStashCap) {
              rowJ[nj] = ii;
            } else {
              *overflowed = 1;
            }
            ++nj;
          }
        }
      }
      continue;
    }
    struct Nbr {
      int begin;
      int end;
      double sx, sy, sz;
    };
    Nbr nbr[14];
    int nn = 0;
    // Same cell, then the 13 cells on the positive side of the stencil.
    // The opposite cell records the pair, so each pair is seen once.
    nbr[nn++] = {b, e, 0.0, 0.0, 0.0};
    for (int ox = -1; ox <= 1; ++ox) {
      for (int oy = -1; oy <= 1; ++oy) {
        for (int oz = -1; oz <= 1; ++oz) {
          if (!(ox > 0 || (ox == 0 && oy > 0) || (ox == 0 && oy == 0 && oz > 0))) {
            continue;
          }
          int nx = cx + ox;
          int ix = 0;
          if (nx >= ncx) {
            nx -= ncx;
            ix = 1;
          } else if (nx < 0) {
            nx += ncx;
            ix = -1;
          }
          int ny = cy + oy;
          int iy = 0;
          if (ny >= ncy) {
            ny -= ncy;
            iy = 1;
          } else if (ny < 0) {
            ny += ncy;
            iy = -1;
          }
          int nz = cz + oz;
          int iz = 0;
          if (nz >= ncz) {
            nz -= ncz;
            iz = 1;
          } else if (nz < 0) {
            nz += ncz;
            iz = -1;
          }
          const int ncid = (nx * ncy + ny) * ncz + nz;
          const int jb = cellStart[ncid];
          const int je = cellStart[ncid + 1];
          if (jb == je) {
            continue;
          }
          const int k = (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
          nbr[nn++] = {jb, je, shx[k], shy[k], shz[k]};
        }
      }
    }
    for (int i = b; i < e; ++i) {
      const int ii = ids[i];
      const double xi = xs[i];
      const double yi = ys[i];
      const double zi = zs[i];
      int *rowI = stash + static_cast<std::size_t>(ii) * static_cast<std::size_t>(kStashCap);
      for (int t = 0; t < nn; ++t) {
        const Nbr nb = nbr[t];
        const int j0 = (t == 0) ? i + 1 : nb.begin;
        for (int j = j0; j < nb.end; ++j) {
          const double dx = xi - xs[j] - nb.sx;
          const double dy = yi - ys[j] - nb.sy;
          const double dz = zi - zs[j] - nb.sz;
          if (!(dx * dx + dy * dy + dz * dz < rc2)) {
            continue;
          }
          const int jj = ids[j];
          int &ni = counts[ii];
          int &nj = counts[jj];
          if (ni < kStashCap) {
            rowI[ni] = jj;
          } else {
            *overflowed = 1;
          }
          ++ni;
          int *rowJ = stash + static_cast<std::size_t>(jj) * static_cast<std::size_t>(kStashCap);
          if (nj < kStashCap) {
            rowJ[nj] = ii;
          } else {
            *overflowed = 1;
          }
          ++nj;
        }
      }
    }
  }
}

#ifdef SEAMS_CUTOFF_X86
__attribute__((target("avx2,fma"))) void
passFastStashHalfAvx(const double *xs, const double *ys, const double *zs, const int *ids,
                     const int *cellStart, int ncx, int ncy, int ncz, const double *shx,
                     const double *shy, const double *shz, double rc2, int *counts, int *stash,
                     int *overflowed, bool branchy) {
  stashHalf<true>(xs, ys, zs, ids, cellStart, ncx, ncy, ncz, shx, shy, shz, rc2, counts, stash,
                  overflowed, branchy);
}
#endif

void passFastStashHalf(const double *xs, const double *ys, const double *zs, const int *ids,
                       const int *cellStart, int ncx, int ncy, int ncz, const double *shx,
                       const double *shy, const double *shz, double rc2, int *counts, int *stash,
                       int *overflowed, bool branchy) {
#ifdef SEAMS_CUTOFF_X86
  const seams::cpu::Features &cpu = seams::cpu::features();
  if (cpu.avx2 && cpu.fma && seams::cpu::simdKernelsAllowed()) {
    passFastStashHalfAvx(xs, ys, zs, ids, cellStart, ncx, ncy, ncz, shx, shy, shz, rc2, counts,
                         stash, overflowed, branchy);
    return;
  }
#endif
  stashHalf<false>(xs, ys, zs, ids, cellStart, ncx, ncy, ncz, shx, shy, shz, rc2, counts, stash,
                   overflowed, branchy);
}

void scatterStash(const int *stash, const int *counts, const int *offsets, int *cols,
                  int nop) {
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nop >= 256)
#endif
  for (int i = 0; i < nop; ++i) {
    const int n = counts[i];
    const int *src = stash + static_cast<std::size_t>(i) * static_cast<std::size_t>(kStashCap);
    int *dst = cols + offsets[i];
    if (n == 4) {
      int a = src[0], b = src[1], c = src[2], d = src[3];
      if (a > b) {
        std::swap(a, b);
      }
      if (c > d) {
        std::swap(c, d);
      }
      if (a > c) {
        std::swap(a, c);
      }
      if (b > d) {
        std::swap(b, d);
      }
      if (b > c) {
        std::swap(b, c);
      }
      dst[0] = a;
      dst[1] = b;
      dst[2] = c;
      dst[3] = d;
      continue;
    }
    for (int k = 0; k < n; ++k) {
      dst[k] = src[k];
    }
    sortRow(dst, n);
  }
}

template <bool Write>
void passSafe(const double *xs, const double *ys, const double *zs,
              const int *ids, const int *cellStart, int ncx, int ncy, int ncz,
              int rx, int ry, int rz, double lx, double ly, double lz,
              double rc2, int *counts, int *offsets, int *cols, bool half) {
  const int nCells = ncx * ncy * ncz;
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (nCells >= 8)
#endif
  {
    std::vector<int> found;
    std::vector<int> stamp;
    int gen = 0;
    errors.run([&] {
      stamp.assign(static_cast<std::size_t>(nCells), 0);
      found.reserve(64);
    });
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(static)
#endif
    for (int c = 0; c < nCells; ++c) {
      errors.run([&] {
        const int b = cellStart[c];
        const int e = cellStart[c + 1];
        if (b == e) {
          return;
        }
        const int cz = c % ncz;
        const int cy = (c / ncz) % ncy;
        const int cx = c / (ncy * ncz);
        for (int i = b; i < e; ++i) {
          const int ii = ids[i];
          found.clear();
          ++gen;
          if (gen == 0) {
            std::fill(stamp.begin(), stamp.end(), 0);
            gen = 1;
          }
          for (int ox = -rx; ox <= rx; ++ox) {
            int nx = cx + ox;
            nx %= ncx;
            if (nx < 0) {
              nx += ncx;
            }
            for (int oy = -ry; oy <= ry; ++oy) {
              int ny = cy + oy;
              ny %= ncy;
              if (ny < 0) {
                ny += ncy;
              }
              for (int oz = -rz; oz <= rz; ++oz) {
                int nz = cz + oz;
                nz %= ncz;
                if (nz < 0) {
                  nz += ncz;
                }
                const int ncid = (nx * ncy + ny) * ncz + nz;
                if (stamp[static_cast<std::size_t>(ncid)] == gen) {
                  continue;
                }
                stamp[static_cast<std::size_t>(ncid)] = gen;
                const int jb = cellStart[ncid];
                const int je = cellStart[ncid + 1];
                for (int j = jb; j < je; ++j) {
                  const int jj = ids[j];
                  if (jj == ii || (half && jj < ii)) {
                    continue;
                  }
                  const double d2 = minImage2(xs[i] - xs[j], ys[i] - ys[j],
                                             zs[i] - zs[j], lx, ly, lz);
                  if (d2 < rc2) {
                    found.push_back(jj);
                  }
                }
              }
            }
          }
          std::sort(found.begin(), found.end());
          found.erase(std::unique(found.begin(), found.end()), found.end());
          if (Write) {
            const int base = offsets[ii];
            for (int k = 0; k < static_cast<int>(found.size()); ++k) {
              cols[base + k] = found[static_cast<std::size_t>(k)];
            }
          } else {
            counts[ii] = static_cast<int>(found.size());
          }
        }
      });
    }
  }
  errors.rethrow();
}

struct Tilt {
  double lx, ly, lz, xy, xz, yz, ox, oy, oz;
};

double tilt2(double dsx, double dsy, double dsz, const Tilt &h) {
  const double dx = h.lx * dsx + h.xy * dsy + h.xz * dsz;
  const double dy = h.ly * dsy + h.yz * dsz;
  const double dz = h.lz * dsz;
  return dx * dx + dy * dy + dz * dz;
}

void fracOf(const Tilt &h, double x, double y, double z, double s[3]) {
  s[2] = (z - h.oz) / h.lz;
  s[1] = (y - h.oy - h.yz * s[2]) / h.ly;
  s[0] = (x - h.ox - h.xy * s[1] - h.xz * s[2]) / h.lx;
  for (int d = 0; d < 3; ++d) {
    s[d] -= std::floor(s[d]);
    if (!(s[d] < 1.0)) {
      s[d] = 0.0;
    }
  }
}

template <bool Write>
void passTilt(const double *xs, const double *ys, const double *zs, const int *ids,
              const int *cellStart, int ncx, int ncy, int ncz, int rx, int ry, int rz,
              const Tilt &h, double rc2, bool half, bool shifted, int *counts,
              int *offsets, int *cols, bool branchy = false, bool cartesian = false) {
  const int nCells = ncx * ncy * ncz;
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (nCells >= 8)
#endif
  {
    std::vector<int> found;
    std::vector<int> stamp;
    int gen = 0;
    errors.run([&] {
      stamp.assign(static_cast<std::size_t>(nCells), 0);
      found.reserve(32);
    });
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(static)
#endif
    for (int c = 0; c < nCells; ++c) {
      errors.run([&] {
        const int b = cellStart[c];
        const int e = cellStart[c + 1];
        if (b == e) {
          return;
        }
        const int cz = c % ncz;
        const int cy = (c / ncz) % ncy;
        const int cx = c / (ncy * ncz);
        // A cell whose reach window stays inside the grid has no image shift.
        // The while-wraps below are then dead branches, same as on an
        // orthorhombic interior cell.
        const bool deep = !branchy && cx >= rx && cx + rx < ncx && cy >= ry && cy + ry < ncy &&
                          cz >= rz && cz + rz < ncz;
        for (int i = b; i < e; ++i) {
          const int ii = ids[i];
          found.clear();
          ++gen;
          if (gen == 0) {
            std::fill(stamp.begin(), stamp.end(), 0);
            gen = 1;
          }
          for (int ox = -rx; ox <= rx; ++ox) {
            int nx = cx + ox;
            double ssx = 0.0;
            if (!deep) {
              while (nx >= ncx) {
                nx -= ncx;
                ssx += 1.0;
              }
              while (nx < 0) {
                nx += ncx;
                ssx -= 1.0;
              }
            }
            for (int oy = -ry; oy <= ry; ++oy) {
              int ny = cy + oy;
              double ssy = 0.0;
              if (!deep) {
                while (ny >= ncy) {
                  ny -= ncy;
                  ssy += 1.0;
                }
                while (ny < 0) {
                  ny += ncy;
                  ssy -= 1.0;
                }
              }
              for (int oz = -rz; oz <= rz; ++oz) {
                int nz = cz + oz;
                double ssz = 0.0;
                if (!deep) {
                  while (nz >= ncz) {
                    nz -= ncz;
                    ssz += 1.0;
                  }
                  while (nz < 0) {
                    nz += ncz;
                    ssz -= 1.0;
                  }
                }
                const int ncid = (nx * ncy + ny) * ncz + nz;
                if (stamp[static_cast<std::size_t>(ncid)] == gen) {
                  continue;
                }
                stamp[static_cast<std::size_t>(ncid)] = gen;
                for (int j = cellStart[ncid]; j < cellStart[ncid + 1]; ++j) {
                  const int jj = ids[j];
                  if (jj == ii || (half && jj < ii)) {
                    continue;
                  }
                  double d2;
                  if (cartesian) {
                    // Fractional coordinates of a long edge are not a
                    // distance. The original points and a wide wrap are.
                    (void)ssx;
                    (void)ssy;
                    (void)ssz;
                    const std::array<double, 3> raw = {xs[i] - xs[j], ys[i] - ys[j],
                                                       zs[i] - zs[j]};
                    const auto wrapped = gen::mic::fractionalWrap(
                        h.lx, h.ly, h.lz, h.xy, h.xz, h.yz, raw);
                    d2 = wrapped[0] * wrapped[0] + wrapped[1] * wrapped[1] +
                         wrapped[2] * wrapped[2];
                    if (!(d2 < rc2)) {
                      const auto euc = gen::mic::euclideanIfShorter(
                          h.lx, h.ly, h.lz, h.xy, h.xz, h.yz, raw, wrapped);
                      d2 = euc[0] * euc[0] + euc[1] * euc[1] + euc[2] * euc[2];
                    }
                  } else if (shifted) {
                    const double dsx = xs[i] - xs[j] - ssx;
                    const double dsy = ys[i] - ys[j] - ssy;
                    const double dsz = zs[i] - zs[j] - ssz;
                    d2 = tilt2(dsx, dsy, dsz, h);
                  } else {
                    double dsx = xs[i] - xs[j];
                    double dsy = ys[i] - ys[j];
                    double dsz = zs[i] - zs[j];
                    dsx -= std::floor(dsx + 0.5);
                    dsy -= std::floor(dsy + 0.5);
                    dsz -= std::floor(dsz + 0.5);
                    d2 = tilt2(dsx, dsy, dsz, h);
                    if (!(d2 < rc2)) {
                      // Outside the Smith ball a non-zero integer shift can yield
                      // a shorter Euclidean image than fractional rounding.
                      // raw is the true displacement, not the already-wrapped
                      // vector: the reducer has to start from the points.
                      const std::array<double, 3> raw = {
                          h.lx * (xs[i] - xs[j]) + h.xy * (ys[i] - ys[j]) +
                              h.xz * (zs[i] - zs[j]),
                          h.ly * (ys[i] - ys[j]) + h.yz * (zs[i] - zs[j]),
                          h.lz * (zs[i] - zs[j]),
                      };
                      const std::array<double, 3> w = {
                          h.lx * dsx + h.xy * dsy + h.xz * dsz,
                          h.ly * dsy + h.yz * dsz,
                          h.lz * dsz,
                      };
                      const auto euc = gen::refineEuclidean(
                          h.lx, h.ly, h.lz, h.xy, h.xz, h.yz, raw, w);
                      d2 = euc[0] * euc[0] + euc[1] * euc[1] + euc[2] * euc[2];
                    }
                  }
                  if (d2 < rc2) {
                    found.push_back(jj);
                  }
                }
              }
            }
          }
          std::sort(found.begin(), found.end());
          found.erase(std::unique(found.begin(), found.end()), found.end());
          if (Write) {
            const int base = offsets[ii];
            for (int k = 0; k < static_cast<int>(found.size()); ++k) {
              cols[base + k] = found[static_cast<std::size_t>(k)];
            }
          } else {
            counts[ii] = static_cast<int>(found.size());
          }
        }
      });
    }
  }
  errors.rethrow();
}

bool tiltFullCsr(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                 const std::vector<int> *subset, double rcutoff,
                 std::vector<int> &offsets, std::vector<int> &cols, bool half,
                 bool branchy = false) {
  const gen::FracBox box = gen::makeFracBox(yCloud);
  if (!box.ok || !box.triclinic) {
    return false;
  }
  const int nop = yCloud.nop;
  const int nSubset = subset == nullptr ? nop : static_cast<int>(subset->size());
  offsets.assign(static_cast<std::size_t>(nop) + 1, 0);
  cols.clear();
  if (nop == 0 || nSubset == 0) {
    return true;
  }
  if (subset != nullptr) {
    for (int k = 0; k < nSubset; ++k) {
      const int id = (*subset)[static_cast<std::size_t>(k)];
      if (id < 0 || id >= nop) {
        return false;
      }
    }
  }
  const Tilt h{box.lx, box.ly, box.lz, box.xy, box.xz, box.yz, box.ox, box.oy, box.oz};
  const double width[3] = {box.wx, box.wy, box.wz};
  int ncell[3];
  for (int d = 0; d < 3; ++d) {
    ncell[d] = width[d] > 0.0 ? chooseCount(width[d], rcutoff) : 1;
  }
  while (static_cast<long>(ncell[0]) * ncell[1] * ncell[2] > kMaxCells) {
    int *which = &ncell[0];
    if (ncell[1] > *which) {
      which = &ncell[1];
    }
    if (ncell[2] > *which) {
      which = &ncell[2];
    }
    if (*which <= 1) {
      break;
    }
    --(*which);
  }
  int reach[3];
  for (int d = 0; d < 3; ++d) {
    reach[d] = width[d] > 0.0 ? reachOf(width[d], ncell[d], rcutoff) : 1;
  }
  // Two cells along an edge are enough for the one-cell stencil. The
  // other image of a neighbour then sits at least half an edge away, and
  // half an edge is at least the cutoff, so the strict test keeps one
  // image. One cell would list several images of the same atom.
  const bool shifted = reach[0] == 1 && reach[1] == 1 && reach[2] == 1 && ncell[0] >= 2 &&
                       ncell[1] >= 2 && ncell[2] >= 2;
  double maxAbs = 0.0;
  for (int k = 0; k < nSubset; ++k) {
    const int id = subset == nullptr ? k : (*subset)[static_cast<std::size_t>(k)];
    const auto &p = yCloud.pts[static_cast<std::size_t>(id)];
    maxAbs = std::max(maxAbs, std::max(std::fabs(p.x), std::max(std::fabs(p.y), std::fabs(p.z))));
  }
  // A long edge makes the fractional coordinate's low bits meaningless.
  // Distances then use the original Cartesian points.
  const bool cartesian = !gen::plainWrapCertifies(box, maxAbs);
  const int nCells = ncell[0] * ncell[1] * ncell[2];
  const double rc2 = rcutoff * rcutoff;
#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  const int maxThreads = std::max(1, omp_get_max_threads());
  const bool nested = omp_in_parallel();
#else
  const int maxThreads = 1;
  const bool nested = false;
#endif
  Scratch local;
  Scratch &sc = nested ? local : scratch();
  sc.px.resize(static_cast<std::size_t>(nSubset));
  sc.py.resize(static_cast<std::size_t>(nSubset));
  sc.pz.resize(static_cast<std::size_t>(nSubset));
  sc.xs.resize(static_cast<std::size_t>(nSubset));
  sc.ys.resize(static_cast<std::size_t>(nSubset));
  sc.zs.resize(static_cast<std::size_t>(nSubset));
  sc.cellOf.resize(static_cast<std::size_t>(nSubset));
  sc.ids.resize(static_cast<std::size_t>(nSubset));
  sc.cellStart.assign(static_cast<std::size_t>(nCells) + 1, 0);
  sc.hist.assign(static_cast<std::size_t>(maxThreads) * static_cast<std::size_t>(nCells), 0);
  sc.counts.assign(static_cast<std::size_t>(nop), 0);
  const auto tBin = Clock::now();
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (!nested && nSubset >= 256)
#endif
  {
    const int tid = teamRank();
    const int nt = teamSize();
    int *hist = sc.hist.data() + static_cast<std::size_t>(tid) * static_cast<std::size_t>(nCells);
    std::fill(hist, hist + nCells, 0);
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(static)
#endif
    for (int k = 0; k < nSubset; ++k) {
      const int id = subset == nullptr ? k : (*subset)[static_cast<std::size_t>(k)];
      const auto &p = yCloud.pts[static_cast<std::size_t>(id)];
      double s[3];
      fracOf(h, p.x, p.y, p.z, s);
      int cxyz[3];
      for (int d = 0; d < 3; ++d) {
        int c = static_cast<int>(s[d] * static_cast<double>(ncell[d]));
        if (c >= ncell[d]) {
          c = ncell[d] - 1;
        }
        if (c < 0) {
          c = 0;
        }
        cxyz[d] = c;
      }
      const int cid = (cxyz[0] * ncell[1] + cxyz[1]) * ncell[2] + cxyz[2];
      sc.cellOf[static_cast<std::size_t>(k)] = cid;
      sc.px[static_cast<std::size_t>(k)].v = s[0];
      sc.py[static_cast<std::size_t>(k)].v = s[1];
      sc.pz[static_cast<std::size_t>(k)].v = s[2];
      ++hist[cid];
    }
#ifdef SEAMS_HAS_OPENMP
#pragma omp barrier
#pragma omp single
#endif
    {
      sc.cellStart[0] = 0;
      for (int c = 0; c < nCells; ++c) {
        int sum = 0;
        for (int t = 0; t < nt; ++t) {
          sum += sc.hist[static_cast<std::size_t>(t) * static_cast<std::size_t>(nCells) +
                         static_cast<std::size_t>(c)];
        }
        sc.cellStart[static_cast<std::size_t>(c) + 1] =
            sc.cellStart[static_cast<std::size_t>(c)] + sum;
        int acc = sc.cellStart[static_cast<std::size_t>(c)];
        for (int t = 0; t < nt; ++t) {
          int &slot = sc.hist[static_cast<std::size_t>(t) * static_cast<std::size_t>(nCells) +
                              static_cast<std::size_t>(c)];
          const int take = slot;
          slot = acc;
          acc += take;
        }
      }
    }
#ifdef SEAMS_HAS_OPENMP
#pragma omp barrier
#pragma omp for schedule(static)
#endif
    for (int k = 0; k < nSubset; ++k) {
      const int cid = sc.cellOf[static_cast<std::size_t>(k)];
      const int slot = hist[cid]++;
      const int id = subset == nullptr ? k : (*subset)[static_cast<std::size_t>(k)];
      sc.ids[static_cast<std::size_t>(slot)] = id;
      const double s0 = sc.px[static_cast<std::size_t>(k)].v;
      const double s1 = sc.py[static_cast<std::size_t>(k)].v;
      const double s2 = sc.pz[static_cast<std::size_t>(k)].v;
      if (cartesian) {
        const auto &p = yCloud.pts[static_cast<std::size_t>(id)];
        sc.xs[static_cast<std::size_t>(slot)].v = p.x;
        sc.ys[static_cast<std::size_t>(slot)].v = p.y;
        sc.zs[static_cast<std::size_t>(slot)].v = p.z;
      } else if (shifted) {
        sc.xs[static_cast<std::size_t>(slot)].v = h.ox + h.lx * s0 + h.xy * s1 + h.xz * s2;
        sc.ys[static_cast<std::size_t>(slot)].v = h.oy + h.ly * s1 + h.yz * s2;
        sc.zs[static_cast<std::size_t>(slot)].v = h.oz + h.lz * s2;
      } else {
        // The wide-reach walk still takes the fractional minimum image.
        sc.xs[static_cast<std::size_t>(slot)].v = s0;
        sc.ys[static_cast<std::size_t>(slot)].v = s1;
        sc.zs[static_cast<std::size_t>(slot)].v = s2;
      }
    }
  }
  phase().bin = msSince(tBin);
  phase().n = nSubset;
  const double *x = &sc.xs[0].v;
  const double *y = &sc.ys[0].v;
  const double *z = &sc.zs[0].v;
  double shx[27], shy[27], shz[27];
  for (int ix = -1; ix <= 1; ++ix) {
    for (int iy = -1; iy <= 1; ++iy) {
      for (int iz = -1; iz <= 1; ++iz) {
        const int k = (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
        shx[k] = h.lx * static_cast<double>(ix) + h.xy * static_cast<double>(iy) +
                 h.xz * static_cast<double>(iz);
        shy[k] = h.ly * static_cast<double>(iy) + h.yz * static_cast<double>(iz);
        shz[k] = h.lz * static_cast<double>(iz);
      }
    }
  }
  const auto tCount = Clock::now();
  const bool stashOk = !cartesian && shifted && !half;
  sc.overflowed = 0;
  if (stashOk &&
      sc.tiltStash.size() < static_cast<std::size_t>(nop) * static_cast<std::size_t>(kStashCap)) {
    sc.tiltStash.resize(static_cast<std::size_t>(nop) * static_cast<std::size_t>(kStashCap));
  }
  if (cartesian) {
    passTilt<false>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1], ncell[2],
                    reach[0], reach[1], reach[2], h, rc2, half, false, sc.counts.data(),
                    nullptr, nullptr, branchy, true);
  } else if (shifted) {
    if (half) {
      passFast<false, true>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                            ncell[2], shx, shy, shz, rc2, sc.counts.data(), nullptr, nullptr,
                            branchy);
    } else if (maxThreads == 1) {
      passFastStashHalf(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                        ncell[2], shx, shy, shz, rc2, sc.counts.data(), sc.tiltStash.data(),
                        &sc.overflowed, branchy);
    } else {
      passFastStash(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1], ncell[2],
                    shx, shy, shz, rc2, sc.counts.data(), sc.tiltStash.data(), &sc.overflowed);
    }
  } else {
    passTilt<false>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1], ncell[2],
                    reach[0], reach[1], reach[2], h, rc2, half, false, sc.counts.data(),
                    nullptr, nullptr, branchy);
  }
  phase().count = msSince(tCount);
  // Same as the orthorhombic walk: a shell past the stash cap keeps a
  // short reverse copy, and the geometry fill would write past the row.
  if (stashOk && sc.overflowed != 0) {
    std::fill(sc.counts.begin(), sc.counts.end(), 0);
    passFast<false, false>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                           ncell[2], shx, shy, shz, rc2, sc.counts.data(), nullptr, nullptr,
                           branchy);
  }
  const auto tPrefix = Clock::now();
  if (!seams::prefixCounts(sc.counts.data(), nop, offsets)) {
    return false;
  }
  const int nnz = offsets[static_cast<std::size_t>(nop)];
  cols.resize(static_cast<std::size_t>(nnz));
  phase().prefix = msSince(tPrefix);
  const auto tFill = Clock::now();
  if (nnz > 0) {
    if (cartesian) {
      passTilt<true>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1], ncell[2],
                     reach[0], reach[1], reach[2], h, rc2, half, false, nullptr, offsets.data(),
                     cols.data(), branchy, true);
    } else if (stashOk && sc.overflowed == 0) {
      scatterStash(sc.tiltStash.data(), sc.counts.data(), offsets.data(), cols.data(), nop);
    } else if (shifted) {
      if (half) {
        passFast<true, true>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                             ncell[2], shx, shy, shz, rc2, nullptr, offsets.data(), cols.data(),
                             branchy);
      } else {
        passFast<true, false>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                              ncell[2], shx, shy, shz, rc2, nullptr, offsets.data(), cols.data(),
                              branchy);
      }
    } else {
      passTilt<true>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1], ncell[2],
                     reach[0], reach[1], reach[2], h, rc2, half, false, nullptr, offsets.data(),
                     cols.data(), branchy);
    }
  }
  phase().fill = msSince(tFill);
  phase().pairs = nnz;
  if (profileOn()) {
    std::fprintf(stderr, "tilt shifted=%d ncell=%d %d %d reach=%d %d %d\n", int(shifted),
                 ncell[0], ncell[1], ncell[2], reach[0], reach[1], reach[2]);
    publishProfile();
  }
  return true;
}

} // namespace

namespace nneigh {

struct PairDir {
  int a;
  int b;
};

int ourToLc(int cid, int ncx, int ncy, int ncz) {
  const int nyz = ncy * ncz;
  const int cx = cid / nyz;
  const int cy = (cid / ncz) % ncy;
  const int cz = cid % ncz;
  return (cz * ncy + cy) * ncx + cx;
}

// Each thread owns one part of the linkcell bisection and keeps a private
// copy of the atoms in the cells it owns or paints. The search never walks
// another thread's interior.
bool ownedBlockPairs(const double *x, const double *y, const double *z, const int *ids,
                     const int *cellStart, const int *cellOfSubset, const std::vector<int> *subset,
                     int ncx, int ncy, int ncz, int nop, int nSubset, double cutoff, double rc2,
                     const double len[3], int team, std::vector<std::vector<PairDir>> &bags,
                     std::vector<int> &deg, std::vector<std::vector<int>> *directRows,
                     const int *indexToID) {
  const int nCells = ncx * ncy * ncz;
  if (nCells <= 0 || team < 2 || nSubset <= 0) {
    return false;
  }
  const int nxyz[3] = {ncx, ncy, ncz};
  const double bw[3] = {len[0] / static_cast<double>(ncx), len[1] / static_cast<double>(ncy),
                        len[2] / static_cast<double>(ncz)};
  std::uint32_t hw[3] = {1, 1, 1};
  if (lc_halo_width(cutoff, 1, bw, hw) != 0) {
    return false;
  }
  struct CachedCut {
    int ncx = 0;
    int ncy = 0;
    int ncz = 0;
    int team = 0;
    double lx = 0;
    double ly = 0;
    double lz = 0;
    double cutoff = 0;
    std::vector<int> assign;
  };
  static CachedCut cached;
  static std::mutex cutMu;
  std::vector<int> assign(static_cast<std::size_t>(nCells), 0);
  {
    std::lock_guard<std::mutex> lock(cutMu);
    const bool same = cached.ncx == ncx && cached.ncy == ncy && cached.ncz == ncz &&
                      cached.team == team && cached.lx == len[0] && cached.ly == len[1] &&
                      cached.lz == len[2] && cached.cutoff == cutoff &&
                      static_cast<int>(cached.assign.size()) == nCells;
    if (same) {
      assign = cached.assign;
    } else {
      std::vector<std::uint64_t> weight(static_cast<std::size_t>(nCells), 0);
      for (int c = 0; c < nCells; ++c) {
        const int n = cellStart[c + 1] - cellStart[c];
        if (n > 0) {
          weight[static_cast<std::size_t>(ourToLc(c, ncx, ncy, ncz))] =
              static_cast<std::uint64_t>(n);
        }
      }
      const auto cut0 = Clock::now();
      if (lc_partition_weights(nxyz, weight.data(), static_cast<std::size_t>(nCells),
                               static_cast<std::size_t>(team), 2, 0.0, assign.data()) != 0) {
        return false;
      }
      if (profileOn()) {
        std::fprintf(stderr, "rcb_ms %.3f cells %d\n", msSince(cut0), nCells);
      }
      cached.ncx = ncx;
      cached.ncy = ncy;
      cached.ncz = ncz;
      cached.team = team;
      cached.lx = len[0];
      cached.ly = len[1];
      cached.lz = len[2];
      cached.cutoff = cutoff;
      cached.assign = assign;
    }
  }
  (void)cellOfSubset;
  (void)subset;
  bags.assign(static_cast<std::size_t>(team), {});
  if (directRows == nullptr) {
    const std::size_t guess =
        static_cast<std::size_t>(nSubset) * 8 / static_cast<std::size_t>(team) + 64;
    for (auto &bag : bags) {
      bag.reserve(guess);
    }
  }
  if (directRows == nullptr) {
    deg.assign(static_cast<std::size_t>(team) * static_cast<std::size_t>(nop), 0);
  } else {
    deg.clear();
    if (static_cast<int>(directRows->size()) != nop) {
      directRows->assign(static_cast<std::size_t>(nop), {});
      for (auto &row : *directRows) {
        row.reserve(8);
      }
    }
  }
  const int rx = static_cast<int>(hw[0]);
  const int ry = static_cast<int>(hw[1]);
  const int rz = static_cast<int>(hw[2]);
  const bool near = rx == 1 && ry == 1 && rz == 1;
  double shx[27], shy[27], shz[27];
  fillOrthoShift(len[0], len[1], len[2], shx, shy, shz);
  int badTeam = 0;
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel num_threads(team)
#endif
  {
    int tid = 0;
    int nt = 1;
#ifdef SEAMS_HAS_OPENMP
    tid = omp_get_thread_num();
    nt = omp_get_num_threads();
#endif
    if (nt != team) {
#ifdef SEAMS_HAS_OPENMP
#pragma omp atomic write
#endif
      badTeam = 1;
    } else {
      errors.run([&] {
        const int nyz = ncy * ncz;
        const auto block0 = Clock::now();
        std::vector<int> owned;
        owned.reserve(static_cast<std::size_t>(nCells) / static_cast<std::size_t>(team) + 16);
        for (int c = 0; c < nCells; ++c) {
          if (cellStart[c] == cellStart[c + 1]) {
            continue;
          }
          if (assign[static_cast<std::size_t>(ourToLc(c, ncx, ncy, ncz))] == tid) {
            owned.push_back(c);
          }
        }
        // 2 = owned, 1 = halo painted while walking the owned stencil, 0 = outside.
        std::vector<char> mark(static_cast<std::size_t>(nCells), 0);
        for (int c : owned) {
          mark[static_cast<std::size_t>(c)] = 2;
        }
        std::vector<int> halo;
        halo.reserve(owned.size());
        auto paint = [&](int nc) {
          if (mark[static_cast<std::size_t>(nc)] != 0) {
            return;
          }
          mark[static_cast<std::size_t>(nc)] = 1;
          if (cellStart[nc] != cellStart[nc + 1]) {
            halo.push_back(nc);
          }
        };
        for (int c : owned) {
          const int cz = c % ncz;
          const int cy = (c / ncz) % ncy;
          const int cx = c / nyz;
          for (int ox = -rx; ox <= rx; ++ox) {
            int nx = cx + ox;
            while (nx < 0) {
              nx += ncx;
            }
            while (nx >= ncx) {
              nx -= ncx;
            }
            for (int oy = -ry; oy <= ry; ++oy) {
              int ny = cy + oy;
              while (ny < 0) {
                ny += ncy;
              }
              while (ny >= ncy) {
                ny -= ncy;
              }
              const int row = nx * ncy + ny;
              for (int oz = -rz; oz <= rz; ++oz) {
                if (ox == 0 && oy == 0 && oz == 0) {
                  continue;
                }
                int nz = cz + oz;
                while (nz < 0) {
                  nz += ncz;
                }
                while (nz >= ncz) {
                  nz -= ncz;
                }
                paint(row * ncz + nz);
              }
            }
          }
        }
        std::vector<int> begin(static_cast<std::size_t>(nCells), 0);
        std::vector<int> end(static_cast<std::size_t>(nCells), 0);
        int total = 0;
        auto take = [&](int c) {
          const int n = cellStart[c + 1] - cellStart[c];
          begin[static_cast<std::size_t>(c)] = total;
          total += n;
          end[static_cast<std::size_t>(c)] = total;
        };
        for (int c : owned) {
          take(c);
        }
        for (int c : halo) {
          take(c);
        }
        std::vector<double> lx(static_cast<std::size_t>(total));
        std::vector<double> ly(static_cast<std::size_t>(total));
        std::vector<double> lz(static_cast<std::size_t>(total));
        std::vector<int> lid(static_cast<std::size_t>(total));
        int cursor = 0;
        auto copyCell = [&](int c) {
          for (int s = cellStart[c]; s < cellStart[c + 1]; ++s, ++cursor) {
            const std::size_t u = static_cast<std::size_t>(cursor);
            lx[u] = x[s];
            ly[u] = y[s];
            lz[u] = z[s];
            lid[u] = ids[s];
          }
        };
        for (int c : owned) {
          copyCell(c);
        }
        for (int c : halo) {
          copyCell(c);
        }
        const double *xs = lx.data();
        const double *ys = ly.data();
        const double *zs = lz.data();
        const int *id = lid.data();
        thread_local std::vector<PairDir> tlsBag;
        auto &bag = directRows == nullptr ? bags[static_cast<std::size_t>(tid)] : tlsBag;
        bag.clear();
        if (bag.capacity() < static_cast<std::size_t>(std::max(total, 1)) * 4) {
          bag.reserve(static_cast<std::size_t>(std::max(total, 1)) * 4);
        }
        int *mine = directRows == nullptr
                        ? deg.data() + static_cast<std::size_t>(tid) * static_cast<std::size_t>(nop)
                        : nullptr;
        const auto search0 = Clock::now();
        struct Nbr {
          int begin;
          int end;
          double sx, sy, sz;
          // 0 same cell (larger local slot writes both rows), 1 owned forward
          // cell (this side writes both rows), 2 ghost (this side writes its row).
          char rel;
        };
        std::vector<Nbr> wide;
        for (int c : owned) {
          const int b = begin[static_cast<std::size_t>(c)];
          const int e = end[static_cast<std::size_t>(c)];
          const int cz = c % ncz;
          const int cy = (c / ncz) % ncy;
          const int cx = c / nyz;
          Nbr nbr[27];
          int nn = 0;
          if (near) {
            for (int ox = -1; ox <= 1; ++ox) {
              int nx = cx + ox;
              int ix = 0;
              if (nx >= ncx) {
                nx -= ncx;
                ix = 1;
              } else if (nx < 0) {
                nx += ncx;
                ix = -1;
              }
              for (int oy = -1; oy <= 1; ++oy) {
                int ny = cy + oy;
                int iy = 0;
                if (ny >= ncy) {
                  ny -= ncy;
                  iy = 1;
                } else if (ny < 0) {
                  ny += ncy;
                  iy = -1;
                }
                const int row = nx * ncy + ny;
                for (int oz = -1; oz <= 1; ++oz) {
                  int nz = cz + oz;
                  int iz = 0;
                  if (nz >= ncz) {
                    nz -= ncz;
                    iz = 1;
                  } else if (nz < 0) {
                    nz += ncz;
                    iz = -1;
                  }
                  const int nc = row * ncz + nz;
                  const int nb = begin[static_cast<std::size_t>(nc)];
                  const int ne = end[static_cast<std::size_t>(nc)];
                  if (nb == ne) {
                    continue;
                  }
                  const bool ownedNbr = mark[static_cast<std::size_t>(nc)] == 2;
                  const bool backward = oz < 0 || (oz == 0 && oy < 0) || (oz == 0 && oy == 0 && ox < 0);
                  if (ownedNbr && backward) {
                    continue;
                  }
                  const int k = (ix + 1) * 9 + (iy + 1) * 3 + (iz + 1);
                  char rel = 2;
                  if (ownedNbr) {
                    rel = (ox == 0 && oy == 0 && oz == 0) ? 0 : 1;
                  }
                  nbr[nn++] = {nb, ne, shx[k], shy[k], shz[k], rel};
                }
              }
            }
          } else {
            wide.clear();
            for (int ox = -rx; ox <= rx; ++ox) {
              int nx = cx + ox;
              int ix = 0;
              while (nx < 0) {
                nx += ncx;
                --ix;
              }
              while (nx >= ncx) {
                nx -= ncx;
                ++ix;
              }
              for (int oy = -ry; oy <= ry; ++oy) {
                int ny = cy + oy;
                int iy = 0;
                while (ny < 0) {
                  ny += ncy;
                  --iy;
                }
                while (ny >= ncy) {
                  ny -= ncy;
                  ++iy;
                }
                for (int oz = -rz; oz <= rz; ++oz) {
                  int nz = cz + oz;
                  int iz = 0;
                  while (nz < 0) {
                    nz += ncz;
                    --iz;
                  }
                  while (nz >= ncz) {
                    nz -= ncz;
                    ++iz;
                  }
                  const int nc = (nx * ncy + ny) * ncz + nz;
                  const int nb = begin[static_cast<std::size_t>(nc)];
                  const int ne = end[static_cast<std::size_t>(nc)];
                  if (nb == ne) {
                    continue;
                  }
                  wide.push_back({nb, ne, static_cast<double>(ix) * len[0],
                                  static_cast<double>(iy) * len[1], static_cast<double>(iz) * len[2],
                                  2});
                  nn = static_cast<int>(wide.size());
                }
              }
            }
          }
          for (int i = b; i < e; ++i) {
            const int ii = id[static_cast<std::size_t>(i)];
            const double xi = xs[static_cast<std::size_t>(i)];
            const double yi = ys[static_cast<std::size_t>(i)];
            const double zi = zs[static_cast<std::size_t>(i)];
            const Nbr *span = near ? nbr : wide.data();
            const int nspan = near ? nn : static_cast<int>(wide.size());
            for (int t = 0; t < nspan; ++t) {
              const Nbr nb = span[t];
              for (int j = nb.begin; j < nb.end; ++j) {
                if (nb.rel == 0 && j <= i) {
                  continue;
                }
                const double dxv = xi - xs[static_cast<std::size_t>(j)] - nb.sx;
                const double dyv = yi - ys[static_cast<std::size_t>(j)] - nb.sy;
                const double dzv = zi - zs[static_cast<std::size_t>(j)] - nb.sz;
                if (dxv * dxv + dyv * dyv + dzv * dzv >= rc2) {
                  continue;
                }
                const int jj = id[static_cast<std::size_t>(j)];
                if (jj == ii) {
                  continue;
                }
                if (nb.rel == 2) {
                  bag.push_back({ii, jj});
                  if (mine != nullptr) {
                    mine[ii]++;
                  }
                } else {
                  bag.push_back({ii, jj});
                  bag.push_back({jj, ii});
                  if (mine != nullptr) {
                    mine[ii]++;
                    mine[jj]++;
                  }
                }
              }
            }
          }
        }
        if (directRows != nullptr) {
          const auto commit0 = Clock::now();
          std::vector<int> start(static_cast<std::size_t>(nop) + 1, 0);
          for (const PairDir &p : bag) {
            start[static_cast<std::size_t>(p.a) + 1]++;
          }
          for (int i = 0; i < nop; ++i) {
            start[static_cast<std::size_t>(i) + 1] += start[static_cast<std::size_t>(i)];
          }
          std::vector<int> neigh(bag.size());
          std::vector<int> slot = start;
          for (const PairDir &p : bag) {
            neigh[static_cast<std::size_t>(slot[static_cast<std::size_t>(p.a)]++)] = p.b;
          }
          for (int c : owned) {
            for (int s = begin[static_cast<std::size_t>(c)]; s < end[static_cast<std::size_t>(c)]; ++s) {
              const int ii = id[static_cast<std::size_t>(s)];
              auto &row = (*directRows)[static_cast<std::size_t>(ii)];
              if (indexToID != nullptr && indexToID[static_cast<std::size_t>(ii)] == -1) {
                row.clear();
                continue;
              }
              const int a = start[static_cast<std::size_t>(ii)];
              const int b = start[static_cast<std::size_t>(ii) + 1];
              if (b - a > 1) {
                sortRow(neigh.data() + a, b - a);
              }
              thread_local std::vector<int> tmp;
              tmp.clear();
              int prev = -1;
              for (int k = a; k < b; ++k) {
                const int jj = neigh[static_cast<std::size_t>(k)];
                if (jj == prev) {
                  continue;
                }
                prev = jj;
                if (indexToID != nullptr && indexToID[static_cast<std::size_t>(jj)] == -1) {
                  continue;
                }
                tmp.push_back(indexToID != nullptr ? indexToID[static_cast<std::size_t>(jj)] : jj);
              }
              const int nwrite = static_cast<int>(tmp.size()) + 1;
              if (static_cast<int>(row.capacity()) < nwrite) {
                row.reserve(static_cast<std::size_t>(nwrite));
              }
              row.resize(static_cast<std::size_t>(nwrite));
              row[0] = indexToID != nullptr ? indexToID[static_cast<std::size_t>(ii)] : ii;
              for (int k = 0; k < static_cast<int>(tmp.size()); ++k) {
                row[static_cast<std::size_t>(k + 1)] = tmp[static_cast<std::size_t>(k)];
              }
            }
          }
          if (profileOn() && tid == 0) {
            std::fprintf(stderr, "commit_ms %.3f\n", msSince(commit0));
          }
          bag.clear();
        }
        if (profileOn() && tid == 0) {
          std::fprintf(stderr,
                       "block_ms %.3f search_ms %.3f owned_cells %zu halo_cells %zu local %d\n",
                       msSince(block0) - msSince(search0), msSince(search0), owned.size(), halo.size(),
                       total);
        }
      });
    }
  }
  errors.rethrow();
  return badTeam == 0;
}

bool orthoFullCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> *subset, double rcutoff, std::vector<int> &offsets,
    std::vector<int> &cols, bool half, std::vector<std::vector<int>> *directRows,
    const int *indexToID, bool *wroteRows, bool branchy) {
  const int nop = yCloud.nop;
  if (nop < 0 || !(rcutoff > 0.0)) {
    return false;
  }
  if (yCloud.box.size() >= 6) {
    return tiltFullCsr(yCloud, subset, rcutoff, offsets, cols, half, branchy);
  }
  if (yCloud.box.size() != 3) {
    return false;
  }
  const double len[3] = {yCloud.box[0], yCloud.box[1], yCloud.box[2]};
  if (!(len[0] > 0.0 && len[1] > 0.0 && len[2] > 0.0)) {
    return false;
  }
  // Every minimum image is strictly inside this cutoff, so the list is
  // the complete pair set. That set does not fit in a 32-bit offset.
  if (nop > 1) {
    const double maxImage =
        0.5 * std::sqrt(len[0] * len[0] + len[1] * len[1] + len[2] * len[2]);
    if (rcutoff > maxImage) {
      const std::int64_t pairs = half ? std::int64_t{nop} * (nop - 1) / 2
                                      : std::int64_t{nop} * (nop - 1);
      if (pairs > std::numeric_limits<int>::max()) {
        return false;
      }
    }
  }
  const double origin[3] = {
      yCloud.boxLow.size() > 0 ? yCloud.boxLow[0] : 0.0,
      yCloud.boxLow.size() > 1 ? yCloud.boxLow[1] : 0.0,
      yCloud.boxLow.size() > 2 ? yCloud.boxLow[2] : 0.0};
  const int nSubset = subset == nullptr ? nop : static_cast<int>(subset->size());
  // Eight threads lose to one thread below this size. A 1000-molecule
  // ring census was slower with a team than without one.
  struct SerialBelow {
    int saved = 1;
    bool on = false;
    explicit SerialBelow(int n) {
#ifdef SEAMS_HAS_OPENMP
      if (n < 2048 && !omp_in_parallel()) {
        saved = std::max(1, omp_get_max_threads());
        if (saved > 1) {
          omp_set_num_threads(1);
          on = true;
        }
      }
#else
      (void)n;
#endif
    }
    ~SerialBelow() {
#ifdef SEAMS_HAS_OPENMP
      if (on) {
        omp_set_num_threads(saved);
      }
#endif
    }
  } serialBelow(nSubset);
  auto emptyRows = [&]() {
    offsets.assign(static_cast<std::size_t>(nop) + 1, 0);
    cols.clear();
  };
  if (nop == 0 || nSubset == 0) {
    emptyRows();
    return true;
  }
  if (subset != nullptr) {
    for (int k = 0; k < nSubset; ++k) {
      const int id = (*subset)[static_cast<std::size_t>(k)];
      if (id < 0 || id >= nop) {
        emptyRows();
        return false;
      }
    }
  }

  int ncell[3] = {chooseCount(len[0], rcutoff), chooseCount(len[1], rcutoff),
                  chooseCount(len[2], rcutoff)};
  while (static_cast<long>(ncell[0]) * ncell[1] * ncell[2] > kMaxCells) {
    int *which = &ncell[0];
    if (ncell[1] > *which) {
      which = &ncell[1];
    }
    if (ncell[2] > *which) {
      which = &ncell[2];
    }
    if (*which <= 1) {
      break;
    }
    --(*which);
  }
  const int reach[3] = {reachOf(len[0], ncell[0], rcutoff),
                        reachOf(len[1], ncell[1], rcutoff),
                        reachOf(len[2], ncell[2], rcutoff)};
  // Same bound as the tilted list: two cells keep a single image.
  const bool fast = reach[0] == 1 && reach[1] == 1 && reach[2] == 1 &&
                    ncell[0] >= 2 && ncell[1] >= 2 && ncell[2] >= 2;
  const int nCells = ncell[0] * ncell[1] * ncell[2];
  const double rc2 = rcutoff * rcutoff;

#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  const int maxThreads = std::max(1, omp_get_max_threads());
#else
  const int maxThreads = 1;
#endif
  Scratch local;
#ifdef SEAMS_HAS_OPENMP
  const bool nested = omp_in_parallel();
#else
  const bool nested = false;
#endif
  // An unsized Rayon pool keeps a worker on every cpu. Size it to this
  // OpenMP width before the stencil so those workers are not a second team.
  // Inside a live team the pool stays at one: the team already owns the cpus.
  lc_set_threads(nested ? 1 : seams::poolWidth(maxThreads));
  Scratch &sc = nested ? local : scratch();
  auto grow = [](auto &v, std::size_t n) {
    if (v.size() < n) {
      v.resize(n);
    }
  };
  const std::size_t nPacked = static_cast<std::size_t>(nSubset);
  grow(sc.px, nPacked);
  grow(sc.py, nPacked);
  grow(sc.pz, nPacked);
  grow(sc.xs, nPacked);
  grow(sc.ys, nPacked);
  grow(sc.zs, nPacked);
  grow(sc.cellOf, nPacked);
  grow(sc.ids, nPacked);
  grow(sc.slotOf, static_cast<std::size_t>(nop));
  // The scatter keeps the atoms of a cell in ascending input order for
  // any split of the input into contiguous chunks, so the chunk counts
  // follow the team (seams::team::parts) without changing the list. Each
  // bin chunk has its own histogram row.
  auto parts = [](long long items, long long grain, long long most) {
    return static_cast<int>(std::clamp<long long>(items / grain, 1, most));
  };
  const int width = seams::team::width();
  const int spread = seams::team::parts(width);
  const int binChunks = parts(nSubset, 4096, spread);
  const int cellRanges = parts(nCells, 2048, spread);
  const int rowRanges = parts(nop, 4096, spread);
  grow(sc.part, static_cast<std::size_t>(std::max(cellRanges, rowRanges)));
  // Every entry of cellStart and of each chunk's histogram row is written
  // inside the team, so neither is cleared here.
  grow(sc.cellStart, static_cast<std::size_t>(nCells) + 1);
  grow(sc.hist, static_cast<std::size_t>(binChunks) * static_cast<std::size_t>(nCells));
  const int nCols = ncell[0] * ncell[1];
  // A pair across a part edge is tested from both sides.
  const int pairParts = std::clamp(spread, 1, std::max(1, nCols));
  auto span = [](int items, int chunk, int count, int &lo, int &hi) {
    lo = static_cast<int>(static_cast<long long>(items) * chunk / count);
    hi = static_cast<int>(static_cast<long long>(items) * (chunk + 1) / count);
  };
  const double invLen[3] = {1.0 / len[0], 1.0 / len[1], 1.0 / len[2]};
  double shx[27], shy[27], shz[27];
  fillOrthoShift(len[0], len[1], len[2], shx, shy, shz);
  if (fast) {
    grow(sc.stash, nPacked * static_cast<std::size_t>(kSlotRow));
    grow(sc.slotCount, nPacked);
    grow(sc.counts, static_cast<std::size_t>(nop));
    offsets.resize(static_cast<std::size_t>(nop) + 1);
  }
  int *stash = fast ? &sc.stash[0].v : nullptr;
  int *slotCount = fast ? &sc.slotCount[0].v : nullptr;
  std::atomic<int> longest{0};
  int nnz = 0;
  bool tooMany = false;
  const auto tBin = Clock::now();
  auto tCount = tBin;
  auto tPrefix = tBin;
  auto tFill = tBin;
  enum Stage { Count, Sum, Scan, Scatter, Pairs, Degree, Total, Fill };
  std::vector<std::size_t> stages = {
      static_cast<std::size_t>(binChunks), static_cast<std::size_t>(cellRanges),
      static_cast<std::size_t>(cellRanges), static_cast<std::size_t>(binChunks)};
  if (fast) {
    stages.insert(stages.end(), {static_cast<std::size_t>(pairParts),
                                 static_cast<std::size_t>(rowRanges), 1,
                                 static_cast<std::size_t>(rowRanges)});
  }
  seams::team::run(stages, [&](std::size_t stage, std::size_t chunk, int) {
    if (stage == Pairs && chunk == 0) {
      tCount = Clock::now();
    }
    const int c = static_cast<int>(chunk);
    int lo = 0;
    int hi = 0;
    switch (static_cast<Stage>(stage)) {
    case Count: {
      int *hist = sc.hist.data() + static_cast<std::size_t>(c) * static_cast<std::size_t>(nCells);
      std::fill(hist, hist + nCells, 0);
      if (subset != nullptr) {
        span(nop, c, binChunks, lo, hi);
        for (int i = lo; i < hi; ++i) {
          sc.slotOf[static_cast<std::size_t>(i)].v = -1;
        }
      }
      span(nSubset, c, binChunks, lo, hi);
      for (int k = lo; k < hi; ++k) {
        const int id = subset == nullptr ? k : (*subset)[static_cast<std::size_t>(k)];
        const auto &p = yCloud.pts[static_cast<std::size_t>(id)];
        const double coord[3] = {p.x, p.y, p.z};
        int cxyz[3];
        double wrapped[3];
        for (int d = 0; d < 3; ++d) {
          double f = (coord[d] - origin[d]) * invLen[d];
          // Coordinates already inside the box skip the floor. A value on the
          // far boundary is the same cell as the origin under periodic wrap.
          if (!(f >= 0.0 && f < 1.0)) {
            f -= std::floor(f);
            if (!(f < 1.0)) {
              f = 0.0;
            }
          }
          int cell = static_cast<int>(f * static_cast<double>(ncell[d]));
          if (cell >= ncell[d]) {
            cell = ncell[d] - 1;
          }
          if (cell < 0) {
            cell = 0;
          }
          cxyz[d] = cell;
          wrapped[d] = origin[d] + f * len[d];
        }
        const int cid = (cxyz[0] * ncell[1] + cxyz[1]) * ncell[2] + cxyz[2];
        sc.cellOf[static_cast<std::size_t>(k)] = cid;
        sc.px[static_cast<std::size_t>(k)].v = wrapped[0];
        sc.py[static_cast<std::size_t>(k)].v = wrapped[1];
        sc.pz[static_cast<std::size_t>(k)].v = wrapped[2];
        ++hist[cid];
      }
      break;
    }
    case Sum: {
      span(nCells, c, cellRanges, lo, hi);
      long long sum = 0;
      for (int b = 0; b < binChunks; ++b) {
        const int *hist = sc.hist.data() + static_cast<std::size_t>(b) * static_cast<std::size_t>(nCells);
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
          int &h = sc.hist[static_cast<std::size_t>(b) * static_cast<std::size_t>(nCells) +
                           static_cast<std::size_t>(cell)];
          const int take = h;
          h = acc;
          acc += take;
        }
      }
      if (c == cellRanges - 1) {
        sc.cellStart[static_cast<std::size_t>(nCells)] = acc;
      }
      break;
    }
    case Scatter: {
      int *hist = sc.hist.data() + static_cast<std::size_t>(c) * static_cast<std::size_t>(nCells);
      span(nSubset, c, binChunks, lo, hi);
      for (int k = lo; k < hi; ++k) {
        const int cid = sc.cellOf[static_cast<std::size_t>(k)];
        const int slot = hist[cid]++;
        const int id = subset == nullptr ? k : (*subset)[static_cast<std::size_t>(k)];
        sc.ids[static_cast<std::size_t>(slot)] = id;
        sc.slotOf[static_cast<std::size_t>(id)].v = slot;
        sc.xs[static_cast<std::size_t>(slot)].v = sc.px[static_cast<std::size_t>(k)].v;
        sc.ys[static_cast<std::size_t>(slot)].v = sc.py[static_cast<std::size_t>(k)].v;
        sc.zs[static_cast<std::size_t>(slot)].v = sc.pz[static_cast<std::size_t>(k)].v;
      }
      break;
    }
    case Pairs: {
      // Each part takes the cell columns of an even share of the slots
      // and writes only those rows.
      const double *x = &sc.xs[0].v;
      const double *y = &sc.ys[0].v;
      const double *z = &sc.zs[0].v;
      int k0 = 0;
      int k1 = nCols;
      slotBalancedColumns(sc.cellStart.data(), nCols, ncell[2], c, pairParts, k0, k1);
      const int most =
          half ? pairedRows<true>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                                  ncell[2], shx, shy, shz, rc2, k0, k1, slotCount, stash, branchy)
               : pairedRows<false>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0],
                                   ncell[1], ncell[2], shx, shy, shz, rc2, k0, k1, slotCount,
                                   stash, branchy);
      int seen = longest.load(std::memory_order_relaxed);
      while (most > seen && !longest.compare_exchange_weak(seen, most, std::memory_order_relaxed)) {
      }
      break;
    }
    case Degree: {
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
      tPrefix = Clock::now();
      long long total = 0;
      for (int r = 0; r < rowRanges; ++r) {
        total += sc.part[static_cast<std::size_t>(r)].v;
      }
      // Same bound as prefixCounts: the offsets are 32-bit.
      tooMany = total > std::numeric_limits<int>::max();
      nnz = tooMany ? 0 : static_cast<int>(total);
      offsets[static_cast<std::size_t>(nop)] = nnz;
      cols.resize(static_cast<std::size_t>(nnz));
      tFill = Clock::now();
      break;
    }
    case Fill: {
      if (tooMany) {
        break;
      }
      // A row longer than the stash is filled by a second walk.
      const bool overflow = longest.load(std::memory_order_relaxed) > kSlotRow - 1;
      span(nop, c, rowRanges, lo, hi);
      long long run = 0;
      for (int r = 0; r < c; ++r) {
        run += sc.part[static_cast<std::size_t>(r)].v;
      }
      int *out = cols.data();
      for (int i = lo; i < hi; ++i) {
        offsets[static_cast<std::size_t>(i)] = static_cast<int>(run);
        const int deg = sc.counts[static_cast<std::size_t>(i)];
        if (!overflow && deg > 0) {
          const int *src = stash + static_cast<std::size_t>(sc.slotOf[static_cast<std::size_t>(i)].v) *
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
  if (!fast) {
    phase().bin = msSince(tBin);
  } else {
    phase().bin = std::chrono::duration<double, std::milli>(tCount - tBin).count();
    phase().count = std::chrono::duration<double, std::milli>(tPrefix - tCount).count();
  }
  phase().threads = width;
  phase().n = nSubset;

  const double *x = &sc.xs[0].v;
  const double *y = &sc.ys[0].v;
  const double *z = &sc.zs[0].v;

  if (!fast) {
    const auto tSafe = Clock::now();
    offsets.assign(static_cast<std::size_t>(nop) + 1, 0);
    cols.clear();
    sc.counts.assign(static_cast<std::size_t>(nop), 0);
    passSafe<false>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                    ncell[2], reach[0], reach[1], reach[2], len[0], len[1], len[2], rc2,
                    sc.counts.data(), nullptr, nullptr, half);
    phase().count = msSince(tSafe);
    const auto tScan = Clock::now();
    if (!seams::prefixCounts(sc.counts.data(), nop, offsets)) {
      return false;
    }
    const int total = offsets[static_cast<std::size_t>(nop)];
    cols.resize(static_cast<std::size_t>(total));
    phase().prefix = msSince(tScan);
    phase().pairs = total;
    const auto tWalk = Clock::now();
    if (total > 0) {
      passSafe<true>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                     ncell[2], reach[0], reach[1], reach[2], len[0], len[1], len[2], rc2,
                     nullptr, offsets.data(), cols.data(), half);
    }
    phase().fill = msSince(tWalk);
    publishProfile();
    return true;
  }
  if (tooMany) {
    return false;
  }
  phase().prefix = std::chrono::duration<double, std::milli>(tFill - tPrefix).count();
  phase().pairs = nnz;
  if (longest.load(std::memory_order_relaxed) > kSlotRow - 1 && nnz > 0) {
    if (half) {
      passFast<true, true>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                           ncell[2], shx, shy, shz, rc2, nullptr, offsets.data(), cols.data(),
                           branchy);
    } else {
      passFast<true, false>(x, y, z, sc.ids.data(), sc.cellStart.data(), ncell[0], ncell[1],
                            ncell[2], shx, shy, shz, rc2, nullptr, offsets.data(), cols.data(),
                            branchy);
    }
  }
  phase().fill = msSince(tFill);
  publishProfile();
  return true;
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
    : cutoff_(cutoff), skin_(skin) {}

bool nneigh::CutoffSkin::moved(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) const {
  if (!have_ || nop_ != yCloud.nop || static_cast<int>(x0_.size()) != yCloud.nop) {
    return true;
  }
  if (yCloud.box.size() != box0_.size() || yCloud.boxLow.size() != boxLow0_.size()) {
    return true;
  }
  for (std::size_t k = 0; k < yCloud.boxLow.size(); ++k) {
    if (std::fabs(yCloud.boxLow[k] - boxLow0_[k]) > 0.5 * skin_) {
      return true;
    }
  }
  const double trigger = 0.5 * skin_;
  for (std::size_t k = 0; k < yCloud.box.size(); ++k) {
    if (std::fabs(yCloud.box[k] - box0_[k]) > trigger) {
      return true;
    }
  }
  const gen::FracBox frame = gen::makeFracBox(yCloud);
  const double triggerSq = trigger * trigger;
  for (int i = 0; i < yCloud.nop; ++i) {
    if (subset_ != nullptr) {
      // A subset change is handled by the caller comparing pointers.
    }
    const auto &p = yCloud.pts[static_cast<std::size_t>(i)];
    const auto dr = gen::fracDelta(frame, p.x, p.y, p.z, x0_[static_cast<std::size_t>(i)],
                                   y0_[static_cast<std::size_t>(i)],
                                   z0_[static_cast<std::size_t>(i)]);
    if (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2] > triggerSq) {
      return true;
    }
  }
  return false;
}

void nneigh::CutoffSkin::filter(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  const int nop = yCloud.nop;
  const double rc2 = cutoff_ * cutoff_;
  const gen::FracBox frame = gen::makeFracBox(yCloud);
  std::vector<int> counts(static_cast<std::size_t>(nop), 0);
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nop >= 256)
#endif
  for (int i = 0; i < nop; ++i) {
    errors.run([&] {
      int n = 0;
      const int a = wideOff_[static_cast<std::size_t>(i)];
      const int b = wideOff_[static_cast<std::size_t>(i) + 1];
      for (int k = a; k < b; ++k) {
        const int j = wideCols_[static_cast<std::size_t>(k)];
        if (j < 0 || j >= nop || j == i) {
          continue;
        }
        if (half_ && j < i) {
          continue;
        }
        if (gen::periodicDistSq(frame, yCloud, i, j) < rc2) {
          ++n;
        }
      }
      counts[static_cast<std::size_t>(i)] = n;
    });
  }
  errors.rethrow();
  offsets_.assign(static_cast<std::size_t>(nop) + 1, 0);
  for (int i = 0; i < nop; ++i) {
    offsets_[static_cast<std::size_t>(i) + 1] =
        offsets_[static_cast<std::size_t>(i)] + counts[static_cast<std::size_t>(i)];
  }
  cols_.resize(static_cast<std::size_t>(offsets_[static_cast<std::size_t>(nop)]));
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nop >= 256)
#endif
  for (int i = 0; i < nop; ++i) {
    errors.run([&] {
      int slot = offsets_[static_cast<std::size_t>(i)];
      const int a = wideOff_[static_cast<std::size_t>(i)];
      const int b = wideOff_[static_cast<std::size_t>(i) + 1];
      for (int k = a; k < b; ++k) {
        const int j = wideCols_[static_cast<std::size_t>(k)];
        if (j < 0 || j >= nop || j == i || (half_ && j < i)) {
          continue;
        }
        if (gen::periodicDistSq(frame, yCloud, i, j) < rc2) {
          cols_[static_cast<std::size_t>(slot++)] = j;
        }
      }
      const int n = slot - offsets_[static_cast<std::size_t>(i)];
      std::sort(cols_.begin() + offsets_[static_cast<std::size_t>(i)],
                cols_.begin() + offsets_[static_cast<std::size_t>(i)] + n);
    });
  }
  errors.rethrow();
}

bool nneigh::CutoffSkin::update(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> *subset, bool half) {
  const bool sameSubset = subset_ == subset;
  const bool sameHalf = !have_ || half_ == half;
  half_ = half;
  reused_ = have_ && sameSubset && sameHalf && !moved(yCloud);
  if (!reused_) {
    if (!orthoFullCsr(yCloud, subset, cutoff_ + skin_, wideOff_, wideCols_, half_)) {
      have_ = false;
      offsets_.clear();
      cols_.clear();
      return false;
    }
    x0_.resize(static_cast<std::size_t>(yCloud.nop));
    y0_.resize(static_cast<std::size_t>(yCloud.nop));
    z0_.resize(static_cast<std::size_t>(yCloud.nop));
    for (int i = 0; i < yCloud.nop; ++i) {
      x0_[static_cast<std::size_t>(i)] = yCloud.pts[static_cast<std::size_t>(i)].x;
      y0_[static_cast<std::size_t>(i)] = yCloud.pts[static_cast<std::size_t>(i)].y;
      z0_[static_cast<std::size_t>(i)] = yCloud.pts[static_cast<std::size_t>(i)].z;
    }
    box0_ = yCloud.box;
    boxLow0_ = yCloud.boxLow;
    nop_ = yCloud.nop;
    subset_ = subset;
    have_ = true;
  }
  filter(yCloud);
  return true;
}

} // namespace nneigh
