#include <domain.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#include <linkcell.h>

#include <franzblau.hpp>
#include <generic.hpp>
#include <neighbours.hpp>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace seams::domain {
namespace {

// Fewer rows or rings than this are not worth waking a team for
constexpr int kParallelMin = 4096;

//! Grid cell along one axis of a fractional coordinate
int cellAlong(double s, int n) {
  if (n <= 0) {
    return 0;
  }
  double f = s - std::floor(s);
  if (!(f >= 0.0)) {
    f = 0.0;
  }
  const double scaled = f * static_cast<double>(n);
  if (!(scaled < static_cast<double>(n))) {
    return n - 1;
  }
  return static_cast<int>(scaled);
}

//! Mixes one word into a hash. A product with an odd number moves a difference
//! only to higher bits, and the sign of a number is the highest one. The shift
//! brings it down again, where the next product spreads it.
std::uint64_t mixed(std::uint64_t h, std::uint64_t word) {
  h = (h ^ word) * 0x9e3779b97f4a7c15ull;
  return h ^ (h >> 32);
}

std::uint64_t mixedReal(std::uint64_t h, double value) {
  return mixed(h, std::bit_cast<std::uint64_t>(value));
}

//! Hash of the positions and the cell of a frame
std::uint64_t cloudKey(const Cloud &cloud) {
  // One chain for each coordinate, since a product waits for the one before it
  std::uint64_t x = 1;
  std::uint64_t y = 2;
  std::uint64_t z = 3;
  for (const auto &p : cloud.pts) {
    x = mixedReal(x, p.x);
    y = mixedReal(y, p.y);
    z = mixedReal(z, p.z);
  }
  std::uint64_t h = mixed(mixed(mixed(cloud.pts.size(), x), y), z);
  h = mixed(h, static_cast<std::uint64_t>(cloud.nop));
  for (const auto *cell : {&cloud.box, &cloud.boxLow, &cloud.boxEdges}) {
    h = mixed(h, cell->size());
    for (const double v : *cell) {
      h = mixedReal(h, v);
    }
  }
  return h;
}

//! More than the rounding of a distance from a face of the cell. An atom can be
//! stored many cells away from the origin, and the tilts add to its distance.
double roundingReach(const Cloud &cloud, const gen::FracBox &box) {
  double far = std::max({box.lx, box.ly, box.lz});
  for (const auto &p : cloud.pts) {
    far = std::max({far, std::fabs(p.x - box.ox), std::fabs(p.y - box.oy),
                    std::fabs(p.z - box.oz)});
  }
  const double tilt = (1.0 + std::fabs(box.xy) / box.ly) *
                      (1.0 + (std::fabs(box.xz) + std::fabs(box.yz)) / box.lz);
  return 1.0e-14 * far * tilt;
}

//! The periodic cells that a frame is divided into
struct Grid {
  int parts = 0; // ranks that share the cells
  double halo = 0.0;
  std::array<int, 3> cells = {0, 0, 0};

  bool operator==(const Grid &) const = default;
};

//! The cells of the latest frame, cut by the number of atoms in each
struct CountCut {
  bool ready = false;
  std::uint64_t key = 0;
  Grid grid;
  std::array<std::uint32_t, 3> reach = {0, 0, 0}; // cells on each side that the halo covers
  std::vector<int> assign;                        // rank of each cell
  std::vector<int> pointCell;                     // cell of each atom
};

CountCut gCount;

//! Cuts the cells of an orthorhombic frame, whose cloudKey() is @a frame. False
//! for a frame that linkcell does not cut.
bool buildCountCut(const Cloud &cloud, std::uint64_t frame, double halo, int parts) {
  const std::uint64_t key = mixed(mixedReal(frame, halo), static_cast<std::uint64_t>(parts));
  if (gCount.ready && gCount.key == key) {
    return true;
  }
  gCount.ready = false;
  const std::size_t n = cloud.pts.size();
  if (cloud.box.size() != 3 || !(halo > 0.0) || parts < 1 || n == 0 ||
      static_cast<std::size_t>(std::max(cloud.nop, 0)) != n) {
    return false;
  }
  const gen::FracBox box = gen::makeFracBox(cloud);
  if (!box.ok) {
    return false;
  }
  std::vector<double> xyz(3 * n);
  for (std::size_t i = 0; i < n; i++) {
    xyz[3 * i] = cloud.pts[i].x;
    xyz[3 * i + 1] = cloud.pts[i].y;
    xyz[3 * i + 2] = cloud.pts[i].z;
  }
  lc_cell cell = lc_cell_ortho(box.lx, box.ly, box.lz);
  cell.ox = box.ox;
  cell.oy = box.oy;
  cell.oz = box.oz;
  // A rounding can bring two atoms at exactly the halo into cells that are one
  // further apart. Cells of half the reach leave out more of the cell that the
  // halo ends in than whole ones.
  const double reach = halo + roundingReach(cloud, box);
  gCount.pointCell.resize(n);
  std::size_t nCells = 0;
  double width[3] = {0.0, 0.0, 0.0};
  const auto cut = [&](int *assign, std::size_t capacity) {
    return lc_mesh_cut(xyz.data(), n, &cell, reach, nullptr, 0.5 * reach,
                       static_cast<std::size_t>(parts), 2, 0.0, 0, gCount.grid.cells.data(), width,
                       assign, gCount.pointCell.data(), capacity, n, &nCells) == 0;
  };
  // Most frames have as many cells as the one before. The others ask first.
  if (gCount.assign.empty() || !cut(gCount.assign.data(), gCount.assign.size())) {
    if (!cut(nullptr, 0) || nCells == 0) {
      return false;
    }
    gCount.assign.resize(nCells);
    if (!cut(gCount.assign.data(), nCells)) {
      return false;
    }
  }
  gCount.assign.resize(nCells);
  if (lc_halo_width(reach, 1, width, gCount.reach.data()) != 0) {
    return false;
  }
  gCount.grid.parts = parts;
  gCount.grid.halo = halo;
  gCount.key = key;
  gCount.ready = true;
  return true;
}

//! For each cell of the latest cut 2 where @a assign gives it to @a rank, 1
//! where the halo of such a cell covers it, else 0
std::vector<char> cellMarks(const std::vector<int> &assign, int rank) {
  // linkcell marks points, and here each cell is one
  std::vector<int> every(assign.size());
  std::iota(every.begin(), every.end(), 0);
  std::vector<int> mark(assign.size());
  if (lc_owned_mask(gCount.grid.cells.data(), assign.data(), assign.size(), every.data(),
                    every.size(), rank, gCount.reach.data(), mark.data()) != 0) {
    throw std::runtime_error("linkcell does not mark the cells of a rank");
  }
  return std::vector<char>(mark.begin(), mark.end());
}

//! The atoms of the latest cut frame that lie in the marked cells
Share cellShare(const std::vector<int> &assign, const std::vector<char> &mark) {
  Share share;
  const int nAtoms = static_cast<int>(gCount.pointCell.size());
  for (int i = 0; i < nAtoms; i++) {
    const auto cell = static_cast<std::size_t>(gCount.pointCell[static_cast<std::size_t>(i)]);
    if (mark[cell] != 0) {
      share.local.push_back(i);
      share.owned.push_back(mark[cell] == 2 ? 1 : 0);
      share.owner.push_back(assign[cell]);
    }
  }
  return share;
}

} // namespace

std::uint64_t hilbertKey(std::uint32_t x, std::uint32_t y, std::uint32_t z,
                         int bits) {
  // Skilling, AIP Conf. Proc. 707, 381 (2004): axes to transposed index
  if (bits < 1 || bits > 32) {
    return 0;
  }
  std::uint32_t X[3] = {x, y, z};
  const std::uint32_t top = 1u << static_cast<unsigned>(bits - 1);
  for (std::uint32_t q = top; q > 1; q >>= 1) {
    const std::uint32_t p = q - 1;
    for (int i = 0; i < 3; i++) {
      if (X[i] & q) {
        X[0] ^= p;
      } else {
        const std::uint32_t t = (X[0] ^ X[i]) & p;
        X[0] ^= t;
        X[i] ^= t;
      }
    }
  }
  X[1] ^= X[0];
  X[2] ^= X[1];
  std::uint32_t t = 0;
  for (std::uint32_t q = top; q > 1; q >>= 1) {
    if (X[2] & q) {
      t ^= q - 1;
    }
  }
  for (int i = 0; i < 3; i++) {
    X[i] ^= t;
  }
  std::uint64_t key = 0;
  for (int b = bits - 1; b >= 0; b--) {
    for (int i = 0; i < 3; i++) {
      key = (key << 1) | ((X[i] >> b) & 1u);
    }
  }
  return key;
}

namespace {

// Factor nRanks into (nx, ny, nz). The product of owned/covered along each
// axis is the owned fraction of a uniform box; the most compact block wins
// a tie, which is the cut with the least surface.
struct BlockGrid {
  int n[3];
};

BlockGrid chooseGrid(int nRanks, const double w[3], double halo) {
  if (nRanks < 1) {
    return BlockGrid{{1, 1, 1}};
  }
  BlockGrid best{{1, 1, 1}};
  double bestScore = -1.0;
  double bestMin = -1.0;
  for (int nx = 1; nx <= nRanks; nx++) {
    if (nRanks % nx != 0) {
      continue;
    }
    const int nyz = nRanks / nx;
    for (int ny = 1; ny <= nyz; ny++) {
      if (nyz % ny != 0) {
        continue;
      }
      const int nz = nyz / ny;
      const int n[3] = {nx, ny, nz};
      double score = 1.0;
      double minEdge = 1.0e300;
      for (int k = 0; k < 3; k++) {
        const double edge = w[k] > 0.0 ? w[k] : 1.0;
        const double thick = edge / n[k];
        minEdge = std::min(minEdge, thick);
        const double covered = std::min(edge, thick + 2.0 * std::max(halo, 0.0));
        score *= thick / covered;
      }
      if (score > bestScore + 1.0e-12 ||
          (std::abs(score - bestScore) <= 1.0e-12 && minEdge > bestMin)) {
        bestScore = score;
        bestMin = minEdge;
        best = {{nx, ny, nz}};
      }
    }
  }
  return best;
}

void blockAt(int rank, const int n[3], int out[3]) {
  if (n[0] <= 0 || n[1] <= 0 || n[2] <= 0) {
    out[0] = out[1] = out[2] = 0;
    return;
  }
  out[0] = rank % n[0];
  out[1] = (rank / n[0]) % n[1];
  const long long span = static_cast<long long>(n[0]) * static_cast<long long>(n[1]);
  out[2] = static_cast<int>(static_cast<long long>(rank) / span);
}

// Periodic gap from fractional coordinate @a f to the half-open interval
// [a, b) on the unit circle.
double fracGap(double f, double a, double b) {
  const double width = b - a;
  if (width >= 1.0 - 1.0e-15) {
    return 0.0;
  }
  double x = f - a;
  x -= std::floor(x);
  if (x <= width) {
    return 0.0;
  }
  return std::min(x - width, 1.0 - x);
}

//! Largest sum of the squared distances from the three planes at a corner of
//! the cell, over the squared length that they are parts of. The planes across
//! a, b and c have the normals (1, -b, d), (0, 1, -c) and (0, 0, 1), and the
//! number is at most the largest row sum of the cosines between them.
double skewOf(const gen::FracBox &box) {
  const double b = box.xy / box.ly;
  const double c = box.yz / box.lz;
  const double d = b * c - box.xz / box.lz;
  const double first = box.wx / box.lx;
  const double second = box.wy / box.ly;
  const double ab = std::fabs(b + c * d) * first * second;
  const double ac = std::fabs(d) * first;
  const double bc = std::fabs(c) * second;
  const double skew = 1.0 + std::max({ab + ac, ab + bc, ac + bc});
  return skew <= 3.0 ? skew : 3.0;
}

// The cell in equal blocks along its three vectors, one block for each rank.
//
// A gap between fractions times the separation of two faces is a distance from
// the plane of a face. An atom within the reach of a block is within the reach
// of all three planes. Where they meet at right angles the squares of these
// distances add up to the square of the distance from the block. At an obtuse
// edge both planes are far from an atom that is close to the edge, and the sum
// is larger by up to skewOf(). So the atoms within the reach are among those
// that pass both tests, and at right angles they are exactly those.
class Blocks {
public:
  struct Block {
    double low[3];
    double high[3];
  };

  //! Blocks that suit a halo of @a gridHalo. A negative @a reach holds no atom.
  Blocks(const Cloud &cloud, int nRanks, double gridHalo, double reach)
      : box_(gen::makeFracBox(cloud)), width_{box_.wx, box_.wy, box_.wz},
        grid_(chooseGrid(nRanks, width_, gridHalo)) {
    if (box_.ok && reach >= 0.0) {
      rounding_ = roundingReach(cloud, box_);
      reach_ = reach + rounding_;
      sumBound_ = skewOf(box_) * reach_ * reach_;
    }
  }

  //! False for a frame without a periodic cell, which has no blocks
  bool ok() const { return box_.ok; }

  Block block(int rank) const {
    int at[3];
    blockAt(rank, grid_.n, at);
    Block out{};
    for (int k = 0; k < 3; k++) {
      out.low[k] = static_cast<double>(at[k]) / grid_.n[k];
      out.high[k] = static_cast<double>(at[k] + 1) / grid_.n[k];
    }
    return out;
  }

  std::array<double, 3> fractions(const molSys::Point<double> &p) const {
    const double c = (p.z - box_.oz) / box_.lz;
    const double b = (p.y - box_.oy - box_.yz * c) / box_.ly;
    const double a = (p.x - box_.ox - box_.xy * b - box_.xz * c) / box_.lx;
    return {a, b, c};
  }

  int owner(const std::array<double, 3> &s) const {
    return cellAlong(s[0], grid_.n[0]) +
           grid_.n[0] * (cellAlong(s[1], grid_.n[1]) + grid_.n[1] * cellAlong(s[2], grid_.n[2]));
  }

  bool within(const Block &block, const std::array<double, 3> &s) const {
    double sum = 0.0;
    for (std::size_t k = 0; k < 3; k++) {
      const double gap = fracGap(s[k], block.low[k], block.high[k]) * width_[k];
      if (!(gap <= reach_)) {
        return false;
      }
      sum += gap * gap;
    }
    return sum <= sumBound_;
  }

  //! Whether the block of one rank has room for atoms within the reach of the
  //! block of another. The same for both.
  bool near(int rank, int other) const {
    int a[3];
    int b[3];
    blockAt(rank, grid_.n, a);
    blockAt(other, grid_.n, b);
    double sum = 0.0;
    for (int k = 0; k < 3; k++) {
      const int step = std::abs(a[k] - b[k]);
      const int between = std::min(step, grid_.n[k] - step) - 1;
      const double gap = std::max(between * width_[k] / grid_.n[k] - rounding_, 0.0);
      if (!(gap <= reach_)) {
        return false;
      }
      sum += gap * gap;
    }
    return sum <= sumBound_;
  }

private:
  gen::FracBox box_;
  double width_[3];
  BlockGrid grid_;
  double rounding_ = 0.0;
  double reach_ = -1.0;
  double sumBound_ = -1.0;
};

//! Rank 0 owns the whole of a frame that is not divided
Share wholeShare(const Cloud &cloud, int rank) {
  Share share;
  if (rank == 0) {
    share.local.resize(cloud.pts.size());
    std::iota(share.local.begin(), share.local.end(), 0);
    share.owned.assign(cloud.pts.size(), 1);
    share.owner.assign(cloud.pts.size(), 0);
  }
  return share;
}

//! The atoms in the block of @a rank and those within the reach of it
Share blockShare(const Blocks &blocks, const Cloud &cloud, int rank) {
  Share share;
  const Blocks::Block mine = blocks.block(rank);
  const int nAtoms = static_cast<int>(cloud.pts.size());
  for (int i = 0; i < nAtoms; i++) {
    const auto s = blocks.fractions(cloud.pts[static_cast<std::size_t>(i)]);
    const int owner = blocks.owner(s);
    const bool owns = owner == rank;
    if (owns || blocks.within(mine, s)) {
      share.local.push_back(i);
      share.owned.push_back(owns ? 1 : 0);
      share.owner.push_back(owner);
    }
  }
  return share;
}

//! blockShare() with blocks that suit a halo of @a gridHalo, or wholeShare()
//! for one rank and for a frame that has no periodic cell to divide
Share shareWithin(const Cloud &cloud, int rank, int nRanks, double gridHalo, double reach) {
  if (rank < 0 || rank >= std::max(nRanks, 1)) {
    return {};
  }
  const Blocks blocks(cloud, nRanks, gridHalo, reach > 0.0 ? reach : -1.0);
  return nRanks > 1 && blocks.ok() ? blockShare(blocks, cloud, rank) : wholeShare(cloud, rank);
}

} // namespace

Share decompose(const Cloud &cloud, int rank, int nRanks, double halo) {
  if (nRanks > 1 && rank >= 0 && rank < nRanks &&
      buildCountCut(cloud, cloudKey(cloud), halo, nRanks)) {
    return cellShare(gCount.assign, cellMarks(gCount.assign, rank));
  }
  return shareWithin(cloud, rank, nRanks, halo, halo);
}

void markSources(const Cloud &cloud, const Share &share, double inner,
                 std::vector<char> &source) {
  source.assign(share.local.size(), 0);
  if (share.local.empty()) {
    return;
  }
  if (share.owned.size() != share.local.size() ||
      share.owner.size() != share.local.size()) {
    return;
  }
  if (inner < 0.0) {
    for (std::size_t k = 0; k < share.local.size(); k++) {
      source[k] = share.owned[k];
    }
    return;
  }
  int rank = 0;
  int nRanks = 1;
  bool sawOwned = false;
  for (std::size_t k = 0; k < share.local.size(); k++) {
    const int own = share.owner[k];
    if (own >= nRanks && own < 2147483647) {
      nRanks = own + 1;
    }
    if (share.owned[k] && own >= 0) {
      rank = own;
      sawOwned = true;
    }
  }
  if (!sawOwned) {
    return;
  }
  const Blocks blocks(cloud, nRanks, inner, inner);
  const Blocks::Block mine = blocks.block(rank);
  for (std::size_t k = 0; k < share.local.size(); k++) {
    const auto &p = cloud.pts[static_cast<std::size_t>(share.local[k])];
    source[k] = (share.owned[k] || blocks.within(mine, blocks.fractions(p))) ? 1 : 0;
  }
}

std::vector<int> haloRanks(const Share &share) {
  std::vector<int> ranks;
  if (share.owned.size() != share.local.size() ||
      share.owner.size() != share.local.size()) {
    return ranks;
  }
  ranks.reserve(share.local.size());
  for (std::size_t k = 0; k < share.local.size(); k++) {
    if (!share.owned[k]) {
      ranks.push_back(share.owner[k]);
    }
  }
  std::sort(ranks.begin(), ranks.end());
  ranks.erase(std::unique(ranks.begin(), ranks.end()), ranks.end());
  return ranks;
}

Cloud subCloud(const Cloud &cloud, const std::vector<int> &atoms) {
  Cloud out;
  out.currentFrame = cloud.currentFrame;
  molSys::copyCell(cloud, out);
  out.pts.reserve(atoms.size());
  for (const int i : atoms) {
    if (i < 0 || static_cast<std::size_t>(i) >= cloud.pts.size()) {
      throw std::invalid_argument("subCloud atom index out of range");
    }
    out.pts.push_back(cloud.pts[static_cast<std::size_t>(i)]);
  }
  out.nop = static_cast<int>(out.pts.size());
  out.idIndexMap.reserve(atoms.size());
  for (int k = 0; k < out.nop; k++) {
    out.idIndexMap[out.pts[static_cast<std::size_t>(k)].atomID] = k;
  }
  return out;
}

namespace {
// Concurrent shares each keep the phases of the search they just ran.
thread_local seams::domain::RingPhases gRingPhases;

//! Rings on a cloud already limited to one share, by local index.
const std::vector<std::vector<int>> &ringsOf(const Cloud &local, double cutoff,
                                                  int maxDepth, const std::vector<char> &owned) {
  if (local.nop <= 0 || static_cast<std::size_t>(local.nop) > local.pts.size()) {
    static const std::vector<std::vector<int>> empty;
    return empty;
  }
  // Orthorhombic frames take the cutoff CSR directly. The ring search
  // reads those offsets and columns; it does not expand them into a
  // vector of rows first.
  {
    std::vector<int> offsets;
    std::vector<int> cols;
    if (nneigh::orthoFullCsr(local, nullptr, cutoff, offsets, cols)) {
      thread_local std::vector<std::vector<int>> csrRings;
      const auto search0 = std::chrono::steady_clock::now();
      csrRings = primitive::ringNetwork(offsets, cols, maxDepth, owned);
      const double searchAll =
          std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - search0)
              .count();
      gRingPhases.primitiveMs = primitive::takePrimitiveMs();
      gRingPhases.searchMs = std::max(0.0, searchAll - gRingPhases.primitiveMs);
      gRingPhases.rebuildMs = 0;
      gRingPhases.reduceMs = 0;
      return csrRings;
    }
  }
  // Rows are reused only when the points themselves are unchanged. Two
  // slots cover the block and cell clouds the bench alternates. A new
  // frame keeps the domain cut and rebuilds these rows.
  struct RowCache {
    int nop = -1;
    double cutoff = 0;
    int maxDepth = -1;
    unsigned stamp = 0;
    std::uint64_t coord = 0;
    std::vector<int> id;
    std::vector<char> owned;
    std::vector<std::vector<int>> raw;
    std::vector<std::vector<int>> trimmed;
    std::vector<std::vector<int>> rings;
  };
  // One cache per calling thread. Overlapping rings() calls used to
  // share these rows and tear each other's neighbour list.
  thread_local RowCache cache[2];
  thread_local unsigned clock = 1;
  const std::uint64_t coord = cloudKey(local);
  int hit = -1;
  for (int s = 0; s < 2; s++) {
    const RowCache &c = cache[s];
    if (c.nop != local.nop || c.cutoff != cutoff || c.coord != coord ||
        static_cast<int>(c.id.size()) != local.nop) {
      continue;
    }
    bool same = true;
    for (int i = 0; i < local.nop; i++) {
      if (c.id[static_cast<std::size_t>(i)] != local.pts[static_cast<std::size_t>(i)].atomID) {
        same = false;
        break;
      }
    }
    if (same) {
      hit = s;
      break;
    }
  }
  if (hit >= 0 && cache[hit].maxDepth != -1 &&
      (cache[hit].maxDepth != maxDepth || cache[hit].owned != owned)) {
    cache[hit].nop = -1;
    hit = -1;
  }
  double rebuildMs = 0;
  if (hit < 0) {
    const auto rebuild0 = std::chrono::steady_clock::now();
    if (cache[0].nop < 0) {
      hit = 0;
    } else if (cache[1].nop < 0) {
      hit = 1;
    } else {
      hit = cache[0].stamp <= cache[1].stamp ? 0 : 1;
    }
    RowCache &c = cache[hit];
    // A partial share is the linkcell cut. Fold the window onto the owned
    // atoms and give every atom in that window its partners. One rank
    // owns the frame, so it keeps the full-box list.
    int nMarked = 0;
    for (const char bit : owned) {
      nMarked += bit != 0;
    }
    const bool partial = !owned.empty() && nMarked > 0 && nMarked < local.nop;
    bool built = false;
    if (partial) {
      built = nneigh::blockWindowRows(local, cutoff, &owned, c.raw, false, true);
    }
    if (!built && !nneigh::blockWindowRows(local, cutoff, nullptr, c.raw, false)) {
      if (!nneigh::refillIndexRows(local, cutoff, c.raw)) {
        c.raw = nneigh::getNewNeighbourListByIndex(local, cutoff);
      }
      built = false;
    }
    if (built) {
      const int nBuilt = static_cast<int>(c.raw.size());
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nBuilt >= kParallelMin && !omp_in_parallel())
#endif
      for (int k = 0; k < nBuilt; k++) {
        auto &row = c.raw[static_cast<std::size_t>(k)];
        if (row.size() < 3) {
          continue;
        }
        std::size_t w = 2;
        for (std::size_t j = 2; j < row.size(); j++) {
          if (row[j] != row[w - 1]) {
            row[w++] = row[j];
          }
        }
        // Only shrinks, and erase never allocates inside the region.
        row.erase(row.begin() + static_cast<std::ptrdiff_t>(w), row.end());
      }
    }
    if (!built) {
      const int nBuilt = static_cast<int>(c.raw.size());
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nBuilt >= kParallelMin && !omp_in_parallel())
#endif
      for (int k = 0; k < nBuilt; k++) {
        if (c.raw[static_cast<std::size_t>(k)].size() > 2) {
          std::sort(c.raw[static_cast<std::size_t>(k)].begin() + 1,
                    c.raw[static_cast<std::size_t>(k)].end());
        }
      }
    }
    c.nop = local.nop;
    c.cutoff = cutoff;
    c.coord = coord;
    c.maxDepth = -1;
    c.id.resize(static_cast<std::size_t>(local.nop));
    for (int i = 0; i < local.nop; i++) {
      c.id[static_cast<std::size_t>(i)] = local.pts[static_cast<std::size_t>(i)].atomID;
    }
    rebuildMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() -
                                                           rebuild0)
                     .count();
  }
  cache[hit].stamp = clock++;
  const bool sameTrim = cache[hit].maxDepth == maxDepth && cache[hit].owned == owned;
  const auto trim0 = std::chrono::steady_clock::now();
  auto &nList = cache[hit].raw;
  if (!sameTrim) {
    cache[hit].owned = owned;
    cache[hit].maxDepth = maxDepth;
  }
  const int nLocal = static_cast<int>(nList.size());
  // Halo.lean: a primitive ring of length at most k lies in the closed
  // bond ball of radius floor(k/2) about an owned vertex. Vertices past
  // that ball are not members and are not shortcuts.
  if (!sameTrim && !owned.empty() && nLocal > 0) {
    const int radius = ringHops(maxDepth);
    std::vector<int> dist(static_cast<std::size_t>(nLocal), -1);
    std::vector<int> queue;
    queue.reserve(static_cast<std::size_t>(nLocal));
    const int nOwned = std::min(nLocal, static_cast<int>(owned.size()));
    for (int i = 0; i < nOwned; i++) {
      if (!owned[static_cast<std::size_t>(i)]) {
        continue;
      }
      dist[static_cast<std::size_t>(i)] = 0;
      queue.push_back(i);
    }
    for (std::size_t head = 0; head < queue.size(); head++) {
      const int u = queue[head];
      if (dist[static_cast<std::size_t>(u)] >= radius) {
        continue;
      }
      const auto &row = nList[static_cast<std::size_t>(u)];
      for (std::size_t j = 1; j < row.size(); j++) {
        const int v = row[j];
        if (v < 0 || v >= nLocal || dist[static_cast<std::size_t>(v)] >= 0) {
          continue;
        }
        dist[static_cast<std::size_t>(v)] = dist[static_cast<std::size_t>(u)] + 1;
        queue.push_back(v);
      }
    }
    for (int i = 0; i < nLocal; i++) {
      auto &row = nList[static_cast<std::size_t>(i)];
      if (dist[static_cast<std::size_t>(i)] < 0) {
        row.resize(std::min<std::size_t>(row.size(), 1));
        continue;
      }
      std::size_t w = 1;
      for (std::size_t j = 1; j < row.size(); j++) {
        const int v = row[j];
        if (v >= 0 && v < nLocal && dist[static_cast<std::size_t>(v)] >= 0) {
          row[w++] = v;
        }
      }
      row.resize(w);
    }
  }
  if (!sameTrim) {
    rebuildMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - trim0)
                     .count();
  }
  const std::vector<std::vector<int>> &graph = nList;
  const std::vector<char> &sources = cache[hit].owned.empty() ? owned : cache[hit].owned;
  const auto search0 = std::chrono::steady_clock::now();
  auto found = primitive::ringNetwork(graph, maxDepth, sources);
  const double searchAll =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - search0).count();
  gRingPhases.primitiveMs = primitive::takePrimitiveMs();
  gRingPhases.searchMs = std::max(0.0, searchAll - gRingPhases.primitiveMs);
  gRingPhases.rebuildMs = rebuildMs;
  gRingPhases.reduceMs = 0;
  cache[hit].rings = std::move(found);
  return cache[hit].rings;
}

} // namespace

RingPhases lastRingPhases() { return gRingPhases; }

namespace {
//! Largest ring size through each local atom, 1 through none
void localTypes(const std::vector<std::vector<int>> &ringList,
                std::vector<int> &type) {
  for (const auto &ring : ringList) {
    const int size = static_cast<int>(ring.size());
    for (const int v : ring) {
      if (v < 0 || static_cast<std::size_t>(v) >= type.size()) {
        continue;
      }
      type[static_cast<std::size_t>(v)] =
          std::max(type[static_cast<std::size_t>(v)], size);
    }
  }
}
} // namespace

const std::vector<std::vector<int>> &ownedRings(const Cloud &local, double cutoff,
                                                 int maxDepth,
                                                 const std::vector<char> &owned) {
  return ringsOf(local, cutoff, maxDepth, owned);
}

std::vector<std::vector<int>>
ringsFromRows(const std::vector<int> &frame,
              const std::vector<std::vector<int>> &neigh,
              const std::vector<int> &sources, int maxDepth) {
  std::unordered_map<int, int> rowAt;
  rowAt.reserve(frame.size() * 2 + 1);
  const int nRows = std::min(static_cast<int>(frame.size()),
                             static_cast<int>(neigh.size()));
  for (int i = 0; i < nRows; i++) {
    rowAt[frame[static_cast<std::size_t>(i)]] = i;
  }
  // Vertices are the frames whose rows were supplied. A neighbour past
  // that set is an edge the coordinate halo would not have contained.
  std::vector<int> verts = frame;
  verts.insert(verts.end(), sources.begin(), sources.end());
  std::sort(verts.begin(), verts.end());
  verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
  std::unordered_map<int, int> localOf;
  localOf.reserve(verts.size() * 2 + 1);
  for (int i = 0; i < static_cast<int>(verts.size()); i++) {
    localOf[verts[static_cast<std::size_t>(i)]] = i;
  }
  const int n = static_cast<int>(verts.size());
  std::vector<std::vector<int>> nList(static_cast<std::size_t>(n));
  for (int i = 0; i < n; i++) {
    auto &dst = nList[static_cast<std::size_t>(i)];
    dst.push_back(i);
    const auto it = rowAt.find(verts[static_cast<std::size_t>(i)]);
    if (it == rowAt.end()) {
      continue;
    }
    for (const int f : neigh[static_cast<std::size_t>(it->second)]) {
      const auto jt = localOf.find(f);
      if (jt == localOf.end() || jt->second == i) {
        continue;
      }
      dst.push_back(jt->second);
    }
    if (dst.size() > 2) {
      std::sort(dst.begin() + 1, dst.end());
    }
  }
  std::vector<char> mask(static_cast<std::size_t>(n), 0);
  for (const int s : sources) {
    const auto it = localOf.find(s);
    if (it != localOf.end()) {
      mask[static_cast<std::size_t>(it->second)] = 1;
    }
  }
  auto rings = primitive::ringNetwork(nList, maxDepth, mask);
  for (auto &ring : rings) {
    for (int &v : ring) {
      v = verts[static_cast<std::size_t>(v)];
    }
  }
  return rings;
}

std::vector<std::vector<int>> rings(const Cloud &cloud, double cutoff,
                                    int maxDepth, int rank, int nRanks) {
  if (nRanks <= 1 || cloud.nop == 0) {
    std::vector<char> all(static_cast<std::size_t>(std::max(cloud.nop, 0)), 1);
    return ringsOf(cloud, cutoff, maxDepth, all);
  }
  // Rows out to ringRowHops are what the owners exchange. Building them
  // from the whole frame here is the same list an owner computes inside
  // its own one-cutoff halo.
  const Share near =
      shareWithin(cloud, rank, nRanks, cutoff, ringRowHops(maxDepth) * cutoff);
  if (near.local.empty()) {
    return {};
  }
  const auto full = nneigh::getNewNeighbourListByIndex(cloud, cutoff);
  std::vector<int> frame;
  std::vector<std::vector<int>> neigh;
  std::vector<int> sources;
  frame.reserve(near.local.size());
  neigh.reserve(near.local.size());
  for (std::size_t k = 0; k < near.local.size(); k++) {
    const int f = near.local[k];
    frame.push_back(f);
    std::vector<int> row;
    if (f >= 0 && static_cast<std::size_t>(f) < full.size() && !full[static_cast<std::size_t>(f)].empty()) {
      row.assign(full[static_cast<std::size_t>(f)].begin() + 1,
                 full[static_cast<std::size_t>(f)].end());
    }
    neigh.push_back(std::move(row));
    if (near.owned[k]) {
      sources.push_back(f);
    }
  }
  return ringsFromRows(frame, neigh, sources, maxDepth);
}

RingSummary summarize(const std::vector<std::vector<int>> &ringList,
                      int nAtoms, int maxDepth) {
  RingSummary s;
  s.sizeCount.assign(static_cast<std::size_t>(std::max(maxDepth, 0)) + 1, 0);
  s.atomType.assign(static_cast<std::size_t>(nAtoms), 1);
  for (const auto &ring : ringList) {
    if (ring.size() < s.sizeCount.size()) {
      s.sizeCount[ring.size()]++;
    }
  }
  localTypes(ringList, s.atomType);
  return s;
}

#ifdef SEAMS_HAS_MPI
namespace {
using Clock = std::chrono::steady_clock;

double msSince(Clock::time_point start) {
  return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

constexpr int kAnalyses = 5; // the gather without a tag and one for each tag

//! The cells cut by the work that an analysis measured in them
struct MeasuredCut {
  std::uint64_t key = 0; // of assign, and 0 where nothing is measured
  Grid grid;
  std::vector<std::uint64_t> weight;
  std::vector<int> assign;
};

MeasuredCut gMeasured[kAnalyses];

//! Atoms for each neighbour, one neighbour after the other. count and begin
//! have one entry more than there are neighbours. It is for atoms of no
//! neighbour, and MPI gets no null pointer where there are none.
struct AtomLists {
  std::vector<int> count = {0};
  std::vector<int> begin = {0};
  std::vector<int> atoms;
};

//! Which atoms the ranks exchange with each other
struct BoundaryPlan {
  std::vector<int> ranks; // the neighbours in graph
  MPI_Comm graph = MPI_COMM_NULL;
  AtomLists send; // atoms of this rank in the halo of a neighbour
  AtomLists recv; // atoms in the halo of this rank
};

//! What gatherWork() made of the latest frame of one analysis
struct Cut {
  bool ready = false;
  int analysis = 0;
  std::uint64_t call = 0;    // hash of the frame, the halo and the kind of cut
  std::uint64_t weights = 0; // MeasuredCut::key in use, 0 for the number of atoms
  bool cells = false;        // whether the ranks divide the cells of grid
  Grid grid;
  std::uint64_t painted = 0; // hash of what mark and near follow from
  std::vector<char> mark;    // cellMarks() of this rank
  std::vector<int> near;     // ranks whose atoms can be in the halo of this one
  std::vector<int> cell;     // cell of each local atom
  BoundaryPlan plan;
  std::string log; // the line for SEAMS_CUT_LOG
  Work work;
};

Cut gCuts[2][kAnalyses]; // in blocks, and by cells where the frame has them
Cut gWhole;              // for a rank that is alone
Cut *gLatest = &gWhole;

// 1 takes the blocks, 0 and 2 the cells where a frame has them
int gCutMode = 0;

struct HaloHook {
  void (*call)(void *) = nullptr;
  void *context = nullptr;

  void run() const {
    if (call != nullptr) {
      call(context);
    }
  }
};

HaloHook gHook;

//! The exchange of values under way
struct Exchange {
  const AtomLists *recv = nullptr; // null while there is none
  double *values = nullptr;
  std::size_t stride = 0;
  std::vector<double> sent;
  std::vector<double> received;
  MPI_Datatype row = MPI_DATATYPE_NULL;
  MPI_Request request = MPI_REQUEST_NULL;
};

Exchange gExchange;
double gValueCommMs = 0.0;

//! Waits for the exchange under way, and leaves what it received in its buffer
void endExchange() {
  if (gExchange.recv != nullptr) {
    MPI_Wait(&gExchange.request, MPI_STATUS_IGNORE);
    MPI_Type_free(&gExchange.row);
    gExchange.recv = nullptr;
  }
}
} // namespace

Work &gatheredWork() { return gLatest->work; }

void setCutMode(int mode) {
  gCutMode = mode;
}

void setHaloHook(void (*fn)(void *), void *ctx) { gHook = {fn, ctx}; }

void markInterior(const Work &work, double cutoff, std::vector<char> &interior) {
  interior.assign(work.cloud.pts.size(), 0);
  const gen::FracBox box = gen::makeFracBox(work.cloud);
  if (!box.ok || !(cutoff > 0.0) || work.share.owned.empty()) {
    return;
  }
  const double len[3] = {box.lx, box.ly, box.lz};
  double axis[3][2] = {{1.0e300, -1.0e300}, {1.0e300, -1.0e300}, {1.0e300, -1.0e300}};
  std::vector<double> coord;
  coord.reserve(work.share.owned.size());
  for (int d = 0; d < 3; d++) {
    coord.clear();
    for (std::size_t k = 0; k < work.share.owned.size(); k++) {
      if (!work.share.owned[k] || k >= work.cloud.pts.size()) {
        continue;
      }
      const auto &p = work.cloud.pts[k];
      const double c[3] = {p.x, p.y, p.z};
      coord.push_back(c[d]);
    }
    if (coord.empty()) {
      return;
    }
    std::sort(coord.begin(), coord.end());
    const double length = len[d];
    double bestGap = coord.front() + length - coord.back();
    int after = static_cast<int>(coord.size()) - 1;
    for (int i = 0; i + 1 < static_cast<int>(coord.size()); i++) {
      const double gap = coord[static_cast<std::size_t>(i + 1)] - coord[static_cast<std::size_t>(i)];
      if (gap > bestGap) {
        bestGap = gap;
        after = i;
      }
    }
    const double start =
        after + 1 == static_cast<int>(coord.size()) ? coord.front() : coord[static_cast<std::size_t>(after + 1)];
    axis[d][0] = start;
    axis[d][1] = start + std::max(length - bestGap, 0.0);
  }
  for (std::size_t k = 0; k < work.share.owned.size() && k < work.cloud.pts.size(); k++) {
    if (!work.share.owned[k]) {
      continue;
    }
    const auto &p = work.cloud.pts[k];
    const double c[3] = {p.x, p.y, p.z};
    bool inside = true;
    for (int d = 0; d < 3 && inside; d++) {
      double s = c[d];
      if (s < axis[d][0]) {
        s += len[d];
      }
      if (s > axis[d][1]) {
        s -= len[d];
      }
      if (!(s > axis[d][0] + cutoff && s < axis[d][1] - cutoff)) {
        inside = false;
      }
    }
    if (inside) {
      interior[k] = 1;
    }
  }
}

namespace {
int cutMode() {
  const char *forced = std::getenv("SEAMS_FORCE_CUT");
  if (forced != nullptr && std::strcmp(forced, "cell") == 0) {
    return 2;
  }
  if (forced != nullptr && std::strcmp(forced, "block") == 0) {
    return 1;
  }
  return gCutMode;
}

//! Hash of the rank of each cell, never 0
std::uint64_t assignKey(const std::vector<int> &assign) {
  std::uint64_t h = assign.size();
  for (const int rank : assign) {
    h = mixed(h, static_cast<std::uint64_t>(rank));
  }
  return h == 0 ? 1 : h;
}

//! Halo atoms over all atoms of a share
double haloFraction(const Share &share) {
  const auto owned = static_cast<double>(std::count(share.owned.begin(), share.owned.end(), 1));
  const auto local = static_cast<double>(share.local.size());
  return local > 0.0 ? (local - owned) / local : 0.0;
}

//! Whether both have the same ranks in the same order
bool sameRanks(MPI_Comm graph, MPI_Comm comm) {
  int relation = MPI_UNEQUAL;
  if (graph != MPI_COMM_NULL) {
    MPI_Comm_compare(graph, comm, &relation);
  }
  return relation == MPI_IDENT || relation == MPI_CONGRUENT;
}

//! Divides a frame, whose cloudKey() is @a frame, as @a cut says. Gives the
//! share of this rank and the ranks whose atoms can be in its halo.
void divide(const Cloud &cloud, std::uint64_t frame, double halo, int rank, int nRanks, Cut &cut) {
  Share &share = cut.work.share;
  cut.cell.clear();
  if (cut.cells) {
    // Another analysis can have cut the frame for its own halo in the meantime
    if (!buildCountCut(cloud, frame, halo, nRanks)) {
      throw std::runtime_error("linkcell does not cut a frame that it has cut before");
    }
    const std::vector<int> &assign =
        cut.weights != 0 ? gMeasured[cut.analysis].assign : gCount.assign;
    std::uint64_t painted = cut.weights != 0 ? cut.weights : assignKey(assign);
    for (std::size_t k = 0; k < 3; k++) {
      painted = mixed(painted, static_cast<std::uint64_t>(gCount.grid.cells[k]));
      painted = mixed(painted, gCount.reach[k]);
    }
    painted = mixed(painted, static_cast<std::uint64_t>(rank));
    if (cut.painted != painted) {
      cut.painted = 0;
      cut.mark = cellMarks(assign, rank);
      std::vector<char> seen(static_cast<std::size_t>(nRanks), 0);
      for (std::size_t c = 0; c < assign.size(); c++) {
        if (cut.mark[c] == 1) {
          seen[static_cast<std::size_t>(assign[c])] = 1;
        }
      }
      cut.near.clear();
      for (int other = 0; other < nRanks; other++) {
        if (seen[static_cast<std::size_t>(other)]) {
          cut.near.push_back(other);
        }
      }
      cut.painted = painted;
    }
    share = cellShare(assign, cut.mark);
    cut.cell.reserve(share.local.size());
    for (const int i : share.local) {
      cut.cell.push_back(gCount.pointCell[static_cast<std::size_t>(i)]);
    }
  } else {
    cut.painted = 0;
    cut.near.clear();
    const Blocks blocks(cloud, nRanks, halo, halo > 0.0 ? halo : -1.0);
    if (blocks.ok()) {
      share = blockShare(blocks, cloud, rank);
      for (int other = 0; other < nRanks; other++) {
        if (other != rank && blocks.near(rank, other)) {
          cut.near.push_back(other);
        }
      }
    } else {
      share = wholeShare(cloud, rank);
    }
  }
  cut.work.haloFraction = haloFraction(share);
}

//! Connects each rank with the ranks @a near it. A graph is made by all ranks
//! together, so all of them keep the one they have or none does.
void connect(MPI_Comm comm, const std::vector<int> &near, BoundaryPlan &plan) {
  int keep = plan.ranks == near && sameRanks(plan.graph, comm) ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &keep, 1, MPI_INT, MPI_MIN, comm);
  if (keep != 0) {
    return;
  }
  if (plan.graph != MPI_COMM_NULL) {
    MPI_Comm_free(&plan.graph);
  }
  plan.ranks = near;
  const int degree = static_cast<int>(plan.ranks.size());
  MPI_Dist_graph_create_adjacent(comm, degree, plan.ranks.data(), MPI_UNWEIGHTED, degree,
                                 plan.ranks.data(), MPI_UNWEIGHTED, MPI_INFO_NULL, 0,
                                 &plan.graph);
}

//! Asks the owner of each halo atom for it by its index in the frame. What a
//! rank is asked for is what it sends in an exchange of values.
class GhostRequest {
public:
  GhostRequest(const Share &share, int nRanks, BoundaryPlan &plan) : share_(share), plan_(plan) {
    const std::size_t degree = plan.ranks.size();
    std::vector<std::size_t> slot(static_cast<std::size_t>(nRanks), degree);
    for (std::size_t s = 0; s < degree; s++) {
      slot[static_cast<std::size_t>(plan.ranks[s])] = s;
    }
    AtomLists &recv = plan.recv;
    recv.count.assign(degree + 1, 0);
    for (std::size_t k = 0; k < share.local.size(); k++) {
      if (!share.owned[k]) {
        recv.count[slot[static_cast<std::size_t>(share.owner[k])]]++;
      }
    }
    recv.begin.resize(degree + 1);
    std::exclusive_scan(recv.count.begin(), recv.count.end(), recv.begin.begin(), 0);
    recv.atoms.resize(static_cast<std::size_t>(recv.begin.back() + recv.count.back()));
    wanted_.resize(recv.atoms.size() + 1);
    std::vector<int> next = recv.begin;
    for (std::size_t k = 0; k < share.local.size(); k++) {
      if (!share.owned[k]) {
        const int at = next[slot[static_cast<std::size_t>(share.owner[k])]]++;
        recv.atoms[static_cast<std::size_t>(at)] = static_cast<int>(k);
        wanted_[static_cast<std::size_t>(at)] = share.local[k];
      }
    }
    AtomLists &send = plan.send;
    send.count.assign(degree + 1, 0);
    MPI_Neighbor_alltoall(recv.count.data(), 1, MPI_INT, send.count.data(), 1, MPI_INT,
                          plan.graph);
    send.begin.resize(degree + 1);
    std::exclusive_scan(send.count.begin(), send.count.end(), send.begin.begin(), 0);
    asked_.resize(static_cast<std::size_t>(send.begin.back()) + 1);
    MPI_Ineighbor_alltoallv(wanted_.data(), recv.count.data(), recv.begin.data(), MPI_INT,
                            asked_.data(), send.count.data(), send.begin.data(), MPI_INT,
                            plan.graph, &request_);
  }

  GhostRequest(const GhostRequest &) = delete;
  GhostRequest &operator=(const GhostRequest &) = delete;

  // MPI reads and writes the lists until the request has ended
  ~GhostRequest() { MPI_Wait(&request_, MPI_STATUS_IGNORE); }

  //! Lists the atoms to send. Returns how many atoms were asked of a rank that
  //! does not own them, and of none.
  int finish() {
    MPI_Wait(&request_, MPI_STATUS_IGNORE);
    int lost = plan_.recv.count.back();
    plan_.send.atoms.assign(static_cast<std::size_t>(plan_.send.begin.back()), 0);
    for (std::size_t i = 0; i < plan_.send.atoms.size(); i++) {
      const auto at = std::lower_bound(share_.local.begin(), share_.local.end(), asked_[i]);
      const auto k = static_cast<std::size_t>(at - share_.local.begin());
      if (at == share_.local.end() || *at != asked_[i] || !share_.owned[k]) {
        lost++;
      } else {
        plan_.send.atoms[i] = static_cast<int>(k);
      }
    }
    return lost;
  }

private:
  const Share &share_;
  BoundaryPlan &plan_;
  std::vector<int> wanted_;
  std::vector<int> asked_;
  MPI_Request request_ = MPI_REQUEST_NULL;
};

//! Makes @a to the listed atoms of @a from without their bonds. The map of the
//! IDs is empty unless @a withIds.
void place(const Cloud &from, const std::vector<int> &atoms, bool withIds, Cloud &to) {
  const int n = static_cast<int>(atoms.size());
  bool renamed = to.pts.size() != atoms.size();
  to.currentFrame = from.currentFrame;
  molSys::copyCell(from, to);
  to.pts.resize(atoms.size());
  to.nop = n;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) reduction(|| : renamed) if (n >= kParallelMin && !omp_in_parallel())
#endif
  for (int i = 0; i < n; i++) {
    const auto k = static_cast<std::size_t>(i);
    const auto &p = from.pts[static_cast<std::size_t>(atoms[k])];
    auto &q = to.pts[k];
    renamed = renamed || q.atomID != p.atomID;
    q.type = p.type;
    q.molID = p.molID;
    q.atomID = p.atomID;
    q.x = p.x;
    q.y = p.y;
    q.z = p.z;
    q.iceType = p.iceType;
    q.inSlice = p.inSlice;
    q.c_ij.clear();
  }
  if (!withIds) {
    to.idIndexMap.clear();
  } else if (renamed || to.idIndexMap.empty()) {
    to.idIndexMap.clear();
    to.idIndexMap.reserve(atoms.size());
    for (int k = 0; k < n; k++) {
      to.idIndexMap[to.pts[static_cast<std::size_t>(k)].atomID] = k;
    }
  }
}

//! The largest load over the mean
double heaviest(const std::vector<double> &load) {
  const double total = std::accumulate(load.begin(), load.end(), 0.0);
  return total > 0.0 ? *std::max_element(load.begin(), load.end()) *
                           static_cast<double>(load.size()) / total
                     : 1.0;
}

//! One line about a cut. The ratio is the load of the heaviest block over the
//! mean. The cost of the blocks and of the cells is that number for each of them
//! plus the largest part of a share that is halo, and the rule names the
//! cheaper of the two.
std::string cutLine(const Cloud &cloud, const Cut &cut, int nRanks, double halo) {
  double ratio = 1.0;
  double blockCost = 1.0;
  double cellCost = 1.0;
  if (cut.cells) {
    const std::vector<int> &assign =
        cut.weights != 0 ? gMeasured[cut.analysis].assign : gCount.assign;
    std::vector<std::uint64_t> weight;
    if (cut.weights != 0) {
      weight = gMeasured[cut.analysis].weight;
    } else {
      weight.assign(assign.size(), 0);
      for (const int cell : gCount.pointCell) {
        weight[static_cast<std::size_t>(cell)]++;
      }
    }
    const Blocks blocks(cloud, nRanks, halo, halo);
    const auto [nx, ny, nz] = cut.grid.cells;
    std::vector<double> inBlocks(static_cast<std::size_t>(nRanks), 0.0);
    std::vector<double> inCells(static_cast<std::size_t>(nRanks), 0.0);
    for (std::size_t c = 0; c < assign.size(); c++) {
      const int cell = static_cast<int>(c);
      const std::array<double, 3> middle = {(cell % nx + 0.5) / nx, (cell / nx % ny + 0.5) / ny,
                                            (cell / (nx * ny) + 0.5) / nz};
      const auto load = static_cast<double>(weight[c]);
      inBlocks[static_cast<std::size_t>(blocks.owner(middle))] += load;
      inCells[static_cast<std::size_t>(assign[c])] += load;
    }
    double blockHalo = 0.0;
    double cellHalo = 0.0;
    for (int rank = 0; rank < nRanks; rank++) {
      blockHalo = std::max(blockHalo, haloFraction(blockShare(blocks, cloud, rank)));
      cellHalo = std::max(cellHalo, haloFraction(cellShare(assign, cellMarks(assign, rank))));
    }
    ratio = heaviest(inBlocks);
    blockCost = ratio + blockHalo;
    cellCost = heaviest(inCells) + cellHalo;
  }
  char line[160];
  std::snprintf(line, sizeof line, "cut %s ratio %.3f rule %s costb %.3f costc %.3f\n",
                cut.cells ? "cell" : "block", ratio, cellCost < blockCost ? "cell" : "block",
                blockCost, cellCost);
  return line;
}

//! Whether the latest gather is one of @a workTag whose cells have no measured
//! weights
bool wantsWeights(int workTag) {
  return gLatest->ready && gLatest->cells && gLatest->weights == 0 &&
         gLatest->analysis == workTag && workTag != 0;
}
} // namespace

Work &gatherWork(const Cloud &cloud, double halo, MPI_Comm comm, int workTag) {
  endExchange();
  const HaloHook hook = std::exchange(gHook, {});
  int rank = 0;
  int nRanks = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nRanks);
  const int analysis = workTag > 0 && workTag < kAnalyses ? workTag : 0;
  const bool withIds = analysis != kWorkRings;
  const bool byCells = cutMode() != 1 && cloud.box.size() == 3;
  Cut &cut = nRanks > 1 ? gCuts[byCells ? 1 : 0][analysis] : gWhole;
  Work &work = cut.work;
  gLatest = &cut;
  work.commMs = 0.0;
  if (nRanks <= 1) {
    if (work.share.local.size() != cloud.pts.size()) {
      work.share = wholeShare(cloud, rank);
    }
    place(cloud, work.share.local, withIds, work.cloud);
    hook.run();
    return work;
  }

  const auto timed = [&work](const auto &exchange) {
    const auto start = Clock::now();
    exchange();
    work.commMs += msSince(start);
  };
  const std::uint64_t frame = cloudKey(cloud);
  std::uint64_t call = mixedReal(frame, halo);
  for (const int word : {analysis, nRanks, byCells ? 1 : 0}) {
    call = mixed(call, static_cast<std::uint64_t>(word));
  }
  if (!cut.ready || cut.call != call) {
    cut.ready = false;
    cut.cells = byCells && buildCountCut(cloud, frame, halo, nRanks);
    cut.grid = cut.cells ? gCount.grid : Grid{};
  }
  MeasuredCut &measured = gMeasured[analysis];
  std::uint64_t weights = cut.cells && measured.grid == cut.grid ? measured.key : 0;
  // A rank that makes a new cut waits for messages of its neighbours, and one
  // that keeps its cut sends none. So every rank keeps its cut or none does.
  const bool keeps = cut.ready && cut.weights == weights && sameRanks(cut.plan.graph, comm);
  std::array<std::uint64_t, 5> least = {keeps ? 1u : 0u, call, ~call, weights, ~weights};
  timed([&] {
    MPI_Allreduce(MPI_IN_PLACE, least.data(), static_cast<int>(least.size()), MPI_UINT64_T,
                  MPI_MIN, comm);
  });
  if (least[1] != ~least[2]) {
    throw std::invalid_argument("gatherWork: the ranks differ in the frame, the halo or the tag");
  }
  bool kept = least[0] != 0;
  if (least[3] != ~least[4]) {
    // Some of the ranks measured with others, and all have to divide alike
    measured.key = 0;
    weights = 0;
    kept = false;
  }

  std::optional<GhostRequest> request;
  if (!kept) {
    cut.ready = false;
    cut.analysis = analysis;
    cut.call = call;
    cut.weights = weights;
    cut.log.clear();
    divide(cloud, frame, halo, rank, nRanks, cut);
    timed([&] {
      connect(comm, cut.near, cut.plan);
      request.emplace(work.share, nRanks, cut.plan);
    });
  }
  place(cloud, work.share.local, withIds, work.cloud);
  hook.run();
  if (request) {
    int lost = 0;
    timed([&] {
      lost = request->finish();
      MPI_Allreduce(MPI_IN_PLACE, &lost, 1, MPI_INT, MPI_SUM, comm);
    });
    if (lost != 0) {
      throw std::runtime_error("gatherWork: no neighbour owns an atom in the halo of a rank");
    }
    cut.ready = true;
  }
  if (rank == 0 && std::getenv("SEAMS_CUT_LOG") != nullptr) {
    if (cut.log.empty() && (!cut.cells || buildCountCut(cloud, frame, halo, nRanks))) {
      cut.log = cutLine(cloud, cut, nRanks, halo);
    }
    std::fputs(cut.log.c_str(), stderr);
  }
  return work;
}

std::vector<std::vector<int>> gatherRings(const Cloud &cloud, double cutoff,
                                          int maxDepth, MPI_Comm comm) {
  int rank = 0;
  int nRanks = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nRanks);
  auto mine = rings(cloud, cutoff, maxDepth, rank, nRanks);
  if (nRanks == 1) {
    return mine;
  }
  // Each ring travels as its length followed by its members
  std::vector<int> send;
  for (const auto &ring : mine) {
    send.push_back(static_cast<int>(ring.size()));
    send.insert(send.end(), ring.begin(), ring.end());
  }
  const int sendCount = static_cast<int>(send.size());
  std::vector<int> counts(static_cast<std::size_t>(nRanks));
  std::vector<int> displs(static_cast<std::size_t>(nRanks));
  MPI_Allgather(&sendCount, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
  std::exclusive_scan(counts.begin(), counts.end(), displs.begin(), 0);
  std::vector<int> all(static_cast<std::size_t>(displs.back() + counts.back()));
  MPI_Allgatherv(send.data(), sendCount, MPI_INT, all.data(), counts.data(),
                 displs.data(), MPI_INT, comm);

  // A source's rings all come from its one owner, in the order a single
  // rank lists them, so placing them by source restores that order
  const int nAtoms = static_cast<int>(cloud.pts.size());
  std::vector<std::size_t> at;
  std::vector<std::size_t> first(static_cast<std::size_t>(nAtoms) + 1, 0);
  for (std::size_t k = 0; k < all.size(); k += static_cast<std::size_t>(all[k]) + 1) {
    at.push_back(k);
    first[static_cast<std::size_t>(all[k + 1]) + 1]++;
  }
  std::partial_sum(first.begin(), first.end(), first.begin());
  const int nRings = static_cast<int>(at.size());
  std::vector<std::size_t> slot(at.size());
  for (std::size_t r = 0; r < at.size(); r++) {
    slot[r] = first[static_cast<std::size_t>(all[at[r] + 1])]++;
  }
  std::vector<std::vector<int>> out(at.size());
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nRings >= kParallelMin && !omp_in_parallel())
#endif
  for (int r = 0; r < nRings; r++) {
    const std::size_t ring = static_cast<std::size_t>(r);
    const auto begin = all.begin() + static_cast<std::ptrdiff_t>(at[ring]) + 1;
    out[slot[ring]].assign(begin, begin + all[at[ring]]);
  }
  return out;
}

void postBoundaryValues(double *values, int stride, MPI_Comm comm) {
  (void)comm;
  endExchange();
  const BoundaryPlan &plan = gLatest->plan;
  if (stride <= 0 || plan.graph == MPI_COMM_NULL) {
    return;
  }
  if (values == nullptr && !(plan.send.atoms.empty() && plan.recv.atoms.empty())) {
    throw std::invalid_argument("postBoundaryValues: no values for the atoms of the latest gather");
  }
  const auto width = static_cast<std::size_t>(stride);
  // One number more than needed, since MPI gets no null pointer
  gExchange.sent.resize(plan.send.atoms.size() * width + 1);
  gExchange.received.resize(plan.recv.atoms.size() * width + 1);
  double *to = gExchange.sent.data();
  for (const int atom : plan.send.atoms) {
    to = std::copy_n(values + static_cast<std::size_t>(atom) * width, width, to);
  }
  MPI_Type_contiguous(stride, MPI_DOUBLE, &gExchange.row);
  MPI_Type_commit(&gExchange.row);
  MPI_Ineighbor_alltoallv(gExchange.sent.data(), plan.send.count.data(), plan.send.begin.data(),
                          gExchange.row, gExchange.received.data(), plan.recv.count.data(),
                          plan.recv.begin.data(), gExchange.row, plan.graph, &gExchange.request);
  gExchange.values = values;
  gExchange.stride = width;
  gExchange.recv = &plan.recv;
}

void waitBoundaryValues() {
  const AtomLists *recv = gExchange.recv;
  if (recv == nullptr) {
    return;
  }
  const auto start = Clock::now();
  endExchange();
  gValueCommMs += msSince(start);
  const double *from = gExchange.received.data();
  for (const int atom : recv->atoms) {
    std::copy_n(from, gExchange.stride,
                gExchange.values + static_cast<std::size_t>(atom) * gExchange.stride);
    from += gExchange.stride;
  }
}

double takeValueCommMs() {
  const double ms = gValueCommMs;
  gValueCommMs = 0.0;
  return ms;
}

void captureLocalWork(int workTag, const double *perLocal, int nLocal, MPI_Comm comm) {
  if (comm == MPI_COMM_NULL || !wantsWeights(workTag)) {
    return;
  }
  const Cut &cut = *gLatest;
  const auto [nx, ny, nz] = cut.grid.cells;
  // Every rank takes part in the sum, also one that has no atoms
  std::vector<std::uint64_t> weight(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                                        static_cast<std::size_t>(nz),
                                    0);
  const std::size_t n =
      perLocal == nullptr
          ? 0
          : std::min(static_cast<std::size_t>(std::max(nLocal, 0)), cut.cell.size());
  for (std::size_t k = 0; k < n; k++) {
    if (cut.work.share.owned[k] && perLocal[k] > 0.0) {
      weight[static_cast<std::size_t>(cut.cell[k])] +=
          std::max<std::uint64_t>(static_cast<std::uint64_t>(perLocal[k] + 0.5), 1);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, weight.data(), static_cast<int>(weight.size()), MPI_UINT64_T,
                MPI_SUM, comm);
  if (std::all_of(weight.begin(), weight.end(), [](std::uint64_t w) { return w == 0; })) {
    return;
  }
  std::vector<int> assign(weight.size(), 0);
  if (lc_partition_weights(cut.grid.cells.data(), weight.data(), weight.size(),
                           static_cast<std::size_t>(cut.grid.parts), 2, 0.0, assign.data()) != 0) {
    return;
  }
  const std::uint64_t key = assignKey(assign);
  gMeasured[workTag] = {key, cut.grid, std::move(weight), std::move(assign)};
}

bool measuredCutReady(int workTag) {
  return workTag > 0 && workTag < kAnalyses && gMeasured[workTag].key != 0;
}

const std::vector<std::vector<int>> &distributedRings(const Cloud &cloud, double cutoff,
                                                       int maxDepth, MPI_Comm comm) {
  int rank = 0;
  int nRanks = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nRanks);
  if (nRanks <= 1 || cloud.nop == 0) {
    std::vector<char> all(static_cast<std::size_t>(std::max(cloud.nop, 0)), 1);
    return ringsOf(cloud, cutoff, maxDepth, all);
  }
  const gen::FracBox cell = gen::makeFracBox(cloud);
  if (std::fabs(cell.xy) + std::fabs(cell.xz) + std::fabs(cell.yz) > 1.0e-8) {
    // A skewed shell does not fit in the block-distance halo. The rank
    // already holds the frame, so it reads those rows directly.
    static thread_local std::vector<std::vector<int>> skewed;
    skewed = rings(cloud, cutoff, maxDepth, rank, nRanks);
    return skewed;
  }
  // ringHops is ringHaloBonds, floor(maxDepth/2). The coordinate skin is
  // that many cutoffs: every primitive ring through an owned atom, and
  // every shortcut of it, stays inside the skin. Owned sources are
  // searched on that halo and mapped back to the frame. The bond ball
  // itself ends near 7.8 A on this crystal, but a skin of that radius
  // made the wall longer, so the gather stays at ringHops cutoffs.
  const Work &work = gatherWork(cloud, ringHops(maxDepth) * cutoff, comm, kWorkRings);
  const bool measure = wantsWeights(kWorkRings);
  std::vector<double> sourceUs;
  if (measure) {
    sourceUs.assign(work.share.local.size(), 0.0);
    primitive::setSourceWork(sourceUs.empty() ? nullptr : sourceUs.data());
  }
  const auto &local = ownedRings(work.cloud, cutoff, maxDepth, work.share.owned);
  if (measure) {
    primitive::setSourceWork(nullptr);
    captureLocalWork(kWorkRings, sourceUs.data(), static_cast<int>(sourceUs.size()), comm);
  }
  const auto reduce0 = std::chrono::steady_clock::now();
  thread_local std::vector<std::vector<int>> mapped;
  if (mapped.size() < local.size()) {
    mapped.resize(local.size());
  }
  for (std::size_t r = 0; r < local.size(); r++) {
    auto &dst = mapped[r];
    const auto &src = local[r];
    if (dst.size() != src.size()) {
      dst.resize(src.size());
    }
    for (std::size_t i = 0; i < src.size(); i++) {
      dst[i] = work.share.local[static_cast<std::size_t>(src[i])];
    }
  }
  if (mapped.size() != local.size()) {
    mapped.resize(local.size());
  }
  gRingPhases.reduceMs +=
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - reduce0).count();
  return mapped;
}


RingSummary reduceRings(const Cloud &cloud, double cutoff, int maxDepth,
                        MPI_Comm comm, int root) {
  int rank = 0;
  int nRanks = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nRanks);
  const int nAtoms = static_cast<int>(cloud.pts.size());
  const auto &mine = distributedRings(cloud, cutoff, maxDepth, comm);

  RingSummary s;
  std::vector<long long> count(static_cast<std::size_t>(std::max(maxDepth, 0)) + 1, 0);
  for (const auto &ring : mine) {
    if (ring.size() < count.size()) {
      count[ring.size()]++;
    }
  }
  s.sizeCount.assign(count.size(), 0);
  MPI_Allreduce(count.data(), s.sizeCount.data(), static_cast<int>(count.size()),
                MPI_LONG_LONG, MPI_SUM, comm);

  std::vector<int> type(static_cast<std::size_t>(std::max(nAtoms, 0)), 1);
  for (const auto &ring : mine) {
    const int size = static_cast<int>(ring.size());
    for (const int v : ring) {
      if (v >= 0 && v < nAtoms) {
        type[static_cast<std::size_t>(v)] =
            std::max(type[static_cast<std::size_t>(v)], size);
      }
    }
  }
  const Blocks blocks(cloud, nRanks, cutoff, -1.0);
  std::vector<int> owner(static_cast<std::size_t>(std::max(nAtoms, 0)), 0);
  if (nRanks > 1 && blocks.ok()) {
    for (int i = 0; i < nAtoms; i++) {
      const auto &p = cloud.pts[static_cast<std::size_t>(i)];
      owner[static_cast<std::size_t>(i)] = blocks.owner(blocks.fractions(p));
    }
  }
  std::vector<int> sendCount(static_cast<std::size_t>(std::max(nRanks, 1)), 0);
  for (int i = 0; i < nAtoms; i++) {
    const int o = owner[static_cast<std::size_t>(i)];
    if (type[static_cast<std::size_t>(i)] > 1 && o != rank && o >= 0 && o < nRanks) {
      sendCount[static_cast<std::size_t>(o)] += 2;
    }
  }
  std::vector<int> sendDispl(static_cast<std::size_t>(nRanks), 0);
  std::exclusive_scan(sendCount.begin(), sendCount.end(), sendDispl.begin(), 0);
  const int sendN = nRanks == 0 ? 0 : sendDispl.back() + sendCount.back();
  std::vector<int> send(static_cast<std::size_t>(std::max(sendN, 1)));
  {
    std::vector<int> at = sendDispl;
    for (int i = 0; i < nAtoms; i++) {
      const int o = owner[static_cast<std::size_t>(i)];
      if (type[static_cast<std::size_t>(i)] > 1 && o != rank && o >= 0 && o < nRanks) {
        int &pos = at[static_cast<std::size_t>(o)];
        send[static_cast<std::size_t>(pos++)] = i;
        send[static_cast<std::size_t>(pos++)] = type[static_cast<std::size_t>(i)];
      }
    }
  }
  std::vector<int> recvCount(static_cast<std::size_t>(std::max(nRanks, 1)), 0);
  MPI_Alltoall(sendCount.data(), 1, MPI_INT, recvCount.data(), 1, MPI_INT, comm);
  std::vector<int> recvDispl(static_cast<std::size_t>(nRanks), 0);
  std::exclusive_scan(recvCount.begin(), recvCount.end(), recvDispl.begin(), 0);
  const int recvN = nRanks == 0 ? 0 : recvDispl.back() + recvCount.back();
  std::vector<int> recv(static_cast<std::size_t>(std::max(recvN, 1)));
  MPI_Alltoallv(send.data(), sendCount.data(), sendDispl.data(), MPI_INT, recv.data(),
                recvCount.data(), recvDispl.data(), MPI_INT, comm);
  for (int j = 0; j + 1 < recvN; j += 2) {
    const int frame = recv[static_cast<std::size_t>(j)];
    if (frame >= 0 && frame < nAtoms) {
      type[static_cast<std::size_t>(frame)] =
          std::max(type[static_cast<std::size_t>(frame)], recv[static_cast<std::size_t>(j + 1)]);
    }
  }

  std::vector<int> owned;
  for (int i = 0; i < nAtoms; i++) {
    if (owner[static_cast<std::size_t>(i)] == rank && type[static_cast<std::size_t>(i)] > 1) {
      owned.push_back(i);
      owned.push_back(type[static_cast<std::size_t>(i)]);
    }
  }
  const int ownedCount = static_cast<int>(owned.size());
  std::vector<int> counts(rank == root ? static_cast<std::size_t>(nRanks) : 0);
  MPI_Gather(&ownedCount, 1, MPI_INT, counts.data(), 1, MPI_INT, root, comm);
  std::vector<int> displs(counts.size(), 0);
  std::vector<int> all;
  if (rank == root) {
    std::exclusive_scan(counts.begin(), counts.end(), displs.begin(), 0);
    all.resize(static_cast<std::size_t>(displs.back() + counts.back()));
  }
  MPI_Gatherv(owned.data(), ownedCount, MPI_INT, all.data(), counts.data(),
              displs.data(), MPI_INT, root, comm);
  if (rank == root) {
    s.atomType.assign(static_cast<std::size_t>(nAtoms), 1);
    for (std::size_t j = 0; j + 1 < all.size(); j += 2) {
      s.atomType[static_cast<std::size_t>(all[j])] = all[j + 1];
    }
  }
  return s;
}
#endif

} // namespace seams::domain
