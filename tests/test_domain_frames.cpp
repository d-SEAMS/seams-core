// Run under mpiexec at any rank count. Frames follow each other, most of them
// with the same number of atoms, and each analysis of a frame has to give what
// one process gets from that frame alone. A rank works on its own copy of a
// part of the frame: the choice of the atoms, the cell, the positions and the
// identities all have to be those of the frame that was passed.

#include "domain_frames.hpp"
#include "slab_frames.hpp"

#include <bop.hpp>
#include <domain.hpp>
#include <neighbours.hpp>

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

namespace {

using Cloud = seams::domain::Cloud;
using Frames = std::vector<std::pair<std::string, Cloud>>;

constexpr double kCutoff = 3.5;
constexpr int kDepth = 6;

int gBad = 0;

void report(MPI_Comm comm, const std::string &frame, const char *step, const char *what,
            int atom) {
  int rank = 0;
  int nRanks = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nRanks);
  gBad++;
  std::fprintf(stderr, "rank %d of %d: %s, %s: %s (atom %d)\n", rank, nRanks, frame.c_str(),
               step, what, atom);
}

// Displacements in [-1, 1), the same ones with every standard library
class Draw {
public:
  explicit Draw(std::uint64_t seed) : state_(seed) {}
  double operator()() {
    state_ = state_ * 6364136223846793005ull + 1442695040888963407ull;
    return static_cast<double>(static_cast<std::int64_t>(state_) >> 11) * 0x1p-52;
  }

private:
  std::uint64_t state_;
};

double wrapped(double x, double low, double length) {
  double s = x - low;
  s -= length * std::floor(s / length);
  return s < length ? low + s : low;
}

void wrap(Cloud &cloud) {
  for (auto &p : cloud.pts) {
    p.x = wrapped(p.x, cloud.boxLow[0], cloud.box[0]);
    p.y = wrapped(p.y, cloud.boxLow[1], cloud.box[1]);
    p.z = wrapped(p.z, cloud.boxLow[2], cloud.box[2]);
  }
}

// Atom i gets the ID first + step * i. A step of more than four makes the
// largest ID larger than four times the number of atoms, where the kernels
// look an ID up in the map of the cloud and not in a table.
void number(Cloud &cloud, int first, int step) {
  cloud.idIndexMap.clear();
  for (int i = 0; i < cloud.nop; i++) {
    auto &p = cloud.pts[static_cast<std::size_t>(i)];
    p.atomID = first + step * i;
    p.molID = p.atomID / 3;
    cloud.idIndexMap[p.atomID] = i;
  }
}

// Ice below water, with the origin in the middle of the box
Cloud slab(int mx, int my, int mz) {
  Cloud cloud = seams::frames::iceLattice(mx, my, mz);
  seams::frames::meltUpperHalf(cloud);
  for (int d = 0; d < 3; d++) {
    cloud.boxLow[static_cast<std::size_t>(d)] = -0.5 * cloud.box[static_cast<std::size_t>(d)];
  }
  for (auto &p : cloud.pts) {
    p.x += cloud.boxLow[0];
    p.y += cloud.boxLow[1];
    p.z += cloud.boxLow[2];
  }
  wrap(cloud);
  number(cloud, 3, 5);
  return cloud;
}

Cloud shifted(Cloud cloud, double a, double b, double c) {
  for (auto &p : cloud.pts) {
    p.x += a * cloud.box[0];
    p.y += b * cloud.box[1];
    p.z += c * cloud.box[2];
  }
  wrap(cloud);
  return cloud;
}

Cloud meltedAnew(Cloud cloud) {
  Draw draw(2201);
  for (auto &p : cloud.pts) {
    if (p.z >= 0.0) {
      p.x += 1.5 * draw();
      p.y += 1.5 * draw();
      p.z += 1.5 * draw();
    }
  }
  wrap(cloud);
  return cloud;
}

// The same atoms at the same places under other indices
Cloud reversed(Cloud cloud) {
  std::reverse(cloud.pts.begin(), cloud.pts.end());
  for (int i = 0; i < cloud.nop; i++) {
    cloud.idIndexMap[cloud.pts[static_cast<std::size_t>(i)].atomID] = i;
  }
  return cloud;
}

Cloud strained(Cloud cloud, double a, double b, double c) {
  const std::array<double, 3> by = {a, b, c};
  for (std::size_t d = 0; d < 3; d++) {
    cloud.box[d] *= by[d];
    cloud.boxLow[d] *= by[d];
  }
  for (auto &p : cloud.pts) {
    p.x *= a;
    p.y *= b;
    p.z *= c;
  }
  wrap(cloud);
  return cloud;
}

// An even number of atoms around the origin changes the signs of its
// coordinates, and no other bit of the frame changes
Cloud middleInverted(Cloud cloud) {
  std::vector<std::size_t> middle;
  for (std::size_t i = 0; i < cloud.pts.size(); i++) {
    const auto &p = cloud.pts[i];
    if (std::fabs(p.x) < 0.3 * cloud.box[0] && std::fabs(p.y) < 0.3 * cloud.box[1] &&
        std::fabs(p.z) < 0.3 * cloud.box[2]) {
      middle.push_back(i);
    }
  }
  if (middle.size() % 2 != 0) {
    middle.pop_back();
  }
  for (const std::size_t i : middle) {
    auto &p = cloud.pts[i];
    p.x = -p.x;
    p.y = -p.y;
    p.z = -p.z;
  }
  return cloud;
}

Cloud without(Cloud cloud, int last) {
  for (int k = 0; k < last; k++) {
    cloud.idIndexMap.erase(cloud.pts.back().atomID);
    cloud.pts.pop_back();
  }
  cloud.nop -= last;
  return cloud;
}

// The slab in a cell with tilts xy, xz and yz, stored as a dump stores it
Cloud sheared(const Cloud &from, double xy, double xz, double yz) {
  Cloud cloud = from;
  const double lx = from.box[0];
  const double ly = from.box[1];
  const double lz = from.box[2];
  const double xmin = std::min({0.0, xy, xz, xy + xz});
  const double xmax = std::max({0.0, xy, xz, xy + xz});
  cloud.box = {lx + xmax - xmin, ly + std::max(0.0, yz) - std::min(0.0, yz), lz, xy, xz, yz};
  cloud.boxLow = {xmin, std::min(0.0, yz), 0.0};
  for (auto &p : cloud.pts) {
    const double b = (p.y - from.boxLow[1]) / ly;
    const double c = (p.z - from.boxLow[2]) / lz;
    p.x = p.x - from.boxLow[0] + xy * b + xz * c;
    p.y = p.y - from.boxLow[1] + yz * c;
    p.z = p.z - from.boxLow[2];
  }
  return cloud;
}

Frames frames() {
  const Cloud first = slab(6, 6, 6);
  Cloud renamed = first;
  number(renamed, 5000000, 7);
  const Cloud moved = shifted(first, 0.31, 0.17, 0.23);
  Frames list;
  list.emplace_back("the first frame", first);
  list.emplace_back("the middle inverted", middleInverted(first));
  list.emplace_back("every atom moved", moved);
  list.emplace_back("the same places, other indices", reversed(moved));
  list.emplace_back("the liquid melted anew", meltedAnew(first));
  list.emplace_back("the first frame again", first);
  list.emplace_back("other IDs", renamed);
  list.emplace_back("another cell", strained(renamed, 1.01, 0.99, 1.02));
  list.emplace_back("a long cell", slab(4, 6, 9));
  list.emplace_back("the long cell along x", slab(9, 6, 4));
  list.emplace_back("fewer atoms", without(first, 8));
  list.emplace_back("a tilted cell", sheared(first, 2.5, -1.5, 1.0));
  list.emplace_back("the tilted cell, moved", sheared(moved, 2.5, -1.5, 1.0));
  list.emplace_back("another tilt", sheared(moved, -3.0, 2.0, 1.5));
  // Ranks without an atom of their own
  list.emplace_back("a single atom", without(first, first.nop - 1));
  list.emplace_back("no atoms", without(first, first.nop));
  list.emplace_back("the first frame at the end", first);
  return list;
}

// What one process gets from a frame
struct Serial {
  std::vector<std::vector<int>> rows; // indices, the atom itself first
  std::vector<int> label;
  chill::SteinhardtQl q6;
  seams::domain::RingSummary rings;
};

Serial serialOf(const Cloud &frame) {
  Serial serial;
  serial.rows = nneigh::getNewNeighbourListByIndex(frame, kCutoff);
  const auto byId = nneigh::neighListO(kCutoff, frame, 1);
  Cloud labelled = frame;
  chill::classifyBonds(labelled, byId, chill::chillPlusRule(), false);
  chill::getIceTypePlusNoPrint(labelled, byId, false, true);
  for (const auto &p : labelled.pts) {
    serial.label.push_back(static_cast<int>(p.iceType));
  }
  serial.q6 = chill::steinhardtQl(frame, byId, 6);
  serial.rings = seams::domain::summarize(sortedRowRings(frame, kCutoff, kDepth), frame.nop,
                                          kDepth);
  return serial;
}

// The atoms this rank answers for after a distributed call
std::vector<int> ownedAtoms(const Cloud &frame, MPI_Comm comm) {
  int nRanks = 1;
  MPI_Comm_size(comm, &nRanks);
  std::vector<int> owned;
  if (nRanks == 1) {
    for (int i = 0; i < frame.nop; i++) {
      owned.push_back(i);
    }
    return owned;
  }
  const auto &share = seams::domain::gatheredWork().share;
  for (std::size_t k = 0; k < share.local.size() && k < share.owned.size(); k++) {
    if (share.owned[k] && share.local[k] >= 0 && share.local[k] < frame.nop) {
      owned.push_back(share.local[k]);
    }
  }
  return owned;
}

// The cloud of the last gather is the listed part of this frame, the ranks
// divide the frame between them, and an owned atom has its partners at hand
void checkWork(const std::string &name, const char *step, const Cloud &frame,
               const Serial &serial, bool withIds, MPI_Comm comm) {
  const auto &work = seams::domain::gatheredWork();
  const auto &share = work.share;
  std::vector<int> owners(static_cast<std::size_t>(frame.nop), 0);
  for (const int i : ownedAtoms(frame, comm)) {
    owners[static_cast<std::size_t>(i)]++;
  }
  MPI_Allreduce(MPI_IN_PLACE, owners.data(), frame.nop, MPI_INT, MPI_SUM, comm);
  const auto lost =
      std::find_if(owners.begin(), owners.end(), [](int count) { return count != 1; });
  if (lost != owners.end()) {
    report(comm, name, step, "not owned by one rank", static_cast<int>(lost - owners.begin()));
  }

  if (share.owned.size() != share.local.size() || share.owner.size() != share.local.size() ||
      !std::is_sorted(share.local.begin(), share.local.end())) {
    report(comm, name, step, "the share is not a list of atoms", -1);
    return;
  }
  if (!share.local.empty() && (share.local.front() < 0 || share.local.back() >= frame.nop)) {
    report(comm, name, step, "the share lists an atom that the frame lacks",
           share.local.back());
    return;
  }
  const Cloud want = seams::domain::subCloud(frame, share.local);
  const Cloud &got = work.cloud;
  if (got.box != want.box || got.boxLow != want.boxLow || got.boxEdges != want.boxEdges ||
      got.currentFrame != want.currentFrame) {
    report(comm, name, step, "the cell or the number of another frame", -1);
  }
  if (got.nop != want.nop || got.pts.size() != want.pts.size()) {
    report(comm, name, step, "the working cloud has another size", got.nop);
    return;
  }
  for (std::size_t k = 0; k < want.pts.size(); k++) {
    const auto &g = got.pts[k];
    const auto &w = want.pts[k];
    if (g.x != w.x || g.y != w.y || g.z != w.z) {
      report(comm, name, step, "the position of another frame", share.local[k]);
      break;
    }
    if (g.atomID != w.atomID || g.molID != w.molID || g.type != w.type) {
      report(comm, name, step, "the identity of another atom", share.local[k]);
      break;
    }
  }
  if (withIds && got.idIndexMap != want.idIndexMap) {
    report(comm, name, step, "the IDs of another cloud", -1);
  }
  std::vector<char> here(static_cast<std::size_t>(frame.nop), 0);
  for (const int i : share.local) {
    here[static_cast<std::size_t>(i)] = 1;
  }
  for (const int i : ownedAtoms(frame, comm)) {
    const auto &row = serial.rows[static_cast<std::size_t>(i)];
    for (std::size_t j = 1; j < row.size(); j++) {
      if (!here[static_cast<std::size_t>(row[j])]) {
        report(comm, name, step, "a partner of an owned atom is missing", i);
        return;
      }
    }
  }
}

// Each ghost gets the two numbers its owner wrote
void checkExchange(const std::string &name, const char *step, MPI_Comm comm) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  const auto &share = seams::domain::gatheredWork().share;
  const std::size_t n = share.local.size();
  std::vector<double> value(2 * n + 2, -1.0);
  for (std::size_t k = 0; k < n; k++) {
    if (share.owned[k]) {
      value[2 * k] = share.local[k];
      value[2 * k + 1] = rank;
    }
  }
  seams::domain::postBoundaryValues(value.data(), 2, comm);
  seams::domain::waitBoundaryValues();
  for (std::size_t k = 0; k < n; k++) {
    if (value[2 * k] != share.local[k] || value[2 * k + 1] != share.owner[k]) {
      report(comm, name, step, "a ghost has not the value of its owner", share.local[k]);
      break;
    }
  }
}

void checkLabels(const std::string &name, const char *step, const Cloud &frame,
                 const Serial &serial, MPI_Comm comm) {
  int nRanks = 1;
  MPI_Comm_size(comm, &nRanks);
  Cloud got = frame;
  chill::distributedChillPlus(got, kCutoff, chill::chillPlusRule(), true, comm);
  for (const int i : ownedAtoms(frame, comm)) {
    if (static_cast<int>(got.pts[static_cast<std::size_t>(i)].iceType) !=
        serial.label[static_cast<std::size_t>(i)]) {
      report(comm, name, step, "another label", i);
      break;
    }
  }
  if (nRanks > 1) {
    checkWork(name, step, frame, serial, true, comm);
    checkExchange(name, step, comm);
  }
}

void checkOrder(const std::string &name, const Cloud &frame, const Serial &serial,
                MPI_Comm comm) {
  const char *step = "q6";
  int nRanks = 1;
  MPI_Comm_size(comm, &nRanks);
  const auto got = chill::distributedSteinhardt(frame, kCutoff, 6, comm);
  for (const int i : ownedAtoms(frame, comm)) {
    const std::size_t at = static_cast<std::size_t>(i);
    if (!(std::fabs(got.ql[at] - serial.q6.ql[at]) <= 1e-15) ||
        !(std::fabs(got.qlBar[at] - serial.q6.qlBar[at]) <= 1e-15)) {
      report(comm, name, step, "another bond order", i);
      break;
    }
  }
  if (nRanks > 1) {
    checkWork(name, step, frame, serial, true, comm);
    checkExchange(name, step, comm);
  }
}

void checkRings(const std::string &name, const Cloud &frame, const Serial &serial,
                MPI_Comm comm) {
  const char *step = "rings";
  int rank = 0;
  int nRanks = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nRanks);
  const auto got = seams::domain::reduceRings(frame, kCutoff, kDepth, comm);
  if (got.sizeCount != serial.rings.sizeCount) {
    report(comm, name, step, "other ring counts", -1);
  }
  if (rank == 0 && got.atomType != serial.rings.atomType) {
    report(comm, name, step, "other ring sizes of the atoms", -1);
  }
  // A tilted cell reads the rows of the whole frame and gathers nothing. The
  // rings go by index, so their cloud needs no map of IDs.
  if (nRanks > 1 && frame.box.size() == 3) {
    checkWork(name, step, frame, serial, false, comm);
    checkExchange(name, step, comm);
  }
}

void checkFrame(const std::string &name, const Cloud &frame, const Serial &serial,
                MPI_Comm comm) {
  checkLabels(name, "CHILL+", frame, serial, comm);
  checkOrder(name, frame, serial, comm);
  checkRings(name, frame, serial, comm);
  checkLabels(name, "CHILL+ after the rings", frame, serial, comm);
  seams::domain::gatherWork(frame, kCutoff, comm);
  checkWork(name, "gather", frame, serial, true, comm);
  checkExchange(name, "gather", comm);
}

} // namespace

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  const Frames list = frames();
  std::vector<Serial> serial;
  for (const auto &[name, frame] : list) {
    serial.push_back(serialOf(frame));
    const auto &labels = serial.back().label;
    if (frame.nop > 1 && (serial.back().rings.sizeCount[6] == 0 ||
                          std::count(labels.begin(), labels.end(), labels.front()) ==
                              static_cast<std::ptrdiff_t>(labels.size()))) {
      report(MPI_COMM_WORLD, name, "one process", "no rings or a single label", -1);
    }
  }
  // The cells of linkcell, the geometric blocks, and one after the other
  const std::vector<std::pair<const char *, std::vector<int>>> passes = {
      {"cells", {0}}, {"blocks", {1}}, {"blocks and cells", {1, 2}}};
  for (const auto &[pass, modes] : passes) {
    for (std::size_t f = 0; f < list.size(); f++) {
      for (const int mode : modes) {
        seams::domain::setCutMode(mode);
        checkFrame(std::string(pass) + ", " + list[f].first, list[f].second, serial[f],
                   MPI_COMM_WORLD);
      }
    }
  }
  seams::domain::setCutMode(0);
  // The first two ranks trade places and the others stay where they are
  MPI_Comm traded = MPI_COMM_NULL;
  MPI_Comm_split(MPI_COMM_WORLD, 0, rank < 2 ? 1 - rank : rank, &traded);
  checkFrame("traded ranks, the first frame", list.front().second, serial.front(), traded);
  checkFrame("ranks in order, the first frame", list.front().second, serial.front(),
             MPI_COMM_WORLD);
  MPI_Comm_free(&traded);

  int anyBad = 0;
  MPI_Allreduce(&gBad, &anyBad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0) {
    std::printf("%zu frames, %d differences\n", list.size(), anyBad);
  }
  MPI_Finalize();
  return anyBad == 0 ? 0 : 1;
}
