#include <phase.hpp>
#include <cage_enum.hpp>
#include <franzblau.hpp>
#include <rgsafemath.hpp>
#include <topo_bulk.hpp>
#include <generic.hpp>
#include <hydrogen_owner.hpp>
#include <image_row.hpp>
#include <neighbours.hpp>
#include <topo_fingerprint.hpp>
#include <vec3.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

namespace {

constexpr double kXXIa = 20.197;
constexpr double kXXIc = 7.891;
constexpr int kXXIn = 152;
constexpr double kXXIrho = 1.413; // g/cm^3, water mass 18.015

} // namespace

namespace {

bool indexBonded(const std::vector<std::vector<int>> &nList, int i, int j) {
  if (i < 0 || j < 0 || static_cast<std::size_t>(i) >= nList.size()) {
    return false;
  }
  const auto &row = nList[static_cast<std::size_t>(i)];
  return std::find(row.begin(), row.end(), j) != row.end();
}

bool prismStacked(const std::vector<int> &a, const std::vector<int> &b,
                  const std::vector<std::vector<int>> &nList) {
  if (a.size() != 6 || b.size() != 6) {
    return false;
  }
  std::unordered_set<int> vb(b.begin(), b.end());
  for (int v : a) {
    if (vb.count(v) != 0) {
      return false;
    }
  }
  for (int va : a) {
    int hits = 0;
    for (int vb0 : b) {
      if (indexBonded(nList, va, vb0)) {
        ++hits;
      }
    }
    if (hits != 1) {
      return false;
    }
  }
  return true;
}

int channelComponents(const std::vector<std::vector<int>> &six,
                      const std::vector<std::vector<int>> &nList) {
  const int n = static_cast<int>(six.size());
  if (n == 0) {
    return 0;
  }
  std::vector<int> parent(static_cast<std::size_t>(n));
  std::iota(parent.begin(), parent.end(), 0);
  auto find = [&](int x) {
    while (parent[static_cast<std::size_t>(x)] != x) {
      parent[static_cast<std::size_t>(x)] =
          parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
      x = parent[static_cast<std::size_t>(x)];
    }
    return x;
  };
  auto unite = [&](int x, int y) {
    x = find(x);
    y = find(y);
    if (x != y) {
      parent[static_cast<std::size_t>(y)] = x;
    }
  };
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      if (prismStacked(six[static_cast<std::size_t>(i)],
                       six[static_cast<std::size_t>(j)], nList)) {
        unite(i, j);
      }
    }
  }
  std::vector<int> size(static_cast<std::size_t>(n), 0);
  for (int i = 0; i < n; ++i) {
    ++size[static_cast<std::size_t>(find(i))];
  }
  int channels = 0;
  for (int s : size) {
    if (s >= 2) {
      ++channels;
    }
  }
  return channels;
}

} // namespace

int phase::openChannelCount(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList) {
  const auto sig = cage::Signature::parse("512");
  const auto rings7 =
      ring::contractibleRings(primitive::ringNetwork(nList, 7), yCloud);
  const auto closed = cage::findBySignature(rings7, nList, sig);
  if (!closed.empty()) {
    return 0;
  }
  const auto rings6 = primitive::ringNetwork(nList, 6);
  std::vector<std::vector<int>> six;
  six.reserve(rings6.size());
  for (const auto &r : rings6) {
    if (r.size() == 6) {
      six.push_back(r);
    }
  }
  return channelComponents(six, nList);
}

std::uint64_t phase::protonKey(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    int oxygenType, int hydrogenType) {
  const auto [molecule, hydrogens] =
      bond::hydrogensByMolecule(yCloud, oxygenType, hydrogenType);
  const auto id = [&](int i) { return yCloud.pts[static_cast<std::size_t>(i)].atomID; };
  // The oxygen of every molecule, the one with the highest atom ID in a molecule
  // of several.
  std::map<int, int> oxygens;
  for (int i = 0; i < yCloud.nop; i++) {
    if (yCloud.pts[static_cast<std::size_t>(i)].type != oxygenType) {
      continue;
    }
    const auto [known, added] =
        oxygens.try_emplace(molecule[static_cast<std::size_t>(i)], i);
    if (!added && id(known->second) <= id(i)) {
      known->second = i;
    }
  }
  const gen::FracBox box = gen::makeFracBox(yCloud);
  std::uint64_t key = 1469598103934665603ULL;
  for (const auto &[number, oxygen] : oxygens) {
    const auto held = hydrogens.find(number);
    if (held == hydrogens.end()) {
      continue;
    }
    for (const int hydrogen : held->second) {
      const auto dr = gen::relDist(box, yCloud, hydrogen, oxygen);
      const int bx = static_cast<int>(rgsafemath::round_inline(dr[0] * 4.0));
      const int by = static_cast<int>(rgsafemath::round_inline(dr[1] * 4.0));
      const int bz = static_cast<int>(rgsafemath::round_inline(dr[2] * 4.0));
      const std::uint64_t word =
          (static_cast<std::uint64_t>(static_cast<uint32_t>(bx)) << 32) ^
          (static_cast<std::uint64_t>(static_cast<uint32_t>(by)) << 16) ^
          static_cast<std::uint64_t>(static_cast<uint32_t>(bz));
      key ^= word;
      key *= 1099511628211ULL;
    }
  }
  return key;
}

double phase::hydrogenMSD(
    const molSys::PointCloud<molSys::Point<double>, double> &frame0,
    const molSys::PointCloud<molSys::Point<double>, double> &frame1,
    int hydrogenType) {
  std::unordered_map<int, int> idx0;
  for (int i = 0; i < frame0.nop; ++i) {
    const auto &p = frame0.pts[static_cast<std::size_t>(i)];
    if (p.type == hydrogenType) {
      idx0[p.atomID] = i;
    }
  }
  const gen::FracBox box = gen::makeFracBox(frame0);
  double acc = 0.0;
  int n = 0;
  for (const auto &p : frame1.pts) {
    if (p.type != hydrogenType) {
      continue;
    }
    const auto it = idx0.find(p.atomID);
    if (it == idx0.end()) {
      continue;
    }
    const auto dr = gen::relDistFromPoint(box, frame0, it->second, p.x, p.y, p.z);
    acc += seams::vec3::squared(dr);
    ++n;
  }
  return n > 0 ? acc / static_cast<double>(n)
               : std::numeric_limits<double>::quiet_NaN();
}

phase::IceXXIHit phase::iceXXILibrary(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  IceXXIHit hit;
  hit.nSites = yCloud.nop;
  if (yCloud.box.size() >= 3) {
    // box[0..2] are bound spans. Tilt makes those longer than a and c.
    double lengths[3] = {0.0, 0.0, 0.0};
    nneigh::dumpCellLengths(yCloud, lengths);
    hit.a = 0.5 * (lengths[0] + lengths[1]);
    hit.c = lengths[2];
  }
  const double vol = nneigh::dumpVolume(yCloud);
  const double mass = static_cast<double>(yCloud.nop) * 18.015 / 6.02214076e23;
  hit.density = vol > 0.0 ? (mass / (vol * 1e-24)) : 0.0;
  const bool nOk = yCloud.nop == kXXIn;
  const bool aOk = std::fabs(hit.a - kXXIa) < 0.4;
  const bool cOk = std::fabs(hit.c - kXXIc) < 0.3;
  const bool rhoOk = std::fabs(hit.density - kXXIrho) < 0.08;
  // Ice I uses 3.5 A; ice XXI at 1.413 g/cm3 has a 3.0 A first shell.
  // Four-nearest neighbours are the tetrahedral graph in both cells.
  auto nList = nneigh::kNearestNeighbourList(yCloud, 4, 3.5, 1, true);
  nList = nneigh::neighbourListByIndex(yCloud, nList);
  double coord = 0.0;
  for (const auto &row : nList) {
    if (!row.empty()) {
      coord += static_cast<double>(row.size() - 1);
    }
  }
  hit.meanCoord = nList.empty() ? 0.0 : coord / static_cast<double>(nList.size());
  const auto fp = topo::fingerprint(nList, 2, 7);
  hit.nSix = (fp.ringCensus.size() > 6) ? fp.ringCensus[6] : 0;
  hit.nClasses = static_cast<int>(fp.classes.size());
  const bool tetra = hit.meanCoord >= 3.5 && hit.meanCoord <= 4.5;
  // Lee I-42d: ~112 six-rings, several independent O sites.
  // Ice I on 152 sites: ~304 six-rings and one local-key class.
  const bool ringsOk = hit.nSix >= 80 && hit.nSix <= 160;
  const bool classesOk = hit.nClasses >= 2;
  hit.match = nOk && aOk && cOk && rhoOk && tetra && ringsOk && classesOk;
  return hit;
}

std::vector<double> phase::localDensity(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double rcut) {
  std::vector<double> rho(static_cast<std::size_t>(yCloud.nop), 0.0);
  const double r2 = rcut * rcut;
  const double vol = (4.0 / 3.0) * 3.14159265358979323846 * rcut * rcut * rcut;
  const gen::ImageRow images(yCloud);
  const std::vector<double> xyz = gen::ImageRow::pack(yCloud);
  const auto nop = static_cast<std::size_t>(std::max(yCloud.nop, 0));
  std::vector<double> row(nop);
  for (std::size_t i = 0; i < nop; i++) {
    if (!images.squared(&xyz[3 * i], xyz.data(), nop, row.data(), r2)) {
      for (std::size_t j = 0; j < nop; j++) {
        row[j] =
            seams::vec3::squared(gen::relDist(yCloud, static_cast<int>(j), static_cast<int>(i)));
      }
    }
    row[i] = r2;
    int n = 0;
    for (const double d2 : row) {
      n += d2 < r2 ? 1 : 0;
    }
    rho[i] = static_cast<double>(n) / vol;
  }
  return rho;
}

double phase::frameDensity(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double molarMass) {
  const double vol = nneigh::dumpVolume(yCloud);
  const double mass =
      static_cast<double>(yCloud.nop) * molarMass / 6.02214076e23;
  return vol > 0.0 ? (mass / (vol * 1e-24)) : 0.0;
}

double phase::frameDensity(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  // Water. A solute or a salt needs the molar-mass overload.
  return frameDensity(yCloud, 18.015);
}

phase::GlassKind phase::glassFromDensity(double rho, double iceMax,
                                         double ldaMax, double mdaMin) {
  if (rho < iceMax) {
    return GlassKind::ice;
  }
  if (rho < ldaMax) {
    return GlassKind::lda;
  }
  if (rho < mdaMin) {
    return GlassKind::mda;
  }
  return GlassKind::hda;
}

phase::GlassKind phase::glassFromDensity(double rho, double iceMax,
                                         double mdaMin) {
  return glassFromDensity(rho, iceMax, 0.5 * (iceMax + mdaMin), mdaMin);
}

phase::GlassKind phase::glassFromDensity(double rho) {
  return glassFromDensity(rho, phase::kIceNumberDensityMax, 0.040, 0.070);
}
