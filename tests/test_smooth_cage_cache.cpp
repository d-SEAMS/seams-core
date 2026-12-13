// Copyright (c) d-SEAMS developers
// The prism and chain indexes depend on which bonds are zero, not on the
// value of a nonzero bond. This file reaches those keys through the
// workspace. The headers included above the access macro are unaffected.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#define private public
#include <smooth_cv.hpp>
#undef private

namespace {

struct Frame {
  std::vector<double> xyz;
  double box9[9]{};
  std::size_t n = 0;
};

Frame readInterface() {
  std::ifstream in("traj/interface_f0.lammpstrj");
  REQUIRE(in.good());
  std::string line;
  int n = 0;
  double lo[3]{};
  double hi[3]{};
  bool saw = false;
  while (std::getline(in, line)) {
    if (line.rfind("ITEM: NUMBER OF ATOMS", 0) == 0) {
      REQUIRE(static_cast<bool>(std::getline(in, line)));
      n = std::stoi(line);
    } else if (line.rfind("ITEM: BOX BOUNDS", 0) == 0) {
      for (int d = 0; d < 3; ++d) {
        REQUIRE(static_cast<bool>(std::getline(in, line)));
        std::istringstream row(line);
        REQUIRE(static_cast<bool>(row >> lo[d] >> hi[d]));
      }
    } else if (line.rfind("ITEM: ATOMS", 0) == 0) {
      saw = true;
      break;
    }
  }
  REQUIRE(saw);
  REQUIRE(n == 864);
  std::vector<std::pair<int, std::array<double, 3>>> rows;
  rows.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    REQUIRE(static_cast<bool>(std::getline(in, line)));
    std::istringstream row(line);
    int id = 0;
    int type = 0;
    std::array<double, 3> xyz{};
    REQUIRE(static_cast<bool>(row >> id >> type >> xyz[0] >> xyz[1] >> xyz[2]));
    rows.push_back({id, xyz});
  }
  std::sort(rows.begin(), rows.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });
  Frame frame;
  frame.n = static_cast<std::size_t>(n);
  for (int d = 0; d < 3; ++d) {
    frame.box9[d] = lo[d];
    frame.box9[3 + d] = hi[d] - lo[d];
  }
  for (const auto &row : rows) {
    frame.xyz.push_back(row.second[0]);
    frame.xyz.push_back(row.second[1]);
    frame.xyz.push_back(row.second[2]);
  }
  return frame;
}

smooth::Cloud cloudOf(const Frame &frame) {
  smooth::Cloud cloud;
  cloud.nop = static_cast<int>(frame.n);
  cloud.box = {frame.box9[3] - frame.box9[0], frame.box9[4] - frame.box9[1],
               frame.box9[5] - frame.box9[2]};
  for (int i = 0; i < cloud.nop; ++i) {
    molSys::Point<double> point;
    point.type = 1;
    point.atomID = i;
    point.x = frame.xyz[3 * static_cast<std::size_t>(i)];
    point.y = frame.xyz[3 * static_cast<std::size_t>(i) + 1];
    point.z = frame.xyz[3 * static_cast<std::size_t>(i) + 2];
    cloud.pts.push_back(point);
    cloud.idIndexMap[i] = i;
  }
  return cloud;
}

double mic(double d, double length) { return d - length * std::nearbyint(d / length); }

double separation(const smooth::Cloud &cloud, int i, int j) {
  const auto &a = cloud.pts[static_cast<std::size_t>(i)];
  const auto &b = cloud.pts[static_cast<std::size_t>(j)];
  const double x = mic(b.x - a.x, cloud.box[0]);
  const double y = mic(b.y - a.y, cloud.box[1]);
  const double z = mic(b.z - a.z, cloud.box[2]);
  return std::sqrt(x * x + y * y + z * z);
}

bool patternOf(const std::vector<double> &s, std::vector<char> &out) {
  out.resize(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) {
    out[i] = s[i] == 0.0 ? 1 : 0;
  }
  return true;
}

void evaluate(smooth::Workspace &ws, smooth::Cloud &cloud, double &prism, double &cage,
              double &equator) {
  prism = ws.value(cloud, smooth::Kind::PrismStacks, 0, nullptr);
  cage = ws.value(cloud, smooth::Kind::CageLabel, 1, nullptr);
  equator = ws.value(cloud, smooth::Kind::EquatorCount, 0, nullptr);
}

} // namespace

TEST_CASE("cage indexes follow the zero pattern of the bonds", "[smooth_cv][cage_cache]") {
  const Frame frame = readInterface();
  auto cloud = cloudOf(frame);
  const double dMax = 3.5;
  const double skin = 0.5;
  smooth::Workspace ws(smooth::makeSwitch(0.3, 2.6, 6, 12, 3.0, dMax), 6);
  std::vector<int> selected(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    selected[static_cast<std::size_t>(i)] = i;
  }
  ws.rebuild(cloud, selected, skin);
  double prism = 0.0;
  double cage = 0.0;
  double equator = 0.0;
  evaluate(ws, cloud, prism, cage, equator);
  REQUIRE(ws.cage_.prismsReady);
  REQUIRE(ws.cage_.chainsReady);
  const auto prismKey = ws.cage_.prismsAt;
  const auto chainKey = ws.cage_.chainsAt;
  const auto weights = ws.s_;
  int open = -1;
  double margin = std::numeric_limits<double>::infinity();
  for (std::size_t e = 0; e < ws.topo_.edges.size(); ++e) {
    const double r = separation(cloud, ws.topo_.edges[e][0], ws.topo_.edges[e][1]);
    margin = std::min(margin, std::fabs(r - dMax));
    if (open < 0 && weights[e] > 0.0 && weights[e] < 1.0) {
      open = static_cast<int>(e);
    }
  }
  REQUIRE(open >= 0);
  REQUIRE(margin > 0.0);
  const int atom = ws.topo_.edges[static_cast<std::size_t>(open)][0];
  const int other = ws.topo_.edges[static_cast<std::size_t>(open)][1];
  const auto &pa = cloud.pts[static_cast<std::size_t>(atom)];
  const auto &pb = cloud.pts[static_cast<std::size_t>(other)];
  const double dx = mic(pb.x - pa.x, cloud.box[0]);
  const double dy = mic(pb.y - pa.y, cloud.box[1]);
  const double dz = mic(pb.z - pa.z, cloud.box[2]);
  const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
  REQUIRE(r > 0.0);
  const double step = std::min(1e-3, margin * 0.5);
  REQUIRE(step > 0.0);
  cloud.pts[static_cast<std::size_t>(atom)].x += step * dx / r;
  cloud.pts[static_cast<std::size_t>(atom)].y += step * dy / r;
  cloud.pts[static_cast<std::size_t>(atom)].z += step * dz / r;

  double prism2 = 0.0;
  double cage2 = 0.0;
  double equator2 = 0.0;
  evaluate(ws, cloud, prism2, cage2, equator2);
  bool weightChanged = false;
  for (std::size_t e = 0; e < weights.size(); ++e) {
    weightChanged = weightChanged || ws.s_[e] != weights[e];
  }
  std::vector<char> before;
  std::vector<char> after;
  patternOf(weights, before);
  patternOf(ws.s_, after);
  const bool patternSame = before == after;
  const bool prismHeld = ws.cage_.prismsAt == prismKey;
  const bool chainHeld = ws.cage_.chainsAt == chainKey;
  std::fprintf(stderr,
               "cache same-pattern weight_changed %d pattern_same %d prism_held %d chain_held %d "
               "prism %.17g cage %.17g equator %.17g\n",
               static_cast<int>(weightChanged), static_cast<int>(patternSame),
               static_cast<int>(prismHeld), static_cast<int>(chainHeld), prism2, cage2, equator2);
  REQUIRE(weightChanged);
  REQUIRE(patternSame);
  REQUIRE(prismHeld);
  REQUIRE(chainHeld);
  smooth::Workspace fresh(smooth::makeSwitch(0.3, 2.6, 6, 12, 3.0, dMax), 6);
  fresh.rebuild(cloud, selected, skin);
  double freshPrism = 0.0;
  double freshCage = 0.0;
  double freshEquator = 0.0;
  evaluate(fresh, cloud, freshPrism, freshCage, freshEquator);
  REQUIRE(prism2 == freshPrism);
  REQUIRE(cage2 == freshCage);
  REQUIRE(equator2 == freshEquator);

  const auto heldPrism = ws.cage_.prismsAt;
  const auto heldChain = ws.cage_.chainsAt;
  int crossing = -1;
  double gap = std::numeric_limits<double>::infinity();
  for (std::size_t e = 0; e < ws.topo_.edges.size(); ++e) {
    if (!(ws.s_[e] > 0.0)) {
      continue;
    }
    const double dist = separation(cloud, ws.topo_.edges[e][0], ws.topo_.edges[e][1]);
    if (dist < dMax && dMax - dist < gap) {
      gap = dMax - dist;
      crossing = static_cast<int>(e);
    }
  }
  REQUIRE(crossing >= 0);
  const int ca = ws.topo_.edges[static_cast<std::size_t>(crossing)][0];
  const int cb = ws.topo_.edges[static_cast<std::size_t>(crossing)][1];
  const double cx = mic(cloud.pts[static_cast<std::size_t>(cb)].x - cloud.pts[static_cast<std::size_t>(ca)].x,
                         cloud.box[0]);
  const double cy = mic(cloud.pts[static_cast<std::size_t>(cb)].y - cloud.pts[static_cast<std::size_t>(ca)].y,
                         cloud.box[1]);
  const double cz = mic(cloud.pts[static_cast<std::size_t>(cb)].z - cloud.pts[static_cast<std::size_t>(ca)].z,
                         cloud.box[2]);
  const double cr = std::sqrt(cx * cx + cy * cy + cz * cz);
  REQUIRE(cr > 0.0);
  const double push = dMax - cr + 0.05;
  REQUIRE(push > 0.0);
  cloud.pts[static_cast<std::size_t>(ca)].x -= push * cx / cr;
  cloud.pts[static_cast<std::size_t>(ca)].y -= push * cy / cr;
  cloud.pts[static_cast<std::size_t>(ca)].z -= push * cz / cr;
  double prism3 = 0.0;
  double cage3 = 0.0;
  double equator3 = 0.0;
  evaluate(ws, cloud, prism3, cage3, equator3);
  std::vector<char> crossed;
  patternOf(ws.s_, crossed);
  const bool patternMoved = crossed != after;
  const bool prismRebuilt = ws.cage_.prismsAt != heldPrism;
  const bool chainRebuilt = ws.cage_.chainsAt != heldChain;
  smooth::Workspace again(smooth::makeSwitch(0.3, 2.6, 6, 12, 3.0, dMax), 6);
  again.rebuild(cloud, selected, skin);
  double againPrism = 0.0;
  double againCage = 0.0;
  double againEquator = 0.0;
  evaluate(again, cloud, againPrism, againCage, againEquator);
  std::fprintf(stderr,
               "cache new-pattern pattern_moved %d prism_rebuilt %d chain_rebuilt %d "
               "prism %.17g fresh %.17g cage %.17g fresh %.17g\n",
               static_cast<int>(patternMoved), static_cast<int>(prismRebuilt),
               static_cast<int>(chainRebuilt), prism3, againPrism, cage3, againCage);
  REQUIRE(patternMoved);
  REQUIRE(prismRebuilt);
  REQUIRE(chainRebuilt);
  REQUIRE(prism3 == againPrism);
  REQUIRE(cage3 == againCage);
  REQUIRE(equator3 == againEquator);
}

TEST_CASE("cage indexes follow the zero pattern when a ring product underflows",
          "[smooth_cv][cage_cache]") {
  const Frame frame = readInterface();
  const auto cloud = cloudOf(frame);
  std::vector<int> selected(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    selected[static_cast<std::size_t>(i)] = i;
  }
  // Every nonzero bond is set to one value, so both workspaces share one
  // zero pattern. Two bonds of 1e-170 multiply to 0 in double.
  const auto indexed = [&](double nonzero) {
    smooth::Workspace ws(smooth::makeSwitch(0.3, 2.6, 6, 12, 3.0, 3.5), 6);
    ws.rebuild(cloud, selected, 0.5);
    for (double &s : ws.s_) {
      if (s != 0.0) {
        s = nonzero;
      }
    }
    ws.refreshHexPairs();
    ws.ensurePrisms();
    ws.ensureChains();
    return std::array<std::size_t, 4>{ws.topo_.hexPairs.size(), ws.cage_.prisms.size(),
                                      ws.cage_.contribs.size(), ws.cage_.chains.size()};
  };
  const auto unit = indexed(1.0);
  const auto tiny = indexed(1e-170);
  std::fprintf(stderr,
               "cache underflow hex_pairs %zu/%zu prisms %zu/%zu contribs %zu/%zu chains %zu/%zu\n",
               unit[0], tiny[0], unit[1], tiny[1], unit[2], tiny[2], unit[3], tiny[3]);
  REQUIRE(unit[0] > 0);
  REQUIRE(unit[1] > 0);
  REQUIRE(unit[2] > 0);
  REQUIRE(tiny == unit);
}

TEST_CASE("the hexagon-pair count reads the index without writing it",
          "[smooth_cv][cage_cache]") {
  const Frame frame = readInterface();
  const auto cloud = cloudOf(frame);
  std::vector<int> selected(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    selected[static_cast<std::size_t>(i)] = i;
  }
  smooth::Workspace ws(smooth::makeSwitch(0.3, 2.6, 6, 12, 3.0, 3.5), 6);
  ws.rebuild(cloud, selected, 0.5);
  REQUIRE(ws.hexZero_.empty());
  REQUIRE(ws.topo_.hexPairs.empty());
  const std::size_t counted = ws.hexPairCount();
  REQUIRE(counted > 0);
  REQUIRE(ws.hexZero_.empty());
  REQUIRE(ws.topo_.hexPairs.empty());
  ws.refreshHexPairs();
  REQUIRE(ws.topo_.hexPairs.size() == counted);
  REQUIRE(ws.hexPairCount() == counted);
}
