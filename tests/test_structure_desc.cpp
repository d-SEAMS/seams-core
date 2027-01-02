#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "crystal_lattice.hpp"

#include <Eigen/Geometry>
#include <bop.hpp>
#include <generic.hpp>
#include <ira_sofi.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <ozaki.hpp>
#include <real_harmonics.hpp>
#include <rgsafemath.hpp>
#include <structure_desc.hpp>
#include <vec3.hpp>
#include <voronoi_qlm.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using dseams_test::Cloud;
using dseams_test::bcc;
using dseams_test::fcc;
using dseams_test::hcp;
using dseams_test::lattice;

} // namespace

TEST_CASE("IRA/Horn templates assign FCC, HCP and BCC lattices",
          "[structure_desc]") {
  auto fccCloud = fcc();
  auto bccCloud = bcc();
  auto hcpCloud = hcp();
  auto fccN = nneigh::neighListO(3.2, fccCloud, 1);
  auto bccN = nneigh::neighListO(4.0, bccCloud, 1);
  auto hcpN = nneigh::neighListO(1.2 * 4.0, hcpCloud, 1);

  auto fccHit = chill::classifyTemplates(fccCloud, fccN, 12);
  auto bccHit = chill::classifyTemplates(bccCloud, bccN, 8);
  auto hcpHit = chill::classifyTemplates(hcpCloud, hcpN, 12);

  int fccOk = 0;
  int bccOk = 0;
  int hcpOk = 0;
  int hcpClose = 0;
  for (const auto &h : fccHit) {
    if (h.kind == chill::CrystalKind::fcc && h.rmsd < 0.2) {
      fccOk++;
    }
  }
  for (const auto &h : bccHit) {
    if (h.kind == chill::CrystalKind::bcc && h.rmsd < 0.2) {
      bccOk++;
    }
  }
  for (const auto &h : hcpHit) {
    if (h.kind == chill::CrystalKind::hcp && h.rmsd < 0.2) {
      hcpOk++;
    }
    if ((h.kind == chill::CrystalKind::hcp ||
         h.kind == chill::CrystalKind::fcc) &&
        h.rmsd < 0.2) {
      hcpClose++;
    }
  }
  REQUIRE(fccOk > fccCloud.nop / 2);
  REQUIRE(bccOk > bccCloud.nop / 2);
  if (ira::available()) {
    REQUIRE(hcpOk > hcpCloud.nop / 2);
  } else {
    REQUIRE(hcpClose > hcpCloud.nop / 2);
  }
}

TEST_CASE("Crystal CSR rows use cloud indices without an atom ID map", "[structure_desc]") {
  auto cell = fcc();
  const auto ids = nneigh::neighListO(3.2, cell, 1);
  std::vector<int> offsets, cols;
  REQUIRE(nneigh::orthoFullCsr(cell, nullptr, 3.2, offsets, cols));
  cell.pts[1].x += 0.025;
  const auto expected = chill::classifyTemplates(cell, ids, 12);
  cell.idIndexMap.clear();
  const auto hits = chill::classifyTemplates(cell, offsets, cols, 12);
  REQUIRE(hits.size() == expected.size());
  for (std::size_t i = 0; i < hits.size(); ++i) {
    REQUIRE(hits[i].kind == chill::CrystalKind::fcc);
    REQUIRE(hits[i].rmsd == expected[i].rmsd);
  }
  // Two invalid columns precede the first complete shell. The other
  // rows have no offsets and therefore no partners.
  offsets.resize(2);
  cols.insert(cols.begin(), {-1, cell.nop});
  offsets.back() += 2;
  const auto partial = chill::classifyTemplates(cell, offsets, cols, 12);
  REQUIRE(partial.front().kind == chill::CrystalKind::fcc);
  REQUIRE(partial.front().rmsd == expected.front().rmsd);
  REQUIRE(partial[1].kind == chill::CrystalKind::other);
}

TEST_CASE("Short and missing rows keep the default template result", "[structure_desc]") {
  auto cell = fcc();
  auto rows = nneigh::neighListO(3.2, cell, 1);
  const auto check = [&](int limit, bool match) {
    const auto hits = chill::classifyTemplates(cell, rows, limit);
    REQUIRE(hits.size() == cell.pts.size());
    for (std::size_t i = 0; i < hits.size(); ++i) {
      if (match && i == 1) {
        REQUIRE(hits[i].kind == chill::CrystalKind::fcc);
        REQUIRE(hits[i].rmsd == 0.0);
      } else {
        REQUIRE(hits[i].kind == chill::CrystalKind::other);
        REQUIRE(hits[i].rmsd == chill::TemplateHit{}.rmsd);
        REQUIRE(std::string(hits[i].name) == "other");
      }
    }
  };
  rows.resize(2);
  rows.front().resize(6); // centre and five neighbours
  check(12, true);
  check(5, false);
  rows.pop_back();
  check(12, false);
}

TEST_CASE("A Cartesian shell fits exactly at every site and resolves a displacement",
          "[structure_desc]") {
  using Kind = chill::CrystalKind;
  const auto check = [](Cloud cell, double cutoff, int count, Kind expected) {
    auto rows = nneigh::neighListO(cutoff, cell, 1);
    for (auto &row : rows) {
      REQUIRE(row.size() == static_cast<std::size_t>(count + 1));
      std::reverse(row.begin() + 1, row.end());
    }
    for (const auto &hit : chill::classifyTemplates(cell, rows, count)) {
      REQUIRE(hit.kind == expected);
      REQUIRE(hit.rmsd == 0.0);
    }
    cell.pts[1].x += 0x1p-36;
    const auto perturbed = chill::classifyTemplates(cell, rows, count).front();
    REQUIRE(perturbed.kind == expected);
    REQUIRE(perturbed.rmsd > 0.0);
    REQUIRE(perturbed.rmsd < 0x1p-36);
  };
  check(lattice({{0, 0, 0}}, 3, 4.0), 4.1, 6, Kind::sc);
  check(bcc(), 3.6, 8, Kind::bcc);
  check(fcc(), 3.2, 12, Kind::fcc);
}

TEST_CASE("One stretched FCC edge leaves two sites with three bonds",
          "[structure_desc]") {
  auto cell = fcc();
  std::vector<std::vector<int>> rows(cell.pts.size());
  rows.front() = nneigh::neighListO(3.2, cell, 1).front();
  const auto box = gen::makeFracBox(cell);
  constexpr double shift = 0.16;
  const Eigen::AngleAxisd turn(0.71, Eigen::Vector3d(1, 2, 3).normalized());
  const Eigen::Vector3d a(0, 2, 2), b(2, 0, 2);
  // The two directions have dot product 1/2. Turn them away from each
  // other until only this one pair misses the angular cutoff.
  for (std::size_t i = 1; i < rows[0].size(); ++i) {
    auto &p = cell.pts[static_cast<std::size_t>(cell.idIndexMap.at(rows[0][i]))];
    const auto d = gen::exactDelta(box, p.x, p.y, p.z, 0, 0, 0);
    Eigen::Vector3d v(d[0], d[1], d[2]);
    if (v == a) {
      v -= shift * b;
    } else if (v == b) {
      v -= shift * a;
    }
    v = turn * v;
    p.x = v[0];
    p.y = v[1];
    p.z = v[2];
  }
  const auto hit = chill::classifyTemplates(cell, rows, 12).front();
  REQUIRE(hit.kind == chill::CrystalKind::fcc);
  // Before the turn the cross moment is symmetric and positive.
  // In unit bond lengths the centred target has squared norm p,
  // and the inner product with the ideal shell is 12 - shift.
  const double p = 12 - 2 * shift + 1.75 * shift * shift;
  const double expected = std::sqrt(2 - 2 * (12 - shift) / std::sqrt(12 * p));
  REQUIRE(std::abs(hit.rmsd - expected) < 2e-14);
}

TEST_CASE("Crystal shells keep their names under arbitrary rotations and row orders",
          "[structure_desc]") {
  using Kind = chill::CrystalKind;
  const auto check = [](const Cloud &cell, double cutoff, int count, Kind kind) {
    const auto row = nneigh::neighListO(cutoff, cell, 1).front();
    REQUIRE(row.size() == static_cast<std::size_t>(count + 1));
    const auto box = gen::makeFracBox(cell);
    const auto &origin = cell.pts.front();
    auto shell = lattice({{0, 0, 0}}, 1, 32.0);
    std::vector<Eigen::Vector3d> bonds;
    for (std::size_t i = 1; i < row.size(); ++i) {
      const int id = row[i];
      const auto &p = cell.pts[static_cast<std::size_t>(cell.idIndexMap.at(id))];
      const auto d = gen::exactDelta(box, p.x, p.y, p.z, origin.x, origin.y, origin.z);
      bonds.emplace_back(d[0], d[1], d[2]);
      shell.idIndexMap[id] = shell.nop++;
      shell.pts.push_back(p);
    }
    std::vector<std::vector<int>> rows(row.size());
    rows[0] = row;
    for (int trial = 1; trial <= 64; ++trial) {
      CAPTURE(trial, count, cutoff);
      const Eigen::Vector3d axis(trial % 7 - 3, trial % 5 - 2, 1);
      const Eigen::AngleAxisd turn(0.27 * trial, axis.normalized());
      for (std::size_t i = 0; i < bonds.size(); ++i) {
        const Eigen::Vector3d v = turn * bonds[i];
        auto &p = shell.pts[i + 1];
        p.x = v[0];
        p.y = v[1];
        p.z = v[2];
      }
      std::rotate(rows[0].begin() + 1, rows[0].begin() + 2, rows[0].end());
      const auto hit = chill::classifyTemplates(shell, rows, count).front();
      REQUIRE(hit.kind == kind);
      REQUIRE(hit.rmsd < 2e-14);
    }
  };
  check(lattice({{0, 0, 0}}, 3, 4.0), 4.1, 6, Kind::sc);
  check(bcc(), 3.6, 8, Kind::bcc);
  check(fcc(), 3.2, 12, Kind::fcc);
  check(hcp(), 4.1, 12, Kind::hcp);
}

TEST_CASE("Packed SOAP contains each radial pair at the requested Gaussian width",
          "[structure_desc][soap]") {
  auto cloud = lattice({{0., 0., 0.}, {1. / 12., 0., 0.}}, 1, 12.);
  cloud.pts[1].type = 2;
  REQUIRE(chill::packedSoapWidth(2, 0) == 3);
  REQUIRE(chill::packedSoapWidth(4, 6) == 70);
  REQUIRE_THROWS_AS(chill::packedSoapWidth(std::numeric_limits<int>::max(), 6),
                    std::length_error);
  REQUIRE_THROWS_AS(chill::packedSoapWidth(1, std::numeric_limits<int>::max()),
                    std::length_error);
  for (double sigma : {1., 2.}) {
    CAPTURE(sigma);
    // The two radii are 1 and 3. A single neighbour at 1 has weights
    // 1 and exp(-4/sigma^2). The l = 0 harmonic contributes 1/(4*pi).
    const double unit = 1. / (4. * std::numbers::pi);
    const double g = std::exp(-4. / (sigma * sigma));
    const std::array<double, 3> expected{unit, unit * g, unit * g * g};
    std::array<double, 8> out;
    out.fill(-1.);
    chill::writePackedSoap(cloud, 2, 0, 4., sigma, out.data() + 1);
    REQUIRE(out.front() == -1.);
    REQUIRE(out.back() == -1.);
    for (std::size_t k = 0; k < 6; ++k) {
      REQUIRE_THAT(out[k + 1], Catch::Matchers::WithinAbs(expected[k % 3], 2e-15));
    }
  }
}

TEST_CASE("SOAP spectrum is finite and rotationally stable on FCC",
          "[structure_desc]") {
  auto cloud = fcc();
  auto nList = nneigh::neighListO(3.2, cloud, 1);
  auto a = chill::soapSpectrum(cloud, 0, nList, 3, 6, 3.2);
  auto b = chill::soapSpectrum(cloud, 1, nList, 3, 6, 3.2);
  REQUIRE(a.size() == 3 * 3 * 7);
  double na = 0.0;
  double nb = 0.0;
  double dot = 0.0;
  for (size_t i = 0; i < a.size(); i++) {
    REQUIRE(std::isfinite(a[i]));
    na += a[i] * a[i];
    nb += b[i] * b[i];
    dot += a[i] * b[i];
  }
  REQUIRE(na > 0.0);
  REQUIRE(dot / std::sqrt(na * nb) > 0.99);
}

TEST_CASE("linear classifier separates FCC from BCC on Voronoi features",
          "[structure_desc]") {
  auto fccCloud = fcc();
  auto bccCloud = bcc();
  auto pack = [](const Cloud &cloud, double cut) {
    const auto q4 = chill::steinhardtQlVoronoi(cloud, cut, 4);
    const auto q6 = chill::steinhardtQlVoronoi(cloud, cut, 6);
    const auto q8 = chill::steinhardtQlVoronoi(cloud, cut, 8);
    std::vector<std::vector<double>> rows;
    for (int i = 0; i < cloud.nop; i++) {
      rows.push_back({q4.ql[static_cast<size_t>(i)],
                      q6.ql[static_cast<size_t>(i)],
                      q8.ql[static_cast<size_t>(i)]});
    }
    return rows;
  };
  auto fccX = pack(fccCloud, 4.8);
  auto bccX = pack(bccCloud, 5.6);
  std::vector<std::vector<double>> X = fccX;
  std::vector<int> y(fccX.size(), 0);
  X.insert(X.end(), bccX.begin(), bccX.end());
  y.insert(y.end(), bccX.size(), 1);
  chill::LinearClassifier clf;
  clf.labels = {"fcc", "bcc"};
  clf.fit(X, y);

  int fccRight = 0;
  int bccRight = 0;
  for (const auto &row : fccX) {
    if (clf.predict(row) == 0) {
      fccRight++;
    }
  }
  for (const auto &row : bccX) {
    if (clf.predict(row) == 1) {
      bccRight++;
    }
  }
  REQUIRE(fccRight == fccCloud.nop);
  REQUIRE(bccRight == bccCloud.nop);
}

TEST_CASE("soapSpectrumAll matches soapSpectrum for atom 0",
          "[structure_desc]") {
  auto cloud = fcc();
  auto nList = nneigh::neighListO(3.2, cloud, 1);
  auto one = chill::soapSpectrum(cloud, 0, nList, 3, 6, 3.2);
  auto all = chill::soapSpectrumAll(cloud, nList, 3, 6, 3.2);
  REQUIRE(all.size() == static_cast<size_t>(cloud.nop));
  REQUIRE(all[0].size() == one.size());
  for (size_t i = 0; i < one.size(); i++) {
    REQUIRE_THAT(all[0][i], Catch::Matchers::WithinAbs(one[i], 1e-12));
  }
}

namespace {

// n atoms at water density, uniform from a portable xorshift, in an
// orthorhombic or tilted box; atom i has ID 3 i + 7
Cloud xorshiftFrame(int n, double tilt) {
  Cloud cloud;
  const double L = std::cbrt(n / 0.0332);
  const double xy = tilt;
  const double xz = -0.5 * tilt;
  const double yz = 0.3 * tilt;
  if (tilt == 0.0) {
    cloud.box = {L, L, L};
    cloud.boxLow = {0.0, 0.0, 0.0};
  } else {
    const double xmin = std::min({0.0, xy, xz, xy + xz});
    const double xmax = std::max({0.0, xy, xz, xy + xz});
    cloud.box = {L + xmax - xmin, L + std::max(0.0, yz) - std::min(0.0, yz), L,
                 xy, xz, yz};
    cloud.boxLow = {xmin, std::min(0.0, yz), 0.0};
  }
  unsigned long long state = 0x2545F4914F6CDD1DULL;
  auto unit = [&state]() {
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  for (int i = 0; i < n; i++) {
    const double sx = unit();
    const double sy = unit();
    const double sz = unit();
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = 3 * i + 7;
    p.molID = p.atomID;
    p.x = L * sx + xy * sy + xz * sz;
    p.y = L * sy + yz * sz;
    p.z = L * sz;
    cloud.pts.push_back(p);
    cloud.idIndexMap[p.atomID] = i;
  }
  cloud.nop = n;
  cloud.currentFrame = 1;
  return cloud;
}

// The power spectrum term by term: every Y_lm evaluated afresh for each
// neighbour, radial function and degree. Each product is rounded before it
// enters a sum, as in the engine, whatever the compiler may fuse.
std::vector<double> soapByTerms(const Cloud &cloud,
                                const std::vector<std::vector<int>> &nList,
                                int iatom, int nMax, int lMax, double rcut) {
  const auto nComp = static_cast<size_t>((lMax + 1) * (lMax + 1));
  const double sigma = rcut / static_cast<double>(nMax);
  std::vector<std::complex<double>> coeff(static_cast<size_t>(nMax) * nComp,
                                          {0.0, 0.0});
  for (size_t j = 1; j < nList[static_cast<size_t>(iatom)].size(); j++) {
    const int jatom = cloud.idIndexMap.at(nList[static_cast<size_t>(iatom)][j]);
    const auto d = gen::relDist(cloud, iatom, jatom);
    const double r = seams::vec3::norm(d);
    if (r <= 0.0 || r >= rcut) {
      continue;
    }
    const std::array<double, 2> angles = sph::radialCoord(d);
    for (int n = 0; n < nMax; n++) {
      const double rn = (n + 0.5) * rcut / static_cast<double>(nMax);
      const double g = rgsafemath::exp_certified(-((r - rn) / sigma) * ((r - rn) / sigma));
      for (int l = 0; l <= lMax; l++) {
        if (l == 0) {
          coeff[static_cast<size_t>(n) * nComp] +=
              rgsafemath::rounded_inline(g * (0.5 / std::sqrt(std::numbers::pi)));
          continue;
        }
        const auto yl = sph::spheriHarmo(l, angles);
        for (int m = 0; m < 2 * l + 1; m++) {
          const auto y = yl[static_cast<size_t>(m)];
          coeff[static_cast<size_t>(n) * nComp + static_cast<size_t>(l * l + m)] +=
              std::complex<double>(rgsafemath::rounded_inline(g * y.real()),
                                   rgsafemath::rounded_inline(g * y.imag()));
        }
      }
    }
  }
  std::vector<double> spec;
  for (int n = 0; n < nMax; n++) {
    for (int np = 0; np < nMax; np++) {
      for (int l = 0; l <= lMax; l++) {
        double acc = 0.0;
        for (int m = 0; m < 2 * l + 1; m++) {
          const auto lm = static_cast<size_t>(l * l + m);
          const auto a = coeff[static_cast<size_t>(n) * nComp + lm];
          const auto b = coeff[static_cast<size_t>(np) * nComp + lm];
          acc += rgsafemath::rounded_inline(a.real() * b.real()) +
                 rgsafemath::rounded_inline(a.imag() * b.imag());
        }
        spec.push_back(acc);
      }
    }
  }
  return spec;
}

} // namespace

TEST_CASE("SOAP reduces neighbour coefficients and contracts radial pairs in the selected modes",
          "[structure_desc][soap]") {
  using namespace seams::product;
  struct Restore {
    Mode product = mode();
    Reduction sum = reduction();
    ~Restore() {
      setMode(product);
      setReduction(sum);
    }
  } restore;
  const auto angle = chill::SoapRoute::angle;
  const auto cloud = xorshiftFrame(96, 1.0);
  const auto rows = nneigh::neighListO(5.0, cloud, 1);
  const std::vector<Mode> modes{Mode::Fp64, Mode::Dot2, Mode::OzakiI,
                                Mode::OzakiII, Mode::Repro};
  std::array<std::array<std::vector<double>, 6>, 2> terms;
  for (std::size_t j = 1; j < rows[0].size(); ++j) {
    const auto d = gen::relDist(cloud, 0, cloud.idIndexMap.at(rows[0][j]));
    const double r = seams::vec3::norm(d);
    const auto yl = sph::spheriHarmo(1, sph::radialCoord(d));
    for (std::size_t n = 0; n < 2; ++n) {
      const double delta = (r - (n == 0 ? 1.25 : 3.75)) / 2.5;
      for (std::size_t m = 0; m < 3; ++m) {
        const auto z = rgsafemath::exp_certified(-delta * delta) * yl[m];
        terms[n][2 * m].push_back(z.real());
        terms[n][2 * m + 1].push_back(z.imag());
      }
    }
  }
  REQUIRE(terms[0][0].size() > 3);
  for (const auto sum : {Reduction::Left, Reduction::Pairwise,
                         Reduction::Neumaier, Reduction::Repro}) {
    setReduction(sum);
    std::array<std::array<std::complex<double>, 3>, 2> coeff;
    for (std::size_t n = 0; n < 2; ++n) {
      const auto component = [&](std::size_t k) {
        const auto &t = terms[n][k];
        return reduce(t.data(), static_cast<int>(t.size()), sum);
      };
      for (std::size_t m = 0; m < 3; ++m) {
        coeff[n][m] = {component(2 * m), component(2 * m + 1)};
      }
    }
    for (const auto product : modes) {
      CAPTURE(reductionName(sum), modeName(product));
      setMode(product);
      const auto spec = chill::soapSpectrumBy(angle, cloud, 0, rows, 2, 1, 5.0);
      const auto *a = coeff[0].data();
      const auto *b = coeff[1].data();
      double reference;
      double slack = 0.;
      if (product == Mode::Fp64) {
        std::complex<double> accum = 0.;
        for (int i = 0; i < 3; ++i) accum += a[i] * std::conj(b[i]);
        reference = accum.real();
        // A compiler may fuse these products with the sum, here or in the
        // library, and the last bits then differ.
        slack = 1e-14 * std::abs(reference);
      } else {
        reference = complexDot(a, b, 3, product).re;
      }
      REQUIRE(spec.size() == 8);
      REQUIRE_THAT(spec[3], Catch::Matchers::WithinAbs(reference, slack));
      REQUIRE_THAT(spec[5], Catch::Matchers::WithinAbs(reference, slack));
    }
  }
}

TEST_CASE("harmonics from the angles of a bond have the bits of spheriHarmo",
          "[structure_desc][ylm]") {
  constexpr int kMost = 10;
  const seams::harmonics::AngleRows rows(kMost);
  std::vector<double> row((kMost + 1) * (kMost + 1));
  const auto cloud = xorshiftFrame(200, 0.0);
  for (const auto &p : cloud.pts) {
    const std::array<double, 3> d = {p.x - 9.0, p.y - 8.0, p.z - 7.0};
    CAPTURE(d[0], d[1], d[2]);
    rows(d, row.data());
    for (int l = 1; l <= kMost; ++l) {
      const auto want = sph::spheriHarmo(l, sph::radialCoord(d));
      const double *const degree = row.data() + l * l;
      const auto at = static_cast<std::size_t>(l);
      REQUIRE(degree[0] == want[at].real());
      for (std::size_t m = 1; m <= at; ++m) {
        CAPTURE(l, m);
        REQUIRE(degree[2 * m - 1] == want[at + m].real());
        REQUIRE(degree[2 * m] == want[at + m].imag());
      }
    }
  }
}

TEST_CASE("a batch of real harmonics has the bits of the single rows",
          "[structure_desc][ylm]") {
  const auto cloud = xorshiftFrame(61, 0.0);
  std::array<std::vector<double>, 3> unit;
  for (const auto &p : cloud.pts) {
    const std::array<double, 3> d = {p.x - 9.0, p.y - 8.0, p.z - 7.0};
    for (std::size_t k = 0; k < 3; ++k) {
      unit[k].push_back(d[k] / seams::vec3::norm(d));
    }
  }
  const auto n = unit[0].size();
  for (int lMax = 0; lMax <= 12; ++lMax) {
    const seams::harmonics::RealRows harmonics(lMax);
    const auto width = static_cast<std::size_t>((lMax + 1) * (lMax + 1));
    std::vector<double> scratch, rows(n * width), one(width);
    harmonics(unit[0].data(), unit[1].data(), unit[2].data(), n, scratch, rows.data());
    for (std::size_t i = 0; i < n; ++i) {
      CAPTURE(lMax, i);
      harmonics(unit[0][i], unit[1][i], unit[2][i], one.data());
      REQUIRE(std::equal(one.begin(), one.end(), rows.data() + i * width));
    }
  }
}

TEST_CASE("SOAP on the angle route equals its term-by-term expansion on disordered frames",
          "[structure_desc][soap]") {
  const auto angle = chill::SoapRoute::angle;
  for (const double tilt : {0.0, 3.0}) {
    INFO("tilt " << tilt);
    const auto cloud = xorshiftFrame(400, tilt);
    const auto nList = nneigh::neighListO(5.0, cloud, 1);
    const auto all = chill::soapSpectrumAllBy(angle, cloud, nList, 4, 6, 5.0);
    REQUIRE(all.size() == 400);
    for (int i = 0; i < cloud.nop; i++) {
      REQUIRE(all[static_cast<size_t>(i)] ==
              soapByTerms(cloud, nList, i, 4, 6, 5.0));
    }
    REQUIRE(chill::soapSpectrumBy(angle, cloud, 7, nList, 4, 6, 5.0) == all[7]);
  }
}

TEST_CASE("the two SOAP routes agree within a bound on their rounding", "[structure_desc][soap]") {
  // The addition theorem writes an entry (n, n', l) as a sum over pairs of
  // neighbours, (2 l + 1) / (4 pi) * g_n g_n' P_l(cos), without a harmonic. In
  // long double it stands for the exact value. A harmonic of degree l carries
  // the rounding of its direction about l times, and each neighbour adds one
  // more rounding, so an entry is off by at most this many units of
  // (2 l + 1) / (4 pi) times the two sums of weights.
  const auto bound = [](std::size_t neighbours, int l) {
    return static_cast<double>(neighbours) + 8.0 * l + 16.0;
  };
  constexpr double eps = std::numeric_limits<double>::epsilon();
  constexpr int nMax = 4;
  constexpr int lMax = 8;
  constexpr double rcut = 5.0;
  double worst = 0.0;
  for (const double tilt : {0.0, 3.0}) {
    const auto cloud = xorshiftFrame(200, tilt);
    const auto nList = nneigh::neighListO(rcut, cloud, 1);
    const auto fast =
        chill::soapSpectrumAllBy(chill::SoapRoute::component, cloud, nList, nMax, lMax, rcut);
    const auto exact =
        chill::soapSpectrumAllBy(chill::SoapRoute::angle, cloud, nList, nMax, lMax, rcut);
    REQUIRE(chill::soapSpectrumBy(chill::SoapRoute::component, cloud, 7, nList, nMax, lMax, rcut) ==
            fast[7]);
    for (int i = 0; i < cloud.nop; ++i) {
      const auto at = static_cast<std::size_t>(i);
      std::vector<std::array<long double, 3>> unit;
      std::vector<std::array<long double, nMax>> weight;
      std::array<long double, nMax> total{};
      for (std::size_t j = 1; j < nList[at].size(); ++j) {
        const auto d = gen::relDist(cloud, i, cloud.idIndexMap.at(nList[at][j]));
        const long double r = std::sqrt(static_cast<long double>(d[0]) * d[0] +
                                        static_cast<long double>(d[1]) * d[1] +
                                        static_cast<long double>(d[2]) * d[2]);
        if (!(r > 0.0L) || r >= rcut)
          continue;
        unit.push_back({d[0] / r, d[1] / r, d[2] / r});
        weight.emplace_back();
        for (int n = 0; n < nMax; ++n) {
          const long double t =
              (r - (n + 0.5L) * rcut / nMax) / (static_cast<long double>(rcut) / nMax);
          weight.back()[static_cast<std::size_t>(n)] = std::exp(-t * t);
          total[static_cast<std::size_t>(n)] += weight.back()[static_cast<std::size_t>(n)];
        }
      }
      std::vector<long double> want(nMax * nMax * (lMax + 1), 0.0L);
      for (std::size_t a = 0; a < unit.size(); ++a) {
        for (std::size_t b = 0; b < unit.size(); ++b) {
          const long double c =
              unit[a][0] * unit[b][0] + unit[a][1] * unit[b][1] + unit[a][2] * unit[b][2];
          long double low = 0.0L;
          long double p = 1.0L;
          for (int l = 0; l <= lMax; ++l) {
            const long double part = (2 * l + 1) / (4.0L * std::numbers::pi_v<long double>)*p;
            for (std::size_t n = 0; n < nMax; ++n) {
              for (std::size_t np = 0; np < nMax; ++np) {
                want[(n * nMax + np) * (lMax + 1) + static_cast<std::size_t>(l)] +=
                    part * weight[a][n] * weight[b][np];
              }
            }
            const long double next = ((2 * l + 1) * c * p - l * low) / (l + 1);
            low = p;
            p = next;
          }
        }
      }
      for (std::size_t n = 0; n < nMax; ++n) {
        for (std::size_t np = 0; np < nMax; ++np) {
          for (int l = 0; l <= lMax; ++l) {
            const auto slot = (n * nMax + np) * (lMax + 1) + static_cast<std::size_t>(l);
            const double unitOf = static_cast<double>(
                eps * (2 * l + 1) / (4.0L * std::numbers::pi_v<long double>)*total[n] * total[np]);
            const double limit = bound(unit.size(), l) * unitOf;
            CAPTURE(tilt, i, n, np, l);
            REQUIRE(std::abs(static_cast<double>(fast[at][slot] - want[slot])) <= limit);
            REQUIRE(std::abs(static_cast<double>(exact[at][slot] - want[slot])) <= limit);
            REQUIRE(std::abs(fast[at][slot] - exact[at][slot]) <= limit);
            worst = std::max(worst, std::abs(fast[at][slot] - exact[at][slot]) / unitOf);
          }
        }
      }
    }
  }
  INFO("largest difference of the routes: " << worst << " units");
  REQUIRE(worst > 0.0);
}

TEST_CASE("the SOAP route of the process is the component route until it is set",
          "[structure_desc][soap]") {
  struct Restore {
    chill::SoapRoute route = chill::soapRoute();
    ~Restore() { chill::setSoapRoute(route); }
  } restore;
  if (std::getenv("SEAMS_SOAP") == nullptr) {
    REQUIRE(chill::soapRoute() == chill::SoapRoute::component);
  }
  const auto cloud = xorshiftFrame(96, 1.0);
  const auto nList = nneigh::neighListO(5.0, cloud, 1);
  for (const auto route : {chill::SoapRoute::component, chill::SoapRoute::angle}) {
    chill::setSoapRoute(route);
    REQUIRE(chill::soapRoute() == route);
    REQUIRE(chill::soapSpectrumAll(cloud, nList, 3, 4, 5.0) ==
            chill::soapSpectrumAllBy(route, cloud, nList, 3, 4, 5.0));
    REQUIRE(chill::soapSpectrum(cloud, 5, nList, 3, 4, 5.0) ==
            chill::soapSpectrumBy(route, cloud, 5, nList, 3, 4, 5.0));
  }
  REQUIRE(std::string(chill::soapRouteName(chill::SoapRoute::component)) == "component");
  REQUIRE(std::string(chill::soapRouteName(chill::SoapRoute::angle)) == "angle");
}

TEST_CASE("voronoiFeatures matches voronoiFeature for atom 0",
          "[structure_desc]") {
  auto cloud = fcc();
  auto all = chill::voronoiFeatures(cloud, 4.8);
  auto one = chill::voronoiFeature(cloud, 0, 4.8);
  REQUIRE(all.size() == static_cast<size_t>(cloud.nop));
  REQUIRE(all[0].size() == 3);
  REQUIRE(one.size() == 3);
  for (size_t i = 0; i < 3; i++) {
    REQUIRE_THAT(all[0][i], Catch::Matchers::WithinAbs(one[i], 1e-12));
  }
}

TEST_CASE("spheriHarmo l=6 matches the Q6 lookup table", "[structure_desc]") {
  const std::array<double, 2> angles = {0.4, 1.1};
  const auto a = sph::spheriHarmo(6, angles);
  const auto b = sph::lookupTableQ6Vec(angles);
  REQUIRE(a.size() == 13);
  REQUIRE(b.size() == 13);
  for (size_t i = 0; i < a.size(); i++) {
    REQUIRE_THAT(a[i].real(), Catch::Matchers::WithinAbs(b[i].real(), 1e-12));
    REQUIRE_THAT(a[i].imag(), Catch::Matchers::WithinAbs(b[i].imag(), 1e-12));
  }
}

TEST_CASE("soapSpectrum includes l=1 and l=2", "[structure_desc]") {
  // The l = 1 terms of this crystal cancel, and the angle route leaves their
  // rounding.
  auto cloud = fcc();
  auto nList = nneigh::neighListO(3.2, cloud, 1);
  auto spec = chill::soapSpectrumBy(chill::SoapRoute::angle, cloud, 0, nList, 2, 2, 3.2);
  REQUIRE(spec.size() == 2 * 2 * 3);
  double l1 = 0.0;
  double l2 = 0.0;
  // slots: for n,np in 0..1, l in 0..2
  int slot = 0;
  for (int n = 0; n < 2; n++) {
    for (int np = 0; np < 2; np++) {
      for (int l = 0; l <= 2; l++) {
        if (l == 1) {
          l1 += spec[static_cast<size_t>(slot)] * spec[static_cast<size_t>(slot)];
        }
        if (l == 2) {
          l2 += spec[static_cast<size_t>(slot)] * spec[static_cast<size_t>(slot)];
        }
        slot++;
      }
    }
  }
  REQUIRE(l1 > 0.0);
  REQUIRE(l2 > 0.0);
}

TEST_CASE("the SOAP power spectrum of a bond next to the z axis is the same in a turned frame",
          "[structure_desc][soap]") {
  // A cyclic exchange of the axes is a rotation that keeps every coordinate
  // bit for bit, so the two frames hold the same atoms. The first bond is
  // 1e-8 rad off the z axis in one frame and off the x axis in the other. An
  // error in its polar angle changes the angle to the second bond, and with it
  // the terms that couple the two.
  const std::array<std::array<double, 3>, 3> atoms{
      {{10.0, 10.0, 10.0}, {10.0 + 2.0e-8, 10.0, 12.0}, {11.1, 11.3, 9.1}}};
  const auto frame = [&](std::size_t shift) {
    Cloud cloud;
    cloud.box = {20.0, 20.0, 20.0};
    cloud.boxLow = {0.0, 0.0, 0.0};
    for (const auto &at : atoms) {
      molSys::Point<double> p;
      p.type = 1;
      p.atomID = cloud.nop + 1;
      p.molID = p.atomID;
      p.x = at[shift % 3];
      p.y = at[(shift + 1) % 3];
      p.z = at[(shift + 2) % 3];
      cloud.idIndexMap[p.atomID] = cloud.nop++;
      cloud.pts.push_back(p);
    }
    return cloud;
  };
  const auto pole = frame(0);
  const auto turned = frame(2);
  const auto route = GENERATE(chill::SoapRoute::component, chill::SoapRoute::angle);
  const auto atPole =
      chill::soapSpectrumBy(route, pole, 0, nneigh::neighListO(3.5, pole, 1), 2, 6, 3.5);
  const auto offPole =
      chill::soapSpectrumBy(route, turned, 0, nneigh::neighListO(3.5, turned, 1), 2, 6, 3.5);
  REQUIRE(atPole.size() == 2 * 2 * 7);
  REQUIRE(offPole.size() == atPole.size());
  const double scale = *std::max_element(offPole.begin(), offPole.end());
  REQUIRE(scale > 0.01);
  for (std::size_t i = 0; i < atPole.size(); ++i) {
    INFO("entry " << i << ": " << atPole[i] << " and " << offPole[i]);
    REQUIRE_THAT(atPole[i], Catch::Matchers::WithinAbs(offPole[i], 1e-13 * scale));
  }
}
