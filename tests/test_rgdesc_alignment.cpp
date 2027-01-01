// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "crystal_lattice.hpp"

#include <absOrientation.hpp>
#include <interface_order.hpp>
#include <local_symmetry.hpp>
#include <neighbours.hpp>
#include <order_rows.hpp>
#include <rgdesc.hpp>
#include <structure_desc.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {

using Rows = Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor>;
using Catch::Matchers::WithinAbs;

std::vector<double> coordinates(const dseams_test::Cloud &sites) {
  std::vector<double> positions;
  positions.reserve(3 * sites.pts.size());
  for (const auto &p : sites.pts) {
    positions.insert(positions.end(), {p.x, p.y, p.z});
  }
  return positions;
}

rgdesc_align_cloud_t cloud(const Rows &points) {
  rgdesc_align_cloud_t view{};
  view.version = RGDESC_VERSION_INIT;
  view.n_atoms = static_cast<std::size_t>(points.rows());
  view.positions = points.data();
  return view;
}

rgdesc_align_fit_t fit(const Rows &fixed, const Rows &mobile,
                       const rgdesc_align_fit_config_t &config) {
  const auto a = cloud(fixed);
  const auto b = cloud(mobile);
  rgdesc_align_fit_t result{};
  result.version = RGDESC_VERSION_INIT;
  REQUIRE(rgdesc_align_fit(&a, &b, &config, &result) == RGDESC_OK);
  return result;
}

// rgdesc rotates rows. The shell and absolute orientation APIs rotate columns.
void checkRotation(const Eigen::Matrix3d &rotation, const rgdesc_align_fit_t &result) {
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      CAPTURE(i, j);
      REQUIRE_THAT(rotation(i, j), WithinAbs(result.rotation[3 * j + i], 5e-14));
    }
  }
}

} // namespace

TEST_CASE("The interface census agrees with rgdesc on both cubic shells", "[rgdesc]") {
  for (const auto &sites : {dseams_test::fcc(), dseams_test::bcc(),
                            dseams_test::strainedBcc(4, 4, 5),
                            dseams_test::strainedBcc(3.25, 5, 5)}) {
    CAPTURE(sites.nop, sites.box);
    const auto positions = coordinates(sites);
    const auto view = rgdesc::SystemView::orthorhombic(
        positions, {sites.box[0], sites.box[1], sites.box[2]});
    const auto reference = rgdesc::adaptive_common_neighbor_analysis(view);
    REQUIRE(reference.n_atoms() == sites.pts.size());
    int crystalline = 0;
    for (const auto kind : reference.classes()) {
      crystalline += kind != RGDESC_STRUCTURE_OTHER;
      if (sites.box[0] < 10) {
        REQUIRE(kind == RGDESC_STRUCTURE_BCC);
      }
    }
    REQUIRE(crystalline == sites.nop);
    REQUIRE(iface::studyCloud(sites).cnaCrystal == crystalline);
  }
}

TEST_CASE("Paired local and averaged order agree with hard-cutoff rgdesc", "[rgdesc]") {
  constexpr std::array<std::uint32_t, 2> degrees{4, 6};
  for (auto sites : {dseams_test::fcc(), dseams_test::bcc()}) {
    // Distinguish averaging the coefficients from averaging their norms.
    sites.pts[0].x += 0.125;
    sites.pts[1].y += 0.0625;
    const auto positions = coordinates(sites);
    const auto view = rgdesc::SystemView::orthorhombic(
        positions, {sites.box[0], sites.box[1], sites.box[2]});
    auto config = rgdesc_steinhardt_config_default();
    config.cutoff = 4.25;
    config.smoothing_kind = RGDESC_SMOOTHING_NONE;
    config.norm_eps = 0.0;
    config.l_values = degrees.data();
    config.n_l_values = degrees.size();
    for (const bool average : {false, true}) {
      CAPTURE(sites.nop, average);
      config.averaged_qbar = static_cast<std::uint8_t>(average);
      const auto reference = rgdesc::Plan::steinhardt(config).eval(view);
      chill::SteinhardtQl q4, q6;
      chill::q4q6Columns(sites, config.cutoff, 1, average, average, q4, q6);
      const auto &a = average ? q4.qlBar : q4.ql;
      const auto &b = average ? q6.qlBar : q6.ql;
      REQUIRE(reference.size() == 2 * sites.pts.size());
      REQUIRE(a.size() == sites.pts.size());
      REQUIRE(b.size() == sites.pts.size());
      for (std::size_t i = 0; i < sites.pts.size(); ++i) {
        CAPTURE(i);
        REQUIRE_THAT(a[i], WithinAbs(reference[2 * i], 5e-15));
        REQUIRE_THAT(b[i], WithinAbs(reference[2 * i + 1], 5e-15));
      }
      if (average) {
        REQUIRE(std::abs(a[0] - q4.ql[0]) > 1e-6);
        REQUIRE(std::abs(b[0] - q6.ql[0]) > 1e-6);
      }
    }
  }
}

TEST_CASE("Both template matchers recover each site of four periodic crystals", "[rgdesc]") {
  using Kind = chill::CrystalKind;
  const auto check = [](const dseams_test::Cloud &sites, double cutoff, Kind kind,
                        std::uint32_t referenceKind) {
    CAPTURE(sites.box, cutoff, referenceKind);
    const auto positions = coordinates(sites);
    const auto view = rgdesc::SystemView::orthorhombic(
        positions, {sites.box[0], sites.box[1], sites.box[2]});
    const auto reference = rgdesc::polyhedral_template_matching(view, 0.35);
    const auto hits = chill::classifyTemplates(sites, nneigh::neighListO(cutoff, sites, 1));
    REQUIRE(hits.size() == sites.pts.size());
    REQUIRE(reference.classes.size() == hits.size());
    for (std::size_t i = 0; i < hits.size(); ++i) {
      CAPTURE(i);
      REQUIRE(reference.classes[i] == referenceKind);
      REQUIRE(hits[i].kind == kind);
      REQUIRE(hits[i].rmsd < 2e-14);
    }
  };
  check(dseams_test::lattice({{0, 0, 0}}, 3, 4.0), 4.1, Kind::sc, RGDESC_STRUCTURE_SIMPLE_CUBIC);
  check(dseams_test::bcc(), 3.6, Kind::bcc, RGDESC_STRUCTURE_BCC);
  check(dseams_test::fcc(), 3.2, Kind::fcc, RGDESC_STRUCTURE_FCC);
  check(dseams_test::hcp(), 4.1, Kind::hcp, RGDESC_STRUCTURE_HCP);
}

TEST_CASE("Horn and rgdesc agree on symmetric scale and rotation", "[rgdesc]") {
  const Rows fixed = symm::points(symm::Kind::iceIh);
  Rows mobile(fixed.rows(), 3);
  mobile << fixed.col(2), fixed.col(0), fixed.col(1);
  mobile *= 2;
  mobile.rowwise() += Eigen::RowVector3d(3, 1, -5);
  mobile(7, 0) += 0.25;
  auto config = rgdesc_align_fit_config_default();
  config.scale = 2; // Ratio of centered norms.
  const auto expected = fit(fixed, mobile, config);
  std::vector<double> quaternion, errors;
  double rmsd, scale;
  REQUIRE(absor::hornAbsOrientation(fixed, mobile, quaternion, rmsd, errors, scale) == 0);
  REQUIRE_THAT(scale, WithinAbs(expected.scale, 2e-15));
  REQUIRE_THAT(rmsd, WithinAbs(expected.rmsd, 2e-14));
  checkRotation(absor::quat2RotMatrix(Eigen::Map<const Eigen::Vector4d>(quaternion.data())),
                expected);
}

TEST_CASE("rgdesc fits the correspondence returned by the shell matcher", "[rgdesc]") {
  const Rows fixed = symm::points(symm::Kind::iceIc);
  Rows mobile = fixed;
  mobile.col(0) *= -1;
  mobile.rowwise() += Eigen::RowVector3d(2, -3, 4);
  mobile(8, 2) += 0.125;
  const auto hit = symm::matchKernel(mobile);
  REQUIRE(hit.status == 0);
  REQUIRE(hit.kind == symm::Kind::iceIc);
  REQUIRE(hit.permutation.size() == static_cast<std::size_t>(fixed.rows()));
  Rows paired(fixed.rows(), 3);
  for (std::size_t i = 0; i < hit.permutation.size(); ++i) {
    paired.row(static_cast<Eigen::Index>(i)) = mobile.row(hit.permutation[i]);
  }
  auto config = rgdesc_align_fit_config_default();
  config.parity = 2; // Allow either handedness for this correspondence.
  const auto expected = fit(fixed, paired, config);
  REQUIRE_THAT(hit.rmsd, WithinAbs(expected.rmsd, 2e-14));
  checkRotation(hit.rotation, expected);
  for (int i = 0; i < 3; ++i) {
    REQUIRE_THAT(hit.translation[i], WithinAbs(expected.translation[i], 1e-13));
  }
}
