// Copyright (c) d-SEAMS developers
// Public collective-variable reads on the ice interface. This file includes
// only the installed C header, so it builds against a tree that has the
// four kinds and not the internal topology fields.

#include "seams.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdio>
#include <cstddef>
#include <vector>

TEST_CASE("interface skins keep the four public collective variables", "[smooth_cv][public]") {
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_read(sys, "traj/interface_f0.lammpstrj", 1, -1) == SEAMS_OK);
  const int kinds[] = {SEAMS_CV_HEX_BASAL_PAIRS, SEAMS_CV_PRISM_STACKS, SEAMS_CV_CAGE_LABEL,
                       SEAMS_CV_EQUATOR_COUNT};
  const int args[] = {0, 0, 1, 0};
  double skin0[4] = {};
  for (const double skin : {0.0, 0.5, 1.0}) {
    seams_cv *cv = nullptr;
    REQUIRE(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.5, 6, &cv) == SEAMS_OK);
    const int rebuilt = seams_cv_rebuild(cv, sys, 0, nullptr, 0, skin);
    std::fprintf(stderr, "public skin %.1f rebuild %d\n", skin, rebuilt);
    REQUIRE(rebuilt == SEAMS_OK);
    for (int i = 0; i < 4; ++i) {
      double value = 0.0;
      const int status = seams_cv_value(cv, sys, kinds[i], args[i], &value, nullptr, 0);
      std::fprintf(stderr, "public skin %.1f kind %d arg %d status %d value %.17g\n", skin,
                   kinds[i], args[i], status, value);
      REQUIRE(status == SEAMS_OK);
      REQUIRE(std::isfinite(value));
      if (skin == 0.0) {
        skin0[i] = value;
      } else {
        REQUIRE(value == skin0[i]);
      }
    }
    seams_cv_destroy(cv);
  }
  seams_system_destroy(sys);
}

// Move one atom by less than skin / 2 after a rebuild.
// Read the prism stacks, cage labels and equatorial counts.
// Each must equal a fresh rebuild at the moved positions.
TEST_CASE("a move under half the skin keeps prism, cage-label and equator on the held topology",
          "[smooth_cv][public]") {
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_read(sys, "traj/interface_f0.lammpstrj", 1, -1) == SEAMS_OK);
  size_t n = 0;
  REQUIRE(seams_system_natoms(sys, &n) == SEAMS_OK);
  std::vector<double> xyz(3 * n);
  REQUIRE(seams_system_positions(sys, xyz.data(), xyz.size()) == SEAMS_OK);
  const int kinds[] = {SEAMS_CV_PRISM_STACKS, SEAMS_CV_CAGE_LABEL, SEAMS_CV_CAGE_LABEL,
                       SEAMS_CV_CAGE_LABEL, SEAMS_CV_EQUATOR_COUNT};
  const int args[] = {0, 1, 2, 3, 0};
  seams_cv *held = nullptr;
  REQUIRE(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.5, 6, &held) == SEAMS_OK);
  REQUIRE(seams_cv_rebuild(held, sys, 0, nullptr, 0, 0.4) == SEAMS_OK);
  // 0.19 < 0.4 / 2: every atom has moved less than half the skin.
  xyz[3 * 5] += 0.19;
  REQUIRE(seams_system_set_positions(sys, xyz.data(), n, nullptr, 0) == SEAMS_OK);
  int stale = -1;
  REQUIRE(seams_cv_needs_rebuild(held, sys, &stale) == SEAMS_OK);
  REQUIRE(stale == 0);
  seams_cv *fresh = nullptr;
  REQUIRE(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.5, 6, &fresh) == SEAMS_OK);
  REQUIRE(seams_cv_rebuild(fresh, sys, 0, nullptr, 0, 0.4) == SEAMS_OK);
  for (int i = 0; i < 5; ++i) {
    double kept = 0.0;
    double rebuilt = 0.0;
    REQUIRE(seams_cv_value(held, sys, kinds[i], args[i], &kept, nullptr, 0) == SEAMS_OK);
    REQUIRE(seams_cv_value(fresh, sys, kinds[i], args[i], &rebuilt, nullptr, 0) == SEAMS_OK);
    std::fprintf(stderr, "held kind %d arg %d kept %.17g rebuilt %.17g\n", kinds[i], args[i],
                 kept, rebuilt);
    REQUIRE(std::isfinite(kept));
    REQUIRE(kept == rebuilt);
  }
  seams_cv_destroy(fresh);
  seams_cv_destroy(held);
  seams_system_destroy(sys);
}

// Prism stacks, cage labels and the equatorial count are state clauses.
// The state is the product of the three clause logistics.
// An ignored clause changes that product.
// Its gradient matches a central difference.
TEST_CASE("prism, cage-label and equator clauses form a state with a matching gradient",
          "[smooth_cv][public]") {
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_read(sys, "traj/interface_f0.lammpstrj", 1, -1) == SEAMS_OK);
  size_t n = 0;
  REQUIRE(seams_system_natoms(sys, &n) == SEAMS_OK);
  std::vector<double> xyz(3 * n);
  REQUIRE(seams_system_positions(sys, xyz.data(), xyz.size()) == SEAMS_OK);
  seams_cv *cv = nullptr;
  REQUIRE(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.5, 6, &cv) == SEAMS_OK);
  REQUIRE(seams_cv_rebuild(cv, sys, 0, nullptr, 0, 0.4) == SEAMS_OK);
  const int kinds[] = {SEAMS_CV_PRISM_STACKS, SEAMS_CV_CAGE_LABEL, SEAMS_CV_EQUATOR_COUNT};
  const int args[] = {0, SEAMS_CAGE_HEX, 0};
  double product = 1.0;
  for (int i = 0; i < 3; ++i) {
    double v = 0.0;
    REQUIRE(seams_cv_value(cv, sys, kinds[i], args[i], &v, nullptr, 0) == SEAMS_OK);
    // Half a width below the value, so the logistic is on its slope.
    const double centre = v - 0.5;
    REQUIRE(seams_cv_state_clause(cv, 0, kinds[i], args[i], centre, 1.0, 1) == SEAMS_OK);
    product *= 1.0 / (1.0 + std::exp(-(v - centre) / 1.0));
  }
  const size_t dim = 3 * n;
  std::vector<double> grad(dim);
  double chi = -1.0;
  REQUIRE(seams_cv_value(cv, sys, SEAMS_CV_STATE, 0, &chi, grad.data(), dim) == SEAMS_OK);
  std::fprintf(stderr, "state clause chi %.17g product %.17g\n", chi, product);
  REQUIRE(chi > 0.0);
  REQUIRE(chi < 1.0);
  // Dropping any one clause leaves a product of two logistics.
  // That product differs from this one by a factor near 1.6.
  REQUIRE(std::abs(chi - product) < 1.0e-12 * (1.0 + std::abs(product)));
  for (size_t k = 0; k < dim; k += 37) {
    const double h = 1.0e-5;
    std::vector<double> moved = xyz;
    moved[k] = xyz[k] + h;
    // A null box keeps the stored cell.
    // 1e-5 is far under half the skin.
    REQUIRE(seams_system_set_positions(sys, moved.data(), n, nullptr, 0) == SEAMS_OK);
    int stale = -1;
    REQUIRE(seams_cv_needs_rebuild(cv, sys, &stale) == SEAMS_OK);
    REQUIRE(stale == 0);
    double up = 0.0;
    REQUIRE(seams_cv_value(cv, sys, SEAMS_CV_STATE, 0, &up, nullptr, 0) == SEAMS_OK);
    moved[k] = xyz[k] - h;
    REQUIRE(seams_system_set_positions(sys, moved.data(), n, nullptr, 0) == SEAMS_OK);
    REQUIRE(seams_cv_needs_rebuild(cv, sys, &stale) == SEAMS_OK);
    REQUIRE(stale == 0);
    double down = 0.0;
    REQUIRE(seams_cv_value(cv, sys, SEAMS_CV_STATE, 0, &down, nullptr, 0) == SEAMS_OK);
    const double fd = (up - down) / (2.0 * h);
    std::fprintf(stderr, "state clause fd coord %zu grad %.10g fd %.10g\n", k, grad[k], fd);
    REQUIRE(std::abs(fd - grad[k]) < 1.0e-6 * (1.0 + std::abs(grad[k])));
  }
  seams_cv_destroy(cv);
  seams_system_destroy(sys);
}
