// Copyright (c) d-SEAMS developers
// Public collective-variable reads on the ice interface. This file includes
// only the installed C header, so it builds against a tree that has the
// four kinds and not the internal topology fields.

#include "seams.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdio>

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
