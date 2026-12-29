// Copyright (c) d-SEAMS developers
#include <catch2/catch_test_macros.hpp>

#include <seams_output.hpp>

#include "fresh_temp.hpp"

#include <filesystem>
#include <fstream>
#include <sstream>
#include <vector>

TEST_CASE("unbonded basal rings keep a defined needle", "[output]") {
  std::vector<std::vector<int>> rings{{1, 2, 3, 4, 5, 6}, {7, 8, 9, 10, 11, 12}};
  std::vector<std::vector<int>> rows(12);
  for (int i = 0; i < 12; ++i) {
    rows[static_cast<std::size_t>(i)] = {i + 1};
  }
  const int wrote = sout::writeBasalRingsHex({0, 1}, 909001, rows, rings);
  REQUIRE(wrote == 1);
  std::filesystem::remove("../output/cages/hexBasalRings/basalRings909001.dat");
}

// Every second atom of a basal ring is bonded to the one across from it. The
// other ring can begin at any atom and run either way round.
TEST_CASE("the atoms of two basal rings are written across from each other", "[output]") {
  dseams_test::PrivateCwd cwd;
  for (int bonded : {0, 1}) {
    for (bool turned : {false, true}) {
      for (int begin = 0; begin < 6; ++begin) {
        std::vector<int> across;
        for (int k = 0; k < 6; ++k) {
          across.push_back(7 + (turned ? begin + 6 - k : begin + k) % 6);
        }
        std::vector<std::vector<int>> rows;
        for (int id = 1; id <= 12; ++id) {
          rows.push_back({id});
        }
        for (int i = bonded; i < 6; i += 2) {
          rows[static_cast<std::size_t>(i)].push_back(7 + i);
          rows[static_cast<std::size_t>(6 + i)].push_back(1 + i);
        }
        INFO("bonded from atom " << bonded + 1 << ", the other ring from atom " << across[0]
                                 << " to " << across[5]);
        REQUIRE(sout::writeBasalRingsHex({0, 1}, 1, rows, {{1, 2, 3, 4, 5, 6}, across}) == 0);
        std::ifstream file("../output/cages/hexBasalRings/basalRings1.dat");
        std::ostringstream text;
        text << file.rdbuf();
        CHECK(text.str() ==
              "# Particle IDs in the two basal rings\n1 2 3 4 5 6 \n7 8 9 10 11 12 ");
      }
    }
  }
}
