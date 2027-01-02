// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <mol_sys.hpp>

#include <array>
#include <cmath>
#include <vector>

namespace dseams_test {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

inline Cloud lattice(const std::vector<std::array<double, 3>> &basis, int reps,
              double a) {
  Cloud cloud;
  int id = 1;
  for (int i = 0; i < reps; i++) {
    for (int j = 0; j < reps; j++) {
      for (int k = 0; k < reps; k++) {
        for (const auto &b : basis) {
          molSys::Point<double> p;
          p.type = 1;
          p.atomID = id;
          p.molID = id;
          p.x = (i + b[0]) * a;
          p.y = (j + b[1]) * a;
          p.z = (k + b[2]) * a;
          cloud.pts.push_back(p);
          cloud.idIndexMap[id] = id - 1;
          id++;
        }
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  const double L = reps * a;
  cloud.box = {L, L, L};
  cloud.boxLow = {0.0, 0.0, 0.0};
  return cloud;
}

inline Cloud fcc(int reps = 3) {
  return lattice(
      {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}, reps,
      4.0);
}

inline Cloud bcc() {
  return lattice({{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}}, 3, 4.0);
}

inline Cloud hcp() {
  Cloud cloud;
  const double a = 4.0;
  const double c = a * std::sqrt(8.0 / 3.0);
  const double ly = a * std::sqrt(3.0);
  const std::array<std::array<double, 3>, 4> basis = {{
      {{0.0, 0.0, 0.0}},
      {{0.5 * a, 0.5 * ly, 0.0}},
      {{0.5 * a, ly / 6.0, 0.5 * c}},
      {{0.0, 2.0 * ly / 3.0, 0.5 * c}},
  }};
  int id = 1;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      for (int k = 0; k < 3; k++) {
        for (const auto &b : basis) {
          molSys::Point<double> p;
          p.type = 1;
          p.atomID = id;
          p.molID = id;
          p.x = i * a + b[0];
          p.y = j * ly + b[1];
          p.z = k * c + b[2];
          cloud.pts.push_back(p);
          cloud.idIndexMap[id] = id - 1;
          id++;
        }
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  cloud.box = {3.0 * a, 3.0 * ly, 3.0 * c};
  cloud.boxLow = {0.0, 0.0, 0.0};
  return cloud;
}

inline Cloud strainedBcc(double a, double b, double c) {
  auto cloud = bcc();
  cloud.box = {3 * a, 3 * b, 3 * c};
  for (auto &p : cloud.pts) {
    p.x *= a / 4.0;
    p.y *= b / 4.0;
    p.z *= c / 4.0;
  }
  return cloud;
}

} // namespace dseams_test
