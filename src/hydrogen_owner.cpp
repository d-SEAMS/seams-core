//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <hydrogen_owner.hpp>

#include <cstddef>

int bond::hydrogenOwner(const gen::FracBox &cell,
                        const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                        int hydrogen, const std::vector<int> &near,
                        const std::vector<char> &donor, double distCutoff) {
  const auto apart2 = [&](int atom, int other) {
    const auto &to = cloud.pts[static_cast<std::size_t>(other)];
    const auto dr = gen::relDistFromPoint(cell, cloud, atom, to.x, to.y, to.z);
    return dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
  };
  int owner = -1;
  double least = 0.0;
  const auto nearer = [&](double d2, int atom) {
    return owner < 0 || d2 < least || (d2 == least && atom < owner);
  };

  for (const int atom : near) {
    if (donor[static_cast<std::size_t>(atom)] == 0) continue;
    const double d2 = apart2(atom, hydrogen);
    if (nearer(d2, atom)) {
      owner = atom;
      least = d2;
    }
  }
  if (owner < 0) return -1;

  const bool hasSites = least < distCutoff * distCutoff;
  for (const int atom : near) {
    if (atom == hydrogen || donor[static_cast<std::size_t>(atom)] != 0) continue;
    const double d2 = apart2(atom, hydrogen);
    if (!nearer(d2, atom)) continue;
    // Half as far is a quarter of the square, a quarter as far a sixteenth.
    const bool site = hasSites && (4.0 * apart2(atom, owner) < d2 || 16.0 * d2 < least);
    if (!site) return -1;
  }
  return owner;
}
