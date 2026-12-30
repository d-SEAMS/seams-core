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

#include <neighbours.hpp>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <unordered_set>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

// No atom that donates holds its hydrogen farther away, in Angstrom. A thiol
// has its hydrogen at 1.34 and hydrogen bromide at 1.41. All but the shortest
// hydrogen bonds are longer, so a hydrogen whose own atom is not in the cloud
// stays without one.
constexpr double kLongestBond = 1.6;

double apart2(const gen::FracBox &cell, const Cloud &cloud, int atom, int other) {
  const auto &to = cloud.pts[static_cast<std::size_t>(other)];
  const auto dr = gen::relDistFromPoint(cell, cloud, atom, to.x, to.y, to.z);
  return dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
}

} // namespace

int bond::hydrogenOwner(const gen::FracBox &cell, const Cloud &cloud, int hydrogen,
                        const std::vector<int> &near, const std::vector<char> &donor,
                        double distCutoff) {
  int owner = -1;
  double least = 0.0;
  const auto nearer = [&](double d2, int atom) {
    return owner < 0 || d2 < least || (d2 == least && atom < owner);
  };

  for (const int atom : near) {
    if (donor[static_cast<std::size_t>(atom)] == 0) continue;
    const double d2 = apart2(cell, cloud, atom, hydrogen);
    if (nearer(d2, atom)) {
      owner = atom;
      least = d2;
    }
  }
  if (owner < 0) return -1;

  const bool hasSites = least < distCutoff * distCutoff;
  for (const int atom : near) {
    if (atom == hydrogen || donor[static_cast<std::size_t>(atom)] != 0) continue;
    const double d2 = apart2(cell, cloud, atom, hydrogen);
    if (!nearer(d2, atom)) continue;
    // Half as far is a quarter of the square, a quarter as far a sixteenth.
    const bool site =
        hasSites && (4.0 * apart2(cell, cloud, atom, owner) < d2 || 16.0 * d2 < least);
    if (!site) return -1;
  }
  return owner;
}

std::vector<int> bond::moleculesByPlace(const Cloud &cloud, const std::vector<char> &donor,
                                        const std::vector<int> &hydrogens) {
  const auto at = [&](int i) -> const molSys::Point<double> & {
    return cloud.pts[static_cast<std::size_t>(i)];
  };
  const auto names = [&](int hydrogen) { return namesMolecule(at(hydrogen)); };
  const gen::FracBox cell = gen::makeFracBox(cloud);
  if (!cell.ok || hydrogens.empty() ||
      std::any_of(hydrogens.begin(), hydrogens.end(), names)) {
    return {};
  }
  // A molecule can have the ID of its hydrogen as its number.
  std::unordered_set<int> ofDonors;
  for (int i = 0; i < cloud.nop; ++i) {
    if (donor[static_cast<std::size_t>(i)] != 0 && namesMolecule(at(i))) {
      ofDonors.insert(at(i).molID);
    }
  }
  const auto shares = [&](int hydrogen) { return ofDonors.count(at(hydrogen).molID) != 0; };
  if (std::any_of(hydrogens.begin(), hydrogens.end(), shares)) {
    return {};
  }

  // The smallest integers are the IDs of no atom.
  std::vector<int> numbers(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    numbers[static_cast<std::size_t>(i)] = donor[static_cast<std::size_t>(i)] != 0
                                               ? at(i).atomID
                                               : std::numeric_limits<int>::min() + i;
  }
  const auto near = nneigh::getNewNeighbourListByIndex(cloud, kLongestBond);
  for (const int hydrogen : hydrogens) {
    const auto row = static_cast<std::size_t>(hydrogen);
    const int owner = hydrogenOwner(cell, cloud, hydrogen, near[row], donor, kLongestBond);
    if (owner >= 0) {
      numbers[row] = at(owner).atomID;
    }
  }
  return numbers;
}

std::vector<int> bond::moleculesByPlace(const Cloud &cloud, int oxygenType,
                                        int hydrogenType) {
  std::vector<char> donor(cloud.pts.size(), 0);
  std::vector<int> hydrogens;
  for (int i = 0; i < cloud.nop; ++i) {
    const int type = cloud.pts[static_cast<std::size_t>(i)].type;
    if (type == hydrogenType) {
      hydrogens.push_back(i);
    } else if (oxygenType <= 0 || type == oxygenType) {
      donor[static_cast<std::size_t>(i)] = 1;
    }
  }
  return moleculesByPlace(cloud, donor, hydrogens);
}

bond::HydrogensByMolecule bond::hydrogensByMolecule(const Cloud &cloud, int oxygenType,
                                                    int hydrogenType) {
  HydrogensByMolecule out;
  out.number = moleculesByPlace(cloud, oxygenType, hydrogenType);
  if (out.number.empty()) {
    for (const auto &atom : cloud.pts) {
      out.number.push_back(atom.molID);
    }
  }
  for (int i = 0; i < cloud.nop; ++i) {
    const auto at = static_cast<std::size_t>(i);
    if (cloud.pts[at].type == hydrogenType) {
      out.hydrogens[out.number[at]].push_back(i);
    }
  }
  const auto byId = [&](int a, int b) {
    return cloud.pts[static_cast<std::size_t>(a)].atomID <
           cloud.pts[static_cast<std::size_t>(b)].atomID;
  };
  for (auto &group : out.hydrogens) {
    std::stable_sort(group.second.begin(), group.second.end(), byId);
  }
  return out;
}

bond::HydrogenFrame bond::hydrogenFrame(const Cloud &cloud, int oxygenType,
                                        int hydrogenType) {
  const auto numbers = moleculesByPlace(cloud, oxygenType, hydrogenType);
  HydrogenFrame out;
  molSys::copyCell(cloud, out.oxygens);
  molSys::copyCell(cloud, out.hydrogens);
  const auto add = [&](int i, Cloud &part, std::vector<int> &positions) {
    auto &point = part.pts.emplace_back(cloud.pts[static_cast<std::size_t>(i)]);
    if (!numbers.empty()) {
      point.molID = numbers[static_cast<std::size_t>(i)];
    }
    part.idIndexMap[point.atomID] = part.nop;
    part.nop += 1;
    positions.push_back(i);
  };
  for (int i = 0; i < cloud.nop; ++i) {
    const int type = cloud.pts[static_cast<std::size_t>(i)].type;
    if (type == hydrogenType) {
      add(i, out.hydrogens, out.hydrogenAt);
    } else if (oxygenType <= 0) {
      add(i, out.oxygens, out.oxygenAt);
      out.oxygens.pts.back().type = 1;
    } else if (type == oxygenType) {
      add(i, out.oxygens, out.oxygenAt);
    }
  }
  return out;
}
