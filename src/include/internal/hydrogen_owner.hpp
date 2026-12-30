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

#ifndef DSEAMS_HYDROGEN_OWNER_HPP
#define DSEAMS_HYDROGEN_OWNER_HPP

#include <generic.hpp>
#include <mol_sys.hpp>

#include <unordered_map>
#include <vector>

// Which atom a hydrogen belongs to in the hydrogen-bond searches. This header
// is not installed.

namespace bond {

// The donor that holds a hydrogen of the cloud, or -1. near lists the atoms
// that can hold it, donor marks the atoms of the cloud that may donate.
//
// The nearest donor holds the hydrogen, the one with the lower index when two
// are equally far. Another atom that is nearer takes the hydrogen away, as the
// carbon of a C-H group beside an oxygen does. A site on one of the two is no
// such atom: the massless charge of a four-site water, the charge on a spring
// of a polarizable atom. A site on the donor lies less than half as far from it
// as from the hydrogen, and no bonded atom does. A site on the hydrogen lies
// less than a quarter as far from it as the donor, which is nearer than any
// atom bonds when the donor itself is within distCutoff. Beyond that distance
// every nearer atom takes the hydrogen.
int hydrogenOwner(const gen::FracBox &cell,
                  const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                  int hydrogen, const std::vector<int> &near,
                  const std::vector<char> &donor, double distCutoff);

// Whether an atom names its molecule. A reader of a file without molecules
// gives every atom its own ID, and a caller without them may give 0.
inline bool namesMolecule(const molSys::Point<double> &atom) {
  return atom.molID != 0 && atom.molID != atom.atomID;
}

// A molecule number for every atom of a frame whose hydrogens name no molecule:
// a hydrogen has the atom ID of the donor that it is bonded to, a donor its own
// atom ID, and every atom that is neither a number that no other atom has.
// Empty for a frame whose hydrogens name their molecules, and for one without a
// cell. Such a frame keeps its molecule IDs. donor marks the atoms of the cloud
// that may donate, and hydrogens lists its hydrogens.
std::vector<int>
moleculesByPlace(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                 const std::vector<char> &donor, const std::vector<int> &hydrogens);

// The same for the atoms of one type as donors. An oxygenType of 0 or less
// takes every atom that is no hydrogen.
std::vector<int>
moleculesByPlace(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                 int oxygenType, int hydrogenType);

// The molecule number of every atom, and the positions of the hydrogens of each
// number in the order of their atom IDs. A dump can list its atoms in another
// order in every frame, and only the IDs follow an atom. The numbers are those of
// moleculesByPlace, or the molecule IDs of a frame that has none.
struct HydrogensByMolecule {
  std::vector<int> number;
  std::unordered_map<int, std::vector<int>> hydrogens;
};

HydrogensByMolecule
hydrogensByMolecule(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                    int oxygenType, int hydrogenType);

// The oxygens and the hydrogens of a frame as clouds of their own, with the
// position that each atom has in the frame. An oxygenType of 0 or less takes
// every atom that is no hydrogen as an oxygen of type 1. The numbers of
// moleculesByPlace replace the molecule IDs of a frame that has such numbers.
struct HydrogenFrame {
  molSys::PointCloud<molSys::Point<double>, double> oxygens;
  molSys::PointCloud<molSys::Point<double>, double> hydrogens;
  std::vector<int> oxygenAt;
  std::vector<int> hydrogenAt;
};

HydrogenFrame
hydrogenFrame(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
              int oxygenType, int hydrogenType);

} // namespace bond

#endif // DSEAMS_HYDROGEN_OWNER_HPP
