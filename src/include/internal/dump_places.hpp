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

#ifndef DSEAMS_DUMP_PLACES_HPP
#define DSEAMS_DUMP_PLACES_HPP

#include <mol_sys.hpp>
#include <string>

namespace sinp {

/** @brief The cell of a LAMMPS dump frame and the place of each atom.
 *  @details Both follow the rules of readLammpsTrj, and `idIndexMap` finds an
 *  atom by its ID. Types and molecules are not read, so the frame may lack
 *  these columns or hold text in them.
 *  @throws std::runtime_error Where readLammpsTrj throws one, except for a
 *  missing type column.
 */
[[nodiscard]] molSys::PointCloud<molSys::Point<double>, double>
readDumpPlaces(const std::string &filename, int frame);

} // namespace sinp

#endif // DSEAMS_DUMP_PLACES_HPP
