//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#ifndef SEAMS_ORDER_PARAMETER_H_
#define SEAMS_ORDER_PARAMETER_H_

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <cmath>
#include <memory>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include <cage.hpp>
#include <mol_sys.hpp>
#include <ring.hpp>
#include <seams_input.hpp>
#include <seams_output.hpp>

namespace topoparam {

//! Four nearest bonds limited by a radius, or radial gaps through the
//! first neighbour at or beyond a strict cutoff.
enum class WaterOrder { Tetrahedral, GapVariance };

//! Evaluate one value per site in a flat Cartesian frame. The cell is
//! (ox,oy,oz,lx,ly,lz,xy,xz,yz) with edge lengths, not dump-bound spans.
//! A positive infinite cutoff permits four bonds at any distance.
//! Missing shells and coincident tetrahedral neighbours give quiet NaN.
void localWaterOrder(std::span<const double> xyz,
                     const std::array<double, 9> &cell, WaterOrder measure,
                     double cutoff, std::span<double> result);

//! Neighbour convention for the Errington-Debenedetti tetrahedral order.
enum class TetrahedralNeighbours {
  //! The four nearest selected partners, with no radial cutoff.
  NearestFour = 0,
  //! Every selected partner at or inside the supplied cutoff. For N
  //! neighbours the standard 3/8 factor is generalized to 9/(2 N (N-1)),
  //! which keeps the ideal-gas mean at zero.
  WithinCutoff = 1
};

//! Errington-Debenedetti tetrahedral order for selected centres against an
//! independently selected partner set. Empty selections mean every atom.
//! A centre is excluded from its own partner shell. Results follow centre
//! order. A centre with fewer than four available neighbours is quiet NaN.
std::vector<double> tetrahedralOrder(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<int> &centres, const std::vector<int> &partners,
    TetrahedralNeighbours convention, double cutoff);

//! Shiratani-Sasai Local Structure Index for selected centres and partners.
//! With sorted distances r_1 <= ... <= r_N <= cutoff < r_{N+1}, LSI is the
//! population variance of the N gaps r_{i+1} - r_i. No partner inside the
//! cutoff, or none beyond it, is quiet NaN.
std::vector<double> localStructureIndex(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<int> &centres, const std::vector<int> &partners,
    double cutoff);

//! Calculates the height%, an average measure of filled volume. The average
//! height of a prism can be taken to be 2.75-2.85 Angstrom. (Koga et. al.,
//! 2001)
double
normHeightPercent(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                  int nPrisms, double avgPrismHeight);

//! Calculates the coverage area%, an area-based measure of relative proportion
//! of monolayer ices.
std::vector<double>
calcCoverageArea(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                 const std::vector<std::vector<int>> &rings, double sheetArea);

//! Absolute projected areas of the primitive rings, summed without storing
//! the rings. xy, xz and yz are the same three quantities projAreaSingleRing
//! adds. The neighbour rows are a cutoff CSR with no self entry.
struct PrimitiveRingCoverage {
  double xy = 0.0;
  double xz = 0.0;
  double yz = 0.0;
  // Absolute area of one ring size. Slot 0 is size 3. The three columns
  // are XY, XZ, and YZ, halved the same way as xy, xz, and yz.
  double by_size[4][3] = {};
  std::int64_t n3 = 0;
  std::int64_t n4 = 0;
  std::int64_t n5 = 0;
  std::int64_t n6 = 0;
};

PrimitiveRingCoverage primitiveRingCoverage(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> &offsets, const std::vector<int> &cols, int maxDepth);

//! Coverage area% of the cutoff primitive rings. The same three percentages
//! as calcCoverageArea on the ring list, and the same bits when that list
//! fits. A frame with more primitive rings than the stored list keeps is
//! summed while those rings are counted. storedRingLimit is that list size.
std::vector<double>
calcCoverageArea(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                 double cutoff, int maxDepth, double sheetArea,
                 std::size_t storedRingLimit = 50000000);

//! Calculates the projected area on the XY, YZ and XZ planes
std::vector<double>
projAreaSingleRing(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                   const std::vector<int> &ring);

//! Per-atom Rodger F4 = mean of cos(3 phi) over H-O...O-H dihedrals of
//! this oxygen with its oxygen neighbours. An oxygen holds the hydrogens
//! that share its molID. Where no hydrogen names a molecule, it holds those
//! within 1.6 Angstrom to which no other atom is nearer, as in bond.hpp. An
//! oxygen with no hydrogens (mW) is quiet_NaN.
//! nList is by atom ID with the leading self entry, as neighListO.
std::vector<double>
rodgerF4(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
         const std::vector<std::vector<int>> &nList, int oxygenType,
         int hydrogenType);

//! Mean of the finite per-atom F4 values; quiet_NaN when none are finite.
double meanFinite(const std::vector<double> &values);

//! Jump-rotor tau_90 from two frames. Each water is the H-H vector of
//! the first two hydrogens that its oxygen holds, found as in rodgerF4 and
//! taken in the order of their atom IDs. Returns dt when any water with the
//! same two in both frames rotates by at least 90 degrees, quiet_NaN
//! otherwise.
double jumpRotorTau90(
    const molSys::PointCloud<molSys::Point<double>, double> &frame0,
    const molSys::PointCloud<molSys::Point<double>, double> &frame1, double dt,
    int oxygenType, int hydrogenType);

//! CHILL+ cubic/hexagonal molecules binned into basal layers along
//! `axis` (0=x, 1=y, 2=z). phiC is N_Ic / (N_Ic + N_Ih). sequence is
//! one character per layer: C cubic-majority, H hexagonal-majority,
//! M a tie with ice present, . empty. The layers are parallel to the faces
//! that the other two edges of the cell span, and are counted from the lower
//! face. layerWidth is measured along the normal of the faces, which with
//! right angles is the axis itself.
struct LayerStack {
  double phiC = 0.0;
  std::string sequence;
  std::vector<int> cubicPerLayer;
  std::vector<int> hexPerLayer;
};

LayerStack
layerCubicity(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
              int axis = 2, double layerWidth = 3.7);

//! Literature I_sd reference: CHILL+ molecules binned by coordinate.
//! TUM/rings stacking: only HC-basal and DDC-equatorial six-rings vote.
//! Prismatic/peripheral rings and non-plane cages (clathrate 5^12) do
//! not write a letter. Ions stay off the ring graph the caller passes.
//! phiC is N_equatorial / (N_basal + N_equatorial) over plane rings.
LayerStack
tumLayerStack(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
              const std::vector<std::vector<int>> &rings,
              const std::vector<bool> &basal, const std::vector<bool> &equatorial,
              int axis = 2, double layerWidth = 3.7);

} // namespace topoparam

#endif // SEAMS_ORDER_PARAMETER_H_
