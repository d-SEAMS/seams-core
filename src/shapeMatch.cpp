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

#include <ira_sofi.hpp>
#include <generic.hpp>
#include <shapeMatch.hpp>
#include <vec3.hpp>

namespace {

// Height of the pair along the basal-ring normal. A prism is stacked:
// coplanar rings have no component on that normal. Positions are taken
// as minimum-image offsets from the first atom of basal1.
double basalStackHeight(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> &basal1, const std::vector<int> &basal2) {
  if (basal1.size() < 3 || basal2.empty()) {
    return 0.0;
  }
  const int origin = basal1[0];
  const gen::FracBox box = gen::makeFracBox(yCloud);
  auto centroid = [&](const std::vector<int> &ring) {
    std::array<double, 3> c{0.0, 0.0, 0.0};
    for (int idx : ring) {
      const auto d = gen::relDist(box, yCloud, origin, idx);
      c[0] += d[0];
      c[1] += d[1];
      c[2] += d[2];
    }
    const double n = static_cast<double>(ring.size());
    c[0] /= n;
    c[1] /= n;
    c[2] /= n;
    return c;
  };
  const auto u = gen::relDist(box, yCloud, origin, basal1[1]);
  std::array<double, 3> normal{0.0, 0.0, 0.0};
  double nlen = 0.0;
  for (std::size_t k = 2; k < basal1.size(); ++k) {
    const auto v = gen::relDist(box, yCloud, origin, basal1[k]);
    normal = seams::vec3::cross(u, v);
    nlen = seams::vec3::norm(normal);
    if (nlen > 1e-12) {
      break;
    }
  }
  if (nlen == 0.0) {
    return 0.0;
  }
  const auto c1 = centroid(basal1);
  const auto c2 = centroid(basal2);
  const std::array<double, 3> rise = {c2[0] - c1[0], c2[1] - c1[1], c2[2] - c1[2]};
  return std::fabs(seams::vec3::dot(rise, normal)) / nlen;
}

} // namespace

/**
 * @details Shape-matching for a pair of polygon basal rings. Returns true if
 * the pair of basal rings form a prism block.
 */
bool match::matchPrism(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList, const Eigen::MatrixXd &refPoints,
    std::vector<int> &basal1, std::vector<int> &basal2,
    std::vector<double> &rmsdPerAtom, bool isPerfect) {
  //
  int ringSize = static_cast<int>(basal1.size()); // Number of nodes in each basal ring
  std::vector<int> matchedBasal1,
      matchedBasal2; // Re-ordered basal rings 1 and 2
  int dim = 3;       // Number of dimensions
  // Matrices for the point sets of the target basal rings
  Eigen::MatrixXd basal1Set(ringSize,
                            dim); // Point set for the first basal ring
  Eigen::MatrixXd basal2Set(ringSize,
                            dim); // Point set for the second basal ring
  int startingIndex; // Index in the basal rings from which the reference point
                     // set is matched
  // Variables for the absolute orientation
  std::vector<double> quat1, quat2; // quaternion rotation
  double rmsd1, rmsd2;              // least total RMSD
  std::vector<double> rmsdList1,
      rmsdList2;         // List of RMSD per atom in the order fed in
  double scale1, scale2; // Scale factor
  // -----------------------
  // Getting the target Eigen vectors
  // Get the re-ordered matched basal rings, ordered with respect to each other
  int orderResult = pntToPnt::relOrderPrismBlock(yCloud, basal1, basal2, nList,
                                                  matchedBasal1, matchedBasal2);
  // -----------------------
  // If reordering failed, the basal rings could not be matched
  if (orderResult != 0 || matchedBasal1.empty() || matchedBasal2.empty()) {
    return false;
  }
  // Match the basal rings with a complete prism block, given the relatively
  // ordered basal rings This actually only needs to be done for deformed prism
  // blocks
  bool blockMatch = match::matchPrismBlock(
      yCloud, nList, refPoints, matchedBasal1, matchedBasal2, startingIndex);
  // -----------------------
  // Check for deformed prisms
  if (!isPerfect) {
    if (!blockMatch) {
      return blockMatch;
    }
  }
  // If the deformed prism does not fulfil the shape matching criterion, then do
  // not calculate the RMSD per atom
  // -----------------------
  // Section for RMSD per atom, based on basal ring matching

  basal1Set =
      pntToPnt::fillPointSetPrismRing(yCloud, matchedBasal1, startingIndex);
  // Fill up the point set for basal2
  basal2Set =
      pntToPnt::fillPointSetPrismRing(yCloud, matchedBasal2, startingIndex);
  // Use Horn's algorithm to calculate the absolute orientation and RMSD etc.
  // The atoms of a ring that it cannot align keep the RMSD they have.
  const bool aligned1 = absor::hornAbsOrientation(refPoints, basal1Set, quat1, rmsd1,
                                                  rmsdList1, scale1) == 0; // basal1
  const bool aligned2 = absor::hornAbsOrientation(refPoints, basal2Set, quat2, rmsd2,
                                                  rmsdList2, scale2) == 0; // basal2
  // // ------------
  // // Update the per-atom RMSD for each particle
  // // Basal1
  // match::updatePerAtomRMSDRing(matchedBasal1, startingIndex, rmsdList1,
  //                              rmsdPerAtom);
  // // Basal2
  // match::updatePerAtomRMSDRing(matchedBasal2, startingIndex, rmsdList2,
  //                              rmsdPerAtom);
  // // ------------
  // ------------
  // Update the RMSD (obtained for each ring) for each particle
  // Basal1
  if (aligned1) {
    match::updateRMSDRing(matchedBasal1, startingIndex, rmsd1, rmsdPerAtom);
  }
  // Basal2
  if (aligned2) {
    match::updateRMSDRing(matchedBasal2, startingIndex, rmsd2, rmsdPerAtom);
  }
  // ------------

  return true;
} // end of function

/**
 * @details For the pentagonal nanochannels in amorphous ice.
 *
 * These must be aligned.
 *
 * Shape-matching for a pair of polygon basal rings.
 * Returns true if the pair of  basal rings form a prism block.
 */
bool match::matchUntetheredPrism(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList, const Eigen::MatrixXd &refPoints,
    std::vector<int> &basal1, std::vector<int> &basal2,
    std::vector<double> &rmsdPerAtom) {
  //
  int ringSize = static_cast<int>(basal1.size()); // Number of nodes in each basal ring
  std::vector<int> matchedBasal1,
      matchedBasal2; // Re-ordered basal rings 1 and 2
  int dim = 3;       // Number of dimensions
  // Matrices for the point sets of the target basal rings
  Eigen::MatrixXd basal1Set(ringSize,
                            dim); // Point set for the first basal ring
  Eigen::MatrixXd basal2Set(ringSize,
                            dim); // Point set for the second basal ring
  int startingIndex; // Index in the basal rings from which the reference point
                     // set is matched
  // Variables for the absolute orientation
  std::vector<double> quat1, quat2; // quaternion rotation
  double rmsd1, rmsd2;              // least total RMSD
  std::vector<double> rmsdList1,
      rmsdList2;         // List of RMSD per atom in the order fed in
  double scale1, scale2; // Scale factor
  // Getting the target Eigen vectors
  // Get the re-ordered matched basal rings, ordered with respect to each other
  int orderResult = pntToPnt::relOrderPrismBlock(yCloud, basal1, basal2,
                                                  matchedBasal1, matchedBasal2);
  // -----------------------
  // If reordering failed, the basal rings could not be matched
  if (orderResult != 0 || matchedBasal1.empty() || matchedBasal2.empty()) {
    return false;
  }
  // Match the basal rings with a complete prism block, given the relatively
  // ordered basal rings This actually only needs to be done for deformed prism
  // blocks
  bool blockMatch = match::matchPrismBlock(
      yCloud, nList, refPoints, matchedBasal1, matchedBasal2, startingIndex);
  // -----------------------
  // Check to see if the prism matches the reference prism block
  if (!blockMatch) {
    return blockMatch;
  }

  // If the deformed prism does not fulfil the shape matching criterion, then do
  // not calculate the RMSD per atom
  // -----------------------
  // Section for RMSD per atom, based on basal ring matching

  basal1Set =
      pntToPnt::fillPointSetPrismRing(yCloud, matchedBasal1, startingIndex);
  // Fill up the point set for basal2
  basal2Set =
      pntToPnt::fillPointSetPrismRing(yCloud, matchedBasal2, startingIndex);
  // Use Horn's algorithm to calculate the absolute orientation and RMSD etc.
  // The atoms of a ring that it cannot align keep the RMSD they have.
  const bool aligned1 = absor::hornAbsOrientation(refPoints, basal1Set, quat1, rmsd1,
                                                  rmsdList1, scale1) == 0; // basal1
  const bool aligned2 = absor::hornAbsOrientation(refPoints, basal2Set, quat2, rmsd2,
                                                  rmsdList2, scale2) == 0; // basal2
  // // Calculate the angular distance between basal1 and basal2
  // angDist = gen::angDistDegQuaternions(quat1, quat2);
  // // Check if the shapes are aligned
  // if (angDist > cutoffAngle) {
  //   return false;
  // } // If not aligned, it is not a prism block
  // ------------
  // Update the RMSD (obtained for each ring) for each particle
  // Basal1
  if (aligned1) {
    match::updateRMSDRing(matchedBasal1, startingIndex, rmsd1, rmsdPerAtom);
  }
  // Basal2
  if (aligned2) {
    match::updateRMSDRing(matchedBasal2, startingIndex, rmsd2, rmsdPerAtom);
  }
  // ------------

  return true;
} // end of function

//! Update the per-particle RMSD for a prism block basal ring.
int match::updatePerAtomRMSDRing(const std::vector<int> &basalRing, int startingIndex,
                                 const std::vector<double> &rmsdFromMatch,
                                 std::vector<double> &rmsdPerAtom) {
  //
  int atomIndex;                   // Atom particle index, in rmsdPerAtom
  int ringSize = static_cast<int>(basalRing.size()); // Size of the basal ring
  int index;                       // Corresponding index in the basal ring
  double iRMSD;                    // Per-particle RMSD

  // -----------------
  // Update the RMSD per particle
  for (int i = 0; i < ringSize; i++) {
    index = i + startingIndex; // Corresponding index in the basal ring
    // Wrap-around
    if (index >= ringSize) {
      index -= ringSize;
    } // end of wrap-around
    //
    // Get the atom index
    atomIndex = basalRing[static_cast<std::size_t>(index)];
    // Get and update the RMSD per particle
    iRMSD = rmsdFromMatch[static_cast<std::size_t>(i)];
    if (rmsdPerAtom[static_cast<std::size_t>(atomIndex)] == -1) {
      rmsdPerAtom[static_cast<std::size_t>(atomIndex)] = iRMSD;
    } // end of update of RMSD

  } // end of updating the RMSD per particle
  // -----------------
  // finito
  return 0;
} // end of function

//! Update the RMSD for each particle with the RMSD of each ring for a prism
//! block basal ring.
int match::updateRMSDRing(const std::vector<int> &basalRing, int startingIndex,
                          double rmsdVal, std::vector<double> &rmsdPerAtom) {
  //
  int atomIndex;                   // Atom particle index, in rmsdPerAtom
  int ringSize = static_cast<int>(basalRing.size()); // Size of the basal ring
  int index;                       // Corresponding index in the basal ring

  // -----------------
  // Update the RMSD per particle
  for (int i = 0; i < ringSize; i++) {
    index = i + startingIndex; // Corresponding index in the basal ring
    // Wrap-around
    if (index >= ringSize) {
      index -= ringSize;
    } // end of wrap-around
    //
    // Get the atom index
    atomIndex = basalRing[static_cast<std::size_t>(index)];
    // The RMSD value to update with is rmsdVal
    if (rmsdPerAtom[static_cast<std::size_t>(atomIndex)] == -1) {
      rmsdPerAtom[static_cast<std::size_t>(atomIndex)] = rmsdVal;
    } // end of update of RMSD

  } // end of updating the RMSD for each particle
  // -----------------
  // finito
  return 0;
} // end of function

//! Shape-matching for a pair of polygon basal rings, comparing with a complete
//! prism block. Returns true if the pair of basal rings form a prism block.
bool match::matchPrismBlock(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList, const Eigen::MatrixXd &refPoints,
    std::vector<int> &basal1, std::vector<int> &basal2, int &beginIndex) {
  //
  int ringSize = static_cast<int>(basal1.size()); // Number of nodes in the basal rings
  bool isMatch; // Qualifier for whether the prism block matches or not
  // The reference height is this candidate's own mean pairwise
  // distance, and an RMSD of 6 still counts as a match, so two
  // coplanar squares are accepted. A prism is stacked: reject a pair
  // whose centroids have no component along the basal normal.
  beginIndex = 0;
  if (basalStackHeight(yCloud, basal1, basal2) <= 1e-8) {
    return false;
  }
  int dim = 3;  // Number of dimensions
  int nop = 2 * ringSize; // Number of particles in the prism block
  Eigen::MatrixXd refPrismBlock(
      nop, dim); // eigen matrix for the reference prism block
  Eigen::MatrixXd targetPrismBlock(
      nop, dim);     // eigen matrix for the target prism block
  int startingIndex = 0; // Index from which the basal rings will be ordered
                         // (permutations)
  // variables for shape-matching
  std::vector<double> quat;     // Quaternion for the rotation
  double rmsd = 0.0;            // RMSD value for the entire shape
  std::vector<double> rmsdList; // RMSD value for each point
  double scale;                 // Scale factor
  // ----------------------------------------------------
  // Get the reference prism block
  refPrismBlock =
      pntToPnt::createPrismBlock(yCloud, refPoints, ringSize, basal1, basal2);
  // ----------------------------------------------------

  targetPrismBlock =
      pntToPnt::fillPointSetPrismBlock(yCloud, basal1, basal2, 0);
  if (ira::orient(refPrismBlock, targetPrismBlock, quat, rmsd)) {
    beginIndex = 0;
    return rmsd <= 6.0;
  }

  // Loop through possible point-to-point correspondences
  if (ringSize % 2 == 0 || ringSize == 3) {
    startingIndex = 0;
    // Fill up the point set for the target prism block
    targetPrismBlock =
        pntToPnt::fillPointSetPrismBlock(yCloud, basal1, basal2, 0);
    // Shape-matching. A pair that Horn cannot align is no prism block; the
    // negative RMSD it carries would pass the criterion below.
    if (absor::hornAbsOrientation(refPrismBlock, targetPrismBlock, quat, rmsd,
                                  rmsdList, scale) != 0) {
      return false;
    }
  } // even or if there are 3 nodes
  else {
    // Define the vector, RMSD etc:
    std::vector<double> currentQuat; // quaternion rotation
    double currentRmsd;              // least total RMSD
    std::vector<double>
        currentRmsdList; // List of RMSD per atom in the order fed in
    double currentScale;
    bool aligned = false; // Whether Horn has solved a permutation so far
    // Loop through all possible startingIndex
    for (int i = 0; i < ringSize; i++) {
      //
      // Fill up the point set for basal1
      targetPrismBlock =
          pntToPnt::fillPointSetPrismBlock(yCloud, basal1, basal2, i);
      // Use Horn's algorithm to calculate the absolute orientation and RMSD
      // etc. for basal1
      // A permutation Horn cannot solve carries a negative RMSD, which would
      // win every subsequent comparison; drop it from the search.
      if (absor::hornAbsOrientation(refPrismBlock, targetPrismBlock,
                                    currentQuat, currentRmsd, currentRmsdList,
                                    currentScale) != 0) {
        continue;
      }
      // The least RMSD belongs to the correct mapping
      if (!aligned || currentRmsd < rmsd) {
        quat = currentQuat;
        rmsd = currentRmsd;
        rmsdList = currentRmsdList;
        scale = currentScale;
        startingIndex = i;
        aligned = true;
      } // end of comparison and filling
    }   // end of loop through startingIndex
    if (!aligned) {
      return false;
    }
  } // ringSize is odd, so every point must be tried

  // Update the index from which matching is started
  beginIndex = startingIndex;

  // // TEST DELETE BLOCK LATER
  // if (ringSize == 6) {
  //   std::fstream rmsdFile;
  //   rmsdFile.open("../runOne/topoINT/rmsd6.dat",
  //                 std::fstream::in | std::fstream::out | std::fstream::app);
  //   rmsdFile << rmsd << "\n";
  //   rmsdFile.close();
  // } else if (ringSize == 4) {
  //   std::fstream rmsdFile;
  //   rmsdFile.open("../runOne/topoINT/rmsd4.dat",
  //                 std::fstream::in | std::fstream::out | std::fstream::app);
  //   rmsdFile << rmsd << "\n";
  //   rmsdFile.close();
  // }
  // // END OF BLOCK TO BE DELETED

  // Condition for shape-matching
  if (rmsd <= 6) {
    isMatch = true; // Is a prism block
  }                 // within RMSD range
  else {
    isMatch = false;
  }

  // Return
  return isMatch;
}
