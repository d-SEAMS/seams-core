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

#include <bulkTUM.hpp>
#include <ira_sofi.hpp>
#include <region_errors.hpp>
#include <result_file.hpp>

#include <algorithm>
#include <stdexcept>

// -----------------------------------------------------------------------------------------------------
// TOPOLOGICAL UNIT MATCHING ALGORITHMS
// -----------------------------------------------------------------------------------------------------

/**
 * @details Finds out if rings constitute double-diamond cages or hexagonal
 * cages. Requires a neighbour list (by index) and a vector of vectors of
 * primitive rings which should also be by index. This is registered as a Lua
 * function and is accessible to the user. Internally, this function calls the
 * following functions:
 *   - ring::getSingleRingSize (Saves rings of a single ring size into a new
 * vector of vectors, which is subsequently used for finding DDCs, HCs etc).
 *   - ring::findDDC (Finds the DDCs).
 *   - ring::findHC (Finds the HCs).
 *   - ring::findMixedRings (Finds the mixed rings, which are shared by DDCs and
 * HCs both).
 *   - ring::getStrucNumbers (Gets the number of structures (DDCs, HCs, mixed
 * rings, basal rings, prismatic rings, to be used for write-outs).
 *   - sout::writeTopoBulkData (Writes out the numbers and data obtained for the
 *    current frame).
 *   - ring::getAtomTypesTopoBulk (Gets the atom type for every atom, to be used
 * for printing out the ice types found).
 *   - sout::writeLAMMPSdataTopoBulk (Writes out the atoms, with the classified
 *    types, into a LAMMPS data file, which can be visualized in OVITO).
 *  @param[in] path The file path of the output directory to which output files
 *   will be written.
 *  @param[in] rings Vector of vectors containing the primitive rings. This
 *   contains rings of all sizes.
 *  @param[in] nList Row-ordered neighbour list, by index.
 *  @param[in] yCloud The input PointCloud, with respect to which the indices in
 *   the rings and nList vector of vectors have been saved.
 *  @param[in] firstFrame First frame to be analyzed
 *  @param[in] onlyTetrahedral Flag for only finding DDCs and HCs (true) or also
 *   finding PNCs (false)
 */
int tum3::topoUnitMatchingBulk(
    std::string path, const std::vector<std::vector<int>> &rings,
    const std::vector<std::vector<int>> &nList,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int firstFrame,
    bool printClusters, bool onlyTetrahedral, std::string templatePath) {
  // The input rings vector has rings of all sizes

  // ringType has a value for rings of a particular size
  std::vector<ring::strucType>
      ringType; // This vector will have a value for each ring inside
                // ringList, of type enum strucType in gen.hpp
  // Make a list of all the DDCs and HCs
  std::vector<cage::Cage> cageList;
  std::vector<std::vector<int>>
      ringsOneType;    // Vector of vectors of rings of a single size
  int initRingSize;    // Todo or not: calculate the PNCs or not
  int maxRingSize = 6; // DDCs and HCs are for 6-membered rings
  std::vector<cage::iceType>
      atomTypes; // This vector will have a value for every atom
  // Number of types
  int numHC = 0, numDDC = 0, mixedRings = 0, prismaticRings = 0, basalRings = 0;
  // Shape-matching variables ----
  double rmsd;              // RMSD value for a particular cage type
  std::vector<double> quat; // Quaternion obtained from shape-matching
  std::vector<std::vector<double>> quatList; // List of quaternions
  // Reference points
  Eigen::MatrixXd refPntsDDC(14,
                             3); // Reference point set (Eigen matrix) for a DDC
  Eigen::MatrixXd refPntsHC(12,
                            3); // Reference point set (Eigen matrix) for a DDC

  // Vector for the RMSD per atom and the RMSD per ring:
  std::vector<double> rmsdPerAtom;
  std::vector<int>
      noOfCommonElements; // An atom can belong to more than one ring or shape
  //

  if (onlyTetrahedral) {
    initRingSize = 6;
  } else {
    initRingSize = 5;
  }

  // Init the atom type vector
  atomTypes.resize(static_cast<std::size_t>(yCloud.nop)); // Has a value for each atom
  // Init the rmsd per atom
  rmsdPerAtom.resize(static_cast<std::size_t>(yCloud.nop), -1);    // Has a value for each atom
  noOfCommonElements.resize(static_cast<std::size_t>(yCloud.nop)); // Has a value for each atom

  // ----------------------------------------------
  // Init
  // Get rings of size 5 or 6.
  for (int ringSize = initRingSize; ringSize <= maxRingSize; ringSize++) {
    // Clear ringsOneType
    ring::clearRingList(ringsOneType);
    // Get rings of the current ring size
    ringsOneType = ring::getSingleRingSize(rings, ringSize);
    // Skip for zero rings
    if (ringsOneType.empty()) {
      continue;
    } // skip for no rings of ringSize
    //
    // Init the ringType vector
    ringType.resize(
        ringsOneType.size()); // Has a value for each ring. init to zero.
    // ----------------------------------------------
    if (ringSize == 6) {
      // Get the cages

      // Find the DDCs and HCs
      cageList = tum3::topoBulkCriteria(path, ringsOneType, nList, yCloud,
                                        firstFrame, numHC, numDDC, ringType);

      // Gets the atom type for every atom, to be used for printing out the ice
      // types found
      ring::getAtomTypesTopoBulk(ringsOneType, ringType, atomTypes);
    }
    // Finding the 5-membered prismatic blocks
    else {
      // Get the prism block classifications
      prism3::findBulkPrisms(ringsOneType, ringType, nList, yCloud,
                             rmsdPerAtom);
      // Gets the atom type for every atom, to be used for printing out the ice
      // types found
      ring::getAtomTypesTopoBulk(ringsOneType, ringType, atomTypes);
    }
  }

  // --------------------------------------------------
  // SHAPE-MATCHING
  //
  // Get the reference point sets
  //
  std::string filePathHC = templatePath + "/hc.xyz";
  std::string filePathDDC = templatePath + "/ddc.xyz";
  refPntsHC = tum3::buildRefHC(filePathHC);    // HC
  refPntsDDC = tum3::buildRefDDC(filePathDDC); // DDC
  //
  // Init
  //
  // Loop through all the atoms and set commonElements to 1 for PNC atoms
  for (int i = 0; i < yCloud.nop; i++) {
    if (rmsdPerAtom[static_cast<std::size_t>(i)] != -1) {
      noOfCommonElements[static_cast<std::size_t>(i)] = 1;
    } // for atoms which have been updated
  }   // end of updating commonElements
  //
  // Loop through the entire cageList vector of cages to match the HCs and DDCs
  //
  // HCs are first, followed by DDCs.
  //
  // Cages are matched independently; the per-atom accumulation is the only
  // shared state and runs under a critical section
  quatList.assign(cageList.size(), {});
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(dynamic, 16) private(quat, rmsd)
#endif
  for (int icage = 0; icage < static_cast<int>(cageList.size()); icage++) {
    errors.run([&] {
      if (icage < numHC) {
        tum3::shapeMatchHC(yCloud, refPntsHC, cageList[static_cast<std::size_t>(icage)], ringsOneType,
                           nList, quat, rmsd);
      } else {
        tum3::shapeMatchDDC(yCloud, refPntsDDC, cageList, icage, ringsOneType,
                            quat, rmsd);
      }
      quatList[static_cast<std::size_t>(icage)] = quat;
      // A critical block is its own must-not-throw region, so its body
      // needs a handler of its own.
#ifdef SEAMS_HAS_OPENMP
#pragma omp critical(seams_tum_rmsd)
#endif
      errors.run([&] {
        tum3::updateRMSDatom(ringsOneType, cageList[static_cast<std::size_t>(icage)], rmsd,
                             rmsdPerAtom, noOfCommonElements, atomTypes);
      });
    });
  } // end of looping through all cages
  errors.rethrow();

  // --------------------------------------------------
  // Getting the RMSD per atom
  // Average the RMSD per atom
  tum3::averageRMSDatom(rmsdPerAtom, noOfCommonElements);
  // --------------------------------------------------

  // Print out the lammps data file with the bonds and types
  sout::writeLAMMPSdataTopoBulk(yCloud, nList, atomTypes, path);
  // To output the bonds between dummy atoms, uncomment the following line
  // sout::writeLAMMPSdataTopoBulk(yCloud, nList, atomTypes, path, true);

  // --------------------------------------------------
  // Writes out the dumpfile
  //
  std::vector<int> dumpAtomTypes; // Must be typecast to int
  dumpAtomTypes.resize(atomTypes.size());
  // Change from enum to int
  for (int i = 0; i < atomTypes.size(); i++) {
    if (atomTypes[static_cast<std::size_t>(i)] == cage::iceType::hc) {
      dumpAtomTypes[static_cast<std::size_t>(i)] = 1;
    } // HC
    else if (atomTypes[static_cast<std::size_t>(i)] == cage::iceType::ddc) {
      dumpAtomTypes[static_cast<std::size_t>(i)] = 2;
    } // DDC
    else if (atomTypes[static_cast<std::size_t>(i)] == cage::iceType::mixed) {
      dumpAtomTypes[static_cast<std::size_t>(i)] = 3;
    } // mixed rings
    else if (atomTypes[static_cast<std::size_t>(i)] == cage::iceType::pnc) {
      dumpAtomTypes[static_cast<std::size_t>(i)] = 4;
    } // pnc
    else if (atomTypes[static_cast<std::size_t>(i)] == cage::iceType::mixed2) {
      dumpAtomTypes[static_cast<std::size_t>(i)] = 5;
    } // shared by pnc and ddc/hc
    else {
      dumpAtomTypes[static_cast<std::size_t>(i)] = 0;
    } // dummy atoms
  }   // end of changing the type to int
  sout::writeLAMMPSdumpCages(yCloud, rmsdPerAtom, dumpAtomTypes, path,
                             firstFrame);
  // --------------------------------------------------
  //
  // PRINT THE CLUSTERS
  //
  if (printClusters) {
    // Print the clusters
    tum3::clusterCages(yCloud, path, ringsOneType, cageList, numHC, numDDC);
  } // end of printing individual clusters
  // --------------------------------------------------
  return 0;
}

// Shape-matching for an HC
/**
 * @details Match the input cage with a perfect HC.
 *   The quaternion for the rotation and the RMSD is outputted.
 *  @param[in] refPoints The point set of the reference system (or right
 *   system). This is a \f$ (n \times 3) \f$ Eigen matrix. Here, \f$ n \f$ is
 * the number of particles.
 *  @param[in] targetPoints \f$ (n \times 3) \f$ Eigen matrix of the
 *   candidate/test system (or left system).
 *  @param[in, out] quat The quaternion for the optimum rotation of the left
 *   system into the right system.
 *  @param[in, out] scale The scale factor obtained from Horn's algorithm.
 */
int tum3::shapeMatchHC(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const Eigen::MatrixXd &refPoints, cage::Cage cageUnit,
    const std::vector<std::vector<int>> &rings, const std::vector<std::vector<int>> &nList,
    std::vector<double> &quat, double &rmsd) {
  //
  int iring,
      jring; // Indices in the ring vector of vectors for the basal rings
  std::vector<int> basal1,
      basal2;       // Re-ordered basal rings matched to each other
  int ringSize = 6; // Each ring has 6 nodes
  Eigen::MatrixXd targetPointSet(12, 3); // Target point set (Eigen matrix)
  //
  std::vector<double> rmsdList; // Per-point RMSD scratch, sized by Horn
  std::vector<double> currentQuat; // quaternion rotation
  double currentRmsd;              // least RMSD
  double currentScale;             // scale
  bool matched = false; // Whether any correspondence solved

  // A cage no correspondence can solve reports the unset sentinel instead of
  // inheriting the previous cage's outputs through the in-out references
  quat.clear();
  rmsd = -1.0;

  // Init
  iring = cageUnit.rings[0]; // Index of basal1
  jring = cageUnit.rings[1]; // Index of basal2
  //
  // ----------------
  // Re-order the basal rings so that they are matched. Two rings without such an
  // order are no HC: the cage keeps the unset sentinel
  if (pntToPnt::relOrderHC(yCloud, rings[static_cast<std::size_t>(iring)], rings[static_cast<std::size_t>(jring)], nList, basal1,
                           basal2) != 0) {
    return 0;
  }
  // ----------------
  // The ring topology fixes the point correspondence, so the joint
  // assignment-plus-rotation search of IRA is redundant here: on 400 mW
  // cages the Horn orbit scored better on every one at a tenth of the
  // cost. IRA remains the correspondence-free matcher of the descriptor
  // overlay, where no topology supplies the assignment.
  // Six cyclic alignments exhaust the correspondence orbit modulo the
  // reference's proper rotations: the in-plane two-fold axes of the cage
  // template absorb the reversed traversals, and matching both directions
  // on 1950 cages changed no RMSD beyond 5e-7
  for (int i = 0; i < ringSize; i++) {
    targetPointSet = pntToPnt::changeHexCageOrder(yCloud, basal1, basal2, i);
    // A correspondence Horn cannot solve carries a negative RMSD, which
    // would win every subsequent comparison; drop it from the search
    if (absor::hornAbsOrientation(refPoints, targetPointSet, currentQuat,
                                  currentRmsd, rmsdList, currentScale) != 0) {
      continue;
    }
    if (!matched || currentRmsd < rmsd) {
      quat = currentQuat;
      rmsd = currentRmsd;
      matched = true;
    } // Update if this is a better match
  }   // Cyclic alignments
  // ----------------
  return 0;
}

// Shape-matching for a DDC
/**
 * @details Match the input cage with a perfect DDC.
 *  The quaternion for the rotation and the RMSD is outputted.
 * @param[in] refPoints The point set of the reference system (or right
 *  system). This is a \f$ (n \times 3) \f$ Eigen matrix. Here, \f$ n \f$ is the
 *  number of particles.
 *  @param[in] targetPoints \f$ (n \times 3) \f$ Eigen matrix of the
 *   candidate/test system (or left system).
 *  @param[in, out] quat The quaternion for the optimum rotation of the left
 *   system into the right system.
 *  @param[in, out] scale The scale factor obtained from Horn's algorithm.
 */
int tum3::shapeMatchDDC(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const Eigen::MatrixXd &refPoints, const std::vector<cage::Cage> &cageList,
    int cageIndex, const std::vector<std::vector<int>> &rings,
    std::vector<double> &quat, double &rmsd) {
  //
  std::vector<int> ddcOrder;             // Connectivity of the DDC
  int ringSize = 6;                      // Each ring has 6 nodes
  Eigen::MatrixXd targetPointSet(14, 3); // Target point set (Eigen matrix)
  //
  std::vector<double> rmsdList; // Per-point RMSD scratch, sized by Horn
  std::vector<double> currentQuat; // quaternion rotation
  double currentRmsd;              // least RMSD
  double currentScale;             // scale
  bool matched = false; // Whether any correspondence solved

  // A cage no correspondence can solve reports the unset sentinel instead of
  // inheriting the previous cage's outputs through the in-out references
  quat.clear();
  rmsd = -1.0;

  // ----------------
  // Save the order of the DDC in a vector
  ddcOrder = pntToPnt::relOrderDDC(cageIndex, rings, cageList);
  if (ddcOrder.empty()) {
    return 0;
  }
  // ----------------
  // As in shapeMatchHC: the topology-fixed correspondence makes the IRA
  // joint search redundant for cages; Horn over the cyclic orbit scores
  // strictly better in the matcher's convention on every measured cage
  // Six cyclic alignments exhaust the correspondence orbit modulo the
  // reference's proper rotations; matching the re-derived reversed
  // traversal as well changed no RMSD beyond 5e-7 on 1950 cages
  for (int i = 0; i < ringSize; i++) {
    targetPointSet = pntToPnt::changeDiaCageOrder(yCloud, ddcOrder, i);
    // A correspondence Horn cannot solve carries a negative RMSD, which
    // would win every subsequent comparison; drop it from the search
    if (absor::hornAbsOrientation(refPoints, targetPointSet, currentQuat,
                                  currentRmsd, rmsdList, currentScale) != 0) {
      continue;
    }
    if (!matched || currentRmsd < rmsd) {
      quat = currentQuat;
      rmsd = currentRmsd;
      matched = true;
    } // Update if this is a better match
  }   // Cyclic alignments
  // ----------------
  return 0;
}

/**
 * @details Build a reference Hexagonal cage, reading it in from a templates
 * directory
 */
Eigen::MatrixXd tum3::buildRefHC(const std::string &fileName) {
  //
  Eigen::MatrixXd refPnts(12, 3); // Reference point set (Eigen matrix)
  // Get the reference HC point set
 // molSys::PointCloud<molSys::Point<double>, double>
  //    setCloud; // PointCloud for holding the reference point values
  // Variables for rings
  std::vector<std::vector<int>> nList; // Neighbour list
  std::vector<std::vector<int>> rings; // Rings
  std::vector<ring::strucType>
      ringType;            // This vector will have a value for each ring inside
  std::vector<int> listHC; // Contains atom indices of atoms making up HCs
  // Make a list of all the DDCs and HCs
  std::vector<cage::Cage> cageList;
  //
  // read in the XYZ file into the pointCloud setCloud
  //
  auto setCloud = sinp::readXYZ(fileName);
  // box lengths
  for (int i = 0; i < 3; i++) {
    setCloud.box[static_cast<std::size_t>(i)] = 50;
  } // end of setting box lengths
  //

  nList = nneigh::neighListO(3.5, setCloud, 1);
  // Neighbour list by index
  nList = nneigh::neighbourListByIndex(setCloud, nList);
  // Find the vector of vector of rings
  rings = primitive::ringNetwork(nList, 6);
  // init the ringType vector
  ringType.resize(rings.size());
  // Find the HCs
  listHC = ring::findHC(rings, ringType, nList, cageList);
  std::vector<int> matchedBasal1,
      matchedBasal2; // Re-ordered basal rings 1 and 2
  // Reordered basal rings
  // Getting the target Eigen vectors
  // Get the re-ordered matched basal rings, ordered with respect to each
  // other
  if (cageList.empty() ||
      pntToPnt::relOrderHC(setCloud, rings[static_cast<std::size_t>(cageList[0].rings[0])],
                           rings[static_cast<std::size_t>(cageList[0].rings[1])], nList,
                           matchedBasal1, matchedBasal2) != 0) {
    throw std::runtime_error("no hexagonal cage in " + fileName);
  }
  // Get the reference point set
  refPnts =
      pntToPnt::changeHexCageOrder(setCloud, matchedBasal1, matchedBasal2, 0);
  //
  return refPnts;
}

/**
 * @details Build a reference Double-Diamond cage, reading it in from a
 * templates directory
 */
Eigen::MatrixXd tum3::buildRefDDC(const std::string &fileName) {
  //
  Eigen::MatrixXd refPnts(14, 3); // Reference point set (Eigen matrix)
  // Get the reference HC point set
  molSys::PointCloud<molSys::Point<double>, double>
      setCloud; // PointCloud for holding the reference point values
  // Variables for rings
  std::vector<std::vector<int>> nList; // Neighbour list
  std::vector<std::vector<int>> rings; // Rings
  std::vector<ring::strucType>
      ringType; // This vector will have a value for each ring inside
  std::vector<int> listDDC,
      listHC; // Contains atom indices of atoms making up DDCs and HCs
  std::vector<int> ddcOrder; // Atom indices of particles in the DDC
  // Make a list of all the DDCs and HCs
  std::vector<cage::Cage> cageList;
  int iring, jring;
  //
  // read in the XYZ file into the pointCloud setCloud
  //
  setCloud = sinp::readXYZ(fileName);

  // box lengths
  for (int i = 0; i < 3; i++) {
    setCloud.box[static_cast<std::size_t>(i)] = 50;
  } // end of setting box lengths
  //

  nList = nneigh::neighListO(3.5, setCloud, 1);
  // Neighbour list by index
  nList = nneigh::neighbourListByIndex(setCloud, nList);
  // Find the vector of vector of rings
  rings = primitive::ringNetwork(nList, 6);
  // init the ringType vector
  ringType.resize(rings.size());
  // Find the DDCs
  listDDC = ring::findDDC(rings, ringType, listHC, cageList);
  // Save the order of the DDC in a vector
  ddcOrder = pntToPnt::relOrderDDC(0, rings, cageList);
  if (ddcOrder.empty()) {
    throw std::runtime_error("no double-diamond cage in " + fileName);
  }
  // Get the reference point set
  refPnts = pntToPnt::changeDiaCageOrder(setCloud, ddcOrder, 0);
  //
  return refPnts;
}

/**
 * @details Update the calculated RMSD per ring using the RMSD values of each
 * cage, and also update the values in the noOfCommonRings vector, which will be
 * used for averaging the RMSD per atom depending on the number of cages that
 * share that particular ring.
 */
int tum3::updateRMSDatom(const std::vector<std::vector<int>> &rings,
                         cage::Cage cageUnit, double rmsd,
                         std::vector<double> &rmsdPerAtom,
                         std::vector<int> &noOfCommonAtoms,
                         const std::vector<cage::iceType> &atomTypes) {
  // A failed Horn match leaves rmsd at the unset sentinel (-1). Adding that
  // into a later success makes the per-atom average schedule-dependent.
  if (rmsd < 0.0) {
    return 0;
  }
  int nRings = static_cast<int>(cageUnit.rings.size()); // Number of rings in the current cage
  int iring; // Index according to the rings vector of vector, for the current
             // ring inside the cage
  int iatom; // Current atom index
  int ringSize = static_cast<int>(rings[0].size()); // Number of nodes in each ring (6)

  // Loop through the rings in each cage
  for (int i = 0; i < nRings; i++) {
    iring = cageUnit.rings[static_cast<std::size_t>(i)]; // Current ring

    // Loop through all the atoms in the ring
    for (int j = 0; j < ringSize; j++) {
      iatom = rings[static_cast<std::size_t>(iring)][static_cast<std::size_t>(j)]; // Current atom index

      // Skip for PNC atoms
      if (atomTypes[static_cast<std::size_t>(iatom)] == cage::iceType::pnc || atomTypes[static_cast<std::size_t>(iatom)] == cage::iceType::mixed2) {
        continue;
      } // Do not update if the atom is a PNC
      //
      // UPDATE
      if (rmsdPerAtom[static_cast<std::size_t>(iatom)] == -1) {
        rmsdPerAtom[static_cast<std::size_t>(iatom)] = rmsd;
        noOfCommonAtoms[static_cast<std::size_t>(iatom)] = 1;
      } else {
        rmsdPerAtom[static_cast<std::size_t>(iatom)] += rmsd;
        noOfCommonAtoms[static_cast<std::size_t>(iatom)] += 1;
      }
    } // end of looping through all the atoms in the ring

  } // end of looping through the rings in the cage

  return 0;
}

/**
 *  @details Average the RMSD per atom, by the number of common elements
 */
int tum3::averageRMSDatom(std::vector<double> &rmsdPerAtom,
                          std::vector<int> &noOfCommonAtoms) {
  //
  int nop = static_cast<int>(rmsdPerAtom.size()); // Number of particles

  for (int iatom = 0; iatom < nop; iatom++) {
    //
    if (noOfCommonAtoms[static_cast<std::size_t>(iatom)] == 0) {
      rmsdPerAtom[static_cast<std::size_t>(iatom)] = -1; // Dummy atom
    } else {
      rmsdPerAtom[static_cast<std::size_t>(iatom)] /= noOfCommonAtoms[static_cast<std::size_t>(iatom)];
    }
  } // end of averaging

  return 0;
} // end of function

// -----------------------------------------------------------------
//
// TOPOLOGICAL NETWORK ALGORITHMS
//
// -----------------------------------------------------------------
/**
 * @details Finds out if rings constitute double-diamond cages or hexagonal
 * cages. Requires a neighbour list (by index) and a vector of vectors of
 * primitive rings which should also be by index. This is only for rings of size
 * 6! Internally, this function calls the following functions:
 *  - ring::getSingleRingSize (Saves rings of a single ring size into a new
 * vector of vectors, which is subsequently used for finding DDCs, HCs etc).
 *  - ring::findDDC (Finds the DDCs).
 *  - ring::findHC (Finds the HCs).
 *  - ring::findMixedRings (Finds the mixed rings, which are shared by DDCs and
 * HCs both).
 *  - ring::getStrucNumbers (Gets the number of structures (DDCs, HCs, mixed
 * rings, basal rings, prismatic rings, to be used for write-outs).
 *  - sout::writeTopoBulkData (Writes out the numbers and data obtained for the
 *   current frame).
 *  - ring::getAtomTypesTopoBulk (Gets the atom type for every atom, to be used
 * for printing out the ice types found).
 *  - sout::writeLAMMPSdataTopoBulk (Writes out the atoms, with the classified
 *   types, into a LAMMPS data file, which can be visualized in OVITO).
 *  @param[in] path The file path of the output directory to which output files
 *   will be written.
 *  @param[in] rings Vector of vectors containing the primitive rings. This
 *   should contain rings of only size 6.
 *  @param[in] nList Row-ordered neighbour list, by index.
 *  @param[in] yCloud The input PointCloud, with respect to which the indices in
 *   the rings and nList vector of vectors have been saved.
 *  @param[in] firstFrame First frame to be analyzed
 *  @param[in] onlyTetrahedral Flag for only finding DDCs and HCs (true) or also
 *   finding PNCs (false)
 */
std::vector<cage::Cage> tum3::topoBulkCriteria(
    std::string path, const std::vector<std::vector<int>> &rings,
    const std::vector<std::vector<int>> &nList,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int firstFrame,
    int &numHC, int &numDDC, std::vector<ring::strucType> &ringType) {
  //
  // Ring IDs of each type will be saved in these vectors
  std::vector<int> listDDC; // Vector for ring indices of DDC
  std::vector<int> listHC;  // Vector for ring indices of HC
  std::vector<int>
      listMixed; // Vector for ring indices of rings that are both DDC and HC
                 // ringList, of type enum strucType in gen.hpp
  // Make a list of all the DDCs and HCs
  std::vector<cage::Cage> cageList;
  // Number of types
  int mixedRings, prismaticRings, basalRings;

  // ----------------------------------------------
  // Init
  //
  numHC = 0;  // Number of hexagonal cages
  numDDC = 0; // Init the number of DDCs
  // Quit the function for zero rings
  if (rings.empty()) {
    return cageList;
  } // skip for no rings of ringSize
  //
  // Init the ringType vector
  ringType.resize(rings.size()); // Has a value for each ring. init to zero.
  // ----------------------------------------------
  // Get the cages

  const auto ringIndex = ring::buildRingSearchIndex(rings, yCloud);
  // Find HC rings, saving the ring IDs (starting from 0) to listHC
  listHC = ring::findHC(rings, ringType, nList, cageList, ringIndex);

  // Find DDC rings, saving the IDs to listDDC
  listDDC = ring::findDDC(rings, ringType, listHC, cageList, ringIndex);

  // Find rings which are both DDCs and HCs (mixed)
  // A dummy value of -10 in the listDDC and listHC vectors for mixed rings
  listMixed = ring::findMixedRings(rings, ringType, listDDC, listHC);

  // Get the number of structures (DDCs, HCs, mixed rings, basal rings,
  // prismatic rings)
  ring::getStrucNumbers(ringType, cageList, numHC, numDDC, mixedRings,
                        prismaticRings, basalRings);

  // Write out to a file
  sout::writeTopoBulkData(path, yCloud.currentFrame, numHC, numDDC,
                          mixedRings, basalRings, prismaticRings, firstFrame);

  return cageList;
}

// -----------------------------------------------------------------
//
// CLUSTERING ALGORITHMS
//
// -----------------------------------------------------------------
/**
 * @details  Groups cages into clusters and prints out each cluster into an XYZ
 * file
 */
int tum3::clusterCages(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, std::string path,
    const std::vector<std::vector<int>> &rings, const std::vector<cage::Cage> &cageList,
    int numHC, int numDDC) {
  //
  std::vector<int> linkedList; // Linked list for the clustered cages
  int nCages = numHC + numDDC; // Number of cages in total
  int j, temp;                 // Variables used inside the loops
  bool isNeighbour; // true if cages are adjacent to each other, false otherwise
  std::vector<bool>
      visited; // To make sure you don't go through the same cages again.
  int singleDDCs, singleHCs; // Number of single DDCs and HCs
  // Units are in Angstrom^3
  double volDDC = 72.7;          // The calculated alpha volume of a single DDC
  double volHC = 40.63;          // The calculated alpha volume of a single HC
  int nextElement;               // value in list
  int index;                     // starting index value
  int currentIndex;              // Current cage index
  int iClusterNumber;            // Number in the current cluster
  std::vector<int> nClusters;    // Number of cages in each cluster
  std::vector<int> clusterCages; // Indices of each cage in the cluster
  std::vector<int> atoms; // Vector containing the atom indices of all the
                          // atoms in the cages
  cage::cageType type;    // Type of the cages in the cluster
  // -----------------------------------------------------------
  // INITIALIZATION
  linkedList.resize(static_cast<std::size_t>(nCages)); // init to dummy value
  // Initial values of the list.
  for (int icage = 0; icage < nCages; icage++) {
    // Assign the index as the ID
    linkedList[static_cast<std::size_t>(icage)] = icage; // Index
  }                            // init of cluster IDs
  // -----------------------------------------------------------
  // GETTING THE LINKED LIST
  //
  // HCs first
  for (int i = 0; i < nCages - 1; i++) {
    // If iatom is already in a cluster, skip it
    if (linkedList[static_cast<std::size_t>(i)] != i) {
      continue;
    } // Already part of a cluster
    //
    j = i; // Init of j
    // Execute the next part of the loop while j is not equal to i
    do {
      //
      // Go through the rest of the atoms (KLOOP)
      for (int k = i + 1; k < nCages; k++) {
        // Skip if already part of a cluster
        if (linkedList[static_cast<std::size_t>(k)] != k) {
          continue;
        } // Already part of a cluster
        //
        // k and j must be of the same type
        if (cageList[static_cast<std::size_t>(k)].type != cageList[static_cast<std::size_t>(j)].type) {
          continue;
        } // skip if k and j are not of the same type
        // Check to see if k is a nearest neighbour of j
        isNeighbour =
            ring::hasCommonElements(cageList[static_cast<std::size_t>(k)].rings, cageList[static_cast<std::size_t>(j)].rings);
        if (isNeighbour) {
          // Swap!
          temp = linkedList[static_cast<std::size_t>(j)];
          linkedList[static_cast<std::size_t>(j)] = linkedList[static_cast<std::size_t>(k)];
          linkedList[static_cast<std::size_t>(k)] = temp;
        } // j and k are neighbouring cages
      }   // end of loop through k (KLOOP)
      //
      j = linkedList[static_cast<std::size_t>(j)];
    } while (j != i); // end of control for j!=i
  } // end of getting the linked list (looping through every i)
  // -----------------------------------------------------------
  // WRITE-OUTS
  //
  // init
  visited.resize(static_cast<std::size_t>(nCages));
  singleDDCs = 0;
  singleHCs = 0;

  for (int i = 0; i < nCages; i++) {
    //
    if (visited[static_cast<std::size_t>(i)]) {
      continue;
    } // Already counted
    // Now that the cage has been visited, set it to true
    visited[static_cast<std::size_t>(i)] = true; // Visited
    // If only one cage is in the cluster
    if (linkedList[static_cast<std::size_t>(i)] == i) {
      // Add to the number of single DDCs
      if (cageList[static_cast<std::size_t>(i)].type == cage::cageType::DoubleDiaC) {
        singleDDCs++;
      } // add to the single DDCs
      else {
        singleHCs++;
      } // single HCs
      continue;
    } // cluster has only one cage
    //
    // init
    clusterCages.resize(0);
    //
    type = cageList[static_cast<std::size_t>(i)].type;
    currentIndex = i;
    nextElement = linkedList[static_cast<std::size_t>(currentIndex)];
    index = i;
    iClusterNumber = 1;        // at least one value
    clusterCages.push_back(i); // Add the first cage
    // Get the other cages in the cluster
    while (nextElement != index) {
      iClusterNumber++;
      currentIndex = nextElement;
      visited[static_cast<std::size_t>(currentIndex)] = true;
      clusterCages.push_back(currentIndex); // Add the first cage
      nextElement = linkedList[static_cast<std::size_t>(currentIndex)];
    } // get number
    // Update the number of molecules in the cluster
    nClusters.push_back(iClusterNumber);
    // --------------
    // PRINT OUT
    atoms = tum3::atomsFromCages(rings, cageList, clusterCages);
    int clusterID = static_cast<int>(nClusters.size());
    // Write out the cluster
    sout::writeXYZcluster(path, yCloud, atoms, clusterID, type);
    // Print out the cages into an XYZ file
    // --------------
  } // end of loop through
  // -----------------------------------------------------------
  // Write out the stuff for single cages
  // ----------------
  seams::ResultFile outputFile;
  // Make the output directory if it doesn't exist
  seams::makeResultDirectory(path);
  std::string outputDirName = path + "bulkTopo";
  seams::makeResultDirectory(outputDirName);
  outputDirName = path + "bulkTopo/clusterXYZ/";
  seams::makeResultDirectory(outputDirName);
  outputDirName = path + "bulkTopo/clusterXYZ/frame-" +
                  std::to_string(yCloud.currentFrame);
  seams::makeResultDirectory(outputDirName);
  // ----------------
  // Write output to file inside the output directory
  outputFile.open(path + "bulkTopo/clusterXYZ/frame-" +
                  std::to_string(yCloud.currentFrame) + "/info.dat");
  outputFile << "# volDDC volHC in Angstrom^3\n";
  outputFile << singleDDCs * volDDC << " " << singleHCs * volHC << "\n";
  outputFile << "There are " << singleDDCs << " single DDCs\n";
  outputFile << "There are " << singleHCs << " single HCs\n";
  outputFile.close(); // Close the file
  // -----------------------------------------------------------
  return 0;
} // end of the function

/********************************************/ /**
 *  Returns a vector containing the atom indices
 of all the atoms in a cluster of cages, according to the input cageList vector
 of Cages
 ***********************************************/
std::vector<int> tum3::atomsFromCages(const std::vector<std::vector<int>> &rings,
                                      const std::vector<cage::Cage> &cageList,
                                      const std::vector<int> &clusterCages) {
  //
  std::vector<int> atoms; // Contains the atom indices (not IDs) of atoms
  int ringSize = static_cast<int>(rings[0].size()); // Number of nodes in each ring
  int iring;                      // Index of ring in rings vector of vectors
  int icage;                      // Index of the current cage in cageList
  int iatom;                      // Atom index
  //
  for (int i = 0; i < clusterCages.size(); i++) {
    //
    icage = clusterCages[static_cast<std::size_t>(i)];
    // Loop through every ring in the cage
    for (int j = 0; j < cageList[static_cast<std::size_t>(icage)].rings.size(); j++) {
      iring = cageList[static_cast<std::size_t>(icage)].rings[static_cast<std::size_t>(j)]; // Current ring index
      // Loop through every atom in iring
      for (int k = 0; k < ringSize; k++) {
        iatom = rings[static_cast<std::size_t>(iring)][static_cast<std::size_t>(k)];
        atoms.push_back(iatom); // Add the atom
      }                         // Loop through every atom in iring
    }                           // loop through every ring in the current cage
  }                             // end of loop through all cages

  // Remove the duplicates in the atoms vector
  // Duplicate IDs must be removed
  //
  sort(atoms.begin(), atoms.end());
  auto ip = std::unique(atoms.begin(), atoms.end());
  // Resize peripheral rings to remove undefined terms
  atoms.resize(static_cast<std::size_t>(std::distance(atoms.begin(), ip)));
  //
  // Return the vector of atoms
  return atoms;
}
