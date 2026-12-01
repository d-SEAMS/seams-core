#include <topo_two_dim.hpp>
#include <franzblau.hpp>
#include <stdexcept>

// -----------------------------------------------------------------------------------------------------
// MONOLAYER ALGORITHMS
// -----------------------------------------------------------------------------------------------------

ring::PolygonRingReport ring::polygonRingReport(
    const std::string &path, const std::vector<std::vector<int>> &rings,
    const std::vector<std::vector<int>> &nList,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int maxDepth,
    double sheetArea, int firstFrame) {
  constexpr int firstSize = primitive::minimumRingSize;
  if (maxDepth < firstSize || !std::isfinite(sheetArea) || sheetArea <= 0.0) {
    throw std::invalid_argument("monolayer needs a positive sheet area and a ring depth of at least three");
  }
  PolygonRingReport report;
  //
  std::vector<std::vector<int>>
      ringsOneType;           // Vector of vectors of rings of a single size
  int nRings;                 // Number of rings of the current type
  auto &nRingList = report.counts;
  auto &coverageAreaXY = report.coverageXY;
  std::vector<double> coverageAreaXZ; // Coverage area percent on the XZ plane
                                      // for a particular n and frame
  std::vector<double> coverageAreaYZ; // Coverage area percent on the YZ plane
                                      // for a particular n and frame
  std::vector<double> singleAreas; // Coverage area on the XY, XZ and YZ planes
                                   // for a single ring
  std::vector<int>
      atomTypes; // contains int values for each prism type considered
  // -------------------------------------------------------------------------------
  // Init
  const auto sizes = static_cast<std::size_t>(maxDepth - firstSize + 1);
  nRingList.resize(sizes);
  coverageAreaXY.resize(sizes);
  coverageAreaXZ.resize(sizes);
  coverageAreaYZ.resize(sizes);
  // The atomTypes vector is the same size as the pointCloud atoms
  atomTypes.resize(static_cast<std::size_t>(yCloud.nop), 1); // The dummy or unclassified value is 1
  // -------------------------------------------------------------------------------
  // Run this loop for rings of sizes upto maxDepth
  // The smallest possible ring is of size 3
  for (int ringSize = firstSize; ringSize <= maxDepth; ringSize++) {
    // Clear ringsOneType
    ring::clearRingList(ringsOneType);
    // Get rings of the current ring size
    ringsOneType = ring::getSingleRingSize(rings, ringSize);
    //
    // Continue if there are zero rings of ringSize
    if (ringsOneType.empty()) {
      nRingList[static_cast<std::size_t>(ringSize - firstSize)] = 0; // Update the number of prisms
      // Update the coverage area%
      coverageAreaXY[static_cast<std::size_t>(ringSize - firstSize)] = 0.0;
      coverageAreaXZ[static_cast<std::size_t>(ringSize - firstSize)] = 0.0;
      coverageAreaYZ[static_cast<std::size_t>(ringSize - firstSize)] = 0.0;
      continue;
    } // skip if there are no rings
    //
    // -------------
    // Number of rings with n nodes
    nRings = static_cast<int>(ringsOneType.size());
    // -------------
    // Now that you have rings of a certain size:
    nRingList[static_cast<std::size_t>(ringSize - firstSize)] = nRings; // Update the number of n-membered rings
    // Update the coverage area% for the n-membered ring phase.
    singleAreas = topoparam::calcCoverageArea(yCloud, ringsOneType, sheetArea);
    // XY plane
    coverageAreaXY[static_cast<std::size_t>(ringSize - firstSize)] = singleAreas[0];
    // XZ plane
    coverageAreaXZ[static_cast<std::size_t>(ringSize - firstSize)] = singleAreas[1];
    // YZ plane
    coverageAreaYZ[static_cast<std::size_t>(ringSize - firstSize)] = singleAreas[2];
    // -------------
  } // end of loop through every possible ringSize

  // Get the atom types for all the ring types
  ring::assignPolygonType(rings, atomTypes, nRingList);

  // Write out the ring information
  sout::writeRingNum(path, yCloud.currentFrame, nRingList, coverageAreaXY,
                     coverageAreaXZ, coverageAreaYZ, maxDepth, firstFrame);
  // Write out the lammps data file for the particular frame
  sout::writeLAMMPSdataAllRings(yCloud, nList, atomTypes, maxDepth, path);

  return report;
}

int ring::polygonRingAnalysis(
    std::string path, std::vector<std::vector<int>> rings,
    std::vector<std::vector<int>> nList,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int maxDepth,
    double sheetArea, int firstFrame) {
  (void)polygonRingReport(path, rings, nList, yCloud, maxDepth, sheetArea, firstFrame);
  return 0;
}
