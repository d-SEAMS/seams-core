// Internal
#include <absOrientation.hpp>
#include <bulkTUM.hpp>
#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <ozaki.hpp>
#include <pntCorrespondence.hpp>
#include <ring.hpp>
#include <topo_bulk.hpp>

// Standard
#include <cmath>
#include <iostream>
#include <limits>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <rang.hpp>

TEST_CASE("Scale and RMSD remain representable when squared lengths do not", "[absor]") {
  Eigen::VectorXd quat(4);
  quat << 1.0, 0.0, 0.0, 0.0;
  for (int e : {-700, 700}) {
    CAPTURE(e);
    const double a = std::ldexp(1.0, e);
    Eigen::MatrixXd points(2, 3);
    points << a, 0.0, 0.0, -a, 0.0, 0.0;
    REQUIRE(absor::calcScaleFactor(2.0 * points, points, 2) == 2.0);
    std::vector<double> residuals;
    const double rmsd = absor::getRMSD(2.0 * points, points, quat, residuals, 2, 1.0);
    REQUIRE_THAT(rmsd / a, Catch::Matchers::WithinAbs(1.0, 4e-16));
    REQUIRE(residuals.size() == 2);
    REQUIRE(residuals[0] == a);
    REQUIRE(residuals[1] == a);
  }
}

TEST_CASE("The similarity fit keeps a translated tetrahedron at extreme scales", "[absor]") {
  Eigen::MatrixXd p(5, 3);
  p << 0, 0, 0, 1, 0, 0, 0, 3, 0, 0, 0, 2, -2, 1, 2;
  Eigen::MatrixXd q(p.rows(), 3);
  q.col(0) = p.col(2);
  q.col(1) = p.col(0);
  q.col(2) = p.col(1);
  q.rowwise() += Eigen::RowVector3d(0x1p42, -0x1p41, 0x1p40);
  for (const double unit : {1.0, 0x1p600, 0x1p-600}) {
    CAPTURE(unit);
    std::vector<double> quat, errors;
    double rmsd = -1.0, scale = -1.0;
    REQUIRE(absor::hornAbsOrientation((2 * unit) * p, unit * q, quat, rmsd, errors, scale) == 0);
    REQUIRE_THAT(scale, Catch::Matchers::WithinAbs(2.0, 2e-15));
    REQUIRE(rmsd >= 0.0);
    REQUIRE(rmsd / unit < 8e-15);
    REQUIRE(errors.size() == 5);
    for (const double error : errors) {
      REQUIRE(error / unit < 2e-14);
    }
  }
}

TEST_CASE("The similarity rotation maps the mobile frame to the reference", "[absor]") {
  for (int count : {32, 33, 101}) {
    CAPTURE(count);
    Eigen::MatrixXd fixed(count, 3), mobile(count, 3);
    for (int i = 0; i < count; ++i) {
      fixed.row(i) << i % 7, (i * i) % 11, (3 * i) % 13;
    }
    mobile.col(0) = fixed.col(1);
    mobile.col(1) = -fixed.col(0);
    mobile.col(2) = fixed.col(2);
    mobile.rowwise() += Eigen::RowVector3d(0x1p42, -0x1p41, 0x1p40);
    std::vector<double> quat, errors;
    double rmsd, scale;
    REQUIRE(absor::hornAbsOrientation(fixed, mobile, quat, rmsd, errors, scale) == 0);
    const auto turn = absor::quat2RotMatrix(Eigen::Map<const Eigen::Vector4d>(quat.data()));
    REQUIRE_THAT(turn(0, 1), Catch::Matchers::WithinAbs(-1.0, 2e-15));
    REQUIRE_THAT(turn(1, 0), Catch::Matchers::WithinAbs(1.0, 2e-15));
    REQUIRE_THAT(scale, Catch::Matchers::WithinAbs(1.0, 2e-15));
    REQUIRE(rmsd >= 0.0);
    REQUIRE(rmsd < 2e-14);
    REQUIRE(errors.size() == static_cast<std::size_t>(count));

    mobile(count / 2, 1) = std::numeric_limits<double>::quiet_NaN();
    REQUIRE(absor::hornAbsOrientation(fixed, mobile, quat, rmsd, errors, scale) != 0);
    REQUIRE(rmsd < 0.0);
    REQUIRE(scale == 1.0);
    REQUIRE(quat[0] == 1.0);
    REQUIRE(errors.front() < 0.0);
  }
}

TEST_CASE("Compensated centroids and column products retain the small term", "[absor]") {
  using namespace seams::product;
  const auto originalSum = reduction();
  const auto originalProduct = mode();
  Eigen::MatrixXd points = Eigen::MatrixXd::Zero(67, 3);
  points(0, 0) = 1e18;
  points(1, 0) = 67.0;
  points(2, 0) = -1e18;
  points(65, 1) = 3.0;
  const Eigen::MatrixXd target = Eigen::MatrixXd::Ones(67, 3);
  setReduction(Reduction::Neumaier);
  setMode(Mode::Dot2);
  const auto centered = absor::centerWRTcentroid(points);
  const auto products = absor::calcMatrixS(points, target, 67, 3);
  setReduction(originalSum);
  setMode(originalProduct);
  REQUIRE(centered(66, 0) == -1.0);
  REQUIRE(products(2, 0) == 67.0);
  REQUIRE(products(0, 1) == 3.0);
  REQUIRE(products(1, 2) == 0.0);
}

// Regression test for quat2RotMatrix: 90-degree rotation around z-axis
TEST_CASE("quat2RotMatrix produces correct rotation for 90deg around z",
          "[absor]") {
  // Quaternion for 90-degree rotation around z-axis:
  // q = (cos(45deg), 0, 0, sin(45deg)) = (sqrt(2)/2, 0, 0, sqrt(2)/2)
  Eigen::VectorXd q(4);
  q << std::sqrt(2.0) / 2.0, 0.0, 0.0, std::sqrt(2.0) / 2.0;

  Eigen::MatrixXd R = absor::quat2RotMatrix(q);

  // Expected rotation matrix for 90deg around z:
  // [ 0  -1   0 ]
  // [ 1   0   0 ]
  // [ 0   0   1 ]
  REQUIRE_THAT(R(0, 0), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(0, 1), Catch::Matchers::WithinAbs(-1.0, 1e-12));
  REQUIRE_THAT(R(0, 2), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(1, 0), Catch::Matchers::WithinAbs(1.0, 1e-12));
  REQUIRE_THAT(R(1, 1), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(1, 2), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(2, 0), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(2, 1), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(2, 2), Catch::Matchers::WithinAbs(1.0, 1e-12));

  // Check determinant is 1 (proper rotation)
  double det = R.determinant();
  REQUIRE_THAT(det, Catch::Matchers::WithinAbs(1.0, 1e-12));

  // Check orthogonality: R * R^T = I
  Eigen::MatrixXd RRt = R * R.transpose();
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      double expected = (i == j) ? 1.0 : 0.0;
      REQUIRE_THAT(RRt(i, j), Catch::Matchers::WithinAbs(expected, 1e-12));
    }
  }
}

// Regression test: identity quaternion should give identity matrix
TEST_CASE("quat2RotMatrix identity quaternion gives identity matrix",
          "[absor]") {
  Eigen::VectorXd q(4);
  q << 1.0, 0.0, 0.0, 0.0;

  Eigen::MatrixXd R = absor::quat2RotMatrix(q);

  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      double expected = (i == j) ? 1.0 : 0.0;
      REQUIRE_THAT(R(i, j), Catch::Matchers::WithinAbs(expected, 1e-12));
    }
  }
}

// Regression test: 180-degree rotation around x-axis
TEST_CASE("quat2RotMatrix 180deg around x-axis", "[absor]") {
  // q = (0, 1, 0, 0)
  Eigen::VectorXd q(4);
  q << 0.0, 1.0, 0.0, 0.0;

  Eigen::MatrixXd R = absor::quat2RotMatrix(q);

  // Expected: diag(1, -1, -1)
  REQUIRE_THAT(R(0, 0), Catch::Matchers::WithinAbs(1.0, 1e-12));
  REQUIRE_THAT(R(1, 1), Catch::Matchers::WithinAbs(-1.0, 1e-12));
  REQUIRE_THAT(R(2, 2), Catch::Matchers::WithinAbs(-1.0, 1e-12));
  REQUIRE_THAT(R(0, 1), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(0, 2), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(1, 0), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(1, 2), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(2, 0), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(R(2, 1), Catch::Matchers::WithinAbs(0.0, 1e-12));
}

SCENARIO("Test the shape-matching of a perfect HC rotated by 30 degrees",
         "[match]") {
  GIVEN("A rotated HC (candidate structure)") {
    // --------------------------
    // GETTING THE REFERENCE/TEMPLATE POINT SET
    int nop = 12;  // Number of particles in an HC
    int dim = 3;   // Number of dimensions
    //
    std::string filePathXYZ = "../templates/hc.xyz";
    // Variables for rings
    std::vector<std::vector<int>> nList;  // Neighbour list
    std::vector<std::vector<int>> rings;  // Rings
    std::vector<ring::strucType>
        ringType;  // This vector will have a value for each ring inside
    std::vector<int> listHC;  // Contains atom indices of atoms making up HCs
    // Make a list of all the DDCs and HCs
    std::vector<cage::Cage> cageList;
    Eigen::MatrixXd refPnts(12, 3);  // Reference point set (Eigen matrix)
    int iring, jring;
    // -------------------------------------
    //
    // REFERENCE POINT SET
    refPnts = tum3::buildRefHC(filePathXYZ);
    //
    // -------------------------------------
    // GETTING THE ROTATED POINT SET
    molSys::PointCloud<molSys::Point<double>, double>
        targetCloud;  // pointCloud
    molSys::Point<double> iPoint;
    Eigen::MatrixXd targetPointSet(nop, dim);
    // Fill the pointCloud
    //
    iPoint.type = 1;  // Same for all the points here
    // Element {0}
    iPoint.atomID = 0;         // iatom
    iPoint.x = 19.8443861192;  // x
    iPoint.y = 3.6525394722;   // y
    iPoint.z = 15.0939999;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {1}
    iPoint.atomID = 1;         // iatom
    iPoint.x = 15.9491946129;  // x
    iPoint.y = 5.9012086664;   // y
    iPoint.z = 15.0939999;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {2}
    iPoint.atomID = 2;         // iatom
    iPoint.x = 15.9490040262;  // x
    iPoint.y = 1.4035395722;   // y
    iPoint.z = 15.0939999;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {3}
    iPoint.atomID = 3;         // iatom
    iPoint.x = 18.5458860692;  // x
    iPoint.y = 5.9016075325;   // y
    iPoint.z = 14.1949997;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {4}
    iPoint.atomID = 4;         // iatom
    iPoint.x = 18.5456945129;  // x
    iPoint.y = 1.4039389177;   // y
    iPoint.z = 14.1949997;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {5}
    iPoint.atomID = 5;         // iatom
    iPoint.x = 14.6505039762;  // x
    iPoint.y = 3.6526076325;   // y
    iPoint.z = 14.1949997;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {6}
    iPoint.atomID = 6;         // iatom
    iPoint.x = 18.5458860692;  // x
    iPoint.y = 5.9016075325;   // y
    iPoint.z = 11.4329996;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {7}
    iPoint.atomID = 7;         // iatom
    iPoint.x = 18.5456945129;  // x
    iPoint.y = 1.4039389177;   // y
    iPoint.z = 11.4329996;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {8}
    iPoint.atomID = 8;         // iatom
    iPoint.x = 14.6505039762;  // x
    iPoint.y = 3.6526076325;   // y
    iPoint.z = 11.4329996;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {9}
    iPoint.atomID = 9;         // iatom
    iPoint.x = 19.8443861192;  // x
    iPoint.y = 3.6525394722;   // y
    iPoint.z = 10.5340004;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {10}
    iPoint.atomID = 10;        // iatom
    iPoint.x = 15.9491946129;  // x
    iPoint.y = 5.9012086664;   // y
    iPoint.z = 10.5340004;     // z
    targetCloud.pts.push_back(iPoint);
    // Element {11}
    iPoint.atomID = 11;        // iatom
    iPoint.x = 15.9490040262;  // x
    iPoint.y = 1.4035395722;   // y
    iPoint.z = 10.5340004;     // z
    targetCloud.pts.push_back(iPoint);
    // Update nop
    targetCloud.nop = static_cast<int>(targetCloud.pts.size());
    // box lengths
    targetCloud.box.push_back(50);  // x box length
    targetCloud.box.push_back(50);  // y box length
    targetCloud.box.push_back(50);  // z box length
    // Update the unordered map
    for (int iatom = 0; iatom < targetCloud.nop; iatom++) {
      targetCloud.idIndexMap[iatom] = iatom;
    }  // end of filling the map
    //
    //
    // --------------------------
    // GETTING THE TARGET POINT SET
    // Calculate a neighbour list
    nList = nneigh::neighListO(3.5, targetCloud, 1);
    // Neighbour list by index
    nList = nneigh::neighbourListByIndex(targetCloud, nList);
    // Find the vector of vector of rings
    rings = primitive::ringNetwork(nList, 6);
    // init the ringType vector
    ringType.resize(rings.size());
    // Find the HCs
    listHC = ring::findHC(rings, ringType, nList, cageList);
    // Get the basal rings from cageList
    iring = cageList[0].rings[0];
    jring = cageList[0].rings[1];
    //
    std::vector<int> matchedBasal1,
        matchedBasal2;  // Re-ordered basal rings 1 and 2
    // Reordered basal rings
    // Getting the target Eigen vectors
    // Get the re-ordered matched basal rings, ordered with respect to each
    // other

    REQUIRE(pntToPnt::relOrderHC(targetCloud, rings[static_cast<std::size_t>(iring)],
                                 rings[static_cast<std::size_t>(jring)], nList,
                                 matchedBasal1, matchedBasal2) == 0);
    //
    // --------------------------
    // Now get the absolute orientation of the left (candidate/target) system
    // with respect to the right (template/reference) system test
    //
    std::vector<double> quaternionRot;         // quaternion rotation
    double rmsd1, rmsd2;                       // least RMSD
    std::vector<double> rmsdList1, rmsdList2;  // List of RMSD per atom
    double scale;                              // Scale factor
    //
    //
    // Variables for looping through possible permutations
    //
    std::vector<double> currentQuat;      // quaternion rotation
    double currentRmsd;                   // least RMSD
    std::vector<double> currentRmsdList;  // List of RMSD per atom
    double currentScale;
    // absolute orientation using Horn's algorithm between the target and test
    // set
    int index;
    for (int i = 0; i < 6; i++) {
      // Change the order of the target points somehow!
      //
      targetPointSet = pntToPnt::changeHexCageOrder(targetCloud, matchedBasal1,
                                                    matchedBasal2, i);
      // Shape-matching
      REQUIRE(absor::hornAbsOrientation(refPnts, targetPointSet, currentQuat, currentRmsd,
                                        currentRmsdList, currentScale) == 0);
      if (i == 0) {
        quaternionRot = currentQuat;
        rmsd1 = currentRmsd;
        rmsdList1 = currentRmsdList;
        scale = currentScale;
        index = 0;
      } else {
        if (currentRmsd < rmsd1) {
          quaternionRot = currentQuat;
          rmsd1 = currentRmsd;
          rmsdList1 = currentRmsdList;
          scale = currentScale;
          index = i;
        }  // update
      }    // Update if this is a better match
    }      // Loop through possible permutations
    // ---------
    std::vector<double>
        selfQuatRot;   // quaternion for the reference set and itself
    double selfScale;  // Scale for the reference set and itself

    // Shape-matching
    REQUIRE(absor::hornAbsOrientation(refPnts, refPnts, selfQuatRot, rmsd2, rmsdList2,
                                      selfScale) == 0);

    //
    double angDist = gen::angDistDegQuaternions(selfQuatRot, quaternionRot);
    //
    REQUIRE_THAT(angDist, Catch::Matchers::WithinAbs(
                              30.0, 0.01));  // Evaluate condition
    // --------------------------
  }  // End of given
}  // End of scenario

// DDC shape-matching
SCENARIO("Test the shape-matching of a perfect DDC rotated by 30 degrees",
         "[match]") {
  GIVEN("A rotated DDC (candidate structure)") {
    // --------------------------
    // GETTING THE REFERENCE/TEMPLATE POINT SET
    int nop = 14;  // Number of particles in an HC
    int dim = 3;   // Number of dimensions
    //
    std::string filePathXYZ = "../templates/ddc.xyz";
    // Variables for rings
    std::vector<std::vector<int>> nList;  // Neighbour list
    std::vector<std::vector<int>> rings;  // Rings
    std::vector<ring::strucType>
        ringType;  // This vector will have a value for each ring inside
    std::vector<int> listHC,
        listDDC;  // Contains atom indices of atoms making up HCs
    // Make a list of all the DDCs and HCs
    std::vector<cage::Cage> cageList;
    std::vector<int> ddcOrder;       // Connectivity of the DDC
    Eigen::MatrixXd refPnts(14, 3);  // Reference point set (Eigen matrix)
    // -------------------------------------
    //
    // REFERENCE POINT SET
    refPnts = tum3::buildRefDDC(filePathXYZ);
    //
    // -------------------------------------
    // GETTING THE ROTATED POINTS
    molSys::PointCloud<molSys::Point<double>, double>
        targetCloud;  // pointCloud
    molSys::Point<double> iPoint;
    Eigen::MatrixXd targetPointSet(nop, dim);
    // Fill the pointCloud
    //
    iPoint.type = 1;  // Same for all the points here
    // Element {0}
    iPoint.atomID = 0;      // iatom
    iPoint.x = 9.3263264;   // x
    iPoint.y = 34.8063278;  // y
    iPoint.z = 19.1100006;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {1}
    iPoint.atomID = 1;      // iatom
    iPoint.x = 9.3263264;   // x
    iPoint.y = 34.8063278;  // y
    iPoint.z = 25.4799996;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {2}
    iPoint.atomID = 2;      // iatom
    iPoint.x = 10.9188262;  // x
    iPoint.y = 32.0480347;  // y
    iPoint.z = 22.2950001;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {3}
    iPoint.atomID = 3;      // iatom
    iPoint.x = 7.7338257;   // x
    iPoint.y = 37.564621;   // y
    iPoint.z = 22.2950001;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {4}
    iPoint.atomID = 4;      // iatom
    iPoint.x = 8.1605368;   // x
    iPoint.y = 30.4555359;  // y
    iPoint.z = 25.4799996;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {5}
    iPoint.atomID = 5;      // iatom
    iPoint.x = 6.5680371;   // x
    iPoint.y = 33.2138252;  // y
    iPoint.z = 22.2950001;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {6}
    iPoint.atomID = 6;      // iatom
    iPoint.x = 12.0846195;  // x
    iPoint.y = 36.3988266;  // y
    iPoint.z = 22.2950001;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {7}
    iPoint.atomID = 7;      // iatom
    iPoint.x = 10.3361149;  // x
    iPoint.y = 29.8733234;  // y
    iPoint.z = 23.8880006;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {8}
    iPoint.atomID = 8;      // iatom
    iPoint.x = 7.1511145;   // x
    iPoint.y = 35.3899078;  // y
    iPoint.z = 23.8880006;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {9}
    iPoint.atomID = 9;      // iatom
    iPoint.x = 9.9094058;   // x
    iPoint.y = 36.9824066;  // y
    iPoint.z = 20.7029991;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {10}
    iPoint.atomID = 10;     // iatom
    iPoint.x = 5.985323;    // x
    iPoint.y = 31.039114;   // y
    iPoint.z = 23.8880006;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {11}
    iPoint.atomID = 11;     // iatom
    iPoint.x = 11.5019055;  // x
    iPoint.y = 34.2241135;  // y
    iPoint.z = 23.8880006;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {12}
    iPoint.atomID = 12;     // iatom
    iPoint.x = 8.7436142;   // x
    iPoint.y = 32.6316147;  // y
    iPoint.z = 20.7029991;  // z
    targetCloud.pts.push_back(iPoint);
    // Element {13}
    iPoint.atomID = 13;     // iatom
    iPoint.x = 8.7436142;   // x
    iPoint.y = 32.6316147;  // y
    iPoint.z = 27.073;      // z
    targetCloud.pts.push_back(iPoint);
    // Update nop
    targetCloud.nop = static_cast<int>(targetCloud.pts.size());
    // box lengths
    targetCloud.box.push_back(50);  // x box length
    targetCloud.box.push_back(50);  // y box length
    targetCloud.box.push_back(50);  // z box length
    // Update the unordered map
    for (int iatom = 0; iatom < targetCloud.nop; iatom++) {
      targetCloud.idIndexMap[iatom] = iatom;
    }  // end of filling the map
    //
    //
    // --------------------------
    // GETTING THE TARGET POINT SET
    // Calculate a neighbour list
    nList = nneigh::neighListO(3.5, targetCloud, 1);
    // Neighbour list by index
    nList = nneigh::neighbourListByIndex(targetCloud, nList);
    // Find the vector of vector of rings
    rings = primitive::ringNetwork(nList, 6);
    // init the ringType vector
    ringType.resize(rings.size());
    listDDC = ring::findDDC(rings, ringType, listHC, cageList);
    // Save the order of the DDC in a vector
    REQUIRE_FALSE(cageList.empty());
    ddcOrder = pntToPnt::relOrderDDC(0, rings, cageList);
    REQUIRE(ddcOrder.size() == 14);
    //
    // --------------------------
    // Now get the absolute orientation of the left (candidate/target) system
    // with respect to the right (template/reference) system test
    //
    std::vector<double> quaternionRot;         // quaternion rotation
    double rmsd1 = 0.0, rmsd2;                // least RMSD
    std::vector<double> rmsdList1, rmsdList2;  // List of RMSD per atom
    double scale;                              // Scale factor
    //
    //
    // Variables for looping through possible permutations
    //
    std::vector<double> currentQuat;      // quaternion rotation
    double currentRmsd;                   // least RMSD
    std::vector<double> currentRmsdList;  // List of RMSD per atom
    double currentScale;
    // absolute orientation using Horn's algorithm between the target and test
    // set
    int index;
    for (int i = 0; i < 6; i++) {
      // Change the order of the target points somehow!
      //
      targetPointSet = pntToPnt::changeDiaCageOrder(targetCloud, ddcOrder, i);
      // Shape-matching
      REQUIRE(absor::hornAbsOrientation(refPnts, targetPointSet, currentQuat, currentRmsd,
                                        currentRmsdList, currentScale) == 0);
      if (i == 0) {
        quaternionRot = currentQuat;
        rmsd1 = currentRmsd;
        rmsdList1 = currentRmsdList;
        scale = currentScale;
        index = 0;
      } else {
        if (currentRmsd < rmsd1) {
          quaternionRot = currentQuat;
          rmsd1 = currentRmsd;
          rmsdList1 = currentRmsdList;
          scale = currentScale;
          index = i;
        }  // update
      }    // Update if this is a better match
    }      // Loop through possible permutations
    // ---------
    std::vector<double>
        selfQuatRot;   // quaternion for the reference set and itself
    double selfScale;  // Scale for the reference set and itself

    // Shape-matching
    REQUIRE(absor::hornAbsOrientation(refPnts, refPnts, selfQuatRot, rmsd2, rmsdList2,
                                      selfScale) == 0);

    //
    double angDist = gen::angDistDegQuaternions(selfQuatRot, quaternionRot);
    //
    REQUIRE_THAT(angDist, Catch::Matchers::WithinAbs(
                              30.0, 0.01));  // Evaluate condition
    // --------------------------
    // --------------------------
  }  // End of given
} // End of scenario
