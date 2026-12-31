#include "fresh_temp.hpp"
#include "ice_ic.hpp"
#include "ice_ih.hpp"
#include "rewritten_cell.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <diamond_cna.hpp>
#include <generic.hpp>
#include <local_symmetry.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <seams_c_api.h>

#include <Eigen/Geometry>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <random>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

Eigen::MatrixXd rotatePermute(const Eigen::MatrixXd &src, double degrees, bool swap) {
  const double rad = degrees * 3.14159265358979323846 / 180.0;
  Eigen::Matrix3d R;
  R << std::cos(rad), -std::sin(rad), 0, std::sin(rad), std::cos(rad), 0, 0, 0, 1;
  Eigen::MatrixXd out(src.rows(), 3);
  for (Eigen::Index i = 0; i < src.rows(); i++) {
    const Eigen::Index j = swap && i < 2 ? 1 - i : i;
    out.row(j) = (R * src.row(i).transpose()).transpose();
    out(j, 0) += 0.02 * std::sin(static_cast<double>(i) + 1.0);
    out(j, 1) += 0.02 * std::cos(static_cast<double>(i) + 0.3);
    out(j, 2) += 0.015 * std::sin(0.5 * static_cast<double>(i));
  }
  return out;
}

double reconstructed(const Eigen::MatrixXd &ref, const Eigen::MatrixXd &env,
                     const symm::Overlay &hit) {
  double sum = 0.0;
  int used = 0;
  for (int i = 0; i < static_cast<int>(hit.permutation.size()); i++) {
    const int j = hit.permutation[static_cast<size_t>(i)];
    if (j < 0 || j >= env.rows()) {
      continue;
    }
    const Eigen::Vector3d pred =
        hit.rotation * env.row(j).transpose() + hit.translation;
    sum += (pred - ref.row(i).transpose()).squaredNorm();
    used++;
  }
  return used > 0 ? std::sqrt(sum / static_cast<double>(used)) : 1e9;
}

int neighboursNear(const Eigen::MatrixXd &m, int i, double lo, double hi) {
  int n = 0;
  for (Eigen::Index j = 0; j < m.rows(); j++) {
    if (j == i) {
      continue;
    }
    const double d = (m.row(i) - m.row(j)).norm();
    if (d >= lo && d <= hi) {
      n++;
    }
  }
  return n;
}

std::vector<int> chillLabels(const Eigen::MatrixXd &m) {
  const int n = static_cast<int>(m.rows());
  std::vector<double> xyz(static_cast<size_t>(3 * n));
  for (int i = 0; i < n; i++) {
    xyz[static_cast<size_t>(3 * i)] = m(i, 0) + 20.0;
    xyz[static_cast<size_t>(3 * i + 1)] = m(i, 1) + 20.0;
    xyz[static_cast<size_t>(3 * i + 2)] = m(i, 2) + 20.0;
  }
  const double box[6] = {0, 0, 0, 50, 50, 50};
  std::vector<int> labels(static_cast<size_t>(n), -1);
  REQUIRE(seams_chill_plus_flat(xyz.data(), n, box, labels.data()) == 0);
  return labels;
}

} // namespace

TEST_CASE("ice shells and cages have the coordination the templates claim",
          "[symmetry]") {
  for (symm::Kind kind : {symm::Kind::iceIh, symm::Kind::iceIc, symm::Kind::iceIsd}) {
    const auto m = symm::points(kind);
    REQUIRE(m.rows() == 17);
    REQUIRE(neighboursNear(m, 0, 2.7, 2.8) == 4);
    REQUIRE(neighboursNear(m, 0, 4.4, 4.6) == 12);
  }
  const auto dod = symm::points(symm::Kind::cage512);
  const auto sI = symm::points(symm::Kind::cage51262);
  const auto sII = symm::points(symm::Kind::cage51264);
  REQUIRE(dod.rows() == 20);
  REQUIRE(sI.rows() == 24);
  REQUIRE(sII.rows() == 28);
  for (int i = 0; i < dod.rows(); i++) {
    REQUIRE(neighboursNear(dod, i, 2.7, 2.8) == 3);
  }
  for (int i = 0; i < sI.rows(); i++) {
    REQUIRE(neighboursNear(sI, i, 2.7, 2.85) == 3);
  }
  for (int i = 0; i < sII.rows(); i++) {
    REQUIRE(neighboursNear(sII, i, 2.6, 2.9) == 3);
  }
  REQUIRE(symm::points(symm::Kind::ring5).rows() == 5);
  REQUIRE(symm::points(symm::Kind::ring6).rows() == 6);
}

TEST_CASE("perturbed ice shells and cages match their own template", "[symmetry]") {
  const symm::Kind kinds[] = {symm::Kind::iceIh,   symm::Kind::iceIc,
                              symm::Kind::iceIsd,  symm::Kind::cage512,
                              symm::Kind::cage51262, symm::Kind::cage51264,
                              symm::Kind::ring5,   symm::Kind::ring6};
  for (symm::Kind kind : kinds) {
    const auto ref = symm::points(kind);
    const auto env = rotatePermute(ref, 0.0, true);
    const symm::Overlay hit = symm::best(env);
    INFO(symm::name(kind));
    REQUIRE(hit.status == 0);
    REQUIRE(hit.name == symm::name(kind));
    REQUIRE(hit.rmsd < 0.08);
    REQUIRE(reconstructed(ref, env, hit) < 0.08);
    REQUIRE(hit.permutation.size() == static_cast<size_t>(ref.rows()));
  }
}

TEST_CASE("IRA recovers a rotated cage and reports its point group", "[symmetry]") {
  if (!symm::iraLinked()) {
    SKIP("libira is not linked");
  }
  REQUIRE(std::string(symm::matcher()) == "ira");
  const auto ref = symm::points(symm::Kind::cage512);
  const auto env = rotatePermute(ref, 37.0, true);
  const symm::Overlay hit = symm::best(env, "ira");
  REQUIRE(hit.status == 0);
  REQUIRE(hit.name == "5^12");
  REQUIRE(hit.backend == "ira");
  REQUIRE(hit.rmsd < 0.08);
  REQUIRE(reconstructed(ref, env, hit) < 0.08);

  const symm::Group dod = symm::pointGroup(ref, 0.08);
  REQUIRE(dod.status == 0);
  REQUIRE(dod.symbol == "Ih");
  REQUIRE(dod.nOperations == 120);
  const symm::Group hex = symm::pointGroup(symm::points(symm::Kind::ring6), 0.05);
  REQUIRE(hex.symbol == "D6h");
  REQUIRE(hex.nOperations == 24);
  const symm::Group pen = symm::pointGroup(symm::points(symm::Kind::ring5), 0.05);
  REQUIRE(pen.symbol == "D5h");
  const symm::Group large = symm::pointGroup(symm::points(symm::Kind::cage51264), 0.08);
  REQUIRE(large.status == 0);
  REQUIRE(large.symbol == "Td");
  REQUIRE(large.nOperations == 24);
  const symm::Group sI = symm::pointGroup(symm::points(symm::Kind::cage51262), 0.08);
  REQUIRE(sI.symbol == "D6d");
  REQUIRE(sI.nOperations == 24);
  REQUIRE(symm::pointGroup(symm::points(symm::Kind::iceIc), 0.08).symbol == "Td");
  REQUIRE(symm::pointGroup(symm::points(symm::Kind::iceIh), 0.08).symbol == "C3v");
  REQUIRE(symm::pointGroup(symm::points(symm::Kind::iceIsd), 0.08).symbol == "C2v");
}

TEST_CASE("every oxygen of the ideal crystals has four bonds of one length", "[symmetry]") {
  const std::pair<symm::Crystal, int> crystals[] = {
      {symm::Crystal::iceIh, 4}, {symm::Crystal::iceIc, 8}, {symm::Crystal::fault, 10}};
  for (const auto &[which, count] : crystals) {
    const symm::Lattice cell = symm::crystal(which);
    INFO(count << " oxygens");
    REQUIRE(cell.cartesian.rows() == count);
    for (int i = 0; i < count; i++) {
      int bonds = 0;
      double nearest = std::numeric_limits<double>::infinity();
      double farthest = 0.0;
      for (int j = 0; j < count; j++) {
        for (int image = 0; image < 125; image++) {
          const Eigen::RowVector3d steps(image % 5 - 2, image / 5 % 5 - 2, image / 25 - 2);
          if (j == i && image == 62) {
            continue;
          }
          const double r =
              (cell.cartesian.row(j) + steps * cell.vectors - cell.cartesian.row(i)).norm();
          nearest = std::min(nearest, r);
          if (r < 3.5) {
            farthest = std::max(farthest, r);
            bonds++;
          }
        }
      }
      INFO("oxygen " << i);
      REQUIRE(bonds == 4);
      REQUIRE_THAT(nearest, Catch::Matchers::WithinAbs(2.75, 1e-9));
      REQUIRE_THAT(farthest, Catch::Matchers::WithinAbs(2.75, 1e-9));
    }
  }
}

TEST_CASE("space groups separate ice Ih, ice Ic and a stacking fault", "[symmetry]") {
  if (!symm::spglibLinked()) {
    SKIP("spglib is not linked");
  }
  const auto ih = symm::crystal(symm::Crystal::iceIh);
  const auto ic = symm::crystal(symm::Crystal::iceIc);
  const auto fault = symm::crystal(symm::Crystal::fault);
  const symm::Space gIh = symm::spaceGroup(ih.vectors, ih.cartesian, 1e-3);
  const symm::Space gIc = symm::spaceGroup(ic.vectors, ic.cartesian, 1e-3);
  const symm::Space gFault = symm::spaceGroup(fault.vectors, fault.cartesian, 1e-3);
  REQUIRE(gIh.number == 194);
  REQUIRE(gIh.symbol.find("P6_3/mmc") != std::string::npos);
  REQUIRE(gIc.number == 227);
  REQUIRE(gIc.symbol.find("Fd-3m") != std::string::npos);
  REQUIRE(gFault.number == 164);
  REQUIRE(gFault.symbol.find("P-3m1") != std::string::npos);
}

TEST_CASE("a cubic ice Ic supercell has the conventional space group", "[symmetry]") {
  if (!symm::spglibLinked()) {
    SKIP("spglib is not linked");
  }
  const auto cell = symm::crystal(symm::Crystal::iceIc);
  const int m = 3;
  const int n0 = static_cast<int>(cell.cartesian.rows());
  symm::Lattice big;
  big.vectors = cell.vectors * static_cast<double>(m);
  big.cartesian.resize(static_cast<Eigen::Index>(n0 * m * m * m), 3);
  int w = 0;
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      for (int k = 0; k < m; k++) {
        const Eigen::RowVector3d shift =
            static_cast<double>(i) * cell.vectors.row(0) +
            static_cast<double>(j) * cell.vectors.row(1) +
            static_cast<double>(k) * cell.vectors.row(2);
        for (int a = 0; a < n0; a++) {
          big.cartesian.row(w++) = cell.cartesian.row(a) + shift;
        }
      }
    }
  }
  std::vector<int> kind(static_cast<std::size_t>(big.cartesian.rows()),
                        static_cast<int>(symm::Kind::iceIc));
  symm::Space fast;
  REQUIRE(symm::conventionalCrystalSpace(big.vectors, big.cartesian, kind, 1e-3, fast));
  const symm::Space full = symm::spaceGroup(big.vectors, big.cartesian, 1e-3);
  REQUIRE(fast.status == 0);
  REQUIRE(fast.number == full.number);
  REQUIRE(fast.symbol == full.symbol);
  REQUIRE(fast.number == 227);
}

TEST_CASE("template names add what CHILL+ does not say", "[symmetry]") {
  const auto dod = symm::points(symm::Kind::cage512);
  const auto sI = symm::points(symm::Kind::cage51262);
  const auto sII = symm::points(symm::Kind::cage51264);
  REQUIRE(symm::best(dod).name == "5^12");
  REQUIRE(symm::best(sI).name == "5^12 6^2");
  REQUIRE(symm::best(sII).name == "5^12 6^4");
  const auto labDod = chillLabels(dod);
  const auto labSI = chillLabels(sI);
  const auto labSII = chillLabels(sII);
  for (int label : labDod) {
    REQUIRE(label == 2);
  }
  for (int label : labSI) {
    REQUIRE(label == 2);
  }
  for (int label : labSII) {
    REQUIRE(label == 2);
  }

  const auto ih = symm::points(symm::Kind::iceIh);
  const auto isd = symm::points(symm::Kind::iceIsd);
  const int centreIh = chillLabels(ih)[0];
  const int centreIsd = chillLabels(isd)[0];
  REQUIRE(symm::best(ih).name == "ice-Ih");
  REQUIRE(symm::best(isd).name == "ice-Isd");
  // CHILL+ has cubic, hexagonal, water, interfacial, clathrate. It has no
  // name for a shell with two eclipsed bonds and does not call it hexagonal.
  REQUIRE(centreIh == 1);
  REQUIRE(centreIsd != 1);
  REQUIRE(centreIsd != 0);
}

TEST_CASE("the cell list labels every crystal oxygen the way the shell match does",
          "[symmetry]") {
  if (!symm::iraLinked()) {
    SKIP("libira is not linked");
  }
  const symm::Crystal cells[] = {symm::Crystal::iceIh, symm::Crystal::iceIc,
                                 symm::Crystal::fault};
  for (symm::Crystal which : cells) {
    const auto cell = symm::crystal(which);
    std::vector<int> kind;
    symm::classifyIce(cell.cartesian, cell.vectors, kind);
    REQUIRE(static_cast<int>(kind.size()) == cell.cartesian.rows());
    for (int i = 0; i < cell.cartesian.rows(); i++) {
      const auto shell = symm::iceShell(cell.cartesian, cell.vectors, i);
      INFO("a crystal of " << cell.cartesian.rows() << " oxygens, oxygen " << i);
      if (shell.rows() != 17) {
        REQUIRE(kind[static_cast<size_t>(i)] == -1);
        continue;
      }
      const auto ref = symm::best(shell, "ira");
      REQUIRE(ref.status == 0);
      REQUIRE(kind[static_cast<size_t>(i)] == static_cast<int>(ref.kind));
    }
  }
}

TEST_CASE("a stacking fault is made of ice Ih and ice Ic shells", "[symmetry]") {
  // The three bonds inside a bilayer are staggered. The bond between two
  // bilayers is eclipsed only where the order changes, which is on both sides
  // of the second bilayer of A B A B C, so the four oxygens of those two bonds
  // are ice Ih and the other six ice Ic. No oxygen has two eclipsed bonds.
  const auto cell = symm::crystal(symm::Crystal::fault);
  constexpr int kIh = static_cast<int>(symm::Kind::iceIh);
  constexpr int kIc = static_cast<int>(symm::Kind::iceIc);
  const std::vector<int> stack = {kIc, kIh, kIh, kIh, kIh, kIc, kIc, kIc, kIc, kIc};
  std::vector<int> kind;
  symm::classifyIce(cell.cartesian, cell.vectors, kind);
  REQUIRE(kind == stack);
  if (!symm::iraLinked()) {
    SKIP("libira is not linked");
  }
  for (int i = 0; i < cell.cartesian.rows(); i++) {
    const auto shell = symm::iceShell(cell.cartesian, cell.vectors, i);
    INFO("oxygen " << i);
    REQUIRE(shell.rows() == 17);
    REQUIRE(static_cast<int>(symm::best(shell, "ira").kind) == stack[static_cast<size_t>(i)]);
  }
}

TEST_CASE("an ice Ic supercell is cubic at every oxygen", "[symmetry]") {
  const auto cell = symm::crystal(symm::Crystal::iceIc);
  const int nrep = 3;
  const int base = static_cast<int>(cell.cartesian.rows());
  Eigen::MatrixXd big(base * nrep * nrep * nrep, 3);
  int row = 0;
  for (int ix = 0; ix < nrep; ix++) {
    for (int iy = 0; iy < nrep; iy++) {
      for (int iz = 0; iz < nrep; iz++) {
        const Eigen::Vector3d shift =
            static_cast<double>(ix) * cell.vectors.row(0).transpose() +
            static_cast<double>(iy) * cell.vectors.row(1).transpose() +
            static_cast<double>(iz) * cell.vectors.row(2).transpose();
        for (int i = 0; i < base; i++) {
          big.row(row++) = cell.cartesian.row(i) + shift.transpose();
        }
      }
    }
  }
  Eigen::Matrix3d box = cell.vectors * static_cast<double>(nrep);
  std::vector<int> kind;
  symm::classifyIce(big, box, kind);
  REQUIRE(static_cast<int>(kind.size()) == big.rows());
  for (int label : kind) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIc));
  }
}

TEST_CASE("ideal Ic, Ih and a gaussian displacement keep their labels", "[symmetry]") {
  std::mt19937 rng(20261113);
  std::normal_distribution<double> noise(0.0, 0.05);
  const symm::Crystal cells[] = {symm::Crystal::iceIc, symm::Crystal::iceIh};
  const int expect[] = {static_cast<int>(symm::Kind::iceIc),
                        static_cast<int>(symm::Kind::iceIh)};
  for (int which = 0; which < 2; ++which) {
    const auto cell = symm::crystal(cells[which]);
    std::vector<int> kind;
    symm::classifyIce(cell.cartesian, cell.vectors, kind);
    for (int label : kind) {
      REQUIRE(label == expect[which]);
    }
    Eigen::MatrixXd moved = cell.cartesian;
    for (int row = 0; row < moved.rows(); ++row) {
      for (int axis = 0; axis < 3; ++axis) {
        moved(row, axis) += noise(rng);
      }
    }
    symm::classifyIce(moved, cell.vectors, kind);
    for (int label : kind) {
      REQUIRE(label == expect[which]);
    }
  }
}

TEST_CASE("a periodic ice shell matches the same template as the ideal", "[symmetry]") {
  const auto ic = symm::crystal(symm::Crystal::iceIc);
  const auto ih = symm::crystal(symm::Crystal::iceIh);
  const Eigen::MatrixXd icShell = symm::iceShell(ic.cartesian, ic.vectors, 0);
  const Eigen::MatrixXd ihShell = symm::iceShell(ih.cartesian, ih.vectors, 0);
  REQUIRE(icShell.rows() == 17);
  REQUIRE(ihShell.rows() == 17);
  REQUIRE(symm::best(icShell).name == "ice-Ic");
  REQUIRE(symm::best(ihShell).name == "ice-Ih");
  REQUIRE(symm::best(icShell).rmsd < 1e-4);
  REQUIRE(symm::best(ihShell).rmsd < 1e-4);
}

TEST_CASE("the C API returns the template, the rotation and the space group",
          "[symmetry]") {
  const auto ref = symm::points(symm::Kind::ring6);
  const int n = static_cast<int>(ref.rows());
  std::vector<double> raw(static_cast<size_t>(3 * n));
  for (int i = 0; i < n; i++) {
    raw[static_cast<size_t>(3 * i)] = ref(i, 1);
    raw[static_cast<size_t>(3 * i + 1)] = ref(i, 0);
    raw[static_cast<size_t>(3 * i + 2)] = ref(i, 2);
  }
  int id = -1;
  double rmsd = -1;
  double haus = -1;
  double rotation[9];
  double translation[3];
  std::vector<int> perm(static_cast<size_t>(n), -1);
  REQUIRE(seams_symmetry_match(raw.data(), n, &id, &rmsd, &haus, rotation, translation,
                               perm.data()) == 0);
  REQUIRE(id == static_cast<int>(symm::Kind::ring6));
  REQUIRE(rmsd < 1e-6);
  char symbol[16] = {};
  int nops = 0;
  const int pg = seams_symmetry_point_group(raw.data(), n, 0.05, symbol, 16, &nops);
  if (symm::iraLinked()) {
    REQUIRE(pg == 0);
    REQUIRE(std::string(symbol) == "D6h");
    REQUIRE(nops == 24);
  } else {
    REQUIRE(pg == 2);
  }
  const auto cell = symm::crystal(symm::Crystal::iceIc);
  double lattice[9];
  for (int vec = 0; vec < 3; vec++) {
    for (int comp = 0; comp < 3; comp++) {
      lattice[3 * vec + comp] = cell.vectors(vec, comp);
    }
  }
  std::vector<double> cart(static_cast<size_t>(3 * cell.cartesian.rows()));
  for (int i = 0; i < cell.cartesian.rows(); i++) {
    cart[static_cast<size_t>(3 * i)] = cell.cartesian(i, 0);
    cart[static_cast<size_t>(3 * i + 1)] = cell.cartesian(i, 1);
    cart[static_cast<size_t>(3 * i + 2)] = cell.cartesian(i, 2);
  }
  int number = 0;
  char sg[16] = {};
  const int sp = seams_symmetry_space_group(lattice, cart.data(),
                                            static_cast<int>(cell.cartesian.rows()),
                                            1e-3, &number, sg, 16);
  if (symm::spglibLinked()) {
    REQUIRE(sp == 0);
    REQUIRE(number == 227);
  } else {
    REQUIRE(sp == 2);
  }
  int count = 0;
  REQUIRE(seams_symmetry_template(3, nullptr, 0, &count) == 0);
  REQUIRE(count == 20);
}

TEST_CASE("the eclipsed cutoff sits in the gap between staggered and eclipsed",
          "[symmetry]") {
  const auto ic = symm::crystal(symm::Crystal::iceIc);
  const auto ih = symm::crystal(symm::Crystal::iceIh);
  std::vector<int> kind;
  symm::classifyIce(ic.cartesian, ic.vectors, kind);
  REQUIRE(static_cast<int>(kind.size()) == ic.cartesian.rows());
  for (int label : kind) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIc));
  }
  symm::classifyIce(ic.cartesian, ic.vectors, kind, 0.05);
  for (int label : kind) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIc));
  }
  symm::classifyIce(ic.cartesian, ic.vectors, kind, symm::kShellRmsd);
  for (int label : kind) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIc));
  }

  symm::classifyIce(ih.cartesian, ih.vectors, kind);
  for (int label : kind) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIh));
  }
  symm::classifyIce(ih.cartesian, ih.vectors, kind, 0.05);
  for (int label : kind) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIh));
  }

  std::vector<double> raw(static_cast<size_t>(3 * ih.cartesian.rows()));
  double lattice[9];
  for (int i = 0; i < ih.cartesian.rows(); i++) {
    raw[static_cast<size_t>(3 * i)] = ih.cartesian(i, 0);
    raw[static_cast<size_t>(3 * i + 1)] = ih.cartesian(i, 1);
    raw[static_cast<size_t>(3 * i + 2)] = ih.cartesian(i, 2);
  }
  for (int vec = 0; vec < 3; vec++) {
    for (int comp = 0; comp < 3; comp++) {
      lattice[3 * vec + comp] = ih.vectors(vec, comp);
    }
  }
  std::vector<int> labels(static_cast<size_t>(ih.cartesian.rows()), 9);
  REQUIRE(seams_symmetry_classify_tol(raw.data(), static_cast<int>(ih.cartesian.rows()),
                                      lattice, 0.05, labels.data()) == 0);
  for (int label : labels) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIh));
  }
  REQUIRE(seams_symmetry_classify(raw.data(), static_cast<int>(ih.cartesian.rows()), lattice,
                                  labels.data()) == 0);
  for (int label : labels) {
    REQUIRE(label == static_cast<int>(symm::Kind::iceIh));
  }

  const Eigen::MatrixXd icShell = symm::iceShell(ic.cartesian, ic.vectors, 0);
  REQUIRE(symm::iceTemplateRmsd(icShell, symm::Kind::iceIc) < 1e-6);
  REQUIRE(symm::iceTemplateRmsd(icShell, symm::Kind::iceIh) > 0.05);
  REQUIRE(symm::iceTemplateRmsd(icShell, symm::Kind::iceIsd) > 0.05);
  double cosine[4];
  REQUIRE(symm::bondCosines(icShell, cosine) == 4);
  REQUIRE(cosine[0] < 0.6);
  REQUIRE(cosine[3] > 0.4);
  const Eigen::MatrixXd ihShell = symm::iceShell(ih.cartesian, ih.vectors, 0);
  REQUIRE(symm::bondCosines(ihShell, cosine) == 4);
  REQUIRE(cosine[0] > 0.95);
  REQUIRE(cosine[1] < 0.6);
}

TEST_CASE("parallel naming matches the serial shell, cage and ring results", "[symmetry]") {
  const symm::Kind kinds[] = {symm::Kind::iceIc,  symm::Kind::iceIh, symm::Kind::iceIsd,
                              symm::Kind::cage512, symm::Kind::cage51262,
                              symm::Kind::cage51264, symm::Kind::ring5, symm::Kind::ring6};
  std::vector<Eigen::MatrixXd> envs;
  for (int copy = 0; copy < 4; copy++) {
    for (symm::Kind kind : kinds) {
      envs.push_back(symm::points(kind));
    }
  }
  REQUIRE(envs.size() >= 32);
  std::vector<symm::Overlay> named;
  symm::matchAll(envs, named);
  REQUIRE(named.size() == envs.size());
  for (size_t i = 0; i < envs.size(); i++) {
    const symm::Overlay one = symm::matchKernel(envs[i]);
    REQUIRE(named[i].status == 0);
    REQUIRE(one.status == 0);
    REQUIRE(named[i].name == one.name);
    REQUIRE(std::abs(named[i].rmsd - one.rmsd) < 1e-9);
  }
}

void writeXyz(const std::string &path, const Eigen::MatrixXd &xyz) {
  std::ofstream out(path);
  out << xyz.rows() << "\n\n";
  for (Eigen::Index i = 0; i < xyz.rows(); i++) {
    out << "O " << xyz(i, 0) << " " << xyz(i, 1) << " " << xyz(i, 2) << "\n";
  }
}

double shapeProgram(const std::string &bin, const std::string &studied,
                    const std::string &reference) {
  const auto out = dseams_test::freshFile("shape-out.txt");
  const std::string cmd = bin + " " + studied + " 0 " + reference + " 1 1 > " + out.string();
  REQUIRE(std::system(cmd.c_str()) == 0);
  std::ifstream in(out);
  std::string line;
  double value = -1.0;
  while (std::getline(in, line)) {
    if (line.rfind("SHAPE", 0) == 0) {
      std::istringstream row(line);
      std::string word;
      row >> word >> word >> value;
    }
  }
  REQUIRE(value >= 0.0);
  return value;
}

TEST_CASE("the shape measure resolves alternating heights of a hexagon", "[symmetry][shape]") {
  const auto ring = symm::points(symm::Kind::ring6);
  const double radius = ring(0, 0);
  for (const double height : {1e-2, 1e-4, 1e-6, 1e-8, 1e-9, 1e-10}) {
    CAPTURE(height);
    Eigen::MatrixXd puckered = ring;
    for (int i = 0; i < 6; ++i) {
      puckered(i, 2) = i % 2 == 0 ? height : -height;
    }
    // The height vector is orthogonal to the two in-plane coordinates
    // and has zero mean. The fit removes only the common scale.
    const double value = 100.0 * height * height / (radius * radius + height * height);
    REQUIRE_THAT(symm::shapeMeasure(puckered), Catch::Matchers::WithinRel(value, 1e-8));
  }
}

TEST_CASE("the in-tree shape measure matches the shape program", "[symmetry]") {
  const char *bin = std::getenv("CSM_SHAPE");
  if (bin == nullptr || bin[0] == '\0') {
    SKIP("shape program was not built");
  }
  const Eigen::MatrixXd ref = symm::points(symm::Kind::iceIc);
  Eigen::MatrixXd moved = ref;
  moved(7, 0) += 0.35;
  moved(7, 1) -= 0.12;
  moved(7, 2) += 0.08;
  const symm::Overlay hit = symm::matchKernel(moved);
  REQUIRE(hit.status == 0);
  REQUIRE(hit.kind == symm::Kind::iceIc);
  Eigen::MatrixXd paired(moved.rows(), 3);
  for (Eigen::Index i = 0; i < moved.rows(); i++) {
    paired.row(i) = moved.row(hit.permutation[static_cast<size_t>(i)]);
  }
  const auto refPath = dseams_test::freshFile("shell-ref.xyz").string();
  const auto movedPath = dseams_test::freshFile("shell-moved.xyz").string();
  writeXyz(refPath, ref);
  writeXyz(movedPath, paired);
  const double theirs = shapeProgram(bin, movedPath, refPath);
  const double ours = symm::shapeMeasure(moved);
  REQUIRE(std::abs(ours - theirs) < 0.05);
}

// FCC second shell, nearest-neighbour length sqrt(2). The first four sites
// are pushed out by 1.2. Each of those four loses the (4,2,1) pattern, and
// the other eight keep it. The production ambiguous count is 9, so an early
// exit on "cannot reach 9" returns before those eight are counted.
TEST_CASE("eight good diamond signatures stay a partial cubic label", "[symmetry]") {
  const double ideal[12][3] = {
      {-1, -1, 0}, {-1, 1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 0, -1}, {-1, 0, 1},
      {1, 0, -1},  {1, 0, 1},  {0, -1, -1}, {0, -1, 1}, {0, 1, -1}, {0, 1, 1},
  };
  double sx[12], sy[12], sz[12];
  for (int i = 0; i < 12; i++) {
    const double scale = i < 4 ? 1.2 : 1.0;
    sx[i] = ideal[i][0] * scale;
    sy[i] = ideal[i][1] * scale;
    sz[i] = ideal[i][2] * scale;
  }
  int n421 = -1;
  int n422 = -1;
  int nGood = -1;
  const int partial = symm::diamondCna(sx, sy, sz, 9, &n421, &n422, &nGood);
  REQUIRE(nGood == 8);
  REQUIRE(n421 == 8);
  REQUIRE(n422 == 0);
  REQUIRE(partial == 3);

  for (int i = 0; i < 12; i++) {
    sx[i] = ideal[i][0];
    sy[i] = ideal[i][1];
    sz[i] = ideal[i][2];
  }
  n421 = n422 = nGood = -1;
  const int cubic = symm::diamondCna(sx, sy, sz, 9, &n421, &n422, &nGood);
  REQUIRE(nGood == 12);
  REQUIRE(n421 == 12);
  REQUIRE(cubic == 1);
}

TEST_CASE("shell kernel matches diamondFromCsr on ideal cubic ice", "[symmetry]") {
  const double oo = 2.75;
  const double a = oo * 4.0 / std::sqrt(3.0);
  const int nrep = 2;
  const double basis[2][3] = {{0, 0, 0}, {0.25, 0.25, 0.25}};
  const double fcc[4][3] = {{0, 0, 0}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const double length = nrep * a;
  cloud.box = {length, length, length};
  cloud.boxLow = {0, 0, 0};
  for (int i = 0; i < nrep; ++i) {
    for (int j = 0; j < nrep; ++j) {
      for (int k = 0; k < nrep; ++k) {
        for (const auto &shift : fcc) {
          for (const auto &site : basis) {
            molSys::Point<double> p;
            p.x = (i + shift[0] + site[0]) * a;
            p.y = (j + shift[1] + site[1]) * a;
            p.z = (k + shift[2] + site[2]) * a;
            p.type = 1;
            p.atomID = cloud.nop + 1;
            cloud.idIndexMap[p.atomID] = cloud.nop;
            cloud.pts.push_back(p);
            cloud.nop += 1;
          }
        }
      }
    }
  }
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, 3.5, offsets, cols, false));
  std::vector<int> diamond;
  symm::diamondFromCsr(cloud, offsets, cols, diamond);
  std::vector<int> shell;
  symm::classifyIceCloud(cloud, shell);
  REQUIRE(shell == diamond);
}

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

void addOxygen(Cloud &cloud, double x, double y, double z) {
  auto &p = cloud.pts.emplace_back();
  p.x = x;
  p.y = y;
  p.z = z;
  p.type = 1;
  p.atomID = p.molID = ++cloud.nop;
  cloud.idIndexMap[p.atomID] = cloud.nop - 1;
}

Cloud hexagonalIce(int nx, int ny, int nz) {
  const IceIhCell ice = iceIhOrtho(nx, ny, nz);
  Cloud cloud;
  cloud.box = {ice.box9[3], ice.box9[4], ice.box9[5]};
  cloud.boxLow = {0.0, 0.0, 0.0};
  for (std::size_t at = 0; at < ice.xyz.size(); at += 3) {
    addOxygen(cloud, ice.xyz[at], ice.xyz[at + 1], ice.xyz[at + 2]);
  }
  return cloud;
}

// A frame of tests/data: the count and the edges, then one oxygen in a line.
Cloud heldOutFrame(const std::string &leaf) {
  std::ifstream in;
  for (const std::string &path : {"tests/data/" + leaf, "../tests/data/" + leaf}) {
    in.open(path);
    if (in) {
      break;
    }
    in.clear();
  }
  int n = 0;
  Cloud cloud;
  cloud.box.assign(3, 0.0);
  cloud.boxLow.assign(3, 0.0);
  in >> n >> cloud.box[0] >> cloud.box[1] >> cloud.box[2];
  double x = 0;
  double y = 0;
  double z = 0;
  while (cloud.nop < n && in >> x >> y >> z) {
    addOxygen(cloud, x, y, z);
  }
  REQUIRE(n > 0);
  REQUIRE(cloud.nop == n);
  return cloud;
}

std::vector<int> iceLabels(const Cloud &cloud) {
  std::vector<int> kind;
  symm::classifyIceCloud(cloud, kind);
  return kind;
}

// Three cubic bilayers with a bond along z, so the cell is four bonds high. Each
// coordinate is moved by at most @p most.
Cloud cubicStack(double bond, double most, std::mt19937_64 &rng) {
  const auto shake = [&] { return most * (std::ldexp(static_cast<double>(rng() >> 11), -52) - 1.0); };
  const double a = bond * std::sqrt(8.0 / 3.0);
  const double b = a * std::sqrt(3.0);
  const double bilayer = 4.0 / 3.0 * bond;
  Cloud cloud;
  cloud.box = {4.0 * a, 3.0 * b, 3.0 * bilayer};
  cloud.boxLow = {0.0, 0.0, 0.0};
  for (int k = 0; k < 3; k++) {
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 3; j++) {
        for (const double half : {0.0, 0.5}) {
          for (int upper = 0; upper < 2; upper++) {
            const double site = ((k + upper) % 3) / 3.0;
            const std::array<double, 3> at{(i + half) * a + shake(), (j + half + site) * b + shake(),
                                           k * bilayer + upper * bond / 3.0 + shake()};
            addOxygen(cloud, at[0], at[1], at[2]);
          }
        }
      }
    }
  }
  return cloud;
}

// @p cloud turned so that its axes x, y and z become y, z and x.
Cloud cycled(Cloud cloud) {
  cloud.box = {cloud.box[2], cloud.box[0], cloud.box[1]};
  for (auto &p : cloud.pts) {
    const double x = p.x;
    p.x = p.z;
    p.z = p.y;
    p.y = x;
  }
  return cloud;
}

// The cells of tests/rewritten_cell.hpp, each with its name. The crystal keeps
// its axes in the first ones and is turned in the others.
std::vector<std::pair<std::string, dseams_test::CellRows>> everyCell() {
  std::vector<std::pair<std::string, dseams_test::CellRows>> cells;
  for (const auto &cell : dseams_test::kShearedCells) {
    cells.emplace_back(cell.name, cell.rows);
  }
  for (const auto &cell : dseams_test::kLeaningCells) {
    cells.emplace_back(cell.name, cell.rows);
  }
  return cells;
}

// The coordinates of @p cloud, one atom in a row, and its edges, one in a row.
// The cell has right angles.
struct Rows {
  Eigen::MatrixXd xyz;
  Eigen::Matrix3d cell;
};

Rows rowsOf(const Cloud &cloud) {
  Rows out;
  out.xyz.resize(cloud.nop, 3);
  for (int i = 0; i < cloud.nop; i++) {
    const auto &p = cloud.pts[static_cast<std::size_t>(i)];
    out.xyz.row(i) << p.x, p.y, p.z;
  }
  out.cell = Eigen::Vector3d(cloud.box[0], cloud.box[1], cloud.box[2]).asDiagonal();
  return out;
}

// A turn drawn from @p rng, each as likely as any other: four numbers of a
// cube, taken when they lie in the ball inside it. The distributions of the
// standard library give other numbers with another library.
Eigen::Matrix3d randomTurn(std::mt19937_64 &rng) {
  Eigen::Vector4d part;
  do {
    for (Eigen::Index k = 0; k < 4; k++) {
      part[k] = std::ldexp(static_cast<double>(rng() >> 11), -52) - 1.0;
    }
  } while (part.norm() > 1.0 || part.norm() < 0.1);
  part.normalize();
  return Eigen::Quaterniond(part[0], part[1], part[2], part[3]).toRotationMatrix();
}

int unlike(const std::vector<int> &a, const std::vector<int> &b) {
  REQUIRE(a.size() == b.size());
  int out = 0;
  for (std::size_t i = 0; i < a.size(); i++) {
    out += a[i] != b[i] ? 1 : 0;
  }
  return out;
}

// Frames of a vibrating crystal beside its melt. Some shells of each lie close
// to a limit of a label.
constexpr const char *kWarmFrames[] = {"holdout-mw274-oxygens.txt", "holdout-tip4p240-oxygens.txt",
                                       "holdout-tip4p260-oxygens.txt", "tip4p252-oxygens.txt"};

} // namespace

TEST_CASE("ice keeps its labels in every cell of its lattice", "[symmetry]") {
  struct Frame {
    const char *name;
    Cloud cloud;
    int hexagonal;
    int cubic;
  };
  const Frame frames[] = {
      {"ice Ih", hexagonalIce(4, 3, 3), 288, 0},
      {"ice Ic", iceIc(216), 0, 216},
      {"a slab at 274 K", heldOutFrame("holdout-mw274-oxygens.txt"), 374, 1},
  };
  for (const Frame &frame : frames) {
    INFO(frame.name);
    const auto expected = iceLabels(frame.cloud);
    REQUIRE(std::count(expected.begin(), expected.end(), 0) == frame.hexagonal);
    REQUIRE(std::count(expected.begin(), expected.end(), 1) == frame.cubic);
    for (const auto &[name, rows] : everyCell()) {
      INFO(name);
      const auto labels = iceLabels(dseams_test::rewrittenCell(frame.cloud, rows));
      REQUIRE(std::count(labels.begin(), labels.end(), 0) == frame.hexagonal);
      REQUIRE(std::count(labels.begin(), labels.end(), 1) == frame.cubic);
      REQUIRE(labels == expected);
    }
  }
}

TEST_CASE("a vibrating crystal keeps its labels when it is turned", "[symmetry]") {
  // The limits of a label are set on distances, angles and shapes, and a turn
  // changes none of them.
  std::mt19937_64 rng(78);
  for (const char *leaf : kWarmFrames) {
    const Rows frame = rowsOf(heldOutFrame(leaf));
    std::vector<int> expected;
    symm::classifyIce(frame.xyz, frame.cell, expected);
    for (int k = 0; k < 6; k++) {
      CAPTURE(leaf, k);
      const Eigen::Matrix3d turn = randomTurn(rng);
      std::vector<int> kind;
      symm::classifyIce(frame.xyz * turn, frame.cell * turn, kind);
      REQUIRE(unlike(kind, expected) == 0);
    }
  }
}

TEST_CASE("a frame keeps its labels when its atoms come in another order", "[symmetry]") {
  // Whether a shell near a limit is a crystal's depends on how many labeled
  // atoms it touches, and those can wait for the same step of the search. Shifts
  // of up to 0.15 A bring more shells close to a limit than a frame has as it is.
  std::mt19937_64 rng(78);
  for (const char *leaf : kWarmFrames) {
    Rows frame = rowsOf(heldOutFrame(leaf));
    const Eigen::MatrixXd still = frame.xyz;
    for (int shaken = 0; shaken < 4; shaken++) {
      for (Eigen::Index i = 0; shaken > 0 && i < still.rows(); i++) {
        for (Eigen::Index k = 0; k < 3; k++) {
          frame.xyz(i, k) = still(i, k) + 0.15 * (std::ldexp(static_cast<double>(rng() >> 11), -52) - 1.0);
        }
      }
      std::vector<int> expected;
      symm::classifyIce(frame.xyz, frame.cell, expected);
      // The row that each atom moves to: the reverse order first, then others.
      const std::size_t n = expected.size();
      std::vector<std::size_t> to(n);
      for (std::size_t i = 0; i < n; i++) {
        to[i] = n - 1 - i;
      }
      for (int order = 0; order < 4; order++) {
        CAPTURE(leaf, shaken, order);
        Eigen::MatrixXd moved(frame.xyz.rows(), 3);
        for (std::size_t i = 0; i < n; i++) {
          moved.row(static_cast<Eigen::Index>(to[i])) = frame.xyz.row(static_cast<Eigen::Index>(i));
        }
        std::vector<int> there;
        symm::classifyIce(moved, frame.cell, there);
        REQUIRE(there.size() == n);
        std::vector<int> kind(n);
        for (std::size_t i = 0; i < n; i++) {
          kind[i] = there[to[i]];
        }
        REQUIRE(unlike(kind, expected) == 0);
        for (std::size_t i = n - 1; i > 0; i--) {
          std::swap(to[i], to[rng() % (i + 1)]);
        }
      }
    }
  }
}

TEST_CASE("cubic ice keeps its labels wherever it lies along a short edge", "[symmetry]") {
  // The edge is 11.0 or 11.2 A. Four search cells along it would be no wider
  // than a bond, and a bond along that edge could end two cells away.
  std::mt19937_64 rng(41);
  for (const double bond : {2.75, 2.8}) {
    for (const double most : {0.0, 0.08}) {
      Cloud cloud = cubicStack(bond, most, rng);
      const std::vector<int> cubic(static_cast<std::size_t>(cloud.nop), 1);
      for (int turn = 0; turn < 3; turn++) {
        for (int step = 0; step < 9; step++) {
          CAPTURE(bond, most, turn, step);
          REQUIRE(iceLabels(cloud) == cubic);
          for (auto &p : cloud.pts) {
            p.x += 0.41;
            p.y += 0.41;
            p.z += 0.41;
          }
        }
        cloud = cycled(cloud);
      }
    }
  }
}

TEST_CASE("the atoms beside a long bond keep their labels wherever the crystal lies", "[symmetry]") {
  // One bond along z is 3.74 A long in a cell of 10.56 A. The search cells along
  // z are 3.52 A wide, so the two ends can lie two cells apart.
  std::mt19937_64 rng(41);
  Cloud cloud = cubicStack(2.64, 0.0, rng);
  const double height = cloud.box[2];
  REQUIRE_THAT(height, Catch::Matchers::WithinAbs(10.56, 1e-9));
  // The atom that moves and the four that it is bonded to have no label.
  constexpr int moved = 1;
  const auto cell = gen::makeFracBox(cloud);
  std::vector<int> expected(static_cast<std::size_t>(cloud.nop), 1);
  for (int i = 0; i < cloud.nop; i++) {
    if (gen::periodicDistSq(cell, cloud, i, moved) < 9.0) {
      expected[static_cast<std::size_t>(i)] = -1;
    }
  }
  REQUIRE(std::count(expected.begin(), expected.end(), -1) == 5);
  cloud.pts[static_cast<std::size_t>(moved)].z -= 1.1;
  for (int step = 0; step * 0.1 < height; step++) {
    CAPTURE(step);
    REQUIRE(iceLabels(cloud) == expected);
    for (auto &p : cloud.pts) {
      p.z += 0.1;
    }
  }
}

TEST_CASE("ice keeps its labels when only entries above the diagonal lean", "[symmetry]") {
  // The primitive cell of ice Ih with its second edge along y. Every entry
  // below the diagonal of the lattice is zero. Three cells along the first edge
  // shift the crystal by half a cell along y, so the diagonal alone is no
  // period of it.
  const double bond = 2.75;
  const double a = bond * std::sqrt(8.0 / 3.0);
  const double c = bond * 8.0 / 3.0;
  Eigen::Matrix3d cell;
  cell << std::sqrt(0.75) * a, 0.5 * a, 0.0, 0.0, a, 0.0, 0.0, 0.0, c;
  Eigen::Matrix<double, 4, 3> sites;
  sites << 1.0 / 3.0, 1.0 / 3.0, 0.0, 2.0 / 3.0, 2.0 / 3.0, 0.5, 1.0 / 3.0, 1.0 / 3.0, 0.375, 2.0 / 3.0, 2.0 / 3.0,
      0.875;
  const int times[3] = {3, 4, 3};
  Eigen::MatrixXd xyz(3 * 4 * 3 * 4, 3);
  Eigen::Index row = 0;
  for (int i = 0; i < times[0]; i++) {
    for (int j = 0; j < times[1]; j++) {
      for (int k = 0; k < times[2]; k++) {
        for (Eigen::Index s = 0; s < sites.rows(); s++) {
          xyz.row(row++) = (sites.row(s) + Eigen::RowVector3d(i, j, k)) * cell;
        }
      }
    }
  }
  for (Eigen::Index edge = 0; edge < 3; edge++) {
    cell.row(edge) *= times[edge];
  }
  std::vector<int> kind;
  symm::classifyIce(xyz, cell, kind);
  REQUIRE(kind == std::vector<int>(static_cast<std::size_t>(row), 0));
}

TEST_CASE("a crystal one cell thick keeps its labels when every edge is long", "[symmetry]") {
  // The crystal repeats after 4.49 A, so the second shell of an atom holds
  // images of the atom itself.
  const Cloud thin = hexagonalIce(1, 2, 2);
  const std::pair<dseams_test::CellRows, double> cells[] = {
      {{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, 4.0},
      {{{{1, 1, 0}, {0, 1, 0}, {0, 0, 1}}}, 14.0},
      {{{{1, 1, 1}, {0, 1, 0}, {0, 0, 1}}}, 14.0},
  };
  for (const auto &[rows, shortest] : cells) {
    const Cloud cloud = dseams_test::rewrittenCell(thin, rows);
    const auto cell = gen::makeFracBox(cloud);
    CAPTURE(cell.lx, cell.xy, cell.xz);
    REQUIRE(cell.ok);
    REQUIRE(cell.lx > shortest);
    REQUIRE(std::hypot(cell.xy, cell.ly) > shortest);
    REQUIRE(std::hypot(cell.xz, cell.yz, cell.lz) > shortest);
    REQUIRE(iceLabels(cloud) == std::vector<int>(32, 0));
  }
}

TEST_CASE("ice has no labels without a cell", "[symmetry]") {
  auto cloud = iceIc(64);
  REQUIRE(iceLabels(cloud) == std::vector<int>(64, 1));
  cloud.box.clear();
  cloud.boxLow.clear();
  REQUIRE(iceLabels(cloud) == std::vector<int>(64, -1));

  Eigen::MatrixXd xyz(cloud.nop, 3);
  for (int i = 0; i < cloud.nop; i++) {
    const auto &p = cloud.pts[static_cast<size_t>(i)];
    xyz.row(i) << p.x, p.y, p.z;
  }
  const double endless = std::numeric_limits<double>::infinity();
  for (const double edge : {0.0, endless}) {
    CAPTURE(edge);
    Eigen::Matrix3d cell = Eigen::Matrix3d::Zero();
    cell.diagonal() << edge, edge, edge;
    std::vector<int> kind;
    symm::classifyIce(xyz, cell, kind);
    REQUIRE(kind == std::vector<int>(64, -1));
  }
}

TEST_CASE("the first shell is the same in every cell of a crystal", "[symmetry]") {
  // Distances from the atom, which is the first row, to its sixteen neighbours.
  const auto reach = [](const Eigen::MatrixXd &shell) {
    std::vector<double> out;
    for (Eigen::Index k = 1; k < shell.rows(); k++) {
      out.push_back((shell.row(k) - shell.row(0)).norm());
    }
    return out;
  };
  for (const auto which : {symm::Crystal::iceIh, symm::Crystal::iceIc}) {
    const symm::Lattice crystal = symm::crystal(which);
    // Every atom some edges away from where the crystal has it.
    Eigen::MatrixXd apart = crystal.cartesian;
    for (Eigen::Index i = 0; i < apart.rows(); i++) {
      const Eigen::RowVector3d steps(static_cast<double>(i % 5 - 2), static_cast<double>(7 - i % 9),
                                     static_cast<double>(3 * (i % 4) - 5));
      apart.row(i) += steps * crystal.vectors;
    }
    for (int atom = 0; atom < static_cast<int>(apart.rows()); atom++) {
      CAPTURE(static_cast<int>(which), atom);
      const auto expected = reach(symm::iceShell(crystal.cartesian, crystal.vectors, atom));
      REQUIRE(expected.size() == 16);
      REQUIRE_THAT(expected[3], Catch::Matchers::WithinAbs(2.75, 1e-9));
      REQUIRE_THAT(expected[15], Catch::Matchers::WithinAbs(2.75 * std::sqrt(8.0 / 3.0), 1e-9));
      for (const auto &[name, rows] : everyCell()) {
        INFO(name);
        Eigen::Matrix3d turn;
        for (std::size_t r = 0; r < 3; r++) {
          turn.row(static_cast<Eigen::Index>(r)) << rows[r][0], rows[r][1], rows[r][2];
        }
        const auto found = reach(symm::iceShell(apart, turn * crystal.vectors, atom));
        REQUIRE(found.size() == expected.size());
        for (std::size_t k = 0; k < found.size(); k++) {
          REQUIRE_THAT(found[k], Catch::Matchers::WithinAbs(expected[k], 1e-9));
        }
      }
    }
  }
  // Nine steps of the short edge would reach 5 A. Such a cell has no shell.
  Eigen::MatrixXd single(1, 3);
  single.setZero();
  Eigen::Matrix3d thin = Eigen::Matrix3d::Zero();
  thin.diagonal() << 0.55, 3.0, 3.0;
  REQUIRE(symm::iceShell(single, thin, 0).rows() == 0);
}

TEST_CASE("the equilibrated TIP4P interface keeps its thermal ice counts", "[symmetry]") {
  // 4096 oxygens from the TIP4P/2005 ice/water slab after the hop
  // equilibration (target 252 K). A minimisation of that restart and a
  // 4 ps average both call the vibrating-frame misses crystal: 867 of
  // the 903 CHILL+ hexagonal misses and all 491 PTM hex-diamond misses.
  // The counts below are this classifier after the thermal gates, not a
  // copy of CHILL+.
  std::ifstream in;
  for (const char *path : {"tests/data/tip4p252-oxygens.txt",
                           "../tests/data/tip4p252-oxygens.txt"}) {
    in.open(path);
    if (in) {
      break;
    }
    in.clear();
  }
  REQUIRE(in);
  int n = 0;
  double lx = 0, ly = 0, lz = 0;
  in >> n >> lx >> ly >> lz;
  REQUIRE(n == 4096);
  Eigen::MatrixXd xyz(n, 3);
  for (int i = 0; i < n; i++) {
    in >> xyz(i, 0) >> xyz(i, 1) >> xyz(i, 2);
  }
  REQUIRE(in);
  Eigen::Matrix3d box = Eigen::Matrix3d::Zero();
  box(0, 0) = lx;
  box(1, 1) = ly;
  box(2, 2) = lz;
  std::vector<int> kind;
  symm::classifyIce(xyz, box, kind);
  REQUIRE(static_cast<int>(kind.size()) == n);
  int ih = 0, ic = 0, isd = 0, other = 0;
  for (int label : kind) {
    if (label == static_cast<int>(symm::Kind::iceIh)) {
      ++ih;
    } else if (label == static_cast<int>(symm::Kind::iceIc)) {
      ++ic;
    } else if (label == static_cast<int>(symm::Kind::iceIsd)) {
      ++isd;
    } else {
      REQUIRE(label < 0);
      ++other;
    }
  }
  REQUIRE(ih == 1794);
  REQUIRE(ic == 0);
  REQUIRE(isd == 2);
  REQUIRE(other == 2300);
}

namespace {

std::array<int, 4> iceTally(const std::vector<int> &kind) {
  int ih = 0, ic = 0, isd = 0, other = 0;
  for (int label : kind) {
    if (label == static_cast<int>(symm::Kind::iceIh)) {
      ++ih;
    } else if (label == static_cast<int>(symm::Kind::iceIc)) {
      ++ic;
    } else if (label == static_cast<int>(symm::Kind::iceIsd)) {
      ++isd;
    } else if (label < 0) {
      ++other;
    } else {
      return {-1, -1, -1, -1};
    }
  }
  return {ih, ic, isd, other};
}

} // namespace

TEST_CASE("held-out thermal frames keep their ice counts", "[symmetry]") {
  // First oxygen frame of each short run: mW slab at a 274 K setpoint,
  // TIP4P/2005 slabs at 240 K and 260 K, the 230 K brine start, and bulk
  // TIP4P/2005 liquid at 240 K with no ice seed. The trajectories stay
  // out of git. The default gates are the ones scored on the 252 K slab.
  // The second call is the previous residual 0.12, tetrahedral q 0.94
  // and bond ratio 1.15.
  struct Expect {
    const char *file;
    int n;
    int ih, ic, isd, other;
    int oldIh, oldIc, oldIsd, oldOther;
  };
  const Expect rows[] = {
      {"holdout-mw274-oxygens.txt", 864, 374, 1, 0, 489, 227, 0, 0, 637},
      {"holdout-tip4p240-oxygens.txt", 4096, 1695, 0, 0, 2401, 1299, 0, 0, 2797},
      {"holdout-tip4p260-oxygens.txt", 4096, 1678, 0, 1, 2417, 1169, 0, 0, 2927},
      {"holdout-brine230-oxygens.txt", 576, 144, 0, 0, 432, 144, 0, 0, 432},
      {"holdout-tip4p-liquid240-oxygens.txt", 512, 0, 0, 0, 512, 0, 0, 0, 512},
  };
  for (const Expect &row : rows) {
    std::ifstream in;
    const std::string leaf = row.file;
    const std::string candidates[] = {"tests/data/" + leaf, "../tests/data/" + leaf};
    for (const std::string &path : candidates) {
      in.open(path);
      if (in) {
        break;
      }
      in.clear();
    }
    REQUIRE(in);
    int n = 0;
    double lx = 0, ly = 0, lz = 0;
    in >> n >> lx >> ly >> lz;
    REQUIRE(n == row.n);
    Eigen::MatrixXd xyz(n, 3);
    for (int i = 0; i < n; i++) {
      in >> xyz(i, 0) >> xyz(i, 1) >> xyz(i, 2);
    }
    REQUIRE(in);
    Eigen::Matrix3d box = Eigen::Matrix3d::Zero();
    box(0, 0) = lx;
    box(1, 1) = ly;
    box(2, 2) = lz;
    std::vector<int> kind;
    symm::classifyIce(xyz, box, kind);
    REQUIRE(static_cast<int>(kind.size()) == n);
    REQUIRE(iceTally(kind) == std::array<int, 4>{row.ih, row.ic, row.isd, row.other});
    symm::classifyIce(xyz, box, kind, 0.12, 0.94, 1.15);
    REQUIRE(iceTally(kind) == std::array<int, 4>{row.oldIh, row.oldIc, row.oldIsd, row.oldOther});
  }
}
