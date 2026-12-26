// Copyright (c) d-SEAMS developers
#include "../engines/triclinic_box.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

static int near(double got, double want, double tolerance = 1e-12) {
  if (!(std::abs(got - want) < tolerance)) {
    std::cerr << "got " << got << " want " << want << "\n";
    return 1;
  }
  return 0;
}

struct Rotation {
  double row[3][3];
  void apply(const double v[3], double out[3]) const {
    for (int i = 0; i < 3; i++) {
      out[i] = row[i][0] * v[0] + row[i][1] * v[1] + row[i][2] * v[2];
    }
  }
};

// The rotation by an angle in degrees about the axis (x, y, z).
static Rotation about(double x, double y, double z, double degrees) {
  const double norm = std::sqrt(x * x + y * y + z * z);
  const double u[3] = {x / norm, y / norm, z / norm};
  const double angle = degrees * std::acos(-1.0) / 180.0;
  const double c = std::cos(angle), s = std::sin(angle);
  const double cross[3][3] = {{0.0, -u[2], u[1]}, {u[2], 0.0, -u[0]}, {-u[1], u[0], 0.0}};
  Rotation out = {};
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      out.row[i][j] = (i == j ? c : 0.0) + s * cross[i][j] + (1.0 - c) * u[i] * u[j];
    }
  }
  return out;
}

// A lower-triangular cell and a point, turned and then handed to the helper,
// give the numbers of that cell and the point in it. mirrored exchanges x and y
// of everything first, which makes the cell left-handed.
static int turned(const double cell[3][3], const Rotation &by, bool mirrored, double tolerance) {
  const auto place = [&](const double v[3], double out[3]) {
    const double seen[3] = {mirrored ? v[1] : v[0], mirrored ? v[0] : v[1], v[2]};
    by.apply(seen, out);
  };
  double given[3][3];
  for (int k = 0; k < 3; k++) {
    place(cell[k], given[k]);
  }
  double box[9];
  const FrameAxes axes = plumed_box_to_lammps(given, box);
  const double want[9] = {0.0,        0.0,        0.0,        cell[0][0], cell[1][1],
                          cell[2][2], cell[1][0], cell[2][0], cell[2][1]};
  int fails = 0;
  for (int k = 0; k < 9; k++) {
    fails += near(box[k], want[k], tolerance);
  }
  const double point[3] = {3.1, -20.7, 11.9};
  double seen[3], back[3], again[3];
  place(point, seen);
  axes.turn(seen, back);
  axes.turnBack(back, again);
  for (int k = 0; k < 3; k++) {
    fails += near(back[k], point[k], tolerance);
    fails += near(again[k], seen[k], 1e-13);
  }
  if (fails != 0) {
    std::cerr << (mirrored ? "mirrored " : "") << "cell " << cell[0][0] << " " << cell[1][1] << " "
              << cell[2][2] << " tilt " << cell[1][0] << " " << cell[2][0] << " " << cell[2][1]
              << "\n";
  }
  return fails;
}

static int turnedCells() {
  // The half turn leaves zeros above the diagonal and negative lengths on it.
  const Rotation halfTurn = {{{-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}}};
  const Rotation rotations[] = {halfTurn, about(0.0, 0.0, 1.0, 30.0), about(1.0, 0.0, 0.0, 90.0),
                                about(1.0, 1.0, 1.0, 120.0), about(0.3, -0.5, 0.8, 77.0)};
  const double cube[3][3] = {{12.7, 0.0, 0.0}, {0.0, 12.7, 0.0}, {0.0, 0.0, 12.7}};
  const double tilted[3][3] = {{10.0, 0.0, 0.0}, {1.5, 8.0, 0.0}, {0.4, -0.2, 9.0}};
  // b lies within 0.02 degrees of a, and c as near to the plane of both. The
  // rounding of b then moves the length across that plane by about 1e-8.
  const double sheared[3][3] = {{10.0, 0.0, 0.0}, {3e4, 9.0, 0.0}, {-2e4, 3e4, 11.0}};
  int fails = 0;
  for (const Rotation &by : rotations) {
    for (const bool mirrored : {false, true}) {
      fails += turned(cube, by, mirrored, 1e-13);
      fails += turned(tilted, by, mirrored, 1e-13);
      fails += turned(sheared, by, mirrored, 1e-6);
    }
  }
  return fails;
}

// A cell that lies along x and in the xy plane keeps its numbers and its axes.
static int lyingCells() {
  const double cell[3][3] = {{0.1, 0.0, 0.0}, {1.0 / 3.0, 0.7, 0.0}, {-0.3, 1.0 / 7.0, 0.9}};
  double box[9];
  const FrameAxes axes = plumed_box_to_lammps(cell, box);
  const double want[9] = {0.0,        0.0,        0.0,        cell[0][0], cell[1][1],
                          cell[2][2], cell[1][0], cell[2][0], cell[2][1]};
  const double point[3] = {0.1, -1.0 / 3.0, 1e-300};
  double seen[3], back[3];
  axes.turn(point, seen);
  axes.turnBack(point, back);
  const bool same = std::equal(box, box + 9, want) && std::equal(seen, seen + 3, point) &&
                    std::equal(back, back + 3, point);
  if (!same) {
    std::cerr << "a cell that lies along the axes was changed\n";
  }
  return same ? 0 : 1;
}

// A cell without a volume has a length that is zero, which no frame accepts.
static int flatCells() {
  const double missing = std::numeric_limits<double>::quiet_NaN();
  const double cells[][3][3] = {{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}},
                                {{1.0, 2.0, 3.0}, {2.0, 4.0, 6.0}, {0.0, 1.0, 1.0}},
                                {{1.0, 2.0, 3.0}, {0.0, 1.0, 1.0}, {1.0, 3.0, 4.0}},
                                {{0.0, 0.0, 0.0}, {0.0, 1.0, 1.0}, {1.0, 3.0, 4.0}},
                                {{1.0, missing, 0.0}, {0.0, 1.0, 1.0}, {1.0, 3.0, 4.0}}};
  int fails = 0;
  for (const auto &cell : cells) {
    double box[9];
    plumed_box_to_lammps(cell, box);
    if (box[3] > 0.0 && box[4] > 0.0 && box[5] > 0.0) {
      std::cerr << "a flat cell became " << box[3] << " " << box[4] << " " << box[5] << "\n";
      fails++;
    }
  }
  return fails;
}

int main() {
  int fails = 0;
  double gromacs[3][3] = {};
  gromacs[0][0] = 10.0;
  gromacs[1][1] = 8.0;
  gromacs[2][2] = 9.0;
  gromacs[1][0] = 1.5;
  gromacs[2][0] = 0.4;
  gromacs[2][1] = -0.2;
  double box[9];
  gromacs_box_to_lammps(gromacs, box, 10.0);
  fails += near(box[3], 100.0);
  fails += near(box[4], 80.0);
  fails += near(box[5], 90.0);
  fails += near(box[6], 15.0);
  fails += near(box[7], 4.0);
  fails += near(box[8], -2.0);

  double plumed[3][3] = {};
  plumed[0][0] = 10.0;
  plumed[1][1] = 8.0;
  plumed[2][2] = 9.0;
  plumed[1][0] = 1.5;
  plumed[2][0] = 0.4;
  plumed[2][1] = -0.2;
  plumed_box_to_lammps(plumed, box);
  fails += near(box[3], 10.0);
  fails += near(box[4], 8.0);
  fails += near(box[5], 9.0);
  fails += near(box[6], 1.5);
  fails += near(box[7], 0.4);
  fails += near(box[8], -0.2);

  fails += turnedCells();
  fails += lyingCells();
  fails += flatCells();
  return fails == 0 ? 0 : 1;
}
