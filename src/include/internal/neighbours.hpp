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

#ifndef SEAMS_NEIGHBOURS_H_
#define SEAMS_NEIGHBOURS_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <generic.hpp>
#include <mol_sys.hpp>

#include <linkcell.hpp>
#ifdef SEAMS_HAS_MINIMAGE
#include <minimage.h>
#endif
#include <rgsafemath.hpp>

/** @file neighbours.hpp
 *  @brief Header file for neighbour list generation.
 */

/**
 *  @addtogroup nneigh
 *  @{
 */

/** @brief Functions for building neighbour lists.
 * This namespace contains functions that build neighbour lists (linkcell
 * cutoff rows or k-nearest searches), saving either the atom IDs
 * or atom indices (according to a PointCloud) in a row-ordered vector
 * of vectors.
 * Whether the atom IDs or atom indices (i.e. the indices of the elements in the
 * vector pts inside the PointCloud) are saved, the neighbour lists are
 * constructed such that the first element is the 'central atom', whose
 * neighbours are being saved on that particular line. The central atom is
 * followed by the atom IDs or indices of the nearest neighbours.
 *
 * In a 'full' neighbour list, if 1 is a neighbour of 2 then 1 is saved in the
 * neighbour list of 2 AND 2 is also saved in the neighbour list of 1.
 *
 * In a 'half' neighbour list, if 1 is a neighbour of 2, then 2 is saved in the
 * neighbour list of 1 but not vice versa.
 *
 *   ### Changelog ###
 *
 * - Amrita Goswami [amrita16thaug646@gmail.com]; date modified: Nov 14, 2019
 * - Rohit Goswami [rog32@hi.is]; date modified: Mar 20, 2021
 */

namespace nneigh {

/// LAMMPS dump bound spans to restricted triclinic H (rows a, b, c).
///
/// `box[0..2]` are `xhi_bound - xlo_bound` etc. Optional `box[3..5]`
/// are tilt `xy, xz, yz`. `boxLow` is the bound lo. Inverse of
/// `xlo_bound = xlo + min(0, xy, xz, xy+xz)`.
inline void dumpBoundsToH(const std::vector<double> &box,
                          const std::vector<double> &boxLow, double H[3][3],
                          double origin[3]) {
  const double xspan = box.size() > 0 ? box[0] : 0.0;
  const double yspan = box.size() > 1 ? box[1] : 0.0;
  const double zspan = box.size() > 2 ? box[2] : 0.0;
  const double xlo_b = boxLow.size() > 0 ? boxLow[0] : 0.0;
  const double ylo_b = boxLow.size() > 1 ? boxLow[1] : 0.0;
  const double zlo_b = boxLow.size() > 2 ? boxLow[2] : 0.0;
  const double xy = box.size() >= 6 ? box[3] : 0.0;
  const double xz = box.size() >= 6 ? box[4] : 0.0;
  const double yz = box.size() >= 6 ? box[5] : 0.0;
  const double xmin = std::min(std::min(0.0, xy), std::min(xz, xy + xz));
  const double xmax = std::max(std::max(0.0, xy), std::max(xz, xy + xz));
  const double ymin = std::min(0.0, yz);
  const double ymax = std::max(0.0, yz);
  H[0][0] = xspan - xmax + xmin;
  H[0][1] = 0.0;
  H[0][2] = 0.0;
  H[1][0] = xy;
  H[1][1] = yspan - ymax + ymin;
  H[1][2] = 0.0;
  H[2][0] = xz;
  H[2][1] = yz;
  H[2][2] = zspan;
  origin[0] = xlo_b - xmin;
  origin[1] = ylo_b - ymin;
  origin[2] = zlo_b;
}

/// H and origin of a frame. The numbers are those of gen::makeFracBox: the
/// edges a tilted cell was given by, or the ones its bounds define.
inline void dumpBoundsToH(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double H[3][3], double origin[3]) {
  dumpBoundsToH(yCloud.box, yCloud.boxLow, H, origin);
  if (yCloud.box.size() >= 6) {
    const gen::FracBox cell = gen::makeFracBox(yCloud);
    H[0][0] = cell.lx;
    H[1][1] = cell.ly;
    origin[0] = cell.ox;
    origin[1] = cell.oy;
  }
}

/// Recovered restricted-triclinic lengths lx, ly, lz (H diagonal).
inline void dumpCellLengths(const std::vector<double> &box,
                            const std::vector<double> &boxLow,
                            double lengths[3]) {
  double H[3][3];
  double origin[3];
  dumpBoundsToH(box, boxLow, H, origin);
  lengths[0] = H[0][0];
  lengths[1] = H[1][1];
  lengths[2] = H[2][2];
}

inline void dumpCellLengths(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double lengths[3]) {
  double H[3][3];
  double origin[3];
  dumpBoundsToH(yCloud, H, origin);
  lengths[0] = H[0][0];
  lengths[1] = H[1][1];
  lengths[2] = H[2][2];
}

/// Index of the longest of three lengths, the first one of a tie.
inline int longestAxis(const double lengths[3]) {
  int axial = 0;
  if (lengths[1] > lengths[axial]) {
    axial = 1;
  }
  if (lengths[2] > lengths[axial]) {
    axial = 2;
  }
  return axial;
}

/// Longest recovered length: 0 = x, 1 = y, 2 = z.
inline int dumpAxialDim(const std::vector<double> &box,
                        const std::vector<double> &boxLow) {
  double lengths[3];
  dumpCellLengths(box, boxLow, lengths);
  return longestAxis(lengths);
}

inline int dumpAxialDim(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  double lengths[3];
  dumpCellLengths(yCloud, lengths);
  return longestAxis(lengths);
}

/// Cartesian to fractional coordinates via dump H.
inline void dumpToFrac(const double H[3][3], const double origin[3], double x,
                       double y, double z, double s[3]) {
  const double lx = H[0][0];
  const double ly = H[1][1];
  const double lz = H[2][2];
  const double xy = H[1][0];
  const double xz = H[2][0];
  const double yz = H[2][1];
  s[0] = x - origin[0];
  s[1] = y - origin[1];
  s[2] = z - origin[2];
  rgsafemath::geometry::LowerCell{lx, ly, lz, xy, xz, yz}.to_fractions(s);
}

/// Fractional to cartesian coordinates via dump H.
inline void dumpFromFrac(const double H[3][3], const double origin[3],
                         const double s[3], double r[3]) {
  const auto at =
      rgsafemath::geometry::LowerCell{H[0][0], H[1][1], H[2][2], H[1][0], H[2][0], H[2][1]}
          .cartesian(s[0], s[1], s[2]);
  r[0] = origin[0] + at.x;
  r[1] = origin[1] + at.y;
  r[2] = origin[2] + at.z;
}

/// Triclinic dump-cell volume, the absolute value of det(H), from dumpBoundsToH.
/// Bound spans Lx*Ly*Lz are not the cell volume when tilt is present.
inline double dumpVolume(const std::vector<double> &box,
                         const std::vector<double> &boxLow) {
  double lengths[3];
  dumpCellLengths(box, boxLow, lengths);
  return std::fabs(lengths[0] * lengths[1] * lengths[2]);
}

inline double dumpVolume(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  double lengths[3];
  dumpCellLengths(yCloud, lengths);
  return std::fabs(lengths[0] * lengths[1] * lengths[2]);
}

/// LAMMPS edge origin and edge lengths, plus tilt, as a dump box.
///
/// `lx, ly, lz` are `xhi - xlo` and not the bound spans. A zero tilt
/// stays three spans so the orthorhombic pair loop is unchanged.
/// Returns false when an edge is not positive.
inline bool setBoxFromLammpsEdges(std::vector<double> &box,
                                 std::vector<double> &boxLow, double xlo,
                                 double ylo, double zlo, double lx, double ly,
                                 double lz, double xy, double xz, double yz) {
  if (!(lx > 0.0 && ly > 0.0 && lz > 0.0)) {
    box.clear();
    boxLow.clear();
    return false;
  }
  const bool tilt =
      std::abs(xy) > 0.0 || std::abs(xz) > 0.0 || std::abs(yz) > 0.0;
  if (!tilt) {
    box = {lx, ly, lz};
    boxLow = {xlo, ylo, zlo};
    return true;
  }
  const double xmin = std::min(std::min(0.0, xy), std::min(xz, xy + xz));
  const double xmax = std::max(std::max(0.0, xy), std::max(xz, xy + xz));
  const double ymin = std::min(0.0, yz);
  const double ymax = std::max(0.0, yz);
  box = {lx + xmax - xmin, ly + ymax - ymin, lz, xy, xz, yz};
  boxLow = {xlo + xmin, ylo + ymin, zlo};
  return true;
}

/// The same for a frame. It also keeps the edges and the origin of a tilted
/// cell as given, because no bound span gives an edge back exactly in general.
inline bool setBoxFromLammpsEdges(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, double xlo,
    double ylo, double zlo, double lx, double ly, double lz, double xy,
    double xz, double yz) {
  const bool cell = setBoxFromLammpsEdges(yCloud.box, yCloud.boxLow, xlo, ylo,
                                          zlo, lx, ly, lz, xy, xz, yz);
  if (cell && yCloud.box.size() == 6) {
    yCloud.boxEdges = {lx, ly, xlo, ylo};
  } else {
    yCloud.boxEdges.clear();
  }
  return cell;
}

/// Edges and tilts, lx ly lz xy xz yz, of a cell given by crystallographic
/// lengths and angles in degrees.
///
/// `alpha` is between b and c, `beta` between a and c, `gamma` between
/// a and b. The basis is the reduced triclinic frame: a along x, b in
/// the xy plane. Returns false when the cell is not a positive volume.
inline bool edgesFromLengthsAngles(double a, double b, double c,
                                   double alphaDeg, double betaDeg,
                                   double gammaDeg,
                                   std::array<double, 6> &edges) {
  const double cosA = rgsafemath::cospi_certified(alphaDeg / 180.0);
  const double cosB = rgsafemath::cospi_certified(betaDeg / 180.0);
  const double cosG = rgsafemath::cospi_certified(gammaDeg / 180.0);
  const double sinG = rgsafemath::sinpi_certified(gammaDeg / 180.0);
  if (!(a > 0.0 && b > 0.0 && c > 0.0) || std::abs(sinG) < 1e-18) {
    return false;
  }
  double xy = b * cosG;
  const double ly = b * sinG;
  double xz = c * cosB;
  double yz = c * (cosA - cosB * cosG) / sinG;
  // An angle read from text can miss 90 by its last digits. A right angle
  // must stay orthorhombic, or the pair loop takes the triclinic path.
  const double tol = 1e-10 * std::max(a, std::max(b, c));
  if (std::abs(xy) < tol) {
    xy = 0.0;
  }
  if (std::abs(xz) < tol) {
    xz = 0.0;
  }
  if (std::abs(yz) < tol) {
    yz = 0.0;
  }
  const double lz2 = c * c - xz * xz - yz * yz;
  if (!(ly > 0.0) || !(lz2 > 0.0)) {
    return false;
  }
  edges = {a, ly, rgsafemath::sqrt_inline(lz2), xy, xz, yz};
  return true;
}

/// Crystallographic lengths and angles in degrees, stored as a dump box.
/// See edgesFromLengthsAngles. The box is empty when that returns false.
inline bool setBoxFromLengthsAngles(std::vector<double> &box,
                                   std::vector<double> &boxLow, double a,
                                   double b, double c, double alphaDeg,
                                   double betaDeg, double gammaDeg) {
  std::array<double, 6> h{};
  edgesFromLengthsAngles(a, b, c, alphaDeg, betaDeg, gammaDeg, h);
  return setBoxFromLammpsEdges(box, boxLow, 0.0, 0.0, 0.0, h[0], h[1], h[2],
                               h[3], h[4], h[5]);
}

inline bool setBoxFromLengthsAngles(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, double a,
    double b, double c, double alphaDeg, double betaDeg, double gammaDeg) {
  std::array<double, 6> h{};
  edgesFromLengthsAngles(a, b, c, alphaDeg, betaDeg, gammaDeg, h);
  return setBoxFromLammpsEdges(yCloud, 0.0, 0.0, 0.0, h[0], h[1], h[2], h[3],
                               h[4], h[5]);
}

/// The cell with the rows a, b and c of H as an lc_cell.
inline lc_cell lcCellFromH(const double H[3][3], const double o[3]) {
#ifdef SEAMS_HAS_MINIMAGE
  mi_cell raw{};
  if (minimage_cell_from_vectors(H[0], H[1], H[2], o, &raw) == 0) {
    lc_cell c = lc_cell_ortho(raw.ax, raw.by, raw.cz);
    c.ax = raw.ax;
    c.ay = raw.ay;
    c.az = raw.az;
    c.bx = raw.bx;
    c.by = raw.by;
    c.bz = raw.bz;
    c.cx = raw.cx;
    c.cy = raw.cy;
    c.cz = raw.cz;
    c.ox = raw.ox;
    c.oy = raw.oy;
    c.oz = raw.oz;
    return c;
  }
#endif
  lc_cell c = lc_cell_ortho(H[0][0], H[1][1], H[2][2]);
  c.ax = H[0][0];
  c.ay = H[0][1];
  c.az = H[0][2];
  c.bx = H[1][0];
  c.by = H[1][1];
  c.bz = H[1][2];
  c.cx = H[2][0];
  c.cy = H[2][1];
  c.cz = H[2][2];
  c.ox = o[0];
  c.oy = o[1];
  c.oz = o[2];
  return c;
}

/// Map a LAMMPS dump box onto lc_cell.
inline lc_cell lammpsBoxToLcCell(const std::vector<double> &box,
                                 const std::vector<double> &boxLow) {
  double H[3][3];
  double origin[3];
  dumpBoundsToH(box, boxLow, H, origin);
  return lcCellFromH(H, origin);
}

/// The cell of a frame as an lc_cell.
inline lc_cell lammpsBoxToLcCell(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  double H[3][3];
  double origin[3];
  dumpBoundsToH(yCloud, H, origin);
  return lcCellFromH(H, origin);
}

inline linkcell::Cell lammpsBoxToLinkcell(const std::vector<double> &box,
                                          const std::vector<double> &boxLow) {
  return linkcell::Cell(lammpsBoxToLcCell(box, boxLow));
}

inline linkcell::Cell lammpsBoxToLinkcell(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  return linkcell::Cell(lammpsBoxToLcCell(yCloud));
}

/// Cell and optional per-frame ortho lengths for analyzeResident.
/// boxLow set or nBox >= 6: one dump box via lammpsBoxToLinkcell,
/// frameLens is null. Otherwise Cell::ortho of box[0..2] and
/// frameLens is box.
inline void residentFrameCell(const double *box, const double *boxLow,
                              int nBox, linkcell::Cell &cell,
                              const double *&frameLens) {
  cell = linkcell::Cell::ortho(box[0], box[1], box[2]);
  frameLens = box;
  if (boxLow != nullptr || nBox >= 6) {
    std::vector<double> dump(static_cast<std::size_t>(std::max(nBox, 3)));
    for (int i = 0; i < nBox && i < static_cast<int>(dump.size()); ++i) {
      dump[static_cast<std::size_t>(i)] = box[i];
    }
    std::vector<double> lo;
    if (boxLow != nullptr) {
      lo = {boxLow[0], boxLow[1], boxLow[2]};
    }
    cell = lammpsBoxToLinkcell(dump, lo);
    frameLens = nullptr;
  }
}

/// Cutoff rows of the cloud from linkcell's threaded CSR search, in
/// cloud indices. Row `i` lists every `j != i` whose nearest image is
/// strictly within @a rcutoff, once and ascending; @a half keeps `j > i`.
/// A pair within rounding of the cutoff is decided from the stored
/// coordinates, the same way in every cutoff list of this header. A pair
/// more than about 1e154 apart is not found, because the square of its
/// distance overflows.
/// An open axis of @a periodic takes no image, and a cloud with every
/// axis open needs no box. A nonzero entry of @a mask keeps that atom;
/// a masked atom has an empty row and is in no row. An empty mask keeps
/// every atom. The search runs on @a threads Rayon workers, and the rows
/// are the same at every width. @a out keeps its capacity between calls,
/// and `out.dist2` is left empty.
/// Throws std::invalid_argument for a cutoff that is not finite and
/// positive, a mask of another length or a periodic axis without a box,
/// linkcell::Error for coordinates that are not finite, a periodic axis
/// without a positive edge or a cell linkcell cannot search, and
/// gen::mic::RangeError where orthoFullCsr does.
void linkcellCutoffCsr(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                       double rcutoff, bool half, const std::array<bool, 3> &periodic,
                       const std::vector<int> &mask, int threads, linkcell::PairCsr &out);

//! All these functions use atom IDs and not indices. An ID belongs to the atom
//! that `idIndexMap` gives it to, which is the last one a reader found with it.
//! Another atom with the same ID has an empty row and is in no other row.
//!
//! The rows are those of linkcellCutoffCsr. In a cell that it refuses, with an
//! edge too long for its mesh or too short for its images, they are those of
//! orthoFullCsr. A cutoff past half the diagonal of the edges takes every pair.

//! Full neighbour list for pairs of type I and type J, from linkcell's
//! cutoff rows. The neighbour list does not differentiate between the
//! types of atoms
std::vector<std::vector<int>> neighList(
    double rcutoff, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    int typeI, int typeJ);

//! I-J neighbour list (I==J is like-type and reuses neighListO).
//! Unlike-type pairs come from the same linkcell rows as neighListO.
std::vector<std::vector<int>> neighListPair(
    double rcutoff, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    int typeI, int typeJ);

//! Every pair of an atom of type I and one of type J strictly within the cutoff,
//! once, by cloud index. The pairs are those of neighListPair, and the lower
//! index of a pair owns it. A row can also hold pairs of two atoms of one of the
//! types when the types differ. Without a periodic box there are no rows.
void halfPairs(double rcutoff, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
               int typeI, int typeJ, linkcell::PairCsr &out);

//! Cutoff rows by atom ID, self first, for every atom or only the atoms
//! marked in @a source; an unmarked atom's row is its own ID. Partners
//! are in ascending atom ID. The row storage stays allocated on the
//! calling thread and is refilled in place, so overlapping calls do not
//! share it. The returned reference is valid on this thread until the
//! next call on this thread. Same partners as neighListO for the rows
//! that are filled. An atom with a coordinate that is not finite has no
//! partners when blockWindowRows takes the frame, and makes linkcell throw
//! when it does not.
const std::vector<std::vector<int>> &reusedShellList(
    double rcutoff, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<char> *source);

//! Neighbour rows on a cell grid that covers the owned block plus its halo.
//! Anchors are folded onto the first owned atom. Every atom, ghosts
//! included, is shifted by a box length so it sits against that block. An
//! axis whose empty gap is wider than the cutoff does not wrap, and the
//! fused cutoff list runs on that window rather than on the periodic box.
//! Along an axis that wraps, atoms are folded into the box instead. An atom
//! with a coordinate that is not finite has no partners.
//! Returns false when the atoms fill the box, when the box is not
//! orthorhombic, and when no anchor has finite coordinates.
//! Rows are atom IDs when @a byId is set, and cloud indices otherwise.
//! Self is first, then partners in ascending order, matching neighListO.
//! A null source marks every atom as an anchor; otherwise only marked
//! atoms receive partners. With @a everyRow the source still places the
//! window, and every atom in it receives partners.
bool blockWindowRows(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double rcutoff,
    const std::vector<char> *source, std::vector<std::vector<int>> &rows,
    bool byId = true, bool everyRow = false);

//! Threaded cell-list neighbour rows. `rows[k]` holds the indices strictly
//! within `rcutoff` of `subset[k]` under the minimum image convention,
//! ascending and without the atom itself: the partners linkcellCutoffCsr
//! lists. Every entry of `subset` is an index into the cloud; the call does
//! not check that. Atoms are binned in fractional coordinates of the recovered
//! triclinic cell H; every axis needs at least three cells of perpendicular
//! width `rcutoff`, plus a margin for rounding, so that the nearest image of
//! every neighbour sits in one of the 27 surrounding cells. Returns false, with
//! `rows` untouched, when the cell is too small for that. Each row is
//! built by one thread.
bool cellListRowsThreaded(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> &subset, double rcutoff,
    std::vector<std::vector<int>> &rows);

/// When set, the cutoff lists search on one thread even if the OpenMP
/// team is wider. The team is left in place for the caller.
void preferSerialCutoff(bool on);

/// Full cutoff list as CSR of cloud indices. Orthorhombic, or a
/// restricted triclinic cell stored as bound spans plus xy, xz, yz.
///
/// Orthorhombic boxes (`box.size() == 3`) and restricted triclinic dump
/// boxes (`box.size() >= 6`) both use the parallel cell sort. A null
/// @a subset is every atom. `cols[offsets[i] .. offsets[i + 1]]` is
/// sorted and has no self entry. A neighbour is kept when its nearest
/// image is strictly within the cutoff. A pair whose computed distance is
/// within rounding of the cutoff is decided exactly from the stored
/// coordinates and the cell, so the pair set does not depend on the walker,
/// the thread count, the box origin or the order of the atoms. @a half keeps
/// the pair only on the lower cloud index. Scratch buffers stay allocated and
/// are refilled on the next call.
///
/// In a tilted cell the exact decision gives up when the cutoff reaches 65536
/// or more rows of images, and for atoms more than about 2^200 edges apart.
/// The nearest image as computed in doubles then decides, the same one in
/// every builder. Throws gen::mic::RangeError when doubles cannot hold it.
///
/// Returns false when the box or the cutoff is not usable, when @a subset
/// holds an index that is not in the cloud, and when there are more pairs
/// than a 32-bit offset counts. @a offsets and @a cols are then not a list.
/// @a directRows, @a indexToID and @a wroteRows are not used.
bool orthoFullCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> *subset, double rcutoff, std::vector<int> &offsets,
    std::vector<int> &cols, bool half = false,
    std::vector<std::vector<int>> *directRows = nullptr, const int *indexToID = nullptr,
    bool *wroteRows = nullptr, bool branchy = false);

//! Same rows as neighListO, written into @a rows. A row keeps the capacity
//! of the previous call, so a repeated frame does not allocate per atom.
bool refillNeighListO(double rcutoff,
                      const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                      int typeI, std::vector<std::vector<int>> &rows);

//! Same rows as getNewNeighbourListByIndex, written into @a rows.
bool refillIndexRows(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                     double cutoff, std::vector<std::vector<int>> &rows);

//! Periodic rows for a selection, with each atom itself first. An empty
//! mask selects all atoms. A zero entry leaves only the atom in that row.
//! The caller supplies the worker count for the search and row fill.
void refillIndexRows(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                     double cutoff, std::vector<std::vector<int>> &rows,
                     const std::vector<int> &mask, int width);

/// Directed k nearest neighbours as a CSR of cloud indices, no self entry.
/// `candidateCutoff` is the cell-size hint used by the k-nearest search.
/// Rows are nearest first. Returns false when the cloud has no box.
bool directedKNearestCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    double candidateCutoff, std::vector<int> &offsets, std::vector<int> &cols);

/// In-situ cutoff list. Candidates are built at `cutoff + skin` and
/// reused while no pair from outside that shell can have come within
/// `cutoff`. In a fixed cell every atom may move by less than `skin/2`. A
/// change of the cell carries the atoms with it, and its strain takes a
/// share of the skin. Other atoms in `subset` or another `half` also
/// rebuild. The filtered list matches a fresh build at `cutoff`. A negative
/// skin counts as none.
class CutoffSkin {
public:
  CutoffSkin(double cutoff, double skin);
  /// False when the cutoff is not positive, and when orthoFullCsr cannot
  /// build the list at `cutoff`. The list is empty after that and after an
  /// exception. When only the list out to `cutoff + skin` has too many pairs,
  /// the one at `cutoff` is built directly, in every frame until the wider one
  /// fits.
  bool update(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
              const std::vector<int> *subset = nullptr, bool half = false);
  [[nodiscard]] bool lastReused() const { return reused_; }
  [[nodiscard]] const std::vector<int> &offsets() const { return offsets_; }
  [[nodiscard]] const std::vector<int> &cols() const { return cols_; }

private:
  double cutoff_;
  double skin_;
  bool half_{false};
  bool reused_{false};
  bool have_{false};
  bool every_{true};  // the wide list has every atom, and subset_ is empty
  std::vector<int> subset_;
  std::vector<double> x0_;
  std::vector<double> y0_;
  std::vector<double> z0_;
  gen::FracBox cell0_;
  std::vector<int> wideOff_;
  std::vector<int> wideCols_;
  std::vector<int> offsets_;
  std::vector<int> cols_;

  bool moved(const molSys::PointCloud<molSys::Point<double>, double> &yCloud) const;
  void filter(const molSys::PointCloud<molSys::Point<double>, double> &yCloud);
};

/// Atom-ID rows, self first, from a CSR of cloud indices.
std::vector<std::vector<int>> idRowsFromCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> &indexToID, const std::vector<int> &offsets,
    const std::vector<int> &cols);

//! Full neighbour list for one type, from linkcell's cutoff rows. An atom
//! of another type keeps a row of its own ID. Empty when the cloud has no
//! box. You can only use this for neighbour lists with one type
std::vector<std::vector<int>> neighListO(
    double rcutoff, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    int typeI);

//! neighListO's rows with the team narrowed to four threads below 4096
//! atoms. Empty when the cloud has no box or no atom of @a typeI. The
//! OpenMP team is left running at that width.
std::vector<std::vector<int>> neighListLinkcell(
    double rcutoff, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    int typeI);

//! Half neighbour list for one type, from linkcell's half rows: the lower
//! cloud index owns the pair. You can only use this for neighbour lists
//! with one type
std::vector<std::vector<int>> halfNeighList(
    double rcutoff, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    int typeI = 1);

//! The following function outputs a neighbour list using indices and NOT atom
//! IDs

//! Converts the neighbour list build with atom IDs into a neighbour list of
//! atom indices, according to the pointCloud
std::vector<std::vector<int>> neighbourListByIndex(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList);

//! Gets a neighbour list by index, according to a pointCloud given as the
//! input. Assume no slices or other skullduggery
std::vector<std::vector<int>> getNewNeighbourListByIndex(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double cutoff);

/** Bonded graph from the k nearest neighbours of each particle rather than a
 *  distance cutoff. The default intersection symmetrization (mutual = true)
 *  bonds i and j only when each lists the other among its k nearest; the
 *  union alternative bonds on either nomination. In a crystal the first
 *  shell is mutual and the two coincide; on disordered packings the mutual
 *  graph is sparser, which starves accidental ring structure -- measured on
 *  the dense null, mutual scores zero false crystal where union reaches
 *  2.5%. Nominations are a periodic linked-cell k-nearest search via
 *  linkcell (Allen and Tildesley): KD-trees have no minimum-image
 *  convention. candidateCutoff is only a
 *  cell-size hint: an empty hinted shell deliberately falls back to the
 *  whole periodic cell so a k-nearest query still returns the nearest
 *  available atoms.
 *  On an undistorted tetrahedral lattice with k = 4 this graph equals
 *  the first-shell cutoff graph. Rows are by atom ID with the leading
 *  self entry, like neighListO. An atom that shares its ID is taken out
 *  after the search, so a row it was nominated for is shorter.
 */
std::vector<std::vector<int>> kNearestNeighbourList(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    double candidateCutoff, int typeI, bool mutual = true);

//! Same neighbours as kNearestNeighbourList, as a CSR of cloud indices
//! with no self entry. Column order matches that list after the
//! atom-id rows are mapped back to indices.
void kNearestCsr(const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
                 double candidateCutoff, int typeI, bool mutual, std::vector<int> &offsets,
                 std::vector<int> &cols, bool park = true);

//! Packed nominations from the same search as kNearestNeighbourList.
//! `xyz` is n by 3 and `nom` is n by k cloud indices, nearest first,
//! with unused slots set to -1. The rows are not symmetrized.
void kNearestPacked(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    double candidateCutoff, int typeI, std::vector<double> &xyz,
    std::vector<int> &nom);

/** k-nearest graph on a type set (water oxygens). Substrate, ions and
 *  other species never appear as neighbours. An empty set is no atoms. */
std::vector<std::vector<int>> kNearestNeighbourList(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    double candidateCutoff, const std::vector<int> &types, bool mutual = true);

/** Mutual and union k-nearest graphs from one candidate search. Seeded
 *  affiliation needs both; building them separately repeats the cell list.
 */
std::pair<std::vector<std::vector<int>>, std::vector<std::vector<int>>>
kNearestNeighbourPair(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    double candidateCutoff, int typeI);

std::pair<std::vector<std::vector<int>>, std::vector<std::vector<int>>>
kNearestNeighbourPair(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    double candidateCutoff, const std::vector<int> &types);

/** The shell-separation certificate for the exact reduction of the k-nearest
 *  graph to the cutoff graph: returns {max_i d_k(i), min_i d_{k+1}(i)} over
 *  particles of the type. When max_i d_k(i) <= rcutoff <= min_i d_{k+1}(i),
 *  the two graphs coincide edge for edge and every downstream graph
 *  predicate is identical. Brute force, intended for validation. A
 *  particle of the type with fewer than k others of that type returns
 *  {infinity, 0}: no cutoff gives it k neighbours.
 */
std::pair<double, double> shellSeparation(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    int typeI);

/** Nearest unlike image of each typeI particle among typeJ particles.
 *  Returns cloud-index pairs (i, j) and the MIC distance
 *  (sqrt of gen::periodicDistSq). On an ion cloud, typeI = 1
 *  (cation vertex) and typeJ = 2 (anion vertex). This is the
 *  nearest unlike neighbour, not a coordination number.
 */
std::vector<std::tuple<int, int, double>> nearestUnlike(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeI,
    int typeJ);

/** Subset of nearestUnlike where j's nearest typeI is i (mutual).
 *  A contact pair is this mutual edge, not first-shell membership.
 */
std::vector<std::pair<int, int>> mutualNearestUnlike(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeI,
    int typeJ);

//! Erases memory for a vector of vectors for the neighbour list
int clearNeighbourList(std::vector<std::vector<int>> &nList);

/** Bond graph for TUM. Chosen at runtime so the three published
 *  assignments can be compared on the same frames.
 *  cutoff: pairs inside the distance cutoff (2020 graph).
 *  knn: mutual k-nearest (TUM v2 without hysteresis).
 *  knn-union: union k-nearest (the completion graph of the seeded rule).
 */
enum class BondGraph { Cutoff, KnnMutual, KnnUnion };

BondGraph bondGraphFromName(const std::string &name);
const char *bondGraphName(BondGraph graph);

/** Persistent neighbour list with a LAMMPS skin.
 *  linkcell's half rows are the candidates at cutoff+skin,
 *  which is the ghost halo: periodic images already sit in that shell.
 *  The cell list is rebuilt when some atom has moved skin/2 or more
 *  from the last rebuild, the Verlet trigger. When the cell changed as
 *  well, the move is taken relative to the cell and the strain is charged
 *  to the skin, as in CutoffSkin. A change of which atoms have the type
 *  also rebuilds. The bond graph for rings is the candidate pairs whose
 *  current distance is inside the analysis cutoff. A k-nearest graph takes
 *  the k nearest candidates of each atom, however far within cutoff+skin.
 *  The list is then rebuilt as well when an atom that is not a candidate
 *  could be nearer than one of the k, so every update gives the graph of a
 *  new list. The stored coordinates rank the k nearest where rounding would,
 *  as for an atom far outside the cell. An atom of any type without a finite
 *  coordinate makes every update throw, as it does for a new list, and so does
 *  a cutoff graph whose cutoff is not positive. bonds() is empty after an
 *  exception. A negative skin counts as none.
 */
class SkinNeighborList {
public:
  //! graph selects cutoff vs k-nearest (mutual or union). k is the
  //! neighbour count for the knn graphs (default 4).
  SkinNeighborList(double cutoff, double skin, int typeI,
                   BondGraph graph = BondGraph::KnnMutual, int k = 4);

  [[nodiscard]] BondGraph graph() const { return graph_; }

  //! Refresh from a new frame. The returned list is ID-keyed with a
  //! leading self entry, the same shape as neighListO.
  const std::vector<std::vector<int>> &
  update(const molSys::PointCloud<molSys::Point<double>, double> &yCloud);

  [[nodiscard]] bool lastRebuilt() const { return rebuilt_; }
  //! Atoms whose cutoff bond set changed on the last update.
  [[nodiscard]] int lastChangedAtoms() const { return changedAtoms_; }
  [[nodiscard]] const std::vector<std::vector<int>> &bonds() const {
    return nList_;
  }

private:
  double cutoff_;
  double skin_;
  int typeI_;
  int k_;
  BondGraph graph_{BondGraph::KnnMutual};
  bool mutual_{true};
  bool rebuilt_{true};
  int changedAtoms_{0};
  std::vector<double> x0_;
  std::vector<double> y0_;
  std::vector<double> z0_;
  gen::FracBox cell0_;
  std::vector<char> kept0_;  // which atoms had the type at the last rebuild
  std::vector<std::pair<int, int>> candidates_;
  std::vector<std::pair<int, int>> bonded_;
  std::vector<std::vector<int>> nList_;

  // Every pair closer than this is a candidate. Minus infinity when the
  // candidates do not fit the frame at all.
  double covered(
      const molSys::PointCloud<molSys::Point<double>, double> &yCloud) const;
  void rebuildCandidates(
      const molSys::PointCloud<molSys::Point<double>, double> &yCloud);
  // Bonds of this frame, when every pair closer than reach is a candidate.
  // False, with the bonds of the last frame left alone, when that does not
  // settle a k-nearest graph.
  bool refreshBonds(
      const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double reach);
};

}  // namespace nneigh

/** @} */
#endif  // SEAMS_NEIGHBOURS_H_
