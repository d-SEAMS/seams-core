//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#ifndef SEAMS_VORONOI_QLM_H_
#define SEAMS_VORONOI_QLM_H_

#include <bop.hpp>
#include <mol_sys.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

/** @file voronoi_qlm.hpp
 *  @brief Voronoi facet-area weighted bond order parameters.
 */

namespace chill {

/** @struct VoronoiWeights
 * @brief The Voronoi facet neighbours of one particle and their area weights.
 * @details Neighbours are those sharing a facet with the particle's Voronoi
 *  cell; weights are facet areas normalized to sum to one. Cutoff-based
 *  parameters change discontinuously when a neighbour crosses the cutoff,
 *  which is the shortcoming Mickel, Kapfer, Schr\"oder-Turk and Mecke
 *  identified (J. Chem. Phys. 138, 044501, 2013): facet areas shrink to zero
 *  continuously as a neighbour leaves the first shell.
 *
 *  The areas and the cell volume are double precision. freud 3.6.1 casts
 *  the coordinates and the box to float32, stores each face area as float32,
 *  and omits a face from the neighbour weights when voro++ returns a zero
 *  normal. voro++ builds a normal from the cross product of one face edge
 *  with each later edge, and returns zero when no product is above 10*epsilon
 *  times 1e6 (the square of its default length 1000, which freud never
 *  replaces by the box size). A face with a short edge can therefore
 *  lose its normal although its area is not small. The edge the walk starts
 *  from follows the order in which voro++ cut the cell, so the opposite cell
 *  can still list the face, and the face still contributes to the volume.
 *  The cells match a double-precision voro++ diagram; the float32 inputs and
 *  the one-sided omission are the whole of a disagreement at 1e-4.
 */
struct VoronoiWeights {
  std::vector<int> neighbours;  //! Cloud indices of facet-sharing neighbours
  std::vector<double> weights;  //! Facet areas, normalized to sum to one
  bool certified = false;       //! The exactness certificate held (see below)
  std::vector<std::array<double, 3>> displacements; //! From each neighbour image to the site
};

/** Outward vertices of one face. The first twelve live in the face; a larger
 *  face keeps the rest on the heap. */
class FaceVertices {
 public:
  static constexpr std::size_t inlineCap = 12;

  // Unused inline slots are not part of the face.
  // Copies touch only the live prefix, so those slots stay unread.
  FaceVertices() {}
  FaceVertices(const FaceVertices &other) : n_(other.n_), heap_(other.heap_) {
    copy_live(other);
  }
  FaceVertices &operator=(const FaceVertices &other) {
    if (this != &other) {
      n_ = other.n_;
      heap_ = other.heap_;
      copy_live(other);
    }
    return *this;
  }
  FaceVertices(FaceVertices &&other) noexcept
      : n_(other.n_), heap_(std::move(other.heap_)) {
    copy_live(other);
    other.n_ = 0;
  }
  FaceVertices &operator=(FaceVertices &&other) noexcept {
    if (this != &other) {
      n_ = other.n_;
      heap_ = std::move(other.heap_);
      copy_live(other);
      other.n_ = 0;
    }
    return *this;
  }

  void clear() {
    n_ = 0;
    heap_.clear();
  }

  void push_back(const std::array<double, 3> &point) {
    if (heap_.empty()) {
      if (n_ < inlineCap) {
        inline_[n_++] = point;
        return;
      }
      heap_.assign(inline_.begin(), inline_.begin() + static_cast<std::ptrdiff_t>(n_));
    }
    heap_.push_back(point);
  }

  template <typename It>
  void assign(It first, It last) {
    heap_.clear();
    std::size_t count = 0;
    for (; first != last && count < inlineCap; ++first, ++count) {
      inline_[count] = *first;
    }
    if (first == last) {
      n_ = static_cast<std::uint8_t>(count);
      return;
    }
    heap_.assign(inline_.begin(), inline_.begin() + static_cast<std::ptrdiff_t>(count));
    for (; first != last; ++first) {
      heap_.push_back(*first);
    }
    n_ = 0;
  }

  // Replace the polygon with n points stored in order.
  void assign_n(const std::array<double, 3> *src, std::size_t n) {
    heap_.clear();
    if (n <= inlineCap) {
      for (std::size_t i = 0; i < n; ++i) {
        inline_[i] = src[i];
      }
      n_ = static_cast<std::uint8_t>(n);
      return;
    }
    heap_.assign(src, src + n);
    n_ = 0;
  }

  [[nodiscard]] std::size_t size() const { return heap_.empty() ? n_ : heap_.size(); }
  [[nodiscard]] bool empty() const { return size() == 0; }
  [[nodiscard]] const std::array<double, 3> &operator[](std::size_t index) const {
    return heap_.empty() ? inline_[index] : heap_[index];
  }
  [[nodiscard]] const std::array<double, 3> &back() const { return (*this)[size() - 1]; }
  [[nodiscard]] const std::array<double, 3> *begin() const {
    return heap_.empty() ? inline_.data() : heap_.data();
  }
  [[nodiscard]] const std::array<double, 3> *end() const { return begin() + size(); }

 private:
  void copy_live(const FaceVertices &other) {
    const std::uint8_t n = other.heap_.empty() ? other.n_ : 0;
    for (std::uint8_t i = 0; i < n; ++i) {
      inline_[i] = other.inline_[i];
    }
  }

  std::array<std::array<double, 3>, inlineCap> inline_;
  std::uint8_t n_ = 0;
  std::vector<std::array<double, 3>> heap_;
};

/** A face of an ordinary 3D periodic Voronoi cell. */
struct VoronoiFace {
  int neighbour = 0;          //! Cloud index of the face's generator
  std::array<int, 3> shift{}; //! Lattice translation applied to the neighbour
  double area = 0.0;
  FaceVertices vertices; //! Cartesian offsets from the site, outward winding
};

/** A periodic cell in cloud order. Geometry is present only when certified. */
struct VoronoiCell {
  bool certified = false;
  double volume = 0.0;
  double surfaceArea = 0.0;
  std::vector<VoronoiFace> faces;
};

/** Certified cells of one frame as flat columns.
 *  faceOffsets counts vertices. shifts holds three integers per face. */
struct VoronoiPacked {
  bool complete = false;
  std::vector<double> volumes;
  std::vector<double> surfaceAreas;
  std::vector<std::size_t> siteOffsets{0};
  std::vector<double> faceAreas;
  std::vector<int> neighbours;
  std::vector<int> shifts;
  std::vector<std::size_t> faceOffsets{0};
  std::vector<double> vertices;
};

//! The same cells as voronoiCells, stored as one array per column.
//! complete is false unless every cell is certified.
[[nodiscard]] VoronoiPacked voronoiPacked(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff);

//! Ordinary periodic cells with face vertices, image shifts, areas and volumes.
//! The first search, the certificate and the errors are those of
//! voronoiFacetWeights. Two sites at one position throw std::invalid_argument.
[[nodiscard]] std::vector<VoronoiCell> voronoiCells(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff);

/** Facet neighbours and area weights for every particle, with an a
 *  posteriori exactness certificate. candidateCutoff is the radius of the first
 *  search about a site, in angstroms. Zero takes one from the spacing of the
 *  sites, which also replaces a shorter radius and one more than one and a half
 *  times as long. The cells do not depend on it. A negative radius and one that
 *  is not finite leave every cell uncertified. Each periodic image has its own
 *  facet, so the same cloud index can occur more than once, including the site
 *  itself. Sites at one position get the same cell.
 *
 *  Certificate. The cell of particle i clipped against every candidate
 *  within cutoff c is the true Voronoi cell whenever every vertex of the
 *  clipped cell lies within c/2 of i: a particle k beyond the cutoff has
 *  abs(d_k) > c, its bisector plane sits at distance abs(d_k)/2 > c/2 from i, and
 *  a half-space whose boundary is farther than c/2 cannot cut a region
 *  contained in the ball of radius c/2. A vertex farther out is looked up in a
 *  tree of the sites. When some image of a site is nearer to the vertex than i,
 *  the nearest one cuts the cell, and the new vertices are looked up in turn.
 *  The cell is certified when no image is nearer to any of its vertices than i.
 *
 *  Throws std::invalid_argument for a coordinate that is not finite, for a site
 *  too many periods away from the box, and for a box so thin that the search
 *  about a vertex meets more than 2^24 periods of it.
 */
[[nodiscard]] std::vector<VoronoiWeights> voronoiFacetWeights(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff);

//! Steinhardt parameters of degree orderL (3, 4, 6 or 8) with the bond sum
//! weighted by Voronoi facet areas. qlBar averages the weighted q_lm over the
//! particle and its facet neighbours, after Lechner and Dellago.
[[nodiscard]] SteinhardtQl steinhardtQlVoronoi(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff, int orderL);

[[nodiscard]] SteinhardtQl steinhardtQlVoronoi(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<VoronoiWeights> &cells, int orderL);

} // namespace chill

#endif // SEAMS_VORONOI_QLM_H_
