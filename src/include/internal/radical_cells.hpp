//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#ifndef SEAMS_RADICAL_CELLS_H_
#define SEAMS_RADICAL_CELLS_H_

#include <mol_sys.hpp>
#include <voronoi_qlm.hpp>

#include <span>
#include <vector>

/** @file radical_cells.hpp
 *  @brief Periodic cells of sites that have a radius each.
 */

namespace chill {

/** Radical (power) cells of a periodic frame, one radius per site.
 *
 *  A point belongs to the site or image with the least power, the squared
 *  distance to it less its squared radius. The plane between site i and an image
 *  k at the distance D is perpendicular to the line through both and cuts it at
 *
 *      p = (D^2 + r_i^2 - r_k^2) / (2 D)
 *
 *  from i, so the larger of two sites takes the larger part. p is negative when
 *  i lies in the cell of k. A site can own no point at all: its row is then
 *  empty and its volume zero. Equal radii give the ordinary cells, and only the
 *  differences of the squared radii count.
 *
 *  Certificate. Each cell starts as the lattice's own Voronoi cell, and a first
 *  search cuts it by the images near the site. What it leaves is the cell when
 *  each of its corners belongs to the site. An image can take a corner at the
 *  distance R from the site only when it is nearer to the corner than
 *  sqrt(R^2 + w), with w = r_max^2 - r_i^2. Of the images of one site the nearest
 *  to the corner has the least power, and it is no farther from it than the
 *  covering radius C of the lattice, so none beyond C has to be asked for. A
 *  corner is certain when the first search, of radius S, holds every image that
 *  could take it: when R + sqrt(R^2 + w) or R + C is no more than S. For any
 *  other corner the image with the least power there is looked up. When it takes
 *  the corner its plane cuts the cell, and the new corners are looked up in turn.
 *  The cell is complete when it keeps every corner.
 *
 *  seedRadius is the radius S of the first search. Zero takes one from the
 *  spacing of the sites near each site, and a radius of more than twice that is
 *  cut to it. The cells do not depend on it.
 *
 *  Faces come in the order of the neighbour, then of the lattice shift. Two
 *  sites share a position when they, or an image of one, are no farther apart
 *  than the rounding of the coordinates. The smaller of them has no cell. When
 *  their radii are equal there is no plane between them, and the call throws
 *  std::invalid_argument, as it does for an open box, for one so thin that the
 *  search about a corner meets more than 2^24 periods of it, for a coordinate
 *  that is not finite and for radii that are negative, not finite or not one per
 *  site.
 *  `complete` is false when rounding left a cell that cannot be closed.
 */
[[nodiscard]] VoronoiPacked radicalCells(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    std::span<const double> radii, double seedRadius = 0.0);

/** Facet neighbours and area weights of the finished cells of a frame, ordinary
 *  or radical, for chill::steinhardtQlVoronoi.
 *
 *  A weight is the area of the face over the surface of the cell, and a
 *  displacement points from the image of the neighbour to the site. A site
 *  without a cell has no facet. Throws std::invalid_argument when the cells are
 *  incomplete or not one per site of the frame.
 */
[[nodiscard]] std::vector<VoronoiWeights> facetWeights(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, const VoronoiPacked &cells);

} // namespace chill

#endif // SEAMS_RADICAL_CELLS_H_
