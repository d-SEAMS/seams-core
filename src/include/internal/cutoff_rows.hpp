// SPDX-License-Identifier: MIT
#pragma once

#include <generic.hpp>
#include <mol_sys.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

// The two searches behind the rows of a cutoff list (nneigh::orthoFullCsr and
// the lists by atom ID). Both give the same rows. This header is not installed.
namespace seams::rows {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

//! The bin edge for a linkcell search out to @a reach over @a points spread in
//! @a volume. Zero leaves the choice to linkcell. It follows the cutoff alone,
//! so a short one in a large or nearly empty box makes more bins than there are
//! points, up to the number at which linkcell refuses the search. There the
//! edge is the one that gives four bins for each point.
inline double binEdge(double volume, std::size_t points, double reach) {
  constexpr double kBinsPerPoint = 4.0;
  constexpr double kMostBins = 0x1p23; // linkcell takes twice as many
  const double bins =
      std::clamp(kBinsPerPoint * static_cast<double>(points), 1.0, kMostBins);
  const double edge = std::cbrt(volume / bins);
  return std::isfinite(edge) && edge > reach ? edge : 0.0;
}

//! Does the cutoff take every pair of points in the cell? Some image of any
//! pair lies within half an edge along c, then b, then a.
inline bool takesAll(const gen::FracBox &box, double rcutoff) {
  return rcutoff > 0.5 * std::hypot(box.lx, box.ly, box.lz) * (1.0 + 0x1p-48);
}

//! Can the frame have a cutoff list? It takes three edges or a tilted cell,
//! every edge positive, and a positive cutoff.
inline bool usable(const Cloud &cloud, const gen::FracBox &box,
                   double rcutoff) {
  return cloud.nop >= 0 && rcutoff > 0.0 && box.ok &&
         (box.triclinic || cloud.box.size() == 3);
}

//! Is the engine's own walk the search to begin with? It takes less to set up
//! than linkcell and more for each pair, which comes out even at about nine
//! neighbours for each atom. @a row is their number when the atoms are spread
//! evenly over the cell. Where an edge holds less than two cells the walk would
//! have to be done twice.
inline bool walkFirst(const gen::FracBox &box, double rcutoff, double row) {
  return box.halfMin > rcutoff && row <= 9.0;
}

//! What a search came to. Listed: the rows. Refused: no search lists the frame,
//! because of its box, the cutoff, an atom that is not in the cloud, or more
//! pairs than a 32-bit offset counts. Unfinished: this one does not.
enum class Outcome { Listed, Refused, Unfinished };

//! The rows from the engine's own walk over a grid of cells one cutoff wide,
//! as nneigh::orthoFullCsr describes them. One walk finds them where every edge
//! holds two cells or more and no atom has more than 47 neighbours. Any other
//! frame takes a second one, unless @a again is false: the walk is then left
//! Unfinished as soon as it meets such a frame or such an atom. More than
//! @a most pairs are refused, after they have been counted.
Outcome walked(const Cloud &yCloud, const std::vector<int> *subset,
               double rcutoff, std::vector<int> &offsets,
               std::vector<int> &cols, bool half, bool branchy = false,
               bool again = true, int most = std::numeric_limits<int>::max());

//! An estimate of the pairs within the cutoff, which tells whether they may be
//! too many for a 32-bit offset. It takes every pair of atoms in one cell or in
//! two that touch, and so comes out several times too high for atoms spread
//! evenly over the box. It looks at one atom in 500, the same ones in every
//! call. Near that limit they give the number within about a tenth. Far below
//! it they may hold no pair at all. @a mask marks the atoms of the list. An
//! empty one takes them all.
double pairEstimate(const Cloud &yCloud, const gen::FracBox &box,
                    double rcutoff, const std::vector<int> &mask, bool half);

//! The same rows from linkcell, or from no search at all where the cutoff takes
//! every pair. Unfinished for a cutoff that is not finite, for a frame that
//! linkcell refuses, and for one that seems to hold more pairs than a 32-bit
//! offset counts: linkcell would keep them all in memory before it adds them
//! up, and it counts out to the far edge of the rounding band.
Outcome searched(const Cloud &yCloud, const std::vector<int> *subset,
                 double rcutoff, std::vector<int> &offsets,
                 std::vector<int> &cols, bool half);

} // namespace seams::rows
