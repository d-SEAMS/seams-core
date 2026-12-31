// SPDX-License-Identifier: MIT
#pragma once

#include <mol_sys.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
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

//! What a walk came to: no list, the rows, or a row too long for the slots that
//! one walk keeps beside each atom.
enum class Walk { Refused, Listed, LongRow };

//! The rows from the engine's own walk over a grid of cells one cutoff wide,
//! as nneigh::orthoFullCsr describes them. One walk finds rows that fit the
//! slots beside each atom. For a longer row it has to walk again, or it stops
//! there when @a again is false, without a list.
Walk walked(const Cloud &yCloud, const std::vector<int> *subset, double rcutoff,
            std::vector<int> &offsets, std::vector<int> &cols, bool half, bool branchy = false,
            bool again = true);

//! The same rows from linkcell, or from no search at all where the cutoff takes
//! every pair. False where linkcell refuses the frame, and for a subset that
//! names an atom twice or one that is not in the cloud.
bool searched(const Cloud &yCloud, const std::vector<int> *subset, double rcutoff,
              std::vector<int> &offsets, std::vector<int> &cols, bool half);

} // namespace seams::rows
