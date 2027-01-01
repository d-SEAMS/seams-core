//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#ifndef SEAMS_SMOOTH_CV_H_
#define SEAMS_SMOOTH_CV_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include <generic.hpp>
#include <mol_sys.hpp>

/** @file smooth_cv.hpp
 *  @brief Differentiable ring, cage and gyration collective variables.
 */

/**
 *  @addtogroup smooth
 *  @{
 */

/** @brief Smooth collective variables on the primitive-ring network.
 *  @details Every bond of the graph carries a weight s(r) from a rational
 *  switching function with a C2 taper to zero at d_max. Every simple cycle
 *  of at most maxRing members in the graph at d_max + skin is a candidate
 *  ring. Each cycle is grown once, from its lowest-index atom, as two
 *  vertex-disjoint paths no longer than half the ring. Its weight is the product
 *  of its bond weights times one factor (1 - W_P) for every shortcut path P,
 *  a simple path between two ring members that is shorter than their
 *  separation around the ring, where W_P is the product of the path's bond
 *  weights. With weights 0 and 1 the rings of weight one are exactly the
 *  shortest-path rings of primitive::ringNetwork.
 *
 *  Every ring weight, ring participation and hexagon-pair term is a fixed
 *  polynomial in the pair weights of the complete graph. A pair outside the
 *  neighbour list has weight zero, and a term that contains a zero bond
 *  weight, or a factor (1 - 0), contributes what it would contribute if the
 *  pair were listed. Those values therefore do not depend on which pairs
 *  beyond d_max the list holds, and they are as smooth as s(r) at every
 *  geometry, including where a bond crosses the list cutoff or a ring
 *  changes primitivity. The gyration values also depend on the unwrapped
 *  positions: they are as smooth only for a compact selection of positive
 *  total weight, and the volume is not differentiable where det G = 0.
 *  A tensor whose smallest eigenvalue is at most kFlatEigenRatio times
 *  its largest is treated as that flat cluster: the volume and its
 *  gradient are 0, including when rounding makes the determinant positive.
 *  The pairwise eigenvalue product is a polynomial in G, so that term
 *  stays smooth on the same flat cluster. Zero total weight returns 0
 *  and a zero gradient. A non-compact selection keeps the minimum-image
 *  placement; its value and gradient stay finite.
 *
 *  Cycles and shortcut paths are simple and no longer than maxRing, so
 *  the work is polynomial in the neighbour count. Each ring is grown
 *  once, from its lowest-index atom, by the Yuan-Cormack split: two
 *  vertex-disjoint paths whose lengths are the two arcs, and neither
 *  path is longer than half the ring. A walk longer than that is not
 *  enumerated. With D the largest degree in the list and
 *  L = floor(maxRing / 2), one root visits at most sum_{k=1}^{L} D^k
 *  path nodes. It stores at most the smaller of the square of that sum
 *  and maxRing^2 times that sum. Passing either throws
 *  std::length_error naming that limit and the root atom. The stored
 *  cycles of the frame hold at most INT_MAX ring atoms, because ring
 *  offsets are int; passing that throws the same way. A complete
 *  graph whose closed-form cycle count, or whose simple-path node count,
 *  exceeds that same budget is refused before the walk. A chord and a
 *  length-2 shortcut are read from the neighbour rows when the ring is
 *  weighed, and are not stored and not charged. A longer shortcut on one
 *  ring throws when it would pass the per-ring visit budget
 *  (maxRing * (maxRing - 1) / 2) * sum_{k=1}^{L-1} D^k steps or that many
 *  paths. Rings and paths are not dropped. A ring count of length 3 to 6
 *  adds the stored ring weights with an ordered compensated sum in double
 *  and rounds once, when the search stores the cycles. That rounding
 *  matches the neighbourhood join and does not depend on long double.
 *  When maxRing is at most 6 and a root or the complete-graph check would
 *  pass its limit, the cycles are not retained and the count is the
 *  bounded neighbourhood join. A ring-atom value, a hexagon-pair value, a
 *  prism-stack value, a cage label, an equatorial count, a ring-weighted
 *  gyration, or a ring-count gradient then throws std::length_error
 *  repeating that refusal, because those need the stored cycles. Above
 *  maxRing 6 the ring limits throw as before, and a ring count walks the
 *  stored cycles. Hexagon pairs are indexed by vertex pair at every
 *  frame size.
 */
namespace smooth {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

//! Largest numerator or denominator exponent. m == 0 means 2n, and 2n
//! must fit under the same limit. A larger exponent is std::invalid_argument
//! and the message names this limit.
inline constexpr int kMaxSwitchExponent = 4096;

//! Smallest gyration eigenvalue, as a fraction of the largest, at and
//! below which the volume and its gradient are 0.
inline constexpr double kFlatEigenRatio = 1e-10;

/** @brief PLUMED RATIONAL switching function times a C2 taper.
 *  @details For x = (r - d0) / r0 the rational part is
 *  (1 - x^n) / (1 - x^m). For m = 2n it simplifies to 1 / (1 + x^n).
 *  The general case uses the ratio of the geometric sums
 *  1 + x + ... + x^(n-1) and 1 + x + ... + x^(m-1), which has no removable
 *  singularity at x = 1, and above x = 1 as y^(m-n) times the same ratio
 *  in y = 1 / x. It is 1 for r at or below d0. The taper is 1 below
 *  dOn, 0 at and beyond dMax, and 1 - u^3 (10 - 15 u + 6 u^2) with
 *  u = (r - dOn) / (dMax - dOn) in between, so the product and its first
 *  two derivatives vanish at dMax. Near d0 the rational part is
 *  1 - x^n + O(x^m), so s is C^(n-1) and not C^n at d0 > 0; at d0 = 0
 *  and n = 1, s of the length of v has a cone at v = 0.
 */
struct RationalSwitch {
  double r0 = 1.0;
  double d0 = 0.0;
  int n = 6;
  int m = 12;
  double dOn = 0.0;
  double dMax = 1.0;

  //! Throws std::invalid_argument unless r0 > 0, n >= 1, m > n,
  //! n and m are at most kMaxSwitchExponent, 0 <= d0 <= dOn < dMax and
  //! every value is finite. m == 0 is read as 2n by makeSwitch before
  //! this check, and 2n must also be at most kMaxSwitchExponent.
  void validate() const;

  //! s(r), finite and not negative; dsdr receives ds/dr, the right derivative
  //! at r = d0. No power of x above 1 is formed, so only dsdr can leave
  //! double range, when r0 or dMax - dOn is near the smallest doubles.
  double operator()(double r, double &dsdr) const;

  //! Pass nullptr when only the value is needed.
  double evaluate(double r, double *dsdr) const;
};

//! Builds and validates a switch. m == 0 selects m = 2n, as in PLUMED,
//! and throws std::invalid_argument when 2n does not fit in an int.
RationalSwitch makeSwitch(double r0, double d0, int n, int m, double dOn,
                          double dMax);

/** @brief Candidate rings, shortcut paths and hexagon pairs of one graph.
 *  @details Fixed between neighbour-list rebuilds.
 *  Prism stacks (::SEAMS_CV_PRISM_STACKS), cage labels
 *  (::SEAMS_CV_CAGE_LABEL) and equatorial counts
 *  (::SEAMS_CV_EQUATOR_COUNT) read these same candidates.
 *  The skin guarantee of seams_cv_rebuild() covers them.
 *  Edge e joins edges[e][0] < edges[e][1].
 *  Ring k lists its members in
 *  ringAtoms[ringOff[k] .. ringOff[k + 1]], in cycle order from its lowest
 *  index toward the lesser of that member's ring neighbours, and the edge
 *  from member t to member t + 1 (cyclically) in ringEdges at the same
 *  offsets. Shortcut paths are not stored. A chord and a length-2 path are
 *  read from the neighbour rows when the ring is weighed. A longer shortcut
 *  is walked under that ring's degree-and-ring budget.
 */
struct Topology {
  int nAtoms = 0;
  int maxRing = 0;
  std::vector<std::array<int, 2>> edges;
  std::vector<int> adjOff;
  std::vector<int> adjAtom;
  std::vector<int> adjEdge;
  std::vector<int> ringOff{0};
  std::vector<int> ringAtoms;
  std::vector<int> ringEdges;

  /** @brief Two vertex-disjoint candidate hexagons a < b that may pass the
   *  HC basal test. bond[6 * i + j] is the edge between member i of a and
   *  member j of b, or -1 when the pair is not in the graph. */
  struct HexPair {
    int a = 0;
    int b = 0;
    std::array<int, 36> bond{};
  };
  std::vector<HexPair> hexPairs;

  //! The ring search would have passed its step or ring limit and maxRing
  //! is at most 6, so no cycle is stored. Ring counts are the sum over
  //! every simple cycle. ringCount() is 0.
  bool summed = false;

  //! The length_error text from the search that set summed, including the
  //! limit and, when the walk had started, the root atom.
  std::string refusal;

  //! Path-node budget of one root, sum of D^k for k = 1 .. floor(maxRing/2),
  //! and the most nodes any root visited. ringBudget is the smaller of that
  //! sum squared and maxRing^2 times that sum.
  std::int64_t stepBudget = 0;
  std::int64_t maxRootSteps = 0;
  int maxRootStepAtom = -1;
  std::int64_t ringBudget = 0;
  int maxRootRings = 0;
  int maxRootRingAtom = -1;

  [[nodiscard]] int ringCount() const { return static_cast<int>(ringOff.size()) - 1; }
  [[nodiscard]] int ringSize(int k) const {
    return ringOff[static_cast<std::size_t>(k) + 1] - ringOff[static_cast<std::size_t>(k)];
  }
  //! Test each bond. A product of nonzero weights can underflow to zero.
  [[nodiscard]] bool ringBondsOpen(int r, const std::vector<double> &s) const {
    const auto k = static_cast<std::size_t>(r);
    for (int t = ringOff[k]; t < ringOff[k + 1]; ++t) {
      const auto e = static_cast<std::size_t>(ringEdges[static_cast<std::size_t>(t)]);
      if (s[e] == 0.0) {
        return false;
      }
    }
    return true;
  }
  //! Edge id of the pair (i, j), or -1
  [[nodiscard]] int edgeOf(int i, int j) const;
};

//! Topology of a graph given as rows by index, each row starting with the
//! vertex itself (the layout of primitive::ringNetwork). The rows must be
//! symmetric. Throws std::invalid_argument for maxRing outside 3 .. 10.
//! Throws std::length_error, naming the limit, when a longer shortcut
//! search exceeds its per-ring budget, or when a root would pass the
//! degree-and-ring path or cycle budget, or a complete graph would pass
//! that budget, and maxRing is above 6. With maxRing at most 6 that
//! ring-search overflow returns the neighbour graph with summed set, no
//! cycles stored, and refusal set to the search message.
Topology buildTopology(const std::vector<std::vector<int>> &rows, int maxRing);

//! Hexagon pairs whose rings have no zero bond, indexed by vertex pair.
//! s is one weight per edge, in edge order.
std::vector<Topology::HexPair> hexPairsOf(const Topology &topo, const std::vector<double> &s);

//! Replaces topo.hexPairs with hexPairsOf(topo, s).
void indexHexPairs(Topology &topo, const std::vector<double> &s);

//! Ring weights for bond weights s, one per edge
std::vector<double> ringWeights(const Topology &topo, const std::vector<double> &s);

//! Adds d(sum_k wbar[k] w[k]) / ds to sbar
void ringWeightsAdjoint(const Topology &topo, const std::vector<double> &s,
                        const std::vector<double> &wbar, std::vector<double> &sbar);

//! Soft count of hexagon pairs that pass the HC basal test, from bond
//! weights s and ring weights w. With sbar and wbar non-null the adjoint of
//! the count is added to them.
double hexBasalPairs(const Topology &topo, const std::vector<double> &s,
                     const std::vector<double> &w, std::vector<double> *sbar,
                     std::vector<double> *wbar);

/** @brief One-way and either-way soft HC basal tests of a hexagon pair.
 *  @details fwd and rev are basalSoft of each orientation. either is
 *  1 - (1 - fwd) * (1 - rev). The 36 derivatives are with respect to the
 *  pair's bond weights, in HexPair::bond order. */
struct BasalDirs {
  double fwd = 0.0;
  double rev = 0.0;
  double either = 0.0;
  std::array<double, 36> dfwd{};
  std::array<double, 36> drev{};
  std::array<double, 36> deither{};
};

BasalDirs basalDirections(const Topology::HexPair &pair, const std::vector<double> &s);

//! Soft ring participation of every atom: 1 - prod (1 - w_k) over the
//! candidate rings through the atom whose size is size (0 is every size)
std::vector<double> ringParticipation(const Topology &topo, const std::vector<double> &w,
                                      int size);

//! Adds d(sum_i pbar[i] p[i]) / dw to wbar
void ringParticipationAdjoint(const Topology &topo, const std::vector<double> &w, int size,
                              const std::vector<double> &pbar, std::vector<double> &wbar);

/** @brief The collective variables of one frame, with their gradients.
 *  @details The first three are as smooth as the switch; see the namespace
 *  notes for the gyration kinds. A state is as smooth as its clauses. */
enum class Kind {
  RingCount = 0,
  RingAtoms = 1,
  HexBasalPairs = 2,
  GyrationRg2 = 3,
  GyrationVolume = 4,
  State = 5,
  GyrationE2 = 6,
  PrismStacks = 7,
  CageLabel = 8,
  EquatorCount = 9
};

/** @brief Switch, candidate topology, rebuild reference and state clauses.
 *  @details rebuild() lists the selected atoms within dMax + skin with
 *  linkcell and fixes the candidate topology. value() equals the value
 *  after a fresh rebuild (for the gyration kinds, of a compact selection)
 *  while no selected atom has moved more than skin / 2 from its position
 *  at the rebuild, the cell is unchanged, and every atom type is the type
 *  recorded at the rebuild. stale() reports when that fails. Any type
 *  change marks the selection stale so the next rebuild filters again.
 */
class Workspace {
public:
  Workspace(const RationalSwitch &sw, int maxRing);

  //! Lists the graph and builds the topology. selected holds frame
  //! indices, ascending and unique. Throws std::invalid_argument when the
  //! cell has no volume or dMax + skin is not below half its narrowest
  //! width. Throws std::length_error, naming the limit, when the ring or
  //! shortcut search exceeds its documented budget and the cycles cannot
  //! be summed (maxRing above 6, or a shortcut limit). Records every atom
  //! type so a later type change makes stale() true.
  void rebuild(const Cloud &cloud, std::vector<int> selected, double skin);

  [[nodiscard]] bool built() const { return built_; }
  [[nodiscard]] bool stale(const Cloud &cloud) const;
  [[nodiscard]] const Topology &topology() const { return topo_; }

  //! Hexagon pairs for the current bond weights. Reads the index when its
  //! zero pattern is current and otherwise counts without storing, so it
  //! does not write the workspace.
  [[nodiscard]] std::size_t hexPairCount() const;
  [[nodiscard]] const RationalSwitch &switching() const { return sw_; }
  [[nodiscard]] int maxRing() const { return maxRing_; }
  [[nodiscard]] int stateCount() const { return static_cast<int>(states_.size()); }

  //! Throws std::invalid_argument when kind and arg do not name a variable
  //! of this workspace.
  void checkKind(Kind kind, int arg) const;

  //! Builds the cage index from an explicit neighbour list. Each row starts
  //! with its own atom index and then lists the neighbours. An equatorial
  //! chain is kept only when its seven hexagons span 14 atoms.
  void indexNeighbourRows(const std::vector<std::vector<int>> &rows);

  //! Value of one variable. With grad non-null, 3 * cloud.nop entries of
  //! d value / d x are written, zero for unselected atoms. Throws
  //! std::range_error, writing nothing, when the value or a gradient entry
  //! is not finite.
  double value(const Cloud &cloud, Kind kind, int arg, double *grad);

  //! Appends a factor to state `state` (state == stateCount() opens a new
  //! state). The factor is sigma((v - threshold) / width) when above is
  //! true and 1 - sigma(...) otherwise, sigma the logistic function. With
  //! kind State and width 0 the factor is chi_arg or 1 - chi_arg.
  void addClause(int state, Kind kind, int arg, double threshold, double width, bool above);

  //! chi of every state; with grad non-null, stateCount() rows of
  //! 3 * cloud.nop entries. Throws std::range_error, writing nothing, when
  //! a chi or a gradient entry is not finite.
  void states(const Cloud &cloud, double *chi, double *grad);

private:
  struct Clause {
    Kind kind;
    int arg;
    double threshold;
    double width;
    bool above;
  };

  using Coordinates = std::vector<std::array<double, 3>>;
  enum class Bonds { Images, Weights, Gradients };
  void prepareEdges(const Cloud &cloud, Bonds need);
  Coordinates unwrap(const Cloud &cloud) const;
  void refreshHexPairs();
  struct Evaluation;
  double channel(const Cloud &cloud, Kind kind, int arg, std::vector<double> *grad,
                 Evaluation &frame);
  void moments(Evaluation &frame, int arg) const;
  double gyration(Evaluation &frame, Kind kind, int arg, std::vector<double> *grad) const;
  void stateValues(const Cloud &cloud, std::vector<double> &chi,
                   std::vector<std::vector<double>> *grads);
  void edgesToAtoms(const std::vector<double> &sbar, std::vector<double> &grad) const;
  void ensurePrisms();
  void ensureChains();
  double cageValue(Kind kind, int arg, const std::vector<double> &w, std::vector<double> *sbar,
                   std::vector<double> *wbar);

  // The indexes share the same key, one byte per bond. They can be
  // rebuilt at different frames, so each records its own copy.
  using ZeroPattern = std::vector<char>;
  static bool zeroPatternMatches(const ZeroPattern &key, const std::vector<double> &weights) {
    if (key.size() != weights.size()) {
      return false;
    }
    for (std::size_t e = 0; e < weights.size(); ++e) {
      if ((key[e] != 0) != (weights[e] == 0.0)) {
        return false;
      }
    }
    return true;
  }

  static void storeZeroPattern(ZeroPattern &key, const std::vector<double> &weights) {
    key.resize(weights.size());
    for (std::size_t e = 0; e < weights.size(); ++e) {
      key[e] = weights[e] == 0.0;
    }
  }

  struct CageIndex {
    bool prismsReady = false;
    //! Zero/nonzero pattern of the bond weights the prisms were built from.
    //! A ring with a zero bond is left out. The list is built again when
    //! that pattern changes, not when a nonzero weight changes.
    ZeroPattern prismsAt;
    bool chainsReady = false;
    struct Prism {
      int a = 0;
      int b = 0;
      int n = 0;
      std::array<int, 100> bond{};
    };
    std::vector<Prism> prisms;
    //! pair is an index into Topology::hexPairs. prism < 0 is the basal
    //! mark (factor w_a w_b either). Otherwise the factor is
    //! w_a w_b dir(dir) w_prism, dir 0 forward and 1 reversed.
    struct Contrib {
      int pair = 0;
      int dir = 0;
      int prism = -1;
    };
    std::vector<int> contribOff;
    std::vector<Contrib> contribs;
    struct Chain {
      int equator = 0;
      int peri[6]{};
    };
    std::vector<int> chainOff;
    std::vector<Chain> chains;
    //! Zero/nonzero pattern of the bond weights the chains were built from.
    //! A bond that is 0 has a zero derivative at dMax, so a chain through
    //! that bond is left out until the pattern changes and the chains are
    //! built again.
    ZeroPattern chainsAt;
    //! Chains whose equator or a peripheral is this ring.
    std::vector<int> touchOff;
    std::vector<int> touch;
    //! Rings through each atom, built with the chains.
    std::vector<int> atomOff;
    std::vector<int> atomRings;
    //! Basal tests of the current bond weights. Reused until the weights change.
    bool basalReady = false;
    std::vector<BasalDirs> basal;
    std::vector<double> basalAt;
  };

  RationalSwitch sw_;
  int maxRing_ = 6;
  bool built_ = false;
  Topology topo_;
  std::vector<int> selected_;
  std::vector<double> reference_;
  std::vector<int> types_;
  gen::FracBox cell_;
  double skin_ = 0.0;
  std::vector<std::vector<Clause>> states_;
  std::vector<double> s_; // empty for a frame evaluated with unit weights alone
  ZeroPattern hexZero_;
  std::vector<double> ds_;
  std::vector<std::array<double, 3>> unit_;
  std::vector<double> edgeRow_; // start points, displacements and radii in edge order
  bool sumsReady_ = false;
  std::vector<double> sumBy_;
  std::vector<double> sumAt_;
  CageIndex cage_;
};

} // namespace smooth

/** @} */
#endif // SEAMS_SMOOTH_CV_H_
