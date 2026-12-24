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

#ifndef SEAMS_FRANZBLAU_H_
#define SEAMS_FRANZBLAU_H_

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <cage.hpp>
#include <mol_sys.hpp>
#include <seams_input.hpp>
#include <seams_output.hpp>

/** @file franzblau.hpp
 *    @brief File for generating shortest-path rings according to the Franzblau
 *   algorithm.
 */

/**
 *  @addtogroup primitive
 *  @{
 */

/** @brief Functions for generating primitive rings.
 *         This namespace contains struct definitions and functions that are
 * used for generating primitive (shortest-path) rings (directed cyclic graphs).
 *
 * The Vertex object is a collection of elements for each point, required for
 * graph traversal. The Graph object is an object for the whole frame,
 * containing the information of all vertices, and a row-ordered vector of
 * vector of the rings generated.
 *
 * The <a
 * href="https://journals.aps.org/prb/pdf/10.1103/PhysRevB.44.4925">Franzblau
 * shortest-path criterion</a> has been used. The SP (shortest-path) criterion
 * is midway between the least restrictive and most restrictive criteria in the
 * hierarchy.
 *
 * The following is the procedure for finding primitive rings:
 *
 * 1. All possible rings (including non-SP) rings are found, in the
 * primitive::countAllRingsFromIndex function, using the <a
 * href="https://www.math.upenn.edu/~wilf/website/CombinatorialAlgorithms.pdf">backtracking
 * algorithm</a>. This is a recursive algorithm.
 *
 * 2. The non-SP rings are then removed from the list of all rings, using the
 * Franzblau shortest path criterion (primitive::removeNonSPrings), answered
 * by a hop-bounded breadth-first sweep per vertex.
 *
 *   ### Changelog ###
 *
 *  - Amrita Goswami [amrita16thaug646@gmail.com]; date modified: Nov 14, 2019
 *  - Rohit Goswami [rog32@hi.is]; date modified: Mar 20, 2021
 */

namespace primitive {

//! A simple undirected cycle needs at least three distinct vertices.
inline constexpr int minimumRingSize = 3;

/** @struct Vertex
 * @brief This is a collection of elements, for each point, required for graph
 * traversal.
 *
 * Contains specifically the members:
 * - @b atomIndex : This is the index according to the PointCloud.
 * - @b neighListIndex : A vector of indices (not IDs) of the neighboring
 * vertices.
 * - @b inGraph : Bool qualifier, which is true by default. Setting it to
 * false removes the vertex from the graph.
 */
struct Vertex {
  int atomIndex;                   //! This is the index according to pointCloud
  std::vector<int> neighListIndex; //! Contains the INDICES (not the atomIDs)
                                   //! of the neighbouring vertices
  bool inGraph =
      true; //! True by default. Setting it to false removes it from the graph
};

/*! @struct Graph
 * @brief This is a per-frame object, containing all the vertices for the
 * particular frame, along with the vector of rings generated.
 *
 * Contains specifically the members:
 * - @b pts : Collection of vertices. The index of each should be the index
 * according to the PointCloud.
 * - @b rings : A row-ordered vector of vectors for the rings generated,
 * containing the indices (not IDs) of each member of the rings.
 */
struct Graph {
  std::vector<Vertex> pts; //! Collection of vertices. The index of each should
                           //! be the same as that in pointCloud
  std::vector<std::vector<int>>
      rings; //! List of all the rings (of every size) found
};

//! Returns a vector of vectors containing the rings (of all sizes), by atom
//! index, given the neighbour list also by index (preferably the
//! hydrogen-bonded neighbour list). Each ring starts at its lowest-indexed
//! member and runs toward the lesser of that member's ring neighbours, and
//! the rings are sorted lexicographically.
//! Above 60 million rings the vector list is not built.
//! The call then throws std::bad_alloc.
//! The store-path list is separate from the C API census limit.
//! The C API census limit stays 50 million.
//! The 432-atom bcc cell at 2.75 A has 51332472 rings.
//! That list is stored.
//! forEachRing visits the same rings, one source at a time.
std::vector<std::vector<int>> ringNetwork(const std::vector<std::vector<int>> &nList,
                                          int maxDepth);

//! Per-atom primitive-ring counts, without storing the rings.
//! `counts[atom * (maxDepth + 1) + size]` is how many rings of that size
//! contain the atom.
std::vector<int> atomRingSizeCounts(const std::vector<std::vector<int>> &nList,
                                    int maxDepth);

//! Primitive rings whose size is at least @a minDepth and at most
//! @a maxDepth. ringNetwork(nList, maxDepth) is minDepth 3. A separate
//! name keeps ringNetwork(nList, maxDepth, {}) the empty source mask.
std::vector<std::vector<int>> ringNetworkMinSize(const std::vector<std::vector<int>> &nList,
                                                 int maxDepth, int minDepth);

//! Which adjacency the ring search packs before it walks. Auto uses one
//! sorted array per row: a single pass on one thread, a team on several.
//! Vectors keeps a std::vector per atom. Packed forces the array even
//! when the team has one thread. The ring set does not depend on the choice.
enum class RingRows { Auto, Vectors, Packed };

std::vector<std::vector<int>> ringNetwork(const std::vector<std::vector<int>> &nList,
                                          int maxDepth, RingRows rows);

//! The rings ringNetwork returns whose lowest-indexed member is flagged in
//! @a sources (by index; empty flags every vertex), in the same order
std::vector<std::vector<int>> ringNetwork(const std::vector<std::vector<int>> &nList,
                                          int maxDepth,
                                          const std::vector<char> &sources);

//! Rings of a CSR neighbour graph. `cols[offsets[i] .. offsets[i + 1]]`
//! are the neighbours of vertex i, with no self entry. The ring set is
//! the one ringNetwork returns for those rows with the vertex written
//! in front of each row.
std::vector<std::vector<int>> ringNetwork(const std::vector<int> &offsets,
                                          const std::vector<int> &cols, int maxDepth,
                                          const std::vector<char> &sources = {});

//! Primitive rings of a CSR graph from @a minDepth to @a maxDepth.
//! ringNetwork(offsets, cols, maxDepth) uses minDepth 3.
std::vector<std::vector<int>>
ringNetworkMinSize(const std::vector<int> &offsets,
                   const std::vector<int> &cols, int maxDepth, int minDepth);

//! Primitive rings of an explicit caller graph after converting every
//! directed edge to one undirected edge. Self edges and duplicate columns are
//! ignored. Throws std::invalid_argument for malformed CSR or an out-of-range
//! column. The search itself is ringNetwork(offsets, cols, maxDepth).
std::vector<std::vector<int>>
ringNetworkSymmetrized(const std::vector<int> &offsets,
                       const std::vector<int> &cols, int maxDepth);

//! Histogram of a ring list. counts[s] is the number of size-s rings.
//! The returned vector has maxDepth + 1 entries.
[[nodiscard]] std::vector<int>
ringSizeHistogram(const std::vector<std::vector<int>> &rings, int maxDepth);

//! Ring sizes of the same search as ringNetwork(offsets, cols, maxDepth).
//! counts[s] is the number of primitive rings of size s, for s below
//! countsLen. The rings themselves are not gathered.
void ringSizeCounts(const std::vector<int> &offsets, const std::vector<int> &cols,
                    int maxDepth, int *counts, int countsLen);

//! Visits every primitive ring of the CSR graph in the exact order
//! ringNetwork(offsets, cols, maxDepth) returns them, one source at a time,
//! without materializing the frame's ring list.
void forEachRing(const std::vector<int> &offsets, const std::vector<int> &cols,
                 int maxDepth, void (*visitor)(const int *ring, int len, void *ctx),
                 void *ctx);

//! The same counts as ringNetwork(nList, maxDepth). The returned vector has
//! maxDepth + 1 entries and the rings themselves are not gathered.
[[nodiscard]] std::vector<int>
ringCensusCounts(const std::vector<std::vector<int>> &nList, int maxDepth);

//! The same ring set, built with a bounded ball at every vertex and a
//! primitivity test of every pair. ringNetwork leaves that table out when
//! the largest ring is at most 7, because a strict shortcut is then a walk
//! of at most two edges. The timing harness compares the two.
std::vector<std::vector<int>>
ringNetworkBalls(const std::vector<std::vector<int>> &nList, int maxDepth);

//! 0 when the last ringNetwork call answered every primitivity query from
//! the adjacency rows, 1 when it filled the sorted pair table, 2 when it
//! filled the occupancy bitset of a radius-4 ball, 3 when a radius-2 pair
//! table answers distance 4 by a meet in the middle. Rings of size at most
//! 7 report 0. Rings of size 8 and 9 report 1. Rings of size 10 report 3.
//! ringNetworkBalls always reports 1.
[[nodiscard]] int lastRingSearchUsedBalls();

//! Creates a graph object and fills it with the information from a neighbour
//! list and pointCloud created before. NOTE: the neighbourListIndex contains
//! the indices and NOT the atom IDs as in the neighbour list
Graph populateGraphFromNListID(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &neighHbondList);

//! Creates a graph object and fills it with the information from a neighbour
//! list of INDICES NOT ATOM IDs created before. NOTE: the neighbourListIndex
//! contains the indices and NOT the atom IDs as in the neighbour list
Graph populateGraphFromIndices(const std::vector<std::vector<int>> &nList);

//! Re-fills the neighbour lists of a graph object from a neighbour
//! list of INDICES NOT ATOM IDs created before. NOTE: the neighbourListIndex
//! contains the indices and NOT the atom IDs as in the neighbour list
void restoreEdgesFromIndices(Graph &fullGraph,
                             const std::vector<std::vector<int>> &nList);

//! Creates a vector of vectors of all possible rings
Graph countAllRingsFromIndex(const std::vector<std::vector<int>> &neighHbondList,
                             int maxDepth);

//! maxSteps == 0 and maxRings == 0 do not stop the search. A positive
//! budget throws std::length_error once that many visits or rings are
//! reached, and the message names the limit.
struct RingSearchBudget {
  std::int64_t maxSteps = 0;
  int maxRings = 0;
};

//! countAllRingsFromIndex stopped by a visit and ring budget. A separate
//! name keeps countAllRingsFromIndex(neighHbondList, maxDepth) the
//! two-argument function.
Graph countAllRingsFromIndexWithin(
    const std::vector<std::vector<int>> &neighHbondList, int maxDepth,
    const RingSearchBudget &budget);

//! Removes the non-SP rings, using the Franzblau shortest path criterion
void removeNonSPrings(Graph &fullGraph);

//! Main function that searches for all rings
[[nodiscard]] int findRings(Graph &fullGraph, int v, std::vector<int> &visited, int maxDepth,
              int depth, int root = -1);

//! Calculates the shortest path
[[nodiscard]] int shortestPath(Graph &fullGraph, int v, int goal, std::vector<int> &path,
                 std::vector<int> &visited, int maxDepth, int depth = 1);

//! Function for clearing vectors in Graph after multiple usage
Graph clearGraph(Graph &currentGraph);


/** @class primitive::RingUpdater
 * @brief Exact frame-to-frame maintenance of the primitive ring network.
 * @details Consecutive trajectory frames share almost all of their bond
 *  topology. A ring of at most maxDepth members can appear or vanish between
 *  frames only if it passes within (maxDepth/2 - 2)/2 bonds of a vertex
 *  whose neighbour row changed, which is on the ring itself up to maxDepth
 *  7. On a new frame the stored rings that meet that set are dropped and the
 *  rings through it are enumerated afresh. The output equals ringNetwork
 *  element by element, at a cost that scales with the number of changed
 *  rows rather than with system size.
 */
class RingUpdater {
public:
  explicit RingUpdater(int maxDepth);
  ~RingUpdater();
  RingUpdater(RingUpdater &&) noexcept;
  RingUpdater &operator=(RingUpdater &&) noexcept;
  RingUpdater(const RingUpdater &) = delete;
  RingUpdater &operator=(const RingUpdater &) = delete;

  //! Primitive rings for this frame's neighbour list (row-ordered, by index,
  //! first element of each row the vertex itself)
  const std::vector<std::vector<int>> &
  update(const std::vector<std::vector<int>> &nList);

  //! Vertices the last update enumerated rings through; the full vertex
  //! count on a whole-frame pass, zero when nothing changed
  [[nodiscard]] int lastRecomputedSources() const;

  //! Vertices whose bounded balls were rebuilt on the last update
  [[nodiscard]] int lastBallsRefreshed() const;

  //! Undirected bonds whose endpoints differ from the previous frame.
  //! Zero on the first frame and when the bond set is unchanged. The
  //! fraction below is this count divided by the molecule count, maintained
  //! while the rows are compared and readable in constant time afterwards.
  [[nodiscard]] int lastChangedBonds() const;

  //! Changed bonds per molecule on the last update.
  [[nodiscard]] double lastChangedBondFraction() const;

  //! Kept for callers that used to force a whole-frame pass. The update
  //! enumerates the sources in T and no others, so a whole-frame pass
  //! happens only when T is every vertex. The stored fraction does not
  //! replace that search. The result equals a rebuild at every fraction.
  void setFullPassFraction(double fraction);

  //! Kept for callers that used to force a whole-frame pass from the
  //! changed-bond rate. The default is negative. The rate does not
  //! replace the search of T.
  void setBondCrossover(double changedBondsPerMolecule);

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

struct RingSearchSplit {
  double balls_ms = 0;
  double enumerate_ms = 0;
  double merge_ms = 0;
  double adj_ms = 0;
  double ball_count_ms = 0;
  double ball_fill_ms = 0;
};

//! Balls, source enumeration and the gather from the last ringNetwork call.
[[nodiscard]] RingSearchSplit lastRingSearchSplit();

//! When set, ringNetwork records the primitive-test time in the split.
void setPhaseTiming(bool on);

//! Primitive-test milliseconds from the last timed ringNetwork, then zero.
double takePrimitiveMs();

//! When non-null, ringNetwork adds each source's enumeration time, in
//! microseconds, at that source's index. The buffer must hold one entry
//! per neighbour-list row. A null buffer skips the clock.
void setSourceWork(double *microseconds);

} // namespace primitive

/** @} */
#endif // SEAMS_FRANZBLAU_H_
