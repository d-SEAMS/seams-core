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

#include <cluster.hpp>
#include <cluster_rows.hpp>
#include <algorithm>
#include <iostream>
#include <periodic_rows.hpp>
#include <seams_output.hpp>
#include <utility>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

void buildStoddardList(const Cloud &yCloud,
                       const std::vector<std::vector<int>> &nList,
                       const std::vector<bool> &mask,
                       std::vector<int> &linkedList) {
  linkedList.assign(static_cast<std::size_t>(yCloud.nop), -1);
  for (int iatom = 0; iatom < yCloud.nop; iatom++) {
    if (iatom >= static_cast<int>(mask.size()) ||
        !mask[static_cast<std::size_t>(iatom)] ||
        !yCloud.pts[static_cast<std::size_t>(iatom)].inSlice) {
      continue;
    }
    linkedList[static_cast<std::size_t>(iatom)] = iatom;
  }
  for (int i = 0; i < yCloud.nop - 1; i++) {
    if (linkedList[static_cast<std::size_t>(i)] == -1) {
      continue;
    }
    if (linkedList[static_cast<std::size_t>(i)] != i) {
      continue;
    }
    int j = i;
    do {
      for (int k = i + 1; k < yCloud.nop; k++) {
        if (k >= static_cast<int>(mask.size()) ||
            !mask[static_cast<std::size_t>(k)]) {
          continue;
        }
        if (linkedList[static_cast<std::size_t>(k)] != k) {
          continue;
        }
        const int kAtomID = yCloud.pts[static_cast<std::size_t>(k)].atomID;
        if (j < 0 || j >= static_cast<int>(nList.size()) ||
            nList[static_cast<std::size_t>(j)].size() < 2) {
          continue;
        }
        auto it = std::find(nList[static_cast<std::size_t>(j)].begin() + 1,
                            nList[static_cast<std::size_t>(j)].end(), kAtomID);
        if (it != nList[static_cast<std::size_t>(j)].end()) {
          const int temp = linkedList[static_cast<std::size_t>(j)];
          linkedList[static_cast<std::size_t>(j)] =
              linkedList[static_cast<std::size_t>(k)];
          linkedList[static_cast<std::size_t>(k)] = temp;
        }
      }
      j = linkedList[static_cast<std::size_t>(j)];
    } while (j != i);
  }
}

void measureStoddardClusters(const std::vector<int> &linkedList, int nop,
                             std::vector<int> &startingIndex,
                             std::vector<int> &nClusters,
                             bool countSingletons) {
  std::vector<bool> visited(static_cast<std::size_t>(nop));
  startingIndex.clear();
  nClusters.clear();
  for (int i = 0; i < nop; i++) {
    if (visited[static_cast<std::size_t>(i)]) {
      continue;
    }
    visited[static_cast<std::size_t>(i)] = true;
    if (linkedList[static_cast<std::size_t>(i)] == -1) {
      continue;
    }
    if (linkedList[static_cast<std::size_t>(i)] == i) {
      if (countSingletons) {
        startingIndex.push_back(i);
        nClusters.push_back(1);
      }
      continue;
    }
    int currentIndex = i;
    int nextElement = linkedList[static_cast<std::size_t>(currentIndex)];
    int iClusterNumber = 1;
    const int index = i;
    while (nextElement != index) {
      iClusterNumber++;
      currentIndex = nextElement;
      visited[static_cast<std::size_t>(currentIndex)] = true;
      nextElement = linkedList[static_cast<std::size_t>(currentIndex)];
    }
    startingIndex.push_back(index);
    nClusters.push_back(iClusterNumber);
  }
}

int subsetCount(const Cloud &cloud, const std::vector<bool> &mask) {
  int n = 0;
  const int nop = cloud.nop;
  for (int i = 0; i < nop; i++) {
    if (i < static_cast<int>(mask.size()) &&
        mask[static_cast<std::size_t>(i)] &&
        cloud.pts[static_cast<std::size_t>(i)].inSlice) {
      ++n;
    }
  }
  return n;
}

// Both full and half cutoff rows contain every edge on its lower index.
// Only analyses that need the labels request a membership pass.
template <class Flag>
int findLargest(const std::vector<int> &offsets, const std::vector<int> &cols,
                const std::vector<Flag> &mask, std::vector<int> *members) {
  // Roots store the negative size. Every other entry points to a parent.
  const int n = static_cast<int>(mask.size());
  std::vector<int> tree(mask.size(), -1);
  const auto root = [&](int i) {
    int r = i;
    while (tree[static_cast<std::size_t>(r)] >= 0) {
      r = tree[static_cast<std::size_t>(r)];
    }
    while (i != r) {
      int &parent = tree[static_cast<std::size_t>(i)];
      i = std::exchange(parent, r);
    }
    return r;
  };

  int bestRoot = -1;
  int bestSize = 0;
  for (int i = 0; i < n; ++i) {
    const auto row = static_cast<std::size_t>(i);
    if (!mask[row]) {
      continue;
    }
    int a = root(i);
    for (int k = offsets[row]; k < offsets[row + 1]; ++k) {
      const int j = cols[static_cast<std::size_t>(k)];
      if (j <= i || j >= n || !mask[static_cast<std::size_t>(j)]) {
        continue;
      }
      int b = root(j);
      if (a == b) {
        continue;
      }
      // Equal sizes keep the root of the current row.
      if (tree[static_cast<std::size_t>(a)] > tree[static_cast<std::size_t>(b)]) {
        std::swap(a, b);
      }
      tree[static_cast<std::size_t>(a)] += tree[static_cast<std::size_t>(b)];
      tree[static_cast<std::size_t>(b)] = a;
    }
    const int size = -tree[static_cast<std::size_t>(a)];
    if (size > bestSize || (size == bestSize && a < bestRoot)) {
      bestRoot = a;
      bestSize = size;
    }
  }
  if (members) {
    members->reserve(static_cast<std::size_t>(bestSize));
    for (int i = 0; i < n && static_cast<int>(members->size()) < bestSize; ++i) {
      if (mask[static_cast<std::size_t>(i)] && root(i) == bestRoot) {
        members->push_back(i);
      }
    }
  }
  return bestSize;
}

} // namespace

std::vector<int> clump::largestComponent(const std::vector<int> &offsets,
                                         const std::vector<int> &cols,
                                         const std::vector<char> &mask) {
  std::vector<int> members;
  findLargest(offsets, cols, mask, &members);
  return members;
}

clump::Domain clump::cutoffDomain(const Cloud &cloud, double cutoff,
                                  const std::vector<int> &selection) {
  Domain out;
  std::vector<int> mask(static_cast<std::size_t>(cloud.nop), 0);
  for (const int i : selection) {
    if (i >= 0 && i < cloud.nop) {
      const auto index = static_cast<std::size_t>(i);
      if (cloud.pts[index].inSlice && !mask[index]) {
        mask[index] = 1;
        ++out.subset;
      }
    }
  }
  const auto pairs = nneigh::selectedHalfPairs(cloud, cutoff, mask);
  if (out.subset > 0) {
    out.largest = pairs.cols.empty() ? 1 : findLargest(pairs.offsets, pairs.cols, mask, nullptr);
    out.percolation = static_cast<double>(out.largest) / out.subset;
  }
  return out;
}

/**
 * @details Finds the number of particles in the largest ice cluster, for a
 * given frame, using Stoddard's clustering algorithm (Stoddard J. Comp. Phys.,
 * 27, 291,
 * 1977)](https://www.sciencedirect.com/science/article/pii/0021999178900116)
 * @param[in] path Output directory path, specified by the user
 * @param[in] yCloud The molSys::PointCloud for all particles, regardless of
 *  type classification
 * @param[in, out] iceCloud The molSys::PointCloud for the largest ice cluster
 *  of the ice-like molecules
 * @param[in] nList Row-ordered neighbour list by atom ID
 * @param[in] isIce Holds a bool value for each particle in yCloud. This is
 *  true for ice-like molecules and false otherwise
 * @param[in] list Linked list created by the clustering algorithm.
 * @param[in] nClusters Contains the number of particles in every ice-like
 *  cluster found
 * @param[in] indexNumber Unordered map for mapping the cluster ID indices to
 * the number in each cluster
 * @param[in] firstFrame First frame to be analyzed
 */
int clump::largestIceCluster(
    std::string path, molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    molSys::PointCloud<molSys::Point<double>, double> &iceCloud,
    const std::vector<std::vector<int>> &nList, std::vector<bool> &isIce,
    std::vector<int> &list, std::vector<int> &nClusters,
    std::unordered_map<int, int> &indexNumber, int firstFrame) {
  int nLargestCluster;            // Number in the largest cluster
  std::vector<int> linkedList;    // Linked list
  std::vector<int> startingIndex; // Vector index in list of each cluster
  molSys::Point<double> iPoint;   // Current point
  int currentIndex;               // Current index

  (void)list;
  (void)indexNumber;

  iceCloud = molSys::clearPointCloud(iceCloud);
  nClusters.clear();
  buildStoddardList(yCloud, nList, isIce, linkedList);
  measureStoddardClusters(linkedList, yCloud.nop, startingIndex, nClusters,
                          false);
  int nextElement; // value in list
  int index;       // starting index value
  // -----------------------------------------------------------
  if (nClusters.empty()) {
    iceCloud.currentFrame = yCloud.currentFrame;
    iceCloud.nop = 0;
    molSys::copyCell(yCloud, iceCloud);
    sout::writeClusterStats(path, yCloud.currentFrame, 0, 0, 0, 0.0,
                            firstFrame);
    return 0;
  }

  // Get the largest cluster and save the atoms to the iceCloud pointCloud
  nLargestCluster = *std::max_element(nClusters.begin(), nClusters.end());
  int lClusIndex = static_cast<int>(
      std::distance(nClusters.begin(),
                    std::max_element(nClusters.begin(), nClusters.end())));
  // -----------------------------------------------------------
  // Loop through the linked list from the starting element
  // startingIndex[lClusIndex].
  int startCluster =
      startingIndex[static_cast<std::size_t>(lClusIndex)]; // index in linkedList to start from

  // L[i]->j->L[j]->k->L[k]->i
  index = startCluster;
  // Update iceCloud
  iPoint = yCloud.pts[static_cast<std::size_t>(index)];
  iceCloud.pts.push_back(iPoint);
  //
  nextElement = linkedList[static_cast<std::size_t>(startCluster)];
  while (nextElement != index) {
    currentIndex = nextElement;
    // update with currentIndex
    iPoint = yCloud.pts[static_cast<std::size_t>(currentIndex)];
    iceCloud.pts.push_back(iPoint);
    // end update
    nextElement = linkedList[static_cast<std::size_t>(currentIndex)];
  } // get the largest cluster
  // -----------------------------------------------------------
  // Update other variables in iceCloud

  iceCloud.currentFrame = yCloud.currentFrame;
  iceCloud.nop = static_cast<int>(iceCloud.pts.size());
  molSys::copyCell(yCloud, iceCloud);

  // Update idIndexMap
  for (int iatom = 0; iatom < iceCloud.nop; iatom++) {
    iceCloud.idIndexMap[iceCloud.pts[static_cast<std::size_t>(iatom)].atomID] = iatom;
  } // end of loop through iceCloud

  // -----------------------------------------------------------
  // Write out the cluster statistics
  int totalClusters = static_cast<int>(nClusters.size()); // Total number of clusters
  int smallestCluster = nLargestCluster =
      *std::min_element(nClusters.begin(),
                        nClusters.end()); // Size of the smallest cluster
  double avgClusterSize = 0.0;

  // Get the average cluster size
  for (int iCluster = 0; iCluster < totalClusters; iCluster++) {
    avgClusterSize += nClusters[static_cast<std::size_t>(iCluster)];
  } // Loop through the clusters
  // Normalize by the number
  if (totalClusters == 0) {
    avgClusterSize = 0;
  } else {
    avgClusterSize /= totalClusters;
  }

  iceCloud.currentFrame = yCloud.currentFrame;
  nLargestCluster = nClusters[static_cast<std::size_t>(lClusIndex)];

  // Write out to the file
  sout::writeClusterStats(path, yCloud.currentFrame, nLargestCluster,
                          totalClusters, smallestCluster, avgClusterSize,
                          firstFrame);

  // -----------------------------------------------------------
  return 0;
}

clump::Domain
clump::largestDomain(const Cloud &cloud,
                     const std::vector<std::vector<int>> &nList,
                     const std::vector<bool> &mask) {
  Domain out;
  out.subset = subsetCount(cloud, mask);
  std::vector<int> linkedList;
  std::vector<int> startingIndex;
  std::vector<int> nClusters;
  buildStoddardList(cloud, nList, mask, linkedList);
  measureStoddardClusters(linkedList, cloud.nop, startingIndex, nClusters,
                          true);
  if (!nClusters.empty()) {
    out.largest = *std::max_element(nClusters.begin(), nClusters.end());
  }
  out.percolation =
      out.subset > 0 ? static_cast<double>(out.largest) / out.subset : 0.0;
  return out;
}

/**
 * @details Get the linked list of a cluster, given by iceCloud,
 *  for a single cluster. Required for cluster re-centering
 * @param[in] iceCloud The molSys::PointCloud for the largest ice cluster of
 *  the ice-like molecules
 * @param[in] nList Row-ordered neighbour list by atom index, not ID
 * @param[in, out] linkedList Linked list created by the clustering algorithm
 *  for the largest ice cluster
 */
int clump::singleClusterLinkedList(
    molSys::PointCloud<molSys::Point<double>, double> &iceCloud,
    const std::vector<std::vector<int>> &nList, std::vector<int> &linkedList) {
  //
  int j;
  int temp; // For swapping indices
  //
  // -----------------------------------------------------------
  // INITIALIZATION
  linkedList.resize(static_cast<std::size_t>(iceCloud.nop));
  // Initial values of the list.
  for (int iatom = 0; iatom < iceCloud.nop; iatom++) {
    // Assign the index as the ID
    linkedList[static_cast<std::size_t>(iatom)] = iatom;
  } // init of cluster IDs
  // -----------------------------------------------------------
  // Get the linked list
  for (int i = 0; i < iceCloud.nop - 1; i++) {
    //
    // If iatom is already in a cluster, skip it
    if (linkedList[static_cast<std::size_t>(i)] != i) {
      continue;
    } // Already part of a cluster
    //
    j = i; // Init of j
    // Execute the next part of the loop while j is not equal to i
    do {
      //
      // Go through the rest of the atoms (KLOOP)
      for (int k = i + 1; k < iceCloud.nop; k++) {
        // Skip if already part of a cluster
        if (linkedList[static_cast<std::size_t>(k)] != k) {
          continue;
        } // Already part of a cluster
        //
        // Check to see if k is a nearest neighbour of j
        auto it = std::find(nList[static_cast<std::size_t>(j)].begin() + 1, nList[static_cast<std::size_t>(j)].end(), k);
        if (it != nList[static_cast<std::size_t>(j)].end()) {
          // Swap!
          temp = linkedList[static_cast<std::size_t>(j)];
          linkedList[static_cast<std::size_t>(j)] = linkedList[static_cast<std::size_t>(k)];
          linkedList[static_cast<std::size_t>(k)] = temp;
        } // j and k are nearest neighbours
      }   // end of loop through k (KLOOP)
      //
      j = linkedList[static_cast<std::size_t>(j)];
    } while (j != i); // end of control for j!=i
    //

  } // end of looping through every i

  // Return 0
  return 0;
} // end of function

/**
 * @details Does the cluster analysis of ice particles in the system. Returns a
 *  molSys::PointCloud of the largest ice cluster (using the @f$ q_6 @f$
 * parameter by default). Uses the full neighbour list (by ID) according to the
 * full PointCloud yCloud. Returns a neighbour list by index, according to the
 * largest ice cluster.
 * @param[in] path Output directory path, specified by the user
 * @param[in, out] iceCloud The molSys::PointCloud for the largest ice cluster
 *  of the ice-like molecules
 * @param[in] yCloud The molSys::PointCloud for all the particles in the frame,
 *  regardless of ice type
 * @param[in] nList Row-ordered neighbour list by atom ID
 * @param[in] iceNeighbourList Row-ordered neighbour list by atom index, not
 *  ID, according to the iceCloud atoms
 * @param[in] cutoff Cutoff for the nearest neighbours
 * @param[in] firstFrame First frame to be analyzed
 * @param[in] bopAnalysis This determines which method to use for determining
 *  the ice-like nature of the particles. This can be "q6" or "chill", for using
 *  the @f$ q_6 @f$ parameter or CHILL algorithm, respectively
 */
int clump::clusterAnalysis(
    std::string path,
    molSys::PointCloud<molSys::Point<double>, double> &iceCloud,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList,
    std::vector<std::vector<int>> &iceNeighbourList, double cutoff,
    int firstFrame, std::string bopAnalysis) {
  //
  std::vector<bool> isIce;    // For every particle in yCloud, has a value
  int nTotalIce;              // Total number of ice-like molecules
  std::vector<int> clusterID; // Vector containing the cluster IDs of all the
                              // ice-like molecules.
  std::vector<int> nClusters; // Number of clusters for each index
  std::unordered_map<int, int>
      indexNumber; // Map for cluster index and index in the number vector

  // -------------------------------------------------------
  // Init
  // Clear the largest ice cluster pointCloud.
  iceCloud = molSys::clearPointCloud(iceCloud);
  // Clear the neighbour list by index
  nneigh::clearNeighbourList(iceNeighbourList);
  // Init the vector of bools for every particle in yCloud
  isIce.resize(static_cast<std::size_t>(yCloud.nop));
  nTotalIce = 0; // Total number of ice-like molecules
  // -------------------------------------------------------
  // Use a bond-orientational parameter to find ice-like particles
  // Q6
  if (bopAnalysis == "q6") {
    //
    std::vector<double> q6Values;
    // Calculate the Q6 parameters for every point in yCloud
    q6Values = chill::getq6(yCloud, nList);
    // Assign values to isIce according to the values
    // of the q6 parameter. If q6 is greater than 0.5, it is ice-like.
    for (int iatom = 0; iatom < yCloud.nop; iatom++) {
      // If q6 is greater than 0.5, it is ice-like
      if (q6Values[static_cast<std::size_t>(iatom)] > 0.5) {
        isIce[static_cast<std::size_t>(iatom)] = true; // is ice-like; by default false
        nTotalIce++;         // Add to the number of ice-like molecules
      }                      // ice-like molecule found
    }                        // end of loop through every atom in yCloud
  } // end of getting a vector of bools for ice-like particles
  //
  // CHILL
  // Q6
  if (bopAnalysis == "chill") {
    //
    chill::getCorrel(yCloud, nList, false);
    // Get the ice types
    chill::getIceTypeNoPrint(yCloud, nList, false);
    // Assign values to isIce according to the CHILL algorithm
    for (int iatom = 0; iatom < yCloud.nop; iatom++) {
      // If it is an ice-like molecule, add it, otherwise skip
      if (yCloud.pts[static_cast<std::size_t>(iatom)].iceType == molSys::atom_state_type::water) {
        continue;
      } // water
      if (yCloud.pts[static_cast<std::size_t>(iatom)].iceType == molSys::atom_state_type::unclassified) {
        continue;
      }                    // unclassified
      isIce[static_cast<std::size_t>(iatom)] = true; // is ice-like; by default false
      nTotalIce++;         // Add to the number of ice-like molecules

    } // end of loop through every atom in yCloud
  }   // end of getting a vector of bools for ice-like particles
  // -------------------------------------------------------
  // Get the largest ice cluster and other data
  clump::largestIceCluster(path, yCloud, iceCloud, nList, isIce, clusterID,
                           nClusters, indexNumber, firstFrame);

  // -------------------------------------------------------
  // Get the neighbour list by index according to the largest ice cluster
  // pointCloud
  iceNeighbourList = nneigh::getNewNeighbourListByIndex(iceCloud, cutoff);

  return 0;
} // end of function

/**
 * @details Recenters the largest ice cluster, by applying a transformation on
 * the largest ice cluster coordinates. Requires the neighbour list BY INDEX.
 * @param[in] iceCloud The molSys::PointCloud for the largest ice cluster of
 *  the ice-like molecules
 * @param[in] nList Row-ordered neighbour list by atom index, for the
 *  molSys::PointCloud iceCloud
 */
int clump::recenterClusterCloud(
    molSys::PointCloud<molSys::Point<double>, double> &iceCloud,
    const std::vector<std::vector<int>> &nList) {
  if (iceCloud.nop == 0) {
    std::cerr << "There are no particles in the cluster.\n";
    return 1;
  }

  double H[3][3];
  double origin[3];
  nneigh::dumpBoundsToH(iceCloud, H, origin);
  const double xBoxCenter = origin[0] + 0.5 * (H[0][0] + H[1][0] + H[2][0]);
  const double yBoxCenter = origin[1] + 0.5 * (H[0][1] + H[1][1] + H[2][1]);
  const double zBoxCenter = origin[2] + 0.5 * (H[0][2] + H[1][2] + H[2][2]);

  // Unwrap along a BFS spanning tree of the actual neighbour graph nList so
  // every step crosses a bonded edge (< cutoff) rather than arbitrary chord
  // jumps in Stoddard's linked-list cycle.
  const auto origCloud = iceCloud;
  const gen::FracBox frame = gen::makeFracBox(origCloud);
  std::vector<bool> visited(static_cast<std::size_t>(iceCloud.nop), false);
  std::vector<int> bfs;
  bfs.reserve(static_cast<std::size_t>(iceCloud.nop));

  for (int root = 0; root < iceCloud.nop; root++) {
    if (visited[static_cast<std::size_t>(root)]) {
      continue;
    }
    visited[static_cast<std::size_t>(root)] = true;
    bfs.clear();
    bfs.push_back(root);
    for (std::size_t head = 0; head < bfs.size(); ++head) {
      const int u = bfs[head];
      if (u < 0 || u >= static_cast<int>(nList.size())) {
        continue;
      }
      const auto &row = nList[static_cast<std::size_t>(u)];
      for (std::size_t k = 1; k < row.size(); ++k) {
        const int v = row[k];
        if (v < 0 || v >= iceCloud.nop ||
            visited[static_cast<std::size_t>(v)]) {
          continue;
        }
        const auto &pv = origCloud.pts[static_cast<std::size_t>(v)];
        const auto dr =
            gen::relDistFromPoint(frame, origCloud, u, pv.x, pv.y, pv.z);
        iceCloud.pts[static_cast<std::size_t>(v)].x =
            iceCloud.pts[static_cast<std::size_t>(u)].x - dr[0];
        iceCloud.pts[static_cast<std::size_t>(v)].y =
            iceCloud.pts[static_cast<std::size_t>(u)].y - dr[1];
        iceCloud.pts[static_cast<std::size_t>(v)].z =
            iceCloud.pts[static_cast<std::size_t>(u)].z - dr[2];
        visited[static_cast<std::size_t>(v)] = true;
        bfs.push_back(v);
      }
    }
  }

  double x_centroid = 0.0;
  double y_centroid = 0.0;
  double z_centroid = 0.0;
  for (int i = 0; i < iceCloud.nop; i++) {
    x_centroid += iceCloud.pts[static_cast<std::size_t>(i)].x;
    y_centroid += iceCloud.pts[static_cast<std::size_t>(i)].y;
    z_centroid += iceCloud.pts[static_cast<std::size_t>(i)].z;
  }
  x_centroid /= iceCloud.nop;
  y_centroid /= iceCloud.nop;
  z_centroid /= iceCloud.nop;

  const double xShift = x_centroid - xBoxCenter;
  const double yShift = y_centroid - yBoxCenter;
  const double zShift = z_centroid - zBoxCenter;

  for (int i = 0; i < iceCloud.nop; i++) {
    iceCloud.pts[static_cast<std::size_t>(i)].x -= xShift;
    iceCloud.pts[static_cast<std::size_t>(i)].y -= yShift;
    iceCloud.pts[static_cast<std::size_t>(i)].z -= zShift;
  }

  return 0;
} // end of function
