<!-- https://docs.dseams.info/api/struct_smooth_Topology.md -->

# struct smooth::Topology {#struct-smooth-topology}

## Overview {#overview}

Candidate rings, shortcut paths and hexagon pairs of one graph. [More…](#details-structsmooth-1-1-topology)

## Detailed Documentation {#detailed-documentation}

Candidate rings, shortcut paths and hexagon pairs of one graph.

Fixed between neighbour-list rebuilds. Edge e joins edges\[e\]\[0\] < edges\[e\]\[1\]. Ring k lists its members in ringAtoms\[ringOff\[k\] .. ringOff\[k + 1\]\], in cycle order from its lowest index toward the lesser of that member’s ring neighbours, and the edge from member t to member t + 1 (cyclically) in ringEdges at the same offsets. Shortcut paths are not stored. A chord and a length-2 path are read from the neighbour rows when the ring is weighed. A longer shortcut is walked under that ring’s degree-and-ring budget.

### Fields {#fields}

The ring search would have passed its step or ring limit and maxRing is at most 6, so no cycle is stored. Ring counts are the sum over every simple cycle. [ringCount()](#doxid-structsmooth_1_1_topology_1a13f146e4f0fbe694978f534a6e6f2c55) is 0.

The length_error text from the search that set summed, including the limit and, when the walk had started, the root atom.

Path-node budget of one root, sum of D^k for k = 1 .. floor(maxRing/2), and the most nodes any root visited. ringBudget is the smaller of that sum squared and maxRing^2 times that sum.

### Methods {#methods}

Edge id of the pair (i, j), or -1.
