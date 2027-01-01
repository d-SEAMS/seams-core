<!-- https://docs.dseams.info/api/namespace_smooth.md -->

# namespace smooth {#namespace-smooth}

## Overview {#overview}

Smooth collective variables on the primitive-ring network. [More…](#details-namespacesmooth)

## Detailed Documentation {#detailed-documentation}

Smooth collective variables on the primitive-ring network.

Every bond of the graph carries a weight s(r) from a rational switching function with a C2 taper to zero at d_max. Every simple cycle of at most maxRing members in the graph at d_max + skin is a candidate ring. Each cycle is grown once, from its lowest-index atom, as two vertex-disjoint paths no longer than half the ring. Its weight is the product of its bond weights times one factor (1 - W_P) for every shortcut path P, a simple path between two ring members that is shorter than their separation around the ring, where W_P is the product of the path’s bond weights. With weights 0 and 1 the rings of weight one are exactly the shortest-path rings of [primitive::ringNetwork](namespace_primitive.md#doxid-namespaceprimitive-1a69f1b870183f33e58426c88ee93f0635).

Every ring weight, ring participation and hexagon-pair term is a fixed polynomial in the pair weights of the complete graph. A pair outside the neighbour list has weight zero, and a term that contains a zero bond weight, or a factor (1 - 0), contributes what it would contribute if the pair were listed. Those values therefore do not depend on which pairs beyond d_max the list holds, and they are as smooth as s(r) at every geometry, including where a bond crosses the list cutoff or a ring changes primitivity. The gyration values also depend on the unwrapped positions: they are as smooth only for a compact selection of positive total weight, and the volume is not differentiable where det G = 0. A tensor whose smallest eigenvalue is at most kFlatEigenRatio times its largest is treated as that flat cluster: the volume and its gradient are 0, including when rounding makes the determinant positive. The pairwise eigenvalue product is a polynomial in G, so that term stays smooth on the same flat cluster. Zero total weight returns 0 and a zero gradient. A non-compact selection keeps the minimum-image placement; its value and gradient stay finite.

Cycles and shortcut paths are simple and no longer than maxRing, so the work is polynomial in the neighbour count. Each ring is grown once, from its lowest-index atom, by the Yuan-Cormack split: two vertex-disjoint paths whose lengths are the two arcs, and neither path is longer than half the ring. A walk longer than that is not enumerated. With D the largest degree in the list and L = floor(maxRing / 2), one root visits at most sum_{k=1}^{L} D^k path nodes. It stores at most the smaller of the square of that sum and maxRing^2 times that sum. Passing either throws std::length_error naming that limit and the root atom. The stored cycles of the frame hold at most INT_MAX ring atoms, because ring offsets are int; passing that throws the same way. A complete graph whose closed-form cycle count, or whose simple-path node count, exceeds that same budget is refused before the walk. A chord and a length-2 shortcut are read from the neighbour rows when the ring is weighed, and are not stored and not charged. A longer shortcut on one ring throws when it would pass the per-ring visit budget (maxRing * (maxRing - 1) / 2) * sum_{k=1}^{L-1} D^k steps or that many paths. Rings and paths are not dropped. A ring count of length 3 to 6 adds the stored ring weights with an ordered compensated sum in double and rounds once, when the search stores the cycles. That rounding matches the neighbourhood join and does not depend on long double. When maxRing is at most 6 and a root or the complete-graph check would pass its limit, the cycles are not retained and the count is the bounded neighbourhood join. A ring-atom value, a hexagon-pair value, a prism-stack value, a cage label, an equatorial count, a ring-weighted gyration, or a ring-count gradient then throws std::length_error repeating that refusal, because those need the stored cycles. Above maxRing 6 the ring limits throw as before, and a ring count walks the stored cycles. Hexagon pairs are indexed by vertex pair at every frame size.

### Global Variables {#global-variables}

Largest numerator or denominator exponent. m == 0 means 2n, and 2n must fit under the same limit. A larger exponent is std::invalid_argument and the message names this limit.

Smallest gyration eigenvalue, as a fraction of the largest, at and below which the volume and its gradient are 0.

### Global Functions {#global-functions}

Builds and validates a switch. m == 0 selects m = 2n, as in PLUMED, and throws std::invalid_argument when 2n does not fit in an int.

[Topology](struct_smooth_Topology.md#doxid-structsmooth-1-1-topology) of a graph given as rows by index, each row starting with the vertex itself (the layout of [primitive::ringNetwork](namespace_primitive.md#doxid-namespaceprimitive-1a69f1b870183f33e58426c88ee93f0635)). The rows must be symmetric. Throws std::invalid_argument for maxRing outside 3 .. 10. Throws std::length_error, naming the limit, when a longer shortcut search exceeds its per-ring budget, or when a root would pass the degree-and-ring path or cycle budget, or a complete graph would pass that budget, and maxRing is above 6. With maxRing at most 6 that ring-search overflow returns the neighbour graph with summed set, no cycles stored, and refusal set to the search message.

Hexagon pairs whose rings have no zero bond, indexed by vertex pair. s is one weight per edge, in edge order.

Replaces topo.hexPairs with hexPairsOf(topo, s).

Ring weights for bond weights s, one per edge.

Adds d(sum_k wbar\[k\] w\[k\]) / ds to sbar.

Soft count of hexagon pairs that pass the HC basal test, from bond weights s and ring weights w. With sbar and wbar non-null the adjoint of the count is added to them.

Soft ring participation of every atom: 1 - prod (1 - w_k) over the candidate rings through the atom whose size is size (0 is every size)

Adds d(sum_i pbar\[i\] p\[i\]) / dw to wbar.
