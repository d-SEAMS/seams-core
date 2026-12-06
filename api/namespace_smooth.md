<!-- https://docs.dseams.info/api/namespace_smooth.md -->

# namespace smooth {#namespace-smooth}

## Overview {#overview}

Smooth collective variables on the primitive-ring network. [More…](#details-namespacesmooth)

## Detailed Documentation {#detailed-documentation}

Smooth collective variables on the primitive-ring network.

Every bond of the graph carries a weight s(r) from a rational switching function with a C2 taper to zero at d_max. Every simple cycle of at most maxRing members found by [primitive::countAllRingsFromIndex](namespace_primitive.md#doxid-namespaceprimitive-1ac81b1dd4b67e8200de61e52c498c1b2f) on the graph at d_max + skin is a candidate ring. Its weight is the product of its bond weights times one factor (1 - W_P) for every shortcut path P, a simple path between two ring members that is shorter than their separation around the ring, where W_P is the product of the path’s bond weights. With weights 0 and 1 the rings of weight one are exactly the shortest-path rings of [primitive::ringNetwork](namespace_primitive.md#doxid-namespaceprimitive-1a69f1b870183f33e58426c88ee93f0635).

Every ring weight, ring participation and hexagon-pair term is a fixed polynomial in the pair weights of the complete graph. A pair outside the neighbour list has weight zero, and a term that contains a zero bond weight, or a factor (1 - 0), contributes what it would contribute if the pair were listed. Those values therefore do not depend on which pairs beyond d_max the list holds, and they are as smooth as s(r) at every geometry, including where a bond crosses the list cutoff or a ring changes primitivity. The gyration values also depend on the unwrapped positions: they are as smooth only for a compact selection of positive total weight, and the volume is not differentiable where det G = 0. A tensor whose smallest eigenvalue is at most kFlatEigenRatio times its largest is treated as that flat cluster: the volume and its gradient are 0, including when rounding makes the determinant positive.

Cycles and shortcut paths are simple and no longer than maxRing, so the work is polynomial in the neighbour count. The search throws std::length_error, and the message names the limit, when a ring search would pass kMaxRingSearchSteps visits or kMaxCandidateRings rings, or a shortcut search would pass kMaxShortcutSearchSteps visits or kMaxShortcutPaths paths. Rings and paths are not dropped. When maxRing is at most 6 and the ring search would pass one of those two ring limits, the cycles are not retained and a ring count is the sum of the weight of every simple cycle, read from each atom’s neighbourhood out to distance 3. A ring-atom value, a hexagon-pair value, a ring-weighted gyration, or a ring-count gradient then throws std::length_error naming kMaxCandidateRings, because those need the stored cycles. Above maxRing 6 the ring limits throw as before.

### Global Variables {#global-variables}

Largest numerator or denominator exponent. m == 0 means 2n, and 2n must fit under the same limit. A larger exponent is std::invalid_argument and the message names this limit.

Smallest gyration eigenvalue, as a fraction of the largest, at and below which the volume and its gradient are 0.

Visits of the ring search. A complete graph whose first root would pass this throws std::length_error before the search. The message names this limit.

Candidate rings recorded by one rebuild. Passing this throws std::length_error naming this limit.

Visits of the shortcut-path search. Passing this throws std::length_error naming this limit.

Shortcut paths recorded by one rebuild. Passing this throws std::length_error naming this limit.

### Global Functions {#global-functions}

Builds and validates a switch. m == 0 selects m = 2n, as in PLUMED, and throws std::invalid_argument when 2n does not fit in an int.

[Topology](struct_smooth_Topology.md#doxid-structsmooth-1-1-topology) of a graph given as rows by index, each row starting with the vertex itself (the layout of [primitive::ringNetwork](namespace_primitive.md#doxid-namespaceprimitive-1a69f1b870183f33e58426c88ee93f0635)). The rows must be symmetric. Throws std::invalid_argument for maxRing outside 3 .. 10. Throws std::length_error, naming the limit, when the shortcut search exceeds its budget, or when the ring search would pass kMaxRingSearchSteps or kMaxCandidateRings and maxRing is above 6. With maxRing at most 6 that ring-search overflow returns the neighbour graph with summed set and no cycles stored.

Ring weights for bond weights s, one per edge.

Adds d(sum_k wbar\[k\] w\[k\]) / ds to sbar.

Soft count of hexagon pairs that pass the HC basal test, from bond weights s and ring weights w. With sbar and wbar non-null the adjoint of the count is added to them.

Soft ring participation of every atom: 1 - prod (1 - w_k) over the candidate rings through the atom whose size is size (0 is every size)

Adds d(sum_i pbar\[i\] p\[i\]) / dw to wbar.
