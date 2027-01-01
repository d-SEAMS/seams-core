<!-- https://docs.dseams.info/api/struct_chill_VoronoiWeights.md -->

# struct chill::VoronoiWeights {#struct-chill-voronoiweights}

## Overview {#overview}

The Voronoi facet neighbours of one particle and their area weights. [More…](#details-structchill-1-1-voronoi-weights)

## Detailed Documentation {#detailed-documentation}

The Voronoi facet neighbours of one particle and their area weights.

Neighbours are those sharing a facet with the particle’s Voronoi cell; weights are facet areas normalized to sum to one. Cutoff-based parameters change discontinuously when a neighbour crosses the cutoff, which is the shortcoming Mickel, Kapfer, Schr”oder-Turk and Mecke identified (J. Chem. Phys. 138, 044501, 2013): facet areas shrink to zero continuously as a neighbour leaves the first shell.

The areas and the cell volume are double precision. freud 3.6.1 casts the coordinates and the box to float32, stores each face area as float32, and omits a face from the neighbour weights when voro++ returns a zero normal. voro++ builds a normal from the cross product of one face edge with each later edge, and returns zero when no product is above 10*epsilon times 1e6 (the square of its default length 1000, which freud never replaces by the box size). A face with a short edge can therefore lose its normal although its area is not small. The edge the walk starts from follows the order in which voro++ cut the cell, so the opposite cell can still list the face, and the face still contributes to the volume. The cells match a double-precision voro++ diagram; the float32 inputs and the one-sided omission are the whole of a disagreement at 1e-4.

### Fields {#fields}

Cloud indices of facet-sharing neighbours.

Facet areas, normalized to sum to one.

The exactness certificate held (see below).
