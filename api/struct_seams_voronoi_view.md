<!-- https://docs.dseams.info/api/struct_seams_voronoi_view.md -->

# struct seams_voronoi_view {#struct-seams-voronoi-view}

## Overview {#overview}

Borrowed arrays from an immutable Voronoi result. [More…](#details-structseams-voronoi-view)

## Detailed Documentation {#detailed-documentation}

Borrowed arrays from an immutable Voronoi result.

### Fields {#fields}

Number of sites in the input frame.

Number of faces over all cells.

Number of face vertices, counting each occurrence.

One volume per site, in cubic angstroms.

One total face area per site, in square angstroms.

n_sites + 1 offsets delimiting face rows.

One area per face, in square angstroms.

Frame indices of the face neighbours.

Lattice shift triples applied to each neighbour.

n_faces + 1 offsets delimiting vertex rows.

Outward-wound Cartesian triples relative to the site, in angstroms.
