The cutoff graph of `seams_neighbours_build` is exact for very long cells
and for atoms far outside the box. Two atoms 1 angstrom apart in a cell
1e160 angstrom long are no longer neighbours at a cutoff of 0.5. Tilted
cells of that length return a graph instead of `SEAMS_ERR_RANGE`, with
the exceptions listed in `seams.h`. The mutual graph keeps its limits.
