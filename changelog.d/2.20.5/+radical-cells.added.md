`seams_voronoi_find_radical` in the C API and `seams::System::radical_voronoi`
in C++ build periodic radical (power) Voronoi cells from one finite,
nonnegative radius per site in angstroms. Both return the same `seams_voronoi`
handle and `seams_voronoi_view` arrays as ordinary cells, with zero volume and
no faces for a site covered by a larger neighbour. Cell volumes, surface areas,
and face areas agree with Voro++ within 1e-10 cubic or square angstroms, and
within 3e-10 for cells that reach tens of angstroms into empty space.
