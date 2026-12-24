A Voronoi retry on an orthorhombic box walks the new shell in place.
The C API sizes its Voronoi buffers once.
A closed round cell keeps its mesh for the next pass.
A Voronoi retry grid is built at the radius of that pass.
A retry row reuses the squared distance stored on the row.
