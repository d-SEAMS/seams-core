`science::layersOf`, `science::nucleusOf`, `science::labelAtoms` and
the census of `iface::studyCloud` throw `std::runtime_error` when the
neighbours of a frame cannot be listed, for example because more than
2^31 - 1 of them lie within the cutoff. They took such a frame for one
without neighbours and labelled every molecule a liquid.
