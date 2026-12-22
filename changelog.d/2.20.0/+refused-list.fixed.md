`science::labelAtoms` and `iface::studyCloud` read past the end of an
empty list when the neighbour list of a frame could not be built, for
example with more than 2^31 - 1 pairs within the cutoff. That step now
takes the frame as one without neighbours.
