Trajectories in a tilted cell take the minimum image from the lattice
reduction. It came from a search over every lattice shift, which does not end
for a tilt of many edges, and which took a fractional image for the nearest one
in a cell with edges below about 1e-80. A step without an image in binary64 is
`SEAMS_ERR_RANGE` in a tilted cell, and the frame before it stays the last one
of an MSD accumulator. A step shorter than half the narrowest face separation is
added as it is, without rounding.
