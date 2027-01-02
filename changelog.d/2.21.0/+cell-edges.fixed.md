A tilted cell keeps the edges and the origin it was given by. `seams_system_box`
returns the values that were passed in, and every neighbour list decides a pair
at the cutoff with them. The cell was held only as the bound spans of a LAMMPS
dump, which gave an edge back up to a rounding longer or shorter: 12 with a tilt
of 4.9 became 11.999999999999998. `molSys::PointCloud` has a new last member
`boxEdges` for them, and `nneigh::setBoxFromLammpsEdges`,
`nneigh::setBoxFromLengthsAngles` and `nneigh::dumpBoundsToH` take the cloud.
The cell of a LAMMPS dump is still the one that its bounds define.
