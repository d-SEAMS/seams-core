`nneigh::blockWindowRows` builds lists of more than 2^31 - 1 entries, such
as that of a 600 by 600 by 100 angstrom slab with 0.1 atoms per cubic
angstrom at a cutoff of 12. The sum of the row lengths wrapped around and
ended in an exception or in writes outside the array.
