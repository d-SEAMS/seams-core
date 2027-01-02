A k-nearest `nneigh::SkinNeighborList` ranks the partners of an atom by the
stored coordinates where rounding would rank them, for an atom far outside the
cell and along a very long edge. In a tilted cell an atom about 2^60 edges out
threw `gen::mic::RangeError`. At right angles its distances were those of the
rounded difference, 4 for a partner that is 2 away in an edge of 10.
