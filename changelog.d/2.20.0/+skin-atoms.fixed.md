`nneigh::SkinNeighborList` builds its list again when an atom changes its
type, and `nneigh::CutoffSkin` when the subset vector holds other
indices. Both do so after a build that failed. They had returned the
rows of the old atoms, or no rows. After an exception `bonds()` is empty,
where it had kept the bonds of an older frame.
