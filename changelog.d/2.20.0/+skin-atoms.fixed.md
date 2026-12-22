`nneigh::SkinNeighborList` builds its list again when an atom changes its
type, and `nneigh::CutoffSkin` when the subset vector holds other
indices. Both do so after an update that failed. They had returned the
rows of the old atoms, or no rows.
