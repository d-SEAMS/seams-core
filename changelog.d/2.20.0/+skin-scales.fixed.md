`nneigh::CutoffSkin` and `nneigh::SkinNeighborList` match a new list for
atoms far outside the box, for very small cells and for neighbours at
equal distances. Those are ranked by their index. A vectorized loop had
measured the same distance differently depending on its place in the list.
A negative skin counts as none, and a cutoff that is not positive is
refused, as a new list refuses it.
