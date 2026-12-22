The nearest-neighbour graphs of `nneigh::SkinNeighborList` match those of
a new list in every frame. A list kept from an older frame could miss an
atom that had moved in from outside the skin and become one of the
nearest. The list is now built again when that is possible. With fewer
than `k` atoms within the skin of some atom, that is every frame with
motion.
