`CutoffSkin` and `SkinNeighborList` charge a change of the cell and the
motion of the atoms to one skin. Each used to get half the skin to
itself, so a reused list could miss a pair that had come inside the
cutoff.
