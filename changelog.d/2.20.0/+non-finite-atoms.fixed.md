An atom with a non-finite coordinate has no neighbours in
`nneigh::orthoFullCsr`, `nneigh::blockWindowRows` and
`nneigh::cellListRowsThreaded`. The first placed it at the origin, the
second at the end of its window, and the third could write outside its
arrays. A skin list in `nneigh::SkinNeighborList` or
`seams_frame_chill_rings` fails for such an atom in every frame. A list
kept from an older frame had hidden the error.
