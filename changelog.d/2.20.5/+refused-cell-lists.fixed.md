The neighbour lists by atom ID and by index hold the pairs of a cell that
linkcell refuses: one with an edge too long for its mesh, one so thin that the
cutoff reaches more than 2^24 images, and one whose volume leaves the range that
it takes. They threw `linkcell::Error`, a cube of edge 1 from a cutoff of 127 on.
`nneigh::orthoFullCsr` lists those pairs. A cutoff past half the diagonal of the
edges takes every pair without a search.
