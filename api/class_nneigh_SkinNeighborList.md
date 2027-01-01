<!-- https://docs.dseams.info/api/class_nneigh_SkinNeighborList.md -->

# class nneigh::SkinNeighborList {#class-nneigh-skinneighborlist}

## Overview {#overview}

Persistent neighbour list with a LAMMPS skin. [More…](#details-classnneigh-1-1-skin-neighbor-list)

## Detailed Documentation {#detailed-documentation}

Persistent neighbour list with a LAMMPS skin.

linkcell’s half rows are the candidates at cutoff+skin, which is the ghost halo: periodic images already sit in that shell. The cell list is rebuilt when some atom has moved skin/2 or more from the last rebuild, the Verlet trigger. When the cell changed as well, the move is taken relative to the cell and the strain is charged to the skin, as in [CutoffSkin](class_nneigh_CutoffSkin.md#doxid-classnneigh-1-1-cutoff-skin). A change of which atoms have the type also rebuilds. The bond graph for rings is the candidate pairs whose current distance is inside the analysis cutoff. A k-nearest graph takes the k nearest candidates of each atom, however far within cutoff+skin. The list is then rebuilt as well when an atom that is not a candidate could be nearer than one of the k, so every update gives the graph of a new list. An atom of any type without a finite coordinate makes every update throw, as it does for a new list, and so does a cutoff graph whose cutoff is not positive. [bonds()](#doxid-classnneigh_1_1_skin_neighbor_list_1ab621667477b3b610de9af803a925f574) is empty after an exception. A negative skin counts as none.

### Construction {#construction}

graph selects cutoff vs k-nearest (mutual or union). k is the neighbour count for the knn graphs (default 4).

### Methods {#methods}

Refresh from a new frame. The returned list is ID-keyed with a leading self entry, the same shape as neighListO.

Atoms whose cutoff bond set changed on the last update.
