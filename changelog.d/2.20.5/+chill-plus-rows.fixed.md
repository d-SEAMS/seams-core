`chill::chillPlusPublishedCutoff` labels an orthorhombic frame with more than
2^31 - 1 pairs from the pairs that a list would hold. It compared rounded
distances there, which could take in a molecule exactly at the cutoff, it
counted a neighbour several times in a box less than three cutoffs wide, and
a molecule with a coordinate that is not finite stood at the box origin.
