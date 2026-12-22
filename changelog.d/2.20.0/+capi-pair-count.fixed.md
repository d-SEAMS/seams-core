The calls of `seams.h` that build a neighbour list return `SEAMS_ERR_RANGE`
when it has more than 2^31 - 1 entries. They had returned
`SEAMS_ERR_INTERNAL`, and `seams_coverage` had returned `SEAMS_ERR_BOX`.
