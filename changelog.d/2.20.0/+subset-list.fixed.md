`nneigh::orthoFullCsr` lists a few atoms of a large cloud at a cutoff
larger than half the cell diagonal. It had counted the pairs of the whole
cloud against the limit of 2^31 - 1 entries and returned false.
