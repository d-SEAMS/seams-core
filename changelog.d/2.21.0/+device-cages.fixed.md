The OpenMP target (`SEAMS_OFFLOAD=1`) and CUDA batch (`gpu_batch.hpp`)
double-diamond cage searches return the same cages as the host: each of
the six peripheral rings must share exactly three molecules with the
equatorial ring, and the seven rings must hold 14 distinct molecules.
Both device searches lacked those two conditions in releases 2.12.0 to
2.20.4, so on a disordered network they could report a double-diamond
cage that the host does not. For ideal ice, host and device gave the
same cages.
