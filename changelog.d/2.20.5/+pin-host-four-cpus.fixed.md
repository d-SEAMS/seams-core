`pin_host` starts the OpenMP runtime before it reads the first mask. libomp ties
the calling thread to every cpu in turn while it starts, and the test took those
cpus for the placement. It now checks groups of processes and `OMP_PLACES` with
two cpus or more, where it needed eight, and every mask has to lie in the
places, those of linkcell's own threads included. Where the machine allows no
private process list, it starts no more busy processes than there are cpus
beside the mask. The checks that expect an unplaced team hide foreign load where
they can, since such load leaves a team unplaced too. Its two MPI ranks also
start inside a Slurm job of one task. Under the address sanitizer they use
shared memory alone, because the memory hooks of a network library overwrite
the sanitizer's own `munmap` and `mprotect`.
