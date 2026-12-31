`pin_host` starts the OpenMP runtime before it reads the first mask. libomp ties
the calling thread to every cpu in turn while it starts, and the test took those
cpus for the placement. It now checks groups of processes and `OMP_PLACES` with
two cpus or more, where it needed eight, and every mask has to lie in the
places. Its two MPI ranks also start inside a Slurm job of one task.
