pin_host judges OMP_PLACES by the team and the masks after the call.
The GOMP_CPU_AFFINITY check uses that same pair of results.
A lone libomp helper outside those cpus is not a failure.
