With `OMP_PROC_BIND` or `OMP_PLACES` set, the calling thread stays on its own
place during a call. It could run on the cpu of one of its bound workers, and
the two then waited for each other at every barrier.
