Neighbour lists from linkcell, bond orders, CHILL and CHILL+ time how long
the calling thread waits for a thread without a cpu, as beside another busy
process. When these waits add more than half to the time of the calls, the
next ones leave the OpenMP team alone for a while: one thread does small
frames, and larger ones run on linkcell's pool. On eight cpus with other
jobs on them, CHILL+ over the cutoff list of 4,096 to 13,824 atoms took 21
to 40 ms and takes 1 to 3 ms.
