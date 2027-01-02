Threads filling neighbour rows read the same cutoff list. Collective
variables use the periodic search for the selected atoms.
A cell whose volume is too small for linkcell can use the same
cutoff test as an ordinary neighbour list. A mesh that is too fine
still leaves the topology intact and returns a range error.
