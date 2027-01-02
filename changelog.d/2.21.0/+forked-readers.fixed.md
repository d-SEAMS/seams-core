A parent process and its forked children read the same LAMMPS dump side by
side, also under Python `multiprocessing` with the `fork` start method. Each
read names its position in the file. The processes shared one position and
moved it for each other: a read failed with "frame has no atoms", or returned
the atoms or the cell of another frame without an error.
