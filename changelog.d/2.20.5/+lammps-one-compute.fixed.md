`compute dseams` compiled into LAMMPS with `extras/lammps/build_compute.sh`
gives the same CHILL+ labels on several MPI ranks as on one. The script built a
second copy of the compute, which passed only the atoms of each rank to CHILL+
with the whole periodic box, so atoms next to a domain boundary got wrong
labels with no message. It now builds the source of the plugin,
`engines/lammps/compute_dseams.cpp`, and `extras/lammps` keeps the script, the
deck and its data. The keyword `mol ID` of the second copy is gone: use a
LAMMPS group (`group one molecule ID`, then `compute ice one dseams type I`),
whose other atoms read `-1`.
