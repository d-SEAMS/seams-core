A LAMMPS dump gives the same places whatever the IDs of its atoms are. With the
IDs 1 to N the C API and the language interface moved `x y z` by the image flags
`ix iy iz` or preferred `xu yu zu`. They now take `x y z` where a dump has them,
as the command does, and refuse such a dump without coordinates instead of
putting its atoms at the origin. The C++ reader `readChemfiles` gives a tilted
dump its own edges, not the bounds of its box.
