Scaled coordinates of a LAMMPS dump, `xs ys zs` and `xsu ysu zsu`, become places
in the cell of the frame. `dump atom` writes them by default. They were taken
for places in Angstrom without an error: by the command in every dump, and by
the libraries in a dump whose IDs are not 1 to N or whose cell is tilted.
