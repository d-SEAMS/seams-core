A LAMMPS dump read without an atom type gives the atoms that its `element`
column names as oxygen, and without such a name type 2, else type 1. The C API,
the language interface and the command share this rule, and named oxygens of
several types are refused with a request for one type. The guess depended on
the atom IDs and on the cell: the same water came back whole or as its hydrogens
alone, and a dump of the bare types 1 and 8 as its type 1 or empty.
