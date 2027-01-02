The command and the C API read an XYZ file by the columns that `Properties=`
names in its comment line, with the cell of `Lattice=` and the corner of
`Origin=`. A number between the name and the place shifted the coordinates
without an error, and the C API took a turned lattice for an upright one. A list
without a place and a turned lattice are now refused.
