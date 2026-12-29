A column of names in a LAMMPS dump, such as `element`, no longer moves the
columns behind it. An atom took the numbers of the wrong columns, without an
error, or was left out. An atom line without a number in a column that the
reader uses is named on standard error, and a frame whose header names no
`type` or no coordinate column is refused by the name of that column.
