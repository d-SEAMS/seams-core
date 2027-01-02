`seams_directed_hbonds` gives no bond for a frame without a cell, such as a PDB
file without a `CRYST1` record. It read past the end of the empty cell and ended
the process.
