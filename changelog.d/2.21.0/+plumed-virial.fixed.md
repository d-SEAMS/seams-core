A bias on `seams.q6` in PLUMED gives the right virial in a periodic cell. The sum
of positions times forces left out every bond that crosses a face, so the pressure
that a barostat saw depended on the images in which the host keeps its atoms, and
the trace was not zero although q6 depends on angles alone. The virial now is the
change of q6 when the cell and the atoms are strained together.
