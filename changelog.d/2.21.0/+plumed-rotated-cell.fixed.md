The PLUMED action `SEAMS` takes a cell of any orientation. It dropped what a cell
vector has above the diagonal, so a crystal turned by 30 degrees about z was
scored in a cell that does not hold it, without a word. Cell and atoms are now
turned together until a points along x and b lies in the xy plane, and the
derivatives of `seams.q6` are turned back.
