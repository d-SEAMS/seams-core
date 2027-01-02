The local structure index, the tetrahedral order, the shell separation, the
nearest unlike site, the contacts of a guest and the local density look at the
partners near an atom first. A cutoff list names them in a large frame and one
pass over every partner in a small one, and the calls share the caller's
threads. Against 2.21.0, for ice of 216 to 13,824 molecules on one thread, the
index, the tetrahedral order and the separation take 0.68 to 0.03 of the time,
the density 0.65 to 0.04, and the nearest unlike site and the contacts 0.65 to
0.41. On eight threads they take 0.18 to 0.01, 0.72 to 0.01 and 0.87 to 0.14.
