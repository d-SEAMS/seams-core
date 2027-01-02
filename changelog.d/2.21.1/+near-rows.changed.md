The local structure index, the tetrahedral order, the shell separation, the
nearest unlike site, the contacts of a guest and the local density look at the
partners near an atom first. A cutoff list names them in a large frame, and one
pass over every partner finds them in a small one. The calls share the caller's
threads. The times that follow are shares of those of 2.21.0, for ice of 216 to
13,824 molecules, and fall as the frame grows. The index, the order and the
separation take 0.68 to 0.03 on one thread and 0.18 to 0.01 on eight. The
density takes 0.65 to 0.04 and 0.72 to 0.01. The unlike site and the contacts
take 0.65 to 0.41 and 0.87 to 0.14.
