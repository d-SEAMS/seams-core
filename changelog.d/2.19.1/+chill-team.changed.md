CHILL and CHILL+ avoid OpenMP worker placement and parallel label
counts when a frame has fewer than 16,384 atoms or its caller is
inside a parallel region.
