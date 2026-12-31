Ordinary Voronoi cells beside empty space (films, drops, gas) now finish
corner by corner from a tree of the sites; the engine no longer repeats its
search with a growing radius. The cells are the same to rounding, and a water
film with a vacuum gap takes about as long per site as a filled box (10
microseconds against 9 on one thread). Boxes far longer than wide work too,
such as 3 by 3 by 10,000 angstroms with 100 sites. A box so thin that one
look-up meets more than 2^24 images of it is an error (`SEAMS_ERR_ARG` from
the C call).
