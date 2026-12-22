Two atoms are cutoff neighbours when their nearest images are strictly
closer than the cutoff. A pair within rounding of the cutoff is settled
exactly from the stored coordinates, box edges and tilts. In a tilted
cell the edges are the ones `seams_system_box` returns. The cell lists,
the slab window, the skin lists and the linkcell search return the same
pairs for any box origin, atom order and thread count, as long as the
atoms are less than about 1e154 angstrom apart. In a tilted cell with
65536 or more rows of images inside the cutoff, or with two atoms more
than about 2^200 edges apart, the nearest image in double precision
decides instead. The list of a perfect crystal with a shell exactly at
the cutoff takes several times longer to build. Shell tests inside single
descriptors, such as the donor-acceptor distance of a hydrogen bond, are
unchanged.
