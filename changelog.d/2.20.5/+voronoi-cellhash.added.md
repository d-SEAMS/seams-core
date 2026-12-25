`bench/voronoi_cellhash.py` times `seams_voronoi_find` on one thread.
It hashes each cell and adds the site volumes in order.
A later round must repeat that volume hash.
