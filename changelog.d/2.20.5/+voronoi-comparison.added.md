`bench/voronoi_h2h.py` times `seams_voronoi_find` and
`voronoiFacetWeights`.
It compares a base build, freud and the Open Visualization Tool (OVITO).
Every arm runs in its own process on one pinned core with one thread.
The arm order reverses every other round, and the raw logs stay.
The Snakemake rules `voronoi_h2h`, `voronoi_asv`, `voronoi_summary` and
`voronoi_campaign` run it on eight systems and cross-check it with asv.
`input/fetch.py` fetches the figshare trajectories by name.
