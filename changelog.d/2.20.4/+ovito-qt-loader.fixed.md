The Voronoi head-to-head opens the Open Visualization Tool (OVITO)
libraries by absolute path before Qt loads.
OVITO 3.18 includes those libraries and skips a bundled copy when the
host file exists.
The European Environment for Scientific Software Installations
interpreter does not search that host directory.
The loader opens the bundled copies, then the libraries the bundle does
not carry.
The bench driver and the asv benchmark share this loader.
The seams arms keep `LD_LIBRARY_PATH` unset.
