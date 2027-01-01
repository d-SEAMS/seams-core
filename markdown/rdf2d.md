# In-plane RDF

The Lua scripts live in [yodaStruct](https://github.com/d-SEAMS/yodaStruct).
This repository is the C++ engine.

Figshare:
[In-plane 2D RDF LAMMPS Trajectory](https://figshare.com/articles/In_plane_2D_RDF_LAMMPS_Trajectory/11448711).
fMSI at 320 K. The pair histogram is normalized to an ideal gas.

`seams rdf` is the three-dimensional partial RDF. The in-plane
histogram in the examples is a separate entry point.

## Python

```python
import pydseams as ds

frame = ds.read("dump-320.lammpstrj")
r, g = frame.rdf_2d(output_dir="output/", cutoff=12.0, binwidth=0.05)
```

`rdf_2d` returns bin centers and `g(r)`. The engine also writes
`topoMonolayer/rdf.dat` under `output_dir`.

## Lua

Compiled name: `dseams.core.calcRDF`.
`example_lua/monolayer/script.lua` calls it. `dseams.rdf` is the
three-dimensional RDF.

## References

1. The in-plane RDF example in the 2020 d-SEAMS paper,
   doi:[10.1021/acs.jcim.0c00031](https://doi.org/10.1021/acs.jcim.0c00031).
