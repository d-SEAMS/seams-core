<!-- https://docs.dseams.info/fronts/python.md -->

# Python {#python}

Classify ice Ih from Python. The recording uses `input/traj/ice1h.lammpstrj`: `seams read` prints `nop 128`, and published CHILL+ at a 3.5 angstrom cutoff prints `nop 128 hexagonal 128`.

The binding is [d-SEAMS/PydSEAMSlib](https://github.com/d-SEAMS/PydSEAMSlib). Install `pydseamslib` and import `pydseams`. The worked example and the symbol list are the [PydSEAMSlib documentation](https://d-seams.github.io/PydSEAMSlib/).

```bash
pip install pydseamslib
```

Run from the seams-core checkout.

```python
import pydseams as ds

frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
assert frame.chill_plus().hexagonal == frame.n_atoms == 128
```

The CLI prints the same ice Ih census. The box is orthorhombic and every oxygen is hexagonal:

```bash
seams read input/traj/ice1h.lammpstrj
seams chill-plus input/traj/ice1h.lammpstrj --cutoff 3.5 --type 1
```

```default
nop 128 frame 1 box 15.6457 14.7071 18.073
nop 128 hexagonal 128
```

Package names and the libraries they link are the [Python API](../stable/python.md).
