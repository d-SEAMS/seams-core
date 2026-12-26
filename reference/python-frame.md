<!-- https://docs.dseams.info/reference/python-frame.md -->

# Python Frame {#python-frame}

Install `pydseamslib` with `pip install pydseamslib`, then import
`pydseams`. Use `pydseams.read` for a trajectory and
`Frame.from_arrays` for Cartesian coordinates. Both return a
`pydseams.Frame`. The examples use the 128 water oxygens in
`input/traj/ice1h.lammpstrj`.

## read {#read}

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> frame.n_atoms
128
```

## steinhardt {#steinhardt}

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> q = frame.steinhardt(6)
>>> sorted(q)
['ql', 'ql_bar']
>>> len(q["ql"])
128
>>> round(sum(q["ql"]) / len(q["ql"]), 6)
0.625855
```

## ring_census {#ring-census}

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> frame.ring_census(6)
{6: 256}
```

## rdf_2d {#rdf-2d}

```python
>>> import tempfile
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> radius, values = frame.rdf_2d(tempfile.mkdtemp(), cutoff=6.0, binwidth=0.5)
>>> len(radius)
12
```

`len(radius)` is `int(cutoff / binwidth)`, here `int(6.0 / 0.5)`.
`values` is `g(r)` on those bin centers.

## monolayer_rings {#monolayer-rings}

```python
>>> import tempfile
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> sheet = frame.monolayer_rings(tempfile.mkdtemp(), sheet_area=1.0, max_depth=6)
>>> sheet[6]["count"]
256
```

## prism_counts {#prism-counts}

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> frame.prism_counts(max_depth=4)
{3: (0, 0), 4: (0, 0)}
```

`max_depth=4` asks for prism sizes 3 and 4.
This cell’s primitive rings are the 256 six-rings, so both sizes are empty and both counts stay 0.

## to_ase {#to-ase}

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> atoms = frame.to_ase()
>>> len(atoms)
128
```

## to_solvis {#to-solvis}

`to_solvis` needs solvis-tools. It returns `solvis.system.System`.

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> type(frame.to_solvis()).__name__
'System'
```

## Classify an ASE configuration {#classify-an-ase-configuration}

`Frame.to_ase` and `Frame.from_ase` share the same coordinates and
periodic cell. Use `select="O"` to analyse water oxygens.

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> from_ase = ds.Frame.from_ase(frame.to_ase(), select=None)
>>> from_ase.chill_plus().hexagonal
128
```

For local structure, use `Frame.tetrahedral_q` and
`Frame.local_structure_index`. Both return one value per site.
Tetrahedral order is NaN for shells with fewer than four
neighbours. LSI is NaN without a neighbour inside the cutoff and
one beyond it. The [Python reference](https://python.dseams.info/reference/python.md)
lists reader options and per-frame analyses.
