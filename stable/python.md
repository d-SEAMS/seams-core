<!-- https://docs.dseams.info/stable/python.md -->

# Python {#python}

Install the `pydseamslib` distribution and import `pydseams`.
Use `pydseams.read` for trajectories and `pydseams.Frame.from_arrays`
for Cartesian coordinates.

The package and its symbol list are [d-SEAMS/PydSEAMSlib](https://github.com/d-SEAMS/PydSEAMSlib). The rendered reference is [PydSEAMSlib](https://d-seams.github.io/PydSEAMSlib/).

```bash
pip install pydseamslib
```

On `input/traj/ice1h.lammpstrj`, `frame.chill_plus().hexagonal`
is 128. Use `frame.ice_labels` for one label per site. The same
cutoff graph and classification in the CLI print:

```default
nop 128 frame 1 box 15.6457 14.7071 18.073
nop 128 hexagonal 128
```

The first classification is the [Python tutorial](../fronts/python.md).
