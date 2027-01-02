# compute dseams

`compute dseams` writes the CHILL+ label of each atom with `seams_chill_plus`.
Its source is `engines/lammps/compute_dseams.cpp` and `compute_dseams.h`,
which Meson also builds as `dseamsplugin.so` (`plugin load`). This directory
contains `build_compute.sh`, `in.dseams`, and `water.data` (four oxygen sites).

`build_compute.sh PREFIX [LAMMPS_SRC]` builds LAMMPS with the style compiled
in and runs `in.dseams`. `PREFIX` is an installed d-SEAMS with `seams.h` and
`seams.pc`; flags come from `pkg-config seams`. Without `LAMMPS_SRC`, it
clones LAMMPS `stable_22Jul2025_update5` into `.lammps-src` at the repository
root. It copies the two files into `src/` and builds `lmp` with CMake in
`build-dseams` inside that tree, with the `MOLECULE` package for atom styles
with molecule IDs. `BUILD_MPI=on` links MPI (default `off`), and `JOBS` sets
the number of compilers (default: all processors). By hand, copy the two
files into `LAMMPS/src` and build with `pkg-config --cflags --libs seams`.

`in.dseams` reads `water.data` with `pair_style zero`, runs zero steps, and
writes `dump.chill`, whose last column is the label. Run it with the style
compiled in, or with a stock LAMMPS built with the `PLUGIN` package:

```bash
lmp -in in.dseams
lmp -in in.dseams -var plugin /path/to/dseamsplugin.so
```

All keywords are optional. `cutoff R` sets the cutoff in angstrom (default
`3.5`). `graph cutoff|mutual` picks the graph (default `cutoff`; `mutual`
keeps the mutual four nearest neighbours). `rule published|ovito` picks the
rule (default `published`). `type I` scores LAMMPS type `I` as water oxygens.
`mol water` scores the type that occurs once in each multi-atom molecule and
needs an atom style with molecule IDs. A group with multiple types that sets
neither `type` nor `mol water` is an error. Group atoms that are not scored
read `6` (unclassified); atoms outside the group read `-1`.

Label numbers match `seams chill-plus`: `0` cubic, `1` hexagonal, `2` water,
`3` interfacial, `4` clathrate, `5` interClathrate, `6` unclassified.

To score the atoms of one molecule, give the compute a LAMMPS group:
`group one molecule ID`, then `compute ice one dseams type I`.

The compute takes positions from LAMMPS and builds its own neighbour list; it
does not use the LAMMPS neighbour list. On multiple MPI ranks, it gathers the
atoms of the group on rank 0, labels the whole cell once with
`seams_chill_plus`, and gives each rank the labels of its own atoms, so the
labels do not depend on the number of ranks. The engine workflow runs the
plugin on one and two MPI ranks against `seams chill-plus` and runs
`in.dseams`; `tests/test_phase.cpp` compares the last column of `dump.chill`
with `seams_chill_plus_flat`.
