<!-- https://docs.dseams.info/user/howto/bindings.md -->

# Use a language binding {#use-a-language-binding}

This repository builds the engine, the C API `libseams` (`include/seams.h`),
the C ABI `libseams_lang` (`bindings/cxx/seams_lang.h`), and the `seams`
command.

[C](../../stable/c.md) and [C++](../../stable/cpp.md) document those libraries.

Every other language is its own repository, with its own documentation,
tests, and releases. The Python package for this engine is `pydseamslib`.
Each repository’s README has the install command.

## Languages {#languages}

| Language | Repository | Package | Links |
| --- | --- | --- | --- |
| Python | d-SEAMS/PydSEAMSlib | pydseamslib | libseams, libseams_lang |
| Lua, Fennel | d-SEAMS/yodaStruct | dseams, require("dseams") | libseams |
| R | d-SEAMS/dseams-r | dseams | libseams, libseams_lang |
| Julia | d-SEAMS/Dseams.jl | Dseams | libseams_lang, libseams |
| Rust | d-SEAMS/dseams-rs | crates dseams-sys, dseams | libseams |
| Fortran | d-SEAMS/dseams-fortran | fpm Git dependency dseams | libseams |

Install `pydseamslib` and import `pydseams`. Read trajectories with
`pydseams.read` and load Cartesian coordinates with
`pydseams.Frame.from_arrays`.
The [Python Frame](../../reference/python-frame.md) page lists common analyses.

`Dseams` calls `libseams_lang` for a frame and `libseams` for the
re-exported `seams_*` functions. The same repository includes `Seams`,
an example of the `libseams` C API.
The R package compiles the engine it ships or links an installed engine.
It uses both `libseams` and `libseams_lang`.

The language manuals contain the runnable examples, including the
hydrogen-bond lifetime and periodic Voronoi workflows. Start with the
manual for the language you use:

- [Python](https://python.dseams.info/)
- [Lua and Fennel](https://lua.dseams.info/)
- [R](https://r.dseams.info/)
- [Julia](https://julia.dseams.info/)
- [Rust](https://rust.dseams.info/)
- [Fortran](https://fortran.dseams.info/)

## Ice Ih {#ice-ih}

`input/traj/ice1h.lammpstrj` is one orthorhombic frame of ice Ih: 128
oxygens, every atom LAMMPS type 1. The path is relative to a seams-core
checkout. Published CHILL+ labels all 128 oxygens hexagonal. The
cutoff graph has 256 primitive six-rings and the mean local
`q6` at 3.5 Å is 0.625855.

```python
>>> import pydseams as ds
>>> frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
>>> frame.n_atoms
128
>>> frame.ring_census(6)
{6: 256}
>>> q6 = frame.steinhardt(6)["ql"]
>>> round(sum(q6) / len(q6), 6)
0.625855
>>> frame.chill_plus().hexagonal
128
```

These four commands print that census. `seams rings` prints two lines,
and the other three commands print one line each. `seams steinhardt`
also prints the Lechner-Dellago q6-bar. `seams cn` with this cutoff and
type prints `nI 128`, the number of atoms in the coordination sum.

```bash
seams read input/traj/ice1h.lammpstrj
seams rings input/traj/ice1h.lammpstrj --cutoff 3.5 --type 1
seams steinhardt input/traj/ice1h.lammpstrj --cutoff 3.5 --l 6 --type 1
seams chill-plus input/traj/ice1h.lammpstrj --cutoff 3.5 --type 1
```

```text
nop 128 frame 1 box 15.6457 14.7071 18.073
nop 128 rings 256
6 256
nop 128 q6 0.625855 q6bar 0.562449
nop 128 hexagonal 128
```

`pydseams.Frame.from_ase` accepts periodic ASE configurations. The
[Python Frame](../../reference/python-frame.md) page runs that
conversion on this file.

## What the bindings share {#what-the-bindings-share}

The classifiers run in the engine, and every binding calls those
functions. `seams_q4q6` in `include/seams.h` and `seams_frame_q4_q6` in
`bindings/cxx/seams_lang.h` compute cutoff-shell q4 and q6.
`seams steinhardt` prints the local mean and the Lechner-Dellago average
for each degree named by `--l`. The default is `4,6`. The accepted
degrees are 3, 4, 6, 8, and 12. Degrees 3 and 12 are the Zeron hydrate
pair. [Local q4 and q6](q4-q6.md) is that command.

## Recordings {#recordings}

Each binding below has a short screencast.
The full set is on the [videos](../../videos/index.md) page.

### C {#c}

### C++ {#id2}

### Fortran {#id3}

### Python {#id4}

### Rust {#id5}

### Julia {#id6}

### R {#id7}

### Lua and Fennel {#id8}
