# Benchmarks

`seams_bench --case all` runs the bulk analyses on one water or ice frame.

| Case | Work |
| --- | --- |
| `neigh` | Cutoff neighbour list (`nneigh::neighListO`) |
| `q3`, `q6` | Steinhardt bond-order parameters, local and neighbour-averaged |
| `rings` | Primitive (Franzblau) rings up to length 6 |
| `ice` | Topological ice identification (`findHC` then `findDDC`) |

The default input is a periodic ice Ic lattice: 8x8x8 conventional
diamond cells, 4096 molecules, lattice constant 6.37 Å, neighbour
cutoff 3.5 Å. That is the same molecule count as
`input/traj/mW_cubic.lammpstrj`. Pass `--traj` to time a dump instead.
Setup (reading the frame, and any analysis a later case consumes) is
outside the timed region. Each printed line is one full run.

The full trajectory is in the public Hugging Face dataset
`d-SEAMS/seams-core-inputs`. Download and verify its SHA-256 digest
with `input/fetch.py`:

```bash
python3 input/fetch.py mW_cubic.lammpstrj
```

Build from a Release tree (the executable is written to `bbdir-rel/bench/`):

```bash
meson setup bbdir-rel --buildtype=release -Ddebug=true -Dwith_tests=true
meson compile -C bbdir-rel seams_bench
OMP_NUM_THREADS=1 ./bbdir-rel/bench/seams_bench --case all --reps 1
```

`bench/measure.py` compares two binaries. It runs at least 20 rounds,
alternating which binary goes first, then a same-binary A/A band and a
bootstrap 95% interval of the median ratio. Outputs go under
`bench/local/` (gitignored), along with `*.bench.csv`, `*.bench.json`,
and `*.bench.log`.

```bash
python3 bench/measure.py \
  --base bbdir-base/bench/seams_bench \
  --patch bbdir-rel/bench/seams_bench \
  --rounds 20
```

`--lib-path` adds directories to `LD_LIBRARY_PATH` when a binary
was copied out of the build tree and still needs the build's
shared libraries. The timed region is one full analysis after one
warmup, on one thread.

## Cutoff, fits and collective variables

Select these cases by name. For example, to check a modified engine
against a release that predates the cases, use the same driver with
each build's shared library and check the loaded paths with `ldd`.
Both libraries must have the C++ interface and class layout of the driver.

`--case cutoff` builds neighbour lists on a periodic 16 by 16 by 16
grid with spacings 3, 4 and 5 angstrom. Four neighbours lie inside a
radius of 5. Two axial and four diagonal neighbours lie on the boundary.
The driver checks every row against the four interior neighbours before
timing the same list builder as `neigh`.

`--case census` runs the full interface census on the input frame. The
checksum includes the adaptive bond signatures, diamond labels, template
matches and CHILL+ disagreements as counts.

The three fitting cases use their own inputs. Select them explicitly
with `--case horn --case overlay --case assignment` in `measure.py`.
They fit ice Ih, ice Ic and pentagonal dodecahedra on a 1/256 angstrom
grid, at the origin and translated by powers of two. The translation
preserves every input bit of the relative coordinates.

- `horn` fits corresponding points. The exact RMSD is zero.
- `overlay` uses the bond graph, with reflections in half the inputs.
- `assignment` searches from 24 rotations without a given correspondence.

The driver reports the largest RMSD for `horn` and the largest change in
RMSD under translation for the two template searches. These checks run
outside the timer. The timing checksum covers status and point count or
the winning label and assignment length, so compare the errors as well.

`--case switch` reports the largest relative slope error for the 6/12
rational switch against the analytic derivative in long double. It
times 16 passes over 32,768 distances from just above zero through two.
`--case switch13` does the same for 6/13. `--case steep` checks 100/1100
on the part of that grid from 1/8 through 3/2 to keep the reference
derivative in the normal range.

`--case states` evaluates gyration, its volume and a complementary state
on the frame, alternating values alone with values and gradients for
16 evaluations. It also reports the small probability
40 widths from the threshold. The checksums record which side of one
half each value falls on.

## Every analysis beside another build

`seams_operations` times each analysis on a straight and a sheared box.
Its source also compiles against an older checkout, so two versions can be
compared.
`operations.py` runs the two builds in turn on one core and flips their order
each round.

```bash
python3 bench/operations.py \
  --old bbdir-base/bench/seams_operations \
  --new bbdir-rel/bench/seams_operations \
  --rounds 8 --raw bench/local/operations.tsv
```

`--case NAME` keeps the operations whose name contains `NAME`.
The water frames use atom IDs for CHILL, CHILL+, Steinhardt order,
averaged q6 and crystal templates. The q6 bond score uses the same
neighbours by cloud index. The BCC template case uses the eight nearest
neighbours of each iron atom and reports the number identified as BCC.
The two `nucleus` cases report the same extended CHILL+ size. One
counts the membership column in the atom labels. The other reads it
from the frame analysis, which also finds rings up to size six.
The interface case counts sites where the two CHILL+ rules disagree.
The brine census labels liquid pockets and assigns ions in both boxes.
The front velocity, slope interval, critical size and ring lead use 148
observations. The two intervals draw 2000 samples with a fixed seed.
The ice signal lags the ring signal by three observations. The critical
size case counts the frozen sites in a population of 500.

The table has the medians, the type 7 interquartile ranges and the relative
change.
The last column is the largest relative difference between the values of the two
builds.

## C API thread scaling

`capi_thread_scale` calls `seams_cutoff_csr` and `seams_ql_cutoff` on
24x24x24 conventional cells of ice Ic (110592 oxygens, cutoff 3.5 Å, q6)
at 1, 2, 4 and 8 OpenMP threads. Each width must return the one-thread
bytes. `seams_c_last_stages` splits every call into point-cloud
conversion, cutoff-list build, q_l and copy-out; `other_ms` is argument
checks and freeing the temporaries. `capi_thread_scale.txt` here is the
median of 21 calls per width from a release tree:

```bash
./build/capi_thread_scale bench/capi_thread_scale.txt 24 21
```

At 8 threads the cutoff-list build is the larger part of both calls
(about 74% of `seams_cutoff_csr`, 60% of `seams_ql_cutoff`) and speeds up
only by a factor of 2.2 over one thread. The q_l stage speeds up by a factor
of 5.4 and is under a fifth of the time. The point-cloud conversion is serial, so it stays
near 0.8 ms at every width and becomes 15-18% of the 8-thread time.

## Voronoi cells beside Voro++

`bench/voro_compare.cpp` cuts ordinary and radical periodic Voronoi
cells of the same sites through the public C API and through Voro++
(Rycroft 2009). Meson builds `seams_voro_compare` when the compiler
finds Voro++.

Options precede one or more `FRAME RADII` pairs:

```text
seams_voro_compare [--check] [--rounds N] [--threads N] [--tile K] FRAME RADII [FRAME RADII ...]
```

`FRAME` is a trajectory path whose first frame `seams_system_read`
opens, repeated `K` times along each box vector with `--tile K`, or a
synthetic frame with one site per cubic angstrom: `random:N` fills a
cube, and `layer:N` fills a 10 Å slab under 30 Å of vacuum. `RADII` is
`R1,R2,...` with one radius per atom type from type 1 on for radical
cells (random frames draw radii between 0 and `R1`), or `none` for
ordinary cells. `--threads N` sets the thread count and `--rounds N`
sets the number of timed rounds.

With `--check`, the program compares every cell's volume and surface
area and every face's area against Voro++ for the listed frames and for
built-in random boxes of multiple shapes (cut both radical and
ordinary), failing when any difference exceeds `1e-10` cubic or square
angstroms. Check the brine frame with radii for types 1, 3, and 4 (type
2 is absent and set to `0`):

```bash
./bbdir-rel/bench/seams_voro_compare --check \
  input/traj/nacl_front.lammpstrj 1.40,0,1.81,1.02
```

Without `--check`, the two libraries alternate turns on each frame;
within the timed region each builds its search grid and writes volumes,
surfaces, neighbours, areas, and corners into flat arrays. Time the
same frame for radical and ordinary cells over seven rounds:

```bash
./bbdir-rel/bench/seams_voro_compare --rounds 7 \
  input/traj/nacl_front.lammpstrj 1.40,0,1.81,1.02 \
  input/traj/nacl_front.lammpstrj none
```

The timing table prints eight columns: the frame name, site count, face
count, least and median microseconds per site for this library, least
and median microseconds per site for Voro++, and the ratio of Voro++'s
least time to this library's least time.
