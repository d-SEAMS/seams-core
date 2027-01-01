# C++

`include/seams.hpp` is the header-only C++ API. It lives in namespace
`seams`, includes `seams.h`, and links `libseams`. Meson installs the
header next to `seams.h`. `pkg-config --cflags seams` and
`find_package(seams)` both put that directory on the include path.
`SEAMS_CXX_HEADER` in `seams-config.cmake` is the installed `seams.hpp`.

## Quickstart

```bash
c++ -std=c++20 -Iinclude docs/examples/cpp_api.cpp -Lbuild/src -lseams -o cpp_api
./cpp_api "$PWD"
```

The eight-atom diamond is cubic. Ice Ih is hexagonal, 128 atoms, with mean
q6-bar 0.562448843702.

```{literalinclude} ../../../docs/examples/cpp_api.cpp
:language: cpp
```

The wider language ABI remains `libseams_lang` (`seams_frame_*`). A program
that only needs `seams.hpp` does not link it. `docs/examples/minimal_cpp.cpp`
is that ABI on the GenIce sI cell.

```{literalinclude} ../../../bindings/cxx/seams_lang.h
:language: cpp
:start-after: LANG_READ_BEGIN
:end-before: LANG_READ_END
```

Its frame-mutation and order-parameter entries are
`seams_frame_set_positions`, `seams_frame_steinhardt_graph`,
`seams_frame_wl`, `seams_frame_q4_q6`, and
`seams_frame_q4_q6_chill`.

```{literalinclude} ../../../bindings/cxx/seams_lang.h
:language: cpp
:start-after: LANG_ORDER_BEGIN
:end-before: LANG_ORDER_END
```

`docs/examples/core_counts.cpp` is the same census on Ice Ih and sII.

```{literalinclude} ../../../docs/examples/core_counts.cpp
:language: cpp
```

```{literalinclude} ../../../docs/examples/minimal_cpp.cpp
:language: cpp
```

`docs/examples/ice.cpp` is the eight-atom C call.

```{literalinclude} ../../../docs/examples/ice.cpp
:language: cpp
```

## Concepts

`System`, `Neighbours`, `Rings`, `Cages`, `Fingerprint`, and `Brine` are
move-only. The destructor frees the C handle. Copying is deleted.

A status other than success throws `seams::Error`. `what()` is
`seams_handle_error`. `code()` is the status integer. `status()` is the
`Status` enumerator.

Coordinates enter as `std::span<const double>`. Paths and site-table text
enter as `std::string_view`. Results come back as values, `std::vector`,
`std::array`, or `std::string`. `Neighbours::pairs` returns the directed
pairs. `Rings` is a range: `begin` and `end` walk the rings.

`Graph`, `ChillRule`, `Label`, `CageLabel`, `SiteKind`, `RingSymmetry`,
`Axis`, `DomainSubset`, and `SoapRoute` are `enum class`. Analyses with several knobs
take an options aggregate. `ChillOptions`, `SteinhardtOptions`,
`CageOptions`, `DistributionOptions`, `BondOptions`, `SoapOptions`, and
the rest default to the published cutoff of 3.5 angstroms.

Methods that return a value are `[[nodiscard]]`. A method that reads a
frame takes a non-const `System` because the C call clears the handle
error. `count` is const.

A handle requires exclusive use. Two frames on two threads may run any
analysis at the same time; the work arrays of every analysis belong to
the calling thread. `set_num_threads` is process-global.

Doxygen comments on `seams.hpp` and `seams.h` are the C++ reference at
`api/index`.

## Ice Ih

`input/traj/ice1h.lammpstrj`, frame 1, every atom, cutoff 3.5 angstrom, one
thread. These numbers are the C++ engine on that frame.

```
ih n 128
ih chill0 0 128 0 0 0 0 0 0 0
ih q3 0.744029547233
ih q4 0.509334928671
ih q6 0.625855471508
ih q6bar 0.562448843702
ih q8 0.229702115021
ih q12 0.421988011385
ih vert 6 0
ih cages 128 0 0 0
ih knn 512
ih rdf 8 4158.664606579 0
ih rcn 26.000000000000
ih cn 4.000000000000
ih hbond 0
ih rho 4 0.030779111111
ih fp 16 256
ih site 8
ih pairs 0 128 0
ih domain 0 0 0
ih prism 0
ih sheet 256
```

`chill0` is the nine original CHILL populations in label order. q3 through
q12 are means. q6bar is the mean of the Lechner-Dellago average. `vert` is
the length of ring 0 and its first atom. `cages` is hexagonal, cubic,
water, both. `knn` is the mutual four-neighbour pair count. `rdf` is the
bin count, the volume in cubic angstroms, and g of the first bin. `rcn` is
the last running coordination. `cn` is the coordination to 3.5 angstroms.
`fp` is the fingerprint key length and the ring-census sum. `site` is atom
0 under `1=waterO`. `pairs` is contacts, cations, and anions under
`1=cationHead`. `domain` is the apolar subset. `prism` is perfect
six-stacks. `sheet` is six-rings in the monolayer histogram.

sI has 46 atoms and 2 cages of signature `512` covering 40 atoms. The XYZ
file has 256 atoms and coordination 43.325490196078 out to 6 angstroms.
The CON file has 4 atoms and 0 hydrogen bonds. Triclinic sH has 136 atoms
and mean q6 0.625601998379.

`symmetry` writes one shell label per atom. `brine` measures a planar front
from an ice flag per atom. `docs/examples/cpp_api.cpp` prints:

```
ice Ih atoms 128 hexagonal 128 q6bar 0.562448843702 shell_ih 128 pockets 0
```

The test rejects any other hexagonal count or q6-bar mean.

## Crystal counts in the interface census

`iface::studyCloud` reports `cnaCrystal` for FCC, HCP, icosahedral
and BCC sites. The BCC cutoff uses two estimates of the lattice
spacing, one from eight half-diagonals and one from six edges. A
444, 555 or 666 signature requires a connected trail through every
bond among the common neighbours. The census and the diamond
classifier share the test that distinguishes two disjoint bonds
from two bonds joined at one site.

## Front velocities and lagged signals

`science::bootstrapSlope` uses the rgsafemath covariance for the point
estimate. Each resampled line and `site::linearFit` centre differences
from the first observation. This preserves the fractional mean between
two large time stamps. The front velocity error divides the residual
norm by the time norm scaled by the square root of the degrees of
freedom. The error can therefore be finite even when its square
exceeds the range of a double. The ring and ice lag calculation reuses the two rows for
each overlap and takes the two norms separately. At extreme magnitudes
the fits and the lag calculation scale each series by a power of two
before taking differences. Slopes, intervals, standard errors and
intercepts use the original units.

`science::criticalSize` reports the compensated mean and sample standard
deviation in the contiguous band around the minimum. It computes the spread
from differences to the first size in the band. A single size gives a
zero spread and a point interval.

For a complete row, `seams::product::mean` divides according to the selected
reduction. `seams::product::meanOfFinite` first excludes infinities and NaNs.
Both return NaN on an empty input. The Neumaier reduction divides the
compensated sum before rounding. Interface depths, group q6 values and
the brine partition coefficient also keep the compensation through
division. Empty groups in these reports have a value of zero.

## Cutoff order parameters

The C and frame interfaces can return q4 and q6 together. They build
the cutoff list once, including when a caller asks for only one of the
two neighbour averages. Each order uses the same arithmetic as a call
for that order alone. Local q4 and q6 share the bond vectors on a
single-species frame.

For neighbour lists keyed by atom ID, `chill::bondOrder` and the direct
classifier compute periodic displacements one row at a time with
rgsafemath. The distance order breaks ties by cloud index. A partial
refresh with `fresh=false` replaces the selected rows, including empty
ones, and preserves the others when the storage dimensions match.

## Nucleus membership

The atom labels and nucleation reports compute the published and OVITO
CHILL+ labels together on one cutoff graph indexed by cloud position.
The published rule uses the four nearest neighbours. OVITO uses the full
row. When two sites coincide, the reports apply each rule separately
to preserve its convention for zero-length bonds. `science::nucleusOf`
leaves the published labels and bond correlations on the cloud.

`seams_q6bar` and `nucleation::analyzeFrame` use the same finite
q6-bar values for the compensated mean, median and ice count.
The count and nucleus membership use a strict lower bound. The
median selection leaves the caller's atom order intact. An empty
set of finite values gives zero for both statistics.

The q6 calculation reuses the cutoff rows when the species filter
includes the whole frame.

The nucleus counts and per-atom labels use the same connected
components of the cutoff graph. An edge counts only when both atoms
pass the selection. A selected atom with no such edge forms a
component of size one. Equal-sized components are ranked by their
union root in cloud order. The `inExtended` column marks the members
of the winning component for the extended CHILL+ selection.

## Continuous shape measure in the engine

For corresponding points, `absor::hornAbsOrientation` maps the target
onto the reference. It solves the Horn matrix with rgsafemath. A power
of two rescales extreme coordinates before the covariance is formed.
The returned scale, RMSD and point errors refer to the original units.
An empty or nonfinite input, a target with zero radius or a shape other
than two equal-sized sets of three-dimensional points returns an error
and a negative RMSD.

The internal `chill::classifyTemplates` compares the nearest 6, 8 or
12 neighbours with simple cubic, body-centred cubic, face-centred
cubic and hexagonal close-packed shells. The bonds between unit
directions determine the pairing. When a single bond crosses the
cutoff, the matcher tries the edge joining the two sites with a
degree error and checks the resulting graph against the template.
The fit uses the displacements in units of their mean length. A
Cartesian cubic shell with exactly the template sites up to a common
scale has zero RMSD. A minimum RMSD above 0.35 gives `other`. A
missing row or one too short for any requested shell gives `other`
without a fit.

Each list row starts with the central atom ID and then gives its
neighbours by ID. The compressed sparse row (CSR) overload reads
cloud indices directly. Its columns omit the centre and need no atom
ID map.

`symm::matchKernel` chooses a proper or reflected fit from the sign
of the covariance determinant. It uses exact triple products when
rounding could change that sign, then solves one frame rotation
with rgsafemath. The reported distances use coordinates
relative to the first atom. The returned translation maps the original
input coordinates onto the template.

With the explicit `"kabsch"` backend, `symm::best` tries 24 proper
starting rotations. For each it alternates minimum-cost assignment and
a proper fit for at most six rounds. Both solves use rgsafemath. A
repeated assignment ends that trial because its fitted rotation cannot
change. A nonfinite input or a failed assignment returns no match.

The internal C++ function `symm::shapeMeasure` fits a shell to an ideal
ice, cage or ring template. A score of zero denotes an exact fit. The
[direct residual calculation](https://github.com/d-SEAMS/seams-core/commit/2c3d1922a)
uses `SEAMS_SUM` for centroids and `SEAMS_PRODUCT` for dot products.
In 2.19.0 subtraction of nearly equal powers can obscure small changes
in the score. The [local symmetry guide](https://docs.dseams.info/explanation/symmetry.html)
works through a hexagon with alternating heights. The installed header
`seams.hpp` does not export this internal function.

## Periodic Voronoi cells

Compute the volume and faces of a site in a 3 Å periodic cube. Even a
one-site cell has six faces because its neighbours are all images of
the same site.

```cpp
#include <seams.hpp>
#include <iostream>

int main() {
  seams::System sites;
  const double xyz[] = {0.3, 0.0, 2.8};
  sites.set_ortho(xyz, 3.0, 3.0, 3.0);
  const auto cells = sites.voronoi();
  const auto data = cells.view();
  std::cout << data.volumes[0] << ' ' << data.n_faces << '\n';
}
```

The program prints `27 6`. `site_offsets[i]` and `site_offsets[i+1]`
delimit the faces of site `i`. `shifts` gives the three lattice
coefficients for each face's neighbour. `face_offsets` delimits the
Cartesian vertex offsets of each face. Keep the `seams::Voronoi` result
alive while using its view.

When sites differ in size, `sites.radical_voronoi(radii)` takes one
finite, nonnegative radius per site in frame order and places the
dividing plane at `(d^2 + r_i^2 - r_k^2) / (2 * d)` from site `i`
toward an image of site `k` at distance `d`. In an 8 by 4 by 4 Å box,
two sites 4 Å apart with radii 1.5 Å and 1.0 Å meet planes at
`(16 + 2.25 - 1) / 8 = 2.15625` Å (`4.3125 / 2`) on both sides of the
larger site.

```cpp
#include <array>
#include <iostream>
#include <seams.hpp>

int main() {
  seams::System sites;
  const std::array xyz{0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
  sites.set_ortho(xyz, 8.0, 4.0, 4.0);
  const std::array radii{1.5, 1.0};
  const auto cells = sites.radical_voronoi(radii);
  const auto data = cells.view();
  std::cout << data.volumes[0] << ' ' << data.volumes[1] << '\n';
}
```

The program prints `69 59` (69 and 59 cubic angstroms, where ordinary
cells have 64 each), using the same `seams::Voronoi` handle and view as
`voronoi()`.

## Errors and ownership

```cpp
try {
  seams::System system;
  system.read("missing.lammpstrj", 1, -1);
} catch (const seams::Error &err) {
  // err.what() is seams_handle_error. err.code() is the status.
}
```

`System` and the result handles are move-only. A move leaves the source
empty. The destructor of an empty handle does nothing. The caller does not
call `seams_*_destroy`.

`bindings/cxx/test_lang.cpp` calls `libseams_lang`. That ABI is separate
from `seams.hpp`.

```{literalinclude} ../../../bindings/cxx/test_lang.cpp
:language: cpp
:lines: 32-43,59-79,104-123,142-161,183-209,321-480,645-651,692-699,709-711,1285-1288,1320-1466
```

`seams_lang_last_error()` returns the reason of the last failed call on the
calling thread, and an empty text after a success. `libseams` keeps its own
text, `seams_last_error_message()`.

`libseams_lang` still exports the former names of two functions,
`seams_last_error` and `seams_path_nframes`. `libseams` has functions of these
names too, and its `seams_path_nframes` takes other arguments. A file that
includes both headers defines `SEAMS_LANG_DISABLE_DEPRECATED` before
`seams_lang.h`. A program that links both libraries puts `-lseams` before
`-lseams_lang`, and the two names are those of the C API.

<!-- API_SYMBOLS_BEGIN -->

## Symbol reference

### seams_frame

Purpose: Opaque frame used by the language bindings.

Parameters: none

Returns: The type itself.

Ownership: No allocation. This is a type.

Errors: None.

Units: handle

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_box

Purpose: Copy the nine LAMMPS cell numbers.

Parameters: frame; box9

Returns: Nothing.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: None.

Units: lengths in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_cages

Purpose: Score hexagonal and double-diamond cage membership.

Parameters: frame; cutoff; type; k; graph; complete; per_atom; n_hex; n_cubic; n_water; n_both

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; k is a dimensionless neighbour count

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_chill

Purpose: Write one original CHILL label per atom.

Parameters: frame; cutoff; type; graph; labels; counts9

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_chill_plus

Purpose: Write one CHILL+ label per atom.

Parameters: frame; cutoff; type; graph; labels; counts9

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_chill_plus_rule

Purpose: Write CHILL+ labels for a named rule.

Parameters: frame; cutoff; type; graph; rule; labels; counts9

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; rule is text

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_chill_rings

Purpose: Run CHILL+ and primitive rings on one neighbour list.

Parameters: frame; cutoff; type; graph; max_ring; skin; labels; counts9; ring_counts; ring_counts_len; times

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; skin in angstrom; phase times in seconds

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_chordless

Purpose: Chordless cycles of one size on a frame.

Parameters: frame; cutoff; type; graph; size; rings; rings_len; n_rings; per_atom

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; size and indices are dimensionless, indices 0-based

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_free

Purpose: Free a language-binding frame.

Parameters: frame

Returns: Nothing.

Ownership: Frees the caller-owned frame. A null pointer is a no-op.

Errors: None.

Units: handle

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_from_arrays

Purpose: Build a frame from coordinates and a cell.

Parameters: xyz; n; box9; types; ids

Returns: A new seams_frame, or NULL when the call cannot build one.

Ownership: The caller owns the frame and frees it with seams_frame_free.

Errors: NULL. seams_lang_last_error() names the reason.

Units: coordinates and box lengths in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_from_species

Purpose: Build a frame and keep molecule ids.

Parameters: xyz; n; box9; types; ids; mols

Returns: A new seams_frame, or NULL when the call cannot build one.

Ownership: The caller owns the frame and frees it with seams_frame_free.

Errors: NULL. seams_lang_last_error() names the reason.

Units: coordinates and box lengths in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_ids

Purpose: Pointer to the atom ids stored on the frame.

Parameters: frame

Returns: A pointer into the frame.

Ownership: The frame owns the memory. It stays valid until seams_frame_free or a call that replaces the coordinates.

Errors: NULL when the frame is null.

Units: dimensionless ids

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_index

Purpose: Return the number of the frame that was read.

Parameters: frame

Returns: The number of the frame in its file, counted from 1, or 0 for a null frame. A frame built from arrays has number 1.

Ownership: No allocation.

Errors: None.

Units: dimensionless index, 1-based in the file

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_monolayer

Purpose: Count rings in sheets of a given area.

Parameters: frame; cutoff; type; max_depth; sheet_area; output_dir; counts; counts_len

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code, also when a file below output_dir could not be written. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; sheet_area in square angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_neighbour_pairs

Purpose: Return the size of the last neighbour list.

Parameters: frame

Returns: The number of directed pairs that the last seams_frame_neighbours call found, or -1 before any such call.

Ownership: No allocation.

Errors: None.

Units: dimensionless count

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_neighbours

Purpose: Build the neighbour list and discard the rows.

Parameters: frame; cutoff; type; graph

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_nop

Purpose: Return the number of atoms in the frame.

Parameters: frame

Returns: The number of atoms in the frame, 0 for a null frame.

Ownership: No allocation.

Errors: None.

Units: dimensionless count

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_positions

Purpose: Pointer to the coordinates stored on the frame.

Parameters: frame

Returns: A pointer into the frame.

Ownership: The frame owns the memory. It stays valid until seams_frame_free or a call that replaces the coordinates.

Errors: NULL when the frame is null.

Units: angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_prisms

Purpose: Count perfect and imperfect prism stacks.

Parameters: frame; cutoff; type; max_depth; output_dir; rows; n_rows

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code, also when a file below output_dir could not be written. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_q4_q6

Purpose: Write local and averaged q4 and q6.

Parameters: frame; cutoff; type; q4; q6; q4bar; q6bar

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; order parameters are dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_q4_q6_chill

Purpose: Write q4, q6, and CHILL+ from one cutoff list.

Parameters: frame; cutoff; type; q4; q6; q4bar; q6bar; labels; counts9

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; order parameters are dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_rdf

Purpose: Radial distribution of one type pair.

Parameters: frame; rmax; nbins; type_i; type_j; r; g; count; volume

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: rmax and r in angstrom; g is dimensionless; volume in cubic angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_rdf2d

Purpose: Two-dimensional radial distribution in a monolayer.

Parameters: frame; cutoff; binwidth; output_dir; r; g

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code, also when a file below output_dir could not be written. seams_lang_last_error() holds the detail.

Units: cutoff, binwidth, and r in angstrom; g is dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_rdf2d_nbin

Purpose: Number of bins in the monolayer RDF.

Parameters: cutoff; binwidth

Returns: The number of bins that seams_frame_rdf2d fills for the same cutoff and binwidth, at least 1. A binwidth that is not positive stands for 0.05 angstrom in both functions.

Ownership: No allocation.

Errors: None.

Units: cutoff and binwidth in angstrom; result is a dimensionless count

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_rdf_nbins

Purpose: Number of bins in the bulk RDF.

Parameters: rmax; nbins

Returns: The number of bins for seams_frame_rdf: nbins when it is positive, else one for each 0.1 angstrom of rmax, at least 1.

Ownership: No allocation.

Errors: None.

Units: rmax in angstrom; nbins is a dimensionless count

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_read

Purpose: Read one frame from a trajectory path.

Parameters: path; frame; type_filter

Returns: A new seams_frame, or NULL when the call cannot build one.

Ownership: The caller owns the frame and frees it with seams_frame_free.

Errors: NULL. seams_lang_last_error() names the reason.

Units: frame index is dimensionless; coordinates in the file are angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_rings

Purpose: Histogram of primitive rings.

Parameters: frame; cutoff; type; graph; max_depth; counts; counts_len

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; counts[k] is a dimensionless ring count

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_select

Purpose: Keep selected oxygens for later classifiers.

Parameters: frame; type; mols; nmol

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: type and molecule ids are dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_set_positions

Purpose: Replace coordinates on an array-built frame.

Parameters: frame; xyz; n; box9

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: coordinates and box lengths in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_signature

Purpose: Count closed cages whose ring census matches a spec.

Parameters: frame; cutoff; type; graph; spec; n_cages; n_atoms

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; n_cages and n_atoms are dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_signature_edge

Purpose: Same cage census with an explicit face-edge window.

Parameters: frame; cutoff; type; graph; spec; edge; n_cages; n_atoms

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; edge lengths in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_signature_vertices

Purpose: Atom indices of one matched cage, sorted.

Parameters: frame; cutoff; type; graph; spec; cage_index; vertices; cap; n_vertices

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner. vertices may be null when the call only asks for the length.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; cage_index, cap, and n_vertices are dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_signature_vertices_edge

Purpose: Atom indices of one matched cage on an explicit face-edge window.

Parameters: frame; cutoff; type; graph; spec; edge; cage_index; vertices; cap; n_vertices

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner. vertices may be null when the call only asks for the length. edge is read during the call.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff and edge lengths in angstrom; cage_index, cap, and n_vertices are dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_steinhardt

Purpose: Local Steinhardt q_l on the cutoff shell.

Parameters: frame; cutoff; type; order_l; ql; qlbar

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; ql is dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_steinhardt_graph

Purpose: Local Steinhardt q_l on a named graph.

Parameters: frame; cutoff; type; order_l; graph; ql; qlbar

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; ql is dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_symmetry

Purpose: Per-atom shell label for Ih, Ic, or stacking disorder.

Parameters: frame; shell_rmsd; labels

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: shell_rmsd is a dimensionless residual; labels are dimensionless codes

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_types

Purpose: Pointer to the atom types stored on the frame.

Parameters: frame

Returns: A pointer into the frame.

Ownership: The frame owns the memory. It stays valid until seams_frame_free or a call that replaces the coordinates.

Errors: NULL when the frame is null.

Units: dimensionless types

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_wl

Purpose: Normalized Steinhardt w_l for degree 4 or 6.

Parameters: frame; cutoff; type; order_l; wl

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; coordinates in angstrom; wl is dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_frames_jump_tau90

Purpose: Time for an H-H vector to rotate 90 degrees.

Parameters: first; second; dt; oxygen_type; hydrogen_type; tau

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: dt and tau in the caller's time unit; types are dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_lang_last_error

Purpose: Reason of the last failed call on this thread, or an empty text after a success.

Parameters: none

Returns: A pointer to library text.

Ownership: The library owns the string. The caller does not free it.

Errors: None.

Units: text

Example: `docs/examples/minimal_cpp.cpp`

### seams_lang_path_nframes

Purpose: Count frames in a trajectory path.

Parameters: path

Returns: The number of frames in a trajectory file, or -1 when it cannot be read.

Ownership: No allocation.

Errors: -1. seams_lang_last_error() names the reason.

Units: dimensionless count

Example: `docs/examples/minimal_cpp.cpp`

### seams_lang_version

Purpose: Version string of the language-binding library.

Parameters: none

Returns: A pointer to library text.

Ownership: The library owns the string. The caller does not free it.

Errors: None.

Units: text

Example: `docs/examples/minimal_cpp.cpp`

### seams_last_error

Purpose: Former name of seams_lang_last_error(), deprecated.

Parameters: none

Returns: A pointer to library text.

Ownership: The library owns the string. The caller does not free it.

Errors: None.

Units: text

Example: `docs/examples/minimal_cpp.cpp`

### seams_path_nframes

Purpose: Former name of seams_lang_path_nframes(), deprecated. The function of this name in libseams takes other arguments.

Parameters: path

Returns: The number of frames in a trajectory file, or -1 when it cannot be read.

Ownership: No allocation.

Errors: -1. seams_lang_last_error() names the reason.

Units: dimensionless count

Example: `docs/examples/minimal_cpp.cpp`

### seams_phase_times

Purpose: Seconds spent in neighbours, CHILL+, and rings.

Parameters: neighbours; chill; rings; reused

Returns: The type itself.

Ownership: No allocation. This is a type.

Errors: None.

Units: times in seconds; reused is 0 or 1

Example: `docs/examples/minimal_cpp.cpp`

### seams_prism_row

Purpose: One row of a prism stack: size, perfect, imperfect.

Parameters: size; perfect; imperfect

Returns: The type itself.

Ownership: No allocation. This is a type.

Errors: None.

Units: dimensionless counts

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_directed_hbonds

Purpose: Directed hydrogen-bond edges sorted by donor, hydrogen, and acceptor.

Parameters: frame; pair_cutoff; dist_cutoff; angle_cutoff; donor_types; n_donor_types; acceptor_types; n_acceptor_types; hydrogen_type; exclude_same_mol; donor; hydrogen; acceptor; d_AH; d_DA; angle; cap; n_out

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: donor, hydrogen, and acceptor are 0-based indices; distances in angstrom; angle in degrees

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_from_hydrogen_cloud

Purpose: Build a frame from a heavy-atom cloud and a separate hydrogen cloud.

Parameters: heavy_xyz; n_heavy; heavy_types; heavy_ids; heavy_mols; hydrogen_xyz; n_hydrogen; hydrogen_types; hydrogen_ids; hydrogen_mols; box9

Returns: A new seams_frame, or NULL when the call cannot build one.

Ownership: The caller owns the frame and frees it with seams_frame_free.

Errors: NULL. seams_lang_last_error() names the reason.

Units: coordinates and box lengths in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_lsi

Purpose: Write Local Structure Index for selected centres and partners.

Parameters: frame; centres; n_centres; partners; n_partners; cutoff; lsi

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer. The frame stays with its owner.

Errors: A non-zero code; seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; LSI in square angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_ring_winding

Purpose: Write periodic winding and contractibility for packed rings.

Parameters: frame; ring_offsets; n_rings; vertices; n_vertices; axis; axis_winding; contractible

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer. The frame stays with its owner.

Errors: A non-zero code; seams_lang_last_error() holds the detail.

Units: dimensionless lattice winding and flags

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_tetrahedral

Purpose: Write tetrahedral order for selected centres and partners.

Parameters: frame; centres; n_centres; partners; n_partners; convention; cutoff; q

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer. The frame stays with its owner.

Errors: A non-zero code; seams_lang_last_error() holds the detail.

Units: cutoff in angstrom; q is dimensionless

Example: `docs/examples/minimal_cpp.cpp`

### seams_graph_rings

Purpose: Find primitive rings in a caller-supplied CSR graph.

Parameters: offsets; n_offsets; columns; n_columns; max_depth; histogram; histogram_len; ring_offsets; ring_offsets_cap; vertices; vertices_cap; n_rings; n_vertices

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every input and output buffer.

Errors: A non-zero code; seams_lang_last_error() holds the detail.

Units: dimensionless indices and counts

Example: `docs/examples/minimal_cpp.cpp`

### SEAMS_LANG_DEPRECATED

Purpose: Mark a former name and name its replacement.

Parameters: msg

Returns: The compiler's attribute, or nothing where it has none.

Ownership: No allocation.

Errors: None.

Units: as named by the parameters

Example: `bindings/cxx/seams_lang.h`

### SEAMS_LANG_DISABLE_DEPRECATED

Purpose: Leave the former names out. A file that includes seams.h too defines it before this header.

Parameters: none

Returns: Nothing. The caller defines it.

Ownership: No allocation.

Errors: None.

Units: as named by the parameters

Example: `tests/test_both_c_interfaces.c`

### seams_chemfiles_load_options

Purpose: Name filters and explicit type assignments for chemfiles-backed input. Declared in bindings/cxx/seams_lang.h.

Parameters: resnames; resname_count; excluded_resnames; excluded_resname_count; atomnames; atomname_count; excluded_atomnames; excluded_atomname_count; type_map; type_map_count

Returns: The type itself.

Ownership: No allocation. This is a type.

Errors: None.

Units: as named by the parameters

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_hbond_edges

Purpose: Hydrogen-bond edges of a frame, sorted by donor, acceptor, and hydrogen. fields is the bitmask of seams_hbond_edges() in seams.h.

Parameters: frame; cutoff; oxygen_type; hydrogen_type; dist_cutoff; angle_cutoff; fields; donor; acceptor; hydrogen; d_DA; angle; cap; n_out

Returns: Zero on success. A non-zero value reports failure.

Ownership: The caller owns every buffer it passed. The frame stays with its owner.

Errors: A non-zero code. seams_lang_last_error() holds the detail.

Units: cutoff in angstrom

Example: `docs/examples/minimal_cpp.cpp`

### seams_frame_read_options

Purpose: Read with chemfiles name filters and type assignments. Declared in bindings/cxx/seams_lang.h.

Parameters: path; frame; type_filter; options

Returns: A new seams_frame, or NULL when the call cannot build one.

Ownership: The caller owns the frame and frees it with seams_frame_free.

Errors: NULL. seams_lang_last_error() names the reason.

Units: coordinates and box lengths in angstrom

Example: `docs/examples/minimal_cpp.cpp`
<!-- API_SYMBOLS_END -->


## Ice Ih

```{figure} ../user/tutorials/molecules/cpp/overlay-web.png
:alt: Ice Ih colored by published CHILL+
:width: 480px

Ice Ih colored by published CHILL+.
```

