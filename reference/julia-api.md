<!-- https://docs.dseams.info/reference/julia-api.md -->

# Julia {#julia}

Documenter-style docstrings from [Dseams.jl](https://github.com/d-SEAMS/Dseams.jl) and the `Seams` package in that repository. `Dseams` is the language front. `Seams` calls `libseams` with `ccall`.

## Native API {#native-api}

Generated from the sources named below. A name on this page is a public call in that language.

### Dseams.CageScore {#dseams-cagescore}

```julia
CageScore
```

Hexagonal and double-diamond membership. The four counts are disjoint.

### Dseams.ChillPlus {#dseams-chillplus}

```julia
ChillPlus
```

CHILL+ labels, per-atom names, and the nine-label histogram.

### Dseams.DirectedHbond {#dseams-directedhbond}

```julia
DirectedHbond One directed bond with persistent atom IDs `donor`, `hydrogen`, and `acceptor`; minimum-image distances `d_DA` and `d_AH` in angstrom; and acceptor-first `angle` in degrees.
```

DirectedHbond One directed bond with persistent atom IDs `donor`, `hydrogen`, and `acceptor`; minimum-image distances `d_DA` and `d_AH` in angstrom; and acceptor-first `angle` in degrees.

### Dseams.Frame {#dseams-frame}

```julia
Frame One frame from `libseams_lang`
```

Frame One frame from `libseams_lang`. The finalizer calls `seams_frame_free`. Do not use `ptr` after the frame is finalized.

### Dseams.HbondLifetime {#dseams-hbondlifetime}

```julia
HbondLifetime(max_lag, dt; origin_stride=1, directed=true) Create a native streaming hydrogen-bond lifetime accumulator
```

HbondLifetime(max_lag, dt; origin_stride=1, directed=true) Create a native streaming hydrogen-bond lifetime accumulator. `max_lag` and `origin_stride` count saved frames, and `dt` is their time spacing. If `directed=false`, the two heavy-atom IDs are unordered. The finalizer frees the native handle; `close(lifetime)` allows explicit release. ```jldoctest julia> lifetime = HbondLifetime(2, 0.5); julia> close(lifetime) ```

### Dseams.Q4Q6 {#dseams-q4q6}

```julia
Q4Q6
```

Local and averaged q4 and q6.

### Dseams.RingHistogram {#dseams-ringhistogram}

```julia
RingHistogram
```

Primitive-ring histogram. `counts` holds the sizes that occur, and `hist\[size\]` is the number of rings of that size, 0 for a size that does not occur. An empty frame, or one with no ring, gives an empty `counts`.

### Dseams.SeamsError {#dseams-seamserror}

```julia
SeamsError
```

A failed `libseams` call. `message` is the text from `seams_handle_error`.

### Dseams.SignatureCages {#dseams-signaturecages}

```julia
SignatureCages
```

Closed cages of one ring census.

### Dseams.SteinhardtOrder {#dseams-steinhardtorder}

```julia
SteinhardtOrder
```

Local Steinhardt `ql` and the Lechner-Dellago `qlbar`.

### Dseams.System {#dseams-system}

```julia
System() One frame from `seams_system_create`
```

System() One frame from `seams_system_create`. The finalizer calls `seams_system_destroy`. Neighbour, ring, and cage handles copied out of it stay valid after `System` is freed. A `System` that has not read a frame holds no atoms: `seams_system_count` is 0 and every analysis throws \[`SeamsError`\](@ref).

### Dseams.cages {#dseams-cages}

```julia
cages(frame; cutoff=3.5, type=0, k=4, graph="seeded") Hexagonal and double-diamond membership
```

cages(frame; cutoff=3.5, type=0, k=4, graph=”seeded”) Hexagonal and double-diamond membership. `cage` is 0 water, 1 hexagonal only, 2 double-diamond only, 3 both. The four counts are disjoint and match `seams cages`. `cutoff` is angstrom. A frame with no atoms gives an empty `cage` and four zero counts.

### Dseams.capi_library_path {#dseams-capi-library-path}

```julia
capi_library_path() The `libseams` behind the re-exported C API: `ENV["SEAMS_LIB"]`, else the one in `libseams_jll`, else `"libseams"` on the loader path
```

capi_library_path() The `libseams` behind the re-exported C API: `ENV\[“SEAMS_LIB”\]`, else the one in `libseams_jll`, else `”libseams”` on the loader path. When `SEAMS_LANG_LIB` or the `libseams_lang` preference names a local engine, `libseams_jll` is not used, so `SEAMS_LIB` names the `libseams` of the same build. It is opened, and fails, as in \[`Dseams.library_path`\](@ref).

### Dseams.chill_plus {#dseams-chill-plus}

```julia
chill_plus(frame; cutoff = 3.5, type = 0, graph = "cutoff") CHILL+ labels
```

chill_plus(frame; cutoff = 3.5, type = 0, graph = “cutoff”) CHILL+ labels. `graph = “cutoff”` (the default) bonds every pair closer than `cutoff`. `graph = “mutual”` bonds the mutual four nearest neighbours; `cutoff + 1.5` only sizes the search cells and does not bound a bond, so an atom with no neighbour within `cutoff` can still be bonded. A frame with no atoms gives empty `labels` and `names` and nine zero counts.

### Dseams.engine_version {#dseams-engine-version}

```julia
engine_version() Version of the engine behind the loaded `libseams_lang`
```

engine_version() Version of the engine behind the loaded `libseams_lang`. ```jldoctest julia> using Dseams julia> VersionNumber(Dseams.engine_version()) >= v”2.14.0” true ```

### Dseams.example_path {#dseams-example-path}

```julia
example_path(name) Path of a trajectory shipped with the package
```

example_path(name) Path of a trajectory shipped with the package. `ice1h.lammpstrj` is a 128-molecule ice Ih cell, `exampleTraj.lammpstrj` a TIP4P/ice frame and `nucleation_f1.lammpstrj` a frame of an mW nucleation run.

### Dseams.features {#dseams-features}

```julia
features() Optional reader backends supported by the loaded `libseams_lang`, returned as `(chemfiles = Bool, readcon = Bool)`
```

features() Optional reader backends supported by the loaded `libseams_lang`, returned as `(chemfiles = Bool, readcon = Bool)`. ```jldoctest julia> using Dseams julia> keys(features()) == (:chemfiles, :readcon) true ```

### Dseams.has_chemfiles {#dseams-has-chemfiles}

```julia
has_chemfiles() `true` when the loaded engine was built with chemfiles support (PDB, GRO, DCD, CIF, and related trajectory formats), `false` when only the native LAMMPS and XYZ readers are built in
```

has_chemfiles() `true` when the loaded engine was built with chemfiles support (PDB, GRO, DCD, CIF, and related trajectory formats), `false` when only the native LAMMPS and XYZ readers are built in. ```jldoctest julia> using Dseams julia> has_chemfiles() isa Bool true ```

### Dseams.has_readcon {#dseams-has-readcon}

```julia
has_readcon() `true` when the loaded engine was built with `readcon-core` support for `.con` trajectories, `false` otherwise
```

has_readcon() `true` when the loaded engine was built with `readcon-core` support for `.con` trajectories, `false` otherwise. ```jldoctest julia> using Dseams julia> has_readcon() isa Bool true ```

### Dseams.ice_ih_path {#dseams-ice-ih-path}

```julia
ice_ih_path() Path of the Ice Ih example, `example_path("ice1h.lammpstrj")`.
```

ice_ih_path() Path of the Ice Ih example, `example_path(“ice1h.lammpstrj”)`.

### Dseams.jump_tau90 {#dseams-jump-tau90}

```julia
jump_tau90(first, second, dt=1.0; oxygen_type=1, hydrogen_type=2) Time for an H-H vector to rotate 90 degrees between two frames
```

jump_tau90(first, second, dt=1.0; oxygen_type=1, hydrogen_type=2) Time for an H-H vector to rotate 90 degrees between two frames. Returns `dt` when any water rotates that far, and `NaN` otherwise: when none does, when a frame has no water, or when `dt` is not positive.

### Dseams.library_path {#dseams-library-path}

```julia
library_path() The `libseams_lang` that Dseams opens, which is the first of 1
```

library_path() The `libseams_lang` that Dseams opens, which is the first of 1. `ENV\[“SEAMS_LANG_LIB”\]`, 2. the `libseams_lang` preference, see \[`Dseams.set_library!`\](@ref), 3. the one in `libseams_jll`, where that has a build for this platform, 4. `”libseams_lang”` on the loader path. The first call into the engine opens it. When it does not open, the error names the setting it came from, the loader’s reason and what to do. A setting that names no library is an error and does not fall through t

### Dseams.neighbour_pairs {#dseams-neighbour-pairs}

```julia
neighbour_pairs(frame; cutoff=3.5, type=0, graph="cutoff") Directed pairs in the neighbour list
```

neighbour_pairs(frame; cutoff=3.5, type=0, graph=”cutoff”) Directed pairs in the neighbour list. The self entry is omitted. A frame with no atoms, or no pair within `cutoff`, has 0 pairs. `graph = “mutual”` is the four nearest neighbours and is not bounded by `cutoff`.

### Dseams.nframes {#dseams-nframes}

```julia
nframes(path) Number of frames in a trajectory
```

nframes(path) Number of frames in a trajectory. Native LAMMPS dumps and XYZ files are always supported; PDB, GRO, and other chemfiles formats are counted when \[`has_chemfiles`\](@ref) is `true`.

### Dseams.nop {#dseams-nop}

```julia
nop(frame) Number of atoms in `frame`.
```

nop(frame) Number of atoms in `frame`.

### Dseams.primitive_rings {#dseams-primitive-rings}

```julia
primitive_rings(frame; cutoff=3.5, type=0, graph="mutual", max_depth=6) Histogram of primitive rings
```

primitive_rings(frame; cutoff=3.5, type=0, graph=”mutual”, max_depth=6) Histogram of primitive rings. Index with the ring size: `rings\[6\]`, which is 0 when there is no such ring. `max_depth` is at least 3, else \[`SeamsError`\](@ref). A frame with no atoms or no ring gives an empty histogram.

### Dseams.q4_q6 {#dseams-q4-q6}

```julia
q4_q6(frame; cutoff=3.5, type=0) Local and Lechner-Dellago q4 and q6 on the cutoff shell
```

q4_q6(frame; cutoff=3.5, type=0) Local and Lechner-Dellago q4 and q6 on the cutoff shell. `cutoff` is angstrom. An atom with an empty shell has 0 for all four values, and a frame with no atoms gives empty vectors.

### Dseams.read_frame {#dseams-read-frame}

```julia
read_frame(path; frame=1, type=0) Read one frame
```

read_frame(path; frame=1, type=0) Read one frame. Native LAMMPS trajectory dumps and XYZ files are always supported; PDB, GRO, DCD, and CIF require \[`has_chemfiles`\](@ref), and `.con` files require \[`has_readcon`\](@ref). `frame` is 1-based. `type = 0` guesses oxygen. A positive type keeps that species. A negative type keeps every atom. A frame that holds no atoms, or none of the kept `type`, is a valid frame with `nop(frame) == 0`, and every analysis accepts it. A `frame` below 1, or past the la

### Dseams.seams_cages {#dseams-seams-cages}

```julia
seams_cages(sys; cutoff=3.5, graph=2, k=4, complete=false) Disjoint cage counts `(n_hex, n_cubic, n_water, n_both)`
```

seams_cages(sys; cutoff=3.5, graph=2, k=4, complete=false) Disjoint cage counts `(n_hex, n_cubic, n_water, n_both)`. The cage handle is freed before return.

### Dseams.seams_chill {#dseams-seams-chill}

```julia
seams_chill(sys; cutoff=3.5, type=0, graph=0, rule=0) Original CHILL labels and nine population counts
```

seams_chill(sys; cutoff=3.5, type=0, graph=0, rule=0) Original CHILL labels and nine population counts. `cutoff` is angstrom. `graph` 0 is cutoff, 1 is mutual. `rule` 0 is published, 1 is OVITO.

### Dseams.seams_contact_pairs {#dseams-seams-contact-pairs}

```julia
seams_contact_pairs(sys, spec) Mutual nearest unlike contacts
```

seams_contact_pairs(sys, spec) Mutual nearest unlike contacts. Returns `(n_pairs, n_cation, n_anion)`.

### Dseams.seams_coordination {#dseams-seams-coordination}

```julia
seams_coordination(sys; rmax=3.5, bins=8, type_i=0, type_j=0) Coordination number integrated to `rmax` angstrom.
```

seams_coordination(sys; rmax=3.5, bins=8, type_i=0, type_j=0) Coordination number integrated to `rmax` angstrom.

### Dseams.seams_density_axis {#dseams-seams-density-axis}

```julia
seams_density_axis(sys; type=0, bins=4, axis=2) Number density along one cell axis
```

seams_density_axis(sys; type=0, bins=4, axis=2) Number density along one cell axis. Returns the density column.

### Dseams.seams_directed_hbonds {#dseams-seams-directed-hbonds}

```julia
seams_directed_hbonds(sys, donor_types, acceptor_types; hydrogen_type=2, cutoff=3.5, dist=2.42, angle=30.0, exclude_same_mol=true) Identify directed donor-hydrogen-acceptor triplets in a system that retains all atom types and molecule IDs
```

seams_directed_hbonds(sys, donor_types, acceptor_types; hydrogen_type=2, cutoff=3.5, dist=2.42, angle=30.0, exclude_same_mol=true) Identify directed donor-hydrogen-acceptor triplets in a system that retains all atom types and molecule IDs. Select heavy-atom donor and acceptor species independently. Return a vector of \[`DirectedHbond`\](@ref) with stored atom IDs, not frame indices. The geometry uses angstrom and degrees; zero angle is linear. A pair may contribute more than one hydrogen. The life

### Dseams.seams_domains {#dseams-seams-domains}

```julia
seams_domains(sys, spec; cutoff=3.5, subset=0) Largest domain
```

seams_domains(sys, spec; cutoff=3.5, subset=0) Largest domain. `subset` 0 is apolar and 1 is polar. Returns `(n_subset, largest, percolation)`.

### Dseams.seams_fingerprint {#dseams-seams-fingerprint}

```julia
seams_fingerprint(sys; cutoff=3.5, hops=2) Frame-key length and the sum of the stored ring census
```

seams_fingerprint(sys; cutoff=3.5, hops=2) Frame-key length and the sum of the stored ring census. The handle is freed before return.

### Dseams.seams_hbond_lifetime_curve {#dseams-seams-hbond-lifetime-curve}

```julia
seams_hbond_lifetime_curve(lifetime) Return `lag_time`, `intermittent`, `continuous`, and `n_origins`
```

seams_hbond_lifetime_curve(lifetime) Return `lag_time`, `intermittent`, `continuous`, and `n_origins`. Intermittent correlation allows a pair to break and reform. Continuous survival requires the pair to be present at every saved frame. `n_origins` counts eligible origin frames at each lag; it decreases as fewer origin frames fit within the trajectory. ```jldoctest julia> lifetime = HbondLifetime(2, 0.5); julia> seams_hbond_lifetime_push!(lifetime, \[11\], \[21\]); julia> seams_hbond_lifetime_push!(

### Dseams.seams_hbond_lifetime_fit {#dseams-seams-hbond-lifetime-fit}

```julia
seams_hbond_lifetime_fit(lifetime; t_start=0.0, t_end=0.0) Fit integrated and single-exponential relaxation times for the intermittent `C_HB(t)` and continuous `S_HB(t)` curves accumulated in `lifetime`
```

seams_hbond_lifetime_fit(lifetime; t_start=0.0, t_end=0.0) Fit integrated and single-exponential relaxation times for the intermittent `C_HB(t)` and continuous `S_HB(t)` curves accumulated in `lifetime`. Setting both `t_start` and `t_end` to `0.0` fits across the full available lag window. Returns `(; tau_c_int, tau_c_exp, tau_s_int, tau_s_exp)`. ```jldoctest julia> lifetime = HbondLifetime(2, 0.5); julia> seams_hbond_lifetime_push!(lifetime, \[11\], \[21\]); julia> seams_hbond_lifetime_push!(lifeti

### Dseams.seams_hbond_lifetime_push! {#dseams-seams-hbond-lifetime-push}

```julia
seams_hbond_lifetime_push!(lifetime, donors, acceptors) seams_hbond_lifetime_push!(lifetime, edges) Add one saved frame
```

seams_hbond_lifetime_push!(lifetime, donors, acceptors) seams_hbond_lifetime_push!(lifetime, edges) Add one saved frame. The integer arrays store persistent atom IDs, or `edges` is the vector from \[`seams_directed_hbonds`\](@ref). An empty frame must still be pushed. Repeated pairs count once per frame. ```jldoctest julia> lifetime = HbondLifetime(1, 0.5); julia> seams_hbond_lifetime_push!(lifetime, \[11\], \[21\]); julia> seams_hbond_lifetime_push!(lifetime, Int\[\], Int\[\]); ```

### Dseams.seams_hbonds {#dseams-seams-hbonds}

```julia
seams_hbonds(sys; cutoff=3.5, oxygen_type=1, hydrogen_type=2, dist=2.42, angle=30.0) Hydrogen-bond count
```

seams_hbonds(sys; cutoff=3.5, oxygen_type=1, hydrogen_type=2, dist=2.42, angle=30.0) Hydrogen-bond count. Distances are angstrom. `angle` is degrees.

### Dseams.seams_monolayer {#dseams-seams-monolayer}

```julia
seams_monolayer(sys; cutoff=3.5, max_depth=6, sheet_area=100.0) Primitive-ring histogram of a monolayer
```

seams_monolayer(sys; cutoff=3.5, max_depth=6, sheet_area=100.0) Primitive-ring histogram of a monolayer. `sheet_area` is square angstrom.

### Dseams.seams_neighbours_knn {#dseams-seams-neighbours-knn}

```julia
seams_neighbours_knn(sys; k=4, cutoff=3.5, mutual=true) Number of neighbour-list columns
```

seams_neighbours_knn(sys; k=4, cutoff=3.5, mutual=true) Number of neighbour-list columns. The handle is freed before return.

### Dseams.seams_prisms {#dseams-seams-prisms}

```julia
seams_prisms(sys; cutoff=3.5) Perfect prism counts by ring size
```

seams_prisms(sys; cutoff=3.5) Perfect prism counts by ring size. Index 7 (1-based) is size 6.

### Dseams.seams_rdf {#dseams-seams-rdf}

```julia
seams_rdf(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Partial radial distribution
```

seams_rdf(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Partial radial distribution. Returns `(r, g, volume)`. `r` is angstrom.

### Dseams.seams_rings_vertices {#dseams-seams-rings-vertices}

```julia
seams_rings_vertices(sys; cutoff=3.5, max_depth=6, index=0) Atom indices of one primitive ring
```

seams_rings_vertices(sys; cutoff=3.5, max_depth=6, index=0) Atom indices of one primitive ring. The ring handle is freed before return. Throws \[`SeamsError`\](@ref) when `index` is out of range, which is every index when the frame has no ring.

### Dseams.seams_running_cn {#dseams-seams-running-cn}

```julia
seams_running_cn(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Running coordination number along the partial RDF.
```

seams_running_cn(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Running coordination number along the partial RDF.

### Dseams.seams_signature_cages {#dseams-seams-signature-cages}

```julia
seams_signature_cages(sys, spec; cutoff=3.5, graph=0) Closed cages of one ring census
```

seams_signature_cages(sys, spec; cutoff=3.5, graph=0) Closed cages of one ring census. Returns `(n_cages, n_atoms)`.

### Dseams.seams_site_table {#dseams-seams-site-table}

```julia
seams_site_table(sys, spec) Per-atom site kind from a site-table spec such as `"1=waterO"`.
```

seams_site_table(sys, spec) Per-atom site kind from a site-table spec such as `”1=waterO”`.

### Dseams.seams_steinhardt {#dseams-seams-steinhardt}

```julia
seams_steinhardt(sys, order; cutoff=3.5, average=false) Local Steinhardt `q_l` on the cutoff shell
```

seams_steinhardt(sys, order; cutoff=3.5, average=false) Local Steinhardt `q_l` on the cutoff shell. `order` is 3, 4, 6, 8, or 12. `average=true` also returns the Lechner-Dellago mean.

### Dseams.seams_system_count {#dseams-seams-system-count}

```julia
seams_system_count(sys) Atom count stored on `sys`, or 0 when the handle is empty.
```

seams_system_count(sys) Atom count stored on `sys`, or 0 when the handle is empty.

### Dseams.seams_system_read {#dseams-seams-system-read}

```julia
seams_system_read(sys, path, frame=1, type_filter=-1) Read one frame into `sys`
```

seams_system_read(sys, path, frame=1, type_filter=-1) Read one frame into `sys`. `frame` is 1-based. A negative filter keeps every atom. The previous frame is kept when the call throws \[`SeamsError`\](@ref). A frame with no atoms, or none of the kept type, is an error, not an empty `System`.

### Dseams.seams_voronoi {#dseams-seams-voronoi}

```julia
seams_voronoi(sys; seed_radius=0.0) Ordinary periodic Voronoi geometry of all sites in the system
```

seams_voronoi(sys; seed_radius=0.0) Ordinary periodic Voronoi geometry of all sites in the system. `seed_radius` is the initial search radius in angstrom; zero chooses it from the site density. The native construction certifies every cell. Return a named tuple with `volumes`, `surface_areas`, zero-based `site_offsets` delimiting faces, `face_areas`, one-based frame indices `neighbours`, `shifts` (3 by number of faces), zero-based `face_offsets` delimiting vertices, and `vertex_offsets` (3 by num

### Dseams.set_library! {#dseams-set-library}

```julia
set_library!(path) set_library!(nothing) Use the `libseams_lang` at `path` (for instance `build/bindings` of a seams-core checkout) instead of the one in `libseams_jll`, or go back to the JLL with `nothing`
```

set_library!(path) set_library!(nothing) Use the `libseams_lang` at `path` (for instance `build/bindings` of a seams-core checkout) instead of the one in `libseams_jll`, or go back to the JLL with `nothing`. Stored in `LocalPreferences.toml` of the active project; restart Julia to take effect.

### Dseams.signature_cages {#dseams-signature-cages}

```julia
signature_cages(frame, spec; cutoff=3.5, type=0, graph="cutoff") Closed cages whose ring census matches `spec`, for example `"512"`
```

signature_cages(frame, spec; cutoff=3.5, type=0, graph=”cutoff”) Closed cages whose ring census matches `spec`, for example `”512”`. A frame with no atoms or no closed cage has 0 cages and 0 atoms.

### Dseams.steinhardt {#dseams-steinhardt}

```julia
steinhardt(frame, order_l; cutoff=3.5, type=0, graph=nothing) Local Steinhardt parameter
```

steinhardt(frame, order_l; cutoff=3.5, type=0, graph=nothing) Local Steinhardt parameter. `order_l` is 3, 4, 6, 8, or 12, and any other degree throws \[`SeamsError`\](@ref). Omitting `graph` uses the cutoff shell. `”mutual”` is the four nearest neighbours, not bounded by `cutoff`. An atom with an empty shell has `ql` and `qlbar` equal to 0, and a frame with no atoms gives empty vectors.

### Dseams.symmetry {#dseams-symmetry}

```julia
symmetry(frame; shell_rmsd=0.12) Per-atom shell label
```

symmetry(frame; shell_rmsd=0.12) Per-atom shell label. 0 is ice Ih, 1 is ice Ic, 2 is stacking disorder, and -1 is anything else, which includes an atom with no neighbours. A frame with no atoms gives an empty vector.

### Seams.ChillLabels {#seams-chilllabels}

```julia
ChillLabels
```

CHILL+ labels and the nine population counts. Iterates as `(labels, counts)`.

### Seams.DirectedHbond {#seams-directedhbond}

```julia
DirectedHbond One directed bond with persistent atom IDs `donor`, `hydrogen`, and `acceptor`; minimum-image distances `d_DA` and `d_AH` in angstrom; and acceptor-first `angle` in degrees.
```

DirectedHbond One directed bond with persistent atom IDs `donor`, `hydrogen`, and `acceptor`; minimum-image distances `d_DA` and `d_AH` in angstrom; and acceptor-first `angle` in degrees.

### Seams.HbondLifetime {#seams-hbondlifetime}

```julia
HbondLifetime(max_lag, dt; origin_stride=1, directed=true) Create a native streaming hydrogen-bond lifetime accumulator
```

HbondLifetime(max_lag, dt; origin_stride=1, directed=true) Create a native streaming hydrogen-bond lifetime accumulator. `max_lag` and `origin_stride` count saved frames, and `dt` is their time spacing. If `directed=false`, the two heavy-atom IDs are unordered. The finalizer frees the native handle; `close(lifetime)` allows explicit release. ```jldoctest julia> lifetime = HbondLifetime(2, 0.5); julia> close(lifetime) ```

### Seams.Q4Q6Pair {#seams-q4q6pair}

```julia
Q4Q6Pair
```

Local q4 and q6. Iterates as `(q4, q6)`.

### Seams.SeamsError {#seams-seamserror}

```julia
SeamsError
```

A failed `libseams` call. `message` is the text from `seams_handle_error`.

### Seams.SixRings {#seams-sixrings}

```julia
SixRings
```

Six-ring count and the fraction of atoms on a six-ring. Iterates as `(count, fraction)`.

### Seams.System {#seams-system}

```julia
System() One frame from `seams_system_create`
```

System() One frame from `seams_system_create`. The finalizer calls `seams_system_destroy`. Neighbour, ring, and cage handles copied out of it stay valid after `System` is freed. A `System` that has not read a frame holds no atoms: `seams_system_count` is 0 and every analysis throws \[`SeamsError`\](@ref).

### Seams.chill_plus {#seams-chill-plus}

```julia
chill_plus(sys; cutoff=3.5, graph=CUTOFF, rule=PUBLISHED) chill_plus(xyz, lengths; kwargs...) CHILL+ on a [`System`](@ref), or on a `3 × n` matrix in an orthorhombic cell
```

chill_plus(sys; cutoff=3.5, graph=CUTOFF, rule=PUBLISHED) chill_plus(xyz, lengths; kwargs…) CHILL+ on a \[`System`\](@ref), or on a `3 × n` matrix in an orthorhombic cell. `cutoff` is angstrom.

### Seams.num_threads {#seams-num-threads}

```julia
num_threads() Width the next analysis call will request.
```

num_threads() Width the next analysis call will request.

### Seams.q4q6 {#seams-q4q6}

```julia
q4q6(sys; cutoff=3.5) Local q4 and q6 on the cutoff shell
```

q4q6(sys; cutoff=3.5) Local q4 and q6 on the cutoff shell. `cutoff` is angstrom.

### Seams.seams_cages {#seams-seams-cages}

```julia
seams_cages(sys; cutoff=3.5, graph=2, k=4, complete=false) Disjoint cage counts `(n_hex, n_cubic, n_water, n_both)`
```

seams_cages(sys; cutoff=3.5, graph=2, k=4, complete=false) Disjoint cage counts `(n_hex, n_cubic, n_water, n_both)`. The cage handle is freed before return.

### Seams.seams_chill {#seams-seams-chill}

```julia
seams_chill(sys; cutoff=3.5, type=0, graph=0, rule=0) Original CHILL labels and nine population counts
```

seams_chill(sys; cutoff=3.5, type=0, graph=0, rule=0) Original CHILL labels and nine population counts. `cutoff` is angstrom. `graph` 0 is cutoff, 1 is mutual. `rule` 0 is published, 1 is OVITO.

### Seams.seams_contact_pairs {#seams-seams-contact-pairs}

```julia
seams_contact_pairs(sys, spec) Mutual nearest unlike contacts
```

seams_contact_pairs(sys, spec) Mutual nearest unlike contacts. Returns `(n_pairs, n_cation, n_anion)`.

### Seams.seams_coordination {#seams-seams-coordination}

```julia
seams_coordination(sys; rmax=3.5, bins=8, type_i=0, type_j=0) Coordination number integrated to `rmax` angstrom.
```

seams_coordination(sys; rmax=3.5, bins=8, type_i=0, type_j=0) Coordination number integrated to `rmax` angstrom.

### Seams.seams_density_axis {#seams-seams-density-axis}

```julia
seams_density_axis(sys; type=0, bins=4, axis=2) Number density along one cell axis
```

seams_density_axis(sys; type=0, bins=4, axis=2) Number density along one cell axis. Returns the density column.

### Seams.seams_directed_hbonds {#seams-seams-directed-hbonds}

```julia
seams_directed_hbonds(sys, donor_types, acceptor_types; hydrogen_type=2, cutoff=3.5, dist=2.42, angle=30.0, exclude_same_mol=true) Identify directed donor-hydrogen-acceptor triplets in a system that retains all atom types and molecule IDs
```

seams_directed_hbonds(sys, donor_types, acceptor_types; hydrogen_type=2, cutoff=3.5, dist=2.42, angle=30.0, exclude_same_mol=true) Identify directed donor-hydrogen-acceptor triplets in a system that retains all atom types and molecule IDs. Select heavy-atom donor and acceptor species independently. Return a vector of \[`DirectedHbond`\](@ref) with stored atom IDs, not frame indices. The geometry uses angstrom and degrees; zero angle is linear. A pair may contribute more than one hydrogen. The life

### Seams.seams_domains {#seams-seams-domains}

```julia
seams_domains(sys, spec; cutoff=3.5, subset=0) Largest domain
```

seams_domains(sys, spec; cutoff=3.5, subset=0) Largest domain. `subset` 0 is apolar and 1 is polar. Returns `(n_subset, largest, percolation)`.

### Seams.seams_fingerprint {#seams-seams-fingerprint}

```julia
seams_fingerprint(sys; cutoff=3.5, hops=2) Frame-key length and the sum of the stored ring census
```

seams_fingerprint(sys; cutoff=3.5, hops=2) Frame-key length and the sum of the stored ring census. The handle is freed before return.

### Seams.seams_hbond_lifetime_curve {#seams-seams-hbond-lifetime-curve}

```julia
seams_hbond_lifetime_curve(lifetime) Return `lag_time`, `intermittent`, `continuous`, and `n_origins`
```

seams_hbond_lifetime_curve(lifetime) Return `lag_time`, `intermittent`, `continuous`, and `n_origins`. Intermittent correlation allows a pair to break and reform. Continuous survival requires the pair to be present at every saved frame. `n_origins` counts eligible origin frames at each lag; it decreases as fewer origin frames fit within the trajectory. ```jldoctest julia> lifetime = HbondLifetime(2, 0.5); julia> seams_hbond_lifetime_push!(lifetime, \[11\], \[21\]); julia> seams_hbond_lifetime_push!(

### Seams.seams_hbond_lifetime_fit {#seams-seams-hbond-lifetime-fit}

```julia
seams_hbond_lifetime_fit(lifetime; t_start=0.0, t_end=0.0) Fit integrated and single-exponential relaxation times for the intermittent `C_HB(t)` and continuous `S_HB(t)` curves accumulated in `lifetime`
```

seams_hbond_lifetime_fit(lifetime; t_start=0.0, t_end=0.0) Fit integrated and single-exponential relaxation times for the intermittent `C_HB(t)` and continuous `S_HB(t)` curves accumulated in `lifetime`. Setting both `t_start` and `t_end` to `0.0` fits across the full available lag window. Returns `(; tau_c_int, tau_c_exp, tau_s_int, tau_s_exp)`. ```jldoctest julia> lifetime = HbondLifetime(2, 0.5); julia> seams_hbond_lifetime_push!(lifetime, \[11\], \[21\]); julia> seams_hbond_lifetime_push!(lifeti

### Seams.seams_hbond_lifetime_push! {#seams-seams-hbond-lifetime-push}

```julia
seams_hbond_lifetime_push!(lifetime, donors, acceptors) seams_hbond_lifetime_push!(lifetime, edges) Add one saved frame
```

seams_hbond_lifetime_push!(lifetime, donors, acceptors) seams_hbond_lifetime_push!(lifetime, edges) Add one saved frame. The integer arrays store persistent atom IDs, or `edges` is the vector from \[`seams_directed_hbonds`\](@ref). An empty frame must still be pushed. Repeated pairs count once per frame. ```jldoctest julia> lifetime = HbondLifetime(1, 0.5); julia> seams_hbond_lifetime_push!(lifetime, \[11\], \[21\]); julia> seams_hbond_lifetime_push!(lifetime, Int\[\], Int\[\]); ```

### Seams.seams_hbonds {#seams-seams-hbonds}

```julia
seams_hbonds(sys; cutoff=3.5, oxygen_type=1, hydrogen_type=2, dist=2.42, angle=30.0) Hydrogen-bond count
```

seams_hbonds(sys; cutoff=3.5, oxygen_type=1, hydrogen_type=2, dist=2.42, angle=30.0) Hydrogen-bond count. Distances are angstrom. `angle` is degrees.

### Seams.seams_monolayer {#seams-seams-monolayer}

```julia
seams_monolayer(sys; cutoff=3.5, max_depth=6, sheet_area=100.0) Primitive-ring histogram of a monolayer
```

seams_monolayer(sys; cutoff=3.5, max_depth=6, sheet_area=100.0) Primitive-ring histogram of a monolayer. `sheet_area` is square angstrom.

### Seams.seams_neighbours_knn {#seams-seams-neighbours-knn}

```julia
seams_neighbours_knn(sys; k=4, cutoff=3.5, mutual=true) Number of neighbour-list columns
```

seams_neighbours_knn(sys; k=4, cutoff=3.5, mutual=true) Number of neighbour-list columns. The handle is freed before return.

### Seams.seams_prisms {#seams-seams-prisms}

```julia
seams_prisms(sys; cutoff=3.5) Perfect prism counts by ring size
```

seams_prisms(sys; cutoff=3.5) Perfect prism counts by ring size. Index 7 (1-based) is size 6.

### Seams.seams_rdf {#seams-seams-rdf}

```julia
seams_rdf(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Partial radial distribution
```

seams_rdf(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Partial radial distribution. Returns `(r, g, volume)`. `r` is angstrom.

### Seams.seams_rings_vertices {#seams-seams-rings-vertices}

```julia
seams_rings_vertices(sys; cutoff=3.5, max_depth=6, index=0) Atom indices of one primitive ring
```

seams_rings_vertices(sys; cutoff=3.5, max_depth=6, index=0) Atom indices of one primitive ring. The ring handle is freed before return. Throws \[`SeamsError`\](@ref) when `index` is out of range, which is every index when the frame has no ring.

### Seams.seams_running_cn {#seams-seams-running-cn}

```julia
seams_running_cn(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Running coordination number along the partial RDF.
```

seams_running_cn(sys; rmax=6.0, bins=8, type_i=0, type_j=0) Running coordination number along the partial RDF.

### Seams.seams_signature_cages {#seams-seams-signature-cages}

```julia
seams_signature_cages(sys, spec; cutoff=3.5, graph=0) Closed cages of one ring census
```

seams_signature_cages(sys, spec; cutoff=3.5, graph=0) Closed cages of one ring census. Returns `(n_cages, n_atoms)`.

### Seams.seams_site_table {#seams-seams-site-table}

```julia
seams_site_table(sys, spec) Per-atom site kind from a site-table spec such as `"1=waterO"`.
```

seams_site_table(sys, spec) Per-atom site kind from a site-table spec such as `”1=waterO”`.

### Seams.seams_steinhardt {#seams-seams-steinhardt}

```julia
seams_steinhardt(sys, order; cutoff=3.5, average=false) Local Steinhardt `q_l` on the cutoff shell
```

seams_steinhardt(sys, order; cutoff=3.5, average=false) Local Steinhardt `q_l` on the cutoff shell. `order` is 3, 4, 6, 8, or 12. `average=true` also returns the Lechner-Dellago mean.

### Seams.seams_system_count {#seams-seams-system-count}

```julia
seams_system_count(sys) Atom count stored on `sys`, or 0 when the handle is empty.
```

seams_system_count(sys) Atom count stored on `sys`, or 0 when the handle is empty.

### Seams.seams_system_read {#seams-seams-system-read}

```julia
seams_system_read(sys, path, frame=1, type_filter=-1) Read one frame into `sys`
```

seams_system_read(sys, path, frame=1, type_filter=-1) Read one frame into `sys`. `frame` is 1-based. A negative filter keeps every atom. The previous frame is kept when the call throws \[`SeamsError`\](@ref). A frame with no atoms, or none of the kept type, is an error, not an empty `System`.

### Seams.seams_voronoi {#seams-seams-voronoi}

```julia
seams_voronoi(sys; seed_radius=0.0) Ordinary periodic Voronoi geometry of all sites in the system
```

seams_voronoi(sys; seed_radius=0.0) Ordinary periodic Voronoi geometry of all sites in the system. `seed_radius` is the initial search radius in angstrom; zero chooses it from the site density. The native construction certifies every cell. Return a named tuple with `volumes`, `surface_areas`, zero-based `site_offsets` delimiting faces, `face_areas`, one-based frame indices `neighbours`, `shifts` (3 by number of faces), zero-based `face_offsets` delimiting vertices, and `vertex_offsets` (3 by num

### Seams.set_num_threads {#seams-set-num-threads}

```julia
set_num_threads(n) OpenMP width for later analysis
```

set_num_threads(n) OpenMP width for later analysis. `n = 0` restores the saved default. A negative width throws \[`SeamsError`\](@ref). The width is process-global.

### Seams.set_ortho! {#seams-set-ortho}

```julia
set_ortho!(sys, xyz, lengths) Store a `3 × n` coordinate matrix in an orthorhombic cell at the origin
```

set_ortho!(sys, xyz, lengths) Store a `3 × n` coordinate matrix in an orthorhombic cell at the origin. `lengths` is `(lx, ly, lz)` in angstrom. The library copies the arrays.

### Seams.six_rings {#seams-six-rings}

```julia
six_rings(sys; cutoff=3.5) Primitive six-ring count and the fraction of atoms on a six-ring
```

six_rings(sys; cutoff=3.5) Primitive six-ring count and the fraction of atoms on a six-ring. The ring handle is freed before this function returns.

### Seams.version {#seams-version}

```julia
version() Version text from `seams_version_string`
```

version() Version text from `seams_version_string`. The caller does not free it.

## C API {#c-api}

Each native call and the `seams.h` or `seams_lang.h` function it uses. The C column is the stable ABI.

| Native | C |
| --- | --- |
| Dseams.CageScore | no direct C call |
| Dseams.ChillPlus | no direct C call |
| Dseams.DirectedHbond | no direct C call |
| Dseams.Frame | seams_frame_free |
| Dseams.HbondLifetime | seams_hbond_tcf_create |
| Dseams.Q4Q6 | no direct C call |
| Dseams.RingHistogram | no direct C call |
| Dseams.SeamsError | no direct C call |
| Dseams.SignatureCages | no direct C call |
| Dseams.SteinhardtOrder | no direct C call |
| Dseams.System | seams_system_create, seams_system_destroy |
| Dseams.cages | seams_frame_cages |
| Dseams.capi_library_path | no direct C call |
| Dseams.chill_plus | seams_frame_chill_plus |
| Dseams.engine_version | seams_lang_version, seams_last_error |
| Dseams.example_path | no direct C call |
| Dseams.features | no direct C call |
| Dseams.has_chemfiles | seams_frame_free |
| Dseams.has_readcon | seams_frame_free |
| Dseams.ice_ih_path | no direct C call |
| Dseams.jump_tau90 | seams_frames_jump_tau90 |
| Dseams.library_path | no direct C call |
| Dseams.neighbour_pairs | seams_frame_neighbour_pairs, seams_frame_neighbours |
| Dseams.nframes | seams_path_nframes |
| Dseams.nop | seams_frame_chill_plus, seams_frame_nop |
| Dseams.primitive_rings | seams_frame_rings |
| Dseams.q4_q6 | seams_frame_q4_q6 |
| Dseams.read_frame | seams_frame_read |
| Dseams.seams_cages | seams_cages, seams_cages_counts, seams_cages_destroy |
| Dseams.seams_chill | seams_chill |
| Dseams.seams_contact_pairs | seams_contact_pairs |
| Dseams.seams_coordination | seams_coordination |
| Dseams.seams_density_axis | seams_density_axis |
| Dseams.seams_directed_hbonds | seams_directed_hbonds, seams_system_count, seams_system_ids |
| Dseams.seams_domains | seams_domains |
| Dseams.seams_fingerprint | seams_fingerprint, seams_fingerprint_destroy, seams_fingerprint_key, seams_fingerprint_rings |
| Dseams.seams_hbond_lifetime_curve | seams_hbond_tcf_curve |
| Dseams.seams_hbond_lifetime_fit | seams_hbond_tcf_fit |
| Dseams.seams_hbond_lifetime_push! | seams_hbond_tcf_push |
| Dseams.seams_hbonds | seams_hbonds |
| Dseams.seams_monolayer | seams_monolayer |
| Dseams.seams_neighbours_knn | seams_neighbours_copy, seams_neighbours_destroy, seams_neighbours_knn |
| Dseams.seams_prisms | seams_prisms |
| Dseams.seams_rdf | seams_rdf |
| Dseams.seams_rings_vertices | seams_rings_destroy, seams_rings_find, seams_rings_vertices |
| Dseams.seams_running_cn | seams_running_cn |
| Dseams.seams_signature_cages | seams_signature_cages |
| Dseams.seams_site_table | seams_site_table |
| Dseams.seams_steinhardt | seams_steinhardt |
| Dseams.seams_system_count | seams_system_count |
| Dseams.seams_system_read | seams_system_read |
| Dseams.seams_voronoi | seams_voronoi_destroy, seams_voronoi_find, seams_voronoi_get_view |
| Dseams.set_library! | no direct C call |
| Dseams.signature_cages | seams_frame_signature |
| Dseams.steinhardt | seams_frame_steinhardt, seams_frame_steinhardt_graph |
| Dseams.symmetry | seams_frame_symmetry |
| Seams.ChillLabels | no direct C call |
| Seams.DirectedHbond | no direct C call |
| Seams.HbondLifetime | seams_hbond_tcf_create |
| Seams.Q4Q6Pair | no direct C call |
| Seams.SeamsError | no direct C call |
| Seams.SixRings | no direct C call |
| Seams.System | seams_system_create, seams_system_destroy |
| Seams.chill_plus | seams_chill_plus, seams_system_count |
| Seams.num_threads | seams_get_num_threads, seams_system_set_ortho |
| Seams.q4q6 | seams_q4q6, seams_system_count |
| Seams.seams_cages | seams_cages, seams_cages_counts, seams_cages_destroy |
| Seams.seams_chill | seams_chill |
| Seams.seams_contact_pairs | seams_contact_pairs |
| Seams.seams_coordination | seams_coordination |
| Seams.seams_density_axis | seams_density_axis |
| Seams.seams_directed_hbonds | seams_directed_hbonds, seams_system_count, seams_system_ids |
| Seams.seams_domains | seams_domains |
| Seams.seams_fingerprint | seams_fingerprint, seams_fingerprint_destroy, seams_fingerprint_key, seams_fingerprint_rings |
| Seams.seams_hbond_lifetime_curve | seams_hbond_tcf_curve |
| Seams.seams_hbond_lifetime_fit | seams_hbond_tcf_fit |
| Seams.seams_hbond_lifetime_push! | seams_hbond_tcf_push |
| Seams.seams_hbonds | seams_hbonds |
| Seams.seams_monolayer | seams_monolayer |
| Seams.seams_neighbours_knn | seams_neighbours_copy, seams_neighbours_destroy, seams_neighbours_knn |
| Seams.seams_prisms | seams_prisms |
| Seams.seams_rdf | seams_rdf |
| Seams.seams_rings_vertices | seams_rings_destroy, seams_rings_find, seams_rings_vertices |
| Seams.seams_running_cn | seams_running_cn |
| Seams.seams_signature_cages | seams_signature_cages |
| Seams.seams_site_table | seams_site_table |
| Seams.seams_steinhardt | seams_steinhardt |
| Seams.seams_system_count | seams_system_count |
| Seams.seams_system_read | seams_system_read |
| Seams.seams_voronoi | seams_voronoi_destroy, seams_voronoi_find, seams_voronoi_get_view |
| Seams.set_num_threads | seams_set_num_threads |
| Seams.set_ortho! | seams_system_set_ortho |
| Seams.six_rings | seams_rings_destroy, seams_rings_find, seams_rings_fraction, seams_rings_histogram |
| Seams.version | seams_set_num_threads, seams_version_string |
