<!-- https://docs.dseams.info/reference/python-api.md -->

# Python {#python}

Install `pydseamslib` and import `pydseams`. Signatures, parameters, returns, and examples are read from the docstrings in [d-SEAMS/PydSEAMSlib](https://github.com/d-SEAMS/PydSEAMSlib). The C column is taken from the native bindings and from `seams_*` calls in the function.

## Native API {#native-api}

Generated from the sources named below. A name on this page is a public call in that language.

### pydseams.CageMatches {#pydseams-cagematches}

```python
pydseams.CageMatches
```

Closed polyhedra returned by a signature search.

### pydseams.CageMatches.n_atoms {#pydseams-cagematches-n-atoms}

```python
pydseams.CageMatches.n_atoms
```

Number of distinct vertices found by the search.

### pydseams.CageScore {#pydseams-cagescore}

```python
pydseams.CageScore
```

Per-atom hexagonal-cage (HC) and double-diamond-cage (DDC) flags. A molecule in an HC is ice Ih; a molecule in a DDC is ice Ic. Membership is a boolean per analysed atom. Parameters hc : sequence of bool True when the atom belongs to at least one hexagonal cage. ddc : sequence of bool True when the atom belongs to at least one double-diamond cage. Attributes hc : list of bool Per-atom HC membership. ddc : list of bool Per-atom DDC membership.

### pydseams.CageScore.n_ic {#pydseams-cagescore-n-ic}

```python
pydseams.CageScore.n_ic
```

Number of atoms flagged DDC (ice Ic).

### pydseams.CageScore.n_ih {#pydseams-cagescore-n-ih}

```python
pydseams.CageScore.n_ih
```

Number of atoms flagged HC (ice Ih).

### pydseams.CageScore.n_water {#pydseams-cagescore-n-water}

```python
pydseams.CageScore.n_water
```

Number of atoms in neither cage.

### pydseams.ContactPairs {#pydseams-contactpairs}

```python
pydseams.ContactPairs
```

Mutual nearest unlike ion pairs returned by :meth:`Frame.pairs`.

### pydseams.DensityProfile {#pydseams-densityprofile}

```python
pydseams.DensityProfile
```

Cartesian number-density profile returned by :meth:`Frame.density`.

### pydseams.DomainStats {#pydseams-domainstats}

```python
pydseams.DomainStats
```

Largest connected site domain returned by :meth:`Frame.domain`.

### pydseams.DualOccupancy {#pydseams-dualoccupancy}

```python
pydseams.DualOccupancy
```

Radius and inside occupancy of the same guests in the same cages.

### pydseams.Frame {#pydseams-frame}

```python
pydseams.Frame
```

One configuration: neighbours, rings, CHILL(+), and cage membership. Load a LAMMPS dump, an ASE ``Atoms``, or raw arrays, then call :meth:`chill_plus` or :meth:`cages`. Classification does not write files. Prefer :func:`pydseams.io.read`, :meth:`from_ase`, or :meth:`from_arrays` over constructing this class by filename. Parameters filename : path-like, optional LAMMPS dump. Types 1 and 2 are treated as hydrogen and oxygen unless ``atom_type`` is set. frame : int, optional 1-indexed frame. Default ``1``. atom_type : int or None, optional Species to analyse. ``None`` picks oxygen (type 2) if that type is present, otherwise type 1 (mW-style single-site dumps). cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. ``”auto”`` uses hydrogen bonds when hydrogens are available, otherwise the cutoff neighbour list. region : ((xlo, ylo, zlo), (xhi, yhi, zhi)) or None, optional Rectangular slice passed to :func:`pydseams._yoda.readLammpsTrjreduced`. An axis with ``lo == hi`` is unconstrained. The cloud’s ``nop`` is the kept count. all_atoms : bool, optional Keep every LAMMPS atom type instead of filtering to ``atom_type``. ``atom_type`` still selects the species used by neighbour and ice analyses. Cannot be combined with ``region``. Raises ValueError If ``bonded`` is not one of ``auto``, ``hbond``, ``cutoff``, or if a LAMMPS dump has no atoms of type 1 or 2. TypeError If neither a filename nor a pre-built cloud is supplied. Notes Keyword-only ``cloud``, ``h_cloud``, and ``symbols`` are the constructor plumbing used by :meth:`from_ase` and :meth:`from_arrays`.

### pydseams.Frame.bonds_by_index {#pydseams-frame-bonds-by-index}

```python
pydseams.Frame.bonds_by_index
```

Index-based bonded graph used for rings. Hydrogen-bond list when :attr:`bonded` is ``”hbond”``, otherwise the cutoff neighbour list. Converted with :func:`pydseams._yoda.neighbourListByIndex`.

### pydseams.Frame.box {#pydseams-frame-box}

```python
pydseams.Frame.box
```

Engine box as lengths or LAMMPS restricted-triclinic values. Orthorhombic boxes have three lengths. Triclinic boxes have dump bound spans followed by ``xy``, ``xz``, and ``yz`` tilts.

### pydseams.Frame.cage_affiliation {#pydseams-frame-cage-affiliation}

```python
pydseams.Frame.cage_affiliation()
```

Order-free per-ring HC/DDC flags on this frame’s six-rings. Uses :class:`pydseams._yoda.AffiliationUpdater` on the cutoff-or-hbond six-rings. Returns dict ``six_rings`` (list of 6-cycles), ``hc`` and ``ddc`` (per-ring bools), and ``reclassified`` (updater delta).

### pydseams.Frame.cages {#pydseams-frame-cages}

```python
pydseams.Frame.cages(seeded=True, k=4, candidate_cutoff=None, ring_adjacent=False)
```

Ice score: HC = Ih, DDC = Ic, neither = water. Parameters seeded : bool, optional ``True`` (default) is the hysteresis construction: mutual four-nearest seeds, union-graph completion (:meth:`seeded_affiliation`). ``False`` is cutoff-graph affiliation on this frame’s six-rings (:meth:`cage_affiliation`). k : int, optional Neighbours kept in the seeded k-nearest graphs. Default ``4``. ring_adjacent : bool, optional Ring completion of the seeded assignment (fill the last vertex of a six-ring whose other vertices carry a label). Default ``False``. candidate_cutoff : float or None, optional Candidate-list cutoff for the k-nearest graphs. ``None`` uses :attr:`cutoff` ``+ 1.5``. Returns CageScore Per-atom HC/DDC flags. Cached as ``_cages`` for :meth:`to_ase`.

### pydseams.Frame.cages_by_signature {#pydseams-frame-cages-by-signature}

```python
pydseams.Frame.cages_by_signature(signature, max_ring_size=None, *, edge=None)
```

Closed polyhedra matching a ring-size census. Parameters signature : str Comma list (``4:6,6:8``) or named table entry (``sodalite``, ``alpha``, ``512``, ``51262``, ``hc``, ``ddc``). Named ``hc`` and ``ddc`` use the TUM finders. max_ring_size : int or None, optional Franzblau depth. ``None`` uses the largest face size in the signature. An explicit edge window uses the signature depth. edge : str, optional Search the cutoff graph with a face-edge window in angstroms (for example ``”2.65,3.15”``), or pass ``”none”`` to omit the window. The default uses this frame’s bond graph. Returns CageMatches Sequence of dictionaries with a signature, faces, vertex indices and certificates.

### pydseams.Frame.chill {#pydseams-frame-chill}

```python
pydseams.Frame.chill()
```

CHILL labels for every analysed atom. Does not write a file. Calls :func:`pydseams._yoda.getCorrel` then :func:`pydseams._yoda.getIceTypeNoPrint` on :attr:`neighbor_list`. Mutates ``cloud.pts\[\].iceType``. Returns IceCounts Histogram of CHILL labels on this frame.

### pydseams.Frame.chill_plus {#pydseams-frame-chill-plus}

```python
pydseams.Frame.chill_plus(*, graph='cutoff', rule='published')
```

Classify this frame with CHILL+ and return a population histogram. Parameters graph : {“cutoff”, “mutual”}, optional Use the cutoff list or the mutual four-nearest oxygen graph. rule : {“published”, “ovito”}, optional Choose the published classification or the OVITO rule. Returns IceCounts Histogram of CHILL+ labels on this frame. Read the individual labels from :attr:`ice_labels`.

### pydseams.Frame.classify_chill {#pydseams-frame-classify-chill}

```python
pydseams.Frame.classify_chill()
```

Alias of :meth:`chill`.

### pydseams.Frame.classify_chill_plus {#pydseams-frame-classify-chill-plus}

```python
pydseams.Frame.classify_chill_plus()
```

Alias of :meth:`chill_plus`.

### pydseams.Frame.classify_templates {#pydseams-frame-classify-templates}

```python
pydseams.Frame.classify_templates(k_neigh=12)
```

IRA/Horn overlay onto FCC, HCP, BCC, and SC neighbour shells. Parameters k_neigh : int, optional Neighbours in each template shell. Default ``12``. Returns list of dict Each hit has ``name``, ``rmsd``, and ``kind``.

### pydseams.Frame.classify_topology {#pydseams-frame-classify-topology}

```python
pydseams.Frame.classify_topology(library, hops=2, max_ring_size=7, colour_types=False)
```

Name every analysed atom by one key library, or by several at different hop counts. Parameters library : pydseams._yoda.KeyLibrary, str, or a sequence of them A library or its text form from ``yoda.writeLibrary``. A sequence of libraries built at different ``hops`` names each atom by the deepest library that holds its key, so a molecule whose wide neighbourhood is disturbed still gets a name from its inner shells; ``hops`` is then ignored. hops, max_ring_size, colour_types As in :meth:`fingerprint`; ``colour_types`` must match the colouring the libraries were built with. Returns pydseams._yoda.LibraryMatch ``labels`` per atom (``””`` when no reference matches), ``counts`` per label, ``depth`` per atom (the hops of the library that named it, ``0`` when none) and ``matched``.

### pydseams.Frame.cn {#pydseams-frame-cn}

```python
pydseams.Frame.cn(type_i, type_j, cutoff, binwidth=0.05)
```

Site-site coordination number integrated to ``cutoff``. Uses :func:`pydseams._yoda.partialRdfHist` and :func:`pydseams._yoda.coordinationNumber` with ``rho_J = nJ / dumpVolume``.

### pydseams.Frame.cutoff {#pydseams-frame-cutoff}

```python
pydseams.Frame.cutoff
```

Neighbour radius in angstroms. Changing it clears cached graphs.

### pydseams.Frame.density {#pydseams-frame-density}

```python
pydseams.Frame.density(bins=None, axis='z', atom_type=0, *, table=None, kind=None)
```

Cartesian number density by particle type or mapped site kind. Parameters bins : int or None, optional Number of equal-width slabs. ``None`` uses about 0.1 Angstrom spacing along the selected restricted-cell axis. axis : {“x”, “y”, “z”, 0, 1, 2}, optional Profile axis. Default ``”z”``. atom_type : int, optional Particle type to count; ``0`` counts every particle. Ignored when ``table`` and ``kind`` are supplied. table, kind : optional A :class:`pydseams._yoda.SiteTable` and matching :class:`pydseams._yoda.SiteKind` for a chemistry-resolved profile. Returns DensityProfile

### pydseams.Frame.directed_hbonds {#pydseams-frame-directed-hbonds}

```python
pydseams.Frame.directed_hbonds(donor_types=None, acceptor_types=None, *, hydrogen_type=1, cutoff=None, dist=2.42, angle=30.0, exclude_same_mol=True)
```

Return unique ordered donor–acceptor heavy-atom pairs. Parameters donor_types, acceptor_types : sequence of int, optional Species allowed to donate and accept, respectively. Each defaults to the selected analysis species. For mixed-site frames, pass the corresponding heavy-atom species codes. hydrogen_type : int, default=1 Hydrogen species code for a LAMMPS dump. Hydrogen coordinates supplied separately to an array or ASE frame are identified by their cloud rather than this species code. cutoff : float, optional Donor–acceptor distance in angstroms, defaults to the frame neighbour cutoff. dist : float, default=2.42 Acceptor–hydrogen distance cutoff in angstroms. angle : float, default=30.0 Acceptor-centred angle cutoff in degrees, with zero for a linear hydrogen bond. exclude_same_mol : bool, default=True Exclude pairs sharing a molecule ID. Returns list of list of int Sorted unique ``\[donor_atom_id, acceptor_atom_id\]`` pairs. Multiple hydrogens joining the same ordered pair count once. The identifiers match the heavy-atom IDs in :attr:`hbonds`. Preserve atom order and selection across trajectory frames when passing these pairs to :func:`pydseams.hbond_lifetime`. Notes The frame must be periodic and contain hydrogen coordinates. For ASE, select heavy atoms only; for mixed LAMMPS configurations, use ``all_atoms=True``. The kernel assigns hydrogens to the nearest heavy atom of the same molecule before applying the donor filter.

### pydseams.Frame.domain {#pydseams-frame-domain}

```python
pydseams.Frame.domain(table, kind, cutoff=None)
```

Largest cutoff-connected component of a mapped site subset.

### pydseams.Frame.find_prisms {#pydseams-frame-find-prisms}

```python
pydseams.Frame.find_prisms(output_dir='output/', max_depth=6, shape_matching=False)
```

Identify prism blocks and write engine output under ``output_dir``. Parameters output_dir : path-like, optional Directory passed to :func:`pydseams._yoda.prismAnalysis`. Default ``”output/”``. max_depth : int, optional Largest ring size considered. Default ``6``. shape_matching : bool, optional Enable TUM shape matching inside the prism search. Notes This path writes files. :meth:`chill_plus` and :meth:`cages` do not.

### pydseams.Frame.fingerprint {#pydseams-frame-fingerprint}

```python
pydseams.Frame.fingerprint(hops=2, max_ring_size=7, colour_types=False)
```

Label-independent topology keys of the bonded graph. Parameters hops : int, optional Bonds from the centre in each local key. Default ``2``. max_ring_size : int, optional Largest primitive ring counted in the census. Default ``7``. colour_types : bool, optional Colour vertices by ``c_type`` (atom type or atomic number), so species never match across types. Default ``False``. Returns pydseams._yoda.FrameFingerprint ``key`` names the frame (same for any relabelling of the same bonded graph), ``atomKeys`` one class per atom, ``classes`` the histogram, ``ringCensus\[s\]`` the primitive rings of size ``s``. ``method`` is ``”nauty”`` when the engine links nauty, else ``”wl”``.

### pydseams.Frame.fit_classifier {#pydseams-frame-fit-classifier}

```python
pydseams.Frame.fit_classifier(X, y, labels=None)
```

Fit a :class:`pydseams._yoda.LinearClassifier` on feature rows. Parameters X : sequence of sequence of float Feature matrix. y : sequence of int Integer class labels. labels : sequence of str, optional Human-readable class names stored on the classifier. Returns pydseams._yoda.LinearClassifier Fitted classifier, also stored on the frame.

### pydseams.Frame.from_arrays {#pydseams-frame-from-arrays}

```python
pydseams.Frame.from_arrays(positions, cell, numbers=None, cutoff=None, bonded='cutoff', box_low=None, *, mol_ids=None, hydrogen_positions=None, hydrogen_mol_ids=None)
```

Build a frame from ``(N, 3)`` positions and a periodic box. Parameters positions : sequence of (x, y, z) Cartesian coordinates. cell : sequence of float Orthorhombic lengths ``\[lx, ly, lz\]`` or LAMMPS restricted triclinic bound spans and tilts ``\[xspan, yspan, zspan, xy, xz, yz\]``. numbers : sequence of int, optional Per-atom type codes stored as ``c_type``. Default ``1``. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. Default ``”cutoff”``. box_low : sequence of float, optional Box origin. Default ``(0, 0, 0)``. mol_ids : sequence of int, optional Molecule ID for each analysed atom. Defaults to 1 through N. hydrogen_positions : sequence of (x, y, z), optional Hydrogen coordinates in the same Cartesian frame as positions. hydrogen_mol_ids : sequence of int, optional Parent molecule IDs, one per hydrogen. Required with hydrogen_positions. Returns Frame Raises ValueError If ``positions`` is empty or ``cell`` is not three or six values.

### pydseams.Frame.from_ase {#pydseams-frame-from-ase}

```python
pydseams.Frame.from_ase(atoms, select='O', cutoff=None, bonded='auto')
```

Load an ASE ``Atoms``. ``select`` is a symbol, atomic number, sequence, or None. Parameters atoms : ase.Atoms Configuration with a nonsingular cell periodic in all three directions. select : str, int or sequence, optional Chemical symbol or atomic number of the species to analyse. Default ``”O”``. ``None`` keeps every atom. A sequence such as ``(“O”, “Na”, “Cl”)`` keeps the listed species and analyses the first, so ions ride along for :func:`pydseams.features.ion_environment`. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. ``”auto”`` uses hydrogen bonds when the ``Atoms`` contain H and the selected analysis cloud excludes H; otherwise it uses the cutoff neighbour list. Explicit ``”hbond”`` also requires a heavy-atom selection. Returns Frame

### pydseams.Frame.from_chemfiles {#pydseams-frame-from-chemfiles}

```python
pydseams.Frame.from_chemfiles(filename, frame=None, type_filter=-1, cutoff=None, bonded='cutoff', atom_type=None)
```

Load PDB/GRO/DCD (or any chemfiles format) when chemfiles is linked. Parameters filename : path-like Trajectory chemfiles can read. frame : int, optional 1-indexed frame. Default ``1``. type_filter : int, optional Chemfiles type filter. ``-1`` keeps every type. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. Default ``”cutoff”``. atom_type : int or None, optional Species to analyse. ``None`` uses the first particle’s ``c_type``. Returns Frame Raises RuntimeError If chemfiles is not linked in this build of seams-core.

### pydseams.Frame.from_con {#pydseams-frame-from-con}

```python
pydseams.Frame.from_con(filename, frame=None, cutoff=None, bonded='cutoff', atom_type=None)
```

Load an eOn ``.con`` file when readcon-core is linked. Parameters filename : path-like eOn ``.con`` trajectory. frame : int, optional 1-indexed frame. Default ``1``. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. Default ``”cutoff”``. atom_type : int or None, optional Species to analyse. ``None`` uses the first particle’s ``c_type``. Returns Frame Raises RuntimeError If readcon-core is not linked in this build of seams-core.

### pydseams.Frame.from_file {#pydseams-frame-from-file}

```python
pydseams.Frame.from_file(filename, frame=None, atom_type=None, cutoff=None, bonded='auto', region=None, all_atoms=False)
```

Load a LAMMPS dump. Parameters filename : path-like LAMMPS dump (``.lammpstrj``, ``.dump``, ``.lammps``). frame : int, optional 1-indexed frame. Default ``1``. atom_type : int or None, optional Species to keep. ``None`` tries type 2 (oxygen) then type 1. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. region : ((xlo, ylo, zlo), (xhi, yhi, zhi)) or None, optional Optional rectangular slice. all_atoms : bool, optional Keep every LAMMPS atom type. ``atom_type`` still selects the species used by neighbour and ice analyses. Cannot be combined with ``region``. Returns Frame

### pydseams.Frame.from_xyz {#pydseams-frame-from-xyz}

```python
pydseams.Frame.from_xyz(filename, cutoff=None, bonded='cutoff', atom_type=None, periodic=True)
```

Load an XYZ file through :func:`pydseams._yoda.readXYZ`. Parameters filename : path-like XYZ structure. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. Default ``”cutoff”``. atom_type : int or None, optional Species recorded for single-type routines. ``None`` uses the first particle’s ``c_type``. Several elements still enter the neighbour list. periodic : bool, optional When ``False``, the cutoff graph uses free-space distances. The stored box stays the bounding span. Default ``True`` keeps the minimum image inside that span. Returns Frame Raises RuntimeError If this build has no ``readXYZ``.

### pydseams.Frame.guest_occupancy {#pydseams-frame-guest-occupancy}

```python
pydseams.Frame.guest_occupancy(cages, guest_types, radius=4.0)
```

Place guests (methane, THF, ions) in enumerated cages. Parameters cages : sequence of sequences of int Vertex indices into ``self.cloud.pts`` for each cage. guest_types : iterable of int ``c_type`` codes of the guests (LAMMPS types, or atomic numbers for frames built through ASE). radius : float, optional A guest belongs to the nearest cage centroid within this distance in Angstrom. Default ``4.0``, about the radius of a 5^12 cage. Returns pydseams._yoda.GuestOccupancy ``guestsPerCage``, ``cageOfGuest`` (``-1`` when free), ``centreDistance`` and the counts ``occupied``, ``multiply`` and ``free``.

### pydseams.Frame.guest_occupancy_both {#pydseams-frame-guest-occupancy-both}

```python
pydseams.Frame.guest_occupancy_both(signature, guest_types, radius=4.0, max_ring_size=None)
```

Radius and ray-parity occupancy of guests in signature cages. The cages are :meth:`cages_by_signature` on the bonded graph. The radius assignment is :func:`pydseams._yoda.guestOccupancy` (nearest periodic cage centroid within ``radius``); the inside assignment is :func:`pydseams._yoda.guestOccupancyInside` (the guest lies inside the cage’s fan-triangulated faces). Parameters signature : str Cage signature, for example ``”512”``. guest_types : iterable of int ``c_type`` codes of the guests. radius : float, optional Radius of the centroid assignment in Angstrom. Default ``4.0``. max_ring_size : int, optional Largest primitive ring searched. Default ``8``. Returns DualOccupancy ``radius`` and ``inside``, each a :class:`pydseams._yoda.GuestOccupancy` on the same cages, in the order :func:`pydseams._yoda.findBySignature` returns them.

### pydseams.Frame.hbonds {#pydseams-frame-hbonds}

```python
pydseams.Frame.hbonds
```

Hydrogen-bond neighbour list. Uses :meth:`hbonds_from_donors` when an ASE hydrogen cloud is attached, otherwise :func:`pydseams._yoda.populateHbonds` on the LAMMPS dump. Raises ValueError If no hydrogens are available (arrays-only frame, or ``bonded=’hbond’`` without H).

### pydseams.Frame.hbonds_from_donors {#pydseams-frame-hbonds-from-donors}

```python
pydseams.Frame.hbonds_from_donors(donor_hs, h_cloud=None, dist=2.42, angle=30.0)
```

Hydrogen-bond network from an explicit donor-H index list. Parameters donor_hs : sequence of int ``hCloud`` indices. Each H is paired with the heavy atom that shares its ``molID``. h_cloud : PointCloudDouble, optional Hydrogen cloud. Defaults to the ASE hydrogen cloud. dist, angle : float, optional Acceptor-H distance and acceptor-centered O-O-H angle.

### pydseams.Frame.hydration_shell_rings {#pydseams-frame-hydration-shell-rings}

```python
pydseams.Frame.hydration_shell_rings(ion_types, k=4, ring_adjacent=True, cutoff=None)
```

Rings of the water network through each ion’s first shell. Parameters ion_types : iterable of int ``c_type`` codes of the ions, as in :meth:`ion_environment`. k, ring_adjacent, cutoff As in :meth:`ion_environment`. Returns tuple ``(env, census)``: the :class:`pydseams._yoda.IonEnvironment` and a list with one row per ion, ``census\[i\]\[s\]`` counting the primitive rings of size ``s`` (up to six, the rings :attr:`rings` keeps) with a vertex in ion ``i``’s shell. An ion is not a vertex of the network, so the rings it would have closed are gone; the shell census measures how far the network survives around it.

### pydseams.Frame.ice_labels {#pydseams-frame-ice-labels}

```python
pydseams.Frame.ice_labels
```

Integer ice labels in frame order. CHILL and CHILL+ set these labels. Cubic ice is 0, hexagonal ice is 1, and liquid water is 2. Returns numpy.ndarray An independent one-dimensional array. Changes to the array have no effect on the frame.

### pydseams.Frame.ion_cloud {#pydseams-frame-ion-cloud}

```python
pydseams.Frame.ion_cloud(table)
```

One COM vertex per ion molecule. Parameters table : pydseams._yoda.SiteTable Type-to-kind map. Cation molecules restamp to type 1, anions to type 2.

### pydseams.Frame.ion_environment {#pydseams-frame-ion-environment}

```python
pydseams.Frame.ion_environment(ion_types, k=4, ring_adjacent=True, cutoff=None)
```

Class every ion by its first water shell against the seeded cages. Parameters ion_types : iterable of int ``c_type`` codes of the ions (LAMMPS types, or atomic numbers for frames built through ASE). k : int, optional Neighbours kept in the seeded k-nearest graphs. Default ``4``. ring_adjacent : bool, optional Passed to :meth:`seeded_affiliation`. Default ``True``. cutoff : float, optional First-shell radius in Angstrom. Default ``self.cutoff``. Returns pydseams._yoda.IonEnvironment ``ion`` (cloud indices), ``shell``, ``iceFraction``, ``state`` (:class:`pydseams._yoda.IonState`) and the counts ``nIce``, ``nFront``, ``nLiquid``.

### pydseams.Frame.load_frame {#pydseams-frame-load-frame}

```python
pydseams.Frame.load_frame(frame)
```

Reload a later (or earlier) frame from the same trajectory file. Parameters frame : int 1-indexed frame to read. Raises ValueError If this ``Frame`` was built from arrays or ASE and has no trajectory path. Notes Clears cached neighbours, hydrogen bonds, rings, and cages.

### pydseams.Frame.local_structure_index {#pydseams-frame-local-structure-index}

```python
pydseams.Frame.local_structure_index(cutoff=3.7)
```

Per-site variance of successive neighbour-distance gaps, in Å². The last gap reaches the closest site outside the shell. Sites with no interior or no exterior neighbour return NaN. Compute on water oxygens for the Shiratani–Sasai LSI. A site exactly at the cutoff is the first exterior neighbour.

### pydseams.Frame.monolayer_rings {#pydseams-frame-monolayer-rings}

```python
pydseams.Frame.monolayer_rings(output_dir, sheet_area, max_depth=4)
```

Classify quasi-2D polygon rings and compute their coverage. Parameters output_dir : path-like Directory for :func:`pydseams._yoda.polygonRingAnalysis`. sheet_area : float Sheet area passed to the engine. max_depth : int, optional Largest ring size. Default ``4``. Returns dict Ring counts and XY coverage keyed by ring size. The same values are written to ``topoMonolayer/coverageAreaXY.dat``.

### pydseams.Frame.n_atoms {#pydseams-frame-n-atoms}

```python
pydseams.Frame.n_atoms
```

Number of particles in the analysed cloud (``cloud.nop``).

### pydseams.Frame.neighbor_list {#pydseams-frame-neighbor-list}

```python
pydseams.Frame.neighbor_list
```

Cutoff neighbour list. One atom type uses :func:`pydseams._yoda.neighListO`. Several types use the union of like and unlike lists from :func:`pydseams._yoda.neighList`. Rows are atom IDs within :attr:`cutoff`. :attr:`periodic` ``False`` widens the box for that call so a molecule is not wrapped across its bounding span, then restores the span.

### pydseams.Frame.pairs {#pydseams-frame-pairs}

```python
pydseams.Frame.pairs(table)
```

Mutual nearest cation-anion pairs in an ion COM cloud. Pair indices refer to the ion cloud returned by :meth:`ion_cloud`.

### pydseams.Frame.positions {#pydseams-frame-positions}

```python
pydseams.Frame.positions
```

List of ``(x, y, z)`` coordinates for the analysed particles.

### pydseams.Frame.predict_class {#pydseams-frame-predict-class}

```python
pydseams.Frame.predict_class(x)
```

Predict a class for one feature row. Parameters x : sequence of float Feature vector matching the last :meth:`fit_classifier` fit. Returns int Predicted class index. Raises RuntimeError If :meth:`fit_classifier` has not been called.

### pydseams.Frame.prism_counts {#pydseams-frame-prism-counts}

```python
pydseams.Frame.prism_counts(max_depth=6, shape_matching=False, *, graph=None)
```

Return (perfect, imperfect) prism counts by basal ring size. The default uses the frame’s bonded graph. Pass ``graph=”mutual”`` for the mutual four-nearest-neighbour graph used by the CLI. Both graphs enumerate primitive rings through max_depth. Shape matching enables recognition of deformed prisms. Results stay in memory.

### pydseams.Frame.rdf {#pydseams-frame-rdf}

```python
pydseams.Frame.rdf(type_i, type_j, cutoff=12.0, binwidth=0.05)
```

Partial 3D radial distribution function. Parameters type_i : int First species type code (``c_type``). type_j : int Second species type code (``c_type``). cutoff : float, optional RDF cutoff in Angstroms. Default ``12.0``. binwidth : float, optional Histogram width. Default ``0.05``. Returns r, g : list of float Bin centres and ``g_IJ(r)`` from :func:`pydseams._yoda.partialRdf`.

### pydseams.Frame.rdf_2d {#pydseams-frame-rdf-2d}

```python
pydseams.Frame.rdf_2d(output_dir, cutoff=12.0, binwidth=0.05)
```

2D radial distribution function for identical atom types. Parameters output_dir : path-like Directory for :func:`pydseams._yoda.rdf2Danalysis_AA`. cutoff : float, optional RDF cutoff in Angstroms. Default ``12.0``. binwidth : float, optional Histogram width. Default ``0.05``. Returns r, g : list of float Bin centres and ``g(r)`` for this frame. The engine also appends them to ``topoMonolayer/rdf.dat``.

### pydseams.Frame.ring_census {#pydseams-frame-ring-census}

```python
pydseams.Frame.ring_census(max_size=8, *, graph=None)
```

Count primitive rings using the frame bond graph or a cutoff graph.

### pydseams.Frame.rings {#pydseams-frame-rings}

```python
pydseams.Frame.rings
```

Primitive rings up to size 6 on :attr:`bonds_by_index`. Computed by :class:`pydseams._yoda.RingUpdater` and cached.

### pydseams.Frame.rings_recomputed_sources {#pydseams-frame-rings-recomputed-sources}

```python
pydseams.Frame.rings_recomputed_sources
```

Sources recomputed by the last :class:`~pydseams._yoda.RingUpdater` pass.

### pydseams.Frame.running_cn {#pydseams-frame-running-cn}

```python
pydseams.Frame.running_cn(type_i, type_j, cutoff=12.0, binwidth=0.05)
```

Running site-site coordination number. Parameters type_i : int First species type code (``c_type``). type_j : int Second species type code (``c_type``). cutoff : float, optional Histogram cutoff in Angstroms. Default ``12.0``. binwidth : float, optional Histogram width. Default ``0.05``. Returns list of float Running CN at each bin outer edge from :func:`pydseams._yoda.partialRdfHist` and :func:`pydseams._yoda.runningCN` with ``rho_J = nJ / dumpVolume``.

### pydseams.Frame.seeded_affiliation {#pydseams-frame-seeded-affiliation}

```python
pydseams.Frame.seeded_affiliation(k=4, candidate_cutoff=None, ring_adjacent=False)
```

Seeded (hysteresis) per-atom cage flags. Strict-graph seeds from a mutual k-nearest list, permissive completion on the union k-nearest list. Delegates to :func:`pydseams._yoda.seededCageAffiliation`. Parameters k : int, optional Neighbours kept in each k-nearest graph. Default ``4``. candidate_cutoff : float or None, optional Candidate-list cutoff. ``None`` uses :attr:`cutoff` ``+ 1.5``. ring_adjacent : bool, optional Fill the last vertex of any union-graph six-ring whose other vertices carry a label, repeated to a fixed point. A frame with no accepted ring stays empty. Default ``False``. Returns CageScore

### pydseams.Frame.shell_symmetry {#pydseams-frame-shell-symmetry}

```python
pydseams.Frame.shell_symmetry(shell_rmsd=0.12)
```

Label shells as hexagonal (0), cubic (1), mixed (2), or other (-1).

### pydseams.Frame.soap {#pydseams-frame-soap}

```python
pydseams.Frame.soap(iatom=None, n_max=3, l_max=6, rcut=None)
```

SOAP power spectrum of one particle, or of every particle. Parameters iatom : int or None, optional Particle index. ``None`` (default) computes every particle via :func:`pydseams._yoda.soapSpectrumAll`. n_max : int, optional Radial basis size. Default ``3``. l_max : int, optional Angular momentum cutoff. Default ``6``. rcut : float or None, optional SOAP cutoff. ``None`` uses :attr:`cutoff`. Returns list of float or list of list of float One spectrum, or one spectrum per particle.

### pydseams.Frame.steinhardt {#pydseams-frame-steinhardt}

```python
pydseams.Frame.steinhardt(order_l=6)
```

Local and neighbour-averaged Steinhardt parameters. Parameters order_l : int, optional Degree ``l`` (3, 4, or 6). Default ``6``. Returns dict ``ql`` and ``ql_bar`` lists from :func:`pydseams._yoda.steinhardtQl`.

### pydseams.Frame.steinhardt_voronoi {#pydseams-frame-steinhardt-voronoi}

```python
pydseams.Frame.steinhardt_voronoi(order_l=6, cutoff=None)
```

Voronoi facet-area weighted Steinhardt parameters. Parameters order_l : int, optional Degree ``l``. Default ``6``. cutoff : float or None, optional Candidate cutoff for the Voronoi pass. ``None`` uses :attr:`cutoff`. Returns dict ``ql`` and ``ql_bar`` lists from :func:`pydseams._yoda.steinhardtQlVoronoi`.

### pydseams.Frame.tetrahedral_q {#pydseams-frame-tetrahedral-q}

```python
pydseams.Frame.tetrahedral_q(cutoff=3.5)
```

Per-site angular order of the four closest selected particles. Returns NaN for sites with fewer than four neighbours inside the cutoff (angstroms) or a coincident neighbour. Pass None to use the four closest sites at any distance. The engine uses SEAMS_PRODUCT for the six cosines and SEAMS_SUM for the squared angular terms.

### pydseams.Frame.to_ase {#pydseams-frame-to-ase}

```python
pydseams.Frame.to_ase()
```

ASE ``Atoms`` for this frame. Returns ase.Atoms Orthorhombic cell, ``pbc=True``. After :meth:`chill_plus` (or :meth:`chill`), ``arrays\[‘ice_type’\]`` holds the labels. After :meth:`cages`, ``arrays\[‘hc’\]`` and ``arrays\[‘ddc’\]`` hold the cage flags.

### pydseams.Frame.to_solvis {#pydseams-frame-to-solvis}

```python
pydseams.Frame.to_solvis(expand_box=True)
```

``solvis.System`` for this frame. Parameters expand_box : bool, optional Passed to ``solvis.system.System``. Default ``True``. Returns solvis.system.System Notes Optional extra: ``pip install ‘pydseamslib\[solvis\]’``.

### pydseams.Frame.topology_library {#pydseams-frame-topology-library}

```python
pydseams.Frame.topology_library(label, hops=2, max_ring_size=7, colour_types=False, library=None)
```

Add this frame’s local keys to a key library under ``label``. Returns the :class:`pydseams._yoda.KeyLibrary` (a new one unless ``library`` is given). ``yoda.writeLibrary`` turns it into text.

### pydseams.Frame.voronoi {#pydseams-frame-voronoi}

```python
pydseams.Frame.voronoi(*, seed_radius=None)
```

Compute cell volumes and image-resolved faces of selected sites. Parameters seed_radius : float, optional Initial search radius in angstroms. The default uses site density. Returns pydseams.VoronoiCells Cells in frame order. The frame must be periodic in three dimensions.

### pydseams.Frame.voronoi_features {#pydseams-frame-voronoi-features}

```python
pydseams.Frame.voronoi_features(cutoff=None)
```

Per-atom ``\[q4, q6, q8\]`` from one Voronoi-weighted pass. Parameters cutoff : float or None, optional Candidate cutoff. ``None`` uses :attr:`cutoff`. Returns list of list of float One ``\[q4, q6, q8\]`` row per particle from :func:`pydseams._yoda.voronoiFeatures`.

### pydseams.HbondLifetime {#pydseams-hbondlifetime}

```python
pydseams.HbondLifetime
```

Hydrogen-bond correlation and survival at each lag. Attributes lag_time : numpy.ndarray Lag times in the same unit as the frame spacing. intermittent : numpy.ndarray Fraction of starting bonds present at the lag, including reformed bonds. continuous : numpy.ndarray Fraction of starting bonds present at every saved frame through the lag. n_origins : numpy.ndarray Number of starting frames contributing at each lag, including empty frames.

### pydseams.HbondLifetimeFit {#pydseams-hbondlifetimefit}

```python
pydseams.HbondLifetimeFit
```

Relaxation times fitted to hydrogen-bond correlation curves. Attributes tau_c_int : float Trapezoidal integral of the intermittent correlation ``C_HB(t)``. tau_c_exp : float Single-exponential decay constant fitted to ``C_HB(t)``. tau_s_int : float Trapezoidal integral of the continuous survival ``S_HB(t)``. tau_s_exp : float Single-exponential decay constant fitted to ``S_HB(t)``.

### pydseams.IceCounts {#pydseams-icecounts}

```python
pydseams.IceCounts
```

CHILL / CHILL+ histogram of ice labels on one frame. Keys are the ``AtomStateType`` names written by the classifier (``cubic``, ``hexagonal``, ``water``, ``interfacial``, ``clathrate``, ``interClathrate``, ``unclassified``, ``reCubic``, ``reHex``). Missing keys read as ``0`` via attribute access, so ``counts.cubic`` and ``counts\[‘cubic’\]`` are equivalent. Notes ``repr`` omits zero-count labels.

### pydseams.UnwrappedCentres {#pydseams-unwrappedcentres}

```python
pydseams.UnwrappedCentres
```

Unwrapped periodic molecule centres. Attributes mol_ids : numpy.ndarray Molecule IDs in order of first occurrence in the input atom list. centres : numpy.ndarray Unwrapped coordinates in angstroms, shape (n_frames, n_molecules, 3).

### pydseams.VoronoiCells {#pydseams-voronoicells}

```python
pydseams.VoronoiCells
```

Fully periodic Voronoi cells in input-site order. Attributes volumes, surface_areas : numpy.ndarray Cell volumes in cubic angstroms and surface areas in square angstroms. site_offsets : numpy.ndarray Offsets delimiting the face rows of each site. face_areas, neighbours : numpy.ndarray Area in square angstroms and neighbour index of each face. shifts : numpy.ndarray Integer lattice shifts, shape ``(n_faces, 3)``, applied to neighbours. face_offsets : numpy.ndarray Offsets delimiting the vertices of each face. vertex_offsets : numpy.ndarray Outward-wound Cartesian vertex offsets from the site, in angstroms. Notes Each array is a read-only view of the native result and keeps it alive. A site can share faces with several images of the same neighbour or itself.

### pydseams.VoronoiCells.cell_faces {#pydseams-voronoicells-cell-faces}

```python
pydseams.VoronoiCells.cell_faces(site)
```

Return the face-row slice for a zero-based site index.

### pydseams.VoronoiCells.face_vertices {#pydseams-voronoicells-face-vertices}

```python
pydseams.VoronoiCells.face_vertices(face)
```

Return the Cartesian vertex offsets for a zero-based face index.

### pydseams.aseio.frame_from_ase {#pydseams-aseio-frame-from-ase}

```python
pydseams.aseio.frame_from_ase(atoms, select='O', cutoff=3.5, bonded='auto')
```

Construct ``cls`` (a :class:`~pydseams.frame.Frame`) from ASE ``Atoms``. Parameters cls : type :class:`~pydseams.frame.Frame` or a subclass. atoms : ase.Atoms Configuration with a nonsingular cell periodic in all three directions. select : str, int or sequence, optional Chemical symbol or atomic number kept for analysis. Default ``”O”``. ``None`` keeps every atom. A sequence such as ``(“O”, “Na”, “Cl”)`` keeps every listed species in the cloud and analyses the first; the others stay as their atomic numbers in ``c_type``, which is what :func:`pydseams.features.ion_environment` reads. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. ``”auto”`` becomes ``”hbond”`` when the ``Atoms`` contain hydrogen and the selected analysis cloud excludes hydrogen; otherwise it becomes ``”cutoff”``. Explicit ``”hbond”`` also requires a heavy-atom selection. Returns Frame Selected-species cloud plus an optional hydrogen cloud for hydrogen-bond analysis. Raises ImportError If ASE is not installed. TypeError If ``atoms`` has no ``get_positions``. ValueError If the cell is singular, is not fully periodic, or ``select`` matches no atom, or if ``bonded=”hbond”`` selects hydrogen. Notes For a heavy-atom selection, hydrogens stay in a side cloud so the analysed species remain the CHILL / ring particles. General cells are rotated into LAMMPS restricted form for analysis and restored by :func:`frame_to_ase`. An ASE ``mol-id`` array supplies molecule ownership. Without it, each hydrogen belongs to the nearest selected atom under the minimum-image convention.

### pydseams.aseio.frame_to_ase {#pydseams-aseio-frame-to-ase}

```python
pydseams.aseio.frame_to_ase(frame)
```

Build an ASE ``Atoms`` from a :class:`~pydseams.frame.Frame`. Parameters frame : Frame Configuration to export. Returns ase.Atoms Periodic cell in its imported orientation. Symbols come from the ASE import when present; LAMMPS-only frames fall back to ``O``. Notes After :meth:`~pydseams.frame.Frame.chill_plus` (or :meth:`~pydseams.frame.Frame.chill`), ``atoms.arrays\[‘ice_type’\]`` holds the per-atom labels. After :meth:`~pydseams.frame.Frame.cages`, ``atoms.arrays\[‘hc’\]`` and ``atoms.arrays\[‘ddc’\]`` hold the cage flags. ``atoms.info\[‘dseams_n_atoms’\]`` is the analysed particle count.

### pydseams.band.band_rows {#pydseams-band-band-rows}

```python
pydseams.band.band_rows(frames, max_ring_size=8)
```

One row per frame: bonds that entered or left, shortest same-type distances, rings. Parameters frames : sequence of Frame Images in path order with the same atom IDs and types in the same order. Each frame uses its own cutoff graph and periodicity. max_ring_size : int, optional Largest primitive ring. Default 8. Returns list of dict ``index``, ``n_bonds``, ``entered``, ``left``, ``shortest_within_type``, ``rings``. The first row has empty ``entered`` and ``left``.

### pydseams.band.bond_pairs {#pydseams-band-bond-pairs}

```python
pydseams.band.bond_pairs(frame)
```

Undirected pairs in the cutoff graph, as index tuples ``(i, j)`` with ``i < j``.

### pydseams.band.ring_census {#pydseams-band-ring-census}

```python
pydseams.band.ring_census(frame, max_size=8, *, graph=None)
```

Count primitive rings by size, up to ``max_size``.

### pydseams.band.shortest_within_type {#pydseams-band-shortest-within-type}

```python
pydseams.band.shortest_within_type(frame, type_code)
```

Shortest distance between two atoms of ``type_code``. Periodic frames use the nearest image in the simulation cell; open frames use the Cartesian distance. Returns ``None`` when fewer than two atoms carry that type.

### pydseams.bond_network.components {#pydseams-bond-network-components}

```python
pydseams.bond_network.components(n_sites, pairs)
```

Return per-site component labels and component sizes. Each bond joins two zero-based site indices regardless of direction. Labels follow the first site encountered in each component. Isolated sites have size one.

### pydseams.bond_network.primitive_rings {#pydseams-bond-network-primitive-rings}

```python
pydseams.bond_network.primitive_rings(offsets, columns, *, max_size=6)
```

Find primitive rings in an undirected bond graph. Parameters offsets : sequence of int Compressed sparse row offsets of length ``n_sites + 1``. The first offset is zero and the last is ``len(columns)``. columns : sequence of int Zero-based neighbours. ``columns\[offsets\[i\]:offsets\[i + 1\]\]`` gives the bonds from site ``i``. The union of both directions is used. Self edges and duplicate bonds are ignored. max_size : int, optional Largest ring size, from three through twelve. Default is six. Returns list of list of int Ring members in cyclic order. Each ring starts at its smallest index and runs toward the smaller of its two neighbouring indices. The rings are sorted lexicographically.

### pydseams.bond_network.residence_counts {#pydseams-bond-network-residence-counts}

```python
pydseams.bond_network.residence_counts(membership, lags)
```

Return lag, at-risk origin, continuous and intermittent counts. The boolean matrix has rows at equally spaced saved frames and columns for stable site identities. An origin counts only when its endpoint exists. Continuous residence requires membership in every saved frame in the interval. Intermittent residence requires both endpoints.

### pydseams.citation_bibtex {#pydseams-citation-bibtex}

```python
pydseams.citation_bibtex(include_always=True)
```

BibTeX entries of the papers recorded in this process. :meth:`~pydseams.frame.Frame.chill_plus` and :attr:`~pydseams.frame.Frame.rings` record the papers of their methods. Parameters include_always : bool, optional Include the d-SEAMS paper, which applies to every analysis. Default ``True``. Returns str The d-SEAMS paper first, then one entry for each recorded method. Blank lines separate the entries.

### pydseams.config.apply {#pydseams-config-apply}

```python
pydseams.config.apply()
```

Load the backing file once. Already-set env vars stay put.

### pydseams.config.apply_file {#pydseams-config-apply-file}

```python
pydseams.config.apply_file(path, required=True)
```

### pydseams.config.cutoff {#pydseams-config-cutoff}

```python
pydseams.config.cutoff(default=3.5)
```

### pydseams.config.frame {#pydseams-config-frame}

```python
pydseams.config.frame(default=1)
```

### pydseams.config.get_float {#pydseams-config-get-float}

```python
pydseams.config.get_float(name, default)
```

### pydseams.config.get_int {#pydseams-config-get-int}

```python
pydseams.config.get_int(name, default)
```

### pydseams.config.graph {#pydseams-config-graph}

```python
pydseams.config.graph(default='seeded')
```

### pydseams.config.k_neighbors {#pydseams-config-k-neighbors}

```python
pydseams.config.k_neighbors(default=4)
```

### pydseams.config.reset {#pydseams-config-reset}

```python
pydseams.config.reset()
```

Test helper: allow apply() to run again.

### pydseams.features.IceFeaturizer {#pydseams-features-icefeaturizer}

```python
pydseams.features.IceFeaturizer
```

Turn a trajectory into per-frame features and per-molecule states. Parameters trajectory : Trajectory An open :class:`~pydseams.frame.Trajectory`; frames are visited with :meth:`~pydseams.frame.Frame.load_frame`, so the incremental updaters stay warm. k : int, optional Neighbours in the four-nearest graphs. Default ``4``. ring_adjacent : bool, optional Ring-adjacent completion of the seeded assignment. Default ``True``. chill : bool, optional Also compute CHILL+ on the cutoff graph. Default ``True``. ion_types : iterable of int, optional ``c_type`` codes of ions present in the cloud. When given, the vector gains :data:`ION_FEATURE_NAMES` from :func:`ion_features`.

### pydseams.features.IceFeaturizer.feature_names {#pydseams-features-icefeaturizer-feature-names}

```python
pydseams.features.IceFeaturizer.feature_names
```

### pydseams.features.IceFeaturizer.frame_features {#pydseams-features-icefeaturizer-frame-features}

```python
pydseams.features.IceFeaturizer.frame_features()
```

Feature vector and per-molecule states of the loaded frame. Returns (features, states) ``features`` is a float array of length ``len(self.feature_names)``; ``states`` an ``int8`` array with one of ``STATE_*`` per molecule.

### pydseams.features.IceFeaturizer.transform {#pydseams-features-icefeaturizer-transform}

```python
pydseams.features.IceFeaturizer.transform(frames=None)
```

Features and states for a range of frames. Parameters frames : iterable of int or None 1-based frame numbers; ``None`` walks the stored frames from the current one to the last. Returns (X, S) ``X`` has shape ``(n_frames, len(self.feature_names))``; ``S`` has shape ``(n_frames, n_molecules)`` with ``int8`` states.

### pydseams.features.count_frames {#pydseams-features-count-frames}

```python
pydseams.features.count_frames(filename)
```

Stored frames in a LAMMPS dump (``ITEM: TIMESTEP`` headers).

### pydseams.features.discretize_nmax {#pydseams-features-discretize-nmax}

```python
pydseams.features.discretize_nmax(n_max, edges)
```

Map a largest-cluster series onto integer states by bin edges. Parameters n_max : array_like Largest cage cluster per frame, from the ``n_max`` feature column. edges : sequence of float Increasing thresholds. State 0 is below the first threshold. State ``i`` includes values from ``edges\[i - 1\]`` up to ``edges\[i\]``, excluding the upper edge. Values at or above the final threshold have state ``len(edges)``. Returns numpy.ndarray of int A discrete trajectory for :class:`deeptime.markov.msm.MaximumLikelihoodMSM` or ``pyemma.msm.estimate_markov_model``.

### pydseams.features.ion_environment {#pydseams-features-ion-environment}

```python
pydseams.features.ion_environment(frame, states, ion_types, cutoff=None)
```

Ice content of the first water shell of every ion. Ions are not part of the hydrogen-bond network; the cage assignment runs on the water alone and the ions are read against it. A frame built with ``all_atoms=True`` or :meth:`Frame.from_arrays` carries every species in its cloud; ``frame.atom_type`` names the water. The engine’s ``ionEnvironment`` does the work when the compiled module exposes it; the NumPy path below gives the same answer on older engines. Parameters frame : Frame Frame whose cloud holds water and ions. states : array of int8 Per-atom states from :meth:`IceFeaturizer.frame_features`; non-water entries are ignored. ion_types : iterable of int ``c_type`` codes of the ions. cutoff : float, optional First-shell radius in Angstrom. Default ``frame.cutoff``. Returns (indices, shell, fraction, ion_states) Cloud indices of the ions, the water count in each first shell, the fraction of that shell carrying an ice label, and one of ``ION_ICE`` (whole shell ice), ``ION_LIQUID`` (no ice) or ``ION_FRONT`` per ion. An ion with an empty shell is liquid.

### pydseams.features.ion_features {#pydseams-features-ion-features}

```python
pydseams.features.ion_features(frame, states, ion_types, cutoff=None)
```

Per-frame ion summary in the order of :data:`ION_FEATURE_NAMES`.

### pydseams.features.to_deeptime {#pydseams-features-to-deeptime}

```python
pydseams.features.to_deeptime(X, lagtime, dim=None)
```

TICA of a per-frame feature array with deeptime. Returns the fitted :class:`deeptime.decomposition.TICA` model; call ``model.transform(X)`` for the projection.

### pydseams.features.to_pyemma_featurizer {#pydseams-features-to-pyemma-featurizer}

```python
pydseams.features.to_pyemma_featurizer(featurizer, topology)
```

Register the per-frame vector as a PyEMMA custom feature. PyEMMA’s featurizer wants a function of an ``mdtraj`` trajectory; this ignores the coordinates it is given and reads the frames through the engine instead, so the feature order is the one of :attr:`FEATURE_NAMES`.

### pydseams.from_arrays {#pydseams-from-arrays}

```python
pydseams.from_arrays(positions, cell, numbers=None, cutoff=None, bonded='cutoff', *, mol_ids=None, hydrogen_positions=None, hydrogen_mol_ids=None, box_low=None)
```

Build a :class:`~pydseams.frame.Frame` from coordinates and box lengths. Parameters positions : sequence of (x, y, z) Cartesian coordinates, shape ``(N, 3)``. cell : sequence of float Three orthorhombic box lengths or six LAMMPS restricted-triclinic bound spans and tilts. numbers : sequence of int, optional Per-atom type codes stored as ``c_type``. Default ``1`` for every particle. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``SEAMS_CUTOFF`` or ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. Default ``”cutoff”``. box_low : sequence of float, optional Box origin. Default ``(0, 0, 0)``. mol_ids : sequence of int, optional Molecule ID for each analysed atom. Defaults to 1 through N. hydrogen_positions : sequence of (x, y, z), optional Hydrogen coordinates in the same Cartesian frame as positions. hydrogen_mol_ids : sequence of int, optional Parent molecule IDs, one per hydrogen. Required with hydrogen_positions. Returns Frame Raises ValueError If ``positions`` is empty or ``cell`` is not three or six values.

### pydseams.from_ase {#pydseams-from-ase}

```python
pydseams.from_ase(atoms, select='O', cutoff=None, bonded='auto')
```

Build a :class:`~pydseams.frame.Frame` from an ASE ``Atoms``. Parameters atoms : ase.Atoms Configuration with a nonsingular cell periodic in all three directions. select : str, int or sequence, optional Chemical symbol or atomic number of the species to analyse. Default ``”O”``. ``None`` keeps every atom. A sequence such as ``(“O”, “Na”, “Cl”)`` keeps the listed species and analyses the first, so ions stay in the cloud for :func:`pydseams.features.ion_environment`. cutoff : float, optional Neighbour cutoff in Angstroms. Default ``SEAMS_CUTOFF`` or ``3.5``. bonded : {“auto”, “hbond”, “cutoff”}, optional Graph for rings. ``”auto”`` uses hydrogen bonds when the ``Atoms`` contain H and the selected analysis cloud excludes H; otherwise it uses the cutoff neighbour list. Explicit ``”hbond”`` also requires a heavy-atom selection. Returns Frame Analysable oxygen (or selected-species) configuration. Raises ImportError If ASE is not installed (``pip install ‘pydseamslib\[ase\]’``). TypeError If ``atoms`` is not an ASE ``Atoms``. ValueError If the cell is singular, is not fully periodic, or ``select`` matches no atom, or if ``bonded=”hbond”`` selects hydrogen.

### pydseams.from_chemfiles {#pydseams-from-chemfiles}

```python
pydseams.from_chemfiles(path, frame=1, **kwargs)
```

Build a :class:`~pydseams.frame.Frame` through chemfiles. Parameters path : path-like Trajectory chemfiles can read (PDB, GRO, DCD, …). frame : int, optional 1-indexed frame. Default ``1``. **kwargs Forwarded to :meth:`Frame.from_chemfiles` (``cutoff``, ``bonded``, ``atom_type``, ``type_filter``). Returns Frame Raises RuntimeError If this build of seams-core did not link chemfiles.

### pydseams.from_con {#pydseams-from-con}

```python
pydseams.from_con(path, frame=1, **kwargs)
```

Build a :class:`~pydseams.frame.Frame` from an eOn ``.con`` file. Parameters path : path-like eOn ``.con`` trajectory. frame : int, optional 1-indexed frame. Default ``1``. **kwargs Forwarded to :meth:`Frame.from_con` (``cutoff``, ``bonded``, ``atom_type``). Returns Frame Raises RuntimeError If this build of seams-core did not link readcon-core.

### pydseams.from_mdanalysis {#pydseams-from-mdanalysis}

```python
pydseams.from_mdanalysis(universe, select='all')
```

Build a frame from the active snapshot of an MDAnalysis object. Parameters universe : MDAnalysis.Universe or MDAnalysis.AtomGroup Positions and a three-dimensional periodic cell. select : str, optional MDAnalysis selection applied to the supplied universe or group. Returns Frame Selected positions and the periodic cell.

### pydseams.from_xyz {#pydseams-from-xyz}

```python
pydseams.from_xyz(path, **kwargs)
```

Build a :class:`~pydseams.frame.Frame` from an XYZ file. Parameters path : path-like XYZ structure. **kwargs Forwarded to :meth:`Frame.from_xyz` (``cutoff``, ``bonded``, ``atom_type``). Returns Frame Raises RuntimeError If this build of seams-core has no ``readXYZ``.

### pydseams.hbond_lifetime {#pydseams-hbond-lifetime}

```python
pydseams.hbond_lifetime(edge_sets, *, dt, max_lag=0, origin_stride=1, directed=True)
```

Measure hydrogen-bond persistence from consecutive frames. Parameters edge_sets : iterable of iterable of tuple of int One collection of (donor, acceptor) ids per saved frame. Keep the ids consistent across frames and include empty collections for frames without bonds. Duplicate edges in a frame count once. dt : float Positive, uniform time spacing between saved frames. max_lag : int, default=0 Maximum lag in frames. Zero includes all lags. origin_stride : int, default=1 Spacing between time origins in frames. directed : bool, default=True Preserve donor and acceptor roles. With False, either orientation represents the same pair. Returns HbondLifetime Intermittent correlation, continuous survival and time-origin counts on the same lag grid. The curves are NaN where the starting frames contain no bonds.

### pydseams.hbond_lifetime_fit {#pydseams-hbond-lifetime-fit}

```python
pydseams.hbond_lifetime_fit(edge_sets, *, dt, max_lag=0, origin_stride=1, directed=True, t_start=0.0, t_end=0.0)
```

Fit integrated and exponential relaxation times from frame edge sets. Parameters edge_sets : iterable of iterable of tuple of int One collection of ``(donor, acceptor)`` IDs per saved frame. dt : float Positive, uniform time spacing between saved frames. max_lag : int, default=0 Maximum lag in frames. Zero includes all lags. origin_stride : int, default=1 Spacing between time origins in frames. directed : bool, default=True Preserve donor and acceptor roles. t_start : float, default=0.0 Lower bound of the fit window (same units as ``dt``). t_end : float, default=0.0 Upper bound of the fit window; ``0.0`` fits through the last lag. Returns HbondLifetimeFit Integrated and single-exponential relaxation times for ``C_HB`` and ``S_HB``.

### pydseams.io.available_readers {#pydseams-io-available-readers}

```python
pydseams.io.available_readers()
```

Report which compiled I/O readers this build linked. Returns dict of str to bool ``lammps`` is always ``True``. ``xyz``, ``chemfiles``, and ``readcon`` are ``True`` when the matching :mod:`pydseams._yoda` symbol exists (``readXYZ``, ``readChemfiles``, ``readCon``).

### pydseams.io.has_chemfiles {#pydseams-io-has-chemfiles}

```python
pydseams.io.has_chemfiles()
```

True when this build links the compiled Chemfiles reader.

### pydseams.io.has_readcon {#pydseams-io-has-readcon}

```python
pydseams.io.has_readcon()
```

True when this build can read an eOn ``.con`` file through readcon-core.

### pydseams.io.iter_trajectory {#pydseams-io-iter-trajectory}

```python
pydseams.io.iter_trajectory(path, *, atom_name, topology=None, residue_name=None, hydrogen_names=(), start=0, stop=None, stride=1, cutoff=None, bonded='auto')
```

Read periodic frames selected by atom and residue names. Parameters path : str or path-like Trajectory to read through Chemfiles. Install the ``readcon`` extra to use the ReadCon adapter. atom_name : str Name of the centre atom. Each selected residue must contain one matching centre. topology : str or path-like, optional Labelled topology with the same atom count and order as the trajectory. Provide it for coordinate-only formats such as XTC and TRR. residue_name : str, optional Name of the residue to select. By default, consider all residues. hydrogen_names : str or sequence of str, optional Hydrogen sites in each selected residue. Include these sites for the hydrogen-bond graph. start, stop, stride : int, optional Zero-based start, exclusive stop and positive step in frames. By default, read every frame. cutoff : float, optional Neighbour cutoff in angstroms. By default, use the configured cutoff. bonded : {“auto”, “hbond”, “cutoff”}, optional Neighbour graph. By default, select the hydrogen-bond graph when hydrogen coordinates are available. Yields Frame Selected centres and their hydrogens in angstroms. Each frame retains the periodic cell and the one-based trajectory frame number.

### pydseams.io.read {#pydseams-io-read}

```python
pydseams.io.read(path, frame=1, **kwargs)
```

Load one configuration. Format follows the file suffix. Parameters path : path-like Trajectory or structure file. frame : int, optional 1-indexed frame for multi-frame formats (LAMMPS, chemfiles, ``.con``). Ignored for XYZ. Default ``1``. **kwargs Forwarded to the matching :class:`~pydseams.frame.Frame` constructor (``cutoff``, ``bonded``, ``atom_type``, ``region``, ``all_atoms``, …). ``all_atoms=True`` retains every LAMMPS type for mixed-site analyses such as ionic pairs and domains. Returns Frame Analysable configuration. Notes Suffix dispatch: * ``.xyz`` – :meth:`Frame.from_xyz` * ``.con`` – :meth:`Frame.from_con` * ``.pdb``, ``.gro``, ``.dcd``, ``.xtc``, ``.trr`` – :meth:`Frame.from_chemfiles` * otherwise – :meth:`Frame.from_file` (LAMMPS dump) ``.lammpstrj``, ``.dump``, and ``.lammps`` take the LAMMPS path. Builds without chemfiles or readcon raise ``RuntimeError`` when those suffixes are used.

### pydseams.liquid_order.local_structure_index {#pydseams-liquid-order-local-structure-index}

```python
pydseams.liquid_order.local_structure_index(frame, cutoff)
```

### pydseams.liquid_order.tetrahedral_q {#pydseams-liquid-order-tetrahedral-q}

```python
pydseams.liquid_order.tetrahedral_q(frame, cutoff)
```

### pydseams.num_threads {#pydseams-num-threads}

```python
pydseams.num_threads()
```

Worker threads the engine is using. Returns int

### pydseams.parse_site_spec {#pydseams-parse-site-spec}

```python
pydseams.parse_site_spec(spec)
```

Read a :class:`SiteTable` from text. Parameters spec : str Comma-separated ``type=kind`` entries such as ``”1=cationHead,2=anion”``, where ``type`` is a LAMMPS type and ``kind`` a member of :class:`SiteKind`. The entry ``family=name`` sets a member of :class:`SiteFamily`. Returns SiteTable Site kind of each listed type. The other types are ``unspecified``. Raises ValueError If an entry is not ``key=value``, a type is not an integer, or a kind or family does not exist.

### pydseams.read {#pydseams-read}

```python
pydseams.read(filename, **kwargs)
```

Load a trajectory. Format follows the suffix. Thin wrapper around :func:`pydseams.io.read`. Parameters filename : path-like Trajectory or structure file. **kwargs Forwarded to :func:`pydseams.io.read` (``frame``, ``cutoff``, ``bonded``, ``atom_type``, ``region``, …). Returns Frame

### pydseams.set_num_threads {#pydseams-set-num-threads}

```python
pydseams.set_num_threads(n)
```

Request worker threads. Parameters n : int Thread count.

### pydseams.solvis.to_solvis {#pydseams-solvis-to-solvis}

```python
pydseams.solvis.to_solvis(frame, expand_box=True)
```

Wrap a :class:`~pydseams.frame.Frame` as a ``solvis.System``. Parameters frame : Frame Configuration to view. Converted through :meth:`~pydseams.frame.Frame.to_ase`. expand_box : bool, optional Passed to ``solvis.system.System``. Default ``True``. Returns solvis.system.System Raises ImportError If solvis is not installed (``pip install ‘pydseamslib\[solvis\]’``).

### pydseams.to_solvis {#pydseams-to-solvis}

```python
pydseams.to_solvis(frame, expand_box=True)
```

Wrap a :class:`~pydseams.frame.Frame` as a ``solvis.System``. Parameters frame : Frame Configuration to view. Converted through :meth:`Frame.to_ase`. expand_box : bool, optional Passed to ``solvis.system.System``. Default ``True``. Returns solvis.system.System Raises ImportError If solvis is not installed (``pip install ‘pydseamslib\[solvis\]’``).

### pydseams.unwrap_centres {#pydseams-unwrap-centres}

```python
pydseams.unwrap_centres(positions, cell, *, mol_ids, masses=None)
```

Assemble periodic molecules and unwrap their centres across frames. Parameters positions, cell : array_like Coordinates and periodic cells as in `unwrap_positions`. mol_ids : array_like of int One molecule ID per atom, with consistent atom order and molecule membership across frames. The first atom in each molecule supplies its periodic anchor. masses : array_like of float, optional One positive mass per atom. By default, all atoms have equal weight. Returns UnwrappedCentres Molecule IDs and unwrapped centres in angstroms.

### pydseams.unwrap_positions {#pydseams-unwrap-positions}

```python
pydseams.unwrap_positions(positions, cell)
```

Unwrap atom coordinates using the shortest periodic displacement. Parameters positions : array_like Coordinates in angstroms, shape (n_frames, n_atoms, 3). Use the same atom order in every frame. cell : array_like One cell or one row per frame. A row contains three orthogonal lengths or nine LAMMPS numbers (ox, oy, oz, lx, ly, lz, xy, xz, yz). Returns numpy.ndarray Unwrapped coordinates with the same shape and units as positions. Notes Use saved frames close enough in time for each displacement to be resolved as a shortest periodic image.

### pydseams.voronoi {#pydseams-voronoi}

```python
pydseams.voronoi(positions, box, *, seed_radius=None)
```

Compute the ordinary 3D periodic Voronoi cells of an array of sites. Parameters positions : array_like Cartesian sites, shape ``(n, 3)``, in angstroms. box : array_like Three edge lengths or nine LAMMPS origin, length and tilt values. seed_radius : float, optional Initial search radius in angstroms. The default uses site density. Returns VoronoiCells Volumes, surface areas and image-resolved faces in input order.

## C API {#c-api}

Each native call and the `seams.h` or `seams_lang.h` function it uses. The C column is the stable ABI.

| Native | C |
| --- | --- |
| pydseams.CageMatches | no direct C call |
| pydseams.CageMatches.n_atoms | no direct C call |
| pydseams.CageScore | no direct C call |
| pydseams.CageScore.n_ic | no direct C call |
| pydseams.CageScore.n_ih | no direct C call |
| pydseams.CageScore.n_water | no direct C call |
| pydseams.ContactPairs | no direct C call |
| pydseams.DensityProfile | no direct C call |
| pydseams.DomainStats | no direct C call |
| pydseams.DualOccupancy | no direct C call |
| pydseams.Frame | seams_chill_plus, seams_last_error, seams_system_count, seams_system_create, seams_system_destroy, seams_system_read |
| pydseams.Frame.bonds_by_index | no direct C call |
| pydseams.Frame.box | no direct C call |
| pydseams.Frame.cage_affiliation | no direct C call |
| pydseams.Frame.cages | no direct C call |
| pydseams.Frame.cages_by_signature | no direct C call |
| pydseams.Frame.chill | no direct C call |
| pydseams.Frame.chill_plus | seams_chill_plus, seams_system_count |
| pydseams.Frame.classify_chill | no direct C call |
| pydseams.Frame.classify_chill_plus | seams_chill_plus, seams_system_count |
| pydseams.Frame.classify_templates | no direct C call |
| pydseams.Frame.classify_topology | no direct C call |
| pydseams.Frame.cn | no direct C call |
| pydseams.Frame.cutoff | no direct C call |
| pydseams.Frame.density | no direct C call |
| pydseams.Frame.directed_hbonds | no direct C call |
| pydseams.Frame.domain | no direct C call |
| pydseams.Frame.find_prisms | no direct C call |
| pydseams.Frame.fingerprint | no direct C call |
| pydseams.Frame.fit_classifier | no direct C call |
| pydseams.Frame.from_arrays | no direct C call |
| pydseams.Frame.from_ase | no direct C call |
| pydseams.Frame.from_chemfiles | no direct C call |
| pydseams.Frame.from_con | no direct C call |
| pydseams.Frame.from_file | no direct C call |
| pydseams.Frame.from_xyz | no direct C call |
| pydseams.Frame.guest_occupancy | no direct C call |
| pydseams.Frame.guest_occupancy_both | no direct C call |
| pydseams.Frame.hbonds | no direct C call |
| pydseams.Frame.hbonds_from_donors | no direct C call |
| pydseams.Frame.hydration_shell_rings | no direct C call |
| pydseams.Frame.ice_labels | no direct C call |
| pydseams.Frame.ion_cloud | no direct C call |
| pydseams.Frame.ion_environment | no direct C call |
| pydseams.Frame.load_frame | seams_system_count, seams_system_read |
| pydseams.Frame.local_structure_index | no direct C call |
| pydseams.Frame.monolayer_rings | no direct C call |
| pydseams.Frame.n_atoms | no direct C call |
| pydseams.Frame.neighbor_list | no direct C call |
| pydseams.Frame.pairs | no direct C call |
| pydseams.Frame.positions | no direct C call |
| pydseams.Frame.predict_class | no direct C call |
| pydseams.Frame.prism_counts | no direct C call |
| pydseams.Frame.rdf | no direct C call |
| pydseams.Frame.rdf_2d | no direct C call |
| pydseams.Frame.ring_census | no direct C call |
| pydseams.Frame.rings | seams_rings_count, seams_rings_destroy, seams_rings_find, seams_rings_fraction, seams_rings_histogram, seams_rings_labels |
| pydseams.Frame.rings_recomputed_sources | no direct C call |
| pydseams.Frame.running_cn | no direct C call |
| pydseams.Frame.seeded_affiliation | no direct C call |
| pydseams.Frame.shell_symmetry | no direct C call |
| pydseams.Frame.soap | no direct C call |
| pydseams.Frame.steinhardt | no direct C call |
| pydseams.Frame.steinhardt_voronoi | no direct C call |
| pydseams.Frame.tetrahedral_q | no direct C call |
| pydseams.Frame.to_ase | no direct C call |
| pydseams.Frame.to_solvis | no direct C call |
| pydseams.Frame.topology_library | no direct C call |
| pydseams.Frame.voronoi | no direct C call |
| pydseams.Frame.voronoi_features | no direct C call |
| pydseams.HbondLifetime | no direct C call |
| pydseams.HbondLifetimeFit | no direct C call |
| pydseams.IceCounts | no direct C call |
| pydseams.UnwrappedCentres | no direct C call |
| pydseams.VoronoiCells | no direct C call |
| pydseams.VoronoiCells.cell_faces | no direct C call |
| pydseams.VoronoiCells.face_vertices | no direct C call |
| pydseams.aseio.frame_from_ase | no direct C call |
| pydseams.aseio.frame_to_ase | no direct C call |
| pydseams.band.band_rows | no direct C call |
| pydseams.band.bond_pairs | no direct C call |
| pydseams.band.ring_census | no direct C call |
| pydseams.band.shortest_within_type | no direct C call |
| pydseams.bond_network.components | no direct C call |
| pydseams.bond_network.primitive_rings | no direct C call |
| pydseams.bond_network.residence_counts | no direct C call |
| pydseams.citation_bibtex | no direct C call |
| pydseams.config.apply | no direct C call |
| pydseams.config.apply_file | no direct C call |
| pydseams.config.cutoff | no direct C call |
| pydseams.config.frame | no direct C call |
| pydseams.config.get_float | no direct C call |
| pydseams.config.get_int | no direct C call |
| pydseams.config.graph | no direct C call |
| pydseams.config.k_neighbors | no direct C call |
| pydseams.config.reset | no direct C call |
| pydseams.features.IceFeaturizer | seams_chill_plus, seams_system_count |
| pydseams.features.IceFeaturizer.feature_names | no direct C call |
| pydseams.features.IceFeaturizer.frame_features | seams_chill_plus, seams_system_count |
| pydseams.features.IceFeaturizer.transform | no direct C call |
| pydseams.features.count_frames | no direct C call |
| pydseams.features.discretize_nmax | no direct C call |
| pydseams.features.ion_environment | no direct C call |
| pydseams.features.ion_features | no direct C call |
| pydseams.features.to_deeptime | no direct C call |
| pydseams.features.to_pyemma_featurizer | no direct C call |
| pydseams.from_arrays | no direct C call |
| pydseams.from_ase | no direct C call |
| pydseams.from_chemfiles | no direct C call |
| pydseams.from_con | no direct C call |
| pydseams.from_mdanalysis | no direct C call |
| pydseams.from_xyz | no direct C call |
| pydseams.hbond_lifetime | seams_hbond_tcf_create, seams_hbond_tcf_curve, seams_hbond_tcf_destroy, seams_hbond_tcf_fit, seams_hbond_tcf_push |
| pydseams.hbond_lifetime_fit | seams_hbond_tcf_create, seams_hbond_tcf_curve, seams_hbond_tcf_destroy, seams_hbond_tcf_fit, seams_hbond_tcf_push |
| pydseams.io.available_readers | no direct C call |
| pydseams.io.has_chemfiles | no direct C call |
| pydseams.io.has_readcon | no direct C call |
| pydseams.io.iter_trajectory | no direct C call |
| pydseams.io.read | no direct C call |
| pydseams.liquid_order.local_structure_index | no direct C call |
| pydseams.liquid_order.tetrahedral_q | no direct C call |
| pydseams.num_threads | seams_abi, seams_get_num_threads, seams_path_nframes, seams_version_major, seams_version_minor, seams_version_patch |
| pydseams.parse_site_spec | no direct C call |
| pydseams.read | no direct C call |
| pydseams.set_num_threads | seams_abi, seams_get_num_threads, seams_path_nframes, seams_set_num_threads, seams_version_major, seams_version_minor, seams_version_patch |
| pydseams.solvis.to_solvis | no direct C call |
| pydseams.to_solvis | no direct C call |
| pydseams.unwrap_centres | seams_traj_unwrap_centres |
| pydseams.unwrap_positions | seams_traj_unwrap_positions |
| pydseams.voronoi | seams_system_set_frame |
