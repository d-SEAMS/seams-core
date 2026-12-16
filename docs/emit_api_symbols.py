#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Write the per-symbol blocks of the C and C++ API reference pages.

The binding repositories write their own language references.
"""

import re
from pathlib import Path

import check_c_symbols

ROOT = Path(__file__).resolve().parents[1]
API = ROOT / "docs" / "api"
BEGIN = "<!-- API_SYMBOLS_BEGIN -->"
END = "<!-- API_SYMBOLS_END -->"
PAGES = {
    "c": "c.md",
    "cxx": "cpp.md",
}
EXAMPLES = {
    "c": "docs/examples/minimal_c.c",
    "cxx": "docs/examples/minimal_cpp.cpp",
}

# name, purpose, parameters, units
RAW = {
    "c": [
        ("SEAMS_ABI", "ABI number compiled into the header.", "none", "dimensionless integer 1"),
        ("SEAMS_CHILL_OVITO", "CHILL+ rule used by OVITO.", "none", "dimensionless code 1"),
        ("SEAMS_CHILL_PUBLISHED", "CHILL+ rule from Nguyen and Molinero, 2015.", "none", "dimensionless code 0"),
        ("SEAMS_ERR_ARG", "A caller argument is the wrong shape.", "none", "dimensionless status code 4"),
        ("SEAMS_ERR_BOX", "The cell is missing or has no volume.", "none", "dimensionless status code 3"),
        ("SEAMS_ERR_INTERNAL", "The library hit an internal failure.", "none", "dimensionless status code 7"),
        ("SEAMS_ERR_NOMEM", "An allocation failed.", "none", "dimensionless status code 6"),
        ("SEAMS_ERR_NULL", "A required pointer is null.", "none", "dimensionless status code 1"),
        ("SEAMS_ERR_RANGE", "A number is outside the accepted range.", "none", "dimensionless status code 2"),
        ("SEAMS_ERR_STATE", "The handle has no frame yet.", "none", "dimensionless status code 5"),
        ("SEAMS_GRAPH_CUTOFF", "Neighbour graph of every pair inside the cutoff.", "none", "dimensionless code 0"),
        ("SEAMS_GRAPH_MUTUAL", "Mutual four-nearest neighbour graph.", "none", "dimensionless code 1"),
        ("SEAMS_LABEL_CLATHRATE", "CHILL+ clathrate label.", "none", "dimensionless code 4"),
        ("SEAMS_LABEL_CUBIC", "CHILL+ cubic-ice label.", "none", "dimensionless code 0"),
        ("SEAMS_LABEL_HEXAGONAL", "CHILL+ hexagonal-ice label.", "none", "dimensionless code 1"),
        ("SEAMS_LABEL_INTERCLATHRATE", "CHILL+ interfacial-clathrate label.", "none", "dimensionless code 5"),
        ("SEAMS_LABEL_INTERFACIAL", "CHILL+ interfacial-ice label.", "none", "dimensionless code 3"),
        ("SEAMS_LABEL_RECUBIC", "CHILL+ reclassified cubic label.", "none", "dimensionless code 7"),
        ("SEAMS_LABEL_REHEX", "CHILL+ reclassified hexagonal label.", "none", "dimensionless code 8"),
        ("SEAMS_LABEL_UNCLASSIFIED", "CHILL+ label for an atom that matched no class.", "none", "dimensionless code 6"),
        ("SEAMS_LABEL_WATER", "CHILL+ liquid-water label.", "none", "dimensionless code 2"),
        ("SEAMS_OK", "The call succeeded.", "none", "dimensionless status code 0"),
        ("SEAMS_RING_BOTH_BASAL", "Six-ring that is a basal face of both cage types.", "none", "dimensionless code 4"),
        ("SEAMS_RING_BOTH_PRISMATIC", "Six-ring that is a prismatic face of both cage types.", "none", "dimensionless code 5"),
        ("SEAMS_RING_DDC", "Six-ring of a double-diamond cage.", "none", "dimensionless code 1"),
        ("SEAMS_RING_DEFORMED_PRISM", "Deformed prismatic six-ring.", "none", "dimensionless code 7"),
        ("SEAMS_RING_HC_BASAL", "Basal six-ring of a hexagonal cage.", "none", "dimensionless code 2"),
        ("SEAMS_RING_HC_PRISMATIC", "Prismatic six-ring of a hexagonal cage.", "none", "dimensionless code 3"),
        ("SEAMS_RING_HEXAGON", "Six-ring that is not a cage face.", "none", "dimensionless code 10"),
        ("SEAMS_RING_MIXED_PRISM", "Prismatic six-ring mixing the two cage types.", "none", "dimensionless code 8"),
        ("SEAMS_RING_OTHER", "Ring that is neither a pentagon nor a hexagon cage face.", "none", "dimensionless code 11"),
        ("SEAMS_RING_PENTAGON", "Five-membered ring.", "none", "dimensionless code 9"),
        ("SEAMS_RING_PRISM", "Prismatic six-ring.", "none", "dimensionless code 6"),
        ("SEAMS_RING_UNCLASSIFIED", "Ring with no symmetry class yet.", "none", "dimensionless code 0"),
        ("seams_abi", "Return the ABI number of this libseams.", "none", "dimensionless integer"),
        ("seams_chill_plus", "Write one CHILL+ label per atom.", "sys; cutoff; type; graph; rule; labels; counts9", "cutoff and coordinates in angstrom; labels and counts are dimensionless"),
        ("seams_chill_rule", "Enumerator of the published and OVITO CHILL+ rules.", "none", "dimensionless"),
        ("seams_get_num_threads", "Report the OpenMP width the next call will use.", "none", "dimensionless thread count"),
        ("seams_graph", "Enumerator of the cutoff graph and the mutual graph.", "none", "dimensionless"),
        ("seams_label", "Enumerator of the nine CHILL+ labels.", "none", "dimensionless"),
        ("seams_label_name", "Map a CHILL+ code to its name.", "label", "dimensionless code in, text out"),
        ("seams_last_error", "Return the thread-local error detail.", "none", "text"),
        ("seams_neighbours", "Opaque handle of one neighbour list.", "none", "handle"),
        ("seams_neighbours_build", "Build a cutoff or mutual neighbour list.", "sys; cutoff; type; graph; out", "cutoff in angstrom; type 0 keeps every atom"),
        ("seams_neighbours_count", "Return the number of neighbour rows.", "nb", "dimensionless count"),
        ("seams_neighbours_csr", "Return the neighbour list as CSR offsets and columns.", "nb; offsets; n_offsets; cols; nnz", "dimensionless indices; the self entry is omitted"),
        ("seams_neighbours_destroy", "Free a neighbour-list handle.", "nb", "handle"),
        ("seams_q4q6", "Write local q4 and q6 on the cutoff shell.", "sys; cutoff; type; q4; q6", "cutoff in angstrom; q4 and q6 are dimensionless"),
        ("seams_ring_symmetry", "Enumerator of primitive-ring symmetry classes.", "none", "dimensionless"),
        ("seams_ring_symmetry_name", "Map a ring-symmetry code to its name.", "symmetry", "dimensionless code in, text out"),
        ("seams_rings", "Opaque handle of one primitive-ring set.", "none", "handle"),
        ("seams_rings_count", "Return the number of primitive rings.", "rings", "dimensionless count"),
        ("seams_rings_destroy", "Free a ring-set handle.", "rings", "handle"),
        ("seams_rings_find", "Find primitive rings up to a maximum size.", "sys; cutoff; type; graph; max_depth; out", "cutoff in angstrom; max_depth is a dimensionless ring size from 3"),
        ("seams_rings_fraction", "Fraction of atoms that sit on a ring of one size.", "rings; size; fraction", "size 0 counts every ring; fraction is dimensionless"),
        ("seams_rings_histogram", "Count primitive rings by size.", "rings; counts; counts_len", "counts[k] is the dimensionless number of rings of size k"),
        ("seams_rings_labels", "Write the size and symmetry of each ring.", "rings; sizes; symmetry", "dimensionless size and symmetry code"),
        ("seams_set_num_threads", "Set the OpenMP width for the next call.", "n", "dimensionless thread count; 0 restores the library default"),
        ("seams_status", "Enumerator of the status codes.", "none", "dimensionless"),
        ("seams_status_string", "Map a status code to its name.", "status", "dimensionless code in, text out"),
        ("seams_system", "Opaque handle of one frame.", "none", "handle"),
        ("seams_system_count", "Return the number of points in the frame.", "sys", "dimensionless count"),
        ("seams_system_create", "Allocate an empty frame handle.", "none", "handle"),
        ("seams_system_destroy", "Free a frame handle.", "sys", "handle"),
        ("seams_system_set_frame", "Store points and a general LAMMPS cell.", "sys; xyz; n; box9; types; ids", "coordinates and box lengths in angstrom; n is a dimensionless count"),
        ("seams_system_set_hydrogen_frame", "Store a heavy-atom cloud and a separate hydrogen cloud.", "sys; heavy_xyz; n_heavy; heavy_types; heavy_ids; heavy_mols; hydrogen_xyz; n_hydrogen; hydrogen_types; hydrogen_ids; hydrogen_mols; box9; box_len", "coordinates and box lengths in angstrom"),
        ("seams_system_set_ortho", "Store points and an orthorhombic cell.", "sys; xyz; n; ox; oy; oz; lx; ly; lz; types; ids", "origin and edge lengths in angstrom"),
        ("SEAMS_CAGE_BOTH", "Atom that belongs to both cage types.", "none", "dimensionless code 3"),
        ("SEAMS_CAGE_CUBIC", "Atom that belongs only to a double-diamond cage.", "none", "dimensionless code 2"),
        ("SEAMS_CAGE_HEX", "Atom that belongs only to a hexagonal cage.", "none", "dimensionless code 1"),
        ("SEAMS_CAGE_WATER", "Atom that belongs to neither cage.", "none", "dimensionless code 0"),
        ("SEAMS_DEPRECATED", "Mark a shipped name and name its replacement.", "message", "attribute text"),
        ("SEAMS_GRAPH_SEEDED", "Cage graph: mutual seeds and union completions.", "none", "dimensionless code 2"),
        ("SEAMS_VERSION_MAJOR", "Major component of this release.", "none", "dimensionless integer"),
        ("SEAMS_VERSION_MINOR", "Minor component of this release.", "none", "dimensionless integer"),
        ("SEAMS_VERSION_NUMBER", "Packed version, (major << 16) | (minor << 8) | patch.", "none", "dimensionless integer"),
        ("SEAMS_VERSION_PATCH", "Patch component of this release.", "none", "dimensionless integer"),
        ("SEAMS_VERSION_STRING", "Release text written by the build.", "none", "text"),
        ("seams_brine", "Opaque handle of one ice-front measurement.", "none", "handle"),
        ("seams_brine_analyse", "Measure a planar ice front from an ice assignment.", "sys; ice; n_ice; water_type; ion_type; n_bins; axis; out", "lengths in angstrom; ice flags are dimensionless"),
        ("seams_brine_destroy", "Free a brine-front handle.", "front", "handle"),
        ("seams_brine_fronts", "Report the two planar crossings of the ice slab.", "front; z_enter; z_exit; thickness; found", "lengths in angstrom"),
        ("seams_brine_pockets", "Count brine pockets and the liquid reservoir.", "front; n_pockets; reservoir_waters", "dimensionless counts"),
        ("seams_brine_profile", "Copy the concentration profile along the front axis.", "front; z_mid; molality; ice_fraction; cap; n_out", "z in angstrom; molality in mol/kg; ice fraction is dimensionless"),
        ("seams_brine_rejection", "Report the molal rejection coefficient.", "front; c_ice; c_liquid; k; defined", "molality in mol/kg; k is dimensionless"),
        ("seams_cage_label", "Enumerator of per-atom cage membership.", "none", "dimensionless"),
        ("SEAMS_SITE_ACCEPTOR", "Site kind of an acceptor atom.", "none", "dimensionless code 5"),
        ("SEAMS_SITE_ANION", "Site kind of an anion.", "none", "dimensionless code 2"),
        ("SEAMS_SITE_APOLAR", "Site kind of an apolar atom.", "none", "dimensionless code 7"),
        ("SEAMS_SITE_CATION", "Site kind of a cation head.", "none", "dimensionless code 1"),
        ("SEAMS_SITE_DONOR_H", "Site kind of a donor hydrogen.", "none", "dimensionless code 4"),
        ("SEAMS_SITE_POLAR", "Site kind of a polar atom.", "none", "dimensionless code 6"),
        ("SEAMS_SITE_SOLVENT", "Site kind of a solvent atom.", "none", "dimensionless code 10"),
        ("SEAMS_SITE_TAIL", "Site kind of a tail atom.", "none", "dimensionless code 3"),
        ("SEAMS_SITE_UNSPECIFIED", "Site kind that the table did not name.", "none", "dimensionless code 0"),
        ("SEAMS_SITE_WATER_H", "Site kind of a water hydrogen.", "none", "dimensionless code 9"),
        ("SEAMS_SITE_WATER_O", "Site kind of a water oxygen.", "none", "dimensionless code 8"),
        ("seams_cage_set", "Opaque handle of hexagonal and double-diamond membership.", "none", "handle"),
        ("seams_cages", "Build hexagonal and double-diamond cage membership.", "sys; cutoff; type; graph; k; complete; out", "cutoff in angstrom"),
        ("seams_contact_pairs", "Count mutual nearest unlike contacts of a site table.", "sys; site_spec; n_pairs; n_cation; n_anion", "dimensionless counts"),
        ("seams_coordination", "Coordination number integrated to rmax.", "sys; rmax; bins; type_i; type_j; cn", "rmax in angstrom; cn is dimensionless"),
        ("seams_coverage", "Absolute projected area of the primitive rings.", "sys; cutoff; type; max_depth; xy; xz; yz", "cutoff in angstrom; areas in square angstrom"),
        ("SEAMS_CV_CAGE_LABEL", "Collective variable: soft population of one cage label, as smooth as the switch.", "none", "dimensionless code 8"),
        ("SEAMS_CV_EQUATOR_COUNT", "Collective variable: hexagons that pass the equatorial test, as smooth as the switch.", "none", "dimensionless code 9"),
        ("SEAMS_CV_GYRATION_E2", "Collective variable: sum of pairwise products of the gyration eigenvalues, smooth where the cluster is flat.", "none", "dimensionless code 6"),
        ("SEAMS_CV_GYRATION_RG2", "Collective variable: squared radius of gyration, smooth for a compact selection of positive weight.", "none", "dimensionless code 3"),
        ("SEAMS_CV_GYRATION_VOLUME", "Collective variable: ellipsoid volume from the gyration tensor, in general not differentiable where the cluster becomes flat.", "none", "dimensionless code 4"),
        ("SEAMS_CV_HEX_BASAL_PAIRS", "Collective variable: hexagon pairs that pass the HC basal test, as smooth as the switch.", "none", "dimensionless code 2"),
        ("SEAMS_CV_PRISM_STACKS", "Collective variable: prism stacks that pass the basal test either way, as smooth as the switch.", "none", "dimensionless code 7"),
        ("SEAMS_CV_RING_ATOMS", "Collective variable: atoms on a ring of one size, as smooth as the switch.", "none", "dimensionless code 1"),
        ("SEAMS_CV_RING_COUNT", "Collective variable: primitive rings of one size, as smooth as the switch.", "none", "dimensionless code 0"),
        ("SEAMS_CV_STATE", "Collective variable: one soft state indicator, as smooth as its clauses.", "none", "dimensionless code 5"),
        ("seams_cv", "Opaque handle of a switch, a ring topology and soft states.", "none", "handle"),
        ("seams_cv_create", "Create a smooth collective-variable workspace.", "r0; d0; n; m; d_on; d_max; max_ring; out", "r0, d0, d_on and d_max in angstrom; n, m and max_ring are dimensionless"),
        ("seams_cv_destroy", "Free a smooth collective-variable workspace.", "cv", "handle"),
        ("seams_cv_kind", "Enumerator of the collective variables of a seams_cv workspace.", "none", "dimensionless"),
        ("seams_cv_needs_rebuild", "Report whether the ring topology is stale for a frame.", "cv; sys; stale", "stale is 0 or 1"),
        ("seams_cv_rebuild", "List the graph within d_max plus skin and fix the ring topology.", "cv; sys; type; atoms; n_atoms; skin", "skin in angstrom; atom indices are dimensionless"),
        ("seams_cv_state_clause", "Append a logistic or state factor to a soft state.", "cv; state; kind; arg; threshold; width; above", "threshold and width in the units of the variable"),
        ("seams_cv_states", "Every soft state indicator and its gradient.", "cv; sys; chi; chi_len; n_states; grad; grad_len", "chi is dimensionless; grad per angstrom"),
        ("seams_cv_topology", "Sizes of the fixed ring topology.", "cv; n_edges; n_rings; n_pairs", "dimensionless counts"),
        ("seams_cv_value", "One collective variable and its gradient in the coordinates.", "cv; sys; kind; arg; value; grad; grad_len", "value in the units of the kind; grad in those units per angstrom"),
        ("seams_density_axis", "Number density along one cell axis.", "sys; type; bins; axis; z; rho; cap; n_out", "z in angstrom; rho is number density"),
        ("seams_directed_hbond", "One directed hydrogen bond: donor, hydrogen, acceptor.", "size; donor; hydrogen; acceptor; d_AH; d_DA; angle", "indices are dimensionless; distances in angstrom; angle in degrees"),
        ("seams_directed_hbonds", "Directed hydrogen-bond edges for selected donor and acceptor types.", "sys; pair_cutoff; dist_cutoff; angle_cutoff; donor_types; n_donor_types; acceptor_types; n_acceptor_types; hydrogen_type; exclude_same_mol; edges; cap; n_out", "distances in angstrom; angle in degrees; indices are dimensionless"),
        ("seams_density_fractional", "Number and mass density along a cell axis or a Cartesian direction.", "sys; type; bins; axis; direction; direction_len; origin; masses; masses_len; coordinate; number_density; mass_density; bin_volume; cap; n_out", "coordinate is fractional; densities are per cubic angstrom; volumes are cubic angstrom"),
        ("seams_host_guest", "Nearest framework site and contact counts for each guest.", "sys; guest_type; framework_type; cutoff; guest_index; nearest_index; nearest_type; nearest_distance; guest_cap; n_guest; framework_types; type_cap; n_types; contact_counts; contact_cap", "cutoff and distance in angstrom; counts are dimensionless"),
        ("seams_pore_frame", "Pore axis and centre, supplied or taken from the framework.", "sys; framework_type; axis; direction; direction_len; centre_frac; centre_len; axis_out; centre_out; centre_frac_out; axis_index", "axis is a unit vector; centre in angstrom; centre_frac is fractional"),
        ("seams_pore_profiles", "Radial, azimuthal, and axial densities about a pore axis.", "sys; type; radial_bins; azimuthal_bins; axial_bins; r_max; axis; direction; direction_len; centre_frac; centre_len; framework_type; origin; masses; masses_len; radius; radial_number; radial_mass; radial_volume; radial_cap; n_radial; theta; azimuthal_number; azimuthal_mass; azimuthal_volume; azimuthal_cap; n_azimuthal; axial; axial_number; axial_mass; axial_volume; axial_cap; n_axial", "radius and r_max in angstrom; theta in radians; densities per cubic angstrom"),
        ("seams_domains", "Largest polar or apolar domain.", "sys; cutoff; site_spec; subset; n_subset; largest; percolation", "cutoff in angstrom; percolation is dimensionless"),
        ("seams_fingerprint", "Topological fingerprint of the bonded graph.", "sys; cutoff; type; k; graph; hops; color_types; out", "cutoff in angstrom; hops is a dimensionless depth"),
        ("seams_fingerprint_atom", "Local key of one atom.", "fp; index; buf; cap; n_out", "text"),
        ("seams_fingerprint_destroy", "Free a fingerprint handle.", "fp", "handle"),
        ("seams_fingerprint_key", "Frame key of a fingerprint.", "fp; buf; cap; n_out", "text"),
        ("seams_fingerprint_rings", "Primitive-ring census stored on a fingerprint.", "fp; counts; counts_len", "dimensionless ring counts"),
        ("seams_hbonds", "Count hydrogen bonds on one frame.", "sys; cutoff; oxygen_type; hydrogen_type; dist_cutoff; angle_cutoff; n_bonds", "distances in angstrom; angle in degrees; n_bonds is dimensionless"),
        ("seams_monolayer", "Primitive-ring histogram of a monolayer.", "sys; cutoff; type; max_depth; sheet_area; counts; counts_len", "cutoff in angstrom; sheet_area in square angstrom"),
        ("seams_neighbours_knn", "Build a k-nearest neighbour list.", "sys; k; cutoff; type; mutual; out", "cutoff in angstrom; k is a dimensionless neighbour count"),
        ("seams_prisms", "Perfect and imperfect prism counts by ring size.", "sys; cutoff; type; perfect; imperfect; len", "cutoff in angstrom; counts are dimensionless"),
        ("seams_rdf", "Partial radial distribution.", "sys; rmax; bins; type_i; type_j; r; g; count; cap; n_out; volume", "r and rmax in angstrom; g is dimensionless; volume in cubic angstrom"),
        ("seams_running_cn", "Running coordination number along the partial RDF.", "sys; rmax; bins; type_i; type_j; r; cn; cap; n_out", "r in angstrom; cn is dimensionless"),
        ("seams_signature_cages", "Count closed cages of one ring census.", "sys; cutoff; type; graph; spec; n_cages; n_atoms", "cutoff in angstrom; counts are dimensionless"),
        ("seams_site_kind", "Enumerator of site-table kinds.", "none", "dimensionless"),
        ("seams_site_table", "Per-atom site kind from a site-table spec.", "sys; spec; kinds; len", "dimensionless kind codes"),
        ("seams_steinhardt", "Local Steinhardt q_l on the cutoff shell, with the average on request.", "sys; cutoff; type; order_l; ql; ql_len; qlbar; qlbar_len", "cutoff in angstrom; q_l is dimensionless"),
        ("seams_switch_rational", "Rational switching function with a C2 taper, and its slope.", "r; r0; d0; n; m; d_on; d_max; s; dsdr", "r, r0, d0, d_on and d_max in angstrom; dsdr per angstrom"),
        ("seams_topo", "Opaque handle of one topological fingerprint.", "none", "handle"),
        ("seams_cages_counts", "Disjoint cage population counts.", "cages; n_hex; n_cubic; n_water; n_both", "dimensionless counts"),
        ("seams_cages_destroy", "Free a cage-membership handle.", "cages", "handle"),
        ("seams_cages_find", "Score hexagonal and double-diamond cages.", "sys; cutoff; type; graph; k; complete; out", "cutoff in angstrom; k is a dimensionless neighbour count"),
        ("seams_cages_labels", "Write one cage code per atom.", "cages; per_atom; len", "dimensionless codes"),
        ("seams_cages_signature", "Count closed cages of one ring census.", "sys; cutoff; type; graph; spec; n_cages; n_atoms", "cutoff in angstrom; counts are dimensionless"),
        ("seams_chill", "Write one original CHILL label per atom.", "sys; cutoff; type; graph; rule; labels; labels_len; counts9", "cutoff in angstrom; labels are dimensionless"),
        ("seams_handle_error", "Return the detail string stored on a handle.", "handle", "text"),
        ("seams_neighbours_copy", "Copy the neighbour list into caller buffers.", "nb; offsets; offsets_cap; n_offsets; cols; cols_cap; nnz", "dimensionless indices; a null buffer queries the length"),
        ("seams_path_nframes", "Count frames in a trajectory path.", "path; nframes", "dimensionless count"),
        ("seams_q6bar", "Write Lechner-Dellago q6-bar and the ice count above a cut.", "sys; cutoff; type; ice_cut; q6bar; q6bar_len; mean; median; n_ice", "cutoff in angstrom; q6-bar is dimensionless"),
        ("seams_ql", "Write local q_l and, on request, its neighbour average.", "sys; cutoff; type; order_l; graph; ql; ql_len; qlbar; qlbar_len", "cutoff in angstrom; q_l is dimensionless"),
        ("seams_rings_vertices", "Copy the atom indices of one ring.", "rings; index; atoms; cap; n_out", "dimensionless indices"),
        ("seams_rings_chordless", "List the chordless cycles of one size.", "nb; size; rings; rings_len; n_rings; per_atom; per_atom_len", "dimensionless indices and counts; a null rings buffer skips the list"),
        ("seams_system_read", "Read one frame from a trajectory path.", "sys; path; frame; type_filter", "frame index is 1-based; coordinates in angstrom"),
        ("seams_system_set_atoms", "Store points and a cell, with size_t lengths.", "sys; xyz; n; box9; box_len; types; ids", "coordinates and box lengths in angstrom"),
        ("seams_system_symmetry", "Write one ice-shell label per atom.", "sys; shell_rmsd; labels; labels_len", "shell_rmsd is a dimensionless residual; labels are dimensionless codes"),
        ("seams_version", "Return the packed release number.", "none", "dimensionless integer, (major << 16) | (minor << 8) | patch"),
        ("seams_version_major", "Return the major version.", "none", "dimensionless integer"),
        ("seams_version_minor", "Return the minor version.", "none", "dimensionless integer"),
        ("seams_version_patch", "Return the patch version.", "none", "dimensionless integer"),
        ("seams_version_string", "Return the version as text.", "none", "text"),
    ],
}


def cxx_rows():
    cut = "cutoff in angstrom; coordinates in angstrom"
    rows = []

    def add(name, purpose, parameters, units):
        rows.append((name, purpose, parameters, units))

    add("seams_frame", "Opaque frame used by the language bindings.", "none", "handle")
    add("seams_frame_box", "Copy the nine LAMMPS cell numbers.", "frame; box9", "lengths in angstrom")
    add("seams_frame_cages", "Score hexagonal and double-diamond cage membership.", "frame; cutoff; type; k; graph; complete; per_atom; n_hex; n_cubic; n_water; n_both", cut + "; k is a dimensionless neighbour count")
    add("seams_frame_chill", "Write one original CHILL label per atom.", "frame; cutoff; type; graph; labels; counts9", cut)
    add("seams_frame_chill_plus", "Write one CHILL+ label per atom.", "frame; cutoff; type; graph; labels; counts9", cut)
    add("seams_frame_chill_plus_rule", "Write CHILL+ labels for a named rule.", "frame; cutoff; type; graph; rule; labels; counts9", cut + "; rule is text")
    add("seams_frame_chill_rings", "Run CHILL+ and primitive rings on one neighbour list.", "frame; cutoff; type; graph; max_ring; skin; labels; counts9; ring_counts; ring_counts_len; times", cut + "; skin in angstrom; phase times in seconds")
    add("seams_frame_free", "Free a language-binding frame.", "frame", "handle")
    add("seams_frame_directed_hbonds", "Directed hydrogen-bond edges sorted by donor, hydrogen, and acceptor.", "frame; pair_cutoff; dist_cutoff; angle_cutoff; donor_types; n_donor_types; acceptor_types; n_acceptor_types; hydrogen_type; exclude_same_mol; donor; hydrogen; acceptor; d_AH; d_DA; angle; cap; n_out", "distances in angstrom; angle in degrees; indices are dimensionless")
    add("seams_frame_from_arrays", "Build a frame from coordinates and a cell.", "xyz; n; box9; types; ids", "coordinates and box lengths in angstrom")
    add("seams_frame_from_hydrogen_cloud", "Build a frame from a heavy-atom cloud and a separate hydrogen cloud.", "heavy_xyz; n_heavy; heavy_types; heavy_ids; heavy_mols; hydrogen_xyz; n_hydrogen; hydrogen_types; hydrogen_ids; hydrogen_mols; box9", "coordinates and box lengths in angstrom")
    add("seams_frame_from_species", "Build a frame and keep molecule ids.", "xyz; n; box9; types; ids; mols", "coordinates and box lengths in angstrom")
    add("seams_frame_ids", "Pointer to the atom ids stored on the frame.", "frame", "dimensionless ids")
    add("seams_frame_index", "Return the frame index that was read.", "frame", "dimensionless index, 1-based in the file")
    add("seams_frame_monolayer", "Count rings in sheets of a given area.", "frame; cutoff; type; max_depth; sheet_area; output_dir; counts; counts_len", cut + "; sheet_area in square angstrom")
    add("seams_frame_neighbour_pairs", "Return the number of directed neighbour pairs.", "frame", "dimensionless count")
    add("seams_frame_neighbours", "Build the neighbour list and discard the rows.", "frame; cutoff; type; graph", cut)
    add("seams_frame_nop", "Return the number of atoms in the frame.", "frame", "dimensionless count")
    add("seams_frame_positions", "Pointer to the coordinates stored on the frame.", "frame", "angstrom")
    add("seams_frame_prisms", "Count perfect and imperfect prism stacks.", "frame; cutoff; type; max_depth; output_dir; rows; n_rows", cut)
    add("seams_frame_q4_q6", "Write local and averaged q4 and q6.", "frame; cutoff; type; q4; q6; q4bar; q6bar", cut + "; order parameters are dimensionless")
    add("seams_frame_q4_q6_chill", "Write q4, q6, and CHILL+ from one cutoff list.", "frame; cutoff; type; q4; q6; q4bar; q6bar; labels; counts9", cut + "; order parameters are dimensionless")
    add("seams_frame_rdf", "Radial distribution of one type pair.", "frame; rmax; nbins; type_i; type_j; r; g; count; volume", "rmax and r in angstrom; g is dimensionless; volume in cubic angstrom")
    add("seams_frame_rdf2d", "Two-dimensional radial distribution in a monolayer.", "frame; cutoff; binwidth; output_dir; r; g", "cutoff, binwidth, and r in angstrom; g is dimensionless")
    add("seams_frame_rdf2d_nbin", "Number of bins in the monolayer RDF.", "cutoff; binwidth", "cutoff and binwidth in angstrom; result is a dimensionless count")
    add("seams_frame_rdf_nbins", "Number of bins in the bulk RDF.", "rmax; nbins", "rmax in angstrom; nbins is a dimensionless count")
    add("seams_frame_read", "Read one frame from a trajectory path.", "path; frame; type_filter", "frame index is dimensionless; coordinates in the file are angstrom")
    add("seams_frame_chordless", "Chordless cycles of one size on a frame.", "frame; cutoff; type; graph; size; rings; rings_len; n_rings; per_atom", "cutoff in angstrom; size and indices are dimensionless, indices 0-based")
    add("seams_frame_rings", "Histogram of primitive rings.", "frame; cutoff; type; graph; max_depth; counts; counts_len", cut + "; counts[k] is a dimensionless ring count")
    add("seams_frame_select", "Keep selected oxygens for later classifiers.", "frame; type; mols; nmol", "type and molecule ids are dimensionless")
    add("seams_frame_set_positions", "Replace coordinates on an array-built frame.", "frame; xyz; n; box9", "coordinates and box lengths in angstrom")
    add("seams_frame_signature", "Count closed cages whose ring census matches a spec.", "frame; cutoff; type; graph; spec; n_cages; n_atoms", cut + "; n_cages and n_atoms are dimensionless")
    add("seams_frame_signature_edge", "Same cage census with an explicit face-edge window.", "frame; cutoff; type; graph; spec; edge; n_cages; n_atoms", cut + "; edge lengths in angstrom")
    add("seams_frame_signature_vertices", "Atom indices of one matched cage, sorted.", "frame; cutoff; type; graph; spec; cage_index; vertices; cap; n_vertices", cut + "; cage_index, cap, and n_vertices are dimensionless")
    add("seams_frame_steinhardt", "Local Steinhardt q_l on the cutoff shell.", "frame; cutoff; type; order_l; ql; qlbar", cut + "; ql is dimensionless")
    add("seams_frame_steinhardt_graph", "Local Steinhardt q_l on a named graph.", "frame; cutoff; type; order_l; graph; ql; qlbar", cut + "; ql is dimensionless")
    add("seams_frame_symmetry", "Per-atom shell label for Ih, Ic, or stacking disorder.", "frame; shell_rmsd; labels", "shell_rmsd is a dimensionless residual; labels are dimensionless codes")
    add("seams_frame_types", "Pointer to the atom types stored on the frame.", "frame", "dimensionless types")
    add("seams_frame_wl", "Normalized Steinhardt w_l for degree 4 or 6.", "frame; cutoff; type; order_l; wl", cut + "; wl is dimensionless")
    add("seams_frames_jump_tau90", "Time for an H-H vector to rotate 90 degrees.", "first; second; dt; oxygen_type; hydrogen_type; tau", "dt and tau in the caller's time unit; types are dimensionless")
    add("seams_lang_version", "Version string of the language-binding library.", "none", "text")
    add("seams_last_error", "Return the thread-local error detail.", "none", "text")
    add("seams_path_nframes", "Count frames in a trajectory path.", "path", "dimensionless count")
    add("seams_phase_times", "Seconds spent in neighbours, CHILL+, and rings.", "neighbours; chill; rings; reused", "times in seconds; reused is 0 or 1")
    add("seams_prism_row", "One row of a prism stack: size, perfect, imperfect.", "size; perfect; imperfect", "dimensionless counts")
    return rows


def groups():
    return {"c": list(RAW["c"]), "cxx": cxx_rows()}


def render(rows, example):
    lines = ["", "## Symbol reference", ""]
    for name, purpose, parameters, units in rows:
        lines.append("### {}".format(name))
        lines.append("")
        lines.append("Purpose: {}".format(purpose))
        lines.append("")
        lines.append("Parameters: {}".format(parameters))
        lines.append("")
        lines.append("Units: {}".format(units))
        lines.append("")
        lines.append("Example: `{}`".format(example))
        lines.append("")
    return "\n".join(lines)


def marker_lines(text, marker):
    return [text.count("\n", 0, m.start()) + 1 for m in re.finditer(re.escape(marker), text)]


def block_span(text, name):
    """Offsets of the one BEGIN and END marker, or None when the page has neither.

    Any other marker layout raises ValueError naming the marker lines.
    """
    begins = marker_lines(text, BEGIN)
    ends = marker_lines(text, END)
    if not begins and not ends:
        return None
    if len(begins) != 1 or len(ends) != 1 or text.find(END) < text.find(BEGIN):
        raise ValueError(
            "{}: need exactly one API_SYMBOLS_BEGIN followed by one API_SYMBOLS_END, "
            "found API_SYMBOLS_BEGIN on line(s) {} and API_SYMBOLS_END on line(s) {}".format(
                name,
                ", ".join(map(str, begins)) or "none",
                ", ".join(map(str, ends)) or "none",
            )
        )
    return text.find(BEGIN), text.find(END)


def splice_text(text, wrapped, name):
    """Return text with its one symbol block replaced, or a block appended."""
    span = block_span(text, name)
    if span is None:
        if not text.endswith("\n"):
            text += "\n"
        return text + "\n" + wrapped
    start, stop = span
    stop += len(END)
    if text.startswith("\r\n", stop):
        stop += 2
    elif text.startswith("\n", stop):
        stop += 1
    return text[:start] + wrapped + text[stop:]


def splice(path, block):
    text = path.read_text()
    path.write_text(splice_text(text, BEGIN + "\n" + block + END + "\n", path))


def main():
    import sys

    wanted = {
        "c": check_c_symbols.c_header_symbols(),
        "cxx": check_c_symbols.cxx_symbols(),
    }
    have = groups()
    errors = []
    for lang, names in wanted.items():
        got = [row[0] for row in have[lang]]
        if got != names and sorted(got) != list(names):
            missing = sorted(set(names) - set(got))
            extra = sorted(set(got) - set(names))
            if missing or extra:
                errors.append("{} missing {} extra {}".format(lang, missing, extra))
        if len(got) != len(set(got)):
            errors.append("{} has a duplicate name".format(lang))
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    order = {lang: {name: i for i, name in enumerate(names)} for lang, names in wanted.items()}
    for lang, rows in have.items():
        rows.sort(key=lambda row: order[lang][row[0]])
        splice(API / PAGES[lang], render(rows, EXAMPLES[lang]))
    print("wrote symbol reference for {} names".format(sum(len(v) for v in wanted.values())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
