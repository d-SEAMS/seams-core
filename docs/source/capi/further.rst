Further analyses
================


Brine fronts, topology, and the remaining exports.

The stable C interface provides 136 exported functions through ``include/seams.h``.

.. _capi-seams_tetrahedral_order:

seams_tetrahedral_order
-----------------------


.. code-block:: c

   seams_status seams_tetrahedral_order( seams_system *sys, const int *centres, size_t n_centres, const int *partners, size_t n_partners, int convention, double cutoff, double *q, size_t q_len)

Errington-Debenedetti tetrahedral order for arbitrary selections.

``sys``
    Frame handle.

``centres``
    Centre indices, or NULL when n_centres is zero.

``n_centres``
    Centre count. Zero means every atom.

``partners``
    Partner indices, or NULL when n_partners is zero.

``n_partners``
    Partner count. Zero means every atom.

``convention``
    One ::seams_tetrahedral_neighbours value. Any other value returns ::SEAMS_ERR_ARG.

``cutoff``
    Positive finite cutoff in WITHIN_CUTOFF mode; ignored in NEAREST_FOUR mode.

``q``
    Caller buffer, one value per selected centre.

``q_len``
    Length of q.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

centres and partners contain zero-based frame indices. A NULL pointer with zero length selects every atom. A centre is excluded from its own partner shell. q = 1 - 9/(2 N (N-1)) sum_{j<k} (cos psi_jk + 1/3)^2 over the N shell neighbours: a perfect tetrahedron is 1 and an ideal gas averages 0. NEAREST_FOUR uses the four nearest selected partners, N = 4 and the Errington-Debenedetti factor 3/8, and ignores cutoff. WITHIN_CUTOFF uses every selected partner at or inside cutoff. In both modes a centre with fewer than four neighbours receives quiet NaN. The product mode selects how to compute direction dot products. The sum mode selects how to add the squared angular terms.

@par Handle access Non-const only because the call clears the handle error slot. @par Ownership The caller owns every selection and output buffer. @par Thread safety Exclusive use of sys.

.. _capi-seams_lsi:

seams_lsi
---------


.. code-block:: c

   seams_status seams_lsi(seams_system *sys, const int *centres, size_t n_centres, const int *partners, size_t n_partners, double cutoff, double *lsi, size_t lsi_len)

Local Structure Index for arbitrary selections.

``sys``
    Frame handle.

``centres``
    Centre indices, or NULL when n_centres is zero.

``n_centres``
    Centre count. Zero means every atom.

``partners``
    Partner indices, or NULL when n_partners is zero.

``n_partners``
    Partner count. Zero means every atom.

``cutoff``
    Positive finite shell cutoff.

``lsi``
    Caller buffer, one value per selected centre.

``lsi_len``
    Length of lsi.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

Shiratani-Sasai index. For each centre, selected-partner distances are sorted, r_1 <= ... <= r_N <= cutoff < r_{N+1}. The result is the population variance of the N gaps r_{i+1} - r_i, i = 1..N; the last gap reaches the first partner beyond cutoff. A centre with no partner inside cutoff, or none beyond it, receives quiet NaN.

@par Handle access Non-const only because the call clears the handle error slot. @par Ownership The caller owns every selection and output buffer. @par Thread safety Exclusive use of sys.

.. _capi-seams_voronoi_find:

seams_voronoi_find
------------------


.. code-block:: c

   seams_status seams_voronoi_find(seams_system *sys, double seed_radius, seams_voronoi **out)

Build the ordinary Voronoi tessellation of a fully periodic frame.

``sys``
    Frame handle. Its selected sites are the generators.

``seed_radius``
    Positive search radius in angstroms, or zero to choose from the site density.

``out``
    Receives an owned result. On failure \*out is NULL.

Returns: ::SEAMS_OK, or an error for invalid input or a cell that cannot be certified.

@par Ownership Free the result with seams_voronoi_destroy(). The frame may be freed independently. @par Thread safety Exclusive use of sys because the call writes the frame's error slot.

.. _capi-seams_voronoi_find_radical:

seams_voronoi_find_radical
--------------------------


.. code-block:: c

   seams_status seams_voronoi_find_radical(seams_system *sys, const double *radii, size_t n_radii, double seed_radius, seams_voronoi **out)

Build the radical (power) tessellation of a fully periodic frame, one radius per site.

``sys``
    Frame handle. Its selected sites are the generators.

``radii``
    One finite, nonnegative radius in angstroms for each site, in frame order.

``n_radii``
    Number of radii. It has to be seams_system_count().

``seed_radius``
    Positive radius of the first search in angstroms, or zero to choose from the site density. The cells do not depend on it.

``out``
    Receives an owned result. On failure \*out is NULL.

Returns: ::SEAMS_OK, ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE for a radius or a cell that cannot be certified, ::SEAMS_ERR_ARG for another number of radii, a frame without a periodic box or two sites of one radius at one position, or ::SEAMS_ERR_NOMEM.

A point belongs to the site, or the image of a site, for which the squared distance less the squared radius is least. The larger of two neighbours takes the larger part, and equal radii give the cells of seams_voronoi_find(). A site can own no point at all: its volume and surface area are zero and it has no face. Faces come in the order of their neighbour, then of its shift. @par Ownership Free the result with seams_voronoi_destroy(). The frame may be freed independently. @par Thread safety Exclusive use of sys because the call writes the frame's error slot.

.. _capi-seams_voronoi_get_view:

seams_voronoi_get_view
----------------------


.. code-block:: c

   seams_status seams_voronoi_get_view(const seams_voronoi *cells, seams_voronoi_view *out)

Borrow the arrays of a tessellation.

``cells``
    Result handle.

``out``
    Receives a view valid until cells is destroyed.

Returns: ::SEAMS_OK or ::SEAMS_ERR_NULL.

@par Ownership The result owns the arrays. Do not modify or free them. @par Thread safety Read-only calls may share cells. Do not destroy a result while a reader uses its view.

.. _capi-seams_voronoi_destroy:

seams_voronoi_destroy
---------------------


.. code-block:: c

   void seams_voronoi_destroy(seams_voronoi *cells)

Release a tessellation and its arrays.

``cells``
    Result handle, or NULL.

@par Ownership Releases the handle and invalidates its views. @par Thread safety Exclusive use of cells.

.. _capi-seams_switch_rational:

seams_switch_rational
---------------------


.. code-block:: c

   seams_status seams_switch_rational(double r, double r0, double d0, int n, int m, double d_on, double d_max, double *s, double *dsdr)

PLUMED RATIONAL switching function with a C2 taper to zero.

``r``
    Distance, Angstrom. Not negative.

``r0``
    Positive length scale, Angstrom.

``d0``
    Plateau radius, Angstrom, at least zero.

``n``
    Numerator exponent, from 1 through 4096.

``m``
    Denominator exponent, greater than n and at most 4096. Zero selects 2 \* n, which needs 2 \* n <= 4096.

``d_on``
    Taper start, Angstrom, from d0 and below d_max.

``d_max``
    Radius where s reaches zero, Angstrom.

``s``
    Receives s(r).

``dsdr``
    Receives ds/dr in 1/Angstrom, the right derivative at r = d0, or NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_RANGE.

A value rounded to zero or one can still have a nonzero slope. For small length scales the derivative divides a partial power by the distance scale before the full power can underflow. Within the taper, it retains both the slope of the rational factor and the slope of the taper, even when the rational factor rounds to zero. For x = (r - d0) / r0, s = (1 - x^n) / (1 - x^m) for r > d0 and 1 for r <= d0, times a taper that is 1 below d_on, 0 at and beyond d_max, and 1 - u^3 (10 - 15u + 6u^2) for u = (r - d_on) / (d_max - d_on) between them. s and its first two derivatives vanish at d_max. On r >= 0, s is C^2 in r except at r = d0 > 0 with n < 3, where it is only C^(n-1). At r = d0, dsdr is the right derivative: -1 / r0 for n = 1 and 0 otherwise. Above x = 1, s is evaluated in 1 / x, so for every finite argument s is finite when n and m are at most 4096. A larger exponent is ::SEAMS_ERR_RANGE and the message names 4096. ds/dr can exceed double range when r0 or d_max - d_on is near the smallest doubles; when dsdr is not NULL that is ::SEAMS_ERR_RANGE, and neither output is written. @par Ownership The caller owns s and dsdr. The call keeps no state. @par Thread safety Safe from any thread. @par Example @code double sw = 0, dsw = 0; seams_switch_rational(3.0, 0.5, 2.5, 6, 0, 3.3, 3.5, &sw, &dsw); @endcode

.. _capi-seams_cv_create:

seams_cv_create
---------------


.. code-block:: c

   seams_status seams_cv_create(double r0, double d0, int n, int m, double d_on, double d_max, int max_ring, seams_cv **out)

Create a smooth collective-variable workspace.

``r0``
    Switching length scale, Angstrom. See seams_switch_rational().

``d0``
    Switching plateau radius, Angstrom.

``n``
    Switching numerator exponent, from 1 through 4096.

``m``
    Switching denominator exponent, greater than n and at most 4096. Zero selects 2 \* n, which needs 2 \* n <= 4096.

``d_on``
    Taper start, Angstrom.

``d_max``
    Radius where every bond weight reaches zero, Angstrom.

``max_ring``
    Largest candidate ring, from 3 through 10.

``out``
    Receives a new handle. On failure \*out is NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM.

@par Ownership The caller frees \*out with seams_cv_destroy(). The handle holds no frame until seams_cv_rebuild(). @par Thread safety The new handle is private to the caller. @par Example @code seams_cv \*cv = NULL; if (seams_cv_create(0.5, 2.5, 6, 0, 3.3, 3.5, 6, &cv) == SEAMS_OK) { seams_cv_destroy(cv); } @endcode

.. _capi-seams_cv_destroy:

seams_cv_destroy
----------------


.. code-block:: c

   void seams_cv_destroy(seams_cv *cv)

Free a collective-variable workspace.

``cv``
    Handle from seams_cv_create(), or NULL. NULL is ignored.

@par Ownership Releases the handle, its topology and its state clauses. @par Thread safety The caller must not use cv after this returns. @par Example @code seams_cv \*cv = NULL; seams_cv_create(0.3, 2.8, 6, 0, 2.9, 3.0, 6, &cv); seams_cv_destroy(cv); @endcode

.. _capi-seams_cv_rebuild:

seams_cv_rebuild
----------------


.. code-block:: c

   seams_status seams_cv_rebuild(seams_cv *cv, const seams_system *sys, int type, const int *atoms, size_t n_atoms, double skin)

List the graph and fix the candidate rings for the next frames.

``cv``
    Workspace handle.

``sys``
    Frame handle that holds a frame.

``type``
    Species to select. Zero and negative select every atom.

``atoms``
    Frame indices to select, or NULL for every atom of type.

``n_atoms``
    Length of atoms. Ignored when atoms is NULL.

``skin``
    Verlet skin, Angstrom, at least zero. d_max + skin must be below half the narrowest width of the cell.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_BOX, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

Bonds are the selected pairs within d_max + skin. If linkcell cannot represent the cell volume, the periodic neighbour search uses the same cutoff test as the other lists. A mesh that is too fine returns ::SEAMS_ERR_RANGE and leaves the topology intact. The candidate rings, their shortcut paths and the hexagon pairs are fixed until the next rebuild. While no selected atom has moved more than skin / 2 from its position here, the cell is unchanged and every atom type is unchanged, a ring, ring-atom or hexagon-pair value computed from this topology equals the value from a fresh rebuild. So do prism stacks (::SEAMS_CV_PRISM_STACKS), cage labels (::SEAMS_CV_CAGE_LABEL) and equatorial counts (::SEAMS_CV_EQUATOR_COUNT), read from the same fixed candidates. So does a gyration value of a compact selection. See seams_cv_value(). A type change marks the selection stale. The ring and shortcut searches are bounded by the ring size. Each cycle is grown once, from its lowest-index atom, as two vertex-disjoint paths no longer than half the ring. With D the largest degree in the list and L = floor(max_ring / 2), one root may take sum_{k=1}^{L} D^k path steps and at most the smaller of the square of that sum and max_ring squared times that sum cycles. Passing either stores no cycles, and the message names that limit and that root atom. The stored cycles of the whole frame may hold at most 2147483647 ring atoms; passing that also stores no cycles, and the message names that limit. Stored ring counts use compensated binary64 sums in ring order. A value call without a gradient accumulates all sizes and the total in one traversal. The workspace reuses those counts while the topology and bond weights are unchanged. A complete graph whose closed-form cycle count or simple-path node count would pass that same budget is refused before the search; when max_ring is at most 6 that refusal also stores no cycles and the message names the budget. A ring-atom value, a hexagon-pair value, a prism-stack value, a cage-label value, an equatorial count, a ring-weighted gyration value, or a ring-count gradient then returns ::SEAMS_ERR_RANGE and repeats that message. Above max_ring 6 those listing limits, and a shortcut search on one ring that would pass its degree-and-ring visit budget, are ::SEAMS_ERR_RANGE and the message names that limit. Rings and paths are not dropped. Hexagon pairs are indexed by vertex pair at every frame size. seams_cv_needs_rebuild() reports when the topology no longer matches the frame, and seams_cv_value() then refuses the frame. @par Handle access Writes the topology into cv. Reads sys. @par Ownership The caller owns atoms. The workspace keeps a copy of the selection and of the coordinates and cell of this frame. @par Thread safety Exclusive use of cv. Read-only use of sys. @par Example @code seams_cv \*cv = NULL; seams_cv_create(0.3, 2.8, 6, 0, 2.9, 3.0, 6, &cv); seams_cv_rebuild(cv, sys, 0, NULL, 0, 0.1); seams_cv_destroy(cv); @endcode

.. _capi-seams_cv_needs_rebuild:

seams_cv_needs_rebuild
----------------------


.. code-block:: c

   seams_status seams_cv_needs_rebuild(const seams_cv *cv, const seams_system *sys, int *stale)

Whether a frame needs seams_cv_rebuild() before the next value.

``cv``
    Workspace handle.

``sys``
    Frame handle that holds a frame.

``stale``
    Written only on ::SEAMS_OK. Then 1 when the workspace has not been rebuilt, the atom count, cell, or origin differs, an atom type differs, or a selected atom's squared minimum-image displacement is greater than (skin / 2)^2, and 0 when none of those holds. Left unchanged on any error.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE.

It compares state only and does not bin the cell. A too-fine mesh is reported by seams_cv_rebuild() as ::SEAMS_ERR_RANGE. stale is written only on ::SEAMS_OK and left unchanged on any error. With skin 0.1, the atoms (0, 0, 0) and (1, 0, 0) in an orthorhombic cell of edge 30 with origin (0, 0, 0) rebuild, and moving the first atom to (30 \* 2^52, 0, 0) on that same cell returns ::SEAMS_ERR_RANGE and leaves a pre-set stale of 7 unchanged. @par Ownership The caller owns stale. @par Thread safety Read-only: may run alongside other const calls on cv and sys. @par Example @code seams_cv \*cv = NULL; seams_cv_create(0.3, 2.8, 6, 0, 2.9, 3.0, 6, &cv); seams_cv_rebuild(cv, sys, 0, NULL, 0, 0.1); int stale = 0; seams_cv_needs_rebuild(cv, sys, &stale); seams_cv_destroy(cv); @endcode

.. _capi-seams_cv_topology:

seams_cv_topology
-----------------


.. code-block:: c

   seams_status seams_cv_topology(const seams_cv *cv, size_t *n_edges, size_t *n_rings, size_t *n_pairs)

Sizes of the fixed topology.

``cv``
    Workspace handle.

``n_edges``
    Receives the number of listed bonds, or NULL.

``n_rings``
    Receives the number of candidate rings, or NULL. This is 0 when the ring count was summed instead of stored.

``n_pairs``
    Receives the number of candidate hexagon pairs, or NULL. A pair whose rings have a bond of weight 0 at the bond weights of the last rebuild or value call is not counted. This is 0 when the ring count was summed instead of stored.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE before the first rebuild.

@par Ownership The caller owns the three outputs. @par Thread safety Read-only: may run alongside other const calls on cv. @par Example @code seams_cv \*cv = NULL; seams_cv_create(0.3, 2.8, 6, 0, 2.9, 3.0, 6, &cv); seams_cv_rebuild(cv, sys, 0, NULL, 0, 0.1); size_t edges = 0, rings = 0, pairs = 0; seams_cv_topology(cv, &edges, &rings, &pairs); seams_cv_destroy(cv); @endcode

.. _capi-seams_cv_value:

seams_cv_value
--------------


.. code-block:: c

   seams_status seams_cv_value(seams_cv *cv, const seams_system *sys, int kind, int arg, double *value, double *grad, size_t grad_len)

Value and gradient of one collective variable.

``cv``
    Workspace handle after seams_cv_rebuild().

``sys``
    Frame with the atom count and cell of the rebuild.

``kind``
    A ::seams_cv_kind code.

``arg``
    Ring size, weight choice, or state index, as above.

``value``
    Receives the value.

``grad``
    Caller buffer of 3 \* natoms doubles for d value / d x in 1/Angstrom times the unit of value, or NULL to skip it.

``grad_len``
    Length of grad. Ignored when grad is NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE when cv needs a rebuild for sys, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

Gyration uses compensated sums for the centroid and tensor entries. State clauses with the same weights share these results within one evaluation. ::SEAMS_CV_RING_COUNT sums the ring weights of size arg. ::SEAMS_CV_RING_ATOMS sums 1 - prod (1 - w) over the rings of size arg through each selected atom. ::SEAMS_CV_HEX_BASAL_PAIRS sums w_a w_b B over vertex-disjoint hexagon pairs, B the soft form of the hexagonal-cage basal test of either ring against the other; arg is 0. These three are as smooth as the switch. ::SEAMS_CV_PRISM_STACKS sums w_a w_b P over vertex-disjoint equal rings of size arg, or of every size when arg is 0, where P is the soft prism basal test of either ring against the other. ::SEAMS_CV_CAGE_LABEL sums the soft population of label arg over the selected atoms: 0 is water, 1 hexagonal, 2 double-diamond and 3 both. That label mirrors only the cutoff-graph labelling. A ring carries a hexagonal flag from the smooth basal or prismatic test and a double-diamond flag from the smooth equatorial test, and an atom's label is the product of those flags over the candidate cycles through it. The label does not run the seeded flood, ringAdjacentCompletion, or the tetragon and shape filters, and it uses those candidate cycles rather than the primitive rings plus the contractible rings. ::SEAMS_CV_EQUATOR_COUNT sums the soft equatorial indicator of each hexagon and takes arg 0. The prism, label and equatorial values are as smooth as the switch. ::SEAMS_CV_GYRATION_RG2, ::SEAMS_CV_GYRATION_VOLUME and ::SEAMS_CV_GYRATION_E2 use the gyration tensor G of the selected atoms, unwrapped along bonds, with weight 1 when arg is -1 and the ring participation of size arg otherwise. The squared radius is tr G. The volume is (4 pi / 3) 5^(3/2) sqrt(det G), the volume of the uniform ellipsoid with that tensor. ::SEAMS_CV_GYRATION_E2 is the sum of the pairwise products of the eigenvalues of G, (tr G)^2 - tr(G^2) over 2, in angstrom to the fourth. A part of the selection that no bond reaches is placed by its minimum image from the first selected atom. A selection that is not compact, one whose unwrapped diameter is at least half the narrowest cell width, uses that same placement: the value and the gradient stay finite, and they are not a smooth function of the coordinates where a minimum-image vector flips. The three are smooth while the selection is compact, its atoms all closer to each other than half the narrowest cell width in some periodic image, and its total weight is positive. With total weight 0 each value and gradient is 0, so with ring weights they jump to 0 as the last ring breaks. The volume is in general not differentiable where the cluster becomes flat, det G = 0; there it and its gradient are 0. The same 0 value and 0 gradient are returned when the smallest eigenvalue of G is at most 1e-10 times the largest, so a coplanar cloud whose determinant rounds positive stays flat. ::SEAMS_CV_GYRATION_E2 is a polynomial in the coordinates, so it stays smooth on that flat cluster, and its gradient is nonzero there when an in-plane motion changes the extent. The ellipsoid volume of a cluster that is not flat is unchanged. ::SEAMS_CV_STATE returns state arg, as smooth as the variables its clauses read. A value or gradient entry outside double range, from switch parameters near the smallest doubles or coordinates near the largest, is ::SEAMS_ERR_RANGE, and neither value nor grad is written. On a summed ring count, a ring-atom value, a hexagon-pair value, a prism-stack value, a cage-label value, an equatorial count, a ring-weighted gyration, or a ring-count gradient is ::SEAMS_ERR_RANGE and the message names the per-root degree limit and the root atom, or the cycle budget when the complete graph was refused before the search; the ring count itself is still returned. @par Handle access Non-const because the evaluation keeps bond-weight scratch on cv. The topology is not changed. @par Ownership The caller owns value and grad. @par Thread safety Exclusive use of cv. Read-only use of sys. @par Example @code seams_cv \*cv = NULL; seams_cv_create(0.3, 2.8, 6, 0, 2.9, 3.0, 6, &cv); seams_cv_rebuild(cv, sys, 0, NULL, 0, 0.1); double n6 = 0; seams_cv_value(cv, sys, SEAMS_CV_RING_COUNT, 6, &n6, NULL, 0); seams_cv_destroy(cv); @endcode

.. _capi-seams_cv_state_clause:

seams_cv_state_clause
---------------------


.. code-block:: c

   seams_status seams_cv_state_clause(seams_cv *cv, int state, int kind, int arg, double threshold, double width, int above)

Add a soft threshold factor to a state.

``cv``
    Workspace handle.

``state``
    Index of the state to extend, or the current number of states to open a new one.

``kind``
    A ::seams_cv_kind code.

``arg``
    Argument of kind, as for seams_cv_value(); for ::SEAMS_CV_STATE an index below state.

``threshold``
    Threshold, in the unit of the variable.

``width``
    Positive logistic width, in the unit of the variable. Zero only for ::SEAMS_CV_STATE.

``above``
    Nonzero for a factor that rises through the threshold.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM.

A state is the product of its factors. A factor on a collective variable v is sigma((v - threshold) / width) when above is nonzero and 1 - sigma((v - threshold) / width) otherwise, sigma(z) = 1 / (1 + e^-z). A factor of kind ::SEAMS_CV_STATE reads an earlier state chi; with width zero it is chi itself, or 1 - chi when above is zero, so states compose by product (and), complement (not), and 1 - (1 - a)(1 - b) (or). @par Handle access Appends to the state list of cv. @par Ownership The workspace keeps the clause until it is destroyed. @par Thread safety Exclusive use of cv. @par Example @code seams_cv \*cv = NULL; seams_cv_create(0.3, 2.8, 6, 0, 2.9, 3.0, 6, &cv); seams_cv_state_clause(cv, 0, SEAMS_CV_RING_COUNT, 6, 40.0, 4.0, 1); seams_cv_destroy(cv); @endcode

.. _capi-seams_cv_states:

seams_cv_states
---------------


.. code-block:: c

   seams_status seams_cv_states(seams_cv *cv, const seams_system *sys, double *chi, size_t chi_len, size_t *n_states, double *grad, size_t grad_len)

Soft indicator of every state, with gradients on request.

``cv``
    Workspace handle after seams_cv_rebuild().

``sys``
    Frame with the atom count and cell of the rebuild.

``chi``
    Caller buffer of one double per state, each in [0, 1], or NULL to query n_states.

``chi_len``
    Length of chi. Ignored when chi is NULL.

``n_states``
    Receives the number of states.

``grad``
    Caller buffer of n_states rows of 3 \* natoms doubles, d chi / d x in 1/Angstrom, or NULL to skip it.

``grad_len``
    Length of grad. Ignored when grad is NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE when cv needs a rebuild for sys, ::SEAMS_ERR_RANGE, also when a chi or a gradient entry is outside double range and neither chi nor grad is written, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

@par Handle access Non-const because the evaluation keeps bond-weight scratch on cv. @par Ownership The caller owns chi, n_states and grad. @par Thread safety Exclusive use of cv. Read-only use of sys. @par Example @code seams_cv \*cv = NULL; seams_cv_create(0.3, 2.8, 6, 0, 2.9, 3.0, 6, &cv); seams_cv_rebuild(cv, sys, 0, NULL, 0, 0.1); seams_cv_state_clause(cv, 0, SEAMS_CV_RING_COUNT, 6, 40.0, 4.0, 1); seams_cv_state_clause(cv, 1, SEAMS_CV_STATE, 0, 0.0, 0.0, 0); double chi[2]; size_t n_states = 0; seams_cv_states(cv, sys, chi, 2, &n_states, NULL, 0); seams_cv_destroy(cv); @endcode

.. _capi-seams_brine_analyse:

seams_brine_analyse
-------------------


.. code-block:: c

   seams_status seams_brine_analyse(seams_system *sys, const int *ice, size_t n_ice, int water_type, int ion_type, int n_bins, int axis, seams_brine **out)

Planar ice/brine front from an ice assignment.

``sys``
    Frame handle.

``ice``
    Per-atom ice flags, length n_ice.

``n_ice``
    Must equal the frame count.

``water_type``
    Species kept as water, or 0.

``ion_type``
    Species kept as ions, or 0 for none.

``n_bins``
    Bin count along axis, or 0 for 20.

``axis``
    0, 1, or 2.

``out``
    Receives a new handle. On failure \*out is NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

ice[i] is non-zero when atom i is ice. water_type 0 keeps every atom whose type is not ion_type. ion_type 0 means the frame has no ions. n_bins 0 selects 20 bins. axis is 0, 1, or 2. The ice fraction cut is 0.5, and the bulk ice and liquid cuts are 0.85 and 0.15.

The bins are parallel to the faces that the other two edges of the cell span. Places count from the lower face along its normal, and the bins fill the distance of the two faces. With right angles that is the coordinate along axis. In a tilted cell the faces across x or y are closer together than the bounds of the cell. Waters join a pocket by their nearest images. A frame without a cell has no front: found is 0, the first bin of the profile holds every atom, and waters join a pocket by their plain distance.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller frees \*out with seams_brine_destroy(). @par Thread safety Exclusive use of sys. @par Example @code seams_brine \*front = NULL; if (seams_brine_analyse(sys, ice, n, 1, 2, 0, 2, &front) == SEAMS_OK) { seams_brine_destroy(front); } @endcode

.. _capi-seams_brine_destroy:

seams_brine_destroy
-------------------


.. code-block:: c

   void seams_brine_destroy(seams_brine *front)

Free a brine-front handle.

``front``
    Handle from seams_brine_analyse(), or NULL. NULL is ignored.

@par Ownership Releases the handle and its profile. @par Thread safety The caller must not use front after this returns. @par Example @code seams_brine_destroy(front); @endcode

.. _capi-seams_brine_fronts:

seams_brine_fronts
------------------


.. code-block:: c

   seams_status seams_brine_fronts(const seams_brine *front, double *z_enter, double *z_exit, double *thickness, int *found)

The two planar crossings of the ice slab.

``front``
    Brine handle.

``z_enter``
    Where the ice fraction crosses the cut on entering the ice from the lower side, or NULL.

``z_exit``
    The crossing on leaving the ice, or NULL.

``thickness``
    Ice run between the two, or NULL.

``found``
    Receives 1 when both crossings exist, otherwise 0, or NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL when front is NULL or every output pointer is NULL.

Lengths are Angstrom, along the normal of the faces across the axis of seams_brine_analyse().

@par Ownership The caller owns front; the call borrows it. z_enter, z_exit, thickness and found are caller storage that the call fills. The library keeps no pointer to any argument. @par Thread safety Read-only: may run alongside other const calls on front, and not alongside a non-const call on front. @par Example @code double thick = 0; int found = 0; seams_brine_fronts(front, NULL, NULL, &thick, &found); @endcode

.. _capi-seams_brine_rejection:

seams_brine_rejection
---------------------


.. code-block:: c

   seams_status seams_brine_rejection(const seams_brine *front, double *c_ice, double *c_liquid, double *k, int *defined)

Molal rejection coefficient k = c_ice / c_liquid.

``front``
    Brine handle.

``c_ice``
    Bulk ice molality, or NULL.

``c_liquid``
    Bulk liquid molality, or NULL.

``k``
    The ratio, or NULL. Unchanged when the ratio is undefined.

``defined``
    Receives 1 when the liquid bulk contains salt or the ice bulk does not, otherwise 0, or NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL when front is NULL or every output pointer is NULL.

Molality is formula units per kilogram of water.

@par Ownership The caller owns front; the call borrows it. c_ice, c_liquid, k and defined are caller storage that the call fills. The library keeps no pointer to any argument. @par Thread safety Read-only: may run alongside other const calls on front, and not alongside a non-const call on front. @par Example @code double k = 0; int defined = 0; seams_brine_rejection(front, NULL, NULL, &k, &defined); @endcode

.. _capi-seams_brine_profile:

seams_brine_profile
-------------------


.. code-block:: c

   seams_status seams_brine_profile(const seams_brine *front, double *z_mid, double *molality, double *ice_fraction, size_t cap, size_t *n_out)

Concentration profile along the front axis.

``front``
    Brine handle.

``z_mid``
    Bin centers, or NULL to skip the column.

``molality``
    Bin molalities, or NULL to skip the column.

``ice_fraction``
    Bin ice fractions, or NULL to skip the column.

``cap``
    Capacity of each non-NULL column.

``n_out``
    Receives the bin count.

Returns: ::SEAMS_OK when every non-NULL column was filled, or when every column pointer was NULL and n_out was written. ::SEAMS_ERR_RANGE when a non-NULL column is short. ::SEAMS_ERR_NULL when front or n_out is NULL.

z_mid is Angstrom, along the normal of the faces across the axis of seams_brine_analyse(). molality is mol/kg. ice_fraction is dimensionless.

@par Ownership The caller owns the columns. @par Thread safety Read-only: may run alongside other const calls on front, and not alongside a non-const call on front. @par Example @code size_t bins = 0; seams_brine_profile(front, NULL, NULL, NULL, 0, &bins); @endcode

.. _capi-seams_brine_pockets:

seams_brine_pockets
-------------------


.. code-block:: c

   seams_status seams_brine_pockets(const seams_brine *front, int *n_pockets, int *reservoir_waters)

Brine pockets trapped in the ice, excluding the liquid reservoir.

``front``
    Brine handle.

``n_pockets``
    Receives the pocket count, or NULL.

``reservoir_waters``
    Receives the water count of the liquid reservoir, or NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL when front is NULL or both output pointers are NULL.

@par Ownership The caller owns front; the call borrows it. n_pockets and reservoir_waters are caller storage that the call fills. The library keeps no pointer to any argument. @par Thread safety Read-only: may run alongside other const calls on front, and not alongside a non-const call on front. @par Example @code int pockets = 0; seams_brine_pockets(front, &pockets, NULL); @endcode

.. _capi-seams_rdf:

seams_rdf
---------


.. code-block:: c

   seams_status seams_rdf(seams_system *sys, double rmax, int bins, int type_i, int type_j, double *r, double *g, int *count, size_t cap, size_t *n_out, double *volume)

Partial radial distribution.

``sys``
    Frame handle.

``rmax``
    Positive finite outer radius, Angstrom.

``bins``
    Bin count. Zero selects about rmax / 0.1.

``type_i``
    First species. Zero and negative keep every atom of a single-species frame, or every atom as one species otherwise.

``type_j``
    Second species. Zero and negative reuse the type_i species.

``r``
    Bin centers, or NULL to query.

``g``
    g(r) per bin, or NULL to query.

``count``
    Pair count per bin, or NULL to query.

``cap``
    Capacity of each non-NULL column.

``n_out``
    Receives the bin count.

``volume``
    Receives the cell volume, or NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

r is Angstrom. g is dimensionless. volume is cubic Angstrom.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns the columns. @par Thread safety Exclusive use of sys. @par Example @code size_t bins = 0; seams_rdf(sys, 8.0, 80, 0, 0, NULL, NULL, NULL, 0, &bins, NULL); @endcode

.. _capi-seams_running_cn:

seams_running_cn
----------------


.. code-block:: c

   seams_status seams_running_cn(seams_system *sys, double rmax, int bins, int type_i, int type_j, double *r, double *cn, size_t cap, size_t *n_out)

Running coordination number along the partial RDF.

``sys``
    Frame handle.

``rmax``
    Positive finite outer radius, Angstrom.

``bins``
    Bin count. Zero selects about rmax / 0.1.

``type_i``
    Central species, as in seams_rdf().

``type_j``
    Counted species, as in seams_rdf().

``r``
    Bin centers, Angstrom, or NULL to query.

``cn``
    Running coordination number, or NULL to query.

``cap``
    Capacity of each non-NULL column.

``n_out``
    Receives the bin count.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns the columns. @par Thread safety Exclusive use of sys. @par Example @code double r[80], cn[80]; size_t bins = 0; seams_running_cn(sys, 8.0, 80, 0, 0, r, cn, 80, &bins); @endcode

.. _capi-seams_coordination:

seams_coordination
------------------


.. code-block:: c

   seams_status seams_coordination(seams_system *sys, double rmax, int bins, int type_i, int type_j, double *cn)

Coordination number integrated to rmax.

``sys``
    Frame handle.

``rmax``
    Positive finite outer radius, Angstrom.

``bins``
    Bin count. Zero selects about rmax / 0.1.

``type_i``
    Central species, as in seams_rdf().

``type_j``
    Counted species, as in seams_rdf().

``cn``
    Receives the coordination number.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns sys; the call borrows it. cn is caller storage that the call fills. The library keeps no pointer to any argument. @par Thread safety Exclusive use of sys. @par Example @code double cn = 0; seams_coordination(sys, 3.5, 0, 1, 1, &cn); @endcode

.. _capi-seams_hbonds:

seams_hbonds
------------


.. code-block:: c

   seams_status seams_hbonds(seams_system *sys, double cutoff, int oxygen_type, int hydrogen_type, double dist_cutoff, double angle_cutoff, int *n_bonds)

Hydrogen-bond count on one frame.

``sys``
    Frame handle.

``cutoff``
    Positive finite donor-acceptor cutoff, Angstrom.

``oxygen_type``
    Heavy-atom species. Zero keeps every atom that is not hydrogen_type.

``hydrogen_type``
    Positive hydrogen species.

``dist_cutoff``
    Acceptor-H distance, Angstrom.

``angle_cutoff``
    O-O-H angle, degrees.

``n_bonds``
    Receives the number of hydrogen bonds.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

A heavy atom donates the first two hydrogens that share its molID, and none when fewer than two do. An atom whose molID is 0 or its own id names no molecule, as after reading a file without them. Where no hydrogen of the frame names one, a hydrogen belongs to the nearest atom within 1.6 Angstrom, which donates it when it is of oxygen_type. A charge site is no such atom, see seams_directed_hbonds(). @par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns sys; the call borrows it. n_bonds is caller storage that the call fills. The library keeps no pointer to any argument. @par Thread safety Exclusive use of sys. @par Example @code int n_bonds = 0; seams_hbonds(sys, 3.5, 1, 2, 2.4, 30.0, &n_bonds); @endcode

.. _capi-seams_hbond_edges:

seams_hbond_edges
-----------------


.. code-block:: c

   seams_status seams_hbond_edges(seams_system *sys, double cutoff, int oxygen_type, int hydrogen_type, double dist_cutoff, double angle_cutoff, int fields, seams_hbond_edge *edges, size_t cap, size_t *n_out)

Hydrogen-bond edges for one frame.

``sys``
    Frame handle.

``cutoff``
    Donor-acceptor cutoff, Angstrom.

``oxygen_type``
    Heavy-atom species filter as in seams_hbonds().

``hydrogen_type``
    Hydrogen species (positive).

``dist_cutoff``
    Acceptor-H distance, Angstrom.

``angle_cutoff``
    O-O-H angle, degrees.

``fields``
    Bitmask: SEAMS_HBOND_EDGE_WITH_H and/or SEAMS_HBOND_EDGE_WITH_GEOMETRY.

``edges``
    Caller buffer with caller-set size on each element, or NULL to query.

``cap``
    Capacity of @p edges. Ignored when @p edges is NULL.

``n_out``
    Receives the edge count.

Returns: ::SEAMS_OK, or the same error classes as seams_hbonds(), plus ::SEAMS_ERR_ARG when fields is unknown or size is invalid, and ::SEAMS_ERR_RANGE when cap is smaller than \*n_out.

The pair list is stable and deterministic: donor, then acceptor, then hydrogen index. donor and acceptor are frame indices over the stored atoms. The hydrogens belong to the heavy atoms as in seams_hbonds(). When edges is non-NULL, every element must start with size set by the caller to sizeof(seams_hbond_edge); the library validates size and writes only up to that prefix per element.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns sys, edges, and n_out. The call borrows sys and writes caller buffers only. @par Thread safety Exclusive use of sys.

.. _capi-seams_directed_hbonds:

seams_directed_hbonds
---------------------


.. code-block:: c

   seams_status seams_directed_hbonds( seams_system *sys, double pair_cutoff, double dist_cutoff, double angle_cutoff, const int *donor_types, size_t n_donor_types, const int *acceptor_types, size_t n_acceptor_types, int hydrogen_type, int exclude_same_mol, seams_directed_hbond *edges, size_t cap, size_t *n_out)

Directed hydrogen-bond edges for selected donor and acceptor types.

``sys``
    Frame handle.

``pair_cutoff``
    Positive finite donor-acceptor cutoff, Angstrom.

``dist_cutoff``
    Positive finite acceptor-hydrogen cutoff, Angstrom.

``angle_cutoff``
    Positive finite acceptor-first angle, degrees.

``donor_types``
    Species that may donate. NULL only when the count is 0.

``n_donor_types``
    Length of donor_types. Zero writes no edges.

``acceptor_types``
    Species that may accept. NULL only when the count is 0.

``n_acceptor_types``
    Length of acceptor_types. Zero writes no edges.

``hydrogen_type``
    Positive hydrogen species, distinct from both type sets.

``exclude_same_mol``
    1 drops a shared molID, 0 keeps it.

``edges``
    Caller buffer, or NULL to query the count.

``cap``
    Capacity of edges. Ignored when edges is NULL.

``n_out``
    Receives the edge count.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

Each edge is one accepting hydrogen. Rows are sorted by donor, then hydrogen, then acceptor, as frame indices. The angle is acceptor-first. The donor-acceptor vector is the minimum image of acceptor minus donor. The acceptor-hydrogen vector is the minimum image of acceptor minus the hydrogen. A linear donor-hydrogen-acceptor geometry has angle 0 degrees. The acceptor-hydrogen distance is kept only when it is strictly below dist_cutoff. The angle is kept when it is less than or equal to angle_cutoff. The pair list keeps a donor and acceptor only when their minimum image is strictly below pair_cutoff, on an orthorhombic or triclinic cell. For a triclinic cell, every face separation must be at least twice pair_cutoff; a thinner cell can miss valid pairs. Each hydrogen is assigned to the nearest heavy atom that shares its molID, then kept only when that atom's type is in donor_types. The lower index wins a distance tie. Where no hydrogen of the frame names a molecule, see seams_hbonds(), the nearest atom within 1.6 Angstrom takes that place. A charge site takes no hydrogen, such as the massless site of a four-site water: an atom whose type is not in donor_types and that is less than half as far from the donor as from the hydrogen, or less than a quarter as far from the hydrogen as the donor is. Sites count while the donor is within dist_cutoff of the hydrogen. exclude_same_mol of 1 drops a pair that shares a molID, and keeps every pair of a frame without molecules. An empty donor set or acceptor set writes zero edges, and so does a frame without a cell. Atoms whose type equals hydrogen_type are hydrogens and are never donors or acceptors. Water-water and water-framework counts are two calls with different type sets. When edges is non-NULL, every element must start with size set to sizeof(seams_directed_hbond). @par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns sys, the type arrays, edges, and n_out. The call borrows them and writes caller buffers only. @par Thread safety Exclusive use of sys. @par Example @code const int donors[] = {8}; const int acceptors[] = {10}; size_t n_out = 0; seams_directed_hbonds(sys, 3.5, 2.42, 30.0, donors, 1, acceptors, 1, 2, 1, NULL, 0, &n_out); @endcode

.. _capi-seams_quenched_analysis:

seams_quenched_analysis
-----------------------


.. code-block:: c

   seams_status seams_quenched_analysis( seams_system *sys, seams_quench_callback callback, void *user_data, double cutoff, int type, int graph, int max_depth, int oxygen_type, int hydrogen_type, double dist_cutoff, double angle_cutoff, int *raw_labels, size_t raw_labels_len, int *quenched_labels, size_t quenched_labels_len, int counts_raw[9], int counts_quenched[9], int *rings_raw, int *rings_quenched, size_t ring_counts_len, int *hbond_raw, int *hbond_quenched, int *hbond_edge_delta, int *ring_count_delta, int *class_change_count)

Run CHILL+, ring census, and H-bonds on raw and quenched frames.

``sys``
    Frame handle.

``callback``
    Quench callback that writes output coordinates.

``user_data``
    Opaque callback payload.

``cutoff``
    Positive finite neighbour cutoff, Angstrom.

``type``
    Species filter for neighbour, CHILL+, and rings.

``graph``
    ::SEAMS_GRAPH_CUTOFF or ::SEAMS_GRAPH_MUTUAL.

``max_depth``
    Primitive-ring depth, from 3 through 12.

``oxygen_type``
    Heavy-atom species filter for H-bonds.

``hydrogen_type``
    Hydrogen species filter for H-bonds.

``dist_cutoff``
    Acceptor-H distance, Angstrom.

``angle_cutoff``
    O-O-H angle, degrees.

``raw_labels``
    Raw-frame CHILL+ labels, length at least atom count.

``raw_labels_len``
    Length of @p raw_labels.

``quenched_labels``
    Quenched-frame CHILL+ labels, length at least atom count.

``quenched_labels_len``
    Length of @p quenched_labels.

``counts_raw``
    Raw-frame CHILL+ population counts.

``counts_quenched``
    Quenched-frame CHILL+ population counts.

``rings_raw``
    Raw-frame primitive-ring histogram.

``rings_quenched``
    Quenched-frame primitive-ring histogram.

``ring_counts_len``
    Length of @p rings_raw and @p rings_quenched.

``hbond_raw``
    Receives raw-frame H-bond edge count.

``hbond_quenched``
    Receives quenched-frame H-bond edge count.

``hbond_edge_delta``
    Receives symmetric-difference edge count between raw and quenched H-bond edge sets.

``ring_count_delta``
    Receives sum over ring sizes of absolute raw-minus- quenched count differences.

``class_change_count``
    Receives the atom count whose CHILL+ class changed.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_BOX, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

The callback receives one frame and returns quenched coordinates. This call then runs CHILL+, primitive rings, and hydrogen-bond analysis on both raw and quenched frames and emits their per-frame differences. @par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns every output buffer, callback state, and sys. The call borrows callback pointers and writes caller buffers only. @par Thread safety Exclusive use of sys.

.. _capi-seams_density_axis:

seams_density_axis
------------------


.. code-block:: c

   seams_status seams_density_axis(seams_system *sys, int type, int bins, int axis, double *z, double *rho, size_t cap, size_t *n_out)

Number density along one cell axis.

``sys``
    Frame handle.

``type``
    Species filter. Zero keeps every atom.

``bins``
    Bin count. Zero selects about one bin per 0.1 Angstrom.

``axis``
    0, 1, or 2.

``z``
    Bin centers, or NULL to query.

``rho``
    Density per bin, or NULL to query.

``cap``
    Capacity of each non-NULL column.

``n_out``
    Receives the bin count.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

z is Angstrom. rho is number density, atoms per cubic Angstrom. z is the coordinate itself, also in a tilted cell. The bins along x or y then reach over the bounds of the cell, and rho falls off towards both ends, where only a part of a bin is inside the cell. The periodic profile across the faces is that of seams_density_fractional().

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns the columns. @par Thread safety Exclusive use of sys. @par Example @code double z[50], rho[50]; size_t bins = 0; seams_density_axis(sys, 0, 50, 2, z, rho, 50, &bins); @endcode

.. _capi-seams_fingerprint:

seams_fingerprint
-----------------


.. code-block:: c

   seams_status seams_fingerprint(seams_system *sys, double cutoff, int type, int k, int graph, int hops, int color_types, seams_topo **out)

Topological fingerprint of the bonded graph.

``sys``
    Frame handle.

``cutoff``
    Positive finite cutoff, Angstrom.

``type``
    Species filter.

``k``
    Neighbour count for the mutual graph. Zero selects 4.

``graph``
    ::SEAMS_GRAPH_CUTOFF or ::SEAMS_GRAPH_MUTUAL.

``hops``
    Neighbourhood depth. Zero selects 2.

``color_types``
    Non-zero colors vertices by LAMMPS type.

``out``
    Receives a ::seams_topo. On failure \*out is NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller frees \*out with seams_fingerprint_destroy(). @par Thread safety Exclusive use of sys. @par Example @code seams_topo \*fp = NULL; seams_fingerprint(sys, 3.5, 0, 4, SEAMS_GRAPH_CUTOFF, 2, 0, &fp); seams_fingerprint_destroy(fp); @endcode

.. _capi-seams_fingerprint_destroy:

seams_fingerprint_destroy
-------------------------


.. code-block:: c

   void seams_fingerprint_destroy(seams_topo *fp)

Free a fingerprint.

``fp``
    Handle from seams_fingerprint(), or NULL. NULL is ignored.

@par Ownership Releases the handle and its key strings. @par Thread safety The caller must not use fp after this returns. @par Example @code seams_fingerprint_destroy(fp); @endcode

.. _capi-seams_fingerprint_key:

seams_fingerprint_key
---------------------


.. code-block:: c

   seams_status seams_fingerprint_key(const seams_topo *fp, char *buf, size_t cap, size_t *n_out)

Frame key text.

``fp``
    Fingerprint handle.

``buf``
    Caller buffer of cap bytes, or NULL to query.

``cap``
    Capacity of buf, including the terminating NUL.

``n_out``
    Receives the key length without the terminating NUL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_RANGE when buf is short.

@par Ownership The caller owns buf. The copy is NUL-terminated. @par Thread safety Read-only: may run alongside other const calls on fp, and not alongside a non-const call on fp. @par Example @code size_t len = 0; seams_fingerprint_key(fp, NULL, 0, &len); char \*key = malloc(len + 1); seams_fingerprint_key(fp, key, len + 1, &len); free(key); @endcode

.. _capi-seams_fingerprint_atom:

seams_fingerprint_atom
----------------------


.. code-block:: c

   seams_status seams_fingerprint_atom(const seams_topo *fp, int index, char *buf, size_t cap, size_t *n_out)

Local key of one atom. Same buffer rule as seams_fingerprint_key().

``fp``
    Fingerprint handle.

``index``
    Atom index in the frame.

``buf``
    Caller buffer of cap bytes, or NULL to query.

``cap``
    Capacity of buf, including the terminating NUL.

``n_out``
    Receives the key length without the terminating NUL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_RANGE for a bad index or a short buffer.

@par Ownership The caller owns buf. @par Thread safety Read-only: may run alongside other const calls on fp, and not alongside a non-const call on fp. @par Example @code char key[256]; size_t len = 0; seams_fingerprint_atom(fp, 0, key, sizeof key, &len); @endcode

.. _capi-seams_fingerprint_rings:

seams_fingerprint_rings
-----------------------


.. code-block:: c

   seams_status seams_fingerprint_rings(const seams_topo *fp, int *counts, size_t counts_len)

Primitive-ring census stored on the fingerprint.

``fp``
    Fingerprint handle.

``counts``
    Caller buffer. counts[k] receives the number of rings of size k. Sizes past the buffer are dropped.

``counts_len``
    Length of counts. Must be positive.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_RANGE when counts_len is 0.

@par Ownership The caller owns counts. @par Thread safety Read-only: may run alongside other const calls on fp, and not alongside a non-const call on fp. @par Example @code int census[13]; seams_fingerprint_rings(fp, census, 13); @endcode

.. _capi-seams_contact_pairs:

seams_contact_pairs
-------------------


.. code-block:: c

   seams_status seams_contact_pairs(seams_system *sys, const char *site_spec, size_t *n_pairs, int *n_cation, int *n_anion)

Mutual nearest unlike contacts of a site table.

``sys``
    Frame handle.

``site_spec``
    Text such as "1=cationHead,2=anion". Must be non-NULL.

``n_pairs``
    Receives the contact count, or NULL.

``n_cation``
    Receives the cation molecule count, or NULL.

``n_anion``
    Receives the anion molecule count, or NULL. At least one of the three outputs must be non-NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

Cation and anion counts are molecules in the ion cloud.

A lattice coefficient at or above 2^52, or a cell edge past the Euclidean range of binary64, returns SEAMS_ERR_RANGE. The fractional wrap is not substituted.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns sys; the call borrows it. site_spec is read during the call only. n_pairs, n_cation and n_anion are caller storage that the call fills. The library keeps no pointer to any argument. @par Thread safety Exclusive use of sys. @par Example @code size_t pairs = 0; seams_contact_pairs(sys, "1=cationHead,2=anion", &pairs, NULL, NULL); @endcode

.. _capi-seams_domains:

seams_domains
-------------


.. code-block:: c

   seams_status seams_domains(seams_system *sys, double cutoff, const char *site_spec, int subset, int *n_subset, int *largest, double *percolation)

Largest domain of a polar or apolar site subset.

``sys``
    Frame handle.

``cutoff``
    Positive finite cluster cutoff, Angstrom.

``site_spec``
    Site table text. Must be non-NULL.

``subset``
    0 is apolar, 1 is polar.

``n_subset``
    Receives the number of sites in the subset, or NULL.

``largest``
    Receives the size of the largest domain, or NULL.

``percolation``
    Receives the largest domain size over the subset size, or NULL. At least one output must be non-NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

Both ends of a contact must lie in the chosen subset. Two sites connect when their nearest images are strictly closer than the cutoff. An isolated site counts as a domain of size one. An empty subset has zero size and zero percolation.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns sys; the call borrows it. site_spec is read during the call only. n_subset, largest and percolation are caller storage that the call fills. The library keeps no pointer to any argument. @par Thread safety Exclusive use of sys. @par Example @code int largest = 0; seams_domains(sys, 5.0, "1=cationHead,2=anion,3=tail", 0, NULL, &largest, NULL); @endcode

.. _capi-seams_site_table:

seams_site_table
----------------


.. code-block:: c

   seams_status seams_site_table(seams_system *sys, const char *spec, int *kinds, size_t len)

Per-atom site kind from a site-table spec.

``sys``
    Frame handle.

``spec``
    Site table text such as "1=cationHead,2=anion". Must be non-NULL.

``kinds``
    One ::seams_site_kind per atom.

``len``
    Length of kinds. Must be at least the frame count.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns kinds. @par Thread safety Exclusive use of sys. @par Example @code seams_site_table(sys, "1=cationHead,2=anion", kinds, n); @endcode

.. _capi-seams_mols:

seams_mols
----------


.. code-block:: c

   seams_status seams_mols(const seams_system *sys, int *mols, size_t len)

Copy the stored molecule ids out.

``sys``
    Frame handle.

``mols``
    Caller buffer for n ints, in stored order.

``len``
    Length of mols. Must be at least n.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE when no frame is stored; ::SEAMS_ERR_RANGE for a short buffer.

@par Ownership The caller owns mols. @par Thread safety Read-only: may run alongside other const calls on sys. @par Example @code int mols[8] = {0}; seams_mols(sys, mols, 8); @endcode

.. _capi-seams_set_mols:

seams_set_mols
--------------


.. code-block:: c

   seams_status seams_set_mols(seams_system *sys, const int *mols, size_t len)

Replace the stored molecule ids on a loaded frame.

``sys``
    Frame handle.

``mols``
    Caller buffer of n molecule ids.

``len``
    Length of mols. Must equal the stored atom count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE when no frame is stored; ::SEAMS_ERR_RANGE when len differs from the atom count.

@par Handle access Non-const: updates stored molecule ids and clears the handle error slot. @par Ownership The library copies mols and keeps no pointer to caller memory. @par Thread safety Exclusive use of sys. @par Example @code const int mols[8] = {1, 1, 2, 2, 3, 3, 4, 4}; seams_set_mols(sys, mols, 8); @endcode

.. _capi-seams_molecule_centres:

seams_molecule_centres
----------------------


.. code-block:: c

   seams_status seams_molecule_centres(const seams_system *sys, const int *mols, size_t mols_len, const double *masses, size_t masses_len, int *mol_ids_out, double *centres_out, size_t cap, size_t *n_mols)

Intact periodic centres of mass or geometry for molecules in a frame.

``sys``
    Frame handle.

``mols``
    Optional molecule id per atom, or NULL to use stored molecule ids.

``mols_len``
    Length of mols when mols is non-NULL; must equal n, or 0 when NULL.

``masses``
    Optional positive weight per atom, or NULL for equal weights.

``masses_len``
    Length of masses when masses is non-NULL; must equal n, or 0 when NULL.

``mol_ids_out``
    Receives one molecule id per molecule, or NULL.

``centres_out``
    Receives 3 \* n_mols coordinates in Angstrom, or NULL.

``cap``
    Molecule capacity of non-NULL output buffers.

``n_mols``
    Receives the molecule count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_BOX; ::SEAMS_ERR_NOMEM.

Atoms sharing a molecule id are assembled onto the first atom of that molecule through the minimum image of the stored orthorhombic or triclinic cell before averaging. Pass NULL for both mol_ids_out and centres_out to query the molecule count in n_mols.

@par Ownership The caller owns all buffers. @par Thread safety Read-only on sys. @par Example @code size_t nm = 0; seams_molecule_centres(sys, NULL, 0, NULL, 0, NULL, NULL, 0, &nm); @endcode

.. _capi-seams_traj_unwrap_positions:

seams_traj_unwrap_positions
---------------------------


.. code-block:: c

   seams_status seams_traj_unwrap_positions(const double *xyz, size_t nframes, size_t natoms, const double *boxes, size_t nboxes, double *unwrapped, size_t unwrapped_len)

Unwrap periodic coordinates across consecutive frames.

``xyz``
    Wrapped coordinates, nframes \* 3 \* natoms doubles in Angstrom.

``nframes``
    Number of frames, at least 1.

``natoms``
    Number of atoms per frame, at least 1.

``boxes``
    Cell array of 9 \* nboxes doubles.

``nboxes``
    Cell count, either 1 or nframes.

``unwrapped``
    Output buffer of unwrapped_len doubles.

``unwrapped_len``
    Capacity in doubles, at least nframes \* 3 \* natoms.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_BOX; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

Each step adds the minimum-image displacement under an orthorhombic or triclinic nine-number cell (ox, oy, oz, lx, ly, lz, xy, xz, yz). Pass nboxes equal to 1 for a constant cell or nframes for a deforming cell.

@par Ownership The caller owns xyz, boxes, and unwrapped. @par Thread safety Pure aside from the thread-local error string. @par Example @code const double box[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0}; const double wrapped[6] = {9.5, 1.0, 1.0, 0.5, 1.0, 1.0}; double unwrapped[6] = {0}; seams_traj_unwrap_positions(wrapped, 2, 1, box, 1, unwrapped, 6); @endcode

.. _capi-seams_traj_unwrap_centres:

seams_traj_unwrap_centres
-------------------------


.. code-block:: c

   seams_status seams_traj_unwrap_centres( const double *xyz, size_t nframes, size_t natoms, const double *boxes, size_t nboxes, const int *mols, size_t mols_len, const double *masses, size_t masses_len, int *mol_ids_out, size_t mol_ids_cap, double *centres_out, size_t centres_len, size_t *n_mols)

Assemble per-molecule centres and unwrap them across frames.

``xyz``
    Wrapped atom coordinates, nframes \* 3 \* natoms doubles.

``nframes``
    Number of frames, at least 1.

``natoms``
    Number of atoms per frame, at least 1.

``boxes``
    Cell array of 9 \* nboxes doubles.

``nboxes``
    Cell count, either 1 or nframes.

``mols``
    Molecule id per atom, length mols_len.

``mols_len``
    Must equal natoms.

``masses``
    Optional positive mass per atom, or NULL for equal weights.

``masses_len``
    Must equal natoms when masses is non-NULL, or 0 when NULL.

``mol_ids_out``
    Receives unique molecule ids, or NULL.

``mol_ids_cap``
    Capacity of mol_ids_out in ints when non-NULL.

``centres_out``
    Receives nframes \* 3 \* n_mols unwrapped coordinates, or NULL.

``centres_len``
    Capacity of centres_out in doubles when non-NULL.

``n_mols``
    Receives the molecule count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_BOX; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

Pass NULL for both mol_ids_out and centres_out to query n_mols first.

@par Ownership The caller owns all buffers. @par Thread safety Pure aside from the thread-local error string. @par Example @code const double box[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0}; const double xyz[12] = {9.8, 0, 0, 0.2, 0, 0, 0.4, 0, 0, 0.8, 0, 0}; const int mols[2] = {1, 1}; size_t nm = 0; double out[6] = {0}; seams_traj_unwrap_centres(xyz, 2, 2, box, 1, mols, 2, NULL, 0, NULL, 0, out, 6, &nm); @endcode

.. _capi-seams_water_vectors:

seams_water_vectors
-------------------


.. code-block:: c

   seams_status seams_water_vectors(const seams_system *sys, int oxygen_type, int hydrogen_type, int *mol_ids, double *oh_mid, double *bisector, double *hh, double *hh_unit, size_t cap, size_t *n_waters)

Water orientation vectors: O to H-midpoint and H-to-H under PBC.

``sys``
    Frame handle.

``oxygen_type``
    Species integer of water oxygen.

``hydrogen_type``
    Species integer of water hydrogen, distinct from oxygen_type.

``mol_ids``
    Receives molecule ids, length cap, or NULL.

``oh_mid``
    Receives O-to-H-midpoint vectors in Angstrom, 3 \* cap doubles, or NULL.

``bisector``
    Receives unit bisector vectors, 3 \* cap doubles, or NULL.

``hh``
    Receives H1-to-H2 vectors in Angstrom, 3 \* cap doubles, or NULL.

``hh_unit``
    Receives unit H1-to-H2 vectors, 3 \* cap doubles, or NULL.

``cap``
    Molecule capacity of every non-NULL output array.

``n_waters``
    Receives the water count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_BOX; ::SEAMS_ERR_NOMEM.

Each water pairs one oxygen_type atom with two hydrogen_type atoms via shared molecule ids when available, or via minimum-image covalent distance otherwise. Pass NULL for all five output arrays to query n_waters.

@par Ownership The caller owns all output arrays. @par Thread safety Read-only on sys. @par Example @code size_t nw = 0; seams_water_vectors(sys, 1, 2, NULL, NULL, NULL, NULL, NULL, 0, &nw); @endcode

.. _capi-seams_molecule_dipoles:

seams_molecule_dipoles
----------------------


.. code-block:: c

   seams_status seams_molecule_dipoles( const seams_system *sys, const int *mols, size_t mols_len, const double *charges, size_t charges_len, int *mol_ids_out, double *dipoles, double *unit_vectors, size_t cap, size_t *n_mols)

Generic per-molecule dipole or geometric orientation vectors.

``sys``
    Frame handle.

``mols``
    Optional molecule id per atom, or NULL to use stored molecule ids.

``mols_len``
    Length of mols when non-NULL, or 0 when NULL.

``charges``
    Optional partial charge per atom, or NULL for geometric mode.

``charges_len``
    Length of charges when non-NULL, or 0 when NULL.

``mol_ids_out``
    Receives molecule ids, length cap, or NULL.

``dipoles``
    Receives 3 \* cap raw dipole vectors, or NULL.

``unit_vectors``
    Receives 3 \* cap normalized orientation vectors, or NULL.

``cap``
    Molecule capacity of non-NULL output arrays.

``n_mols``
    Receives the molecule count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_BOX; ::SEAMS_ERR_NOMEM.

With charges, computes sum_a q_a (r_a - r_centre) in elementary-charge Angstrom on each PBC-assembled molecule. Without charges, computes the mean minimum-image vector from each molecule's first atom to its remaining atoms.

@par Ownership The caller owns all buffers. @par Thread safety Read-only on sys. @par Example @code size_t nm = 0; seams_molecule_dipoles(sys, NULL, 0, NULL, 0, NULL, NULL, NULL, 0, &nm); @endcode

.. _capi-seams_orientation_order:

seams_orientation_order
-----------------------


.. code-block:: c

   seams_status seams_orientation_order(const double *vectors, size_t n_vectors, const double axis[3], double *cos_theta, double *p2, size_t cap, double *mean_p1, double *mean_p2)

Project molecular vectors onto an axis for P1 and P2 order parameters.

``vectors``
    Input 3-vectors, 3 \* n_vectors doubles (or NULL when n_vectors is 0).

``n_vectors``
    Number of 3-vectors.

``axis``
    Non-zero reference axis of 3 finite doubles.

``cos_theta``
    Optional output buffer of cap doubles for cos(theta), or NULL.

``p2``
    Optional output buffer of cap doubles for P2(cos(theta)), or NULL.

``cap``
    Capacity of non-NULL per-vector buffers; must be at least n_vectors.

``mean_p1``
    Receives ensemble mean of cos(theta), or NULL.

``mean_p2``
    Receives ensemble mean of P2(cos(theta)), or NULL.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

Computes cos_theta = u . e and P2 = 0.5 \* (3 cos_theta^2 - 1) for each non-zero vector, where e is the normalized axis. Zero-length vectors receive NaN in per-molecule outputs and are omitted from mean_p1 and mean_p2.

@par Ownership The caller owns all arrays. @par Thread safety Pure aside from the thread-local error string. @par Example @code const double vecs[6] = {0, 0, 1, 0, 0, 2}; const double axis[3] = {0, 0, 1}; double p1 = 0, p2 = 0; seams_orientation_order(vecs, 2, axis, NULL, NULL, 0, &p1, &p2); @endcode

.. _capi-seams_msd_create:

seams_msd_create
----------------


.. code-block:: c

   seams_status seams_msd_create(size_t natoms, size_t max_lag, size_t origin_stride, double dt, const double axis[3], seams_msd **out)

Create a streaming multi-origin MSD accumulator with axial/lateral split.

``natoms``
    Particle or molecule count per frame, at least 1. Above PTRDIFF_MAX / (3 \* sizeof(double)) the coordinates cannot be allocated, which is ::SEAMS_ERR_RANGE.

``max_lag``
    Maximum lag in frames, or 0 to retain all lags. Above PTRDIFF_MAX / sizeof(double) - 1 the lag bins cannot be allocated, which is ::SEAMS_ERR_RANGE.

``origin_stride``
    Frame stride between time origins, at least 1.

``dt``
    Positive finite frame spacing in physical time units.

``axis``
    Non-zero 3-vector defining the axial direction.

``out``
    Receives the new handle; set to NULL on failure.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

@par Ownership The caller frees \*out with seams_msd_destroy(). @par Thread safety Pure aside from handle registration and the thread-local error string. @par Example @code const double axis[3] = {0, 0, 1}; seams_msd \*msd = NULL; seams_msd_create(4, 16, 1, 0.1, axis, &msd); seams_msd_destroy(msd); @endcode

.. _capi-seams_msd_destroy:

seams_msd_destroy
-----------------


.. code-block:: c

   void seams_msd_destroy(seams_msd *msd)

Free an MSD accumulator.

``msd``
    Handle from seams_msd_create(), or NULL.

@par Ownership Releases the handle and its ring buffer. @par Thread safety Exclusive use of msd. @par Example @code seams_msd_destroy(NULL); @endcode

.. _capi-seams_msd_push:

seams_msd_push
--------------


.. code-block:: c

   seams_status seams_msd_push(seams_msd *msd, const double *xyz, size_t natoms, const double *box9, size_t box_len)

Push one frame into a streaming MSD accumulator.

``msd``
    MSD handle.

``xyz``
    Coordinates of 3 \* natoms doubles in Angstrom.

``natoms``
    Particle count; must match the count passed to seams_msd_create().

``box9``
    Optional 9-number periodic cell, or NULL for unwrapped input.

``box_len``
    Must be 9 when box9 is non-NULL, or 0 when box9 is NULL.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_BOX; ::SEAMS_ERR_ARG; ::SEAMS_ERR_STATE; ::SEAMS_ERR_NOMEM.

Pass box9 as NULL (with box_len 0) when xyz is already unwrapped, or pass a nine-number cell (with box_len 9) to unwrap incrementally across frames.

@par Ownership The library copies coordinates into active origin slots as needed. @par Thread safety Exclusive use of msd. @par Example @code const double axis[3] = {0, 0, 1}; const double f0[3] = {0, 0, 0}; seams_msd \*msd = NULL; seams_msd_create(1, 8, 1, 1.0, axis, &msd); seams_msd_push(msd, f0, 1, NULL, 0); seams_msd_destroy(msd); @endcode

.. _capi-seams_msd_curve:

seams_msd_curve
---------------


.. code-block:: c

   seams_status seams_msd_curve(const seams_msd *msd, double *lag_time, double *total, double *axial, double *lateral, size_t *n_origins, size_t cap, size_t *n_lags)

Read accumulated lag times and total, axial, and lateral MSD curves.

``msd``
    MSD handle.

``lag_time``
    Receives lag times k \* dt, or NULL.

``total``
    Receives 3D total MSD, or NULL.

``axial``
    Receives 1D axial MSD along axis, or NULL.

``lateral``
    Receives 2D lateral MSD perpendicular to axis, or NULL.

``n_origins``
    Receives time-origin counts per lag, or NULL.

``cap``
    Capacity of non-NULL output arrays.

``n_lags``
    Receives the available lag count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_NOMEM.

Any of lag_time, total, axial, lateral, and n_origins may be NULL to skip that column; pass all five as NULL to query n_lags.

@par Ownership The caller owns all output buffers. @par Thread safety Read-only on msd. @par Example @code const double axis[3] = {0, 0, 1}; const double f0[3] = {0, 0, 0}, f1[3] = {0, 0, 1}; seams_msd \*msd = NULL; size_t nlags = 0; seams_msd_create(1, 4, 1, 1.0, axis, &msd); seams_msd_push(msd, f0, 1, NULL, 0); seams_msd_push(msd, f1, 1, NULL, 0); seams_msd_curve(msd, NULL, NULL, NULL, NULL, NULL, 0, &nlags); seams_msd_destroy(msd); @endcode

.. _capi-seams_msd_fit:

seams_msd_fit
-------------


.. code-block:: c

   seams_status seams_msd_fit(const seams_msd *msd, double t_start, double t_end, double *d_total, double *d_axial, double *d_lateral, double *alpha)

Linear Einstein diffusion fit on an MSD accumulator.

``msd``
    MSD handle with at least 2 lag points.

``t_start``
    Window start time, >= 0.

``t_end``
    Window end time, > t_start (or both 0 for default window).

``d_total``
    Receives 3D diffusion coefficient, or NULL.

``d_axial``
    Receives 1D axial diffusion coefficient, or NULL.

``d_lateral``
    Receives 2D lateral diffusion coefficient, or NULL.

``alpha``
    Receives the log-log anomalous exponent, or NULL. Receives NaN when the window holds fewer than two lags with t > 0 and MSD_total > 1e-20, so the log-log fit was skipped; test it with isnan(). The diffusion coefficients are still the linear fit.

Returns: ::SEAMS_OK when the linear fit succeeded, including a skipped log-log fit (alpha NaN); ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

Fits MSD_total = 6 D_total t + c, MSD_axial = 2 D_axial t + c, and MSD_lateral = 4 D_lateral t + c over [t_start, t_end]. Pass t_start = 0 and t_end = 0 for the default [0.1 t_max, 0.5 t_max] window.

@par Ownership Writes scalar outputs owned by the caller. @par Thread safety Read-only on msd. @par Example @code const double axis[3] = {0, 0, 1}; const double f0[3] = {0, 0, 0}, f1[3] = {0, 0, 1}, f2[3] = {0, 0, 2}; seams_msd \*msd = NULL; double dtot = 0, dax = 0, dlat = 0, alpha = 0; seams_msd_create(1, 4, 1, 1.0, axis, &msd); seams_msd_push(msd, f0, 1, NULL, 0); seams_msd_push(msd, f1, 1, NULL, 0); seams_msd_push(msd, f2, 1, NULL, 0); seams_msd_fit(msd, 0.0, 0.0, &dtot, &dax, &dlat, &alpha); seams_msd_destroy(msd); @endcode

.. _capi-seams_hbond_tcf_create:

seams_hbond_tcf_create
----------------------


.. code-block:: c

   seams_status seams_hbond_tcf_create(size_t max_lag, size_t origin_stride, double dt, int directed, seams_hbond_tcf **out)

Create a streaming H-bond lifetime accumulator from per-frame edges.

``max_lag``
    Maximum lag in frames, or 0 to retain all lags. Above PTRDIFF_MAX / sizeof(double) - 1 the lag bins cannot be allocated, which is ::SEAMS_ERR_RANGE.

``origin_stride``
    Frame stride between time origins, at least 1.

``dt``
    Positive finite frame spacing.

``directed``
    Non-zero treats (donor, acceptor) as directed; zero canonicalizes pairs.

``out``
    Receives the new handle; set to NULL on failure.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

@par Ownership The caller frees \*out with seams_hbond_tcf_destroy(). @par Thread safety Pure aside from handle registration and the thread-local error string. @par Example @code seams_hbond_tcf \*tcf = NULL; seams_hbond_tcf_create(16, 1, 0.1, 1, &tcf); seams_hbond_tcf_destroy(tcf); @endcode

.. _capi-seams_hbond_tcf_destroy:

seams_hbond_tcf_destroy
-----------------------


.. code-block:: c

   void seams_hbond_tcf_destroy(seams_hbond_tcf *tcf)

Free an H-bond lifetime accumulator.

``tcf``
    Handle from seams_hbond_tcf_create(), or NULL.

@par Ownership Releases the handle and its active origin sets. @par Thread safety Exclusive use of tcf. @par Example @code seams_hbond_tcf_destroy(NULL); @endcode

.. _capi-seams_hbond_tcf_push:

seams_hbond_tcf_push
--------------------


.. code-block:: c

   seams_status seams_hbond_tcf_push(seams_hbond_tcf *tcf, const int *donors, const int *acceptors, size_t n_edges)

Push one frame's hydrogen-bond edge set into the lifetime accumulator.

``tcf``
    H-bond TCF handle.

``donors``
    Donor ids of length n_edges (may be NULL when n_edges is 0).

``acceptors``
    Acceptor ids of length n_edges (may be NULL when n_edges is 0).

``n_edges``
    Number of edges in this frame.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_NOMEM.

Duplicate edges within the same frame are deduplicated before updating intermittent C_HB(t) and continuous survival S_HB(t).

@par Ownership The library copies edge ids and keeps no caller pointer. @par Thread safety Exclusive use of tcf. @par Example @code const int don[1] = {1}, acc[1] = {2}; seams_hbond_tcf \*tcf = NULL; seams_hbond_tcf_create(8, 1, 1.0, 1, &tcf); seams_hbond_tcf_push(tcf, don, acc, 1); seams_hbond_tcf_destroy(tcf); @endcode

.. _capi-seams_hbond_tcf_curve:

seams_hbond_tcf_curve
---------------------


.. code-block:: c

   seams_status seams_hbond_tcf_curve(const seams_hbond_tcf *tcf, double *lag_time, double *c_intermittent, double *s_continuous, size_t *n_origins, size_t cap, size_t *n_lags)

Read intermittent C_HB(t) and continuous S_HB(t) lifetime curves.

``tcf``
    H-bond TCF handle.

``lag_time``
    Receives lag times k \* dt, or NULL.

``c_intermittent``
    Receives intermittent autocorrelation C_HB, or NULL.

``s_continuous``
    Receives unbroken survival probability S_HB, or NULL.

``n_origins``
    Receives origin counts per lag, or NULL.

``cap``
    Capacity of non-NULL output arrays.

``n_lags``
    Receives the available lag count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_NOMEM.

@par Ownership The caller owns all output buffers. @par Thread safety Read-only on tcf. @par Example @code const int don[1] = {1}, acc[1] = {2}; seams_hbond_tcf \*tcf = NULL; size_t nlags = 0; seams_hbond_tcf_create(4, 1, 1.0, 1, &tcf); seams_hbond_tcf_push(tcf, don, acc, 1); seams_hbond_tcf_push(tcf, don, acc, 1); seams_hbond_tcf_curve(tcf, NULL, NULL, NULL, NULL, 0, &nlags); seams_hbond_tcf_destroy(tcf); @endcode

.. _capi-seams_hbond_tcf_fit:

seams_hbond_tcf_fit
-------------------


.. code-block:: c

   seams_status seams_hbond_tcf_fit(const seams_hbond_tcf *tcf, double t_start, double t_end, double *tau_c_int, double *tau_c_exp, double *tau_s_int, double *tau_s_exp)

Integrated and single-exponential lifetimes for C_HB and S_HB.

``tcf``
    H-bond TCF handle with at least 2 lag points.

``t_start``
    Fit window start time, >= 0.

``t_end``
    Fit window end time, > t_start (or both 0 for full range).

``tau_c_int``
    Receives trapezoidal integral of C_HB, or NULL.

``tau_c_exp``
    Receives exponential decay time of C_HB, or NULL.

``tau_s_int``
    Receives trapezoidal integral of S_HB, or NULL.

``tau_s_exp``
    Receives exponential decay time of S_HB, or NULL.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

Pass t_start = 0 and t_end = 0 to fit across the full positive decay range.

@par Ownership Writes scalar outputs owned by the caller. @par Thread safety Read-only on tcf. @par Example @code const int don[2] = {1, 2}, acc[2] = {3, 4}; seams_hbond_tcf \*tcf = NULL; double tc = 0, ts = 0; seams_hbond_tcf_create(4, 1, 1.0, 1, &tcf); seams_hbond_tcf_push(tcf, don, acc, 2); seams_hbond_tcf_push(tcf, don, acc, 1); seams_hbond_tcf_fit(tcf, 0.0, 0.0, &tc, NULL, &ts, NULL); seams_hbond_tcf_destroy(tcf); @endcode

.. _capi-seams_reorient_create:

seams_reorient_create
---------------------


.. code-block:: c

   seams_status seams_reorient_create(size_t n_vectors, size_t max_lag, size_t origin_stride, double dt, seams_reorient **out)

Create a streaming orientational correlation accumulator for C1 and C2.

``n_vectors``
    Number of molecular vectors per frame, at least 1. Above PTRDIFF_MAX / (3 \* sizeof(double)) the vectors cannot be allocated, which is ::SEAMS_ERR_RANGE.

``max_lag``
    Maximum lag in frames, or 0 to retain all lags. Above PTRDIFF_MAX / sizeof(double) - 1 the lag bins cannot be allocated, which is ::SEAMS_ERR_RANGE.

``origin_stride``
    Frame stride between time origins, at least 1.

``dt``
    Positive finite frame spacing.

``out``
    Receives the new handle; set to NULL on failure.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

@par Ownership The caller frees \*out with seams_reorient_destroy(). @par Thread safety Pure aside from handle registration and the thread-local error string. @par Example @code seams_reorient \*rot = NULL; seams_reorient_create(4, 16, 1, 0.1, &rot); seams_reorient_destroy(rot); @endcode

.. _capi-seams_reorient_destroy:

seams_reorient_destroy
----------------------


.. code-block:: c

   void seams_reorient_destroy(seams_reorient *reorient)

Free a reorientation accumulator.

``reorient``
    Handle from seams_reorient_create(), or NULL.

@par Ownership Releases the handle and its ring buffer. @par Thread safety Exclusive use of reorient. @par Example @code seams_reorient_destroy(NULL); @endcode

.. _capi-seams_reorient_push:

seams_reorient_push
-------------------


.. code-block:: c

   seams_status seams_reorient_push(seams_reorient *reorient, const double *vectors, size_t n_vectors)

Push one frame of molecular 3-vectors into a reorientation accumulator.

``reorient``
    Reorientation handle.

``vectors``
    Array of 3 \* n_vectors finite doubles.

``n_vectors``
    Vector count; must match seams_reorient_create().

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

Non-zero vectors are normalized per molecule; zero-norm vectors are skipped in correlation pairs.

@par Ownership The library copies normalized vectors into active origin slots. @par Thread safety Exclusive use of reorient. @par Example @code const double v0[3] = {0, 0, 1}; seams_reorient \*rot = NULL; seams_reorient_create(1, 4, 1, 1.0, &rot); seams_reorient_push(rot, v0, 1); seams_reorient_destroy(rot); @endcode

.. _capi-seams_reorient_curve:

seams_reorient_curve
--------------------


.. code-block:: c

   seams_status seams_reorient_curve(const seams_reorient *reorient, double *lag_time, double *c1, double *c2, size_t *n_origins, size_t cap, size_t *n_lags)

Read accumulated C1(t) = <P1(u(0).u(t))> and C2(t) = <P2(u(0).u(t))>.

``reorient``
    Reorientation handle.

``lag_time``
    Receives lag times k \* dt, or NULL.

``c1``
    Receives first Legendre correlation C1, or NULL.

``c2``
    Receives second Legendre correlation C2, or NULL.

``n_origins``
    Receives origin counts per lag, or NULL.

``cap``
    Capacity of non-NULL output arrays.

``n_lags``
    Receives the available lag count.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_NOMEM.

@par Ownership The caller owns all output buffers. @par Thread safety Read-only on reorient. @par Example @code const double v0[3] = {0, 0, 1}, v1[3] = {0, 1, 0}; seams_reorient \*rot = NULL; size_t nlags = 0; seams_reorient_create(1, 4, 1, 1.0, &rot); seams_reorient_push(rot, v0, 1); seams_reorient_push(rot, v1, 1); seams_reorient_curve(rot, NULL, NULL, NULL, NULL, 0, &nlags); seams_reorient_destroy(rot); @endcode

.. _capi-seams_reorient_fit:

seams_reorient_fit
------------------


.. code-block:: c

   seams_status seams_reorient_fit(const seams_reorient *reorient, double t_start, double t_end, double *tau1_int, double *tau1_exp, double *tau2_int, double *tau2_exp)

Integrated and single-exponential reorientation times tau_1 and tau_2.

``reorient``
    Reorientation handle with at least 2 lag points.

``t_start``
    Fit window start time, >= 0.

``t_end``
    Fit window end time, > t_start (or both 0 for full range).

``tau1_int``
    Receives trapezoidal integral of C1, or NULL.

``tau1_exp``
    Receives exponential decay time of C1, or NULL.

``tau2_int``
    Receives trapezoidal integral of C2, or NULL.

``tau2_exp``
    Receives exponential decay time of C2, or NULL.

Returns: ::SEAMS_OK; ::SEAMS_ERR_NULL; ::SEAMS_ERR_STATE; ::SEAMS_ERR_RANGE; ::SEAMS_ERR_ARG; ::SEAMS_ERR_NOMEM.

@par Ownership Writes scalar outputs owned by the caller. @par Thread safety Read-only on reorient. @par Example @code const double v0[3] = {0, 0, 1}, v1[3] = {0.6, 0, 0.8}; seams_reorient \*rot = NULL; double t1 = 0, t2 = 0; seams_reorient_create(1, 4, 1, 1.0, &rot); seams_reorient_push(rot, v0, 1); seams_reorient_push(rot, v1, 1); seams_reorient_fit(rot, 0.0, 0.0, &t1, NULL, &t2, NULL); seams_reorient_destroy(rot); @endcode

.. _capi-seams_density_fractional:

seams_density_fractional
------------------------


.. code-block:: c

   seams_status seams_density_fractional(seams_system *sys, int type, int bins, int axis, const double *direction, size_t direction_len, double origin, const double *masses, size_t masses_len, double *coordinate, double *number_density, double *mass_density, double *bin_volume, size_t cap, size_t *n_out)

Number and mass density along a cell axis or a Cartesian direction.

``sys``
    Frame handle.

``type``
    Species filter. Zero keeps every atom.

``bins``
    Positive bin count.

``axis``
    0, 1, or 2. Ignored when direction is not NULL.

``direction``
    Three Cartesian components, or NULL for a cell axis.

``direction_len``
    3 when direction is not NULL. Ignored otherwise.

``origin``
    Fractional origin. Any finite value is wrapped into [0, 1).

``masses``
    One mass per stored atom, or NULL for mass 1.

``masses_len``
    Length of masses. Must equal the atom count when masses is not NULL.

``coordinate``
    Bin centres, or NULL to skip.

``number_density``
    Number density, or NULL to skip.

``mass_density``
    Mass density in the caller's mass units per cubic Angstrom, or NULL to skip. An amu mass gives amu per cubic Angstrom; times 1.66054 that is grams per cubic centimetre.

``bin_volume``
    Bin volume in cubic Angstrom, or NULL to skip.

``cap``
    Capacity of each non-NULL column.

``n_out``
    Receives the bin count.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_BOX, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

coordinate is the bin centre in the shifted fractional coordinate, on [0, 1). Bin 0 starts at origin. origin is wrapped into [0, 1). A non-NULL direction is three Cartesian components and replaces axis. Pass NULL output columns to query the bin count.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns every buffer. The library copies nothing and keeps no pointer after the call returns. @par Thread safety Exclusive use of sys. @par Example @code size_t n = 0; seams_density_fractional(sys, 0, 4, 2, NULL, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL, 0, &n); @endcode

.. _capi-seams_pore_frame:

seams_pore_frame
----------------


.. code-block:: c

   seams_status seams_pore_frame(seams_system *sys, int framework_type, int axis, const double *direction, size_t direction_len, const double *centre_frac, size_t centre_len, double *axis_out, double *centre_out, double *centre_frac_out, int *axis_index)

Pore axis and centre, supplied or taken from the framework.

``sys``
    Frame handle.

``framework_type``
    Species used to place an automatic centre. Zero keeps every atom.

``axis``
    0, 1, 2, or -1 for the longest edge when direction is NULL. Any other negative value is rejected.

``direction``
    Three Cartesian components parallel to a cell edge, or NULL.

``direction_len``
    3 when direction is not NULL. Ignored otherwise.

``centre_frac``
    Three fractional coordinates, or NULL to detect the centre.

``centre_len``
    3 when centre_frac is not NULL. Ignored otherwise.

``axis_out``
    Receives the unit Cartesian axis. Three doubles.

``centre_out``
    Receives the Cartesian centre. Three doubles.

``centre_frac_out``
    Receives the fractional centre. Three doubles.

``axis_index``
    Receives 0, 1, or 2.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_BOX, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

axis 0, 1, or 2 selects that cell edge. axis -1 with direction NULL selects the longest cell edge. Any other negative axis is rejected. A non-NULL direction must be parallel to a cell edge. centre_frac NULL places the centre at the periodic centroid of the framework atoms in the perpendicular plane. framework_type 0 uses every atom for that centroid.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns the three output arrays. Each holds three doubles. The library keeps no pointer. @par Thread safety Exclusive use of sys. @par Example @code double axis[3], centre[3], frac[3]; int index = -1; seams_pore_frame(sys, 0, -1, NULL, 0, NULL, 0, axis, centre, frac, &index); @endcode

.. _capi-seams_pore_profiles:

seams_pore_profiles
-------------------


.. code-block:: c

   seams_status seams_pore_profiles( seams_system *sys, int type, int radial_bins, int azimuthal_bins, int axial_bins, double r_max, int axis, const double *direction, size_t direction_len, const double *centre_frac, size_t centre_len, int framework_type, double origin, const double *masses, size_t masses_len, double *radius, double *radial_number, double *radial_mass, double *radial_volume, size_t radial_cap, size_t *n_radial, double *theta, double *azimuthal_number, double *azimuthal_mass, double *azimuthal_volume, size_t azimuthal_cap, size_t *n_azimuthal, double *axial, double *axial_number, double *axial_mass, double *axial_volume, size_t axial_cap, size_t *n_axial)

Radial, azimuthal, and axial densities about a pore axis.

``sys``
    Frame handle.

``type``
    Species filter. Zero keeps every atom.

``radial_bins``
    Positive radial bin count.

``azimuthal_bins``
    Positive azimuthal bin count.

``axial_bins``
    Positive axial bin count.

``r_max``
    Outer radius in Angstrom. Zero covers the face.

``axis``
    0, 1, 2, or -1 when direction is NULL. Any other negative value is rejected.

``direction``
    Three Cartesian components parallel to a cell edge, or NULL.

``direction_len``
    3 when direction is not NULL. Ignored otherwise.

``centre_frac``
    Three fractional coordinates, or NULL to detect the centre.

``centre_len``
    3 when centre_frac is not NULL. Ignored otherwise.

``framework_type``
    Species for an automatic centre. Zero keeps every atom.

``origin``
    Fractional axial origin, wrapped into [0, 1).

``masses``
    One mass per stored atom, or NULL for mass 1.

``masses_len``
    Length of masses. Must equal the atom count when masses is not NULL.

``radius``
    Radial bin centres, or NULL to skip.

``radial_number``
    Radial number density, or NULL to skip.

``radial_mass``
    Radial mass density in the caller's mass units per cubic Angstrom, or NULL to skip. An amu mass gives amu per cubic Angstrom; times 1.66054 that is grams per cubic centimetre.

``radial_volume``
    Radial shell volume, or NULL to skip.

``radial_cap``
    Capacity of each non-NULL radial column.

``n_radial``
    Receives the radial bin count.

``theta``
    Azimuthal bin centres in radians, or NULL to skip.

``azimuthal_number``
    Azimuthal number density, or NULL to skip.

``azimuthal_mass``
    Azimuthal mass density in the caller's mass units per cubic Angstrom, or NULL to skip. An amu mass gives amu per cubic Angstrom; times 1.66054 that is grams per cubic centimetre.

``azimuthal_volume``
    Azimuthal sector volume, or NULL to skip.

``azimuthal_cap``
    Capacity of each non-NULL azimuthal column.

``n_azimuthal``
    Receives the azimuthal bin count.

``axial``
    Axial bin centres, or NULL to skip.

``axial_number``
    Axial number density, or NULL to skip.

``axial_mass``
    Axial mass density in the caller's mass units per cubic Angstrom, or NULL to skip. An amu mass gives amu per cubic Angstrom; times 1.66054 that is grams per cubic centimetre.

``axial_volume``
    Axial slab volume, or NULL to skip.

``axial_cap``
    Capacity of each non-NULL axial column.

``n_axial``
    Receives the axial bin count.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_BOX, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

The axis is a cell edge, as in seams_pore_frame(). r_max 0 covers the perpendicular face. Radial bins run from 0 to r_max. The radial coordinate is the distance to the nearest periodic image of the pore axis. Within the inscribed radius of the centred face that image is the face origin. Beyond the inscribed radius a corner point can be closer to a neighbouring image, and the coordinate follows that image. The radial shell is the annulus inside the Voronoi cell of the perpendicular lattice. A circle-edge crossing that lands on a vertex stays on that edge. Azimuthal bins cover [-pi, pi) in the centred face, and each sector is clipped to that face. Azimuth zero points along the perpendicular projection of cell edge (axis + 1) mod 3, with the component parallel to the pore axis removed. The angle increases towards the pore axis crossed with that direction. The axial coordinate is the fractional cell coordinate, shifted by origin. A shell volume is that area times the edge length. Mass density is the caller's mass unit per cubic Angstrom. An amu mass gives amu per cubic Angstrom, and times 1.66054 that is grams per cubic centimetre. Pass NULL columns to query the three bin counts.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns every column. The library keeps no pointer. @par Thread safety Exclusive use of sys. @par Example @code size_t nr = 0, nt = 0, ns = 0; seams_pore_profiles(sys, 0, 4, 4, 4, 0.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL, 0, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL, NULL, NULL, 0, &ns); @endcode

.. _capi-seams_host_guest:

seams_host_guest
----------------


.. code-block:: c

   seams_status seams_host_guest(seams_system *sys, int guest_type, int framework_type, double cutoff, int *guest_index, int *nearest_index, int *nearest_type, double *nearest_distance, size_t guest_cap, size_t *n_guest, int *framework_types, size_t type_cap, size_t *n_types, int *contact_counts, size_t contact_cap)

Nearest framework site and contact counts for each guest.

``sys``
    Frame handle.

``guest_type``
    Positive guest species.

``framework_type``
    Framework species. Zero keeps every other type. A value equal to guest_type is rejected.

``cutoff``
    Contact distance in Angstrom. Zero counts only a site at the same point. Negative is rejected.

``guest_index``
    Guest indices, or NULL to skip.

``nearest_index``
    Nearest framework index, or -1. NULL skips the column.

``nearest_type``
    Type of that site, or NULL to skip.

``nearest_distance``
    Distance in Angstrom, or NULL to skip.

``guest_cap``
    Capacity of each non-NULL guest column.

``n_guest``
    Receives the guest count.

``framework_types``
    Sorted framework types, or NULL to skip.

``type_cap``
    Capacity of framework_types when that pointer is not NULL.

``n_types``
    Receives the framework type count.

``contact_counts``
    Row-major counts, or NULL to skip.

``contact_cap``
    Capacity of contact_counts. Must hold n_guest \* n_types when contact_counts is not NULL.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_BOX, ::SEAMS_ERR_ARG, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

A lattice coefficient at or above 2^52, or a cell edge past the Euclidean range of binary64, returns SEAMS_ERR_RANGE. The fractional wrap is not substituted.

guest_type must be positive. framework_type 0 keeps every atom of another type. framework_type equal to guest_type is an error. nearest_distance is negative when a guest has no framework atom. A contact is a framework atom at or inside cutoff under the triclinic minimum image. contact_counts is row-major, one row per guest and one column per framework type, types sorted. Pass NULL columns to query the guest and type counts.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns every column. The library keeps no pointer. @par Thread safety Exclusive use of sys. @par Example @code size_t ng = 0, nt = 0; seams_host_guest(sys, 1, 0, 3.5, NULL, NULL, NULL, NULL, 0, &ng, NULL, 0, &nt, NULL, 0); @endcode

.. _capi-seams_soap_spectrum:

seams_soap_spectrum
-------------------


.. code-block:: c

   seams_status seams_soap_spectrum(seams_system *sys, int n_max, int l_max, double cutoff, double sigma, double *values, size_t values_cap, double *jacobian, size_t jacobian_cap, size_t *dim_out)

Evaluate Smooth Overlap of Atomic Positions (SOAP) power spectra (and optional analytic Cartesian Jacobians when built with rgdesc).

``sys``
    Frame handle.

``n_max``
    Maximum radial basis order. Must be at least 1.

``l_max``
    Maximum spherical harmonic degree. Must be non-negative.

``cutoff``
    Neighbour cutoff distance in Angstrom. Must be positive.

``sigma``
    Gaussian smearing width in Angstrom. Must be positive.

``values``
    Output buffer receiving \`natoms \* (\*dim_out)\` doubles in row-major atom order, or NULL to query \`\*dim_out\` only.

``values_cap``
    Capacity of \`values\` in doubles when \`values\` is non-NULL.

``jacobian``
    Optional output buffer receiving \`natoms \* (\*dim_out) \* 3 \* natoms\` Cartesian derivatives when built with \`SEAMS_HAS_RGDESC\`, or NULL to skip. Entry \`v \* 3 \* natoms + 3 \* i + a\` is the derivative of \`values[v]\` with respect to coordinate \`a\` of atom \`i\`, per Angstrom.

``jacobian_cap``
    Capacity of \`jacobian\` in doubles when \`jacobian\` is non-NULL.

``dim_out``
    Receives the per-atom SOAP spectrum length.

Returns: ::SEAMS_OK, or ::SEAMS_ERR_NULL, ::SEAMS_ERR_STATE, ::SEAMS_ERR_ARG, ::SEAMS_ERR_BOX, ::SEAMS_ERR_RANGE, ::SEAMS_ERR_NOMEM, ::SEAMS_ERR_INTERNAL.

Each atom has K \* (K + 1) / 2 \* (l_max + 1) entries in order (k, k', l), with k <= k' and l varying fastest. The backend sets the number K of radial channels and the values, so spectra of the two do not compare.

When built with \`SEAMS_HAS_RGDESC\`, the \`rgdesc\` library evaluates the spectra and their exact derivatives. Every periodic image within the cutoff counts, and a cell without a volume has no images. Each atom type of the frame has n_max channels of its own, in ascending order of the types, so K is n_max times the number of types. The radial functions are orthonormal Gaussian-type orbitals, the density holds the centre itself, and a cosine takes the weight of a neighbour to zero over the last 0.5 Angstrom of the cutoff. An entry has the factor 1 / sqrt(2 l + 1), and sqrt(2) in addition when k < k'.

Without \`SEAMS_HAS_RGDESC\`, one set of K = n_max channels includes every atom type. Its radial Gaussians have centres (k + 0.5) \* cutoff / n_max and weights exp(-((r-centre)/sigma)^2). This built-in backend requires a NULL Jacobian and a periodic cell, and returns ::SEAMS_ERR_BOX without one. Its route is SEAMS_SOAP_COMPONENT unless the environment names the other, and seams_soap_spectrum_route() takes the route as an argument.

Pass \`values == NULL\` to query \`dim_out\` (\`\*dim_out\` is the per-atom SOAP dimension) without computing descriptors.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns \`values\`, \`jacobian\`, and \`dim_out\`. The library keeps no pointer. @par Thread safety Exclusive use of sys. @par Example @code size_t dim = 0; seams_soap_spectrum(sys, 4, 4, 3.5, 0.5, NULL, 0, NULL, 0, &dim); @endcode

.. _capi-seams_soap_spectrum_route:

seams_soap_spectrum_route
-------------------------


.. code-block:: c

   seams_status seams_soap_spectrum_route(seams_system *sys, int n_max, int l_max, double cutoff, double sigma, int route, double *values, size_t values_cap, double *jacobian, size_t jacobian_cap, size_t *dim_out)

Evaluate the SOAP power spectra of seams_soap_spectrum() on a named route.

``sys``
    Frame handle.

``n_max``
    Maximum radial basis order. Must be at least 1.

``l_max``
    Maximum spherical harmonic degree. Must be non-negative.

``cutoff``
    Neighbour cutoff distance in Angstrom. Must be positive.

``sigma``
    Gaussian smearing width in Angstrom. Must be positive.

``route``
    A ::seams_soap_route value.

``values``
    Output buffer as for seams_soap_spectrum(), or NULL to query \`\*dim_out\` only.

``values_cap``
    Capacity of \`values\` in doubles when \`values\` is non-NULL.

``jacobian``
    Derivatives as for seams_soap_spectrum(), or NULL to skip.

``jacobian_cap``
    Capacity of \`jacobian\` in doubles when \`jacobian\` is non-NULL.

``dim_out``
    Receives the per-atom SOAP spectrum length.

Returns: ::SEAMS_OK, or the codes of seams_soap_spectrum(). A route outside the enumeration is ::SEAMS_ERR_ARG.

The routes belong to the built-in backend. They agree to rounding, and COMPONENT is the faster one. ANGLE returns the bits of a sum over the library's spherical harmonics of the two angles of each bond. A build with \`SEAMS_HAS_RGDESC\` has its own route: it accepts only SEAMS_SOAP_PROCESS and refuses the other two with ::SEAMS_ERR_ARG.

@par Handle access Non-const only because the call clears the handle's error slot on entry, so seams_handle_error() reports this call. It reads the frame and keeps no scratch on the handle. @par Ownership The caller owns \`values\`, \`jacobian\`, and \`dim_out\`. The library keeps no pointer. @par Thread safety Exclusive use of sys. @par Example @code size_t dim = 0; seams_soap_spectrum_route(sys, 4, 4, 3.5, 0.5, SEAMS_SOAP_ANGLE, NULL, 0, NULL, 0, &dim); @endcode

