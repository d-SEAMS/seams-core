<!-- https://docs.dseams.info/reference/release-2.19.md -->

# 2.19.1 release notes {#release-notes}

These notes describe the user-visible changes in this release.

## 2.19.1 {#id1}

### Added {#added}

- Run `uv run scripts/interface_order_nucleus.py --check` to measure the
  nucleus and compare the CSV and Org section without rewriting either file.

### Changed {#changed}

- Bootstrap intervals use SEAMS_SUM for the observed mean and each
  resampled mean. The two type 7 percentiles use partial selection
  and preserve the seeded draw order.
- CHILL and CHILL+ avoid OpenMP worker placement and parallel label
  counts when a frame has fewer than 16,384 atoms or its caller is
  inside a parallel region.
- CHILL and CHILL+ check the coordinate range of an orthorhombic frame
  once. Short bonds avoid periodic wrapping. Tilted cells and large
  coordinates retain the pairwise minimum-image calculation.
- Dense orthorhombic frames use a finer initial mesh for four-nearest-neighbour
  searches. The search still expands to the exact fourth neighbour.
- The Willard-Chandler scan screens groups of twelve probes in
  orthorhombic cells. It retains the input atom order and the exact
  Gaussian cutoff at each probe. Tilted cells and large translations
  use the full minimum-image search.
- Water bond networks share the periodic cell and angular threshold across
  all pairs in a frame. The Boolean donor check uses the scaled half angle
  at close cutoffs and exceptional vector lengths.
- The interface census fits a tetrahedron with one orthogonal decomposition
  for all 24 neighbour assignments. The centroid uses `SEAMS_SUM`, and the
  covariance and squared residual use `SEAMS_PRODUCT`. The RMSD cutoff is 0.1.
- Tetrahedral order uses the selected product and sum, and normalizes
  only the retained neighbours. The local structure index sorts the
  interior radii and keeps the nearest exterior partner for its last
  gap. Builds with rgsafemath compute the population variance of the
  gaps with Welford’s algorithm.
- The four-neighbour and radial-gap calculations for array frames share
  the engine’s angular products, reductions and variance. A bounded
  nearest-neighbour search keeps memory linear in the frame size.
- The nucleus report evaluates Gaussian weights eight samples at a time
  with Dot2 and uses reproducible sums for profile means, scaled norms for
  distances and Welford’s population variance for the surface spread.
- Prism radius and height estimates sort the measurements once, compute both
  quartiles in place and use the selected summation mode for the retained data.
- Shell matching and continuous shape measurements share a read-only
  set of ideal coordinates for the three ice shells, three cages and
  two rings.
- SOAP power spectra reuse the symmetry of the radial pairs. Compensated,
  reproducible and Ozaki products compute the real contribution directly
  without evaluating the two unused norms.
- The built-in SOAP calculation applies SEAMS_SUM to the real and imaginary
  coefficients over neighbours. The default follows input order. Other
  sums reuse the radial factors and spherical harmonics for each neighbour.
- Requests for several ring sizes on the same frame share one traversal of
  the stored rings. The total and each size use independent compensated sums
  in ring order. Changes to bond weights or topology invalidate the totals.
- The Willard-Chandler interface uses SEAMS_SUM for the crystal
  centre, local densities and radial profiles. SEAMS_PRODUCT selects
  the product for the mean square fluctuation of the surface. The
  density scan shares the periodic cell and Gaussian normalization
  across probes.

### Fixed {#fixed}

- Hydrogen bonds use the rgsafemath half-angle formula on the three displacement
  components. Nearly parallel bonds retain their small angles, and a zero-length
  direction cannot qualify as a bond.
- The conda recipe finds the rgsafemath archive in Cargo’s target
  directory when the compiler environment sets `CARGO_BUILD_TARGET`.
- Streaming ring coverage uses the engine’s CPU and operating system checks
  for AVX-512. Intel macOS cross-builds can link without `__cpu_model`.
- Dense six-ring searches count a lower bound on disjoint paths before storing
  the cycles. A root that provably exceeds its storage budget uses the same
  summed ring counts without allocating the intervening cycle lists.
  Stored topologies allocate the vertex and edge tables once from the
  lengths of the distinct rings.
- The interface growth fit centres the time and population offsets in
  their own units. A large time origin no longer changes the fitted
  rate when the frame spacings are representable. SEAMS_SUM selects
  the means and SEAMS_PRODUCT selects the two least-squares products.
- The nucleus report uses the installed Python binding and fits unit
  bond directions with rgsafemath norms. Every ordering of a regular
  tetrahedron gives the same score. The report keeps OVITO’s separate
  diamond classification.
- The nucleus report includes only profiles that reach both levels
  in each mean width. It records the number of contributing directions
  and leaves a width empty in the CSV when no profile qualifies. The
  surface radius uses the separate midpoint crossing.
- Quaternion distances identify both signs of a rotation and preserve small
  angles. The engine uses the acute angle between the quaternion axes in
  rgsafemath. Scaled chord lengths cover angles whose squares underflow.
  Nonzero rescaling of either quaternion leaves the distance unchanged.
- The continuous shape measure sums the squared residuals of the
  scaled overlay directly. Small distortions of a regular ring remain
  visible. SEAMS_SUM selects centroid reductions and SEAMS_PRODUCT
  selects the scale and residual dot products.
- The built-in C SOAP calculation uses the requested Gaussian width and
  includes all atom types in a single channel. It writes each distinct
  radial pair once, including the final diagonal, in increasing order of
  the two radial indices and then harmonic degree.

## 2.19.0 {#id2}

### Added {#id3}

- `SEAMS_PRODUCT=repro` computes real and complex dot products with a single
  rounding per component, including cancelling products outside the binary64
  range. It requires rgsafemath 0.7.0 or newer.

### Changed {#id4}

- The install, CLI and API guides explain backend discovery and how to
  choose product and reduction modes for each process.
- CHILL and CHILL+ apply the selected summation and dot product to the same
  seven real harmonics in row, CSR, fused and distributed calculations.
  Compensated reductions keep the SIMD polynomial evaluation and avoid
  reconstructing neighbour rows from CSR indices. A four-bond shell uses
  one SIMD batch and accumulates its four Dot2 correlations together.
- Packed Dot2 matrix products use the rgsafemath matrix kernel. Products with
  padding or error bounds share a single transpose. Finite means avoid copying
  the input when every value is finite.
- Meson requires rgsafemath by default. Use
  `-Dwith_rgsafemath=disabled` for a standalone control or
  `-Dwith_rgsafemath=auto` for optional discovery.
- Offline source builds, Linux archives, the libseams recipe and the Julia
  binary recipe require rgsafemath. Binary packages include its MIT licence.
- Nix supplies rgsafemath 0.9.0 and LinkCell 0.8.7 with their locked Cargo
  dependencies and enables the arithmetic backend in offline builds.
- The engine wrap pins rgsafemath 0.9.0. Check the resolved version with
  `pkg-config --variable=rgsafemath_version seams` and the selected product
  and reduction modes with `seams --features`.
- Ozaki-I keeps short products on the stack and reuses symmetric slice
  products for squared harmonic norms. The certificate uses the full
  pairwise sum.
- Pairwise Steinhardt sums process adjacent bonds together on short
  shells. Product modes that the OpenMP target cannot evaluate run on the
  host.
- The four-neighbour Q6 correlation reuses each neighbour list and harmonic
  norm. Both passes honour the selected product and summation methods.
- The dense and sparse ring joins share the rgsafemath error-free transforms.
  Stored ring counts and ring participation use ordered compensated sums.
  Value-only queries avoid allocating the gradient buffers.
- Steinhardt order parameters respect the selected sums and products for
  degree twelve and masked rows. Sphericart normalisation visits each bond
  once. Degrees four and six retain their batched harmonic evaluation for
  compensated sums.

### Fixed {#id5}

- The standalone Dot2 calculation accumulates product and sum residuals
  together. Cancellation tests use the same result with either backend.
- The `seams-core` pkg-config file exports the engine’s Eigen alignment and threading settings. A consumer can release a matrix returned by the orientation routines even when the engine targets a wider SIMD instruction set.
- Absolute orientation uses scaled norms for the scale factor and RMSD.
  The centroid follows the selected sum, and covariance products read
  contiguous columns without copying each pair. Polar angles retain small
  transverse displacements near the poles and scale extreme bond vectors.
