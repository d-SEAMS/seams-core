<!-- https://docs.dseams.info/reference/rust-api.md -->

# Rust {#rust}

Item docs from the `dseams` crate, taken from [dseams/src/lib.rs](https://rust.dseams.info/api/src/seams/lib.rs.md). `dseams` is the safe API. `dseams-sys` is the raw FFI, re-exported as `seams::ffi`.

## Native API {#native-api}

Generated from the sources named below. A name on this page is a public call in that language.

### seams::Axis {#seams-axis}

```rust
pub enum Axis
```

### seams::BondOptions {#seams-bondoptions}

```rust
pub struct BondOptions
```

### seams::Brine {#seams-brine}

```rust
pub struct Brine
```

Owned planar ice-front measurement.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let ice = vec!\[1; 8\]; let front = system.brine(&ice, &seams::BrineOptions::default())?; let pockets = front.pockets()?; assert!(pockets.pockets >= 0); # Ok::<(), seams::Error>(()) ```

### seams::Brine::fronts {#seams-brine-fronts}

```rust
pub fn fronts (&self) -> Result<BrineFronts, Error>
```

The two planar crossings. Lengths are angstroms.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let front = system.brine(&\[1; 8\], &seams::BrineOptions::default())?; let crossings = front.fronts()?; assert!(crossings.thickness.is_finite()); # Ok::<(), seams::Error>(()) ```

### seams::Brine::pockets {#seams-brine-pockets}

```rust
pub fn pockets (&self) -> Result<Pockets, Error>
```

Pockets trapped in the ice, and the liquid reservoir.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let front = system.brine(&\[1; 8\], &seams::BrineOptions::default())?; assert!(front.pockets()?.reservoir_waters >= 0); # Ok::<(), seams::Error>(()) ```

### seams::Brine::profile {#seams-brine-profile}

```rust
pub fn profile (&self) -> Result<BrineProfile, Error>
```

Concentration profile along the front axis.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let front = system.brine(&\[1; 8\], &seams::BrineOptions::default())?; let profile = front.profile()?; assert_eq!(profile.coordinate.len(), profile.molality.len()); # Ok::<(), seams::Error>(()) ```

### seams::Brine::rejection {#seams-brine-rejection}

```rust
pub fn rejection (&self) -> Result<Rejection, Error>
```

Molal rejection coefficient. Molality is mol/kg.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let front = system.brine(&\[1; 8\], &seams::BrineOptions::default())?; let rejection = front.rejection()?; assert!(rejection.k.is_finite() || !rejection.defined); # Ok::<(), seams::Error>(()) ```

### seams::BrineFronts {#seams-brinefronts}

```rust
pub struct BrineFronts
```

### seams::BrineOptions {#seams-brineoptions}

```rust
pub struct BrineOptions
```

### seams::BrineProfile {#seams-brineprofile}

```rust
pub struct BrineProfile
```

### seams::CageCounts {#seams-cagecounts}

```rust
pub struct CageCounts
```

### seams::CageLabel {#seams-cagelabel}

```rust
pub enum CageLabel
```

### seams::CageOptions {#seams-cageoptions}

```rust
pub struct CageOptions
```

### seams::Cages {#seams-cages}

```rust
pub struct Cages
```

Owned hexagonal and double-diamond membership.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let cages = system.cages(&seams::CageOptions::default())?; let counts = cages.counts()?; assert_eq!(counts.hexagonal + counts.cubic + counts.water + counts.both, 8); # Ok::<(), seams::Error>(()) ```

### seams::Cages::counts {#seams-cages-counts}

```rust
pub fn counts (&self) -> Result<CageCounts, Error>
```

Disjoint population counts.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let cages = system.cages(&seams::CageOptions::default())?; assert!(cages.counts()?.water >= 0); # Ok::<(), seams::Error>(()) ```

### seams::Cages::labels {#seams-cages-labels}

```rust
pub fn labels (&self, n_atoms: usize) -> Result<Vec<i32>, Error>
```

One cage code per atom.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let cages = system.cages(&seams::CageOptions::default())?; assert_eq!(cages.labels(8)?.len(), 8); # Ok::<(), seams::Error>(()) ```

### seams::ChillOptions {#seams-chilloptions}

```rust
pub struct ChillOptions
```

### seams::ChillRule {#seams-chillrule}

```rust
pub enum ChillRule
```

### seams::Classification {#seams-classification}

```rust
pub struct Classification
```

### seams::Contacts {#seams-contacts}

```rust
pub struct Contacts
```

### seams::DensityOptions {#seams-densityoptions}

```rust
pub struct DensityOptions
```

### seams::DensityProfile {#seams-densityprofile}

```rust
pub struct DensityProfile
```

### seams::DirectedBondOptions {#seams-directedbondoptions}

```rust
pub struct DirectedBondOptions
```

### seams::DirectedHbond {#seams-directedhbond}

```rust
pub struct DirectedHbond
```

### seams::Distribution {#seams-distribution}

```rust
pub struct Distribution
```

### seams::DistributionOptions {#seams-distributionoptions}

```rust
pub struct DistributionOptions
```

### seams::DomainOptions {#seams-domainoptions}

```rust
pub struct DomainOptions
```

### seams::DomainReport {#seams-domainreport}

```rust
pub struct DomainReport
```

### seams::DomainSubset {#seams-domainsubset}

```rust
pub enum DomainSubset
```

### seams::Error {#seams-error}

```rust
pub enum Error
```

### seams::Error::code {#seams-error-code}

```rust
pub fn code (&self) -> i32
```

### seams::Error::message {#seams-error-message}

```rust
pub fn message (&self) -> &str
```

### seams::Error::status {#seams-error-status}

```rust
pub fn status (&self) -> Option<Status>
```

### seams::Fingerprint {#seams-fingerprint}

```rust
pub struct Fingerprint
```

Owned topological fingerprint.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let fp = system.fingerprint(&seams::FingerprintOptions::default())?; assert!(!fp.key()?.is_empty()); assert_eq!(fp.rings()?.len(), 13); # Ok::<(), seams::Error>(()) ```

### seams::Fingerprint::atom {#seams-fingerprint-atom}

```rust
pub fn atom (&self, index: i32) -> Result<String, Error>
```

Local key of one atom.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let fp = system.fingerprint(&seams::FingerprintOptions::default())?; assert!(!fp.atom(0)?.is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::Fingerprint::key {#seams-fingerprint-key}

```rust
pub fn key (&self) -> Result<String, Error>
```

Frame fingerprint text.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let fp = system.fingerprint(&seams::FingerprintOptions::default())?; assert!(fp.key()?.contains(‘-’) || !fp.key()?.is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::Fingerprint::rings {#seams-fingerprint-rings}

```rust
pub fn rings (&self) -> Result<Vec<i32>, Error>
```

Primitive-ring census stored on the fingerprint.  `counts\[k\]` is the number of rings of size k.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let fp = system.fingerprint(&seams::FingerprintOptions::default())?; assert!(fp.rings()?.iter().sum::<i32>() > 0); # Ok::<(), seams::Error>(()) ```

### seams::FingerprintOptions {#seams-fingerprintoptions}

```rust
pub struct FingerprintOptions
```

### seams::Graph {#seams-graph}

```rust
pub enum Graph
```

### seams::HbondLifetimeAccumulator {#seams-hbondlifetimeaccumulator}

```rust
pub struct HbondLifetimeAccumulator
```

Streaming native accumulator for consecutive saved frames.  Keep the heavy atom identities consistent across frames. Empty frames still advance the lag clock. With `directed=false`, either orientation represents the same bond pair. Multiple copies of a pair count once.

### seams::HbondLifetimeAccumulator::curve {#seams-hbondlifetimeaccumulator-curve}

```rust
pub fn curve (&self) -> Result<HbondLifetimeCurve, Error>
```

Copy the current curves; empty starting-bond populations yield NaN.

### seams::HbondLifetimeAccumulator::fit {#seams-hbondlifetimeaccumulator-fit}

```rust
pub fn fit (&self, time_start: f64, time_end: f64) -> Result<HbondLifetimeFit, Error>
```

Fit the exponential decay over the supplied time window.  `(0.0, 0.0)` selects the full positive decay range. Integrals extend from zero lag to the first non-positive point or final lag.

### seams::HbondLifetimeAccumulator::new {#seams-hbondlifetimeaccumulator-new}

```rust
pub fn new ( max_lag: usize, origin_stride: usize, dt: f64, directed: bool, ) -> Result<Self, Error>
```

Create a lifetime accumulator.  `max_lag` is in frames (zero includes every lag). `origin_stride` is the positive spacing between starting frames. `dt` is the positive, uniform time between consecutive saved frames.  ``` let mut life = seams::HbondLifetimeAccumulator::new(2, 1, 0.5, true)?; life.push(&\[(1, 2)\])?; life.push(&\[\])?; life.push(&\[(1, 2)\])?; let curve = life.curve()?; assert_eq!(curve.intermittent, \[1.0, 0.0, 1.0\]); assert_eq!(curve.continuous, \[1.0, 0.0, 0.0\]); # Ok::<(), seams::Erro

### seams::HbondLifetimeAccumulator::push {#seams-hbondlifetimeaccumulator-push}

```rust
pub fn push (&mut self, pairs: &[(i32, i32)]) -> Result<(), Error>
```

Add one frame’s `(donor, acceptor)` pairs, including an empty slice.

### seams::HbondLifetimeCurve {#seams-hbondlifetimecurve}

```rust
pub struct HbondLifetimeCurve
```

### seams::HbondLifetimeFit {#seams-hbondlifetimefit}

```rust
pub struct HbondLifetimeFit
```

### seams::KnnOptions {#seams-knnoptions}

```rust
pub struct KnnOptions
```

### seams::Label {#seams-label}

```rust
pub enum Label
```

### seams::NeighbourOptions {#seams-neighbouroptions}

```rust
pub struct NeighbourOptions
```

### seams::NeighbourPair {#seams-neighbourpair}

```rust
pub struct NeighbourPair
```

### seams::NeighbourPairs {#seams-neighbourpairs}

```rust
pub struct NeighbourPairs
```

Iterator of directed neighbour pairs.  Yields \[`NeighbourPair`\]. Created by \[`Neighbours::pairs`\].

### seams::Neighbours {#seams-neighbours}

```rust
pub struct Neighbours
```

Owned neighbour list.  The handle is freed on drop. It is \[`Send`\] and not \[`Sync`\].  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let list = system.neighbours(&seams::NeighbourOptions::default())?; assert!(list.pairs().all(|pair| pair.atom != pair.neighbour)); assert!(list.degrees()?.iter().all(|degree| *degree == 4)); # Ok::<(), seams::Error>(()) ```

### seams::Neighbours::degrees {#seams-neighbours-degrees}

```rust
pub fn degrees (&self) -> Result<Vec<i32>, Error>
```

Degree of each atom. The self entry is not counted.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let list = system.neighbours(&seams::NeighbourOptions::default())?; assert_eq!(list.degrees()?.len(), 8); # Ok::<(), seams::Error>(()) ```

### seams::Neighbours::nnz {#seams-neighbours-nnz}

```rust
pub fn nnz (&self) -> Result<usize, Error>
```

Number of neighbour pairs, omitting self.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let list = system.knn(&seams::KnnOptions { k: 4, mutual: true, ..Default::default() })?; assert!(list.nnz()? > 0); # Ok::<(), seams::Error>(()) ```

### seams::Neighbours::pairs {#seams-neighbours-pairs}

```rust
pub fn pairs (&self) -> NeighbourPairs<'_>
```

### seams::OrderOptions {#seams-orderoptions}

```rust
pub struct OrderOptions
```

### seams::Pockets {#seams-pockets}

```rust
pub struct Pockets
```

### seams::PrismCensus {#seams-prismcensus}

```rust
pub struct PrismCensus
```

### seams::PrismOptions {#seams-prismoptions}

```rust
pub struct PrismOptions
```

### seams::Q4Q6 {#seams-q4q6}

```rust
pub struct Q4Q6
```

### seams::Q6Bar {#seams-q6bar}

```rust
pub struct Q6Bar
```

### seams::Q6BarOptions {#seams-q6baroptions}

```rust
pub struct Q6BarOptions
```

### seams::Rejection {#seams-rejection}

```rust
pub struct Rejection
```

### seams::RingIter {#seams-ringiter}

```rust
pub struct RingIter
```

Iterator of primitive rings. Each item is a \[`Result`\] of vertex indices.

### seams::RingOptions {#seams-ringoptions}

```rust
pub struct RingOptions
```

### seams::RingSymmetry {#seams-ringsymmetry}

```rust
pub enum RingSymmetry
```

### seams::Rings {#seams-rings}

```rust
pub struct Rings
```

Owned primitive-ring set.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let rings = system.rings(&seams::RingOptions::default())?; assert!(rings.size() > 0); assert!(!rings.vertices(0)?.is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::Rings::fraction {#seams-rings-fraction}

```rust
pub fn fraction (&self, ring_size: i32) -> Result<f64, Error>
```

Fraction of atoms that sit on a ring of one size. Zero counts every ring.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let rings = system.rings(&seams::RingOptions::default())?; assert!(rings.fraction(6)?.is_finite()); # Ok::<(), seams::Error>(()) ```

### seams::Rings::from_csr {#seams-rings-from-csr}

```rust
pub fn from_csr (offsets: &[i32], columns: &[i32], max_size: i32) -> Result<Self, Error>
```

Find primitive rings in an explicit bond graph.  `offsets` contains one compressed sparse row offset per site plus a final offset equal to `columns.len()`. The first offset is zero. `columns` contains zero-based neighbour indices. Either direction records a bond, and self-edges and duplicates are ignored. `max_size` ranges from three to twelve.  ``` let rings = seams::Rings::from_csr(&\[0, 2, 3, 4, 4\], &\[1, 3, 2, 3\], 4)?; assert_eq!(rings.size(), 1); assert_eq!(rings.vertices(0)?, \[0, 1, 2, 3\]);

### seams::Rings::histogram {#seams-rings-histogram}

```rust
pub fn histogram (&self, up_to: i32) -> Result<Vec<i32>, Error>
```

Histogram of ring size. `counts\[k\]` is the number of rings of size k.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let rings = system.rings(&seams::RingOptions::default())?; let hist = rings.histogram(6)?; assert_eq!(hist.len(), 7); # Ok::<(), seams::Error>(()) ```

### seams::Rings::iter {#seams-rings-iter}

```rust
pub fn iter (&self) -> RingIter<'_>
```

### seams::Rings::size {#seams-rings-size}

```rust
pub fn size (&self) -> i32
```

### seams::Rings::vertices {#seams-rings-vertices}

```rust
pub fn vertices (&self, index: i32) -> Result<Vec<i32>, Error>
```

Atom indices of one ring.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let rings = system.rings(&seams::RingOptions::default())?; assert!(!rings.vertices(0)?.is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::RunningCoordination {#seams-runningcoordination}

```rust
pub struct RunningCoordination
```

### seams::SheetOptions {#seams-sheetoptions}

```rust
pub struct SheetOptions
```

### seams::SignatureMatch {#seams-signaturematch}

```rust
pub struct SignatureMatch
```

### seams::SignatureOptions {#seams-signatureoptions}

```rust
pub struct SignatureOptions
```

### seams::SiteKind {#seams-sitekind}

```rust
pub enum SiteKind
```

### seams::Status {#seams-status}

```rust
pub enum Status
```

### seams::Steinhardt {#seams-steinhardt}

```rust
pub struct Steinhardt
```

### seams::SteinhardtOptions {#seams-steinhardtoptions}

```rust
pub struct SteinhardtOptions
```

### seams::System {#seams-system}

```rust
pub struct System
```

One frame: coordinates, a cell, and the analyses that read them.  The handle is freed on drop. It is \[`Send`\] and not \[`Sync`\].  ``` let mut system = seams::System::new()?; assert_eq!(system.count(), 0); let err = system.read(“missing-trajectory.lammpstrj”, 1, -1).expect_err(“no such file”); assert!(!err.message().is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::System::brine {#seams-system-brine}

```rust
pub fn brine (&mut self, ice: &[i32], options: &BrineOptions) -> Result<Brine, Error>
```

Planar ice front from an ice assignment.  `ice\[i\]` is non-zero when atom i is ice. The slice length must equal \[`count`\](Self::count).  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let front = system.brine(&\[1; 8\], &seams::BrineOptions::default())?; let _ = front.profile()?; # Ok::<(), seams::Error>(()) ```

### seams::System::cages {#seams-system-cages}

```rust
pub fn cages (&mut self, options: &CageOptions) -> Result<Cages, Error>
```

Hexagonal and double-diamond cage membership.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let cages = system.cages(&seams::CageOptions::default())?; let _ = cages.counts()?; # Ok::<(), seams::Error>(()) ```

### seams::System::chill {#seams-system-chill}

```rust
pub fn chill (&mut self, options: &ChillOptions) -> Result<Classification, Error>
```

Original CHILL labels and nine population counts.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let ice = system.chill(&seams::ChillOptions::default())?; assert_eq!(ice.labels.len(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::chill_plus {#seams-system-chill-plus}

```rust
pub fn chill_plus (&mut self, options: &ChillOptions) -> Result<Classification, Error>
```

CHILL+ labels and nine population counts.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let ice = system.chill_plus(&seams::ChillOptions { graph: seams::Graph::Mutual, rule: seams::ChillRule::Ovito, ..seams::ChillOptions::default() })?; assert_eq!(ice.counts.iter().sum::<i32>() as usize, ice.labels.len()); # Ok::<(), seams::Error>(()) ```

### seams::System::contact_pairs {#seams-system-contact-pairs}

```rust
pub fn contact_pairs (&mut self, spec: &str) -> Result<Contacts, Error>
```

Mutual nearest unlike contacts. `spec` is site-table text.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let contacts = system.contact_pairs(“1=cationHead”)?; assert_eq!(contacts.pairs, 0); # Ok::<(), seams::Error>(()) ```

### seams::System::coordination {#seams-system-coordination}

```rust
pub fn coordination (&mut self, options: &DistributionOptions) -> Result<f64, Error>
```

Coordination number integrated to rmax.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let cn = system.coordination(&seams::DistributionOptions { rmax: 3.5, bins: 8, ..Default::default() })?; assert!(cn.is_finite()); # Ok::<(), seams::Error>(()) ```

### seams::System::count {#seams-system-count}

```rust
pub fn count (&self) -> i32
```

### seams::System::density {#seams-system-density}

```rust
pub fn density (&mut self, options: &DensityOptions) -> Result<DensityProfile, Error>
```

Number density along one cell axis.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let rho = system.density(&seams::DensityOptions { bins: 2, ..Default::default() })?; assert_eq!(rho.density.len(), 2); # Ok::<(), seams::Error>(()) ```

### seams::System::directed_hbonds {#seams-system-directed-hbonds}

```rust
pub fn directed_hbonds ( &mut self, donor_types: &[i32], acceptor_types: &[i32], options: &DirectedBondOptions, ) -> Result<Vec<DirectedHbond>, Error>
```

Enumerate directed donor–hydrogen–acceptor bonds in the current frame.  Hydrogen assignment uses the molecule IDs from the trajectory. Donor and acceptor type sets may differ, for example to select water donors and framework acceptors. Indices are zero-based positions in the frame; keep the same atom order and selection when tracking pairs over time.

### seams::System::domains {#seams-system-domains}

```rust
pub fn domains (&mut self, options: &DomainOptions) -> Result<DomainReport, Error>
```

Largest polar or apolar domain.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let domain = system.domains(&seams::DomainOptions { spec: “1=waterO”.into(), ..Default::default() })?; assert!(domain.largest >= 0); # Ok::<(), seams::Error>(()) ```

### seams::System::fingerprint {#seams-system-fingerprint}

```rust
pub fn fingerprint (&mut self, options: &FingerprintOptions) -> Result<Fingerprint, Error>
```

Topological fingerprint of the bonded graph.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let fp = system.fingerprint(&seams::FingerprintOptions::default())?; assert!(!fp.key()?.is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::System::hbonds {#seams-system-hbonds}

```rust
pub fn hbonds (&mut self, options: &BondOptions) -> Result<i32, Error>
```

Hydrogen-bond count.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let bonds = system.hbonds(&seams::BondOptions::default())?; assert_eq!(bonds, 0); # Ok::<(), seams::Error>(()) ```

### seams::System::knn {#seams-system-knn}

```rust
pub fn knn (&mut self, options: &KnnOptions) -> Result<Neighbours, Error>
```

k-nearest neighbour list.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let list = system.knn(&seams::KnnOptions { mutual: true, ..Default::default() })?; assert!(list.nnz()? > 0); # Ok::<(), seams::Error>(()) ```

### seams::System::monolayer {#seams-system-monolayer}

```rust
pub fn monolayer (&mut self, options: &SheetOptions) -> Result<Vec<i32>, Error>
```

Primitive-ring histogram of a monolayer.  `counts\[k\]` is the number of rings of size k.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let sheet = system.monolayer(&seams::SheetOptions { sheet_area: 10.0, ..Default::default() })?; assert_eq!(sheet.len(), 7); # Ok::<(), seams::Error>(()) ```

### seams::System::neighbour_degree {#seams-system-neighbour-degree}

```rust
pub fn neighbour_degree (&mut self, cutoff: f64) -> Result<Vec<i32>, Error>
```

Degree of each atom on the cutoff graph.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let degree = system.neighbour_degree(3.5)?; assert!(degree.iter().all(|d| *d == 4)); # Ok::<(), seams::Error>(()) ```

### seams::System::neighbours {#seams-system-neighbours}

```rust
pub fn neighbours (&mut self, options: &NeighbourOptions) -> Result<Neighbours, Error>
```

Cutoff or mutual neighbour list.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let list = system.neighbours(&seams::NeighbourOptions::default())?; assert_eq!(list.degrees()?.iter().sum::<i32>(), list.nnz()? as i32); # Ok::<(), seams::Error>(()) ```

### seams::System::new {#seams-system-new}

```rust
pub fn new () -> Result<Self, Error>
```

Allocate an empty frame.  ``` let system = seams::System::new()?; assert_eq!(system.count(), 0); # Ok::<(), seams::Error>(()) ```

### seams::System::prisms {#seams-system-prisms}

```rust
pub fn prisms (&mut self, options: &PrismOptions) -> Result<PrismCensus, Error>
```

Perfect and imperfect prism counts by ring size.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let prisms = system.prisms(&seams::PrismOptions::default())?; assert_eq!(prisms.perfect.len(), 7); # Ok::<(), seams::Error>(()) ```

### seams::System::q4q6 {#seams-system-q4q6}

```rust
pub fn q4q6 (&mut self, cutoff: f64) -> Result<Q4Q6, Error>
```

Local q4 and q6 on the cutoff shell.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let orders = system.q4q6(3.5)?; let mean = orders.q6.iter().sum::<f64>() / orders.q6.len() as f64; assert!(mean > 0.3); # Ok::<(), seams::Error>(()) ```

### seams::System::q6bar {#seams-system-q6bar}

```rust
pub fn q6bar (&mut self, options: &Q6BarOptions) -> Result<Q6Bar, Error>
```

q6-bar, its mean and median, and the ice count above the cut.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let summary = system.q6bar(&seams::Q6BarOptions::default())?; assert!(summary.n_ice >= 0); # Ok::<(), seams::Error>(()) ```

### seams::System::ql {#seams-system-ql}

```rust
pub fn ql (&mut self, options: &OrderOptions) -> Result<Steinhardt, Error>
```

Local q_l on a named graph.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let q4 = system.ql(&seams::OrderOptions { order: 4, ..Default::default() })?; assert_eq!(q4.local.len(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::rdf {#seams-system-rdf}

```rust
pub fn rdf (&mut self, options: &DistributionOptions) -> Result<Distribution, Error>
```

Partial radial distribution and the cell volume.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let g = system.rdf(&seams::DistributionOptions { rmax: 6.0, bins: 4, ..Default::default() })?; assert_eq!(g.radius.len(), g.g.len()); # Ok::<(), seams::Error>(()) ```

### seams::System::read {#seams-system-read}

```rust
pub fn read (&mut self, path: &str, frame: i32, type_filter: i32) -> Result<(), Error>
```

Read one frame from a trajectory path.  `frame` is 1-based. A negative `type_filter` keeps every atom. The path may be XYZ, CON, a chemfiles format, or a LAMMPS dump.  ``` let mut system = seams::System::new()?; let err = system.read(“no-such-frame.xyz”, 1, -1).unwrap_err(); assert!(!err.message().is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::System::rings {#seams-system-rings}

```rust
pub fn rings (&mut self, options: &RingOptions) -> Result<Rings, Error>
```

Primitive rings up to a maximum size.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let rings = system.rings(&seams::RingOptions::default())?; assert!(rings.fraction(0)?.is_finite()); # Ok::<(), seams::Error>(()) ```

### seams::System::running_cn {#seams-system-running-cn}

```rust
pub fn running_cn ( &mut self, options: &DistributionOptions, ) -> Result<RunningCoordination, Error>
```

Running coordination number along the partial RDF.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let series = system.running_cn(&seams::DistributionOptions { rmax: 6.0, bins: 4, ..Default::default() })?; assert!(!series.coordination.is_empty()); # Ok::<(), seams::Error>(()) ```

### seams::System::set_atoms {#seams-system-set-atoms}

```rust
pub fn set_atoms ( &mut self, xyz: &[f64], box9: &[f64], types: &[i32], ids: &[i32], ) -> Result<(), Error>
```

Store points, a cell, and optional species and ids.  `box9` is `ox, oy, oz, lx, ly, lz, xy, xz, yz`. Empty `types` and `ids` leave those columns unset.  ``` let (xyz, edge) = seams::diamond8(); let box9 = \[0.0, 0.0, 0.0, edge, edge, edge, 0.0, 0.0, 0.0\]; let types = \[1; 8\]; let mut system = seams::System::new()?; system.set_atoms(&xyz, &box9, &types, &\[\])?; assert_eq!(system.count(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::set_frame {#seams-system-set-frame}

```rust
pub fn set_frame (&mut self, xyz: &[f64], box9: &[f64; 9]) -> Result<(), Error>
```

Store points and a general nine-number cell.  ``` let (xyz, edge) = seams::diamond8(); let mut box9 = \[0.0; 9\]; box9\[3\] = edge; box9\[4\] = edge; box9\[5\] = edge; box9\[6\] = 0.3; let mut system = seams::System::new()?; system.set_frame(&xyz, &box9)?; assert_eq!(system.count(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::set_ortho {#seams-system-set-ortho}

```rust
pub fn set_ortho (&mut self, xyz: &[f64], lx: f64, ly: f64, lz: f64) -> Result<(), Error>
```

Store points in an orthorhombic cell whose origin is zero.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; assert_eq!(system.count(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::signature_cages {#seams-system-signature-cages}

```rust
pub fn signature_cages (&mut self, options: &SignatureOptions) -> Result<SignatureMatch, Error>
```

Closed cages of one ring census.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let err = system.signature_cages(&seams::SignatureOptions::default()).unwrap_err(); assert_eq!(err.status(), Some(seams::Status::Argument)); # Ok::<(), seams::Error>(()) ```

### seams::System::site_table {#seams-system-site-table}

```rust
pub fn site_table (&mut self, spec: &str) -> Result<Vec<i32>, Error>
```

Per-atom site kind. `spec` is site-table text such as `1=waterO`.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let kinds = system.site_table(“1=waterO”)?; assert_eq!(kinds.len(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::six_ring_fraction {#seams-system-six-ring-fraction}

```rust
pub fn six_ring_fraction (&mut self, cutoff: f64) -> Result<(i32, f64), Error>
```

Count of six-rings and the fraction of atoms that sit on one.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let (six, fraction) = system.six_ring_fraction(3.5)?; assert!(six >= 0); assert!(fraction.is_finite()); # Ok::<(), seams::Error>(()) ```

### seams::System::steinhardt {#seams-system-steinhardt}

```rust
pub fn steinhardt (&mut self, options: &SteinhardtOptions) -> Result<Steinhardt, Error>
```

Local q_l on the cutoff shell.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let q3 = system.steinhardt(&seams::SteinhardtOptions { order: 3, ..Default::default() })?; assert!(q3.average.is_none()); assert_eq!(q3.local.len(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::symmetry {#seams-system-symmetry}

```rust
pub fn symmetry (&mut self, shell_rmsd: f64) -> Result<Vec<i32>, Error>
```

Per-atom ice-shell label.  A non-positive `shell_rmsd` selects the library ceiling. The label is 0 for ice Ih, 1 for ice Ic, 2 for stacking disorder, or -1 when the shell does not match.  ``` let (xyz, edge) = seams::diamond8(); let mut system = seams::System::new()?; system.set_ortho(&xyz, edge, edge, edge)?; let labels = system.symmetry(0.0)?; assert_eq!(labels.len(), 8); # Ok::<(), seams::Error>(()) ```

### seams::System::voronoi {#seams-system-voronoi}

```rust
pub fn voronoi (&mut self, seed_radius: Option<f64>) -> Result<VoronoiCells, Error>
```

Tessellate the selected sites of a fully periodic frame.  Pass `None` to choose a search radius from the site density or supply an initial radius in angstroms. The result owns its geometry.

### seams::VoronoiCells {#seams-voronoicells}

```rust
pub struct VoronoiCells
```

An owned periodic Voronoi tessellation.  Dropping the source frame does not invalidate the result. Geometry borrowed through \[`Self::view`\] remains valid until the result is dropped.

### seams::VoronoiCells::view {#seams-voronoicells-view}

```rust
pub fn view (&self) -> Result<VoronoiView<'_>, Error>
```

Borrow the cell, face, and vertex arrays without copying.

### seams::VoronoiFace {#seams-voronoiface}

```rust
pub struct VoronoiFace
```

An image-resolved face of a periodic Voronoi cell.

### seams::VoronoiView {#seams-voronoiview}

```rust
pub struct VoronoiView
```

Borrowed geometry of every cell, in frame order.

### seams::VoronoiView::cell_faces {#seams-voronoiview-cell-faces}

```rust
pub fn cell_faces (&self, site: usize) -> Option<std::ops::Range<usize>>
```

Face indices for one zero-based site. Returns `None` outside the frame.

### seams::VoronoiView::face {#seams-voronoiview-face}

```rust
pub fn face (&self, face: usize) -> Option<VoronoiFace<'a>>
```

The geometry of a face returned by \[`Self::cell_faces`\].

### seams::abi {#seams-abi}

```rust
pub fn abi () -> i32
```

### seams::diamond8 {#seams-diamond8}

```rust
pub fn diamond8 () -> (Vec<f64>, f64)
```

### seams::has_chemfiles {#seams-has-chemfiles}

```rust
pub fn has_chemfiles () -> bool
```

### seams::has_readcon {#seams-has-readcon}

```rust
pub fn has_readcon () -> bool
```

### seams::label_name {#seams-label-name}

```rust
pub fn label_name (label: Label) -> String
```

### seams::nframes {#seams-nframes}

```rust
pub fn nframes (path: &str) -> Result<usize, Error>
```

Count frames in a trajectory path.  ``` let err = seams::nframes(”\\0”).expect_err(“a nul cannot be a path”); assert_eq!(err.code(), seams_sys::SEAMS_ERR_ARG); ```

### seams::num_threads {#seams-num-threads}

```rust
pub fn num_threads () -> i32
```

### seams::ring_symmetry_name {#seams-ring-symmetry-name}

```rust
pub fn ring_symmetry_name (symmetry: RingSymmetry) -> String
```

### seams::set_num_threads {#seams-set-num-threads}

```rust
pub fn set_num_threads (n: i32) -> Result<(), Error>
```

Set the OpenMP width for the next call. Zero restores the library default.  The width is process-global. Do not call this while another thread is inside the library.  ``` seams::set_num_threads(1)?; assert_eq!(seams::num_threads(), 1); # Ok::<(), seams::Error>(()) ```

### seams::version {#seams-version}

```rust
pub fn version () -> String
```

## C API {#c-api}

Each native call and the `seams.h` or `seams_lang.h` function it uses. The C column is the stable ABI.

| Native | C |
| --- | --- |
| seams::Axis | no direct C call |
| seams::BondOptions | no direct C call |
| seams::Brine | seams_brine, seams_brine_destroy |
| seams::Brine::fronts | seams_brine_fronts |
| seams::Brine::pockets | seams_brine_pockets |
| seams::Brine::profile | seams_brine_profile |
| seams::Brine::rejection | seams_brine_rejection |
| seams::BrineFronts | no direct C call |
| seams::BrineOptions | no direct C call |
| seams::BrineProfile | no direct C call |
| seams::CageCounts | no direct C call |
| seams::CageLabel | no direct C call |
| seams::CageOptions | no direct C call |
| seams::Cages | seams_cage_set, seams_cages_destroy |
| seams::Cages::counts | seams_cages_counts |
| seams::Cages::labels | seams_cages_labels |
| seams::ChillOptions | no direct C call |
| seams::ChillRule | no direct C call |
| seams::Classification | no direct C call |
| seams::Contacts | no direct C call |
| seams::DensityOptions | no direct C call |
| seams::DensityProfile | no direct C call |
| seams::DirectedBondOptions | no direct C call |
| seams::DirectedHbond | no direct C call |
| seams::Distribution | no direct C call |
| seams::DistributionOptions | no direct C call |
| seams::DomainOptions | no direct C call |
| seams::DomainReport | no direct C call |
| seams::DomainSubset | seams_handle_error |
| seams::Error | no direct C call |
| seams::Error::code | no direct C call |
| seams::Error::message | no direct C call |
| seams::Error::status | no direct C call |
| seams::Fingerprint | seams_fingerprint_destroy, seams_topo |
| seams::Fingerprint::atom | seams_fingerprint_atom |
| seams::Fingerprint::key | seams_fingerprint_key |
| seams::Fingerprint::rings | seams_fingerprint_rings |
| seams::FingerprintOptions | no direct C call |
| seams::Graph | no direct C call |
| seams::HbondLifetimeAccumulator | seams_hbond_tcf, seams_hbond_tcf_destroy |
| seams::HbondLifetimeAccumulator::curve | seams_hbond_tcf_curve |
| seams::HbondLifetimeAccumulator::fit | seams_hbond_tcf_fit |
| seams::HbondLifetimeAccumulator::new | seams_hbond_tcf_create |
| seams::HbondLifetimeAccumulator::push | seams_hbond_tcf_push |
| seams::HbondLifetimeCurve | no direct C call |
| seams::HbondLifetimeFit | no direct C call |
| seams::KnnOptions | no direct C call |
| seams::Label | no direct C call |
| seams::NeighbourOptions | no direct C call |
| seams::NeighbourPair | no direct C call |
| seams::NeighbourPairs | no direct C call |
| seams::Neighbours | seams_neighbours |
| seams::Neighbours::degrees | no direct C call |
| seams::Neighbours::nnz | no direct C call |
| seams::Neighbours::pairs | no direct C call |
| seams::OrderOptions | no direct C call |
| seams::Pockets | no direct C call |
| seams::PrismCensus | no direct C call |
| seams::PrismOptions | no direct C call |
| seams::Q4Q6 | no direct C call |
| seams::Q6Bar | no direct C call |
| seams::Q6BarOptions | no direct C call |
| seams::Rejection | no direct C call |
| seams::RingIter | no direct C call |
| seams::RingOptions | no direct C call |
| seams::RingSymmetry | no direct C call |
| seams::Rings | seams_rings, seams_rings_destroy |
| seams::Rings::fraction | seams_rings_fraction |
| seams::Rings::from_csr | seams_rings_from_csr |
| seams::Rings::histogram | seams_rings_histogram |
| seams::Rings::iter | no direct C call |
| seams::Rings::size | seams_rings_count |
| seams::Rings::vertices | seams_rings_vertices |
| seams::RunningCoordination | no direct C call |
| seams::SheetOptions | no direct C call |
| seams::SignatureMatch | no direct C call |
| seams::SignatureOptions | no direct C call |
| seams::SiteKind | no direct C call |
| seams::Status | no direct C call |
| seams::Steinhardt | no direct C call |
| seams::SteinhardtOptions | no direct C call |
| seams::System | seams_system, seams_system_destroy |
| seams::System::brine | seams_brine_analyse |
| seams::System::cages | seams_cages |
| seams::System::chill | no direct C call |
| seams::System::chill_plus | no direct C call |
| seams::System::contact_pairs | seams_contact_pairs |
| seams::System::coordination | seams_coordination |
| seams::System::count | seams_system_count |
| seams::System::density | seams_density_axis |
| seams::System::directed_hbonds | seams_directed_hbond, seams_directed_hbonds |
| seams::System::domains | seams_domains |
| seams::System::fingerprint | seams_fingerprint |
| seams::System::hbonds | seams_hbonds |
| seams::System::knn | seams_neighbours_knn |
| seams::System::monolayer | seams_monolayer |
| seams::System::neighbour_degree | no direct C call |
| seams::System::neighbours | seams_neighbours_build |
| seams::System::new | seams_system_create |
| seams::System::prisms | seams_prisms |
| seams::System::q4q6 | seams_q4q6 |
| seams::System::q6bar | seams_q6bar |
| seams::System::ql | seams_ql |
| seams::System::rdf | seams_rdf |
| seams::System::read | seams_system_read |
| seams::System::rings | seams_rings_find |
| seams::System::running_cn | seams_running_cn |
| seams::System::set_atoms | seams_system_set_atoms |
| seams::System::set_frame | seams_system_set_frame |
| seams::System::set_ortho | seams_system_set_ortho |
| seams::System::signature_cages | seams_signature_cages |
| seams::System::site_table | seams_site_table |
| seams::System::six_ring_fraction | no direct C call |
| seams::System::steinhardt | seams_steinhardt |
| seams::System::symmetry | seams_system_symmetry |
| seams::System::voronoi | seams_voronoi_find |
| seams::VoronoiCells | seams_voronoi, seams_voronoi_destroy |
| seams::VoronoiCells::view | seams_voronoi_get_view |
| seams::VoronoiFace | no direct C call |
| seams::VoronoiView | no direct C call |
| seams::VoronoiView::cell_faces | no direct C call |
| seams::VoronoiView::face | no direct C call |
| seams::abi | seams_abi |
| seams::diamond8 | no direct C call |
| seams::has_chemfiles | no direct C call |
| seams::has_readcon | no direct C call |
| seams::label_name | seams_label_name |
| seams::nframes | seams_path_nframes |
| seams::num_threads | seams_get_num_threads |
| seams::ring_symmetry_name | seams_ring_symmetry_name |
| seams::set_num_threads | seams_set_num_threads |
| seams::version | seams_version_string |
