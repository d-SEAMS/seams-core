<!-- https://docs.dseams.info/api/struct_smooth_BasalDirs.md -->

# struct smooth::BasalDirs {#struct-smooth-basaldirs}

## Overview {#overview}

One-way and either-way soft HC basal tests of a hexagon pair. [More…](#details-structsmooth-1-1-basal-dirs)

## Detailed Documentation {#detailed-documentation}

One-way and either-way soft HC basal tests of a hexagon pair.

fwd and rev are basalSoft of each orientation. either is 1 - (1 - fwd) * (1 - rev). The 36 derivatives are with respect to the pair’s bond weights, in HexPair::bond order.
