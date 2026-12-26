<!-- https://docs.dseams.info/api/struct_smooth_Workspace_CageIndex.md -->

# struct smooth::Workspace::CageIndex {#struct-smooth-workspace-cageindex}

## Overview {#overview}

## Detailed Documentation {#detailed-documentation}

### Fields {#fields}

Zero/nonzero pattern of the bond weights the prisms were built from. A ring with a zero bond is left out. The list is built again when that pattern changes, not when a nonzero weight changes.

Zero/nonzero pattern of the bond weights the chains were built from. A bond that is 0 has a zero derivative at dMax, so a chain through that bond is left out until the pattern changes and the chains are built again.

Chains whose equator or a peripheral is this ring.

Rings through each atom, built with the chains.

Basal tests of the current bond weights. Reused until the weights change.
