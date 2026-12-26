<!-- https://docs.dseams.info/api/class_nneigh_CutoffSkin.md -->

# class nneigh::CutoffSkin {#class-nneigh-cutoffskin}

## Overview {#overview}

In-situ cutoff list. [More…](#details-classnneigh-1-1-cutoff-skin)

## Detailed Documentation {#detailed-documentation}

In-situ cutoff list.

Candidates are built at `cutoff + skin` and reused while no pair from outside that shell can have come within `cutoff`. In a fixed cell every atom may move by less than `skin/2`. A change of the cell carries the atoms with it, and its strain takes a share of the skin. Other atoms in `subset` or another `half` also rebuild. The filtered list matches a fresh build at `cutoff`. A negative skin counts as none.

### Methods {#methods}

False when the cutoff is not positive, and when orthoFullCsr cannot build the list out to `cutoff + skin`.

That list can have too many pairs when the one out to `cutoff` has not. The list is empty after that and after an exception.
