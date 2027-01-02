`findDDC` and `cageAffiliation` find every double-diamond cage of an equator that more than 256 triples of rings surround on one parity.
The search tried only the pairs that hold the ring of least rank, so it lost a cage when none of those pairs spans 14 molecules.
It also dropped odd triples whose neighbour is the next even one, so some rings of a cage had no flag.
Both gaps are in the releases from 2.12.0 to 2.20.4.
