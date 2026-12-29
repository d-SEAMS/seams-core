`match::matchPrismBlock` returns false for two rings that cannot be aligned with
its reference block, for example because the reference ring holds a coordinate
that is not a number. For rings of three nodes or an even number of nodes it
reported a match.
