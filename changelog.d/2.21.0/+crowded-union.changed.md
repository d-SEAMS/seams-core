When more than 256 triples of rings surround the equator of a double-diamond
cage on one parity, `ring::cageAffiliation` and `ring::findDDC` put triples
with the same atoms into one group, and one pair of triples decides for two
groups. With 24 further rings on each triplet of an equator and 8 atoms
beside it, every ring of every cage is found in 1.5 ms, where a test of every
pair takes 1170 ms (one thread of a Ryzen 9 9950X, least of five rounds).
With 7 atoms beside it no cage is possible, and the search ends after 1.2 ms
instead of 2.1 s. The cages and the flags are those of a test of every pair.
Such equators occur in dense or strongly disordered ring networks; for the
ice and water frames of the repository the time does not change (ratios 0.88
to 1.05).
