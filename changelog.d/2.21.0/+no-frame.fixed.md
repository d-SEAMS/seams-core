`brine_front`, `nucleation-pathway` and `science-front` name a dump that they
cannot read or that holds no frame to read, and exit with 1 before they write a
table or a summary. `nucleation-pathway` wrote a table without rows and exited
with 0. `brine_front` names a frame without atoms in the middle of a dump. It
ended there as if the dump did. A command line of the other two without a dump
exits with 2. It exited with 0 when any other argument was there.
