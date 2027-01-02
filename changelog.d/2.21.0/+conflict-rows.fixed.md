`ring::maximumEquators` (`topo_bulk.hpp`) keeps the conflicts of an
equatorial ring beyond the eighth in a table that all threads of the
process share, and frees them together with the list of that ring. In
releases 2.14.0 to 2.20.4 a call that ended emptied the whole table while
another host thread still read from it, which could crash or return another
packing of double-diamond cages. `ring::findDDC` leaves alone what a
caller's `ring::EquatorChoice` holds past its sixth ring; that caller frees
it with `ring::releaseEquatorOverflow()`. In the same releases
`ring::findDDC` dropped it on return, and another host thread then read
ring 0 in its place. Only C++ programs that call these functions directly
are concerned: the library's own cage search has at most six conflicts and
six rings per choice, so its results and those of the C and other
interfaces were not affected.
