Every path through the library gives the same bits on every processor. GCC
and Clang fused products into sums on ARM and with `-march`, so a harmonic
order could differ in the last bit between two calls that should agree.
