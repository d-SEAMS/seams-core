Two calls that promise the same bits keep that promise on ARM and in a build
with `-march`. GCC and Clang fused products into sums there, and not alike in
every call, so a harmonic order could differ in the last bit between them.
