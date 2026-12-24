The release archive builds where `CARGO_BUILD_TARGET` is set, as in a cross
build and under the conda-forge compilers. The wraps of minimage,
readcon-core, readcon-db and rgsafemath look for the Rust library in the
directory of that target, and take the linker flags from the library's suffix.
