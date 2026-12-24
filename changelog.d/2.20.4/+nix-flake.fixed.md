`nix build` passes the test suite on 64-bit x86 and Arm Linux and on macOS with
Apple silicon. The flake takes the revision, the overlay and the patches of each
subproject from its wrap, and compiles `pydseams` with the `meson.build` of the
released Python binding. On 64-bit Arm Linux it compiles OpenBabel with a signed
`char`, and on macOS it builds spglib without the Fortran interface.
