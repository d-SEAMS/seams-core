`nix build` passes the test suite again, on 64-bit Arm Linux as well. The flake
takes the revision, the overlay and the patches of each subproject from its
wrap, and compiles `pydseams` with the `meson.build` of the released Python
binding. On 64-bit Arm Linux it compiles OpenBabel with a signed `char`.
