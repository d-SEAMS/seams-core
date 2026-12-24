`nix build` passes the test suite again. The flake takes the revision, the
overlay and the patches of each subproject from its wrap, and compiles
`pydseams` with the `meson.build` of the released Python binding.
