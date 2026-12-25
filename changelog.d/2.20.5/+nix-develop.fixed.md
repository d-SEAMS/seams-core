`nix develop` compiles the debug build that Meson sets up by default. The C
tests stopped it, because the fortified headers of glibc warn in a build
without optimization.
