A compiler from the Nix store does not link the libFuzzer runtime of the host.
On Debian and Ubuntu with LLVM 18, 19 or 20 that link stopped the build in
`nix develop`.
