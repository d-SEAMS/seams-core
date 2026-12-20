# libseams_jll

`L/libseams` is the Yggdrasil recipe for `libseams_jll`, the engine
libraries (`libyodaLib`, `libseams`, `libseams_lang`) and the `seams`
CLI that the Julia package Dseams loads. It mirrors the Yggdrasil layout:
submitting is copying `L/libseams` into a Yggdrasil checkout.

## Building it here

In a Yggdrasil checkout, copy the recipe and the two cross-build patches
listed below into `L/libseams`. Omit the version generator comments.
Use the BinaryBuilder environment pinned by Yggdrasil. The Julia package
and its JLL require Julia 1.10 or later.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. L/libseams/build_tarballs.jl --verbose --deploy=local x86_64-linux-gnu-cxx11
```

The local deployment writes `libseams_jll` under `~/.julia/dev`.
Run the consumer tests from a separate Dseams.jl checkout with the local
artifact and no library override.

```sh
julia --project=. dev/develop_jll.jl ~/.julia/dev/libseams_jll
julia --project=. -e 'using Pkg; Pkg.test()'
```

## The source archive

`build_tarballs.jl` uses the released source archive and its SHA-256 from
`SHA256SUMS`. The archive includes the vendored Chemfiles source and Cargo
dependencies for rgsafemath, LinkCell, minimage and both readcon libraries. Register
`libseams_jll` before Dseams so General can resolve the dependency.

## The patches

`cargo-cross-artifacts.patch` uses the target Rust artifacts during the
cross-build and limits the LinkCell SIMD tile import to the two
architectures that define it. Other architectures use the scalar pair
walk. `musl-runtime.patch` handles musl linkage and affinity.

For the 2.19.0 archive only, `coverage-dispatch.patch` applies the [streaming ring dispatch fix](https://github.com/d-SEAMS/seams-core/commit/f2fd8e5870a2c0435912af15e8892f4b4d56a5a0)
included in 2.19.1. The engine checks whether the processor and operating system
support AVX-512 without relying on the compiler runtime on Intel macOS.
The numbered patches record engine changes that the archive already
contains.
