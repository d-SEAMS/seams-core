# libseams_jll

`L/libseams` is the Yggdrasil recipe for `libseams_jll`, the engine
libraries (`libyodaLib`, `libseams`, `libseams_lang`) and the `seams`
CLI that the Julia package Dseams loads. It mirrors the Yggdrasil layout:
submitting is copying `L/libseams` into a Yggdrasil checkout.

## The copy in Yggdrasil

The recipe needs no patches. Three things stay out of the copy, since
Yggdrasil asks for recipes without them:

- the copyright line,
- the two generator comments around `version`,
- the `cp` of `subprojects/packagefiles/backward-cpp`. The release archive
  already contains the copied files.

## Building it here

Use the BinaryBuilder environment pinned by Yggdrasil. The Julia package
and its JLL require Julia 1.10 or later. In a Yggdrasil checkout with the
recipe in place:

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

The archive holds the Meson subprojects with their patches from
`subprojects/packagefiles` applied. Five of these make a cross build work:
minimage, both readcon libraries and rgsafemath take the Rust library from
the target's directory, and LinkCell places its threads on musl too.
