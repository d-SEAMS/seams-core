# libseams_jll

`L/libseams` is the Yggdrasil recipe for `libseams_jll`, the engine
libraries (`libyodaLib`, `libseams`, `libseams_lang`) and the `seams`
CLI that the Julia package Dseams loads. It mirrors the Yggdrasil layout:
submitting is copying `L/libseams` into a Yggdrasil checkout.

## Building it here

The recipe includes Yggdrasil's `platforms/macos_sdks.jl`, two levels up
from the recipe. Outside Yggdrasil, fetch it next to `L/` first:

```sh
mkdir -p packaging/yggdrasil/platforms
curl -fsSL -o packaging/yggdrasil/platforms/macos_sdks.jl \
  https://raw.githubusercontent.com/JuliaPackaging/Yggdrasil/master/platforms/macos_sdks.jl
cd packaging/yggdrasil/L/libseams
julia --project=@bb -e 'using Pkg; Pkg.add("BinaryBuilder")'
julia --project=@bb build_tarballs.jl --verbose --deploy=local x86_64-linux-gnu-cxx11
```

The audit step of the BinaryBuilder 0.6.6 release has no riscv64 entry and
stops on that platform after it builds; Yggdrasil's CI runs a newer
BinaryBuilder. Locally, list the other platforms explicitly.

`--deploy=local` writes the JLL to `~/.julia/dev/libseams_jll`. To test
Dseams against it:

```sh
julia --project=ENV bindings/julia/Dseams/dev/develop_jll.jl ~/.julia/dev/libseams_jll
julia --project=ENV -e 'using Pkg; Pkg.develop(path="bindings/julia/Dseams"); Pkg.test("Dseams")'
```

## The source pin

`build_tarballs.jl` pins the commit named by the released engine tag.
For a release, obtain its commit with `git rev-parse 'vX.Y.Z^{commit}'`
and set `tag_sha` to that value. The build copies the backward-cpp Meson
files from the pinned engine source, so the recipe works from a
Yggdrasil checkout. Register
`libseams_jll` before Dseams: the General registry resolves
`libseams_jll` when Registrator runs.

## The patches

`bundled/patches` records the portability diff that is already contained
in `tag_sha` (non-x86 hosts, musl, libc++, optional BLAS). The
recipe does not apply those patches. They stay in the tree as the record
of that diff.
