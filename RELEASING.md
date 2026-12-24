# Releasing seams-core

The release tag identifies the engine source for every package. The
[release checklist](docs/orgmode/contributing/developer/release.org)
describes version selection and changelog generation. The publishing
workflow runs in `d-SEAMS/seams-core` with `GITHUB_TOKEN`.

Build with `-j2`. Use a separate installation prefix. Read the version
from the release commit.

```sh
VERSION=$(python3 scripts/check_release_version.py --print)
```

## 1. Tag

```sh
git checkout <release-commit>
git tag -s "v${VERSION}" -m "d-SEAMS ${VERSION}"
git push https://github.com/d-SEAMS/seams-core.git "v${VERSION}"
```

## 2. GitHub release

The tag push starts `.github/workflows/release.yml`, which cuts the
`## [X.Y.Z]` section (matching `${VERSION}`) out of `CHANGELOG.md` and
runs `gh release create` with it as the notes. Check the release page
once the job finishes.

## 3. conda `libseams`

`recipe/recipe.yaml` builds `libseams` (`libyodaLib`, `libseams`,
`libseams_lang`, the `seams` CLI, the headers and the pkg-config and CMake
files) from the offline release archive. The archive includes the
patched Meson subprojects and vendored Rust dependencies, including
rgsafemath. The automatic GitHub tag snapshot omits these files.
Verify the source in an empty directory.

```sh
release="https://github.com/d-SEAMS/seams-core/releases/download/v${VERSION}"
archive="seams-core-${VERSION}.tar.gz"
curl -fsSLO "$release/$archive"
curl -fsSLO "$release/SHA256SUMS"
awk -v file="$archive" '$2 == file' SHA256SUMS | sha256sum --strict --check
sha256sum "$archive"
```

Copy the verified digest to `source.sha256` in `recipe/recipe.yaml`.
Build the package from the repository root.

```sh
rattler-build build --recipe recipe -c conda-forge
```

Submit the tested recipe to conda-forge through staged-recipes or the
package feedstock.

## 4. Yggdrasil `libseams_jll`

Set the archive digest in
`packaging/yggdrasil/L/libseams/build_tarballs.jl` to the same value.
Follow the [BinaryBuilder instructions](packaging/yggdrasil/README.md)
to copy the recipe and its two patches, build the JLL and check the
Julia package against it. Submit the recipe to Yggdrasil. The matching
`libseams_jll` version must appear in General before Dseams.jl can register.

## 5. Language bindings

Each binding moves its seams-core pin to `v${VERSION}`, sets its version
to `${VERSION}`, and releases by the steps its own repository documents.
A binding has the version of the engine it builds, so an engine release
that changes neither results nor interfaces needs no binding release.

| Repository | Package |
|------------|---------|
| [d-SEAMS/PydSEAMSlib](https://github.com/d-SEAMS/PydSEAMSlib) | `pydseamslib` on PyPI |
| [d-SEAMS/dseams-rs](https://github.com/d-SEAMS/dseams-rs) | crates `dseams-sys`, then `dseams` |
| [d-SEAMS/yodaStruct](https://github.com/d-SEAMS/yodaStruct) | LuaRocks `dseams` |
| [d-SEAMS/dseams-fortran](https://github.com/d-SEAMS/dseams-fortran) | fpm `dseams` |
| [d-SEAMS/dseams-r](https://github.com/d-SEAMS/dseams-r) | the R package `dseams` |
| [d-SEAMS/Dseams.jl](https://github.com/d-SEAMS/Dseams.jl) | `Dseams` in the General registry |

The Docs workflow builds PydSEAMSlib against the engine checkout.
`PYDSEAMSLIB_REF` selects the Python branch or tag and defaults to
`main`. TagBot creates the Dseams.jl tag after Julia registration.
