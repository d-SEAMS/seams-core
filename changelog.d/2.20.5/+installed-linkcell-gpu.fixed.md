Meson setup against an installed linkcell found by pkg-config checks for
`linkcell-gpu` and links `linkcell_gpu` for CUDA batches
(`gpu::analyzeResident`) only when that pkg-config file is present.
Before, when an installed linkcell was built without gpulite and lacked
`linkcell_gpu`, a default setup (`with_gpulite=auto`) failed in the
compiler with `linkcell_gpu.hpp: No such file or directory`. Without
`linkcell-gpu`, a default build omits the CUDA batches and
`gpu::analyzeResident` reports that they are not built, while
`-Dwith_gpulite=enabled` stops setup and names `linkcell-gpu`. The
bundled linkcell, used when none is installed, was not affected.
