# d-SEAMS core library (yodaLib)

ydslib_sources = files(
  'absOrientation.cpp',
  'bond.cpp',
  'bop.cpp',
  'bulkTUM.cpp',
  'cage_affiliation.cpp',
  'cage_enum.cpp',
  'chordless.cpp',
  'cluster.cpp',
  'domain.cpp',
  'franzblau.cpp',
  'shell2_count.cpp',
  'lc_threads.cpp',
  'gpu_residency.cpp',
  'gpu_batch.cpp',
  'generic.cpp',
  'hydrogen_owner.cpp',
  'ira_sofi.cpp',
  'local_symmetry.cpp',
  'shell_kernel.cpp',
  'cage_canon.cpp',
  'chemfiles_io.cpp',
  'chill_offload.cpp',
  'chill_plus_scheme.cpp',
  'interface_order.cpp',
  'science_front.cpp',
  'interface_wc.cpp',
  'topo_fingerprint.cpp',
  'topo_neighbour_key.cpp',
  'tum_offload.cpp',
  'mol_sys.cpp',
  'sphericart_ylm.cpp',
  'ylm_cartesian.cpp',
  'neighbours.cpp',
  'nucleation_pathway.cpp',
  'cutoff_csr.cpp',
  'euclidean_mic.cpp',
  'diamond_cna.cpp',
  'order_parameter.cpp',
  'coverage_stream.cpp',
  'ozaki.cpp',
  'phase.cpp',
  'pntCorrespondence.cpp',
  'density.cpp',
  'pore.cpp',
  'rdf.cpp',
  'rdf2d.cpp',
  'ring.cpp',
  'seams_config.cpp',
  'seams_input.cpp',
  'seams_output.cpp',
  'selection.cpp',
  'shapeMatch.cpp',
  'seams_c_api.cpp',
  'water_select.cpp',
  'site.cpp',
  'smooth_cv.cpp',
  'smooth_cage.cpp',
  'brine_front.cpp',
  'steinhardt_parallel.cpp',
  'topo_bulk.cpp',
  'cage_pack.cpp',
  'eq9_cover.cpp',
  'voronoi_qlm.cpp',
  'radical_cells.cpp',
  'real_harmonics.cpp',
  'structure_desc.cpp',
  'topo_one_dim.cpp',
  'topo_two_dim.cpp',
  'trajectory.cpp',
  'exception_typeinfo.cpp',
  'xyz_text.cpp',
)

# backward-cpp's crash handler symbolizes with backtrace_symbols, which
# musl does not provide. Without it a crash is an ordinary signal.
# It goes into the executables, never libyodaLib: its static
# SignalHandling replaces the SIGSEGV handler of whatever process loads
# the library, and Julia's GC safepoints fault on purpose.
#
# backward.hpp comes from the backward-cpp wrap (header-only interface,
# no DW/BFD/libunwind backend: none of those is enabled below, matching
# the plain execinfo.h path this project has always used). This stays
# an auto feature so a build with neither a system package nor network
# access (--wrap-mode=nodownload with nothing pre-seeded) degrades to
# "not found" instead of erroring; the packaging recipes that cannot
# reach the network (conda-forge, Nix, Yggdrasil) pre-seed this wrap's
# subproject directory from its own pinned source before configuring,
# so with_backward stays enabled there too (see recipe/build-libseams.sh,
# nix/package.nix, packaging/yggdrasil/L/libseams/build_tarballs.jl).
with_backward_opt = get_option('with_backward')
backward_has_execinfo = cppc.has_header('execinfo.h')
if with_backward_opt.enabled() and not backward_has_execinfo
  error('with_backward=enabled but execinfo.h is not available')
endif
if with_backward_opt.disabled() or not backward_has_execinfo
  backward_dep = dependency('backward-cpp-disabled-by-option', required: false)
else
  backward_dep = dependency(['backward-cpp-interface', 'Backward'],
                            required: with_backward_opt.enabled(),
                            include_type: 'system',
                            fallback: ['backward-cpp', 'backward_interface_dep'],
                            default_options: [
                              'bfd=disabled', 'dw=disabled',
                              'dwarf=disabled', 'libunwind=disabled',
                            ])
endif
backward_src = backward_dep.found() ? files('backward.cpp') : []

# The wrap's own meson.build unconditionally builds and installs a
# static libbackward-cpp (its own backward_dep, which this project
# never links: see backward_interface_dep above), so when the fallback
# subproject actually ran, that lib is an installed target too. Giving
# check_no_rebuild.py's install tests a handle to it, without invoking
# the subproject when a system package satisfied backward_dep instead
# (type_name() != 'internal') or when with_backward never ran it at
# all, keeps that check accurate instead of looking the other way.
backward_cpp_installed = []
if backward_dep.found() and backward_dep.type_name() == 'internal'
  backward_cpp_subproject = subproject('backward-cpp', required: false)
  if backward_cpp_subproject.found()
    backward_cpp_installed = [backward_cpp_subproject.get_variable('backward')]
  endif
endif

# gpu_residency.cpp calls dlopen/dlsym. A shared library that leaves
# those undefined forces every consumer to add -ldl itself.
dl_dep = cppc.find_library('dl', required: false)
if dl_dep.found()
  _deps += dl_dep
endif
# kept_files.hpp calls pthread_atfork, which a C library may hold in its
# thread library (glibc before 2.34).
if host_system != 'windows'
  _deps += dependency('threads')
endif

_lib_link_args = _link_args
# nvc++ records the output path (src/libyodaLib.so) as DT_NEEDED.
# The Catch2 tests run with workdir input/, so that relative name
# does not resolve. Name the soname the same way gcc does.
if cpp_id == 'nvidia' or cpp_id == 'nvidia_hpc' or cpp_id == 'pgi'
  _lib_link_args += ['-Wl,-soname,libyodaLib.so']
endif

# shell_classify.cpp is built for every CPU (symm::generic) and, on x86-64,
# again as symm::avx2. That copy takes AVX2 and FMA from a target pragma
# below its includes, not from -mavx2 -mfma, so the inline and template code
# of the headers stays baseline and cannot replace the generic copies
# elsewhere in the library. symm::avx2Kernels picks the copy per call.
ydslib_sources += files('shell_classify.cpp')
_shell_link = []
if (cpp_id == 'gcc' or cpp_id == 'clang') and host_machine.cpu_family() == 'x86_64'
  _shell_avx = static_library('shell_avx', 'shell_classify.cpp',
    cpp_args: _args + ['-DSEAMS_SHELL_AVX2_VARIANT=1'],
    include_directories: _incdirs,
    dependencies: _deps)
  _shell_link += _shell_avx
  _args += ['-DSEAMS_SHELL_AVX2=1']
endif

# libyodaLib holds the process's one copy of the linkcell Rust archive and
# exports its lc_ symbols. A consumer that linked the archive again carried
# a second copy, and that copy's lc_set_threads won the dynamic lookup, so
# the width never reached the searches libyodaLib runs. yds_dep therefore
# passes the linkcell headers and the shared linkcell_eh library, not the
# archive. linkcell::Error's typeinfo lives in linkcell_eh.
# At -O0 a compiler keeps a call behind a flag that is constant false, and a
# debug link then misses a kernel that only some machines build. This archive
# is steinhardt_parallel.cpp at -O0, whose kernels the library must define.
if get_option('with_tests')
  ylm_o0_probe = static_library(
    'ylm_o0_probe',
    'steinhardt_parallel.cpp',
    # The archive is a link probe, so the hardening define this project
    # adds for optimized builds has to come off: glibc warns about
    # -D_FORTIFY_SOURCE at -O0 and the warning is an error under -Werror.
    cpp_args: _args + ['-U_FORTIFY_SOURCE'],
    override_options: ['optimization=0'],
    include_directories: _incdirs,
    dependencies: _deps,
  )
endif

_lib_origin = host_machine.system() == 'darwin' ? '@loader_path' : '$ORIGIN'
_yds_build_rpath = _readcondb_rpath != '' ? _readcondb_rpath : meson.current_build_dir()
if chemfiles_libdir != ''
  _yds_build_rpath = _yds_build_rpath + ':' + chemfiles_libdir
endif

_ring_fast_args = _args + ['-DSEAMS_EH_EXPORT']
if cpp_id == 'gcc' or cpp_id == 'clang'
  _ring_fast_args += ['-ffp-contract=off']
endif

ring_fast = static_library(
  'ringfast',
  'ring_count_fast.cpp',
  'ring_count_dense.cpp',
  dependencies: _deps,
  cpp_args: _ring_fast_args,
  include_directories: _incdirs)

# libyodaLib.map keeps the symbols of the linked Rust archives private, and
# the linker then drops the parts of Rust's standard library that nothing
# uses. One of them names a function that musl 1.1 lacks
# (https://github.com/rust-lang/rust/issues/141795). The lc_ and rgsafemath_
# functions stay exported. An offload build keeps every section, since
# nothing refers to the tables of its device code.
_yds_link_args = _lib_link_args
_yds_link_depends = []
_yds_map_arg = '-Wl,--version-script=' + (meson.current_source_dir() / 'libyodaLib.map')
yds_hides_rust = host_machine.system() not in ['darwin', 'windows'] and cppc.has_link_argument(_yds_map_arg)
if yds_hides_rust
  _yds_link_args += [_yds_map_arg]
  _yds_link_depends += files('libyodaLib.map')
  if not offload_enabled
    _yds_link_args += ['-Wl,--gc-sections']
  endif
endif

ydslib = library('yodaLib',
  ydslib_sources,
  dependencies: _deps + [linkcell_dep, _linkcell_gpu_dep] + _rgsafemath_link_dep,
  cpp_args: _args + ['-DSEAMS_EH_EXPORT'],
  link_with: _shell_link + [ring_fast],
  link_args: _yds_link_args,
  link_depends: _yds_link_depends,
  include_directories: _incdirs,
  build_rpath: _yds_build_rpath,
  install_rpath: _lib_origin,
  install: true)

_linkto += ydslib

# An installed linkcell is its own shared library, so libyodaLib does not
# re-export its lc_ symbols. libseams, libseams_lang and the programs call
# lc_ from headers, so they link that library themselves; there is still
# one copy. The bundled archive (an internal dependency) stays in
# libyodaLib alone, as above.
_yds_link_deps = []
if linkcell_dep.type_name() != 'internal'
  _yds_link_deps += [linkcell_dep]
endif
if get_option('default_library') == 'static' or rgsafemath_dep.type_name() != 'internal'
  _yds_link_deps += [rgsafemath_dep]
endif

yds_dep = declare_dependency(
  link_with: [ydslib],
  include_directories: _incdirs,
  compile_args: _args,
  link_args: _link_args,
  dependencies: _deps + _yds_link_deps)

# Installed interface.
#
# Building the library is not the same as shipping something another
# project can build against: without headers and a pkg-config file an
# installed copy can only be linked blind, which is why consumers vendor
# this repository as a subproject instead of depending on a packaged one.
#
# The feature defines have to travel with the headers. seams_input.hpp,
# neighbours.hpp and steinhardt_device.hpp change shape under
# SEAMS_HAS_CHEMFILES, SEAMS_HAS_READCON, SEAMS_HAS_LINKCELL and
# SEAMS_HAS_OFFLOAD, so a consumer that compiles without the set this
# library was built with sees a different declaration than the one the
# library exports. yds_dep hands them to in-tree consumers through
# compile_args; extra_cflags is the same promise to an installed one.
# The warning suppressions in _args stay behind: they are this project's
# taste, not part of its interface.
install_subdir(
  'include/internal',
  # Private implementation helpers are not part of the installed headers.
  exclude_files: ['ring_arithmetic.hpp', 'harmonic_arithmetic.hpp', 'team_sizes.hpp',
                  'exact_sum.hpp', 'exact_predicate.hpp', 'cutoff_frame.hpp',
                  'cell_walk.hpp', 'file_stamp.hpp', 'kept_files.hpp',
                  'oxygen_names.hpp', 'result_file.hpp', 'hydrogen_owner.hpp',
                  'cell_axis.hpp', 'descriptor.hpp', 'xyz_text.hpp',
                  'turned_cell.hpp', 'centred.hpp', 'percentile.hpp', 'q6_summary.hpp',
                  'image_row.hpp', 'order_rows.hpp', 'max_abs.hpp',
                  'real_harmonics.hpp', 'real_rows_lanes.hpp', 'weighted_rows_lanes.hpp',
                  'delta_row.hpp', 'edge_lanes.hpp', 'eigen_products.hpp', 'frame_fit.hpp', 'ideal_shell.hpp',
                  'periodic_rows.hpp', 'cluster_rows.hpp', 'shell_bonds.hpp', 'ylm_lanes.hpp',
                  'ring_count_dense_lanes.hpp', 'octupole_lanes.hpp', 'switch_lanes.hpp',
                  'row_lanes.hpp', 'order_blocks.hpp', 'atom_index.hpp',
                  'coverage_lanes.hpp', 'voronoi_lanes.hpp', 'radical_lanes.hpp',
                  'cosine_lanes.hpp'],
  install_dir: get_option('includedir') / 'seams',
  strip_directory: true)

_public_defines = []
foreach _arg : _args
  if _arg.startswith('-DSEAMS_HAS')
    _public_defines += _arg
  endif
endforeach

# Naming the library object here would make meson walk the dependency
# graph into Libs.private, and that graph holds absolute paths: the
# build directory of any static subproject, and whichever environment
# supplied chemfiles on the build machine. Those paths do
# not survive the install, let alone reach another machine. yodaLib is
# shared and carries its own dependencies, so the consumer needs the
# link line and nothing more.
#
# meson-uninstalled/ gets those strings unchanged, and there ${libdir} is
# a lib directory under the build root that nothing is built into. The
# -L goes through a variable that the uninstalled file sets to this build
# directory. It drops subdirs too, and takes its -I from the
# include-only dependency instead.
pkgconfig = import('pkgconfig')
_core_requires = ['eigen3 >= 3.4.0']
_core_libraries = [declare_dependency(include_directories: include_directories('include/internal')),
                   '-L${yodalib_libdir}', '-lyodaLib']
# Eigen matrices cross the C++ boundary by value. Match the engine's
# allocation alignment even when the consumer targets a different SIMD ISA.
_eigen_alignment = cppc.get_define('EIGEN_MAX_ALIGN_BYTES',
                                   prefix: '#include <Eigen/Core>',
                                   dependencies: eigen_dep)
_core_cflags = _public_defines + ['-DEIGEN_DONT_PARALLELIZE',
                                  '-DEIGEN_MAX_ALIGN_BYTES=' + _eigen_alignment]
_math_variables = ['rgsafemath_version=' + rgsafemath_dep.version()]
_core_variables = _math_variables + ['yodalib_libdir=${libdir}']
_core_uninstalled_variables = _math_variables + [
  'yodalib_libdir=${prefix}/' + import('fs').relative_to(meson.current_build_dir(),
                                                        meson.global_build_root()),
]
if linkcell_dep.type_name() == 'internal'
  # The Rust archive is part of libyodaLib, but the exception key function
  # lives in its own shared library. Install the matching headers beside
  # the core headers, without installing a second LinkCell implementation.
  _linkcell_header_dir = subproject('linkcell').get_variable('_msproot') / 'include'
  _core_libraries += ['-L${linkcell_eh_libdir}', '-llinkcell_eh']
  _core_variables += ['linkcell_eh_libdir=${libdir}',
                      'linkcell_includedir=${includedir}/seams']
  _core_uninstalled_variables += [
    'linkcell_eh_libdir=${prefix}/' + import('fs').relative_to(
      subproject('linkcell').get_variable('_mbproot'), meson.global_build_root()),
    'linkcell_includedir=' + _linkcell_header_dir,
  ]
  _core_cflags += ['-I${linkcell_includedir}']
  meson.add_install_script(
    _carry_python, files('../scripts/install_dependency_headers.py'),
    _linkcell_header_dir, get_option('includedir') / 'seams',
    'linkcell.h', 'linkcell.hpp', install_tag: 'devel')
else
  _core_requires += ['linkcell >= 0.7.0']
endif
if minimage_dep.found()
  if minimage_dep.type_name() == 'internal'
    _minimage_header_dir = subproject('minimage').get_variable('_msproot') / 'include'
    _core_variables += ['minimage_includedir=${includedir}/seams']
    _core_uninstalled_variables += [
      'minimage_includedir=' + _minimage_header_dir,
    ]
    _core_cflags += ['-I${minimage_includedir}']
    meson.add_install_script(
      _carry_python, files('../scripts/install_dependency_headers.py'),
      _minimage_header_dir, get_option('includedir') / 'seams',
      'minimage.h', 'minimage.hpp', install_tag: 'devel')
  else
    _core_requires += ['minimage >= 0.2.2']
  endif
endif
# vec3.hpp takes its products and lengths from the inline kernels.
if rgsafemath_dep.type_name() == 'internal'
  _rgsafemath_header_dir = meson.project_source_root() / 'subprojects' / 'rgsafemath' / 'include'
  _core_variables += ['rgsafemath_includedir=${includedir}/seams']
  _core_uninstalled_variables += [
    'rgsafemath_includedir=' + _rgsafemath_header_dir,
  ]
  _core_cflags += ['-I${rgsafemath_includedir}']
  meson.add_install_script(
    _carry_python, files('../scripts/install_dependency_headers.py'),
    _rgsafemath_header_dir, get_option('includedir') / 'seams',
    'rgsafemath.h', 'rgsafemath.hpp', 'rgsafemath_geometry.hpp', 'rgsafemath_lanes.hpp',
    'rgsafemath_lanes_body.hpp', 'rgsafemath_lanes_each.hpp', 'rgsafemath_log.hpp',
    'rgsafemath_scalar.hpp', 'rgsafemath_version.h', install_tag: 'devel')
else
  _core_requires += ['rgsafemath >= 0.20.6']
endif
pkgconfig.generate(
  name: 'seams-core',
  filebase: 'seams-core',
  description: 'd-SEAMS structural elucidation engine',
  version: meson.project_version(),
  subdirs: ['seams'],
  requires: _core_requires,
  libraries: _core_libraries,
  extra_cflags: _core_cflags,
  variables: _core_variables,
  uninstalled_variables: _core_uninstalled_variables)

# Stable C ABI. Language bindings and engine plugins link this library
# and include seams.h. They do not include the C++ headers.
# The version macros are generated from project().version, so a release
# bump cannot leave a second literal behind in the sources.
_version_parts = meson.project_version().split('.')
_version_data = configuration_data()
_version_data.set('MAJOR', _version_parts[0])
_version_data.set('MINOR', _version_parts[1])
_version_data.set('PATCH', _version_parts[2])
_version_data.set('STRING', meson.project_version())
configure_file(
  input: '../include/seams_version.h.in',
  output: 'seams_version.h',
  configuration: _version_data,
  install: true,
  install_dir: get_option('includedir'))

_seams_map = files('libseams.map')
_seams_api_link = _lib_link_args
_seams_api_link_depends = []
if host_machine.system() not in ['darwin', 'windows'] and \
   meson.get_compiler('cpp').has_link_argument(
     '-Wl,--version-script=' + (meson.current_source_dir() / 'libseams.map'))
  _seams_api_link += ['-Wl,--version-script=' + (meson.current_source_dir() / 'libseams.map')]
  _seams_api_link_depends += _seams_map
endif
_seams_api_args = _args + ['-fvisibility=hidden', '-fvisibility-inlines-hidden',
                           '-DSEAMS_BUILDING', '-I' + meson.current_build_dir()]
_seams_api_deps = [yds_dep, rgdesc_dep]
seams_api_lib = shared_library(
  'seams',
  'seams_api.cpp',
  dependencies: _seams_api_deps,
  include_directories: include_directories('../include'),
  cpp_args: _seams_api_args,
  link_args: _seams_api_link,
  link_depends: _seams_api_link_depends,
  install_rpath: _lib_origin,
  install: true)

_abidiff = find_program('abidiff', required: false)
if _abidiff.found()
  subdir('abi')
endif

install_headers(files('../include/seams.h', '../include/seams.hpp'))

pkgconfig.generate(
  seams_api_lib,
  name: 'seams',
  filebase: 'seams',
  description: 'd-SEAMS stable C API and the seams.hpp C++ wrapper',
  version: meson.project_version(),
  variables: _math_variables,
  uninstalled_variables: _math_variables,
  extra_cflags: _public_defines)

_include_ups = ''
foreach _part : get_option('libdir').split('/')
  _include_ups += '../'
endforeach
_include_ups += '../../'
_seams_lib_file = 'libseams.so'
if host_machine.system() == 'darwin'
  _seams_lib_file = 'libseams.dylib'
elif host_machine.system() == 'windows'
  _seams_lib_file = 'seams.dll'
endif
_seams_cmake = configuration_data()
_seams_cmake.set('VERSION', meson.project_version())
_seams_cmake.set('SEAMS_INCLUDE_REL', _include_ups + get_option('includedir'))
_seams_cmake.set('SEAMS_LIB_FILE', _seams_lib_file)
configure_file(
  input: '../cmake/seams-config.cmake.in',
  output: 'seams-config.cmake',
  configuration: _seams_cmake,
  install: true,
  install_dir: get_option('libdir') / 'cmake' / 'seams')
configure_file(
  input: '../cmake/seams-config-version.cmake.in',
  output: 'seams-config-version.cmake',
  configuration: _seams_cmake,
  install: true,
  install_dir: get_option('libdir') / 'cmake' / 'seams')

# Test programs. A subproject build with -Dwith_tests=false skips them.
# scripts/test_engines_api.sh configures the top-level tree with the suite
# off and compiles test_seams_api by name, so that program is defined then.
# It is not a default target and it is not registered. The test() call below
# stays under with_tests.
if get_option('with_tests') or not meson.is_subproject()
  seams_api_test = executable(
    'test_seams_api',
    files('../tests/test_seams_api.c'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    c_args: ['-I' + meson.current_build_dir()],
    build_by_default: get_option('with_tests'))
endif

if get_option('with_tests')
  _capi_env = environment()
  _capi_env.set('SEAMS_SAMPLE', meson.project_source_root() / 'input' / 'traj' / 'agi_water_tiny.lammpstrj')
  _capi_env.set('SEAMS_XYZ', meson.project_source_root() / 'input' / 'xyz' / 'configuration.xyz')
  # CON frames need the readcon reader. Setting the path without it makes
  # the probe fail on a build that left the reader off.
  if readcon_dep.found()
    _capi_env.set('SEAMS_CON', meson.project_source_root() / 'input' / 'eon' / 'tiny_multi_cuh2.con')
  endif
  test('seams_c_api', seams_api_test, timeout: 180, env: _capi_env)

  # A small standalone C example: export hbond edges for a real fixture
  # frame, then confirm the quenched hook gives zero deltas for an
  # identity callback.
  capi_identity_quench_test = executable(
    'capi_identity_quench',
    files('../docs/examples/capi_identity_quench.c'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    c_args: ['-I' + meson.current_build_dir()])
  test('capi_identity_quench', capi_identity_quench_test,
    args: [meson.project_source_root()])

  rings_chordless_test = executable(
    'test_rings_chordless',
    files('../tests/test_rings_chordless.c'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    c_args: ['-I' + meson.current_build_dir()])
  _chordless_env = environment()
  _chordless_env.set('SEAMS_TRAJ', meson.project_source_root() / 'input' / 'traj' / 'exampleTraj.lammpstrj')
  test('seams_rings_chordless', rings_chordless_test, timeout: 120, env: _chordless_env)

  docs_ice_example = executable(
    'docs_ice_example',
    files('../docs/examples/ice.c'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    c_args: ['-I' + meson.current_build_dir()],
    link_args: ['-lm'])
  test('docs_ice_example', docs_ice_example, suite: 'docs', timeout: 60)

  docs_api_cpp = executable(
    'docs_api_cpp',
    files('../docs/examples/ice.cpp'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    cpp_args: ['-I' + meson.current_build_dir()],
    link_args: ['-lm'])
  test('docs_api_cpp', docs_api_cpp, suite: 'docs', timeout: 60)

  docs_api_hpp = executable(
    'docs_api_hpp',
    files('../docs/examples/cpp_api.cpp'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    cpp_args: ['-I' + meson.current_build_dir()])
  test(
    'docs_api_hpp',
    docs_api_hpp,
    args: [meson.project_source_root()],
    suite: 'docs',
    timeout: 120)

  docs_quickstart_c = executable(
    'docs_quickstart_c',
    files('../docs/examples/quickstart.c'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    c_args: ['-I' + meson.current_build_dir()],
    link_args: ['-lm'])
  test('docs_quickstart_c', docs_quickstart_c, suite: 'docs', timeout: 60)
endif
