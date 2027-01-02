# Standalone timing driver. Not part of the Catch2 suite.
bench_link = _link_args
if host_machine.system() == 'linux'
  bench_link += ['-Wl,--enable-new-dtags']
endif

seams_bench = executable(
  'seams_bench',
  files('analyse.cpp'),
  dependencies: [yds_dep],
  include_directories: _incdirs,
  cpp_args: _args,
  link_args: bench_link,
  build_rpath: meson.project_build_root() / 'src',
  install: false,
)

# One line for each analysis (bench/operations.cpp), for bench/operations.py.
seams_operations = executable(
  'seams_operations',
  files('operations.cpp'),
  dependencies: [yds_dep],
  include_directories: _incdirs,
  cpp_args: _args,
  link_args: bench_link,
  build_rpath: meson.project_build_root() / 'src',
  install: false,
)

# seams_voronoi_find and voronoiFacetWeights per frame (bench/voronoi_frames.cpp).
seams_voronoi_frames = executable(
  'seams_voronoi_frames',
  files('voronoi_frames.cpp'),
  dependencies: [yds_dep],
  link_with: seams_api_lib,
  include_directories: [_incdirs, include_directories('../include')],
  cpp_args: _args + ['-I' + meson.project_build_root() / 'src'],
  link_args: bench_link,
  build_rpath: meson.project_build_root() / 'src',
  install: false,
)

# seams_rings_find per frame through the public C API (bench/ring_frames.cpp).
seams_ring_frames = executable(
  'seams_ring_frames',
  files('ring_frames.cpp'),
  link_with: seams_api_lib,
  include_directories: include_directories('../include'),
  cpp_args: ['-I' + meson.project_build_root() / 'src'],
  install: false,
)

# seams_voronoi_find and seams_voronoi_find_radical beside Voro++
# (bench/voro_compare.cpp), where the compiler finds Voro++.
voro_dep = cppc.find_library(
  'voro++',
  required: false,
  has_headers: 'voro++/voro++.hh',
)
if voro_dep.found()
  seams_voro_compare = executable(
    'seams_voro_compare',
    files('voro_compare.cpp'),
    dependencies: voro_dep,
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    cpp_args: ['-I' + meson.project_build_root() / 'src'],
    install: false,
  )
  if get_option('with_tests')
    # The radii of the brine are those of water, of nothing, of chloride and of
    # sodium; those of the clathrate O, H, CH2, O and CH2 of its two molecules.
    test(
      'voro_compare',
      seams_voro_compare,
      args: [
        '--check',
        'traj/nacl_front.lammpstrj',
        '1.40,0,1.81,1.02',
        'traj/nacl_front.lammpstrj',
        'none',
        'traj/clathrate-thf.lammpstrj',
        '1.52,1.20,2.00,1.52,2.00',
        'traj/clathrate-thf.lammpstrj',
        'none',
      ],
      timeout: 120,
      workdir: meson.project_source_root() / 'input',
    )
  endif
endif
