# libseams_lang: the wider C ABI the language bindings link. The
# classifiers stay in libyodaLib.

if get_option('with_tests')
  _binding_reader_args = readcon_dep.found() ? ['-DSEAMS_BINDING_HAS_READCON=1'] : []
  binding_oracle = executable(
    'binding_oracle',
    files('../tests/binding_oracle.cpp'),
    dependencies: [yds_dep],
    cpp_args: _binding_reader_args,
    build_rpath: meson.project_build_root() / 'src',
  )

  seams_hpp_test = executable(
    'test_seams_hpp',
    files('../tests/test_seams_hpp.cpp'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    cpp_args: ['-I' + meson.project_build_root() / 'src'] + _binding_reader_args,
  )

  test(
    'seams_hpp_match',
    seams_hpp_test,
    args: [binding_oracle.full_path(), meson.project_source_root()],
    depends: [binding_oracle, seams_api_lib],
    timeout: 180,
  )

  test(
    'seams_hpp_traj_bounds',
    executable(
      'test_seams_hpp_traj_bounds',
      files('../tests/test_seams_hpp_traj_bounds.cpp'),
      link_with: seams_api_lib,
      include_directories: include_directories('../include'),
      cpp_args: ['-I' + meson.project_build_root() / 'src'],
    ),
    timeout: 60,
  )

  # Compile-only guard: scripts/bench_binding_overhead.py builds this driver
  # by hand, so a seams.hpp change would otherwise break it unseen.
  executable(
    'bench_binding_overhead_cpp',
    files('../benchmarks/binding_overhead_cpp.cpp'),
    link_with: seams_api_lib,
    include_directories: include_directories('../include'),
    cpp_args: ['-I' + meson.project_build_root() / 'src'],
  )
endif

seams_lang = shared_library(
  'seams_lang',
  files('cxx/seams_lang.cpp'),
  dependencies: [yds_dep],
  include_directories: include_directories('cxx'),
  cpp_args: ['-DSEAMS_LANG_VERSION="' + meson.project_version() + '"'],
  install_rpath: host_machine.system() == 'darwin' ? '@loader_path' : '$ORIGIN',
  install: true,
)

if _abidiff.found()
  subdir('abi')
endif

seams_lang_dep = declare_dependency(
  link_with: seams_lang,
  include_directories: include_directories('cxx'),
  dependencies: [yds_dep],
)

install_headers('cxx/seams_lang.h', subdir: 'seams')

# Naming the target gives meson-uninstalled/seams-lang-uninstalled.pc the
# build-tree -L and -I. seams_lang is a shared_library(), so meson does
# not walk its dependencies into Libs.private.
pkg = import('pkgconfig')
pkg.generate(
  seams_lang,
  name: 'seams-lang',
  filebase: 'seams-lang',
  description: 'C ABI for the d-SEAMS language fronts',
  version: meson.project_version(),
  variables: _math_variables,
  uninstalled_variables: _math_variables,
  subdirs: ['seams'],
  requires: ['seams-core'],
)

if get_option('with_tests')
  seams_lang_test = executable(
    'test_seams_lang',
    files('cxx/test_lang.cpp'),
    dependencies: [seams_lang_dep],
    include_directories: include_directories('cxx'),
    link_args: ['-ldl'],
  )

  if get_option('with_cli')
    test(
      'seams_lang_fixtures',
      seams_lang_test,
      args: [meson.project_source_root(), seams_exe.full_path()],
      depends: [seams_exe],
      timeout: 180,
    )
  endif

  seams_frames_test = executable(
    'test_lang_frames',
    files('cxx/test_frames.cpp'),
    dependencies: [seams_lang_dep],
    include_directories: [_incdirs, include_directories('cxx')],
  )
  test('seams_lang_frames', seams_frames_test, timeout: 60)

  # libseams comes first on the link line, because libseams_lang still
  # exports two names of the C API.
  test(
    'both_c_interfaces',
    executable(
      'test_both_c_interfaces',
      files('../tests/test_both_c_interfaces.c'),
      link_with: [seams_api_lib, seams_lang],
      include_directories: include_directories('../include', 'cxx'),
      override_options: ['c_std=c11'],
      c_args: ['-I' + meson.project_build_root() / 'src'],
      link_args: ['-ldl'],
      build_rpath: meson.project_build_root() / 'src' + ':' + meson.current_build_dir(),
    ),
    args: [
      meson.project_source_root() / 'input' / 'traj' / 'nucleation_three.lammpstrj',
      '3',
      seams_lang.full_path(),
    ],
  )

  coverage_api_test = executable(
    'test_coverage_api',
    files('../tests/test_coverage_api.cpp'),
    dependencies: [seams_lang_dep, catch2_dep],
    link_with: seams_api_lib,
    include_directories: [_incdirs, include_directories('../include')],
    cpp_args: ['-I' + meson.project_build_root() / 'src'],
    build_rpath: meson.project_build_root() / 'src' + ':' + meson.current_build_dir(),
  )
  test(
    'coverage_api',
    coverage_api_test,
    workdir: meson.project_source_root() / 'input',
  )

  # The program makes each call in a process of its own and counts the
  # threads there in /proc. It links all three C interfaces. A sanitizer
  # build looks for leaks at the end of each of its 500 processes.
  if host_machine.system() == 'linux' and openmp_found
    test(
      'small_frames',
      executable(
        'test_small_frames',
        files('../tests/test_small_frames.cpp'),
        dependencies: [seams_lang_dep],
        link_with: seams_api_lib,
        include_directories: [_incdirs, include_directories('../include')],
        cpp_args: ['-I' + meson.project_build_root() / 'src'],
        build_rpath: meson.project_build_root() / 'src' + ':' + meson.current_build_dir(),
      ),
      timeout: 300,
    )
  endif

  if chemfiles_dep.found()
    test(
      'chemfiles_load_options_python',
      find_program('python3', required: true),
      args: [
        meson.project_source_root() / 'tests' / 'test_chemfiles_options.py',
        seams_lang.full_path(),
        meson.project_source_root() / 'input' / 'traj' / 'confined_water_40.gro',
      ],
      depends: seams_lang,
    )
  endif

  # ctypes checks of libseams_lang and libyodaLib. The language bindings
  # live in their own repositories; see MAINTAINERS/repositories.org.
  if get_option('with_cli') and not get_option('b_sanitize').contains('address')
    test(
      'wl_ice',
      find_program('python3', required: true),
      args: [meson.project_source_root() / 'tests' / 'test_wl_ice.py'],
      env: {'SEAMS_LANG_LIB': seams_lang.full_path()},
      depends: [seams_lang],
      timeout: 180,
    )
    test(
      'q4_q6_equal',
      find_program('python3', required: true),
      args: [meson.project_source_root() / 'tests' / 'test_q4_q6_equal.py'],
      env: {'SEAMS_LANG_LIB': seams_lang.full_path()},
      depends: [seams_lang],
      timeout: 180,
    )
    test(
      'topology_local_order_python',
      find_program('pytest', required: true),
      args: ['-q', '-p', 'no:cacheprovider',
             meson.project_source_root() / 'tests' / 'test_topology_local_order.py'],
      env: {'SEAMS_LANG_LIB': seams_lang.full_path()},
      depends: [seams_lang],
      timeout: 180,
    )
    test(
      'local_order_reference_python',
      find_program('pytest', required: true),
      args: ['-q', '-p', 'no:cacheprovider',
             meson.project_source_root() / 'tests' / 'test_local_order_reference.py'],
      env: {'SEAMS_LANG_LIB': seams_lang.full_path()},
      depends: [seams_lang],
      timeout: 180,
    )
    _tip4p_env = environment()
    _tip4p_env.set('SEAMS_LANG_LIB', seams_lang.full_path())
    _tip4p_env.prepend('LD_LIBRARY_PATH', meson.project_build_root() / 'src')
    if host_machine.system() == 'darwin'
      _tip4p_env.prepend('DYLD_LIBRARY_PATH', meson.project_build_root() / 'src')
    endif
    if chemfiles_libdir != ''
      _tip4p_env.prepend('LD_LIBRARY_PATH', chemfiles_libdir)
      if host_machine.system() == 'darwin'
        _tip4p_env.prepend('DYLD_LIBRARY_PATH', chemfiles_libdir)
      endif
    endif
    test(
      'tip4p_overhead',
      find_program('python3', required: true),
      args: [meson.project_source_root() / 'tests' / 'test_tip4p_overhead.py'],
      workdir: meson.current_build_dir(),
      env: _tip4p_env,
      depends: [seams_lang],
      timeout: 180,
    )
  endif
endif
