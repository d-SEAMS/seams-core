The patched chemfiles is installed as `libseams-chemfiles.so.1`, on macOS as
`libseams-chemfiles.1.dylib`, because the functions that the engine calls in it
have changed. The Python package of an earlier release loads the copy it
brought, also where `LD_LIBRARY_PATH` names this engine.
