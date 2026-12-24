The conda recipe stays on Eigen 3.4, the version the engine is tested with,
and does not ask for Highway at run time, because the engine only compiles
its headers.
