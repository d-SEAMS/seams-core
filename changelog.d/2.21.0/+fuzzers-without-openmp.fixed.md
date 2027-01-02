A build without OpenMP links the fuzzers and the C thread-scaling test without it too. With clang and no `libomp`, `ninja` stopped at the fuzzers.
