The fuzz tests pass with Clang 23. They ran in libFuzzer's experimental fork
mode, whose parent process crashed there. One process now runs every input,
and an input that hangs or needs more than 4 GB fails the test instead of
being skipped.
