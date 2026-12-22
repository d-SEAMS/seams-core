A crash found by `capi_fuzzer`, `capi_array_fuzzer` or
`capi_reload_fuzzer` fails the test. libFuzzer ends with exit code 77 on
a finding, which the test runner reported as a skipped test. The three
tests set the exit code to 1.
