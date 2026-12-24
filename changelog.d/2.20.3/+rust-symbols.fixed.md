`libyodaLib` on Linux keeps the symbols of the Rust archives it links to
itself and drops the parts of Rust's standard library that nothing uses. One
of them names a function that musl 1.1 lacks. The functions of LinkCell and
rgsafemath stay exported.
