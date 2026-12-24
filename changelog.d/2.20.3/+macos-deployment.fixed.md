The macOS build reports a function that is newer than its deployment target.
It had switched that check off for one call, the `std::to_chars` for `double`,
which the system library has only from macOS 13.3. The engine writes those
numbers through a stream in the C locale, with the same digits. The sources
compile with the macOS 12.3 SDK for macOS 11.0; the 11.3 SDK lacks parts of
the C++20 library they use. The Meson dependency and the pkg-config files no
longer hand that setting to other builds, so a program built against the
engine gets the same check.
