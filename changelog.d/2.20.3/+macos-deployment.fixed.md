The macOS build reports a function that is newer than its deployment target.
It had switched that check off for one call, the `std::to_chars` for `double`,
which the system library has only from macOS 13.3. The engine writes those
numbers through a stream in the C locale, with the same digits.
