The tests that compare with OVITO start Python with the library folder of the
host only if Python starts that way. A Python with its own C library, such as
the one in `nix develop`, stopped there on Debian and Ubuntu. These tests now
skip when it has no OVITO.
