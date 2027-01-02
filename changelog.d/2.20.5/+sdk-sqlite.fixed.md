The vendored chemfiles builds with Homebrew's clang while Xcode is selected: it takes SQLite3 from the SDK that the compiler uses, not from the one that `xcrun` names.
