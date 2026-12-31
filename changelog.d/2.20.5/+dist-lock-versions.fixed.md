`dist_vendor.py --install-cargo` accepts a source tarball in which cargo wrote
the version of a sibling subproject into `Cargo.lock`.
Every other difference between the two lock files is still an error.
