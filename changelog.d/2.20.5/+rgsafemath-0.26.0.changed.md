The pinned rgsafemath is a commit after 0.26.0.
Its minimum images have the same bits with and without fused multiply-add.
An installed rgsafemath that lacks this is not used.
It finds the Cargo library under `CARGO_BUILD_TARGET`.
The local cargo-target patch is gone.
A compensated sum returns the finite result when only its running sum overflows.
