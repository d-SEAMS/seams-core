The rgsafemath wrap uses release 0.28.1.
Its minimum images have the same bits with and without fused multiply-add, and its certified inverse sine and inverse cosine kernels stay within 0.501 units in the last place across the unit interval.
An installed rgsafemath that lacks the required interface is not used.
It finds the Cargo library under `CARGO_BUILD_TARGET`.
The local cargo-target patch is gone.
A compensated sum returns the finite result when only its running sum overflows.
Under `SEAMS_PRODUCT=repro`, the matrix engine guards against wrong sums on kernels that drop per-thread Advanced Matrix Extensions tile state across context switches.
