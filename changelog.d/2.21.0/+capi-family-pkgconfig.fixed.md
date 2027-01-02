The docs C family examples build against an installed libseams.
That build works when conda pkg-config sees the prefix on `CPATH`.
The installed check names the staged prefix and sets no sysroot.
The compile line then keeps its include directory.
