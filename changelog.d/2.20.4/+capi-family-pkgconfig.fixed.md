The docs C family examples build against an installed libseams.
The same build works when pkg-config comes from conda.
The installed check names the staged prefix and sets no sysroot.
The compile line then keeps its include directory.
