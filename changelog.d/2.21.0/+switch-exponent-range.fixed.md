With `m = 0`, the switch and workspace constructors check `n` before
doubling it. Even the most negative integer returns `SEAMS_ERR_RANGE` safely.
