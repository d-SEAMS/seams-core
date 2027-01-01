Cutoff and lattice comparisons use the rgsafemath exact accumulator.
They inspect the sign before rounding, including when the difference
is smaller than the least positive double.
