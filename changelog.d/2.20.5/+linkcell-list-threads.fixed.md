`neighListLinkcell` restores the caller's OpenMP width when it returns.
Below 4,096 atoms it left the caller capped at four threads, so later
calls on the same thread ran with at most four threads as well.
