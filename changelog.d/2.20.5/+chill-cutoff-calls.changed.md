Two threads can classify different frames with the published cutoff
CHILL+ at the same time. The second call no longer waits for the first
to release shared work arrays.
