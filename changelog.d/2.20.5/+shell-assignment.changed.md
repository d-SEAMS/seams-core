The Kabsch matcher uses the rgsafemath assignment and rotation routines.
It reuses the ideal coordinates and cost buffers and ends a trial once
the same pairing recurs. Nonfinite costs return no match.
