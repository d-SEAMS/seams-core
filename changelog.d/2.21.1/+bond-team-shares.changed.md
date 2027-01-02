The bond correlations of CHILL and CHILL+, the labels from them and
`getq6` use the thread team from 128 atoms for each thread in FP64, up to
eight threads, in place of 16,384 atoms. With eight threads, CHILL+ by
OVITO's rule over rows by atom ID takes 0.35 of the time for 4,096 atoms
and 0.30 for 13,824.
