q3, q4 and q6 sum the harmonics of up to eight atoms side by side, for a
shell of any size. On one thread, for ice of 216 to 13,824 molecules,
averaged orders within a cutoff take 0.62 to 0.78 of the time, orders
over rows by atom ID 0.28 to 0.37, q4, q6 and CHILL+ in one call 0.41 to
0.45, and q6 over the four nearest neighbours (`getq6`) 0.22 to 0.25. On
eight threads averaged orders take 0.67 to 0.98 and `getq6` 0.06 to 0.26.
