`seams_chill_plus` and `seams_chill_plus_n` with `SEAMS_CHILL_OVITO` run
on distinct handles in separate host threads at the same time without
mixing results, as `seams.h` promises, because each calling thread keeps
its own work arrays. In releases 2.14.0 to 2.20.4, all threads of the
process shared those arrays, so two such calls at the same time could
return labels of the wrong frame or mixed labels. `SEAMS_CHILL_PUBLISHED`
and single-threaded callers were not affected.
