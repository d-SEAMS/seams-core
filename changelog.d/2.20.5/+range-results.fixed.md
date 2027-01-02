`seams` keeps the results of a frame range by the frames that it has read.
It held 36 bytes for every number up to `--last`, whether the file had that
frame or not, and `--frame 0 --last 2147483647` printed nothing.
