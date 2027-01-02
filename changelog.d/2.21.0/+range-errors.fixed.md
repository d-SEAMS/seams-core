A frame range over a GRO, CON or other chemfiles file that meets a broken
frame prints the frames before it, writes "cannot read frame N of PATH:
REASON" and exits with status 2. The range ended there as at the end of the
file. An error of the caller, such as a per-atom file that `seams ions` cannot
write, was lost in the same way.
