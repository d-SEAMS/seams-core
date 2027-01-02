A frame of a LAMMPS dump that lacks an atom line is refused also when `ITEM:
TIME` or `ITEM: UNITS` follows it, which `dump_modify time yes` and `units yes`
write in front of a frame. The value behind the item counted as an atom line,
and the frame came back with fewer atoms than its header says.
