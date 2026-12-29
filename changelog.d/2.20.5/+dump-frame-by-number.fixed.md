A frame of a LAMMPS dump read by its number takes the bytes of that frame
alone. 2000 reads of a 36 MB dump read 0.21 GB; each went through the whole
file, 145 GB in all. A dump moved over another one of the same size and time
is read anew. The places of the frames in the old file were used for it.
