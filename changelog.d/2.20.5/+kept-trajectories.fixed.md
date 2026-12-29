A chemfiles trajectory stays open between the reads of its frames. 2000 reads
by number of a 28 MB XYZ file read 56 MB. Each of them opened the file anew
and looked for all of its frames, 56 GB in all.
