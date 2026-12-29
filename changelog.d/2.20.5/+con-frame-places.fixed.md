The places of the frames in a CON file are looked up once when many of them
are read by number. A pass over 2000 frames of 512 atoms takes 0.08 ms a frame
in place of 2.3 ms, because each read walked past all frames before its own.
