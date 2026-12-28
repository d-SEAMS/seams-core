A broken CON or XYZ frame read by its number reports "cannot read frame N of
PATH: REASON". A CON frame that did not parse counted as missing: the C API
said "frame has no atoms", and the Python, R and Julia packages returned an
empty frame. An XYZ frame behind the first one that chemfiles refused was
reported as past the last frame.
