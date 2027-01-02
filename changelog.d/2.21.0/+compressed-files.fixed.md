`seams` refuses a compressed dump such as `run.lammpstrj.gz` with exit status 2
and a request to decompress it. It printed `nop 0` for one frame and nothing for
a range, with exit status 0.
