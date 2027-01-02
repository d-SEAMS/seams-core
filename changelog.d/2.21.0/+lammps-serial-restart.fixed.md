`scripts/build_lammps_serial.sh` starts over when an earlier run was stopped
before it installed LAMMPS. The object files a killed compiler leaves empty
went into the library, and the hosts linked to it ended with an undefined
symbol.
