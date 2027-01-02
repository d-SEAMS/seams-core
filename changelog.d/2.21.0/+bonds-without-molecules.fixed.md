`seams hbonds` and the hydrogen-bond functions find the bonds of a frame without
molecules, such as a LAMMPS dump without a `mol` column, an XYZ or a CON file.
They gave zero bonds. Each hydrogen of such a frame now belongs to the nearest
atom within 1.6 Angstrom.
