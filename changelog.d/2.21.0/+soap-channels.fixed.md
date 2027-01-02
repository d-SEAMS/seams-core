In a build with rgdesc (`-Dwith_rgdesc=enabled`, off by default),
`seams_soap_spectrum` gives each atom type in the frame its own radial
channels in ascending order of the types, and a length query
(`values == NULL`) does no descriptor setup. In releases 2.17.0 to 2.20.4
atoms with a type of zero or below shared the channels of type 1.
