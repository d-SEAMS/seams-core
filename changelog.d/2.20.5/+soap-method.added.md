`seams.hpp` adds `System::soap`, which takes `SoapOptions` (`n_max`,
`l_max`, `cutoff`, `sigma`, and `jacobian`) and returns the SOAP power
spectrum of every atom as a `Soap` with `width` (entries per atom),
`values` (one row per atom), and `jacobian`. With `jacobian = true`,
the result also holds the derivatives with respect to the coordinates.
Only a call with `jacobian = true` throws `seams::Error` in an engine
built without rgdesc. A call without the Jacobian works in every build.
