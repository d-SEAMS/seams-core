Writers of result files throw `std::runtime_error` with the path and the reason
when a directory cannot be made, a file cannot be opened, or a part of it could
not be written. They reported success in all three cases. `seams_frame_rdf2d`,
`seams_frame_prisms` and `seams_frame_monolayer` return 1 with that text.
