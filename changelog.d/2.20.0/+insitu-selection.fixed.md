`seams_frame_chill_rings`, `seams_frame_neighbours`, `seams_frame_wl`,
`seams_frame_q4_q6` and `seams_frame_q4_q6_chill` use only the atoms picked
by `seams_frame_select`. They had used every atom of the type, and
`seams_frame_q4_q6_chill` had refused a frame of more than one type.
