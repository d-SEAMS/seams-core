`brine_front` reads its dump again. It dropped the frame that the reader hands
back, so since 2.14.0 it printed a summary of no frames and exited 1. A C++
caller that drops the result of `sinp::readLammpsTrj`, `readLammpsTrjO` or
`readLammpsTrjreduced` now gets a compiler warning, because the cloud it passed
in holds no atoms after the call.
