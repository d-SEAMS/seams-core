`seams_chill` and `seams_chill_plus` give every thread an even share of
the molecules. Of eight threads, two had all the work on a frame of 4096.
The C++ calls on a list place their threads, and use the calling thread
for up to 4096 molecules while another process keeps a core busy. Such a
call could wait 10 to 20 ms for that core.
