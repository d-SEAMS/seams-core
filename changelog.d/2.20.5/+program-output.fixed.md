`seams` exits with 2, and `brine_front`, `science-front` and
`nucleation-pathway` exit with 1, when standard output or a result file does not
take their results, as on a full disk. They exited with 0. An error in the one
frame that `seams` reads, in the output directory of `science-front` or in the
dump of `nucleation-pathway` is reported in the same way. It aborted them.
