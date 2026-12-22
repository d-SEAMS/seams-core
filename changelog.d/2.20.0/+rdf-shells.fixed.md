`rdf::partialRdf`, `rdf::runningCN` and `rdf::coordinationNumber` get the
volume of a distance bin without subtracting two cubes, which lost digits
for thin bins at long range.
