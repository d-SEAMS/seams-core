A region without a molecule gives selection files that hold their comment lines
alone. `writeMoleculeIDsInSlice` and `writeMoleculeIDsExpressionSelectOVITO`
read past the end of the empty list of molecules.
