The bulk unit matching refuses a template file without its cage: "no hexagonal
cage in FILE" or "no double-diamond cage in FILE". It read past an empty list
before. A cage whose basal rings have no common order keeps the RMSD -1, the
sign for a cage without a match, and no longer gets a number.
