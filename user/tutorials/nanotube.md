<!-- https://docs.dseams.info/user/tutorials/nanotube.md -->

# Quasi-one-dimensional ice {#quasi-one-dimensional-ice}

The prism criterion comes from Goswami and Singh \[[2020](../../explanation/citation.md#id16)\].
Their Topological Unit Matching method adds shape matching to identify
distorted prism blocks \[[Goswami and Singh, 2021](../../explanation/citation.md#id19)\].

A nanotube ice is a stack of prism blocks of one ring size.
`seams prisms` counts perfect and imperfect prisms of size 3 to 6 on the mutual four-nearest graph.
The trajectory used in the software paper is archived on Figshare
\[[Goswami and Goswami, 2019](../../explanation/citation.md#id17), [Goswami *et al.*, 2020](../../explanation/citation.md#id13)\].
The [Python walkthrough](https://python.dseams.info/tutorials/confined-water.md#count-prisms-in-the-published-nanotube) uses that deposit with the hydrogen-bond graph.

The in-tree confined frame is `input/traj/exampleTraj.lammpstrj`, 250 oxygens, LAMMPS type 2.

```bash
seams prisms input/traj/exampleTraj.lammpstrj --type 2
```

```default
nop 250
size 3 perfect 0 imperfect 0
size 4 perfect 51 imperfect 0
size 5 perfect 0 imperfect 0
size 6 perfect 0 imperfect 0
perfect 51 imperfect 0
```

Fifty-one perfect four-membered prisms.
Ice Ih (`input/traj/ice1h.lammpstrj`, type 1) and frame 1 of the cubic cell (`input/traj/mW_cubic.lammpstrj`, type 1) print perfect 0 and imperfect 0 on every size.
Fetch the cubic trajectory with `python3 input/fetch.py mW_cubic.lammpstrj`
from the repository root.
Those crystals are hexagonal cages and double-diamond cages.
They are not a prism stack under this count.

The sheet census and the in-plane RDF are [Confined water](confined-water.md).
Bulk CHILL+ and cages on the same mixed dump are [the mixed TIP4P tutorial](bulk-ice.md).
The Lua examples for a nanotube dump are in yodaStruct.
shapeMatching uses [shapeMatching/config.yml](https://raw.githubusercontent.com/d-SEAMS/yodaStruct/main/example_lua/iceNanotube/shapeMatching/config.yml), [shapeMatching/iceType/vars.lua](https://raw.githubusercontent.com/d-SEAMS/yodaStruct/main/example_lua/iceNanotube/shapeMatching/iceType/vars.lua), and [shapeMatching/iceType/functions.lua](https://raw.githubusercontent.com/d-SEAMS/yodaStruct/main/example_lua/iceNanotube/shapeMatching/iceType/functions.lua).
strictCriterion uses [strictCriterion/config.yml](https://raw.githubusercontent.com/d-SEAMS/yodaStruct/main/example_lua/iceNanotube/strictCriterion/config.yml), [strictCriterion/iceType/vars.lua](https://raw.githubusercontent.com/d-SEAMS/yodaStruct/main/example_lua/iceNanotube/strictCriterion/iceType/vars.lua), and [strictCriterion/iceType/functions.lua](https://raw.githubusercontent.com/d-SEAMS/yodaStruct/main/example_lua/iceNanotube/strictCriterion/iceType/functions.lua).
In each example, config.yml `variables:` points to that example’s iceType/vars.lua, and vars.lua `functionScript` points to its iceType/functions.lua; both paths start at the yodaStruct root, as in example_lua/iceNanotube/shapeMatching/iceType/vars.lua.
shapeMatching sets `doShapeMatching=true` and passes `doShapeMatching` to `prismAnalysis`, while strictCriterion does not set it and passes false.
