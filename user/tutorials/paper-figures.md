<!-- https://docs.dseams.info/user/tutorials/paper-figures.md -->

# Paper figures {#paper-figures}

The original d-SEAMS paper \[[Goswami *et al.*, 2020](../../explanation/citation.md#id13)\]
demonstrates ice nucleation in bulk and on silver iodide, square ice
in a monolayer, and freezing in an ice nanotube. These walkthroughs
identify the input to each calculation and give the expected counts
for the example trajectories.

For the authors’ follow-up work, see the
[d-SEAMS papers and citation guide](../../explanation/citation.md).
The v2 manuscript covers incremental ring and cage analysis
\[[Goswami *et al.*, 2026](../../explanation/citation.md#id14)\].
The [incremental benchmark walkthrough](../howto/benchmarks.md)
compares carried ring and cage updates with fresh analyses of the
same trajectory frames.

## Interface, brine, and nucleation {#interface-brine-and-nucleation}

![Ice next to liquid water in a basal interface slab.](../../_images/gallery-interface.png)

*The 864-water basal interface coloured by published CHILL+.
Orange marks hexagonal ice and sky blue marks liquid water.*

![A water and ice slab with sodium and chloride ions.](../../_images/gallery-brine.png)

*The brine frame contains 864 waters and nine ions. Vermilion marks
sodium and blue marks chloride.*

![Water molecules coloured by their neighbour-averaged q6.](../../_images/gallery-nucleation.png)

*Neighbour-averaged q6 for each molecule in frame 2 of the
148-frame nucleation trajectory. Dark blue marks lower values and
yellow marks higher values.*

See the [interface](paper-interface.md), [brine](paper-brine.md), and
[nucleation](paper-nucleation.md) walkthroughs to reproduce the analyses.

## Ring and cage counts {#ring-and-cage-counts}

![Water oxygens joined by the edges of primitive rings in cubic ice.](../../_images/gallery-rings.png)

*The cutoff network in frame 1 of the 4096-water cubic mW trajectory.
The primitive ring census for this frame contains only six-rings.*

Python is `pip install pydseamslib`; the import is `pydseams`.
Run the block from the repository root.

```bash
python3 input/fetch.py mW_cubic.lammpstrj
```

| figure | trajectory | call | result |
| --- | --- | --- | --- |
| cubic ice, CHILL+ | mW_cubic.lammpstrj frame 1, type 1 | chill_plus() | 4096 cubic |
| cubic ice, cages | the same frame | cages() | n_ic 4096 |
| sI 5^12 cages | =genice_sI.lammpstrj~, type 1 | cages_by_signature("512") | 2 cages, n_atoms 40 |
| mixed frame | =exampleTraj.lammpstrj~, type 2 | cutoff CHILL+ versus cages | interClathrate 9, water 241, cage n_ih 0, n_ic 0, n_water 250 |

![An sI clathrate host with one methane in each cage.](../../_images/overlay-web1.png)

*The sI host with methane guests. The cage census uses the empty host.*

`Frame.chill_plus` defaults to the cutoff neighbour list.
On the cubic mW frame that list and `chill_plus(graph="mutual")` both
return 4096 cubic. On the mixed frame the cutoff list is the row above.
The cage score has no hexagonal cage and no double-diamond cage, so
every oxygen is `n_water`.

The nucleation, nanotube, monolayer, and in-plane RDF figures use
trajectories from figshare project 73545.

```python
import pydseams as ds

ice = ds.read("input/traj/mW_cubic.lammpstrj", frame=1, atom_type=1)
print(ice.chill_plus().cubic, ice.chill_plus(graph="mutual").cubic, ice.cages().n_ic)
assert ice.chill_plus().cubic == 4096
assert ice.chill_plus(graph="mutual").cubic == 4096
assert ice.cages().n_ic == 4096

guest = ds.read("input/traj/genice_sI.lammpstrj", atom_type=1)
found = guest.cages_by_signature("512")
print(len(found), found.n_atoms)
assert len(found) == 2 and found.n_atoms == 40

mixed = ds.read("input/traj/exampleTraj.lammpstrj", atom_type=2)
labels = mixed.chill_plus()
score = mixed.cages()
print(labels.interClathrate, labels.water, score.n_ih, score.n_ic, score.n_water)
assert labels.interClathrate == 9 and labels.water == 241
assert score.n_ih == 0 and score.n_ic == 0 and score.n_water == 250
```
