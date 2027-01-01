<!-- https://docs.dseams.info/user/tutorials/hydrogen-bonds.md -->

# Hydrogen bonds in water {#hydrogen-bonds-in-water}

Count hydrogen-bonded water pairs in one configuration, then follow
the same pairs through a trajectory to distinguish persistent bonds
from bonds that break and form again.

## Count hydrogen bonds in one configuration {#count-hydrogen-bonds-in-one-configuration}

Install the command-line program using the
[installation instructions](../../getting-started/install.md). The example
uses the supplied TIP4P configuration, with 250 oxygen atoms (type 2)
and 500 hydrogen atoms (type 1). It includes molecule IDs to associate
hydrogens with their parent waters.

From the source directory, run the command below. If you installed only
the executable, first download the reference configuration into the same
relative path:

```bash
mkdir -p input/traj
curl -fsSLo input/traj/exampleTraj.lammpstrj \
  https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.14.3/input/traj/exampleTraj.lammpstrj
```

Count the bonds:

```bash
seams hbonds input/traj/exampleTraj.lammpstrj --type 2 --htype 1
```

```default
nop 250 hbonds 460
```

The command finds 460 distinct hydrogen-bonded oxygen pairs, not 460
waters or 460 directional donor–acceptor assignments. Each pair
contributes to both waters’ neighbour counts, so the mean degree of this
network is 2 × 460 / 250 = 3.68.

With the default criterion, oxygen centres must be within 3.5 Å. A
hydrogen attached to one oxygen must be within 2.42 Å of the other
oxygen, with an acceptor-centred angle of at most 30°. See
[Hydrogen-bond geometry](../../explanation/hydrogen-bonds.md)
for the periodic convention and directional definition.

## Measure persistence across a trajectory {#measure-persistence-across-a-trajectory}

A single count cannot determine whether the same molecules remain
bonded. Save a trajectory with hydrogen coordinates as well as oxygens,
and retain the matching labelled topology. An oxygen-only trajectory
can give geometric neighbours but cannot give the directional
hydrogen-bond criterion.

Install the Python binding and import its public package, `pydseams`.

```bash
python -m pip install pydseamslib
```

The following three configurations contain two waters in a 20 Å periodic
cube. Oxygen 2 donates to oxygen 1 in the first and last configurations.
In the middle configuration its hydrogen points away. The molecule IDs
associate hydrogens with their parent oxygens. The atom IDs remain fixed
across the three frames.

```python
import pydseams as ds

def water_frame(hydrogen_x):
    return ds.from_arrays(
        [[5.0, 5.0, 5.0], [7.8, 5.0, 5.0]],
        [20.0, 20.0, 20.0],
        numbers=[8, 8],
        mol_ids=[1, 2],
        hydrogen_positions=[
            [4.0, 5.0, 5.0],
            [5.0, 4.0, 5.0],
            [hydrogen_x, 5.0, 5.0],
            [7.8, 6.0, 5.0],
        ],
        hydrogen_mol_ids=[1, 1, 2, 2],
        cutoff=3.5,
        bonded="hbond",
    )

edges = [water_frame(x).directed_hbonds() for x in (6.8, 8.8, 6.8)]
assert edges == [[[2, 1]], [], [[2, 1]]]
curve = ds.hbond_lifetime(edges, dt=0.5, max_lag=2, directed=True)
assert curve.intermittent.tolist() == [1.0, 0.0, 1.0]
assert curve.continuous.tolist() == [1.0, 0.0, 0.0]
print(curve.lag_time, curve.intermittent, curve.continuous)
```

```default
[0.  0.5 1. ] [1. 0. 1.] [1. 0. 0.]
```

The ordered pairs contain the donor and acceptor oxygen IDs in that
order. Keep empty lists for frames without bonds. To follow unordered
water pairs instead, use `directed=False`, which treats the two
orientations as the same pair.

## Analyse a labelled trajectory {#analyse-a-labelled-trajectory}

The [Python hydrogen-bond tutorial](https://python.dseams.info/tutorials/hydrogen-bonds.md)
uses a GROMACS XTC and its matching GRO topology to count bonded pairs
at each saved frame, write the lag curves to CSV and plot them. It uses
a separate three-frame water dataset from the TIP4P configuration
above. The continuous and intermittent curves overlap at 1 ps but
separate at 2 ps.

![Intermittent and continuous water-pair correlation curves and the number of eligible starting frames.](../../_images/hbond-lifetimes.svg)

*The three-frame example in the Python tutorial; the intermittent correlation allows pairs to reform, while continuous survival does not.*

Continuous survival requires a starting pair to remain bonded at every
saved frame up to the chosen lag. Intermittent correlation allows a
pair to break and re-form between the start and end. Neither curve can
detect an event between saved frames. Use the saved-frame interval,
not the molecular dynamics integration timestep, for the lag axis.

For a simulation or analysis program that already supplies bond identities,
the [trajectory and dynamics how-to](../howto/trajectories-and-dynamics.md)
shows how to accumulate the same curves in C++.

## References {#references}

The d-SEAMS software paper uses hydrogen-bond networks for confined
water and ice \[[Goswami *et al.*, 2020](../../explanation/citation.md#id13)\].
