<!-- https://docs.dseams.info/user/howto/trajectories-and-dynamics.md -->

# Trajectories, dipoles, and time-correlation functions {#trajectories-dipoles-and-time-correlation-functions}

Use the Python bindings to read a trajectory and track water hydrogen bonds.
Use the C or C++ API to unwrap molecular centres, compute water orientations,
or resolve diffusion along a pore axis.

## Track hydrogen bonds in Python {#track-hydrogen-bonds-in-python}

Install PydSEAMSlib with its trajectory reader.

```bash
python -m pip install 'pydseamslib[readcon]'
```

`pydseams.iter_trajectory` yields one analysed frame at a time. For an XTC
or TRR, supply the matching GRO topology and select the oxygen and hydrogen
names from the water residues. The topology and trajectory must have the same
atom order. See the
[hydrogen-bond tutorial](https://python.dseams.info/tutorials/hydrogen-bonds.md)
for a complete example, including how to build unique pairs from each frame.

Pass one collection of oxygen pairs per saved frame to `pydseams.hbond_lifetime`.
Include empty frames and keep each oxygen’s ID consistent. For an unordered
pair, pass `directed=False`. Use the saved-frame interval for `dt`. In this
example the bond disappears and returns over three frames saved every 0.5 ps.

```python
from pydseams import hbond_lifetime

pairs = [{(1, 2)}, set(), {(1, 2)}]
lifetime = hbond_lifetime(pairs, dt=0.5, directed=False)
print(lifetime.lag_time.tolist())
print(lifetime.intermittent.tolist())
print(lifetime.continuous.tolist())
```

```default
[0.0, 0.5, 1.0]
[1.0, 0.0, 1.0]
[1.0, 0.0, 0.0]
```

At 1 ps the pair contributes to the intermittent correlation because it is
present at both endpoints. The continuous survival at 1 ps is zero because
the pair breaks in between. Use `max_lag` in frames to bound the lag range.

## Choose a C or C++ routine {#choose-a-c-or-c-routine}

The headers `seams.h` and `seams.hpp` expose these routines through `libseams`.

| Task | C entry point | C++ entry point |
| --- | --- | --- |
| Unwrap molecular centres through a periodic cell | seams_traj_unwrap_centres | seams::unwrap_centres |
| Construct water bisectors | seams_water_vectors | seams::System::water_vectors |
| Accumulate axial and lateral mean-square displacement | seams_msd_create | seams::Msd |
| Accumulate continuous and intermittent H-bond curves | seams_hbond_tcf_create | seams::HbondTcf |
| Accumulate first- and second-order orientational correlations | seams_reorient_create | seams::Reorientation |

For molecular centres, the native routine assembles each molecule around its
anchor before it accumulates minimum-image displacements across frames. This
supports orthorhombic and triclinic cells, including cells that change from
frame to frame. Supply frames close enough in time to resolve the direction
of each displacement.

## Stream hydrogen-bond pairs in C++ {#stream-hydrogen-bond-pairs-in-c}

Use `seams::HbondTcf` when a trajectory loop already gives you the
hydrogen-bond pairs in each frame. Pass the two endpoint arrays in the
same order. Keep each endpoint ID tied to the same atom across frames.
The two arrays can be empty when a frame has no bonds.

Save this example as `hbond-lifetime.cpp`. It uses every frame as a
possible time origin, with a saved-frame interval of 0.5 ps and a maximum
lag of two frames. The final constructor argument makes pairs unordered.

```cpp
#include <array>
#include <cstddef>
#include <iostream>
#include "seams.hpp"

int main() {
  const std::array<int, 1> first{1};
  const std::array<int, 1> second{2};
  seams::HbondTcf lifetime(2, 1, 0.5, false);
  lifetime.push(first, second);
  lifetime.push({}, {});
  lifetime.push(second, first);

  const auto curve = lifetime.curve();
  std::cout << "lag_ps intermittent continuous\n";
  for (std::size_t i = 0; i < curve.lag_time.size(); ++i) {
    std::cout << curve.lag_time[i] << ' ' << curve.c_intermittent[i]
              << ' ' << curve.s_continuous[i] << '\n';
  }
}
```

With the d-SEAMS development headers installed and `seams.pc` on the
pkg-config search path, compile and run the example.

```bash
c++ -std=c++20 hbond-lifetime.cpp $(pkg-config --cflags --libs seams) -o hbond-lifetime
./hbond-lifetime
```

```default
lag_ps intermittent continuous
0 1 1
0.5 0 0
1 1 0
```

At 1 ps the pair is present again with its endpoints reversed. The
unordered intermittent curve counts that return. The continuous curve
still records the gap.

## Measure water reorientation {#measure-water-reorientation}

Track the unit bisector of the two O-H bonds. The first-order correlation
is the mean of the dot products between bisectors at the two ends of a
lag. The second-order correlation averages `(3 * dot * dot - 1) / 2`.
Keep the molecule order consistent across frames so each dot product
compares the same water molecule.

Save this as `water-reorientation.cpp`. One water molecule rotates by
90 degrees between two frames saved 0.5 ps apart. Type 1 is oxygen and
type 2 is hydrogen. The molecule ID associates both hydrogens with the
oxygen, including the hydrogen across the periodic boundary.

```cpp
#include <array>
#include <cstddef>
#include <iostream>
#include "seams.hpp"

int main() {
  const std::array<double, 3> origin{0.0, 0.0, 0.0};
  const std::array<double, 3> lengths{10.0, 10.0, 10.0};
  const std::array<int, 3> types{1, 2, 2};
  const std::array<int, 3> molecules{7, 7, 7};
  const std::array<double, 9> along_z{
      0.0, 0.0, 0.0, 0.75, 0.0, 0.58, 9.25, 0.0, 0.58};
  const std::array<double, 9> along_x{
      0.0, 0.0, 0.0, 0.58, 0.0, 0.75, 0.58, 0.0, 9.25};

  seams::System frame;
  seams::Reorientation reorientation(1, 1, 1, 0.5);
  for (const auto& positions : {along_z, along_x}) {
    frame.set_ortho(positions, origin, lengths, types);
    frame.set_mols(molecules);
    reorientation.push(frame.water_vectors(1, 2).bisector);
  }

  const auto curve = reorientation.curve();
  std::cout << "lag_ps C1 C2 origins\n";
  for (std::size_t i = 0; i < curve.lag_time.size(); ++i) {
    std::cout << curve.lag_time[i] << ' ' << curve.c1[i] << ' '
              << curve.c2[i] << ' ' << curve.n_origins[i] << '\n';
  }
}
```

```bash
c++ -std=c++20 water-reorientation.cpp $(pkg-config --cflags --libs seams) -o water-reorientation
./water-reorientation
```

```default
lag_ps C1 C2 origins
0 1 1 2
0.5 0 -0.5 1
```

Each vector has unit overlap with itself at zero lag. At 0.5 ps, the
perpendicular bisectors have a dot product of zero, giving C1 = 0 and
C2 = -0.5. The finite-lag result has only one time origin. Use a longer
trajectory with many origins to estimate a decay time.

## Fit an axial and lateral mean-square displacement {#fit-an-axial-and-lateral-mean-square-displacement}

The C example follows one particle through a periodic cubic cell. The
channel axis is the z direction. With distances in angstroms and time in
picoseconds, the displacement curves have units of square angstroms and the
diffusion fits have units of square angstroms per picosecond.

```c
#include <assert.h>
#include <math.h>
#include "seams.h"

int main(void) {
  const double axis[3] = {0.0, 0.0, 1.0};
  const double box[9] = {0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0};
  seams_msd *msd = NULL;
  assert(seams_msd_create(1, 3, 1, 1.0, axis, &msd) == SEAMS_OK);
  for (int f = 0; f < 4; ++f) {
    double xyz[3] = {fmod(1.0 + 2.0 * f, 10.0), 1.0, fmod(1.0 + 3.0 * f, 10.0)};
    assert(seams_msd_push(msd, xyz, 1, box, 9) == SEAMS_OK);
  }
  double d_tot = 0.0, d_ax = 0.0, d_lat = 0.0, alpha = 0.0;
  assert(seams_msd_fit(msd, 1.0, 3.0, &d_tot, &d_ax, &d_lat, &alpha) == SEAMS_OK);
  assert(fabs(alpha - 2.0) < 1e-10);
  seams_msd_destroy(msd);
  return 0;
}
```
