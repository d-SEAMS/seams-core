<!-- https://docs.dseams.info/user/tutorials/voronoi.md -->

# Measure periodic Voronoi cells {#measure-periodic-voronoi-cells}

A Voronoi cell contains the points closest to one site. In a periodic
box, each site competes with all periodic images. The site coordinates
define an ordinary, equally weighted tessellation. Use the cell volumes
to measure how much space the selected sites occupy.

## Inspect a cell and its periodic neighbours {#inspect-a-cell-and-its-periodic-neighbours}

Install `pydseamslib` and import `pydseams`. Put one site in a periodic
cube with edges of 3 Å. The cell fills the box and each face meets a
periodic image of the same site.

```python
import numpy as np
import pydseams as ds

frame = ds.Frame.from_arrays([[0.3, 0.0, 2.8]], [3.0, 3.0, 3.0])
cells = frame.voronoi()
faces = cells.cell_faces(0)

np.testing.assert_allclose(cells.volumes, [27.0])
np.testing.assert_allclose(cells.surface_areas, [54.0])
np.testing.assert_allclose(cells.face_areas[faces], 9.0)
np.testing.assert_array_equal(cells.neighbours[faces], np.zeros(6, dtype=int))
np.testing.assert_array_equal(np.abs(cells.shifts[faces]).sum(axis=1), np.ones(6))
print("volume", cells.volumes[0], "faces", faces.stop - faces.start)
```

The result has volume 27 Å³ and six faces with area 9 Å² each. Every
neighbour index is zero. The shift triples distinguish the six images.

![A cubic cell centred on one periodic site, with its six translated neighbours.](../../_images/voronoi-one-site.svg)

*One site in a periodic cube. All faces touch an image of the same generator; the shifts identify which image supports each face.*

Add the site coordinate to `cells.face_vertices(faces.start)` to
place that face’s vertices in the original Cartesian coordinates.

When analysing a trajectory, select the sites whose cells you want.
For example, a frame containing only water oxygens partitions the box
among those oxygens. Including framework atoms changes that partition.

The [Python ice Ih walkthrough](https://python.dseams.info/tutorials/voronoi.md)
reads a trajectory and exports each oxygen’s cell volume alongside
cutoff and face-weighted q6. It also finds a face across a periodic
boundary and shows how to interpret its lattice shift.

## Measure a trajectory frame in C {#measure-a-trajectory-frame-in-c}

The ice Ih dump contains 128 oxygen sites of LAMMPS type 1 in a fully
periodic box. Run the example from a seams-core checkout, or download
the dump into the same path from your working directory.

```bash
mkdir -p input/traj
curl -fsSLo input/traj/ice1h.lammpstrj \
  https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.16.0/input/traj/ice1h.lammpstrj
```

Save this program as `measure_cells.c`. It selects type 1 from frame 1,
then passes zero as the initial search radius so the engine chooses it
from the site density.

```c
#include <seams.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
  seams_system *frame = seams_system_create();
  if (frame == NULL) {
    return EXIT_FAILURE;
  }

  seams_voronoi *cells = NULL;
  if (seams_system_read(frame, "input/traj/ice1h.lammpstrj", 1, 1) != SEAMS_OK ||
      seams_voronoi_find(frame, 0.0, &cells) != SEAMS_OK) {
    fprintf(stderr, "%s\n", seams_handle_error(frame));
    seams_system_destroy(frame);
    return EXIT_FAILURE;
  }
  seams_system_destroy(frame);

  seams_voronoi_view view;
  if (seams_voronoi_get_view(cells, &view) != SEAMS_OK) {
    seams_voronoi_destroy(cells);
    return EXIT_FAILURE;
  }

  double volume = 0.0;
  for (size_t i = 0; i < view.n_sites; ++i) {
    volume += view.volumes[i];
  }
  printf("%zu oxygen cells, total %.2f cubic angstroms\n", view.n_sites, volume);
  seams_voronoi_destroy(cells);
  return EXIT_SUCCESS;
}
```

Build against an installed `libseams` with its pkg-config file on
`PKG_CONFIG_PATH`.

```bash
cc -std=c11 measure_cells.c $(pkg-config --cflags --libs seams) -o measure_cells
./measure_cells
```

```default
128 oxygen cells, total 4158.66 cubic angstroms
```

The sum matches the volume of the simulation box.
For site `i`, faces start at `view.site_offsets[i]` and stop before
`view.site_offsets[i + 1]`. The `view.neighbours` and `view.shifts`
arrays give the neighbour and its image for each face. The result owns
these arrays independently of the input frame. Read them before
calling `seams_voronoi_destroy`.

## Use the same result in C++ {#use-the-same-result-in-c}

Include `seams.hpp` and link against `libseams`. The `Voronoi` result
owns its arrays. Keep `cells` alive while using the view.

```cpp
#include <seams.hpp>
#include <array>
#include <cmath>

int main() {
  const std::array xyz{0.3, 0.0, 2.8};
  seams::System frame;
  frame.set_ortho(xyz, 3.0, 3.0, 3.0);
  const auto cells = frame.voronoi();
  const auto view = cells.view();
  return view.n_faces != 6 || std::abs(view.volumes[0] - 27.0) > 1e-10;
}
```

Save as `one_cell.cpp` and run it after building against an installed
`libseams`. It exits successfully when the box has one cell with six
faces and a volume of 27 Å³.

```bash
c++ -std=c++20 one_cell.cpp $(pkg-config --cflags --libs seams) -o one_cell
./one_cell
```

## How the engine handles sparse regions {#how-the-engine-handles-sparse-regions}

LinkCell builds the initial list of nearby sites. The search radius
starts from the site density. For a cell entirely contained within
half that radius, every distant bisector misses the cell. The engine
grows the search for other cells and asks LinkCell for the new shell of
periodic images. A partial cell without artificial faces
can reuse its supporting planes on a retry. All subsequent cuts can
only shrink it.

## Facet weights and freud {#facet-weights-and-freud}

d-SEAMS divides each double-precision face area by the cell surface, so
the weights of one cell sum to one. freud 3.6.1 builds the same diagram
from float32 coordinates and a float32 box, stores the areas as float32,
and leaves a face out of the neighbour list when voro++ returns a zero
normal for it.

voro++ builds a face normal from the cross product of one edge of the
face with each later edge. It returns zero when no product is above its
tolerance. freud makes its voro++ cell without a box size, so the
tolerance is ten times machine epsilon times 1e6, the square of the
default length 1000. A face with a short edge can lose its normal
although its area is not small. On the water_320 frame 0, site 5103 loses
its face to atom 999: the area is 0.0134 and the weight is 6.8e-4, and
the face has an edge 6.6e-5 long. The edge the walk starts from depends
on the order in which voro++ cut the cell, which follows the block grid.
So the opposite cell can still list the face, and the volume still
includes it.

On that frame the d-SEAMS volumes agree with a double-precision voro++
diagram to 3e-12 and the weights to 2e-14. `bench/match_freud.py` rounds
both coordinate sets to float32, drops each one-sided freud face from both
weight lists, and checks the original absolute and relative tolerance of
1e-4. The option `--systems` limits it to some of the nine systems.

## References {#references}

Cite the d-SEAMS software paper \[[Goswami *et al.*, 2020](../../explanation/citation.md#id13)\]
when reporting this analysis. Rycroft \[[2009](../../explanation/citation.md#id23)\] describes a
reference implementation of periodic Voronoi construction.
Mickel *et al.* \[[2013](../../explanation/citation.md#id24)\] explain face-area weighting for bond order.
