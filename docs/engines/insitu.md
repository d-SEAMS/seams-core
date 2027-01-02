# In-situ

The in-situ driver is included with this engine. `adapters/python/dseams_insitu/engine.py` is `InSitu`.
`InSitu(library=None, cutoff=3.5, graph="cutoff", max_ring=6, skin=0.0)`
builds one library handle. `graph` is `cutoff` or `mutual`. `skin` above
zero keeps the neighbour list of the `cutoff` graph while every oxygen has
moved by less than half that skin. A change of the box takes a share of the
skin. `observe(step, positions, box, ids, types=None, copy_s=0.0)`
classifies one frame through `libseams_lang`. `types` selects the oxygen
indices. One OpenMM reporter class, `DseamsReporter`, lives in
`adapters/python/dseams_insitu/openmm.py`. It calls `InSitu.observe`.

Build:

```bash
meson setup build -Dwith_tests=true
meson compile -C build
```

`observe` stores a length-3 box as `0, 0, 0, lx, ly, lz, 0, 0, 0` and
classifies through `seams_frame_chill_rings`.

```{literalinclude} ../../../engines/insitu_observe.py
:language: python
:lines: 38-40
```

```{literalinclude} ../../../adapters/python/dseams_insitu/engine.py
:language: python
:lines: 213-220
```
