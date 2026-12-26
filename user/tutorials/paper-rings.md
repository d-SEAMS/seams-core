<!-- https://docs.dseams.info/user/tutorials/paper-rings.md -->

# Primitive rings and the shortest-path test {#primitive-rings-and-the-shortest-path-test}

Count primitive rings on a small ice Ih cell, then find the six-ring
census of cubic ice. Start in a seams-core checkout with the `seams`
executable built in `bbdir` and GenIce 2 available as `genice2`.

Goswami *et al.* \[[2026](../../explanation/citation.md#id14)\] describe the incremental ring and cage
algorithms. This exercise applies the shortest-path criterion introduced
by Franzblau \[[1991](../../explanation/citation.md#id21)\].

A ring search first walks every simple cycle up to a chosen size.
Many of those cycles are not useful: a chord gives a shorter route
between two vertices, so the long way around is not a ring of the
network. The Franzblau test keeps a cycle only when, for every pair
of its vertices, some shortest path between them lies on the cycle.
Those survivors are the primitive rings. `seams rings` reports that
census. The example also counts the cycles before the test, so you can
see what the filter removes.

The cell is GenIce ice Ih, one unit, 16 oxygens, cutoff 3.5 Å.
It is small on purpose. Every cycle of length 4, 5 or 6 can be
listed, and the same neighbour list is what the primitive search uses.
A larger crystal would hide the filter, because almost every six-cycle
in ice Ih already passes.

Generate the small cell and run the two searches on its oxygen graph.
The script prints the primitive, shortest-path, and unfiltered counts.

```bash
python3 docs/tutorials/paper_science.py rings bbdir/seams bbdir/src ring-example
```

```text
rings primitive 4 24 6 32
rings shortest 4 24 6 32
rings searched 4 24 6 128
```

The shortest-path test and `seams rings` agree: 24 four-rings and 32
six-rings. The unfiltered search found 128 six-cycles and no
five-ring. The other 96 six-cycles have a shortcut, so they are
dropped.

## Full run {#full-run}

The full census uses the first frame of the pinned cubic mW trajectory.
Fetch it from the repository root.

```bash
python3 input/fetch.py mW_cubic.lammpstrj
bbdir/seams rings input/traj/mW_cubic.lammpstrj --type 1 --cutoff 3.5 --max 8 --frame 1 --last 1
```

Frame 1 has 4096 molecules and 8192 six-rings. To reproduce the full
report below, pass `rings-full` as the topic to `paper_science.py`.

```text
rings full input molecules 4096 frames 1 file-frames 11 file input/traj/mW_cubic.lammpstrj
rings full paper molecules 4096 frames 1 rings 8192
rings full nop 4096 rings 8192
rings full histogram 6 8192
```

The histogram has one bin: 8192 six-rings.

## Carry the analysis across frames {#carry-the-analysis-across-frames}

Use a single worker to read the first three frames in order. Carrying
the analysis reuses results whose neighbours are unchanged. Add
`--rebuild` to measure the same frames from scratch. Use `diff` to
check that the two runs report the same ring histogram and cage labels.

```bash
trajectory=input/traj/mW_cubic.lammpstrj
bbdir/seams rings "$trajectory" --type 1 --cutoff 3.5 --max 6 --frame 1 --last 3 --jobs 1 > rings-carried.txt
bbdir/seams rings "$trajectory" --type 1 --cutoff 3.5 --max 6 --frame 1 --last 3 --jobs 1 --rebuild > rings-rebuilt.txt
diff -u rings-rebuilt.txt rings-carried.txt
bbdir/seams cages "$trajectory" --type 1 --cutoff 3.5 --frame 1 --last 3 --jobs 1 > cages-carried.txt
bbdir/seams cages "$trajectory" --type 1 --cutoff 3.5 --frame 1 --last 3 --jobs 1 --rebuild > cages-rebuilt.txt
diff -u cages-rebuilt.txt cages-carried.txt
```

Both comparisons produce an empty diff. Each frame has 8192 six-rings,
and the seeded cage classifier labels all 4096 sites cubic. The files
contain one result per frame in trajectory order. The
[Python walkthrough](https://python.dseams.info/tutorials/incremental-rings-and-cages.md) also reports how many ring search sources and
cage affiliations were recomputed.
