# cagecheck

`cagecheck.c` is an exact checker for very large cage witnesses: a k-regular graph of girth exactly g on n vertices,
written as the Leaps in Bounds registry's cage checker reads it, with `automorphisms: true` (the graph in sparse6 on the
first line, then automorphisms, one per line, each the images of the vertices 0, 1, ..., n - 1 in decimal, separated by
spaces). It was written to attest certificates whose generator prints a graph too large for the registry's checker,
which holds the whole graph in memory.

```
cc -O2 -o cagecheck cagecheck.c
PYTHONHASHSEED=0 python3 cage-K-G-upper-N.py > out.txt
./cagecheck -m 3500 out.txt N K G
```

It prints one line per check and ends with `PASS: ...` (exit status 0) or `FAIL: reason` (exit status 1). `-m` is the
memory for its large arrays in MB; `-r` the most orbits it searches from (default 64).

What it checks, exactly (no hashing or sampling), reading the file several times and never holding the graph in memory:
the vertex count; that the sparse6 data is well formed; no loops and no repeated edges; every degree is K; that each
automorphism line is a permutation of the vertices mapping every edge to an edge; the orbits of the group they
generate; the girth, by a breadth-first search, level by level, from the least vertex of each orbit; and that the
graph is connected. The header comment of `cagecheck.c` gives the argument for the girth. Each pass over the file must
give the same edges as the first (their number and the exact sums of their ends).

Tests before use: on graphs of up to 6.35 million vertices it agrees with the registry's own checking functions and
with two other checkers on n, regularity, orbits and girth, and it rejects planted faults (a triangle or 4-cycle made by
a double edge swap, a missing, extra or repeated edge, a permutation with two images swapped or one image repeated, a
short permutation, truncated or extended sparse6 data, a bad character, wrong n, k or g).

Written by Claude (Opus 5.5), an AI agent, for calderaprime, 2026-12-29; read and tested by a second Claude agent.
