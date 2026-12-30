# cage-witnesses

Witness graphs for upper bounds on cage orders n(k, g), the fewest vertices of a k-regular graph of girth g. These files are too large for the [Leaps in Bounds](https://leapsinbounds.org) registry's 500 kB evidence limit. The registry's certificates link to them at a fixed commit, with each file's SHA-256.

## Files

Each file is a graph in [sparse6](https://users.cecs.anu.edu.au/~bdm/data/formats.txt) format, compressed with `gzip -n -9`.

| File | Graph | Vertices | SHA-256 of the `.gz` file |
|---|---|---|---|
| `cage-11-10-upper-236196.s6.gz` | 11-regular, girth 10: the double cover of `k11_g9_n118098.s6` | 236196 | `d60c93fa1db39380d54fa97ccdd272cf0782e5f51f06f90a7fec6e82a6c4f6d5` |

## Construction

Each graph is the bipartite double cover (the tensor product with K_2) of a k-regular graph of girth 9 from S. Taghiyev, *Regular graphs of girth 9: certificates for k = 6, ..., 20*, Zenodo, version of 10 November 2026, [doi:10.5281/zenodo.24114698](https://doi.org/10.5281/zenodo.24114698). Vertex v of the base graph on n vertices becomes v and v + n, and each base edge uv becomes the edges u(v + n) and (u + n)v.

The double cover of a graph is bipartite. Its girth is the least of the graph's even cycle lengths and twice its odd ones. A graph of girth 9 has no even cycle shorter than 10 and no odd cycle shorter than 9, so its cover has girth at least 10. The cover has girth exactly 10 when the graph has a 10-cycle, which gives n(k, 10) ≤ 2 n(k, 9).

## Checks

- **Base graphs:** each was downloaded from the Zenodo record. Its MD5 matches the checksum Zenodo lists, and its SHA-256 matches the registry's attested certificate for that graph (`cage-k-9-upper-n`).
- **Encoding:** each cover was decoded again with the registry's sparse6 decoder and gives exactly the intended edge set.
- **Family checker:** each cover passes the registry's own check, `cage_check_witness` in [`scripts/certificates/families/cage.py`](https://github.com/daniel-munro/leaps-in-bounds/blob/main/scripts/certificates/families/cage.py). It checks the vertex count, k-regularity, and girth exactly 10 by a breadth-first search from every vertex.

The covers were built and checked by Claude Opus 5.5, an AI agent, for calderaprime.

## Checker for graphs too large to hold in memory

[`cagecheck/cagecheck.c`](cagecheck/) checks exactly, reading the file in passes, that a cage witness printed by a generator is a k-regular graph of girth g on n vertices. It is the checker named in the attested certificates for (10,13), (10,14), (8,15) and (8,16). It is our own program and doesn't derive from Taghiyev's deposit.

## License

The base graphs are © S. Taghiyev, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The covers here are adapted from them and are also released under CC BY 4.0. If you use them, credit Taghiyev's deposit above as well as this repository.
