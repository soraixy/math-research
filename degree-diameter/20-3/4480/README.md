# A 4,480-vertex graph of maximum degree 20 and diameter 3

This repository gives an explicit simple undirected graph proving **N(20,3) ≥ 4,480**, where N(d,k) is the largest possible order with maximum degree at most d and diameter at most k.

| Property | Value |
|---|---:|
| Vertices | 4,480 |
| Edges | 44,720 |
| Vertices of degree 19 | 160 |
| Vertices of degree 20 | 4,320 |
| Diameter | 3 |

Every vertex has eccentricity 3. The numbers of ordered vertex pairs at distances 0, 1, 2 and 3 are 4,480; 89,440; 1,483,200; and 18,493,280, respectively. The witness is the original graph, with no regularizing edges. It is a lower bound, not a statement that 4,480 is optimal or that the witness has been accepted by a registry.

## Reproduce and verify

Run from the repository directory with Python 3.10 or later (standard library only, no network):

```sh
python3 -B verify.py
```

On Windows, `py -3 -B verify.py` also works. The program separately decodes [graph.s6](graph.s6) ([sparse6 specification](https://users.cecs.anu.edu.au/~bdm/data/formats.txt)) and rebuilds the labelled graph from [chart.json](chart.json), checks that the edge sets are identical, and checks the degree counts. Starting with each vertex's closed neighborhood, twice replace each set by its union with the corresponding sets at its adjacent vertices. These two rounds give the exact closed balls of radii 2 and 3. The radius-2 balls are proper and the radius-3 balls each contain all vertices.

Add `--export edges.txt` to write a new edge list, starting with the number of vertices and edges, then one ordered pair `u v` with `u < v` per line, sorted lexicographically in integer order. The program refuses to overwrite an existing file. The sparse6 SHA-256 is `7d19065f5bf080059771418ba966666f69d7844cb77301893e705a1a7febb5ac`; the canonical integer edge list uses LF and has SHA-256 `65a72d162f06e4901f9c9648ead0e8b3325190aefccb224499d3b3c074b40f68`. The manifest records the exact repository files.

## How the graph is defined

Start with a 70-vertex controller with five ports per vertex, including ten semi-edges. Replace each controller vertex u by a copy of GF(4)³. Encode GF(4) elements 0, 1, a, 1+a as 0, 1, 2, 3, with a²=a+1; label (u,x) by 64u+16x₀+4x₁+x₂. Each port matrix Q is a map onto GF(4)². Each arc record gives its endpoint blocks and port indices, a 2×2 matrix A, an exponent h (`frobenius`, either 0 or 1) and a translation b (zero here). Include the unordered pair (u,x),(v,y) exactly when the corresponding arc satisfies

```text
Q_(v,j) y = A (Q_(u,i) x)^(2^h) + b
```

where the power acts componentwise. Take the union of these pairs, removing loops and duplicates. A port can supply at most four neighbors per point; the five ports thus give maximum degree at most 20. The supplied chart and checked diameter complete the certificate without repeating the construction search.

## Provenance and disclosure

The labelled controller is recovered from the deposited 1,890-vertex GF(3) graph in Rishabh Rajiv, [*Four new lower bounds for the degree-diameter problem from chart lifts and an extension of the split Cayley hexagon H(9)*](https://doi.org/10.5281/zenodo.24762305), §2.1, December 2026. All 170 ordinary controller edges, ten semi-edges and 350 port incidences agree with the recovered controller. The changes are to the fibre field, the port directions and the semilinear quotient maps. The controller is not a new contribution of this construction. The setting builds on [Ryosuke Mizuno's route-chart lifts](https://arxiv.org/abs/2606.15860) and related [work by K. Hashimoto](https://doi.org/10.5281/zenodo.24732729). See [NOTICE.md](NOTICE.md) for attribution and licensing scope.

AI assisted construction, analysis, software and verification. Verification by programs and AI reviewers is not human peer review.
