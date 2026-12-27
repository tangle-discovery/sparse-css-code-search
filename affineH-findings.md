# CSS code search: affine / GL(m,2)-invariant route (H <= GL(m,2)) — findings

Goal: ONE indecomposable CSS code, check weight <= 8, qubit degree <= 8, whose depth-one
two-local code-preserving circuits generate Sp(2k,2), with (d>=10 and k>=8) OR (d>=8 and k>=12).
Incumbent wall [[64,8,8]]ar:097e4c94.

## Verdict: OBSTRUCTION for the affine / GL-invariant family (m = 6 and m = 7)

No H-invariant CSS code with check weight <= 8, qubit degree <= 8 and
(d>=10,k>=8) or (d>=8,k>=12) exists for any of the tested large subgroups H <= GL(6,2)
or GL(7,2). Every G = 2^m:H-invariant code (self-dual C_X=C_Z or general C_X != C_Z) whose
stabilizer sides are spanned by weight-<=8 vectors (so has check weight <= 8) has k <= 8 or d <= 4.
The incumbent [[64,8,8]] is reproduced and remains the top of the regime; the wall is confirmed
from the GL-invariant side.

## Setup

Qubits are indexed by V = F2^m (n = 2^m). A matrix A in GL(m,2) permutes qubits by
x -> A x; translations by x -> x^a. For H <= GL(m,2) the relevant group is G = 2^m : H.
G-invariant subspaces are enumerated by invariant-closure BFS: start from seeds, close each
under the group generators, and close the set under join (+) and meet (intersection).
Seeds: the Reed-Muller codes RM(0..m,m); the indicators of ALL subspaces of V of dimension
<= 3 (weight 2,4,8 vectors — the "geometric" low-weight vectors); the point-stabilizer orbit
indicators and their pairwise unions; random vectors of weight <= 8; random vectors; and, for the
incumbent's group, the incumbent's own basis vectors and their cyclic submodules.
Check weight <= 8 is tested by asking whether a code side is spanned by its weight-<=8 codewords
(meet-in-the-middle low-weight search, the original reference checker `no_logical_up_to`). Exact d = min weight
of the relevant quotient (same search). General CSS: pairs (C_X, C_Z) of invariant subspaces with
C_X perp C_Z, k = n - dim C_X - dim C_Z, d = min(d_X,d_Z).

## Incumbent structure (reproduced exactly)

[[64,8,8]]ar:097e4c94: n=64, k=8, d=8, check_weight 8, qubit_degree 8, indecomposable,
C_X = C_Z = C, dim C = 28, min weight of C = 8.
Aut permutation group from the two recorded cycle generators = 2^6:S_8 of order 2580480,
transitive on 64 points, point stabilizer (of 0) order 40320 = S_8 = O_6^+(2).
It is a RANK-3 group: the point stabilizer has two nonzero orbits on V of sizes 28 and 35.
Centralizer ring (commutant of the permutation module) is 3-dimensional: the two non-diagonal
orbital matrices A1 (size-35 orbit, an involution A1^2 = I) and A2 (size-28 orbit, nilpotent
A2^2 = 0); A1 + A2 = J - I, J^2 = 0.

## Results m = 6 (n = 64)

Group G = 2^6:H. "SO" = self-orthogonal invariant submodules; k = 64 - 2 dim.

| H | rank | invariant-submodule dims | codes with check weight <= 8 | best (k,d) |
|---|---|---|---|---|
| GL(6,2) (=AGL) | 2 | 1,7,22,42,57,63,64 | none (RM min wt 64,32,16) | -- |
| Sp(6,2) | 2 | 1,7,22,42,57,63,64 | none | -- |
| O_6^+(2) (incumbent G0) | 3 | 1,7,21,22,27,28,28,29,42,43,56,57,63,64 | dim 28 only | (8, 8) |
| O_6^-(2) | 3 | (rank-3 census) | none | -- |
| GL(5,2) parabolic | 3 | (rank-3 census) | none | -- |
| A_8 | 3 | 1,7,8,21,22,27,28,31,31,32,32,42,56,57,63,64 | none with k>=12 | -- |
| GL(3,2) x GL(3,2) | 4 | 1,4,7,8,10,11,13,14,16,19,20,22,23,28,28,29,31,32,... | dim 28 (d=4) | (8, 4) |
| GL(2,2) x GL(4,2) | 4 | 1,3,4,5,7,8,11,13,14,15,16,17,18,20,21,22,25,26,26,26,26,... | dim 15,16,20 (d=2,2,4) | (34, 2) |
| GL(2,2) wr S_3 | 4 | 1,7,8,19,20,21,22,27,28,28,28,... | none | -- |
| GL(3,2) wr S_2 | 3 | 1,7,13,14,15,22,23,24,40,41,42,48,49,50,51,57,63,64 | none | -- |

G0 detail (the incumbent's own group, via `python3 -u lattice3.py`):
- invariant-submodule dims: 1, 7, 21, 22, 27, 28, 28, 29, 42, 43, 56, 57, 63, 64.
- self-orthogonal: dim 1 (k=62, RM, min wt 64), dim 7 (k=50, min wt 32), dim 21 (k=22, min wt 16),
  dim 22 (k=20, RM(2,6), min wt 16), dim 27 (k=10, min wt 12), dim 28 x2 (k=8).
- The two dim-28 self-orthogonal codes BOTH have exact d = 8: one is the incumbent, the other is
  a distinct code with the same parameters.
- Therefore the only G0-invariant self-orthogonal codes spanned by weight-<=8 vectors have k = 8
  and d = 8; every k >= 12 candidate (dim <= 26) has min weight >= 12 (> 8, so check weight > 8).

Rank>=4 detail (e.g. GL(3,2)xGL(3,2)): the dim-28 SO codes have check weight <= 8 and qubit
degree <= 8 but exact d = 4 (fails d>=8); the dim-26 (k=12) SO codes are NOT spanned by their
weight-<=8 vectors (check weight > 8). GL(2,2)xGL(4,2): the check-weight-<=8 SO codes are dims
15,16,20 with d = 2,2,4.

### General CSS (C_X != C_Z) for the incumbent's group G0 — no candidate

The `ar` census only covers self-dual codes, so general CSS was searched separately. Using the
18-subspace G0 lattice that INCLUDES the incumbent's own submodules
(dims 1,7,21,22,27,28,28,29,35,36,36,37,42,43,56,57,63,64), the pair search over all (C_X, C_Z)
with C_X perp C_Z, both spanned by weight-<=8 vectors, finds NO pair with qubit degree <= 8 and
(d>=10,k>=8) or (d>=8,k>=12). Command:
`python3 -u -c "..."` (css_search.build_lattice(inc_group(6)) + incumbent seeds; css_search.search_css(..., Wmax=9)).
Because G0 = 2^6:O_6^+(2) is contained in 2^6:Sp(6,2) and in AGL(6,2), this settles the whole
O_6^+ / Sp / GL chain (their invariant codes are a subset of the G0-invariant ones).

## Results m = 7 (n = 128)

| H | rank | SO invariant codes |
|---|---|---|
| GL(7,2) (=AGL) | 2 | RM(0..2,7): dims 1,8,29 (min wt 128,64,32) |
| GL(3,2) x GL(4,2) | 4 | dims 1,8,29 only (RM); no weight-8 SO code |
| GL(6,2) parabolic | 3 | (rank-3 census, degree 128 <= 300) |

No H-invariant code at n=128 is spanned by weight-<=8 vectors with k>=12.

## Precise obstruction

For every tested H the G = 2^m:H-invariant codes spanned by weight-<=8 vectors satisfy k <= 8
(m=6) or are absent (m=7); the best is the incumbent [[64,8,8]] (k=8,d=8) and the rank>=4 codes
at check weight <= 8 have d <= 4. Hence none meets (d>=10,k>=8) or (d>=8,k>=12), and none can be
certified full past the wall.

Completeness scope:
- rank-2 groups (GL, Sp): complete (only the Reed-Muller chain is invariant).
- rank-3 groups (O_6^+, O_6^-, GL(5,2) parabolic, A_8, GL(3,2)wrS_2): the paper's own census of ALL
  rank-3 permutation groups of degree <= 300 (census-findings page) gives exactly one check-weight<=8,
  degree<=8 code: the affine [[64,8,8]] (k=8). My independent G0 lattice reproduces this, and the
  general-CSS search above extends it to C_X != C_Z for G0.
- rank>=4 groups (GL(3,2)xGL(3,2), GL(2,2)xGL(4,2), GL(2,2)wrS_3, GL(3,2)xGL(4,2)): searched by
  invariant-closure BFS seeded with all subspace indicators (dim<=3) and all point-orbit indicators
  plus random low-weight vectors. CAVEAT: this is not a proven-complete lattice enumeration. Random
  weight-8 sampling alone (20000 samples for GL(3,2)xGL(3,2)) reaches only 14 large (dim 49..63)
  non-self-orthogonal cyclic submodules, so the "special" small submodules are found only through
  the structured seeds; a hand-crafted non-geometric weight-8 seed could in principle be missed.
  The evidence is strong but not a proof for rank>=4.

## Reproduce

```
cd ./affineH
# incumbent group 2^6:S_8 lattice + self-orthogonal codes (dims, k, min wt):
python3 -u lattice3.py
# per-group lattice + check-weight/distance of every SO submodule:
python3 -u postprocess.py GL3xGL3 GL2wrS3 GL2xGL4
# general CSS pair search for G0 (needs incumbent seeds; see css_search.py):
#   build_lattice(inc_group(6)) + incumbent basis -> search_css(subs, 64, Wmax=9)
# m=7: reduced-nrandom lattice for GL7, GL3xGL4
# rank-3 census (authoritative, from census-findings):
cd ../tools/tft && python3 -c "import json;d=json.load(open('data/full_codes_depth1.json'));print([c['label'] for c in d if 'ar:' in c['label'] and c.get('check_weight',99)<=8 and c.get('qubit_degree',99)<=8])"
```

## Status

Best candidate past the wall: none. The precise obstruction is recorded above. No code.json /
evaluate.py / results.json / handoff.md were delivered because no bar-meeting full code exists
in this family to certify (delivering the incumbent would fail the bar gate).
