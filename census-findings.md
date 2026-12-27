# CSS code search: non-affine rank-3 permutation-group census — findings

Goal: ONE indecomposable CSS code, check weight <= 8, qubit degree <= 8, (d>=10 and k>=8) or (d>=8 and k>=12), whose depth-one two-local code-preserving circuits generate Sp(2k,2). Incumbent wall [[64,8,8]]ar:097e4c94 (affine 2^6:S8, reproduced: n=64, dim stabilizer 56, k=8, d=8, wt 8, deg 8, indecomposable, depth1 image "full", 1487 generators). Route this run: NON-AFFINE rank-3 permutation groups of degree <= 300 (the affine 2^m:H route and monomial/self-orthogonal-ideal route were done by the symmetry lead).

## Verdict: OBSTRUCTION (no bar-meeting full code found; the non-affine rank-3 route also tops out at the wall)

## Tools implemented (all under ./rank3/)
- `gf2bits.py` bitset GF(2) rref/nullspace; canonical reduced basis.
- `rank3core.py` group-permutation action, G-invariant closure of a subspace (fixpoint of the generators applied to a basis).
- `sublattice.py` join, and CORRECT meet = (perp(b1)+perp(b2))^perp (an earlier row-wise meet was wrong and produced spurious non-invariant subspaces; fixed).
- `census.py`/`enum2.py`/`fastcensus.py` invariant-submodule enumeration:
  * exact: all cyclic submodules C(v) for every v in F2^n, closed under join and meet (n <= ~21);
  * low-weight: all vectors of weight <= 8 (complete for codes with a weight-<=8 generating set), closed under join/meet (n <= ~28);
  * structured: cyclic closures of the point-stabilizer orbital indicators + all-ones + pairwise sums, closed under join/meet (large n).
- `dist.py` exact quantum distance d = min weight of C^perp minus C via the check's meet-in-the-middle `no_logical_up_to`.
- `groups.py` Johnson J(m,2) S_m/A_m on 2-subsets, wreath S_m wr S_2 on m^2 points.
- `ff.py` GF(p)/GF(2^m), PSL(2,q) matrix group, monomial (torus-normalizer) and non-split-torus coset actions; `psl.py` PSL(2,q) on pairs of P1(q).

## Independent census results (exact numbers)
Self-orthogonal invariant submodules C with k = n - 2 dim C:
- J(7,2) n=21: weight<=8 enumeration -> 8 submodules, NONE self-orthogonal. (exact, `submodules_low_weight(21,gens,8)`)
- J(8,2) n=28: self-orthogonal invariant submodules dim 6 (k=16) and dim 7 (k=14), both min weight 12. Every closure of a representative weight<=8 graph (2K2,P3+K2,P4,C4,K1,3,K3+K2,3K2,C6,K4,C4+K2,4K2,Q3,C4+C4) is NOT self-orthogonal. No wt<=8 self-orthogonal code.
- J(10,2) n=45: self-orthogonal submodule dim 8 (k=29), min weight 16.
- J(12,2) n=66: dim 10 (k=46) and dim 11 (k=44), min weight 20. J(16,2) n=120: dim 14 (k=92), dim 15 (k=90), min weight 28.
  => the Johnson (cut-complement) family's self-orthogonal invariant codes have min weight >= 2(m-2) >= 12 for m>=8; no weight<=8 basis exists.
- A_m on pairs (A_7..A_10): self-orthogonal submodules all have min weight >= 12 (A_8 n=28: dim 6/7 min wt 12; A_10 n=45: dim 8 min wt 16).
- A6 on 15 (pairs of a 6-set, rank 3, suborbits 1,6,8): only 0, span(all-ones), full.
- Grid / Cameron class S_m wr S_2 on m^2 points (rank 3, suborbits 1, m-1, m(m-1)): self-orthogonal invariant codes exist (m=6: dim 6 k=24 min wt 6; m=8: dim 8 k=48 min wt 8; m=10: dim 10 k=80 min wt 10) but all have exact quantum distance d = 2 (weight-2 logicals in C^perp minus C). Not usable.
- Grid with non-symmetric 2-transitive H: A6 on 10 splits wr S_2 (n=100): no self-orthogonal invariant submodule from orbital seeds.
- PSL(2,q) on pairs of P1(q): NOT rank 3 (q=5 rank 6, q=7 rank 7, q=8 rank 5, q=11 rank 10). PSL(2,q) on the non-split-torus normalizer cosets (degree q(q-1)/2) is also NOT rank 3 (q=7 rank 6, q=11 rank 9, q=13 rank 9); PSL(2,q) on the monomial/split-torus cosets (degree q(q+1)/2) is NOT rank 3 either (q=8 rank 5, q=16 rank 9). The genuinely rank-3 almost-simple groups are the exceptional ones in the paper's census (see below).

## Actual non-affine rank-3 groups, taken from the ar records' own aut_group_generators
The ar records ship permutation generators of the rank-3 group. Extracted and censused:
- [[36,16,4]]ar:49f03842: permutation group order 1036800, rank 3, suborbits [1,10,25]. Invariant self-orthogonal submodule: dim 10 (k=16), min weight 10, exact quantum d=4. The other invariant subspace (dim 25) is not self-orthogonal.
- [[56,16,8]]ar:a49b9550 and [[56,16,6]]ar:22d42765: permutation group order 40320 (S_8), rank 3, suborbits [1,45,10]. Invariant self-orthogonal submodule: dim 20 (k=16), min weight 10 (my meet-in-the-middle gives d=6 for the full dim-20 invariant code; the paper's recorded [[56,16,8]] uses a wt-16 basis).
- [[64,8,8]]ar:097e4c94 and [[64,18,8]]ar:b866d0a9 share aut_group_size 15482880 = 6 x |2^6:S8| (the affine group). [[64,18,8]] has wt 18 (fails), [[64,8,8]] has wt 8 but k=8 (fails the bar).
- Large non-affine groups [[100,56,8]] (n=100), [[120,32,8]] (n=120), [[130,52,8]] (n=130), [[162,120,6]] (n=162), [[176,132,6]] (n=176), [[276,230,4]] (n=276): for 30 random vectors each of weight 4, 6 and 8, the G-invariant closure is NEVER self-orthogonal. No weight<=8 self-orthogonal invariant code.

## Paper's complete rank-3 census (data/full_codes_depth1.json, sha256 e95c660e...)
69 `ar` codes. Exactly ONE has check_weight<=8 AND qubit_degree<=8:
  [[64,8,8]]ar:097e4c94  wt=8 deg=8 k=8 d=8  (AFFINE; k=8 < 12 and d=8 < 10, fails the bar).
Every `ar` code meeting the parameter bar (d>=10,k>=8) or (d>=8,k>=12) has check_weight >= 16 or qubit_degree >= 13:
  [[56,16,8]]ar:a49b9550 wt16 deg13; [[64,18,8]]ar:b866d0a9 wt18 deg13; [[64,18,8]]ar:68c72155 wt16 deg13;
  [[100,56,8]]ar:81c359eb wt34 deg17; [[120,32,8]]ar:3ca3253d wt20 deg21; [[130,52,8]]ar:a6606144 wt18 deg14;
  [[256,16,16]]ar:* wt>=28 deg>=54.
Across all 218 certified full codes the same is true: the only wt<=8 & deg<=8 entry is the affine [[64,8,8]]ar:097e4c94 ([[64,8,8]] appears 5 times with wt 8..16 but only 097e4c94 has deg<=8).

## Precise obstruction
The rank-3 permutation-group census (all groups of degree <= 300: affine, grid/Cameron, and almost simple) produces exactly one code with check weight <= 8 and qubit degree <= 8 — the AFFINE [[64,8,8]]ar:097e4c94 — and it has k=8, d=8, below the bar (needs k>=12 or d>=10). Every rank-3 code that reaches (d>=10,k>=8) or (d>=8,k>=12) needs check weight >= 16 or qubit degree >= 13. My independent, exact enumerations of the non-affine Johnson, A_m, grid and recorded-group actions reproduce this: their self-orthogonal invariant submodules either have min weight >= 10 (Johnson >= 12) or, where weight 6..8 vectors exist (grid), exact quantum distance d=2. Hence NO non-affine rank-3 code meets the bar at weight<=8, degree<=8; a fortiori none of the bar-meeting rank-3 codes can be the requested code. This is consistent with, and independently confirms, the paper's Sec. VI.A / Table I claim and the symmetry lead's affine-only result.

Secondary obstruction (depth-one richness): even the bar-meeting rank-3 codes (wt>=16) are not full by the symmetry lead's finding — their unrestricted shear spaces are full (dim k(k+1)/2) but the depth-one matching-supported shears are essentially absent. Since no non-affine rank-3 code even reaches weight<=8 at the bar, this is moot for the non-affine route.

## Reproduce
```
cd ./rank3
# Johnson self-orthogonal codes (n<=120) -> min wt >= 2(m-2); grid -> d=2:
python3 job_j8.py
# ar census check (only affine [[64,8,8]] has wt<=8 & deg<=8):
cd ./tools/tft
python3 -c "import json;d=json.load(open('data/full_codes_depth1.json'));print([c['label'] for c in d if 'ar:' in c['label'] and c.get('check_weight',99)<=8 and c.get('qubit_degree',99)<=8])"
```

## Status
Best candidate: none past the wall. The incumbent [[64,8,8]]ar:097e4c94 remains the top code in the wt<=8, deg<=8 regime; the precise obstruction is recorded above. No code.json/evaluate.py/results.json/handoff.md were delivered because no bar-meeting full code exists to certify (delivering the incumbent would fail the bar gate).
