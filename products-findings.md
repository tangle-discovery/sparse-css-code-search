# CSS code search: products / structured-lift findings

Goal: ONE indecomposable CSS code, check weight <= 8, qubit degree <= 8, (d>=10 & k>=8) OR
(d>=8 & k>=12), whose depth-one two-local code-preserving circuits generate Sp(2k,2).
Incumbent wall [[64,8,8]]ar:097e4c94.

Toolchain (rebuilt in ./products/, all reuse the original reference checker):
`gl.py` (CSS code, exact MITM distance, logical basis, valid Z/X-shear space), `util.py`,
`hgp.py`, `generallift.py` (edge-twist Z_2 lift), `mcsd.py` / `twisted_csd.py` (C4-concatenated
symplectic double), `gbcore.py` / `twobga.py` (generalized / bivariate bicycle).

## Reproduced incumbent (control)
`python3 test_inc.py`: [[64,8,8]]ar:097e4c94 n=64 k=8 wt=8 deg=8 indecomposable, **d=8 exact**.
`python3 an_inc.py`: its 1487 recorded depth-one generators are all code-preserving and full
(orbit of e1 = 65535 = 2^16-1). Valid matchings: 95 pure CZ, 95 pure cz, 200 permutation
involutions. Unrestricted Z-/X-shear logical-image dims 36/36 = k(k+1)/2.

## Attack 1+2 - HYPERGRAPH PRODUCT / lifted product: NO DIAGONAL SHEAR SYMMETRY
The actual HGP check weight is maxrow(H1)+maxcol(H2) (each X-check row (i,b) sums a row of H1
and a column of H2), and qubit degree = colweight(H1,a)+colweight(H2,b).

Fullness test on small HGPs (unrestricted valid Z/X-shear logical-image dim, vs k(k+1)/2):
- `python3 test_hgp.py` HGP(H422,H422) n=20 k=4 wt3 deg4 DECOMPOSABLE -> Z 0/10, X 0/10.
- `python3 test_hgp2.py` HGP(He8,H422) n=40 k=8 wt9 deg10 dec -> Z 2/36, X 0/36;
  HGP(He8,He8) n=80 k=16 wt12 deg16 **INDECOMPOSABLE** -> Z **7/136**, X **0/136**.
  (H422 = [4,2,2] parity check; He8 = [8,4,4] extended-Hamming self-dual parity check.)
Conclusion: HGP codes have essentially trivial depth-one diagonal shear symmetry, so they are
not full. The lifted product generalises HGP, so the same obstruction applies.
Parameter feasibility (independent): d>=8 needs d1,d2>=8 (Griesmer). With k1*k2>=12 the
smallest n over Griesmer-optimal pairs is Golay[24,12,8] x rep[8,1,8]: n = 24*8+12*7 = 276 > 271
(check weight 8+2=10 > 8 anyway); k1=3,k2=4 gives n>=331. So HGP also cannot fit n<=271.

## Attack 3 - STRUCTURED / GENERAL GROUP-ALGEBRA Z_2 LIFTS: MATCHINGS DESTROYED
`generallift.py`: variables s[i,j] per (generator row, column); self-orthogonality constraint
sum_{j in supp_i cap supp_i'} (s[i,j]+s[i',j]) = 0. 224 vars, 155 constraints, rank 132,
nullspace dim 92. b-shift (s[i,j]=b_j) is a solution but is a gauge twist of C(x)R = C(+)C, so
**always decomposable**.
`python3 genlift_search.py`: 12/30 random solutions indecomposable, rank 56, k=16.
`python3 scan_lifts.py`: 1500 random solutions -> 740 INDECOMPOSABLE lifts, each with rank 56,
k=16, self-orthogonal, raw-generator check weight 8 and degree 8, d=8 exact (n=128).
**Every one of the 740 preserves ZERO base matchings** (same-sector and cross-sector, all 95 CZ +
95 cz + 200 perm tested). The only valid depth-one Z-matching is the vertical R-action
tau:(j,0)<->(j,1); with the transversal diagonal S its logical Z-shear image has dim 2 of 136.
So no structured/general Z_2 lift of [[64,8,8]] is full. (Same negative result already recorded
by the lift study for random lifts.)

## Attack 4 - CONCATENATION / SYMPLECTIC DOUBLE
Concatenation lift (QRM/Holmes): the map [[n,k,d]]->[[n*n_i,k,d*d_i]] multiplies check weight by
the inner code's X-logical weight. The smallest self-dual doubly-even inner code is Steane
[[7,1,3]] (X-logical weight 3); weight<=8 therefore needs outer check weight <= 2, but no full
code with weight <= 4 has k>=6 (the only weight<=4 full codes are [[10,2,3]] and [[16,2,4]], k=2).
=> concatenation lift cannot meet weight<=8.

C4-concatenated symplectic double (dd422, lift study Route 3): map [[n,k,d]]->[[4n,2k,2d]],
check weight = 2 * w_seed. Reconstructed and validated in `mcsd.py`:
- `python3 mcsd.py`: Steane [7,1,3] -> [[28,2,6]] (matches dd422:a44384e0); C4=[[4,2,2]] -> [[16,4,4]].
To reach the bar we need an INDECOMPOSABLE weight-4 CSS seed with k>=6, d>=4, n<=67
(4n<=268<=271, wt 2*4=8, k 2*6=12, d 2*4=8).
Search results (all weight-4, k>=6, d>=4):
- `python3 gb_search.py` generalized bicycle l<=33: 1152 seeds found, n=48, k=6, d=4, wt4 deg4,
  **ALL decomposable**. `python3 decompose.py` shows each = 3 copies of an indecomposable
  [[16,2,4]] weight-4 code (n=16, k=2, d=4). `python3 gb_search2.py` l=24..33 with an
  indecomposable filter: 0 found.
- `python3 bga2_search.py` bivariate bicycle over Z_l x Z_m (lm<=33): 0 indecomposable.
- `python3 search_seed3.py` (self-dual) and `python3 search_wt4b.py` (random weight-4 CSS,
  Hz enumerated from weight-4 vectors of ker Hx) for n<=52: 0 indecomposable with k>=6, d>=4.
- Genus argument: a weight-4 surface code (checks = vertices and faces of a quadrangulation, all
degree 4) has V-E+F = 0, i.e. genus 1, so its k = 2 always. Weight-4 surface codes are toric.
Twisted CSD attempt (`twisted_csd.py`): using a genuine automorphism tau_4 of the GB seed that
3-cycles the three [[16,2,4]] components as the ZX-duality. `python3 test_twist3.py` / `dbg_twist.py`:
the result is still [[192,12,8]] with **3 components of 64 qubits** - the twist does not couple
the blocks. So the decomposable seed yields a decomposable CSD.
=> No admissible weight-4 seed was found; the symplectic-double route is blocked at the seed.

## Candidates meeting the parameter bar (NOT full)
- [[128,16,8]] general Z_2 lift of [[64,8,8]]: n=128, k=16, wt8, deg8, indecomposable, d=8 exact,
  unrestricted shear spaces 136/136, but only the 1-dim vertical matching survives (depth-one
  Z-shear dim 2 of 136) -> NOT full.
- [[192,12,8]] C4-CSD of the weight-4 GB seed: n=192, k=12, wt8, deg10, d>=8, but decomposable.

## Obstruction summary
No indecomposable CSS code with wt<=8, deg<=8, (d>=10,k>=8) or (d>=8,k>=12) and certified full
Sp(2k,2) was found. The precise obstruction for the products / structured-lift routes is:
1. HGP / lifted product: depth-one diagonal shear image is 0 (X) and <=7/136 (Z) - no full codes.
   Parameters also cannot fit n<=271 at weight<=8.
2. General group-algebra Z_2 lifts of [[64,8,8]]: all 740 sampled indecomposable lifts preserve
   ZERO base matchings; only the 1-dim R-action matching remains -> not full. b-shift keeps
   matchings but is always C(+)C (decomposable).
3. Symplectic double (dd422): needs an indecomposable weight-4 CSS seed with k>=6, d>=4, n<=67;
   every weight-4 k=6 d=4 seed found is 3x[[16,2,4]] (decomposable), and weight-4 surface codes
   are always toric (k=2). Concatenation lift multiplies weight by >=2-3, exceeding 8.

Reproduce: `cd ./products && python3 test_inc.py`,
`python3 an_inc.py`, `python3 test_hgp2.py`, `python3 genlift_search.py`, `python3 scan_lifts.py`,
`python3 mcsd.py`, `python3 gb_search.py`, `python3 search_seed3.py`.
