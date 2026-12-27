# CSS code search: lift-findings

Best candidate / obstruction for the LIFT route past the incumbent wall [[64,8,8]]ar:097e4c94.

## Toolchain (all in ./tools/)
- `csslib.py` GF(2) linalg, Pauli/gate parser, CSS Code, exact distance (check.py's
  meet-in-the-middle), indecomposable(), valid shear space, M_Z=Xlog S Xlog^T / M_X=Zlog T Zlog^T.
- `gf2bits.py` bitset GF(2) nullspace (for n=128 systems).
- `liftcss.py` group-algebra Z_2 lift of a CSS code: H~_X H~_Z^T = 0 in F2[Z_2].
- `bbsearch.py` bivariate-bicycle search; `dd422.py` C4-concatenated symplectic double;
  `hgp.py` hypergraph product.
- Data: `tools/tft` (cloned, full_codes_depth1.json sha256 e95c66...fba1e).

## Reproduced baseline
`python3` on incumbent [[64,8,8]]ar:097e4c94: n=64, k=8, wt=8, deg=8, indecomposable,
**d=8 exact**. Unrestricted Z- and X-shear spaces both dim 36 = k(k+1)/2 (full), consistent
with the toolkit page.

## Route 1 - QUASI-CYCLIC / GROUP-ALGEBRA LIFT  (main negative result)
Z_2 lift of the incumbent (28x64 H_X, H_Z, self-dual; solve H~_X H~_Z^T=0 in F2[Z_2]).
- Solution space dim 126; generic lifts are free: rank H~_X=rank H~_Z=56, so
  **[[128,16,d]]**, row weight 8, qubit degree 8, indecomposable, **d=8 exact**
  (MITM search up to weight 9). This satisfies the parameter bar (d>=8, k=16>=12).
- **Fullness fails to certify.** The *unrestricted* shear spaces of the lift are full
  (M_Z(V)=M_X(V)=136=k(k+1)/2), but the **depth-one (matching-supported) shears do not exist**
  for nontrivial lifts:
  - Of the 555 pure-CZ depth-one matchings of the base, b=0 (the trivial, decomposable
    lift C(+)C) makes 40/60 tested matchings valid; **0 of 400 random nontrivial lifts
    b != 0** make even one base matching valid.
  - The lift's only permutation automorphism is tau:(k,s)->(k,1-s); its matching M_tau
    has a 1-dimensional shear space. 120 random perfect matchings and 120 random cross
    matchings (k,0)-(phi(k),1) give 0 valid shears.
  - The 2 base permutation-automorphism generators lift only for b=0; 0/150 random
    nontrivial b lift them.
- Same negative result for Z_2 lifts of [[32,4,6]]ml:237fee9e, [[24,8,4]]ml:6457a562,
  [[16,6,4]]ml:e1c9cb94: nontrivial lifts never preserve the base depth-one matchings.
Conclusion: the free group-algebra lift scales k but destroys the very matchings that
made the base full; no nontrivial full lift of these codes exists by this route.

## Route 2 - HYPERGRAPH PRODUCT
HGP(H1,H2): n=n1 n2+m1 m2, k=k1 k2+k1^T k2^T, d=min(d1,d2,d1^T,d2^T). Actual check
weight = maxrow(H1)+maxcol(H2) (each X-check row sums a row of H1 and a column of H2).
For k>=12 and d>=8 the shortest classical pair is Golay [24,12,8] x repetition [8,1,8]:
n = 24*8 + 12*7 = **276 > 271**, refused by the check's meet-in-the-middle budget
(n>271 for the d>=8 route). Smaller pairs (k1=3,k2=4: n>=331; k1=2,k2=6: n>=314) are worse.
No HGP code fits n<=271 with d>=8, weight<=8, degree<=8, k>=12.

## Route 3 - SYMPLECTIC DOUBLE (dd422)
`dd422.py` reproduces the published map: concat(Steane [7,1,3]) = [[28,2,6]] weight 8,
matches [[28,2,6]]dd422:a44384e0 (d=6). Map: seed weight w -> doubled weight 2w; k->2k; d->2d.
For doubled weight<=8 need **seed weight<=4**; for k>=12 need seed k>=6; for d>=8 need seed d>=4.
- Weight-4 bivariate-bicycle seeds with k>=6 exist (random search, e.g. l=6,m=4 etc.) but
  **all are decomposable** (0 indecomposable among 400k random weight-4 BB candidates), so
  their doubles are decomposable too.
- HGP seeds with weight<=4, k>=6, degree<=8, indecomposable: none found (0/40000 random).
- No valid seed found => route blocked at the seed stage.

## Independent candidates found (parameters satisfied, fullness NOT certified)
1. **[[128,16,8]]** Z_2 lift of [[64,8,8]] (above): wt 8, deg 8, indecomposable, d=8 exact,
   unrestricted shear spaces 136/136, but no depth-one matching shears.
2. **[[120,12,8]]** self-dual bivariate-bicycle code, l=10, m=6,
   A={x^5 y, x^8 y^4, x^9 y, x^9 y^2}, B={y^5, x^6 y, x^7, x^7 y^4} (monomials x^i y^j):
   n=120, k=12, wt 8, deg 8, indecomposable, d=8 exact. Unrestricted shear spaces 78/78.
   The only valid matchings are the 72 reversal folds (s1=s2=-1); their Z- and X-shear
   spaces span only **6** of 78 - identical to the gross144 obstruction, so not full.

## Obstruction summary
Every full code in the census with check weight<=8 and qubit degree<=8 tops out at
[[64,8,8]]; the parameter-reaching codes sdbb120/gross144/sdbb160 are provably not full
(gross: shear spaces span 6 of 78). The three lift routes above either destroy the
depth-one matchings (group-algebra lift), exceed the distance-search budget (HGP n>=276),
or have no admissible seed (symplectic double, seed weight<=4 & k>=6 is always decomposable).
No indecomposable CSS code with wt<=8, deg<=8, (d>=10,k>=8) or (d>=8,k>=12) and certified
full Sp(2k,2) was found.
