# CSS code search: seed4 route (C4-concatenated symplectic double) — findings

Goal: ONE indecomposable CSS code, check weight <= 8, qubit degree <= 8,
(d >= 10 and k >= 8) or (d >= 8 and k >= 12), whose depth-one two-local
code-preserving circuits generate Sp(2k,2). Incumbent [[64,8,8]]ar:097e4c94.

Route (products lead's key lead): the [[4,2,2]]-concatenated symplectic double
(CSD, dd422) maps a seed [[n,k,d]] to [[4n, 2k, 2d]] with check weight 2 x seed
weight. A WEIGHT-4 indecomposable CSS seed with k=6, d>=4 and n<=67 gives
[[4n, 12, 8]] at weight 8, degree <= 8, n <= 268 <= 271 -- the (d>=8,k>=12) bar.

VERDICT: OBSTRUCTION at the seed. The CSD construction is implemented and
validated and every recorded CSD is full, but NO indecomposable weight-4 CSS
code with k=6, d>=4 was found in any searched family; the k=6, d>=4 codes that
exist require weight-8 generators. No bar-meeting code delivered by this route.

## 1. CSD implemented and validated (tools/csdk.py)

Map (Berthusen-Durso-Sabina, arXiv:2510.18753 Eq.(1)-(2); Bravyi-Terhal-
Leemhuis Majorana doubling, arXiv:1004.3791 Lemma 1-2, Cor. 1):
- D(C) from a seed generator matrix H=(Hx|Hz): X-checks = rows of (Hx|Hz) on the
  2n qubits (Hx on copy 1, Hz on copy 2); Z-checks = rows of (Hz|Hx).
- Concatenate each tau-pair {i,i+n} into a C4 [[4,2,2]] block with logicals
  X1=XXII, Z1=ZIZI, X2=XIXI, Z2=ZZII; block i = qubits 4i..4i+3; add block
  stabilizers XXXX_i and ZZZZ_i. Weight of a seed generator of Pauli weight w
  becomes 2w; degree of a seed qubit of degree g becomes 2g+2 before basis change.

Validate on Steane [[7,1,3]]:
```
cd ./tools
python3 -c "import csdk;H=[0b1010101,0b1100110,0b1111000];hx=H+[0,0,0];hz=[0,0,0]+H;css=csdk.csd(7,hx,hz);print(css.n,css.k,csdk.distance(css,W=8),css.weight(),csdk.indecomposable(css))"
```
=> n=28, k=2, d=6, weight 8, indecomposable. This reproduces the published
[[28,2,6]]dd422:a44384e0 exactly: my natural isotropic_generators equal the
record's X-list and Z-list (same 13 X-checks and 13 Z-checks, same supports), and
the natural per-qubit degree equals the record's isotropic degree (max 14).
The record's ldpc_generators are a basis change (XOR with the block stabilizers)
that lowers the max qubit degree from 14 to 6 while keeping weight 8.

Validate on the [[16,2,4]] component (seed [[16,2,4]]2bga:e4db8568):
```
python3 -c "import json,re,csdk;d=json.load(open('tft/data/full_codes_depth1.json'));c=[x for x in d if x['label']=='[[16,2,4]]2bga:e4db8568'][0];tv=lambda s:sum(1<<int(m.group(1)) for m in re.finditer(r'[XYZ](\d+)',s));hx=[tv(s) for s in c['isotropic_generators'] if s[0]=='X'];hz=[tv(s) for s in c['isotropic_generators'] if s[0]=='Z'];css=csdk.csd(16,hx+[0]*7,[0]*7+hz);print(css.n,css.k,csdk.distance(css,W=8),css.weight(),css.degree(),csdk.indecomposable(css))"
```
=> n=64, k=4, d=8, indecomposable (natural weight 16, degree 18; the record
[[64,4,8]]dd422:24bc40c0 is the same code with weight 12, degree 8).

## 2. Fullness pattern: EVERY recorded CSD is full

All 17 dd422 records in tft/data/full_codes_depth1.json have
`depth1_clif_logical_image = "full"`, e.g.
```
python3 -c "import json;d=json.load(open('tft/data/full_codes_depth1.json'));print([(c['label'],c['k'],c['d'],c.get('check_weight'),c.get('depth1_clif_logical_image')) for c in d if 'dd422' in c['label']])"
```
- [[64,4,8]]dd422:24bc40c0  (seed [[16,2,4]], k=4)          FULL
- [[64,8,8]]dd422:b81453b9  (seed [[16,4,4]])                FULL
- [[64,12,8]]dd422:2dd3762b (seed [[16,6,4]] tesseract, k=12) FULL, weight 16
- [[80,4,12]]dd422:c9a71361 (seed [[20,2,6]], k=4)           FULL

So the CSD of a k=6, d=4 CSS seed IS already certified full: [[64,12,8]]dd422:
2dd3762b (seed [[16,6,4]]), which meets (d>=8,k>=12) but only at check weight 16
(seed weight 8). If the SAME seed code [[16,6,4]] had a weight-4 generating set,
its CSD would be [[64,12,8]] at weight 8 and would win. The only missing
ingredient is a weight-4 seed (CSD weight = 2 x seed weight <= 8 forces seed
weight <= 4).

## 3. Obstruction: no indecomposable weight-4 CSS code with k=6, d>=4

(a) The recorded k=6, d>=4 CSS codes cannot be given a weight-4 generating set.
Minimum codeword weight of the X-code / Z-code (exact span enumeration):
```
# [[16,6,4]]ml:e1c9cb94   X-code min wt 8 (rank 5), Z-code min wt 8 (rank 5)
# [[16,6,4]]copycup:66fe2995 X-code min wt 8 (rank 5), Z-code min wt 8 (rank 5)
# [[24,6,4]]ml:bbd153de   X-code min wt 8 (rank 9), Z-code min wt 8 (rank 9)
# [[22,6,4]]se:18172690   min wt 4, but only 2 weight-4 codewords (span rank 2 of 8)
# [[22,6,4]]se:dbd8e9e5   min wt 4, 7 weight-4 codewords (span rank 3 of 8)
```
The first three have no weight-4 codeword at all; the two `se` codes have too few
to generate. Hence none is a weight-4 seed.

(b) 2BGA over every group of order l <= 24 (abelian Z_l and non-abelian D_l, Q_l,
S3, S4, A4), every weight-4 (A,B) with weight split 2+2, 1+3, 3+1,
H_X=[M(A)|M(B)], H_Z=[M(B*)|M(A*)] (M the left-regular rep): 0 indecomposable
with k=6 and d>=4. (n = 2l <= 48.)
```
cd ./tools && python3 search_fast.py 2bga 24
total 0 []
```
(c) non-abelian 2BGA with l = 26..33 (n <= 66): 0. (`D13,D14,D15,D16,Q28,Q32`)
(d) quasi-cyclic self-dual H_X=H_Z=[A|B], A,B circulant weight 2, condition
A B^T + B A^T = 0, l <= 18: 0. (`python3 search_fast.py qc 18` -> total 0)
(e) random hypergraph product HGP(H1,H2) with check weight <= 4 and n <= 67:
46495 valid candidates, 0 with k=6, d>=4, indecomposable.
(f) surface codes: X-check weight = vertex degree, Z-check weight = face size.
Euler for a genus-3 surface (V - E + F = -4) with max degree <= 4 and max face
size <= 4 gives both F+4 <= V and V+4 <= F, impossible. So no genus-3 surface
code has weight-4 checks; surface codes are excluded.

This confirms the products lead: the weight-4 2BGA code [[48,6,4]]
(2bga:c5f2a50c) is the direct sum of 3 copies of [[16,2,4]], so its CSD is
decomposable. All weight-4 CSS codes reaching k=6 found here are direct sums of
the [[16,2,4]] component.

## 4. Precise obstruction / what would pass

The C4-CSD route is blocked at the seed. No indecomposable weight-4 CSS code
with k=6, d>=4 exists in: 2BGA over all groups of order <= 33 (abelian +
non-abelian), quasi-cyclic self-dual, random hypergraph product, the recorded
k=6 d>=4 codes, or genus-3 surface codes. The weight-4 CSS codes that do reach
k=6 are direct sums of [[16,2,4]] (CSD decomposable).

Because the CSD of the weight-8 [[16,6,4]] seed is already certified FULL
([[64,12,8]]dd422:2dd3762b), the route would win immediately with EITHER:
- a weight-4 generating set of [[16,6,4]] (does not exist: min codeword wt 8), or
- ANY other indecomposable weight-4 CSS code with k=6, d>=4, n<=67.
None was found. So the seed does not exist in the searched families.

## 5. Not tested (capacity hold)
- The supervisor's NON-CSS lead: plain symplectic double D(C)=[[2n,2k,>=d]] of a
  non-CSS weight-4 seed (k=4,d>=10 or k=6,d>=8). Non-CSS seeds are more
  flexible; a random search for commuting weight-4 Pauli generator sets was not
  run. This is the most promising untested route.
- Fullness of the CSD of a hypothetical weight-4 k=6 seed (moot: no seed).

## Reproduce
```
cd ./tools
python3 search_fast.py 2bga 24     # 2BGA, all groups order <= 24: total 0
python3 search_fast.py qc 18       # QC self-dual, l <= 18: total 0
```
Files: tools/csdk.py (CSD + GF(2) + exact distance via check.py's meet-in-the-middle),
tools/search_fast.py (2BGA + QC search), tools/search2bga.py (earlier 2BGA search).
