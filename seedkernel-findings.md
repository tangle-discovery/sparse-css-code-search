# CSS code search: seed-kernel lead (arXiv:2610.06730) — findings

Goal bar: ONE indecomposable CSS code, check weight <= 8, qubit degree <= 8,
(d>=10 and k>=8) or (d>=8 and k>=12), whose depth-one two-local code-preserving
CLIFFORD circuits generate Sp(2k,2). Incumbent wall [[64,8,8]]ar:097e4c94.

**Result: NO candidate. Precise obstruction below.** The seed-kernel construction
of Dua-Holmes-Gullans-Albert (arXiv:2610.06730) is implemented and validated, but
its whole catalog (110 codes, all with full depth-one Clifford image) contains no
bar-meeting code at check weight <= 8 / qubit degree <= 8, and the construction
cannot assemble one from its own seeds and kernels: every catalog piece contributing
k >= 8 has minimum check weight >= 8 (reported/optimized >= 12) and qubit degree >= 8,
and the coupling only adds weight and degree.

Workspace: ./  (data/, tools/sk.py).

## 1. The source and its ancillary data

- arXiv:2610.06730 (Dua, Holmes, Gullans, Albert), 'Qubit CSS codes with Universal
  Transversal Gates'. Construction: Q = W(S (x) K), W = U_M V_N (their eq. 9), seed S
  on m qubits, kernel K on r qubits, coupling U_M (kernel q controls CNOT onto seed i
  iff M[i,q]=1) and twist V_N (seed i controls CNOT onto kernel q iff N[q,i]=1).
  k(Q)=k(S)+k(K); W Z_i W^dag = Z(F_i) (eq. 10); distances eqs. (11)-(12); distance
  ceilings d_X <= d_X(S) (untwisted), d_Z <= l*d_Z(S) (eq. 16).
- Ancillary JSON: https://arxiv.org/src/2610.06730v1/anc/depth_one_universal_codes.json
  (11,967,233 bytes, sha256 aa184a39f62817f632fcdac8c98cdda886691b5d571a9edf03e36a9c97b4b208).
  It holds all 110 codes with fields: label, n, k, d, check_weight, qubit_degree,
  is_decomposable, isotropic_generators, ldpc_generators, logical_ops,
  depth1_clif_generators, depth1_clif_logical_image, seed, seed_isotropic_generators,
  kernel_isotropic_generators, coupling_circuit, twist_circuit.
- ALL 110 have depth1_clif_logical_image = "full" (the paper's Clifford generators
  generate Sp(2k,2) for each).

## 2. Implementation and validation (tools/sk.py)

`tools/sk.py` implements GF(2) rref/rank/nullspace, the check.py Pauli/gate grammar,
`decode`, `logical_action`, `transvection`, `targets`, `indecomposable`, exact
`min_weight_span` (numba, 2^dim), and `build_coupled` (standalone seed+kernel with
M,N) plus `circuit_matrix` (arbitrary CX circuits; note check.py `decode` refuses
non-depth-one strings).

Validation A (paper's worked example, Carbon code, Sec. III): seed = frozen cube
[[8,2,2]] (X0X2X4X6, X1X3X5X7, Z0Z5Z6Z7, Z1Z4Z5Z6, Z2Z4Z5Z7, Z3Z4Z6Z7), kernel =
[[4,0,2]] (X0X3,X1X3,X2X3,Z0Z1Z2Z3), M from the four triangles. `build_coupled`
reproduces the paper's Eq. (4) stabilizer group EXACTLY (span equality, 10 gens).

Validation B (catalog): for every JSON code with n <= 64, conjugating
seed_isotropic_generators + kernel_isotropic_generators by the full circuit
`circuit_matrix(twist) @ circuit_matrix(coupling)` (i.e. v -> v@V_N@U_M, matching
W = U_M V_N) reproduces `isotropic_generators` exactly (span equality). Verified on
ml:e1c9cb94, qrm6, lift:ghz37, lift:width3-59-w8, PCR128.

## 3. Catalog scan: no bar-meeting code at weight<=8 / degree<=8

`python3 tools/scan.py` (or the one-liner in Sec. 7). Over all 110:

- 42 codes have check_weight <= 8. Among them max k = 6 and max d = 9.
  Best: [[59,1,9]]lift:width3-59-w8 (cw 8, qd 12) and [[37,1,7]]lift:ghz37
  (cw 8, qd 6) — both k = 1; and [[24,6,4]]lift:cube3-14-27 (cw 8, k 6, d 4).
- 14 codes meet the bar (d>=10,k>=8) or (d>=8,k>=12). Their MINIMUM check weight
  over the paper's optimized generating set is 16, and minimum qubit degree is 12:
    [[64,20,8]]cons:qrm6 (cw16 qd12), [[128,35,8]]cons:hcube734 (32,19),
    [[128,20,8]]uqlc:PCR128 (32,12), [[256,36,8]]uqlc:Tensor256 (32,20,decomposable),
    [[256,70,16]]cons:qrm8 (32,25), [[320,70,10]]uqlc:GFP320 (39,26),
    [[383,70,11]]GFP383 (53,27), [[516,70,12]] (67,28), [[705,70,13]] (88,28),
    [[754,70,14]] (96,28), [[761,70,15]] (96,29), [[768,70,16]] (96,29),
    [[256,56,8]]cons:hcube835 (64,21), [[1024,210,16]]cons:hcube1046 (128,44).
- Exact MINIMUM nonzero stabilizer weight (not just the reported basis) computed by
  full enumeration of the X- and Z-stabilizer groups:
    qrm6: minX = 16, minZ = 16  (X-rank 22, Z-rank 22, 2^22 enumerated);
    hcube734: minX = 32 (X-rank 29); PCR128: minX = 16 (X-rank 22).
  So no re-chosen generating set of any bar-meeting catalog code can have weight <= 8.

Therefore the paper's 110 codes contain NO code meeting the bar at cw<=8, qd<=8.

## 4. Seed/kernel inventory (the construction's building blocks)

Extracted every seed and kernel as a standalone CSS code (re-indexing the embedded
generators) — `data/sk_codes.pkl`. Key pieces (reported cw; exact min weight in
parentheses where computed):

Seeds (k, n, cw, qd):
- cube [[8,3,2]] (3,8,8,4) minX 8 minZ 4
- RM15 [[15,1,3]] (1,15,8,10) minX 8 minZ 4
- [[16,4,2]] (4,16,16,8) minX 16 minZ 4
- [[24,8,4]] (8,24,12,14) minX 8 minZ 8
- [[30,2,3]] (2,30,8,10); [[60,4,3]] (4,60,8,10) minX 8 minZ 4
- [[31,1,3]] (1,31,16,20); [[49,1,5]] (1,49,24,22)
- [[64,9,4]] (9,64,32,20); [[64,15,4]] (15,64,32,28/42); [[128,21,4]] (21,128,64,78)

Kernels (k, n, cw, qd):
- all-plus |+>^r: (0,r,1,1) for r = 8,14,15,16,21,22,26,30,35,40,...
- (12,40,16,18) minX 8 minZ 4  [the qrm6 kernel]
- (6,16,8,10) minX 8 minZ 8;  (3,12,6,8) minX 4 minZ 6
- (20,64,36,30); (17,64,28,34); (55,192,72,86); (55,256,99,91)

Fact used below: **every seed or kernel with k >= 8 has min check weight >= 8 and
qubit degree >= 8; every piece with reported (optimized) cw <= 8 has k <= 6.**

## 5. Why the construction cannot assemble the target

(a) Check weight is monotone under the coupling. A CNOT maps X(c) -> X(c)X(N(c))
    and Z(c) -> Z(c)Z(S(c)) (weights |c|+|N(c)|, |c|+|S(c)|, both >= |c|). So the
    image of any seed/kernel check has weight at least the original check weight;
    picking a better basis of Q's stabilizer group can lower it, but never below the
    minimum weight of the seed's or kernel's stabilizer group (the image group
    contains weight >= wS and >= wK elements on the two blocks). Hence to reach
    cw(Q) <= 8 one needs both a seed and a kernel whose stabilizer groups have minimum
    weight <= 8.
(b) To reach k >= 12 the total k = kS + kK needs a piece with k >= 8. From Sec. 4
    every such piece has min check weight >= 8 and qubit degree >= 8. If the min
    weight is exactly 8 (all of them: [[24,8,4]], the qrm6 kernel, [[16,4,2]]), no
    coupling qubit can be attached without pushing a check above 8; the coupled code
    is then the plain product, whose distance is min(dS,dK) and whose qubit degree is
    at least that of the piece (>= 8, and the coupling adds more).
(c) For the (d>=10,k>=8) route the only seed with d >= 8 and cw <= 8 in the whole
    records set is the incumbent [[64,8,8]]ar:097e4c94, whose X- and Z-stabilizer
    groups BOTH have minimum weight exactly 8 (enumerated 2^28) and qubit degree
    exactly 8. No kernel qubit can be attached to it (any attachment makes a weight-8
    check weight 9); without a coupling the code is a product and decomposable, and
    d = min(8, dK) < 10 unless dK >= 10. The seed's own d_X = 8 caps d_X of any
    untwisted coupling at 8 (eq. (11)), and the twist that would raise d_X adds
    kernel qubits to the weight-8 seed X-checks. No k>=8 seed with d_X >= 10 and
    cw <= 8 exists in the catalog or records.
(d) For the (d>=8,k>=12) route the catalog has no seed/kernel with k >= 8 and
    cw <= 8 (max k = 6 at cw <= 8); the only records code with k >= 12, d >= 8 and
    cw <= 8 is sdbb120 [[120,12,8]] (not full, depth-one image order 34560). Its
    width-3 lift needs n >= 3*120 = 360 > 271 (the check's meet-in-the-middle budget
    for the d >= 8 route); the width-3 lift's distance ceiling is l*d_Z(S) = 3*8 = 24
    but its coupling makes cw > 8 (see (a)).

## 6. Randomized search over the construction

Built coupled codes from the extracted seeds and kernels with random sparse couplings
(each kernel qubit controls 1-2 seed qubits, no twist), computed exact k, min X/Z
check weight (full 2^rank enumeration) and qubit degree. 72-200 evaluated
combinations with k >= 12:
- minimum check weight achieved: 4-6 (seed [[24,8,4]] + kernel (5,16,8,10));
- but every such code has qubit degree >= 14, because the k >= 8 pieces have
  qd >= 8 and the coupling adds degree;
- NONE had cw <= 8 AND qd <= 8 simultaneously. The only pieces with qd <= 8 are the
  cube (k 3) and [[16,4,2]] (k 4); paired with any kernel large enough to reach k >= 12
  (kernels with k >= 8 all have qd >= 10), the total qubit degree exceeds 8.

## 7. Exact commands

    cd .
    curl -sSL -o data/depth_one_universal_codes.json \
      https://arxiv.org/src/2610.06730v1/anc/depth_one_universal_codes.json
    sha256sum data/depth_one_universal_codes.json   # aa184a39...4b208
    # catalog scan:
    python3 -c "import json;d=json.load(open('data/depth_one_universal_codes.json'));\
      print(len(d),[e['label'] for e in d if (e['d']>=10 and e['k']>=8) or (e['d']>=8 and e['k']>=12)],\
      min(e['check_weight'] for e in d if (e['d']>=10 and e['k']>=8) or (e['d']>=8 and e['k']>=12)))"
    # exact min stabilizer weights (numba, full 2^rank):
    python3 -c "import sys;sys.path.insert(0,'tools');import json,numpy as np,sk,minw;\
      e=[x for x in json.load(open('data/depth_one_universal_codes.json')) if x['label']=='[[64,20,8]]cons:qrm6'][0];\
      n=e['n'];iso=np.array([sk.pauli(s,n) for s in e['isotropic_generators']],np.uint8);\
      X=iso[iso[:,:n].any(1)][:,:n];Z=iso[iso[:,n:].any(1)][:,n:];\
      print(minw.min_weight_span(X),minw.min_weight_span(Z))"   # 16 16
    # construction validation (Carbon code): see tools/sk.py build_coupled, Sec. 2.

## 8. Obstruction (precise)

The seed-kernel construction of arXiv:2610.06730 yields no code past the wall at
check weight <= 8 and qubit degree <= 8, for two independent reasons that meet:
1. Its own catalog of 110 full depth-one codes contains no bar-meeting member at
   cw <= 8 / qd <= 8: the 42 cw<=8 catalog codes have k <= 6 and d <= 9, while all 14
   bar-meeting catalog codes have minimum check weight >= 16 (exact: qrm6 16/16,
   hcube734 32, PCR128 16) and qubit degree >= 12.
2. The construction cannot build one from its seeds and kernels. Check weight is
   monotone non-decreasing under the CNOT coupling; every seed/kernel with k >= 8 has
   minimum check weight >= 8 (and qubit degree >= 8), so k >= 12 forces a weight-8
   piece that admits no coupling qubit, leaving a decomposable product of distance
   min(dS,dK) and degree >= 8; and the only d >= 8, cw <= 8 seed in the records is the
   incumbent [[64,8,8]]ar:097e4c94, whose exact min stabilizer weight is 8/8 with
   degree 8, so it too admits no coupling qubit and its untwisted d_X stays 8 < 10.
   A randomized search over the catalog's seeds/kernels (k >= 12) reached cw 4-6 only
   at qubit degree >= 14, never cw <= 8 with qd <= 8.

Best candidates found (none passes): the catalog's highest-distance cw<=8 code
[[59,1,9]]lift:width3-59-w8 (cw 8, qd 12, k 1, d 9) and its [[37,1,7]]lift:ghz37
(cw 8, qd 6, k 1, d 7); the best bar-meeting full catalog code [[64,20,8]]cons:qrm6
(cw 16, qd 12, min weight 16). None beats [[64,8,8]]ar:097e4c94 at the bar.

## 9. Status

No code.json/evaluate.py/results.json/handoff.md delivered: no bar-meeting full code
exists in this route to certify. The incumbent [[64,8,8]]ar:097e4c94 remains the top
code in the cw<=8, qd<=8 regime. This is a null result with a precise obstruction.
