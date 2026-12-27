# Block-circulant (mcr-like) GB lead — findings

Goal: ONE indecomposable CSS code, check weight <= 8, qubit degree <= 8, (d>=10 and k>=8) or (d>=8 and k>=12),
whose depth-one two-local code-preserving circuits generate Sp(2k,2). Incumbent wall [[64,8,8]]ar:097e4c94.

**Result: NO candidate. Precise obstruction below.** The mcr-like family is exactly the *Maximal Cube Root* (MCR)
GB family; every MCR code that meets the bar has check weight >= 12 (and every weight-8 MCR code with k>=8 is
decomposable), and every block-circulant 2BGA code that meets the bar (weight <= 8, degree <= 8) has a depth-one
logical image far from Sp(2k,2).

Workspace: ./  (tools/tft cloned from valbert4/two-fold-transversal @a049b30).

## 1. Reverse-engineered construction = MCR (Davenport-Blue-Chuang, arXiv:2606.05044)

The two certified full codes cons:mcr54 and cons:mcr66 are *Maximal Cube Root* generalized-bicycle codes.
With R_l = F2[x]/(x^l-1), f | x^l - 1, fhat = (x^l-1)/f, S = R_l/<fhat>:

    H_X = ( circ(p f) | circ(q f) ),   H_Z = ( circ(q f)^T | circ(p f)^T ),
    l odd; every irreducible factor of fhat has even degree;
    q invertible in S;  r = p q^{-1}  satisfies  r^2 + r + 1 = 0 in S.

Then n = 2 l and k = 2 deg f. (zoo / arXiv:2606.05044 Def. 5.1, eq. (1)-(2).)

Verified against the recorded data (`analyze_mcr.py`, `gb.py`):
cons:mcr54 (ell=27, f=x+1, p=1, q=x^25+x^22+x^21+x^19+x^18+x^16+x^13+x^12+x^10+x^7+x^4+x^3+x+1)
reproduces the recorded ldpc_generators' X- and Z-rowspaces exactly; k=2, rx=rz=26, GB row weight 20
(recorded minimal generating weight 16). The 6-block-of-9 structure is the factorization 27 = 3*9.

Fullness mechanism (Sec. V-VI): transversal H,S + block-separable multiplier automorphisms (psi_{x^j},
j with r(x^j)=r or r^{-1}) + fold-transversal CX/S gates + their block-fold matchings.
cons:mcr54 has 1840 recorded depth-one generators; their logical image has order exactly 720 = |Sp(4,2)|,
computed independently (`logical_group.py`: parse each generator with check.py `decode`, map with check.py
`logical_action`, close under multiplication). Same for cons:mcr66 (205 generators -> 720).

## 2. MCR cannot reach weight <= 8 at k >= 8

(a) k = 2 deg f, and **deg f is always odd**: f must contain every odd-degree irreducible factor of x^l-1
(x+1 always, and odd-degree irreducibles occur in even-size orbits: the two degree-3 factors of order 7,
the six degree-5 factors of order 31, ...). Sum of odd degrees is odd, even-degree factors add an even amount,
so deg f is odd and **k = 2 deg f = 2 mod 4**. Hence k=8 and k=12 are impossible in MCR; the smallest k>=8 is k=14.

(b) Check weight of a GB code = min over a=fs with gcd(s,fhat)=1 of wt(fs)+wt(qfs) (a single generator generates
the cyclic submodule; the code's checks are its shifts). Searched every MCR triple (l odd < 150, all valid f,
all cube-root sign choices, s weight <= 3-4), `mcr_lw.py`, `mcr_final.py`:
  - k=14: no triple with weight <= 8.
  - k=18: weight <= 8 only at l=27 (n=54, w=4) and l=81 (n=162, w=8); all **decomposable**, exact d = 2 and d = 5
    (`dist_k18b.py`, check.py no_logical_up_to).
  - k=22: weight <= 8 only at l=121 (n=242); decomposable.
  - l=7,9,11: only trivial (k=0) codes.
Paper's own exact low-weight-generator values: [[66,6,8]] w=12, [[90,10,10]] w<=18, [[110,10,10]] w<=16,
[[102,18,d<=12]] w<=22. Independent recomputation here (`final_verify.py`): [[66,6,8]] min weight 12 (indecomp),
[[90,10,10]] min weight 22 (s weight <= 3, indecomp).
=> No MCR code has check weight <= 8 and (k>=8 with d>=10) or (k>=12 with d>=8); every weight<=8 MCR code with
k>=8 is decomposable.

## 3. Generalization: block-circulant 2BGA over Z_g x Z_L

A,B block-circulant = A,B in the group algebra F2[Z_g x Z_L]; H_X=[A|B], H_Z=[B^T|A^T], weight = wt(a)+wt(b),
degree = wt(a)+wt(b) too (regular representation: each qubit in wt(a) X-checks and wt(b) Z-checks).
Searched wt(a)+wt(b) <= 8 over all abelian Z_g x Z_L with g*L <= 85 (`search2bga3.py`, exact distance with
check.py no_logical_up_to). Parameter-meeting block-circulant codes are rare; the known ones are:
  [[90,14,9]] (Z_3 x Z_15), [[120,8,12]]cons:sdbb120, [[144,12,12]]cons:gross144, [[160,8,16]]cons:sdbb160.
All are **not full**:
  - [[90,14,9]]: no valid single-pair shear, 0/2000 random matchings valid, code-preserving translations give
    logical image order 45 (symmetry-findings). Independently, the affine block-structured matchings of its
    Z_3 x Z_15 symmetry number 552 but every one has M_Z = L_X S L_X^T = 0 (trivial logical action); 0 cross-fold
    matchings valid (`bb90_full.py`). Depth-one image is trivial. |Sp(28,2)| is enormous.
  - sdbb120 image order 34560, sdbb160 49152, gross144 460800 (recorded depth1_clif_logical_image);
    |Sp(16,2)|, |Sp(24,2)| are astronomically larger.

## 4. Fullness-test calibration

Method: for a self-dual code C, a depth-one Z-shear S (symmetric, matching off-diagonal, C S subset C) acts on
logicals as M_Z(S) = L_X S L_X^T. If span{M_Z(S)} = Sym(k) (and likewise the X-shears), the 3k-1 transvections
T_{f_i}, T_{e_i}, T_{e_i+e_{i+1}} are all realized, so the depth-one group is Sp(2k,2).
Calibration: cons:mcr54's recorded pure Z-shear generators span exactly k(k+1)/2 = 3; the method reproduces
fullness. For [[90,14,9]] the same construction spans 0.

## 5. Obstruction (precise)

The mcr-like = block-circulant GB family splits into two regimes and neither yields the target:
  (i) Codes with the MCR cube-root automorphism structure needed for fullness. MCR forces k = 2 mod 4 (so no
      k=8, k=12) and forces check weight >= 12 once k >= 8 (smallest admissible k=14; all weight<=8 MCR codes
      with k>=8 are decomposable with d<=5).
  (ii) Weight-8 block-circulant 2BGA codes that meet the bar ([[90,14,9]], sdbb120, gross144, sdbb160). These
      have too few valid depth-one matchings: their depth-one logical images are trivial or of order <= 460800,
      versus |Sp(2k,2)| = 2^{k^2} prod(4^i-1).
The two requirements - low check weight (<=8) and a rich block-fold automorphism/fold structure - are in direct
tension in this family: the cube-root condition that supplies the depth-one generators forces the defining
polynomials qf to be dense. No indecomposable CSS code with check weight <= 8, qubit degree <= 8,
(d>=10,k>=8) or (d>=8,k>=12), and full depth-one Sp(2k,2) was found in the block-circulant GB family.

## 6. Exact commands

    cd .
    python3 analyze_mcr.py            # cons:mcr54/mcr66 block structure, Z/X check weights
    python3 aut.py                    # translation/block-shift automorphisms; mcr54 cyclic shift preserves
    python3 logical_group.py          # 1840/205 recorded generators -> Sp(4,2) order 720 (calibration)
    python3 mcr_lw.py                 # MCR k=14,18,... weight<=8 search over l<100
    python3 mcr_final.py              # MCR k=14,18,22 weight<=8 over l<150 + indecomposability
    python3 dist_k18b.py              # exact d for the weight-8 k=18 MCR codes (decomposable, d=2,5)
    python3 final_verify.py           # [[66,6,8]] w=12 indecomp; [[90,10,10]] GB wt 30; k=18 l=81 decomposable
    python3 search2bga3.py            # wt<=8 2BGA over Z_g x Z_L, k>=8, exact d: no bar-meeting code
    python3 bb90_full.py              # [[90,14,9]] structured matchings: M_Z span 0, not full

References: arXiv:2606.05044 (MCR), arXiv:2608.05688v2 Sec. VI.A/Table I (bar), tools/tft/data/full_codes_depth1.json
(sha256 e95c66...fba1e), tools/tft/data/ldpc_codes_depth1.json.
