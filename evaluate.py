#!/usr/bin/env python3
"""Evaluator for CSS codes: n, k, exact distance, check weight, qubit degree, and
whether the depth-one two-local code-preserving generators generate Sp(2k,2).

Usage: python3 evaluate.py <record.json>
Reads a repository-schema record (n, isotropic_generators, logical_ops,
ldpc_generators, depth1_clif_generators; other fields optional) and prints as its
last stdout line one JSON object {n,k,d,check_weight,qubit_degree,full}.
Uses only Python 3 with numpy (no network, no GAP/Sage).

Fullness certificate: (i) every generator's logical action is symplectic;
(ii) if "words" is present, they are checked to give the 3k-1 transvections and
the transvections are orbit-transitive; otherwise (iii) Hering test D: the logical
group is transitive on F_2^{2k}\\{0}, its commutant is the scalars (absolutely
irreducible), and it has a nonidentity generator g with rank(g-I) < k.
"""
import json
import math
import os
import re
import sys
import time

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "4")
import numpy as np


# ------------------------------------------------------------------ GF(2) algebra
def mm2(a, b):
    p = np.asarray(a, np.float32) @ np.asarray(b, np.float32)
    return (p.astype(np.int64) & 1).astype(np.uint8)


def rref(m):
    r = (np.array(m, dtype=np.uint8) & 1).copy()
    if r.ndim == 1:
        r = r.reshape(1, -1)
    rows, cols = r.shape
    piv, i = [], 0
    for c in range(cols):
        if i >= rows:
            break
        nz = np.nonzero(r[i:, c])[0]
        if nz.size == 0:
            continue
        j = i + nz[0]
        if j != i:
            r[[i, j]] = r[[j, i]]
        hit = np.nonzero(r[:, c])[0]
        hit = hit[hit != i]
        if hit.size:
            r[hit] ^= r[i]
        piv.append(c)
        i += 1
    return r[:i], piv


def rank(m):
    return 0 if len(m) == 0 else rref(m)[0].shape[0]


def residues(v, r, piv):
    w = (np.atleast_2d(np.array(v, dtype=np.uint8)) & 1).copy()
    for i, c in enumerate(piv):
        hit = w[:, c] == 1
        if hit.any():
            w[hit] ^= r[i]
    return w


def omega(n):
    o = np.zeros((2 * n, 2 * n), np.uint8)
    o[:n, n:] = np.eye(n, dtype=np.uint8)
    o[n:, :n] = np.eye(n, dtype=np.uint8)
    return o


def symp(u, v, n):
    return mm2(mm2(np.atleast_2d(u), omega(n)), np.atleast_2d(v).T)


PAULI = re.compile(r"([XYZ])(\d+)")
TOK = re.compile(r"S(\d+)|V(\d+)|CZ<(\d+),(\d+)>|cz<(\d+),(\d+)>|CX<(\d+),(\d+)>|H(\d+)|(\^)|\((\d+(?:,\d+)*)\)")


def pauli(s, n):
    v = np.zeros(2 * n, np.uint8)
    used = 0
    for m in PAULI.finditer(s):
        used += len(m.group(0))
        q = int(m.group(2))
        if q >= n:
            raise ValueError("qubit out of range")
        if m.group(1) in "XY":
            v[q] ^= 1
        if m.group(1) in "ZY":
            v[n + q] ^= 1
    if used != len(s.replace(" ", "")) or used == 0:
        raise ValueError("unparsed Pauli")
    return v


def decode(s, n):
    g = np.eye(2 * n, dtype=np.uint8)
    pairs, cycles, used = [], [], 0
    for m in TOK.finditer(s or ""):
        used += len(m.group(0))
        ints = [int(x) for x in m.groups() if x is not None and x != "^" and "," not in x]
        if any(q >= n for q in ints):
            return None, "qubit out of range"
        if m.group(1) is not None:
            q = int(m.group(1)); g[:, n + q] ^= g[:, q]
        elif m.group(2) is not None:
            q = int(m.group(2)); g[:, q] ^= g[:, n + q]
        elif m.group(3) is not None:
            i, j = int(m.group(3)), int(m.group(4))
            if i == j:
                g[:, n + i] ^= g[:, i]
            else:
                ci, cj = g[:, i].copy(), g[:, j].copy()
                g[:, n + j] ^= ci; g[:, n + i] ^= cj
                pairs.append((min(i, j), max(i, j)))
        elif m.group(5) is not None:
            i, j = int(m.group(5)), int(m.group(6))
            if i == j:
                g[:, i] ^= g[:, n + i]
            else:
                zi, zj = g[:, n + i].copy(), g[:, n + j].copy()
                g[:, j] ^= zi; g[:, i] ^= zj
                pairs.append((min(i, j), max(i, j)))
        elif m.group(7) is not None:
            i, j = int(m.group(7)), int(m.group(8))
            if i == j:
                return None, "CX on one qubit"
            g[:, j] ^= g[:, i]; g[:, n + i] ^= g[:, n + j]
            pairs.append((min(i, j), max(i, j)))
        elif m.group(9) is not None:
            q = int(m.group(9)); g[:, [q, n + q]] = g[:, [n + q, q]]
        elif m.group(11) is not None:
            cyc = [int(x) for x in m.group(11).split(",")]
            if any(q >= n for q in cyc) or len(set(cyc)) != len(cyc):
                return None, "bad cycle"
            if len(cyc) > 2:
                return None, "cycle not a single SWAP"
            if len(cyc) == 2:
                cycles.append(cyc)
                pairs.append((min(cyc), max(cyc)))
    if used != len((s or "").replace(" ", "")):
        return None, "unparsed tokens"
    partner = {}
    for a, b in set(pairs):
        for q, o in ((a, b), (b, a)):
            if partner.setdefault(q, o) != o:
                return None, "qubit in two pairs"
    if cycles:
        p = list(range(n))
        for a, b in cycles:
            p[a], p[b] = b, a
        h = g.copy()
        for i in range(n):
            h[:, p[i]] = g[:, i]
            h[:, n + p[i]] = g[:, n + i]
        g = h
    return g, None


class Code:
    def __init__(self, rec):
        n = self.n = int(rec["n"])
        iso = [pauli(s, n) for s in rec["isotropic_generators"]]
        self.S = np.array(iso, np.uint8).reshape(-1, 2 * n)
        for v in iso:
            if v[:n].any() and v[n:].any():
                raise ValueError("not CSS")
        if rank(self.S) != len(iso):
            raise ValueError("dependent")
        if symp(self.S, self.S, n).any():
            raise ValueError("not commuting")
        self.k = n - len(iso)
        self.Sr, self.Sp = rref(self.S)

    def in_stab(self, rows):
        return ~residues(rows, self.Sr, self.Sp).any(axis=1)


def basis_from(code, ops, ordered):
    n, k = code.n, code.k
    L = np.array([pauli(s, n) for s in ops], np.uint8).reshape(-1, 2 * n)
    if L.shape[0] != 2 * k:
        raise ValueError("logical count")
    if symp(L, code.S, n).any():
        raise ValueError("anticommutes")
    if ordered:
        if not np.array_equal(symp(L, L, n), omega(k)):
            raise ValueError("not symplectic")
        return L
    pool, es, fs = [r.copy() for r in L], [], []
    while pool:
        e = pool.pop(0)
        j = next(i for i, w in enumerate(pool) if symp(e, w, n)[0, 0])
        f = pool.pop(j)
        pool = [(w ^ (symp(w, f, n)[0, 0] * e) ^ (symp(w, e, n)[0, 0] * f)) & 1 for w in pool]
        es.append(e); fs.append(f)
    return np.array(es + fs, np.uint8)


def logical_action(code, B, g):
    n, k = code.n, code.k
    if not np.array_equal(mm2(mm2(g, omega(n)), g.T), omega(n)):
        return None
    if not code.in_stab(mm2(code.S, g)).all():
        return None
    w = mm2(B, g)
    lam = np.concatenate([symp(w, B[k:], n), symp(w, B[:k], n)], axis=1).astype(np.uint8)
    if not code.in_stab((w ^ mm2(lam, B)) & 1).all():
        return None
    if not np.array_equal(mm2(mm2(lam, omega(k)), lam.T), omega(k)):
        return None
    return lam


def transvection(t, k):
    t = np.asarray(t, np.uint8).reshape(1, -1)
    return (np.eye(2 * k, dtype=np.uint8) ^ mm2(mm2(omega(k), t.T), t)) & 1


def targets(k):
    out = {}
    for i in range(k):
        e = np.zeros(2 * k, np.uint8); e[i] = 1; out[f"e{i+1}"] = e
        f = np.zeros(2 * k, np.uint8); f[k + i] = 1; out[f"f{i+1}"] = f
    for i in range(k - 1):
        v = np.zeros(2 * k, np.uint8); v[i] = 1; v[i + 1] = 1; out[f"e{i+1}+e{i+2}"] = v
    return out


# ------------------------------------------------------------------ distance
def _pack(cols):
    m, b = cols.shape
    w = max(1, (b + 63) // 64)
    pad = np.zeros((m, w * 64), np.uint8)
    pad[:, :b] = cols
    return np.packbits(pad, axis=1, bitorder="little").view("<u8").reshape(m, w)


def no_logical_up_to(H, L, W):
    n = H.shape[1]
    if W <= 0:
        return None
    b, a = W // 2, W - W // 2
    hw, lw = _pack(H.T.astype(np.uint8)), _pack(L.T.astype(np.uint8))
    table = sum(math.comb(n, s) for s in range(b + 1))
    for seed in range(5):
        rng = np.random.default_rng(1000 + seed)
        rnd = rng.integers(0, np.iinfo(np.uint64).max, size=H.shape[0], dtype=np.uint64, endpoint=True)
        hk = np.zeros(n, np.uint64)
        for i in range(H.shape[0]):
            hk[H[i] == 1] ^= rnd[i]
        levels = [dict(key=np.zeros(1, np.uint64), sw=np.zeros((1, hw.shape[1]), np.uint64),
                       lw=np.zeros((1, lw.shape[1]), np.uint64), last=np.full(1, -1, np.int32),
                       sub=np.zeros((1, 0), np.int32))]
        for s in range(1, b + 1):
            prev = levels[-1]; parts = []
            for j in range(n):
                cnt = int(np.searchsorted(prev["last"], j))
                if cnt == 0:
                    continue
                parts.append(dict(key=prev["key"][:cnt] ^ hk[j], sw=prev["sw"][:cnt] ^ hw[j], lw=prev["lw"][:cnt] ^ lw[j],
                                  last=np.full(cnt, j, np.int32),
                                  sub=np.concatenate([prev["sub"][:cnt], np.full((cnt, 1), j, np.int32)], axis=1)))
            levels.append({f: np.concatenate([p[f] for p in parts]) for f in ("key", "sw", "lw", "last", "sub")})
        subs = [np.pad(lv["sub"], ((0, 0), (0, b - lv["sub"].shape[1])), constant_values=-1) for lv in levels]
        K = np.concatenate([lv["key"] for lv in levels])
        SW = np.concatenate([lv["sw"] for lv in levels])
        LW = np.concatenate([lv["lw"] for lv in levels])
        SUB = np.concatenate(subs)
        o = np.argsort(K, kind="stable")
        K, SW, LW, SUB = K[o], SW[o], LW[o], SUB[o]
        same = K[1:] == K[:-1]
        if (same & (SW[1:] != SW[:-1]).any(axis=1)).any():
            continue
        clash = np.nonzero(same & (LW[1:] != LW[:-1]).any(axis=1))[0]
        if clash.size:
            i = int(clash[0])
            x = np.zeros(n, np.uint8)
            for q in list(SUB[i]) + list(SUB[i + 1]):
                if q >= 0:
                    x[q] ^= 1
            if 0 < x.sum() <= W:
                return x
            continue
        first = np.concatenate([[True], ~same])
        UK, USW, ULW, USUB = K[first], SW[first], LW[first], SUB[first]
        if a > b:
            top = levels[b]
            for j in range(n):
                cnt = int(np.searchsorted(top["last"], j))
                if cnt == 0:
                    continue
                qk = top["key"][:cnt] ^ hk[j]
                pos = np.searchsorted(UK, qk)
                pos[pos >= len(UK)] = 0
                hit = np.nonzero(UK[pos] == qk)[0]
                if hit.size == 0:
                    continue
                exact = (top["sw"][hit] ^ hw[j] == USW[pos[hit]]).all(axis=1)
                hit = hit[exact]
                diff = (top["lw"][hit] ^ lw[j] != ULW[pos[hit]]).any(axis=1)
                if diff.any():
                    i = int(hit[np.nonzero(diff)[0][0]])
                    x = np.zeros(n, np.uint8)
                    for q in list(top["sub"][i]) + [j] + [q for q in USUB[pos[i]] if q >= 0]:
                        x[q] ^= 1
                    if 0 < x.sum() <= W:
                        return x
    return None


def exact_distance(code, B, Wmax):
    n, k = code.n, code.k
    xrows = code.S[code.S[:, :n].any(axis=1)][:, :n]
    zrows = code.S[code.S[:, n:].any(axis=1)][:, n:]
    for W in range(1, Wmax + 1):
        if W > n:
            break
        found = None
        for H, L in ((xrows, B[:, :n]), (zrows, B[:, n:])):
            x = no_logical_up_to(H, L, W)
            if x is not None:
                found = x; break
        if found is not None:
            return W
    return None


# ------------------------------------------------------------------ fullness
def orbit_size(lams, m, cap=None):
    seen = np.zeros(1 << m, dtype=bool)
    frontier = np.zeros((1, m), np.float32); frontier[0, 0] = 1
    seen[1] = True
    total = 1
    gens = lams.astype(np.float32)
    while frontier.shape[0]:
        fresh = []
        w = (1 << np.arange(m)).astype(np.int64)
        for g in gens:
            P = ((frontier @ g) % 2).astype(np.uint8)
            keys = P.astype(np.int64) @ w
            mk = ~seen[keys]
            if mk.any():
                fk = keys[mk]
                _, ui = np.unique(fk, return_index=True)
                fk = fk[ui]; fr = P[mk][ui]
                seen[fk] = True; total += len(fk); fresh.append(fr)
        frontier = np.concatenate(fresh).astype(np.float32) if fresh else np.zeros((0, m), np.float32)
    return total


def commutant_is_scalars(lams, m):
    rows = []
    for g in lams.astype(np.uint8):
        for a in range(m):
            for b in range(m):
                coef = 0
                for c in range(m):
                    if g[c, b]:
                        coef ^= 1 << (a * m + c)
                for c in range(m):
                    if g[a, c]:
                        coef ^= 1 << (c * m + b)
                if coef:
                    rows.append(coef)
    # nullspace dim over m*m unknowns
    from_bits = rows
    piv = {}
    for r in from_bits:
        x = r
        while x:
            p = x.bit_length() - 1
            if p in piv:
                x ^= piv[p]
            else:
                piv[p] = x; break
    return len(piv) == m * m - 1  # nullspace dim 1


def check_words(rec, code, B):
    """If words certify the 3k-1 transvections, return True."""
    words = rec.get("words"); gens = rec.get("depth1_clif_generators")
    macros = rec.get("macros", {})
    if not isinstance(words, dict) or not isinstance(gens, list):
        return False
    k = code.k; tg = targets(k)
    if any(t not in words for t in tg):
        return False
    lam = {}
    for i in sorted({it for s in list(words.values()) + list(macros.values()) for it in s if type(it) is int}):
        if i < 0 or i >= len(gens):
            return False
        g, why = decode(gens[i], code.n)
        if g is None:
            return False
        L = logical_action(code, B, g)
        if L is None:
            return False
        lam[i] = L
    eye = np.eye(2 * k, dtype=np.uint8)
    val = {True: {}, False: {}}

    def product(seq, fwd):
        mm = eye
        for it in (seq if fwd else reversed(seq)):
            mm = mm2(mm, lam[it] if type(it) is int else val[fwd][it])
        return mm
    for fwd in (True, False):
        for nm, seq in macros.items():
            val[fwd][nm] = product(seq, fwd)
    for t, v in tg.items():
        want = transvection(v, k)
        if not (np.array_equal(product(words[t], True), want) or np.array_equal(product(words[t], False), want)):
            return False
    return True


def full(rec, code, B):
    k = code.k
    # If words certify the 3k-1 transvections, the code is full (those generate Sp).
    try:
        if check_words(rec, code, B):
            return True
    except Exception:
        pass
    gens = rec.get("depth1_clif_generators") or []
    lams = []
    for g in gens:
        M, why = decode(g, code.n)
        if M is None:
            continue
        L = logical_action(code, B, M)
        if L is not None:
            lams.append(L)
    if not lams:
        return False
    lams = np.array(lams)
    m = 2 * k
    # Hering test D
    if orbit_size(lams, m) != (1 << m) - 1:
        return False
    if not commutant_is_scalars(lams, m):
        return False
    ident = np.eye(m, dtype=np.uint8)
    for L in lams:
        if not np.array_equal(L, ident) and rank(L ^ ident) < k:
            return True
    return check_words(rec, code, B)


def main():
    rec = json.load(open(sys.argv[1]))
    code = Code(rec)
    n, k = code.n, code.k
    B = basis_from(code, rec["logical_ops"], ordered=False)
    # weight / degree
    ldpc = rec.get("ldpc_generators") or rec["isotropic_generators"]
    rows = np.array([pauli(s, n) for s in ldpc], np.uint8).reshape(-1, 2 * n)
    sup = (rows[:, :n] | rows[:, n:]).astype(np.int64)
    weight, degree = int(sup.sum(axis=1).max()), int(sup.sum(axis=0).max())
    # distance
    d = exact_distance(code, B, min(n, 24))
    if d is None:
        d = 0
    isfull = full(rec, code, B)
    print(json.dumps({"n": n, "k": k, "d": d, "check_weight": weight, "qubit_degree": degree, "full": bool(isfull)}))


if __name__ == "__main__":
    main()

