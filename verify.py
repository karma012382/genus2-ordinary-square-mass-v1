#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 KΛRMA Research
"""Exact-integer verifier for the manuscript
"Principally polarized abelian surfaces and genus-2 curves in ordinary
square isogeny classes: an explicit mass formula for every conductor".

Python 3 standard library only.  Every quantity is an integer or a pair of
integers (numerator, denominator); equalities of fractions are tested by
cross-multiplication.  There is no floating point, no network access and no
file discovery: the only files read are the fixed names in FILES, relative
to this script.

    python3 verify.py                all checks; a pass ends with
                                     "FloatOps=0 BAD=0 EXIT=0"
    python3 verify.py --force-fail   every planted fault must be rejected;
                                     EXIT=1 when all of them are rejected
    python3 verify.py --fault NAME   one planted fault; EXIT=1 when rejected
    python3 verify.py --list-faults

The checks are grouped as follows (see MANUSCRIPT.md, Section 9).
  meta      fixed file list, SHA-256 sums, table headers, identifiers,
            canonical row order, input ranges
  closed    closed forms for T and J at every fixed sample
  local     local factors: type-by-type sums against the closed local form
  lemma     residue-ring counts behind Lemmas 3.2, 4.1 and 4.2
  pfaff     integrality criterion of Lemma 3.3 on a rational grid
  dyadic    2-adic unit norm groups, the unit normalisation of the
            anisotropic plane and its self-dual lattices (Section 6)
  global    the constant H0/24 and the signed sum over local signs
  census    direct count of all genus-2 and genus-1 curves over F_3, F_5, F_7
"""

import ast
import hashlib
import os
import sys

PKG_DIR = os.path.split(os.path.realpath(__file__))[0]
FILES = (
    "CITATION.cff",
    "LICENSE",
    "MANUSCRIPT.md",
    "MANUSCRIPT.pdf",
    "MANUSCRIPT.tex",
    "README.md",
    "SUMMARY_KO.md",
    "data/curve_census.tsv",
    "data/local_factors.tsv",
    "data/samples.tsv",
    "verify.py",
)
SUMS_NAME = "SHA256SUMS.txt"
SAMPLE_IDS = tuple("S%02d" % i for i in range(1, 22))
SAMPLE_HEADER = ("id", "q", "t", "D0", "f", "T", "J")
LOCAL_HEADER = ("l", "d", "chi", "k", "eps", "lambda")
CENSUS_HEADER = ("q", "t", "D0", "f", "E", "T", "J")
CENSUS_FIELDS = (3, 5, 7)
LOCAL_PRIMES = (2, 3, 5, 7)
LOCAL_KMAX = 5
DYADIC_N = (1, 5, 2, 10, 6, 14)


# ---------------------------------------------------------------- fractions

def gcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def Q(n, d=1):
    if d == 0:
        raise ZeroDivisionError("zero denominator")
    if d < 0:
        n, d = -n, -d
    g = gcd(n, d)
    return (n // g, d // g)


def qadd(x, y):
    return Q(x[0] * y[1] + y[0] * x[1], x[1] * y[1])


def qsub(x, y):
    return Q(x[0] * y[1] - y[0] * x[1], x[1] * y[1])


def qmul(x, y):
    return Q(x[0] * y[0], x[1] * y[1])


def qdiv(x, y):
    return Q(x[0] * y[1], x[1] * y[0])


def qeq(x, y):
    """Equality of fractions by cross-multiplication."""
    return x[0] * y[1] == y[0] * x[1]


def qstr(x):
    return "%d/%d" % x


def qparse(s):
    parts = s.split("/")
    if len(parts) != 2:
        return None
    try:
        n, d = int(parts[0]), int(parts[1])
    except ValueError:
        return None
    if d <= 0 or gcd(n, d) != 1:
        return None
    if "%d/%d" % (n, d) != s:
        return None
    return (n, d)


# ------------------------------------------------------------ number theory

def factor(n):
    n = abs(n)
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def prime_power(q):
    fa = factor(q)
    if q < 2 or len(fa) != 1:
        return None
    for p, a in fa.items():
        return p, a
    return None


def val(n, p):
    if n == 0:
        return None
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def squarefree(n):
    for e in factor(n).values():
        if e > 1:
            return False
    return True


def is_fundamental(D):
    if D >= 0:
        return False
    if D % 4 == 1:
        return squarefree(D)
    if D % 4 == 0:
        m = D // 4
        return m % 4 in (2, 3) and squarefree(m)
    return False


def kronecker(D, p):
    """Kronecker symbol (D/p) for a prime p."""
    if p == 2:
        if D % 2 == 0:
            return 0
        return 1 if D % 8 in (1, 7) else -1
    r = D % p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1


def class_number(D):
    """Number of reduced positive definite binary quadratic forms of
    discriminant D < 0."""
    h = 0
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a) == 0:
                c = (b * b - D) // (4 * a)
                if c >= a and not (b < 0 and a == c):
                    h += 1
        a += 1
    return h


def unit_count(D):
    return {-3: 6, -4: 4}.get(D, 2)


def H0(D0):
    return Q(2 * class_number(D0), unit_count(D0))


def s_local(r, p, x, k, full=True):
    tot = p ** (r * k)
    if full:
        tot += (1 - x) * sum(p ** (r * b) for b in range(k))
    return tot


def s_glob(r, f, D0, full=True):
    out = 1
    for p, k in factor(f).items():
        out *= s_local(r, p, kronecker(D0, p), k, full)
    return out


# -------------------------------------------------------------- closed forms

def closed_T(D0, f, cfg):
    D = D0 * f * f
    inner = -D * s_glob(1, f, D0) - s_glob(3, f, D0, cfg["S3_FULL"])
    return qmul(H0(D0), Q(inner, cfg["T_DEN"]))


def closed_E(D0, f):
    return qmul(H0(D0), Q(s_glob(1, f, D0), 2))


def closed_J(D0, f, cfg):
    s1 = s_glob(1, f, D0)
    h = H0(D0)
    return qsub(closed_T(D0, f, cfg), qmul(qmul(h, h), Q(s1 * s1, cfg["J_DEN"])))


# ------------------------------------------------- local type data (Sec. 4)

def h1(p):
    return Q(p - 1, p)


def vv(p):
    return Q(p * p - 1, p * p)


def zz(p, x):
    return Q(p - x, p)


def rho_formula(p, x, i, j):
    if i == j == 0:
        return qmul(h1(p), Q(p * p - x, p * p))
    if i == j:
        return h1(p)
    return qmul(h1(p), h1(p))


def alpha_formula(p, x, i, j):
    if i == j == 0:
        return qmul(qmul(rho_formula(p, x, 0, 0), vv(p)), zz(p, x))
    if i == j:
        return qmul(h1(p), vv(p))
    a = qmul(h1(p), h1(p))
    return qmul(a, zz(p, x)) if i == 0 else a


def epsbar_formula(p, x, d, i, j, cfg):
    """Conditional mean of the local sign: x^(j-i) p^(-d), with 0^0 = 1."""
    if j > i and x == 0:
        return Q(0)
    sgn = x ** (j - i) if j > i else 1
    dd = d
    if cfg["EPSBAR_SHIFT"] and p == 2 and d >= 2 and i == j:
        dd = d - 1
    return Q(sgn, p ** dd)


def local_density(p, x, d, k, eps, cfg):
    tot = Q(0)
    for j in range(k + 1):
        for i in range(j + 1):
            w = qmul(Q(p ** (i + 2 * j)),
                     qdiv(rho_formula(p, x, i, j), alpha_formula(p, x, i, j)))
            sgn = qadd(Q(1), qmul(Q(eps), epsbar_formula(p, x, d, i, j, cfg)))
            tot = qadd(tot, qmul(w, qmul(sgn, Q(1, 2))))
    return tot


def lam_from_types(p, x, d, k, eps, cfg):
    F = local_density(p, x, d, k, eps, cfg)
    return qmul(qmul(F, vv(p)), qmul(Q(p ** d), zz(p, x)))


def lam_closed(p, x, d, k, eps, cfg):
    A = p ** (d + 2 * k) * s_local(1, p, x, k)
    B = s_local(3, p, x, k, cfg["S3_FULL"])
    return Q(A + eps * B, 2)


def local_kinds(p):
    """(d, chi) for the split, inert and ramified local cases at p."""
    if p == 2:
        return ((0, -1), (0, 1), (2, 0), (3, 0))
    return ((0, -1), (0, 1), (1, 0))


# ------------------------------------------------------ global (Sec. 7, 8)

def global_constant(cfg):
    """2 L(1,chi) zeta(2) / (|D0| mu_inf) as a monomial.
    Entries: (coefficient, exponent of pi, exponent of |D0|^(1/2),
    exponent of H0)."""
    factors = (
        (Q(cfg["TAU"]), 0, 0, 0),
        (Q(1), 1, -1, 1),
        (Q(1, 6), 2, 0, 0),
        (Q(1), 0, -2, 0),
    )
    mu_inf = (Q(8), 3, -3, 0)
    c = Q(1)
    e = [0, 0, 0]
    for fac in factors:
        c = qmul(c, fac[0])
        e = [e[0] + fac[1], e[1] + fac[2], e[2] + fac[3]]
    c = qdiv(c, mu_inf[0])
    e = [e[0] - mu_inf[1], e[1] - mu_inf[2], e[2] - mu_inf[3]]
    return c, e


def signed_sum(D0, f, cfg):
    primes = sorted(set(factor(D0)) | set(factor(f)))
    pairs = []
    for p in primes:
        x = kronecker(D0, p)
        d = val(-D0, p)
        k = val(f, p)
        pairs.append((lam_from_types(p, x, d, k, 1, cfg),
                      lam_from_types(p, x, d, k, -1, cfg)))
    tot = Q(0)
    for mask in range(1 << len(primes)):
        prod = Q(1)
        sign = 1
        for idx in range(len(pairs)):
            if (mask >> idx) & 1:
                prod = qmul(prod, pairs[idx][1])
                sign = -sign
            else:
                prod = qmul(prod, pairs[idx][0])
        if sign == cfg["SIGN_TARGET"]:
            tot = qadd(tot, prod)
    return tot


# -------------------------------------------- residue-ring local models

# (label, p, chi, d, T0, n): O_p = Z_p[w], w^2 = T0 w - n.
MODELS = (
    ("2-split", 2, 1, 0, 1, 0),
    ("2-inert", 2, -1, 0, 1, 1),
    ("2-ram-n1", 2, 0, 2, 0, 1),
    ("2-ram-n5", 2, 0, 2, 0, 5),
    ("2-ram-n2", 2, 0, 3, 0, 2),
    ("2-ram-n10", 2, 0, 3, 0, 10),
    ("2-ram-n6", 2, 0, 3, 0, 6),
    ("2-ram-n14", 2, 0, 3, 0, 14),
    ("3-split", 3, 1, 0, 1, 3),
    ("3-inert", 3, -1, 0, 0, 1),
    ("3-ram-n3", 3, 0, 1, 0, 3),
    ("3-ram-n6", 3, 0, 1, 0, 6),
    ("5-split", 5, 1, 0, 0, -1),
    ("5-inert", 5, -1, 0, 1, 1),
    ("5-ram-n5", 5, 0, 1, 0, 5),
    ("5-ram-n10", 5, 0, 1, 0, 10),
)
PFAFF_MODELS = ("2-split", "2-ram-n6", "3-split", "3-ram-n3", "5-inert")
TYPES = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
_MEMO = {}


def model_kind_ok(p, x, d, T0, n):
    disc = T0 * T0 - 4 * n
    if p == 2:
        if disc % 2:
            return d == 0 and x == (1 if disc % 8 == 1 else -1)
        v = val(disc, 2)
        m = disc // 4
        if v == 2:
            return d == 2 and x == 0 and m % 4 == 3
        if v == 3:
            return d == 3 and x == 0 and m % 4 == 2
        return False
    v = val(disc, p)
    if v == 0:
        return d == 0 and x == kronecker(disc, p)
    return v == 1 and d == 1 and x == 0


def norm_mod(s, t, T0, n):
    return s * s + T0 * s * t + n * t * t


def unit_norms(p, T0, n, r):
    m = p ** r
    out = set()
    for s in range(m):
        for t in range(m):
            v = norm_mod(s, t, T0, n) % m
            if v % p:
                out.add(v)
    return out


def raw_local_average(model):
    key = ("avg", model)
    if key in _MEMO:
        return _MEMO[key]
    label, p, x, d, T0, n = model
    r = 3 if p == 2 else 1
    m = p ** r
    norms = unit_norms(p, T0, n, r)
    out = {}
    for (i, j) in TYPES:
        nw = [[0] * m for _ in range(m)]
        for c in range(m):
            for e in range(m):
                nw[c][e] = norm_mod(c, (p ** i) * e, T0, n) * (p ** (j - i))
        cnt = 0
        s = 0
        for a in range(m):
            for b in range(m):
                ab = a * b
                for c in range(m):
                    row = nw[c]
                    for e in range(m):
                        delta = (ab - row[e]) % m
                        if delta % p:
                            cnt += 1
                            s += 1 if ((-delta) % m) in norms else -1
        out[(i, j)] = (cnt, s, m ** 4)
    _MEMO[key] = (out, norms)
    return _MEMO[key]


def raw_valuation_one_norms(model):
    """Does some w in O/p^2 have N(w) of exact valuation 1?"""
    label, p, x, d, T0, n = model
    m = p * p
    for s in range(m):
        for t in range(m):
            v = norm_mod(s, t, T0, n) % m
            if v % p == 0 and v % m != 0:
                return True
    return False


def raw_unit_fractions(model):
    key = ("alpha", model)
    if key in _MEMO:
        return _MEMO[key]
    label, p, x, d, T0, n = model
    R = [(s, t) for s in range(p) for t in range(p)]

    def mul(u, w):
        return ((u[0] * w[0] - n * u[1] * w[1]) % p,
                (u[0] * w[1] + u[1] * w[0] + T0 * u[1] * w[1]) % p)

    def is_unit(u):
        return norm_mod(u[0], u[1], T0, n) % p != 0

    gl_o = 0
    for g11 in R:
        for g12 in R:
            for g21 in R:
                for g22 in R:
                    a = mul(g11, g22)
                    b = mul(g12, g21)
                    if is_unit(((a[0] - b[0]) % p, (a[1] - b[1]) % p)):
                        gl_o += 1
    units = sum(1 for u in R if is_unit(u))
    gl_f = 0
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for e in range(p):
                    if (a * e - b * c) % p:
                        gl_f += 1
    _MEMO[key] = (Q(gl_o, p ** 8), Q(units, p ** 2), Q(gl_f, p ** 4))
    return _MEMO[key]


# --------------------------------------------- Pfaffian grid (Lemma 3.3)

def kmul(u, w, T0, n):
    s1, t1 = u
    s2, t2 = w
    return (qsub(qmul(s1, s2), qmul(Q(n), qmul(t1, t2))),
            qadd(qadd(qmul(s1, t2), qmul(s2, t1)), qmul(Q(T0), qmul(t1, t2))))


def kconj(u, T0):
    s, t = u
    return (qadd(s, qmul(Q(T0), t)), Q(-t[0], t[1]))


def det4(M):
    def det(rows, cols):
        if len(rows) == 1:
            return M[rows[0]][cols[0]]
        tot = Q(0)
        r0 = rows[0]
        for idx in range(len(cols)):
            c = cols[idx]
            if M[r0][c][0] == 0:
                continue
            minor = det(rows[1:], cols[:idx] + cols[idx + 1:])
            term = qmul(M[r0][c], minor)
            tot = qadd(tot, term) if idx % 2 == 0 else qsub(tot, term)
        return tot
    return det((0, 1, 2, 3), (0, 1, 2, 3))


def is_int(x, p):
    return x[1] % p != 0


def is_unit_p(x, p):
    return x[0] % p != 0 and x[1] % p != 0


def raw_pfaff(model):
    key = ("pfaff", model)
    if key in _MEMO:
        return _MEMO[key]
    label, p, x, d, T0, n = model
    grid = (Q(0), Q(1), Q(p), Q(1, p))
    rows = []
    for (i, j) in TYPES:
        yi = Q(p ** i)
        yj = Q(p ** j)
        inv_yi = Q(1, p ** i)
        inv_yj = Q(1, p ** j)
        alphas = ((Q(1), Q(0)), (Q(0), yi), (Q(1), Q(0)), (Q(0), yj))
        gidx = (0, 0, 1, 1)
        for a in grid:
            for b in grid:
                for c in grid:
                    for e in grid:
                        huu = (qmul(inv_yi, a), Q(0))
                        hvv = (qmul(inv_yj, b), Q(0))
                        huv = (qmul(inv_yi, c), e)
                        hvu = kconj(huv, T0)
                        gram = ((huu, huv), (hvu, hvv))
                        E = [[None] * 4 for _ in range(4)]
                        for r in range(4):
                            for s in range(4):
                                z = kmul(alphas[r], kconj(alphas[s], T0), T0, n)
                                z = kmul(z, gram[gidx[r]][gidx[s]], T0, n)
                                E[r][s] = z[1]
                        w = (c, qmul(yi, e))
                        nw = kmul(w, kconj(w, T0), T0, n)[0]
                        delta = qsub(qmul(a, b), qmul(Q(p ** (j - i)), nw))
                        rows.append((i, j, a, b, c, e, E, delta, det4(E)))
    _MEMO[key] = rows
    return rows


# ------------------------------------------- dyadic anisotropic plane

def raw_window(n, c):
    """Lattices between 2 O^2 and (1/2) O^2 for h = diag(1, c) over
    O = Z_2[w], w^2 = -n.  A window element (1/2)(x1, x2) is coded by
    x1 = s1 + t1 w, x2 = s2 + t2 w with s, t taken mod 4."""
    key = ("window", n, c)
    if key in _MEMO:
        return _MEMO[key]
    elems = [(s1, t1, s2, t2) for s1 in range(4) for t1 in range(4)
             for s2 in range(4) for t2 in range(4)]

    def nrm(s, t):
        return s * s + n * t * t

    def qform(X, mod):
        return (nrm(X[0], X[1]) + c * nrm(X[2], X[3])) % mod

    def pair_zero(Z, X):
        # Z1 conj(X1) + c Z2 conj(X2) == 0 mod 4 O ; conj(s + t w) = s - t w
        a = Z[0] * X[0] + n * Z[1] * X[1] + c * (Z[2] * X[2] + n * Z[3] * X[3])
        b = Z[1] * X[0] - Z[0] * X[1] + c * (Z[3] * X[2] - Z[2] * X[3])
        return a % 4 == 0 and b % 4 == 0

    def add(X, Y):
        return tuple((X[k] + Y[k]) % 4 for k in range(4))

    def omega(X):
        return ((-n * X[1]) % 4, X[0] % 4, (-n * X[3]) % 4, X[2] % 4)

    def dual(S):
        return frozenset(Z for Z in elems if all(pair_zero(Z, X) for X in S))

    def closed(S):
        return all(add(X, Y) in S for X in S for Y in S) and all(omega(X) in S for X in S)

    lam = frozenset(X for X in elems if qform(X, 4) == 0)
    pset = frozenset(X for X in elems if qform(X, 8) == 0)
    o2 = frozenset(X for X in elems if all(v % 2 == 0 for v in X))
    lam_dual = dual(lam)
    p_dual = dual(pset)
    o2_dual = dual(o2)
    two_lam = frozenset(tuple((2 * v) % 4 for v in X) for X in lam)
    zero = (0, 0, 0, 0)
    cosets = []
    seen = set()
    for X in sorted(lam):
        if X in seen:
            continue
        cos = frozenset(add(X, Y) for Y in lam_dual)
        seen |= cos
        cosets.append(cos)
    zero_idx = [k for k in range(len(cosets)) if zero in cosets[k]][0]
    others = [k for k in range(len(cosets)) if k != zero_idx]
    size = 1
    while size * size < len(cosets):
        size += 1
    selfdual = []
    if size * size == len(cosets):
        def subsets(pool, m, start):
            if m == 0:
                yield ()
                return
            for idx in range(start, len(pool)):
                for rest in subsets(pool, m - 1, idx + 1):
                    yield (pool[idx],) + rest
        for pick in subsets(others, size - 1, 0):
            M = frozenset().union(cosets[zero_idx], *[cosets[k] for k in pick])
            if not closed(M):
                continue
            if dual(M) == M:
                even = all(qform(X, 8) == 0 for X in M)
                selfdual.append((M, even))
    out = {
        "lam_closed": closed(lam), "lam": lam, "pset": pset, "o2": o2,
        "lam_dual": lam_dual, "p_dual": p_dual, "o2_dual": o2_dual,
        "two_lam": two_lam, "selfdual": selfdual, "ncosets": len(cosets),
    }
    _MEMO[key] = out
    return out


def raw_even_volume(n, norms):
    """Volume of even unimodular Gram matrices of type 00 with positive
    sign: a, b even, w = c + e w unit, eta(N(w) - a b) = +1 (mod 8 count)."""
    cnt = 0
    for a in range(0, 8, 2):
        for b in range(0, 8, 2):
            for c in range(8):
                for e in range(8):
                    nw = c * c + n * e * e
                    if nw % 2 == 0:
                        continue
                    if ((nw - a * b) % 8) in norms:
                        cnt += 1
    return Q(cnt, 8 ** 4)


# ---------------------------------------------------- curve census

def poly_rem(a, b, q):
    a = a[:]
    inv = pow(b[-1], q - 2, q)
    while len(a) >= len(b):
        if a[-1] == 0:
            a.pop()
            continue
        coef = (a[-1] * inv) % q
        shift = len(a) - len(b)
        for k in range(len(b)):
            a[shift + k] = (a[shift + k] - coef * b[k]) % q
        a.pop()
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_squarefree(f, q):
    """f: coefficients low to high, nonzero leading term, q prime."""
    df = [(k * f[k]) % q for k in range(1, len(f))]
    while df and df[-1] == 0:
        df.pop()
    if not df:
        return False
    a, b = f[:], df
    while b:
        a, b = b, poly_rem(a, b, q)
    return len(a) == 1


def raw_census(q):
    key = ("census", q)
    if key in _MEMO:
        return _MEMO[key]
    squares = set((v * v) % q for v in range(1, q))

    def chi(v):
        v %= q
        return 0 if v == 0 else (1 if v in squares else -1)

    # genus 1: y^2 = x^3 + a x^2 + b x + c, isomorphisms (x, y) -> (u^2 x + r, u^3 y)
    ell = {}
    for a in range(q):
        for b in range(q):
            for c in range(q):
                disc = (a * a * b * b - 4 * b ** 3 - 4 * a ** 3 * c - 27 * c * c + 18 * a * b * c) % q
                if disc == 0:
                    continue
                pts = 1 + sum(1 + chi(x ** 3 + a * x * x + b * x + c) for x in range(q))
                tr = q + 1 - pts
                ell[tr] = ell.get(tr, 0) + 1
    # genus 2: y^2 = f(x), f monic of degree 6 (no root at infinity)
    g = min(v for v in range(1, q) if v not in squares)
    zs = [(u, v) for v in range(q) for u in range(q)]
    pw = []
    for (u, v) in zs:
        row = [(1, 0)]
        for _ in range(6):
            s, t = row[-1]
            row.append(((s * u + g * t * v) % q, (s * v + t * u) % q))
        pw.append(row)
    chi2 = [[chi(A * A - g * B * B) for A in range(q)] for B in range(q)]
    normalise = q % 2 == 1 and 6 % q != 0
    positions = (4, 3, 2, 1) if normalise else (5, 4, 3, 2, 1)
    translations = q if normalise else 1
    nz = len(zs)
    base_A = [pw[z][6][0] for z in range(nz)]
    base_B = [pw[z][6][1] for z in range(nz)]
    groups = {}
    sqfree_monic = [0]

    def leaf(A, B, coeffs):
        for c0 in range(q):
            S1 = 0
            r = 0
            for xv in range(q):
                val0 = (A[xv] + c0) % q
                if val0 == 0:
                    r += 1
                else:
                    S1 += 1 if val0 in squares else -1
            S2 = 0
            for z in range(nz):
                S2 += chi2[B[z]][(A[z] + c0) % q]
            poly = [c0] + [0] * 6
            for (pos, cv) in coeffs:
                poly[pos] = cv
            poly[6] = 1
            if poly_squarefree(poly, q):
                sqfree_monic[0] += 1
                s1 = -S1 - 1
                twice_s2 = s1 * s1 + S2 + 1
                k = (s1, twice_s2, r)
                groups[k] = groups.get(k, 0) + 1

    def fill(idx, A, B, coeffs):
        if idx == len(positions):
            leaf(A, B, coeffs)
            return
        pos = positions[idx]
        for cv in range(q):
            A2 = [(A[z] + cv * pw[z][pos][0]) % q for z in range(nz)]
            B2 = [(B[z] + cv * pw[z][pos][1]) % q for z in range(nz)]
            fill(idx + 1, A2, B2, coeffs + [(pos, cv)])

    fill(0, base_A, base_B, [])
    out = (ell, groups, translations, sqfree_monic[0] * translations)
    _MEMO[key] = out
    return out


def census_masses(q, cfg):
    ell, groups, translations, sqfree_monic = raw_census(q)
    half = (q - 1) // 2
    gl2 = (q * q - 1) * (q * q - q) if cfg["GL2_FULL"] else (q * q - 1) * q
    res = {}
    for t in range(-q, q + 1):
        if t == 0 or t * t >= 4 * q or t % q == 0:
            continue
        w = Q(0)
        for (s1, twice_s2, r), cnt in groups.items():
            if twice_s2 % 2:
                continue
            s2 = twice_s2 // 2
            hits = 0
            if s1 == 2 * t and s2 == t * t + 2 * q:
                hits += 1
            if -s1 == 2 * t and s2 == t * t + 2 * q:
                hits += 1
            if hits:
                if r >= q + 1:
                    return None
                w = qadd(w, Q(cnt * hits * half * translations, q + 1 - r))
        J = qdiv(qmul(Q(q + 1), w), Q(gl2))
        E = Q(ell.get(t, 0), q * (q - 1))
        T = qadd(J, qmul(qmul(E, E), Q(1, 2)))
        res[t] = (E, T, J)
    return res, sqfree_monic


# ---------------------------------------------------------- data files

def read_files():
    out = {}
    for name in FILES + (SUMS_NAME,):
        path = os.path.join(PKG_DIR, *name.split("/"))
        try:
            with open(path, "rb") as fh:
                out[name] = fh.read()
        except OSError:
            out[name] = None
    return out


def parse_tsv(raw, header):
    if raw is None:
        return None, "missing"
    if b"\r" in raw:
        return None, "CR byte"
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        return None, "not UTF-8"
    if not text.endswith("\n"):
        return None, "no final newline"
    lines = text[:-1].split("\n")
    if tuple(lines[0].split("\t")) != header:
        return None, "header"
    rows = []
    for line in lines[1:]:
        cells = line.split("\t")
        if len(cells) != len(header):
            return None, "width"
        rows.append(dict(zip(header, cells)))
    return rows, None


# ---------------------------------------------------------------- checks

class Tally:
    def __init__(self):
        self.checks = 0
        self.bad = 0
        self.cat = {}
        self.bad_cat = {}
        self.notes = []

    def ok(self, cat, cond, note=None):
        self.checks += 1
        self.cat[cat] = self.cat.get(cat, 0) + 1
        if not cond:
            self.bad += 1
            self.bad_cat[cat] = self.bad_cat.get(cat, 0) + 1
            if note and len(self.notes) < 20:
                self.notes.append(cat + ": " + note)
        return cond


def to_int(s):
    try:
        if s.strip() != s or s == "":
            return None
        return int(s)
    except ValueError:
        return None


def check_meta(T, cfg):
    files = cfg["files"]
    sums = files.get(SUMS_NAME)
    T.ok("meta-sums-present", sums is not None)
    listed = []
    if sums is not None:
        T.ok("meta-sums-lf", b"\r" not in sums)
        for line in sums.decode("utf-8", "replace").split("\n"):
            if not line:
                continue
            parts = line.split("  ")
            if len(parts) != 2 or len(parts[0]) != 64:
                T.ok("meta-sums-format", False, line)
                continue
            # Git metadata is outside the mathematical verifier. The release
            # manifest also covers .gitattributes for external checksum tools.
            if parts[1] == ".gitattributes":
                continue
            listed.append((parts[1], parts[0]))
    names = [nm for nm, _ in listed]
    T.ok("meta-sums-files", tuple(names) == FILES, "listed set or order differs")
    for nm, hx in listed:
        raw = files.get(nm)
        T.ok("meta-sha256", raw is not None and hashlib.sha256(raw).hexdigest() == hx, nm)
    for nm in FILES:
        if nm == "MANUSCRIPT.pdf":  # Binary, covered by SHA-256 above.
            continue
        raw = files.get(nm)
        T.ok("meta-lf-only", raw is not None and b"\r" not in raw, nm)


def check_samples(T, cfg):
    rows = cfg["samples"]
    if not T.ok("meta-samples-parse", rows is not None):
        return
    ids = [r["id"] for r in rows]
    T.ok("meta-sample-ids", tuple(ids) == SAMPLE_IDS, "identifier list differs")
    T.ok("meta-sample-unique", len(set(ids)) == len(ids))
    for r in rows:
        q, t, D0, f = (to_int(r[k]) for k in ("q", "t", "D0", "f"))
        Tv, Jv = qparse(r["T"]), qparse(r["J"])
        good = None not in (q, t, D0, f, Tv, Jv)
        T.ok("meta-sample-syntax", good, r["id"])
        if not good:
            continue
        pp = prime_power(q)
        in_range = (pp is not None and t != 0 and t % pp[0] != 0 and t * t < 4 * q
                    and f >= 1 and is_fundamental(D0) and D0 * f * f == t * t - 4 * q)
        T.ok("meta-sample-range", in_range, r["id"])
        if not in_range:
            continue
        cT = closed_T(D0, f, cfg)
        cJ = closed_J(D0, f, cfg)
        T.ok("closed-T", qeq(cT, Tv), r["id"] + " T " + qstr(cT))
        T.ok("closed-J", qeq(cJ, Jv), r["id"] + " J " + qstr(cJ))
        sig = signed_sum(D0, f, cfg)
        T.ok("global-signed-sum", qeq(sig, Q(-D0 * f * f * s_glob(1, f, D0) - s_glob(3, f, D0), 2)),
             r["id"])
        tasm = qmul(qmul(cfg["CONST"], H0(D0)), sig)
        T.ok("global-assembly-T", qeq(tasm, Tv), r["id"] + " " + qstr(tasm))


def check_local_table(T, cfg):
    rows = cfg["local"]
    if not T.ok("meta-local-parse", rows is not None):
        return
    keys = []
    for r in rows:
        vals = [to_int(r[k]) for k in ("l", "d", "chi", "k", "eps")]
        lam = qparse(r["lambda"])
        if not T.ok("meta-local-syntax", None not in vals and lam is not None):
            continue
        p, d, x, k, eps = vals
        keys.append((p, d, x, k, eps))
        if (d, x) not in local_kinds(p) or eps not in (1, -1) or not 0 <= k <= LOCAL_KMAX:
            T.ok("meta-local-range", False, r["l"])
            continue
        lc = lam_closed(p, x, d, k, eps, cfg)
        lt = lam_from_types(p, x, d, k, eps, cfg)
        T.ok("local-closed-vs-types", qeq(lc, lt), "%d %d %d %d %d" % (p, d, x, k, eps))
        T.ok("local-table", qeq(lt, lam), "%d %d %d %d %d" % (p, d, x, k, eps))
    expected = sorted((p, d, x, k, eps) for p in LOCAL_PRIMES for (d, x) in local_kinds(p)
                      for k in range(LOCAL_KMAX + 1) for eps in (-1, 1))
    T.ok("meta-local-keys", sorted(keys) == expected, "key set differs")
    T.ok("meta-local-order", keys == sorted(keys) and len(set(keys)) == len(keys), "order")
    # unramified normalisation and the vanishing negative factors
    for p in (2, 3, 5, 7, 11, 13):
        for x in (1, -1):
            T.ok("local-normalisation", qeq(lam_from_types(p, x, 0, 0, 1, cfg), Q(1)))
            T.ok("local-no-negative", qeq(lam_from_types(p, x, 0, 0, -1, cfg), Q(0)))
        for k in range(0, 7):
            T.ok("local-split-negative", qeq(lam_from_types(p, 1, 0, k, -1, cfg), Q(0)))
            for (d, x) in local_kinds(p):
                for eps in (1, -1):
                    T.ok("local-wide", qeq(lam_from_types(p, x, d, k, eps, cfg),
                                           lam_closed(p, x, d, k, eps, cfg)))


def check_models(T, cfg):
    for model in MODELS:
        label, p, x, d, T0, n = model
        T.ok("lemma-model-type", model_kind_ok(p, x, d, T0, n), label)
        res, norms = raw_local_average(model)
        r = 3 if p == 2 else 1
        m = p ** r
        units = set(u for u in range(m) if u % p)
        if x != 0:
            T.ok("lemma-unit-norms-onto", norms == units, label)
            T.ok("lemma-valuation-one", raw_valuation_one_norms(model) == (x == 1), label)
        elif p != 2:
            T.ok("lemma-odd-ramified-norms", norms == set((v * v) % p for v in range(1, p)), label)
        else:
            T.ok("dyadic-norm-group", norms == cfg["NORM_TABLE"][n], label)
            five_nonnorm = 5 not in norms
            T.ok("dyadic-five", five_nonnorm == (d == 3 if cfg["FIVE_NONNORM_D3"] else False), label)
        for (i, j) in TYPES:
            cnt, s, tot = res[(i, j)]
            T.ok("lemma-rho", qeq(Q(cnt, tot), rho_formula(p, x, i, j)), "%s %d%d" % (label, i, j))
            avg = Q(s, cnt)
            if x == 1:
                eb = avg
            elif x == -1:
                eb = qmul(Q((-1) ** (i + j)), avg)
            elif i == j:
                eb = avg
            else:
                T.ok("lemma-mean-zero", avg[0] == 0, "%s %d%d" % (label, i, j))
                eb = Q(0)
            T.ok("lemma-epsbar", qeq(eb, epsbar_formula(p, x, d, i, j, cfg)),
                 "%s %d%d %s" % (label, i, j, qstr(eb)))
        if p <= 3:
            a00, u0, glf = raw_unit_fractions(model)
            T.ok("lemma-alpha", qeq(a00, alpha_formula(p, x, 0, 0)), label)
            T.ok("lemma-alpha", qeq(glf, alpha_formula(p, x, 1, 1)), label)
            T.ok("lemma-alpha", qeq(qmul(u0, h1(p)), alpha_formula(p, x, 0, 1)), label)
            T.ok("lemma-alpha", qeq(qmul(h1(p), h1(p)), alpha_formula(p, x, 1, 2)), label)


def coord_criterion(a, b, c, e, delta, p, cfg):
    """Lemma 3.3: L is self-dual iff a, b, c, e are p-integral and Delta is a unit."""
    if cfg["INTEGRALITY"]:
        return all(is_int(v, p) for v in (a, b, c, e)) and is_unit_p(delta, p)
    return is_unit_p(delta, p)


def check_pfaff(T, cfg):
    for model in MODELS:
        label, p, x, d, T0, n = model
        if label not in PFAFF_MODELS:
            continue
        for (i, j, a, b, c, e, E, delta, det) in raw_pfaff(model):
            tag = "%s %d%d" % (label, i, j)
            alt = all(E[r][r][0] == 0 for r in range(4)) and all(
                qeq(E[r][s], Q(-E[s][r][0], E[s][r][1])) for r in range(4) for s in range(4))
            T.ok("pfaff-alternating", alt, tag)
            pf = qadd(qsub(qmul(E[0][1], E[2][3]), qmul(E[0][2], E[1][3])), qmul(E[0][3], E[1][2]))
            T.ok("pfaff-identity", qeq(pf, delta), tag)
            T.ok("pfaff-det", qeq(det, qmul(pf, pf)), tag)
            yiT0 = Q(p ** i * T0) if cfg["C_FORMULA_T0"] else Q(0)
            rec = (Q(-E[0][1][0], E[0][1][1]), Q(-E[2][3][0], E[2][3][1]),
                   qsub(E[1][2], qmul(yiT0, E[0][2])), E[0][2])
            T.ok("pfaff-reconstruct", all(qeq(u, w) for u, w in zip(rec, (a, b, c, e))), tag)
            crit_gram = all(is_int(E[r][s], p) for r in range(4) for s in range(4)) and is_unit_p(det, p)
            T.ok("pfaff-criterion", crit_gram == coord_criterion(a, b, c, e, delta, p, cfg), tag)
        # the standard counterexample: i = j = 0, H = diag(1/p, p): Delta = 1, a not integral
        a, b = Q(1, p), Q(p)
        T.ok("pfaff-counterexample", qeq(qmul(a, b), Q(1)) and
             not coord_criterion(a, b, Q(0), Q(0), qmul(a, b), p, cfg), label)


def check_dyadic(T, cfg):
    for n in DYADIC_N:
        d = 2 if n % 2 else 3
        c = cfg["C_UNIT"][n]
        norms = unit_norms(2, 0, n, 3)
        T.ok("dyadic-c-unit", c % 2 == 1, "n=%d" % n)
        T.ok("dyadic-c-nonnorm", ((-c) % 8) not in norms, "n=%d" % n)
        W = raw_window(n, c)
        T.ok("dyadic-standard-selfdual", W["o2_dual"] == W["o2"], "n=%d" % n)
        T.ok("dyadic-lambda-lattice", W["lam_closed"], "n=%d" % n)
        T.ok("dyadic-lambda-index", len(W["lam"]) == 16 * 2 ** (d - 1), "n=%d" % n)
        if d == 2:
            T.ok("dyadic-lambda-dual", W["lam_dual"] == W["pset"], "n=%d" % n)
            claim = cfg["PDUAL_D2_IS_P"]
            T.ok("dyadic-p-dual", (W["p_dual"] == W["pset"]) == claim and W["p_dual"] == W["lam"],
                 "n=%d" % n)
        else:
            T.ok("dyadic-lambda-dual", W["lam_dual"] == W["two_lam"], "n=%d" % n)
            T.ok("dyadic-p-dual", W["p_dual"] == W["pset"], "n=%d" % n)
        sd = W["selfdual"]
        T.ok("dyadic-selfdual-count", len(sd) == cfg["S0"][d], "n=%d %d" % (n, len(sd)))
        odd = sum(1 for (M, ev) in sd if not ev)
        even = sum(1 for (M, ev) in sd if ev)
        T.ok("dyadic-parity", (odd, even) == cfg["PARITY"][d], "n=%d" % n)
        if d == 3:
            T.ok("dyadic-even-is-P", [M for (M, ev) in sd if ev] == [W["pset"]], "n=%d" % n)
        F0 = local_density(2, 0, d, 0, -1, cfg)
        mu_minus = qdiv(Q(len(sd)), F0)
        vol = raw_even_volume(n, norms)
        mu_hyp = qdiv(alpha_formula(2, 0, 0, 0), vol)
        T.ok("dyadic-volume-ratio", qeq(qdiv(mu_minus, mu_hyp), Q(cfg["RATIO"][d])),
             "n=%d %s" % (n, qstr(qdiv(mu_minus, mu_hyp))))
    # the non-unit normalisation c0 = 4 at n = 1 gives the same rational
    # plane but a standard lattice that is not self-dual
    norms = unit_norms(2, 0, 1, 3)
    T.ok("dyadic-c0-boundary", 7 not in norms and raw_window(1, 4)["o2_dual"] != raw_window(1, 4)["o2"])


def check_global(T, cfg):
    c, e = global_constant(cfg)
    T.ok("global-constant", qeq(c, cfg["CONST"]) and e == [0, 0, 1], qstr(c))


def check_census(T, cfg):
    rows = cfg["census"]
    if not T.ok("meta-census-parse", rows is not None):
        return
    table = {}
    for r in rows:
        vals = [to_int(r[k]) for k in ("q", "t", "D0", "f")]
        fr = [qparse(r[k]) for k in ("E", "T", "J")]
        if not T.ok("meta-census-syntax", None not in vals and None not in fr):
            continue
        key = (vals[0], vals[1])
        T.ok("meta-census-unique", key not in table, "%d %d" % key)
        table[key] = (vals[2], vals[3], fr)
    expected = sorted((q, t) for q in CENSUS_FIELDS for t in range(-q, q + 1)
                      if t != 0 and t * t < 4 * q and t % q != 0)
    T.ok("meta-census-keys", sorted(table) == expected)
    T.ok("meta-census-order", [k for k in table] == expected)
    for q in CENSUS_FIELDS:
        out = census_masses(q, cfg)
        if not T.ok("census-run", out is not None, "q=%d" % q):
            continue
        res, sqfree = out
        T.ok("census-squarefree-total", sqfree == q ** 6 - q ** 5, "q=%d" % q)
        for t, (E, Tm, J) in sorted(res.items()):
            D = t * t - 4 * q
            if (q, t) not in table:
                continue
            D0, f, (tE, tT, tJ) = table[(q, t)]
            T.ok("census-input", D0 * f * f == D and is_fundamental(D0), "%d %d" % (q, t))
            T.ok("census-elliptic", qeq(E, tE) and qeq(E, closed_E(D0, f)), "%d %d" % (q, t))
            T.ok("census-T", qeq(Tm, tT) and qeq(Tm, closed_T(D0, f, cfg)), "%d %d %s" % (q, t, qstr(Tm)))
            T.ok("census-J", qeq(J, tJ) and qeq(J, closed_J(D0, f, cfg)), "%d %d %s" % (q, t, qstr(J)))


def count_float_constructs():
    """Static count of floating-point constructs in this file: float or
    complex literals, true division, calls of float(), and imports of
    floating-point modules."""
    try:
        with open(os.path.join(PKG_DIR, "verify.py"), "rb") as fh:
            tree = ast.parse(fh.read().decode("utf-8"))
    except (OSError, SyntaxError, UnicodeDecodeError):
        return 1
    float_modules = {"math", "cmath", "decimal", "statistics"}
    count = 0
    for nd in ast.walk(tree):
        kind = type(nd).__name__
        if kind == "Constant":
            count += type(nd.value) in (float, complex)
        elif kind in ("BinOp", "AugAssign"):
            count += type(nd.op).__name__ == "Div"
        elif kind == "Call":
            count += getattr(nd.func, "id", None) == "float"
        elif kind == "Import":
            count += sum(a.name in float_modules for a in nd.names)
        elif kind == "ImportFrom":
            count += nd.module in float_modules
    return count


def base_config():
    files = read_files()
    samples, _ = parse_tsv(files.get("data/samples.tsv"), SAMPLE_HEADER)
    local, _ = parse_tsv(files.get("data/local_factors.tsv"), LOCAL_HEADER)
    census, _ = parse_tsv(files.get("data/curve_census.tsv"), CENSUS_HEADER)
    return {
        "files": files, "samples": samples, "local": local, "census": census,
        "T_DEN": 48, "J_DEN": 8, "CONST": Q(1, 24), "TAU": 2, "SIGN_TARGET": -1,
        "S3_FULL": True, "EPSBAR_SHIFT": False, "INTEGRALITY": True,
        "C_FORMULA_T0": True, "GL2_FULL": True,
        "C_UNIT": {1: 1, 5: 1, 2: -5, 10: -5, 6: -5, 14: -5},
        "NORM_TABLE": {1: {1, 5}, 5: {1, 5}, 2: {1, 3}, 10: {1, 3}, 6: {1, 7}, 14: {1, 7}},
        "FIVE_NONNORM_D3": True, "PDUAL_D2_IS_P": False,
        "S0": {2: 3, 3: 7}, "PARITY": {2: (3, 0), 3: (6, 1)}, "RATIO": {2: 2, 3: 3},
    }


def run_checks(cfg):
    T = Tally()
    check_meta(T, cfg)
    check_samples(T, cfg)
    check_local_table(T, cfg)
    check_models(T, cfg)
    check_pfaff(T, cfg)
    check_dyadic(T, cfg)
    check_global(T, cfg)
    check_census(T, cfg)
    return T


# ---------------------------------------------------------- planted faults

def _edit_row(rows, key, value, field, fn):
    out = [dict(r) for r in rows]
    for r in out:
        if r[key] == value:
            r[field] = fn(r[field])
            break
    return out


def _bump(s):
    n, d = qparse(s)
    return "%d/%d" % Q(n + 1, d)


def _swap_local(rows):
    out = [dict(r) for r in rows]
    idx = [k for k, r in enumerate(out) if (r["l"], r["d"], r["k"]) == ("2", "3", "1")]
    a, b = idx[0], idx[1]
    out[a]["lambda"], out[b]["lambda"] = out[b]["lambda"], out[a]["lambda"]
    return out


def _reorder_local(rows):
    out = [dict(r) for r in rows]
    out[0], out[1] = out[1], out[0]
    return out


def _census_bump(rows):
    out = [dict(r) for r in rows]
    for r in out:
        if (r["q"], r["t"]) == ("5", "2"):
            r["J"] = _bump(r["J"])
    return out


def _tamper_bytes(files):
    out = dict(files)
    raw = bytearray(out["data/samples.tsv"])
    pos = raw.rfind(b"1")
    raw[pos:pos + 1] = b"7"
    out["data/samples.tsv"] = bytes(raw)
    return out


FAULTS = {
    "sample_T_numerator": lambda c: c.update(samples=_edit_row(c["samples"], "id", "S04", "T", _bump)),
    "sample_J_numerator": lambda c: c.update(samples=_edit_row(c["samples"], "id", "S11", "J", _bump)),
    "census_J_numerator": lambda c: c.update(census=_census_bump(c["census"])),
    "local_sign_swap": lambda c: c.update(local=_swap_local(c["local"])),
    "local_row_order": lambda c: c.update(local=_reorder_local(c["local"])),
    "dyadic_norm_group": lambda c: c["NORM_TABLE"].update({6: {1, 3}}),
    "five_is_norm_d3": lambda c: c.update(FIVE_NONNORM_D3=False),
    "h0_over_24_constant": lambda c: c.update(CONST=Q(1, 12)),
    "tamagawa_one": lambda c: c.update(TAU=1),
    "j_subtraction_coefficient": lambda c: c.update(J_DEN=4),
    "t_denominator": lambda c: c.update(T_DEN=24),
    "assembly_sign_product": lambda c: c.update(SIGN_TARGET=1),
    "s3_conductor_sum": lambda c: c.update(S3_FULL=False),
    "dyadic_conditional_mean": lambda c: c.update(EPSBAR_SHIFT=True),
    "integrality_dropped": lambda c: c.update(INTEGRALITY=False),
    "c_reconstruction": lambda c: c.update(C_FORMULA_T0=False),
    "c_non_unit": lambda c: c["C_UNIT"].update({1: 4}),
    "p_dual_d2": lambda c: c.update(PDUAL_D2_IS_P=True),
    "selfdual_count_d3": lambda c: c["S0"].update({3: 6}),
    "census_group_order": lambda c: c.update(GL2_FULL=False),
    "checksum_byte": lambda c: c.update(files=_tamper_bytes(c["files"])),
    "duplicate_sample": lambda c: c.update(samples=c["samples"] + [dict(c["samples"][0])]),
    "missing_sample": lambda c: c.update(samples=c["samples"][:-1]),
    "supersingular_sample": lambda c: c.update(samples=_edit_row(c["samples"], "id", "S05", "t", lambda s: "5")),
}


def fresh_config(base):
    cfg = dict(base)
    for k in ("C_UNIT", "NORM_TABLE", "S0", "PARITY", "RATIO"):
        cfg[k] = {kk: (set(vv) if isinstance(vv, set) else vv) for kk, vv in base[k].items()}
    return cfg


def main(argv):
    base = base_config()
    fo = count_float_constructs()
    if "--list-faults" in argv:
        for name in FAULTS:
            print(name)
        return 0
    if "--force-fail" in argv or "--fault" in argv:
        if "--fault" in argv:
            k = argv.index("--fault")
            names = argv[k + 1:k + 2]
            if not names or names[0] not in FAULTS:
                print("unknown fault")
                return 2
        else:
            names = list(FAULTS)
        rejected = 0
        total_bad = 0
        for name in names:
            cfg = fresh_config(base)
            try:
                FAULTS[name](cfg)
                T = run_checks(cfg)
                bad = T.bad
                where = ",".join(sorted(T.bad_cat))
            except Exception as exc:  # a planted fault may break parsing
                bad = 1
                where = "exception:" + type(exc).__name__
            status = "REJECTED" if bad else "ACCEPTED"
            if bad:
                rejected += 1
            total_bad += bad
            print("FAULT %-28s %s BAD=%d [%s]" % (name, status, bad, where))
        all_rejected = rejected == len(names)
        code = 1 if all_rejected else 3
        print("FAULTS %d REJECTED %d" % (len(names), rejected))
        print("FloatOps=%d BAD=%d EXIT=%d" % (fo, total_bad, code))
        return code
    T = run_checks(fresh_config(base))
    for cat in sorted(T.cat):
        print("%-28s %6d  bad %d" % (cat, T.cat[cat], T.bad_cat.get(cat, 0)))
    for note in T.notes:
        print("NOTE", note)
    bad = T.bad + fo
    code = 0 if bad == 0 else 1
    print("CHECKS %d" % T.checks)
    print("FloatOps=%d BAD=%d EXIT=%d" % (fo, bad, code))
    return code


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
