# -*- coding: utf-8 -*-
"""
tests/test_op01_invariants.py — Exact and symbolic invariant suite for OP-2026-01.

Covers all closed theorems of T-000 and the T-010 findings (Franel A000172 and the
Digital Disjunction Theorem mod 2 / mod 3 vs. the break at p = 5).
All arithmetic is exact (int, Fraction, sympy.Rational/sp.Integer). No floats in
the algebraic verifications; high-precision checks use mmath via sympy.N.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from core.recurrence_engine import run_unified_recurrence  # noqa: E402

STUDY = REPO_ROOT / "studies" / "OP-2026-01_deformed_pascal"


# --------------------------------------------------------------------------
# 1. Dimensional threshold: double root of P_d(t) = 1 - d t + alpha_c t^d
# --------------------------------------------------------------------------
def test_dimensional_threshold_sympy():
    t = sp.Symbol("t")
    for d in (2, 3, 4, 5, 6):
        alpha_c = sp.Integer((d - 1) ** (d - 1))
        P = 1 - d * t + alpha_c * t**d
        tc = sp.Rational(1, d - 1)
        assert sp.simplify(P.subs(t, tc)) == 0, f"P_d({tc}) != 0 for d={d}"
        assert sp.simplify(sp.diff(P, t).subs(t, tc)) == 0, f"P_d'({tc}) != 0 for d={d}"
        assert sp.simplify(sp.diff(P, t, 2).subs(t, tc)) != 0, f"P_d''({tc}) == 0 for d={d}"


# --------------------------------------------------------------------------
# 2. S_4 closed form, complex dominance and high-precision root checks
# --------------------------------------------------------------------------
def test_s4_closed_form_and_complex_dominance_sympy():
    t = sp.Symbol("t")
    # Partial fractions of (1 - 3t + 4t^3)^-1
    expr = 1 / (1 - 3 * t + 4 * t**3)
    pf = sp.apart(expr, t)
    expected = sp.Rational(2, 3) / (1 - 2 * t) ** 2 + sp.Rational(2, 9) / (1 - 2 * t) + sp.Rational(1, 9) / (1 + t)
    assert sp.simplify(pf - expected) == 0, f"Partial fractions mismatch: {pf}"

    # S_4(n) = ((3n+4) 2^(n+1) + (-1)^n) / 9 must match the exact engine for n in [0,30]
    summaries, _ = run_unified_recurrence(max_n=30, gamma=1, beta=0, alpha=4)
    for n, s in enumerate(summaries):
        closed = ((3 * n + 4) * 2 ** (n + 1) + (-1) ** n) // 9
        assert s.layer_sum == closed, f"S_4({n}) mismatch: engine={s.layer_sum} closed={closed}"

    # High-precision complex dominance for alpha in {5,6,10,100}
    for alpha in (5, 6, 10, 100):
        a = sp.Integer(alpha)
        roots = sp.nroots(1 - 3 * t + a * t**3, n=30)
        real_roots = [r for r in roots if abs(sp.im(r)) < sp.Float("1e-25")]
        complex_roots = [r for r in roots if abs(sp.im(r)) >= sp.Float("1e-25")]
        assert len(real_roots) == 1 and len(complex_roots) == 2, f"alpha={alpha}: root structure {roots}"
        t3 = real_roots[0]
        assert t3 < 0, f"alpha={alpha}: real root not negative: {t3}"
        t1, t2 = complex_roots
        rho = sp.Abs(t1)
        theta = sp.Abs(sp.arg(t1))
        # |t3^2 - (rho^2 + 3/alpha)| < 1e-20
        assert abs(t3**2 - (rho**2 + sp.Rational(3, alpha))) < sp.Float("1e-20"), \
            f"alpha={alpha}: t3^2 vs rho^2+3/alpha mismatch"
        assert rho < sp.Abs(t3), f"alpha={alpha}: rho >= |t3|"
        assert 0 < theta < sp.pi / 3, f"alpha={alpha}: theta out of (0, pi/3): {theta}"


# --------------------------------------------------------------------------
# 3. Lorentzian cone point: Hessian signature at (1/2,1/2,1/2)
# --------------------------------------------------------------------------
def test_lorentzian_cone_point_hessian_sympy():
    x, y, z = sp.symbols("x y z")
    H = 1 - (x + y + z) + 4 * x * y * z
    pt = {x: sp.Rational(1, 2), y: sp.Rational(1, 2), z: sp.Rational(1, 2)}
    assert H.subs(pt) == 0
    grad = [sp.diff(H, v).subs(pt) for v in (x, y, z)]
    assert all(g == 0 for g in grad), f"Gradient not zero: {grad}"
    hess = sp.hessian(H, (x, y, z)).subs(pt)
    eig = hess.eigenvals()
    # Exact eigenvalues {4: 1, -2: 2} (Lorentzian signature (1,2))
    expected = {sp.Integer(4): 1, sp.Integer(-2): 2}
    assert dict(eig) == expected, f"Hessian eigenvalues mismatch: {eig}"


# --------------------------------------------------------------------------
# 4. Independent closed-sum oracle vs. the engine (all nodes, n=0..12)
# --------------------------------------------------------------------------
def _oracle_v(alpha: int, i: int, j: int, k: int) -> int:
    n = i + j + k
    total = 0
    for r in range(min(i, j, k) + 1):
        total += (-alpha) ** r * math.factorial(n - 2 * r) // (
            math.factorial(r) * math.factorial(i - r) * math.factorial(j - r) * math.factorial(k - r)
        )
    return total


def test_independent_closed_sum_oracle():
    for alpha in (-1, 0, 1, 4, 5, 6):
        _, layers = run_unified_recurrence(
            max_n=12, gamma=1, beta=0, alpha=alpha, store_layers=set(range(13))
        )
        for n in range(13):
            for (i, j), v in layers[n].items():
                k = n - i - j
                assert v == _oracle_v(alpha, i, j, k), \
                    f"alpha={alpha} node ({i},{j},{k}): engine={v} oracle={_oracle_v(alpha, i, j, k)}"


# --------------------------------------------------------------------------
# 5. Franel identity: C_4(m) = sum_k binom(m,k)^3 (A000172)
# --------------------------------------------------------------------------
def test_franel_identity_alpha_4():
    _, layers = run_unified_recurrence(max_n=42, gamma=1, beta=0, alpha=4, store_layers=set(range(43)))
    for m in range(15):
        n = 3 * m
        franel = sum(math.comb(m, k) ** 3 for k in range(m + 1))
        assert layers[n][(m, m)] == franel, f"C_4({m}) mismatch: engine={layers[n][(m, m)]} franel={franel}"


# --------------------------------------------------------------------------
# 6. Digital Disjunction Theorem mod 2 / mod 3 and the p=5 break
# --------------------------------------------------------------------------
def _poly_truncate(coeffs: dict, degree: int) -> dict:
    return {k: v for k, v in coeffs.items() if k <= degree}


def _poly_mul(a: dict, b: dict) -> dict:
    out: dict = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            out[ka + kb] = out.get(ka + kb, 0) + va * vb
    return out


def test_modular_disjoint_digit_theorem_p2_p3_and_p5_break():
    # F_2(q) = prod_{t=0..6} (1 + 3 q^{2^t} + q^{3*2^t}), truncated to degree 64
    F2 = {0: 1}
    for t in range(7):
        factor = {0: 1, 2**t: 3, 3 * 2**t: 1}
        F2 = _poly_mul(F2, factor)
    F2 = _poly_truncate(F2, 64)
    # F_3(q) = prod_{t=0..4} (1 + 3 q^{3^t} + 6 q^{2*3^t} + q^{3*3^t} + 3 q^{4*3^t} + q^{6*3^t})
    F3 = {0: 1}
    for t in range(5):
        b = 3**t
        factor = {0: 1, b: 3, 2 * b: 6, 3 * b: 1, 4 * b: 3, 6 * b: 1}
        F3 = _poly_mul(F3, factor)
    F3 = _poly_truncate(F3, 64)

    def nonzero_count(alpha: int, p: int, n: int) -> int:
        summaries, _ = run_unified_recurrence(max_n=n, gamma=1, beta=0, alpha=alpha, modulus=p)
        return summaries[n].nonzero_count

    # N_{alpha,2}(n) == [q^n] F_2(q) for alpha in {1,3,5} (odd alpha independence)
    for alpha in (1, 3, 5):
        for n in range(65):
            assert nonzero_count(alpha, 2, n) == F2.get(n, 0), \
                f"N_({alpha},2)({n}) mismatch: {nonzero_count(alpha, 2, n)} vs {F2.get(n, 0)}"
    # N_{alpha,3}(n) == [q^n] F_3(q) for alpha in {1,2,4,5} (alpha not ≡ 0 mod 3)
    for alpha in (1, 2, 4, 5):
        for n in range(65):
            assert nonzero_count(alpha, 3, n) == F3.get(n, 0), \
                f"N_({alpha},3)({n}) mismatch: {nonzero_count(alpha, 3, n)} vs {F3.get(n, 0)}"
    # Exact restoration when p | alpha
    for n in range(65):
        assert nonzero_count(4, 2, n) == nonzero_count(0, 2, n), f"N_(4,2)({n}) != N_(0,2)"
        assert nonzero_count(3, 3, n) == nonzero_count(0, 3, n), f"N_(3,3)({n}) != N_(0,3)"
    # Break of invariance at p=5
    assert nonzero_count(1, 5, 3) == 9, f"N_(1,5)(3) != 9"
    assert nonzero_count(4, 5, 3) == 10, f"N_(4,5)(3) != 10"
    _, l1 = run_unified_recurrence(max_n=3, gamma=1, beta=0, alpha=1, modulus=5, store_layers={3})
    _, l4 = run_unified_recurrence(max_n=3, gamma=1, beta=0, alpha=4, modulus=5, store_layers={3})
    assert l1[3][(1, 1)] == 0, f"V_1(1,1,1) mod 5 != 0"
    assert l4[3][(1, 1)] == 2, f"V_4(1,1,1) mod 5 != 2"


# --------------------------------------------------------------------------
# 7. Sign nucleation exact onset
# --------------------------------------------------------------------------
def test_sign_nucleation_exact_onset():
    # alpha=4: no negative nodes in n in [0,30]
    summaries, _ = run_unified_recurrence(max_n=30, gamma=1, beta=0, alpha=4)
    assert all(s.negative_count == 0 for s in summaries), "alpha=4 has negative nodes"

    # alpha=5: first negative level exactly n=6 with M_5(6)=1 and V_5(2,2,2)=-5
    summaries, l5 = run_unified_recurrence(max_n=6, gamma=1, beta=0, alpha=5, store_layers={6})
    first_neg = next(s.n for s in summaries if s.negative_count > 0)
    assert first_neg == 6, f"alpha=5 first negative level {first_neg} != 6"
    assert summaries[6].negative_count == 1, f"M_5(6)={summaries[6].negative_count} != 1"
    assert l5[6][(2, 2)] == -5, f"V_5(2,2,2)={l5[6][(2,2)]} != -5"

    # alpha=6: first negative level exactly n=5 with M_6(5)=3 and V_6(2,2,1)=V_6(2,1,2)=V_6(1,2,2)=-6
    summaries, l6 = run_unified_recurrence(max_n=5, gamma=1, beta=0, alpha=6, store_layers={5})
    first_neg = next(s.n for s in summaries if s.negative_count > 0)
    assert first_neg == 5, f"alpha=6 first negative level {first_neg} != 5"
    assert summaries[5].negative_count == 3, f"M_6(5)={summaries[5].negative_count} != 3"
    assert l6[5][(2, 2)] == -6 and l6[5][(2, 1)] == -6 and l6[5][(1, 2)] == -6, \
        f"V_6 permutations mismatch: {(l6[5][(2,2)], l6[5][(2,1)], l6[5][(1,2)])}"


# --------------------------------------------------------------------------
# 8. Full Lucas property for all primes p <= 11
# --------------------------------------------------------------------------
def test_full_lucas_property_all_primes():
    # V_alpha(i,j,k) ≡ prod_t V_alpha(i_t, j_t, k_t) (mod p) for all nodes n <= n_max(p)
    n_max = {2: 16, 3: 18, 5: 20, 7: 18, 11: 16}
    for p, nmax in n_max.items():
        for alpha in range(p):
            summaries, layers = run_unified_recurrence(
                max_n=nmax, gamma=1, beta=0, alpha=alpha, modulus=p,
                store_layers=set(range(nmax + 1)),
            )
            # cube values mod p (only n <= 3(p-1) needed for digit triples)
            cube = {}
            for n in range(min(nmax, 3 * (p - 1)) + 1):
                for (i, j), v in layers[n].items():
                    k = n - i - j
                    if i < p and j < p and k < p:
                        cube[(i, j, k)] = int(v) % p
            for n in range(nmax + 1):
                for (i, j), v in layers[n].items():
                    k = n - i - j
                    # digit decomposition base p: product over ALL digit positions
                    prod = 1
                    ii, jj, kk = i, j, k
                    while not (ii == 0 and jj == 0 and kk == 0):
                        it, jt, kt = ii % p, jj % p, kk % p
                        prod = (prod * cube[(it, jt, kt)]) % p
                        ii, jj, kk = ii // p, jj // p, kk // p
                    assert int(v) % p == prod % p, \
                        f"Lucas fails: p={p} alpha={alpha} node=({i},{j},{k}) v={v} prod={prod}"


# --------------------------------------------------------------------------
# 10. p=5 cancellation locus and pointwise support equality A_{5,2} == A_{5,3}
# --------------------------------------------------------------------------
def test_p5_cancellation_locus_and_pointwise_support_equality():
    # Multinomial coefficient (a+b+c-2r; r, a-r, b-r, c-r), exact int arithmetic.
    def multinom(a: int, b: int, c: int, r: int) -> int:
        n = a + b + c
        return math.factorial(n - 2 * r) // (
            math.factorial(r) * math.factorial(a - r)
            * math.factorial(b - r) * math.factorial(c - r)
        )

    # Count, for each triple (a,b,c) in {0..4}^3, the number of indices
    # r in {0..min(a,b,c)} with multinom not congruent to 0 mod 5.
    nonzero_counts = {}
    for a in range(5):
        for b in range(5):
            for c in range(5):
                cnt = sum(
                    1 for r in range(min(a, b, c) + 1)
                    if multinom(a, b, c, r) % 5 != 0
                )
                nonzero_counts[(a, b, c)] = cnt

    # Exactly 5 triples have >= 2 nonzero terms mod 5.
    ge2 = sorted(t for t, cnt in nonzero_counts.items() if cnt >= 2)
    assert ge2 == [(1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1), (2, 2, 2)], \
        f"triples con >=2 términos no nulos mod 5: {ge2}"
    assert len(ge2) == 5, f"esperados 5 triples, obtenidos {len(ge2)}"

    # Pointwise cancellation of V_alpha at those triples (exact mod 5).
    def V(alpha: int, a: int, b: int, c: int) -> int:
        return sum(
            (-alpha) ** r * multinom(a, b, c, r)
            for r in range(min(a, b, c) + 1)
        ) % 5

    # alpha=1: (1,1,1) and the 3 permutations of (1,1,2) cancel (4 cancellations).
    assert all(V(1, *t) == 0 for t in [(1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1)]), \
        "alpha=1: cancelaciones esperadas en (1,1,1) y permutaciones de (1,1,2)"
    assert V(1, 2, 2, 2) == 2, "alpha=1: (2,2,2) no debe cancelarse"
    # alpha=4: only (2,2,2) cancels (1 cancellation).
    assert V(4, 2, 2, 2) == 0, "alpha=4: (2,2,2) debe cancelarse"
    assert all(V(4, *t) != 0 for t in [(1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1)]), \
        "alpha=4: los otros 4 triples no deben cancelarse"

    # K(5,1) = 65 - 4 = 61 and K(5,4) = 65 - 1 = 64 via the exact engine.
    def cube_K(alpha: int, p: int) -> int:
        _, layers = run_unified_recurrence(
            max_n=3 * (p - 1), gamma=1, beta=0, alpha=alpha, modulus=p,
            store_layers=set(range(3 * (p - 1) + 1)),
        )
        K = 0
        for n in range(3 * (p - 1) + 1):
            for (i, j), v in layers[n].items():
                k = n - i - j
                if i < p and j < p and k < p and int(v) % p != 0:
                    K += 1
        return K

    assert cube_K(1, 5) == 61, f"K(5,1)={cube_K(1, 5)} != 61"
    assert cube_K(4, 5) == 64, f"K(5,4)={cube_K(4, 5)} != 64"

    # alpha in {2,3}: 0 cancellations and identical pointwise supports of size 65.
    def support(alpha: int, p: int) -> set:
        _, layers = run_unified_recurrence(
            max_n=3 * (p - 1), gamma=1, beta=0, alpha=alpha, modulus=p,
            store_layers=set(range(3 * (p - 1) + 1)),
        )
        sup = set()
        for n in range(3 * (p - 1) + 1):
            for (i, j), v in layers[n].items():
                k = n - i - j
                if i < p and j < p and k < p and int(v) % p != 0:
                    sup.add((i, j, k))
        return sup

    sup2 = support(2, 5)
    sup3 = support(3, 5)
    assert sup2 == sup3, "A_{5,2} != A_{5,3} punto a punto"
    assert len(sup2) == 65, f"|A_{5,2}|={len(sup2)} != 65"
    assert len(sup3) == 65, f"|A_{5,3}|={len(sup3)} != 65"


# --------------------------------------------------------------------------
# 11. First sign change of S_5(n) and p=7 / p=11 polynomial distinctness
# --------------------------------------------------------------------------
def test_S5_first_sign_change_and_p7_p11_distinctness():
    # Exact layer sums S_5(n) for n = 0..15 (alpha = 5, exact int engine).
    summaries, _ = run_unified_recurrence(max_n=15, gamma=1, beta=0, alpha=5)
    S5 = [s.layer_sum for s in summaries]
    assert all(isinstance(x, int) for x in S5), "S_5(n) no es entero exacto"
    first_neg = next(n for n, s in enumerate(S5) if s < 0)
    assert first_neg == 11, f"primer n con S_5(n)<0 es {first_neg}, esperado 11"
    assert S5[10] > 0, f"S_5(10)={S5[10]} no es positivo"
    assert S5[11] < 0, f"S_5(11)={S5[11]} no es negativo"

    # p=7 and p=11: all P_{p,alpha}(q) distinct pairwise over {0..p-1}^3.
    def cube_poly(alpha: int, p: int) -> tuple:
        _, layers = run_unified_recurrence(
            max_n=3 * (p - 1), gamma=1, beta=0, alpha=alpha, modulus=p,
            store_layers=set(range(3 * (p - 1) + 1)),
        )
        poly = [0] * (3 * (p - 1) + 1)
        for n in range(3 * (p - 1) + 1):
            for (i, j), v in layers[n].items():
                k = n - i - j
                if i < p and j < p and k < p and int(v) % p != 0:
                    poly[i + j + k] += 1
        return tuple(poly)

    for p in (7, 11):
        polys = [cube_poly(a, p) for a in range(p)]
        assert len({tuple(P) for P in polys}) == p, \
            f"p={p}: los P_{{p,alpha}} no son distintos dos a dos"


# --------------------------------------------------------------------------
# 9. Exact Lucas digit counts and p=5 equivalence P_{5,2} == P_{5,3}
# --------------------------------------------------------------------------
def test_exact_lucas_digit_counts_and_p5_equivalence():
    def cube_poly(alpha: int, p: int):
        summaries, layers = run_unified_recurrence(
            max_n=3 * (p - 1), gamma=1, beta=0, alpha=alpha, modulus=p,
            store_layers=set(range(3 * (p - 1) + 1)),
        )
        poly = [0] * (3 * (p - 1) + 1)
        K = 0
        for n in range(3 * (p - 1) + 1):
            for (i, j), v in layers[n].items():
                k = n - i - j
                if i < p and j < p and k < p and int(v) % p != 0:
                    poly[i + j + k] += 1
                    K += 1
        return K, poly

    K5 = [cube_poly(a, 5)[0] for a in range(5)]
    assert K5 == [35, 61, 65, 65, 64], f"K(5,alpha) mismatch: {K5}"
    _, P2 = cube_poly(2, 5)
    _, P3 = cube_poly(3, 5)
    assert P2 == P3, "P_{5,2} != P_{5,3}"

    # Polynomial expansion prod_{t=0..2} P_{5,alpha}(q^{5^t}) == N_{alpha,5}(n) for n in [0,40]
    for alpha in (1, 2, 3, 4):
        _, P = cube_poly(alpha, 5)
        # build product up to degree 40
        prod = {0: 1}
        for t in range(3):
            step = 5**t
            newp = {}
            for d, c in prod.items():
                for e, ce in enumerate(P):
                    if ce:
                        newp[d + e * step] = newp.get(d + e * step, 0) + c * ce
            prod = {d: c for d, c in newp.items() if d <= 40}
        summaries, _ = run_unified_recurrence(max_n=40, gamma=1, beta=0, alpha=alpha, modulus=5)
        for n in range(41):
            assert summaries[n].nonzero_count == prod.get(n, 0), \
                f"N_({alpha},5)({n}) mismatch: {summaries[n].nonzero_count} vs {prod.get(n, 0)}"
