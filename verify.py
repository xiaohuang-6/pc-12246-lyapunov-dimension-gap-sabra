#!/usr/bin/env python3
"""
Standalone verification script for PC-12246:
"Sharp concavity bounds, conditional Lieb-Thirring critical-dimension gap,
Sabra shell-model bounds, and finite-window 300-run Sabra audit for the
intermittency correction to the Lyapunov dimension of turbulence"

Verifies:
  1. Theorem 1 (flint.arb, 256-bit): multifractal fixed-point law
     zeta(gamma) + gamma = d, critical dimension d_MF = 4, sharp two-sided
     concavity bounds from zeta(2) and zeta(9/4) with explicit extremal
     attainment, comparison gamma_MF(3) vs uniform-scale Ruelle gamma_R(3),
     and counterexample concave zeta with gamma_MF(3) > gamma_R(3).
  2. Theorem 2 (flint.arb, 256-bit): conditional critical-dimension gap
     d_LT = 2 < 3 < 4 = d_MF for the displayed scalar L^{(d+2)/2} Lieb-Thirring
     estimate under cutoff-model scaling, Jensen inequality check comparing
     pointwise and coarse-grained moments at q=(d+2)/4 (including q=5/4 at d=3),
     controlled-forcing algebraic check, plus numerical check of the
     traceless-symmetric strain eigenvalue bound max|lambda_i| <= sqrt((d-1)/d)*||S||_F.
  3. Theorem 3 (exact algebra + flint.arb): Sabra shell-model energy/helicity
     conservation, exact Jacobian quadratic-form identity and trace bound
     Tr(DN(u) T) <= sum_n w_n C_n(u) over random contractions 0 <= T <= I,
     unconditional mean-dissipation bound (Theorem 3b), S_p-conditional
     upper-bound slopes 2/((1 + zeta_p/p) ln lambda) with explicit closed-form
     constant C (Theorem 3c), p = 3 sign reversal, and explicit qualification
     of the admissible infimum over P_adm (including p_* = 2/3 < 1 example,
     boundary example p_* = 1, and flat-chord counterexample zeta_flat(p) =
     min(2p/3, 1) with steady Sabra states showing p_k -> p_*+ is sufficient
     but not necessary for equality with p_*/ln lambda).
  4. Proposition 4: power-law onset-offset overshoot identity, pure logarithmic
     hinge downward-bias check (slope alpha/2 for two equidistant points and
     exact covariance formula), and low-Re deficit criterion on the Sabra grid.
  5. Finite-time, finite-window statistical audit (Decimal ROUND_FLOOR/
     ROUND_CEILING + flint.arb) of all 300 Sabra shell-model runs (44 low/
     moderate-Re + 256 independent high-Re runs): SHA-256 integrity, D_KY
     spectrum recomputation consistency, stationarity balance, plausible
     stiff-tail / QR-floor diagnosis (fraction in stiff shells, n=N-1 ratio
     to ln(eps_mach)/dt, 13 unfloored viscous shells, without claiming
     exclusive QR-floor attribution), low-Re deficit, EIV diagnostic,
     Re_eps = eps^(1/3) / nu regression, ensemble replication, cluster/
     level-mean OLS, curvature vs log-correction, zeta_2/4/6, lambda_max and
     h_KS scaling, and empirical check of Theorem 3(b)-(c) on all runs.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from pathlib import Path

import flint
import numpy as np

# ---------------------------------------------------------------------------
# Precision configuration
# ---------------------------------------------------------------------------
flint.ctx.prec = 256
arb = flint.arb
getcontext().prec = 50

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"

EXPECTED_SHA256 = {
    "sabra_lowre.json": "e27f2109ce49b6835eb2aa1bae34a508cbaebbcc373c59d3076f48982b8367f0",
    "sabra_highre_0.json": "0d262072742b1ee7acbe4bef01e6b2fa50a2292bb70b36451e957f74bd1bca06",
    "sabra_highre_1.json": "408572919e8efc3a3afa329d16e7ffc15960290fcbad3d19540431acfb4c2eae",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def arb_bisect_root(fn, lo: arb, hi: arb, tol: arb = arb("1e-50")) -> arb:
    """Certified interval bisection for a strictly increasing continuous fn with fn(lo) < 0 < fn(hi)."""
    flo = fn(lo)
    fhi = fn(hi)
    assert flo < 0, f"Expected fn(lo) < 0, got {flo}"
    assert fhi > 0, f"Expected fn(hi) > 0, got {fhi}"
    for _ in range(400):
        mid = (lo + hi) * arb(0.5)
        fmid = fn(mid)
        if fmid < 0:
            lo = mid
        elif fmid > 0:
            hi = mid
        else:
            return mid
        if hi - lo < tol:
            break
    # Return rigorous interval hull containing the root
    return (lo + hi) * arb(0.5) + arb(0).union((hi - lo) * arb(0.5)).union(-(hi - lo) * arb(0.5))


def arb_interval_from_bounds(lo: arb, hi: arb) -> arb:
    mid = (lo.lower() + hi.upper()) * arb(0.5)
    rad = (hi.upper() - lo.lower()) * arb(0.5)
    return arb(mid.mid(), rad.upper())


def arb_bisect_enclosure(fn, lo_f: float, hi_f: float, iters: int = 200) -> arb:
    """Return a certified arb ball strictly enclosing the unique root of increasing fn in [lo_f, hi_f]."""
    lo = arb(lo_f)
    hi = arb(hi_f)
    assert fn(lo) < 0 and fn(hi) > 0
    for _ in range(iters):
        mid = (lo.lower() + hi.upper()) * arb(0.5)
        mid_pt = arb(mid.mid())  # exact midpoint
        fm = fn(mid_pt)
        if fm < 0:
            lo = mid_pt
        elif fm > 0:
            hi = mid_pt
        else:
            return mid_pt
        if float(hi - lo) < 1e-45:
            break
    return arb_interval_from_bounds(lo, hi)


def arb_outward_dec(x: arb, places: int, mode: str) -> Decimal:
    """Certified outward-rounded Decimal string from an arb ball.
    mode='floor': returns d <= x.lower() (certified via arb(d) <= x).
    mode='ceil':  returns d >= x.upper() (certified via x <= arb(d)).
    """
    scale = 10 ** places
    y = x * arb(scale)
    if mode == "floor":
        n = int(math.floor(float(y.mid()))) + 1
        while not (arb(n) <= y):
            n -= 1
        d = Decimal(n) / Decimal(scale)
        assert arb(str(d)) <= x, f"floor failed: {d} vs {x}"
    elif mode == "ceil":
        n = int(math.ceil(float(y.mid()))) - 1
        while not (y <= arb(n)):
            n += 1
        d = Decimal(n) / Decimal(scale)
        assert x <= arb(str(d)), f"ceil failed: {d} vs {x}"
    else:
        raise ValueError(mode)
    return d.quantize(Decimal(10) ** (-places))


def fmt_arb(x: arb, digits: int = 10) -> str:
    return f"{float(x.mid()):.{digits}f}"


def assert_strict_lt(a: arb, b: arb, msg: str) -> None:
    assert a < b, f"FAIL {msg}: {a} not < {b}"


def assert_strict_gt(a: arb, b: arb, msg: str) -> None:
    assert a > b, f"FAIL {msg}: {a} not > {b}"


# ---------------------------------------------------------------------------
# Multifractal scaling functions zeta(p) in flint.arb
# ---------------------------------------------------------------------------
def zeta_k41(p: arb) -> arb:
    return p / arb(3)


def zeta_sl(p: arb) -> arb:
    """She-Leveque (1994): p/9 + 2*(1 - (2/3)^(p/3))."""
    return p / arb(9) + arb(2) * (arb(1) - (arb(2) / arb(3)) ** (p / arb(3)))


def zeta_k62(mu_str: str):
    mu = arb(mu_str)
    def fn(p: arb) -> arb:
        return p / arb(3) - (mu / arb(18)) * p * (p - arb(3))
    return fn


def zeta_pmodel(p1_str: str):
    p1 = arb(p1_str)
    p2 = arb(1) - p1
    ln2 = arb(2).log()
    def fn(p: arb) -> arb:
        q = p / arb(3)
        return arb(1) - (p1 ** q + p2 ** q).log() / ln2
    return fn


def zeta_beta(c_str: str):
    c = arb(c_str)
    def fn(p: arb) -> arb:
        if p == 0:
            return arb(0)
        return (p / arb(3)) * (arb(1) - c) + c
    return fn


def zeta_counterexample(p: arb) -> arb:
    """Concave non-decreasing zeta with zeta(0)=0, zeta(3)=1, zeta'(9/4) = 2/5 > 1/3."""
    a = arb(2) / arb(5) * p
    return a if a < arb(1) else arb(1)


# ---------------------------------------------------------------------------
# Part 1 & 2: Certified verification of Theorems 1 and 2
# ---------------------------------------------------------------------------
def verify_theorems_1_and_2() -> dict:
    print("=" * 72)
    print("PART 1 & 2: THEOREMS 1-2 (CERTIFIED 256-BIT FLINT.ARB VERIFICATION)")
    print("=" * 72)
    ln2 = arb(2).log()
    k41_sabra = arb(3) / (arb(2) * ln2)
    models = [
        ("K41", zeta_k41, False),
        ("She-Leveque (1994)", zeta_sl, True),
        ("K62 log-normal mu=0.20", zeta_k62("0.20"), True),
        ("K62 log-normal mu=0.25", zeta_k62("0.25"), True),
        ("K62 log-normal mu=0.30", zeta_k62("0.30"), True),
        ("p-model p1=0.70 (MS87)", zeta_pmodel("0.70"), True),
        ("beta-model c=0.17", zeta_beta("0.17"), True),
    ]

    summary_models = {}
    for name, zf, intermittent in models:
        # Check exact normalizations zeta(0)=0, zeta(3)=1
        assert zf(arb(0)).contains(0), f"{name}: zeta(0) != 0"
        assert zf(arb(3)).contains(1), f"{name}: zeta(3) != 1"

        # Certified root of zeta(gamma) + gamma = 3
        g_mf = arb_bisect_enclosure(lambda p: zf(p) + p - arb(3), 0.5, 3.0)
        z2 = zf(arb(2))
        z94 = zf(arb(9) / arb(4))
        z154 = zf(arb(15) / arb(4))

        # Sharp zeta(2) concavity bracket (Theorem 1c)
        g2_lo = arb(6) / (arb(2) + z2)
        g2_hi = (arb(5) - arb(3) * z2) / (arb(2) - z2)
        assert g2_lo.lower() <= g_mf.upper() and g_mf.lower() <= g2_hi.upper(), f"{name}: outside zeta(2) bracket"

        # Sharp zeta(9/4) concavity bracket (Theorem 1c)
        g94_lo = (arb(18) - arb(12) * z94) / (arb(7) - arb(4) * z94)
        g94_hi = arb(27) / (arb(9) + arb(4) * z94)
        assert g94_lo.lower() <= g_mf.upper() and g_mf.lower() <= g94_hi.upper(), f"{name}: outside zeta(9/4) bracket"

        # Uniform-scale Ruelle exponent gamma_R(3) = 45/16 - (3/4)*zeta(9/4)
        g_r = arb(45) / arb(16) - (arb(3) / arb(4)) * z94

        # Global L^{5/2} Lieb-Thirring exponent gamma_LT(3) and self-consistent gamma_LT_sc(3) = (3/5)*gamma_MF(5)
        g_lt = arb(9) / arb(4) + (arb(9) / arb(20)) * (arb(5) / arb(4) - z154)
        g_5 = arb_bisect_enclosure(lambda p: zf(p) + p - arb(5), 2.0, 5.0)
        g_lt_sc = (arb(3) / arb(5)) * g_5

        # CJVP (1993) max Lyapunov exponent & Sabra optimal p_* (zeta(p*)+p*=2)
        g_2 = arb_bisect_enclosure(lambda p: zf(p) + p - arb(2), 0.5, 2.0)
        a_cjvp = g_2 - arb(1)
        s_p2 = arb(2) / ((arb(1) + z2 / arb(2)) * ln2)
        s_pstar = g_2 / ln2

        if intermittent:
            assert_strict_lt(g_mf, arb(9) / arb(4), f"{name}: g_mf < 9/4")
            assert_strict_lt(g_r, arb(9) / arb(4), f"{name}: g_r < 9/4")
            assert_strict_lt(g_mf, g_r, f"{name}: g_mf < g_r")
            assert_strict_gt(g_lt, arb(9) / arb(4), f"{name}: g_lt > 9/4")
            assert_strict_gt(g_lt_sc, g_lt, f"{name}: g_lt_sc > g_lt")
            assert_strict_lt(a_cjvp, arb(1) / arb(2), f"{name}: a_cjvp < 1/2")
            assert_strict_lt(s_p2, k41_sabra, f"{name}: s_p2 < k41_sabra")
            assert_strict_lt(s_pstar, k41_sabra, f"{name}: s_pstar < k41_sabra")
            if name == "beta-model c=0.17":
                # beta-model is affine on [2, 3], so it attains g2_hi exactly!
                assert abs(g_mf - g2_hi) < arb("1e-40")
        else:
            assert g_mf.contains(arb(9) / arb(4))
            assert g_r.contains(arb(9) / arb(4))
            assert g_lt.contains(arb(9) / arb(4))
            assert g_lt_sc.contains(arb(9) / arb(4))
            assert a_cjvp.contains(arb(1) / arb(2))
            assert s_p2.contains(k41_sabra)

        g2_lo_s = arb_outward_dec(g2_lo, 5, "floor")
        g2_hi_s = arb_outward_dec(g2_hi, 5, "ceil")
        g94_lo_s = arb_outward_dec(g94_lo, 5, "floor")
        g94_hi_s = arb_outward_dec(g94_hi, 5, "ceil")
        if intermittent:
            assert arb(str(g2_lo_s)) <= g_mf <= arb(str(g2_hi_s)), f"{name}: g_mf outside printed z2 bracket"
            assert arb(str(g94_lo_s)) <= g_mf <= arb(str(g94_hi_s)), f"{name}: g_mf outside printed z94 bracket"
        else:
            # Exact K41 point 9/4 = 2.25 (arb 1-ulp ball around 2/3 gives outward [2.24999, 2.25001])
            assert arb(str(g2_lo_s)) <= arb(9) / arb(4) <= arb(str(g2_hi_s))
            assert arb(str(g94_lo_s)) <= arb(9) / arb(4) <= arb(str(g94_hi_s))

        print(
            f"  {name:23s} | MF={fmt_arb(g_mf,6)} [{g2_lo_s},{g2_hi_s}] "
            f"z9/4:[{g94_lo_s},{g94_hi_s}] R={fmt_arb(g_r,6)} | "
            f"LT={fmt_arb(g_lt,6)} LT_sc={fmt_arb(g_lt_sc,6)} | "
            f"a_CJVP={fmt_arb(a_cjvp,5)} s_p2={fmt_arb(s_p2,5)} s_p*={fmt_arb(s_pstar,5)}"
        )
        summary_models[name] = {
            "gamma_MF_3": float(g_mf.mid()),
            "gamma_MF_3_z2_bracket_outward": [str(g2_lo_s), str(g2_hi_s)],
            "gamma_MF_3_z94_bracket_outward": [str(g94_lo_s), str(g94_hi_s)],
            "gamma_R_3": float(g_r.mid()),
            "gamma_LT_3": float(g_lt.mid()),
            "gamma_LT_sc_3": float(g_lt_sc.mid()),
            "alpha_CJVP": float(a_cjvp.mid()),
            "sabra_slope_p2": float(s_p2.mid()),
            "sabra_slope_pstar": float(s_pstar.mid()),
        }

    # Verify exact concavity of She-Leveque (zeta''(p) < 0) and p-model (p1=0.7)
    ln32 = (arb(3) / arb(2)).log()
    sl_d2_at_0 = -(arb(2) / arb(9)) * (ln32 ** 2)
    assert sl_d2_at_0 < 0
    # Verify exact attainment of BOTH Theorem 1(c) endpoints at z = 7/10
    z = arb(7) / arb(10)
    g_lo = arb(6) / (arb(2) + z)
    g_hi = (arb(5) - arb(3) * z) / (arb(2) - z)
    s_plus = arb(2) * (arb(1) - z) / (arb(3) * z)
    assert arb(0) <= s_plus and s_plus < z / arb(2)
    assert arb(1) - z < z / arb(2) and arb(1) - z >= 0
    def z_ext_plus(p: arb) -> arb:
        a = (z / arb(2)) * p
        b = arb(1) + s_plus * (p - arb(3))
        return a if a < b else b
    def z_ext_minus(p: arb) -> arb:
        a = (z / arb(2)) * p
        b = z + (arb(1) - z) * (p - arb(2))
        return a if a < b else b
    assert z_ext_plus(arb(0)).contains(0) and z_ext_plus(arb(2)).contains(z) and z_ext_plus(arb(3)).contains(1)
    assert z_ext_minus(arb(0)).contains(0) and z_ext_minus(arb(2)).contains(z) and z_ext_minus(arb(3)).contains(1)
    assert (z_ext_plus(g_lo) + g_lo - arb(3)).contains(0)
    assert (z_ext_minus(g_hi) + g_hi - arb(3)).contains(0)
    print(
        f"  Exact endpoint attainment at zeta(2)=7/10: "
        f"gamma_-={g_lo.mid().str(12)} (=20/9), gamma_+={g_hi.mid().str(12)} (=29/13)"
    )

    # Verify Theorem 1(d) counterexample: zeta_ce(p) = min(2p/5, 1)
    g_mf_ce = arb(15) / arb(7)
    g_r_ce = arb(171) / arb(80)
    assert (zeta_counterexample(g_mf_ce) + g_mf_ce - arb(3)).contains(0)
    assert (arb(45) / arb(16) - arb(3) / arb(4) * zeta_counterexample(arb(9) / arb(4)) - g_r_ce).contains(0)
    assert_strict_gt(g_mf_ce, g_r_ce, "counterexample MF > R")
    print(f"  Counterexample min(2p/5, 1): gamma_MF=15/7={fmt_arb(g_mf_ce,6)} > gamma_R=171/80={fmt_arb(g_r_ce,6)} (CERTIFIED)")

    # Verify Theorem 2 dimension sweep d = 1..5 for She-Leveque, K62 mu=0.25, p-model p1=0.70
    print("\n  Theorem 2 critical-dimension gap sweep (d_LT = 2 < 3 < 4 = d_MF):")
    for name, zf in [("She-Leveque", zeta_sl), ("K62 mu=0.25", zeta_k62("0.25")), ("p-model 0.70", zeta_pmodel("0.70"))]:
        row = []
        for d in [1, 2, 3, 4, 5]:
            ad = arb(d)
            k41_d = arb(3) * ad / arb(4)
            g_mf_d = arb_bisect_enclosure(lambda p, dd=ad, f=zf: f(p) + p - dd, 0.1, d + 0.5)
            p_lt = arb(3) * (ad + arb(2)) / arb(4)
            g_lt_d = k41_d + (arb(3) * ad / (arb(4) * (ad + arb(2)))) * ((ad + arb(2)) / arb(4) - zf(p_lt))
            g_dp2 = arb_bisect_enclosure(lambda p, dd=ad, f=zf: f(p) + p - (dd + arb(2)), 0.5, d + 2.5)
            g_lt_sc_d = (ad / (ad + arb(2))) * g_dp2
            if d < 4:
                assert_strict_lt(g_mf_d, k41_d, f"{name} d={d} MF < K41")
            elif d == 4:
                assert g_mf_d.contains(arb(3)), f"{name} d=4 MF == 3"
            else:
                assert_strict_gt(g_mf_d, k41_d, f"{name} d={d} MF > K41")
            if d < 2:
                assert_strict_lt(g_lt_d, k41_d, f"{name} d={d} LT < K41")
                assert_strict_lt(g_lt_sc_d, k41_d, f"{name} d={d} LT_sc < K41")
            elif d == 2:
                assert g_lt_d.contains(arb(3) / arb(2)), f"{name} d=2 LT == 3/2"
                assert g_lt_sc_d.contains(arb(3) / arb(2)), f"{name} d=2 LT_sc == 3/2"
            else:
                assert_strict_gt(g_lt_d, k41_d, f"{name} d={d} LT > K41")
                assert_strict_gt(g_lt_sc_d, k41_d, f"{name} d={d} LT_sc > K41")
            row.append(f"d={d}:MF({float(g_mf_d-k41_d):+.4f}),LT({float(g_lt_d-k41_d):+.4f}),LTsc({float(g_lt_sc_d-k41_d):+.4f})")
        print(f"    {name:12s}: " + " | ".join(row))

    # Check traceless symmetric strain eigenvalue bound max|lam_i| <= sqrt((d-1)/d) * ||S||_F
    rng = np.random.default_rng(12246)
    max_excess = 0.0
    for d in [2, 3, 4, 5]:
        bound_fac = math.sqrt((d - 1.0) / d)
        for _ in range(250):
            A = rng.normal(size=(d, d))
            S = 0.5 * (A + A.T)
            S -= (np.trace(S) / d) * np.eye(d)
            ev = np.linalg.eigvalsh(S)
            frob = np.linalg.norm(S, "fro")
            excess = np.max(np.abs(ev)) / frob - bound_fac
            max_excess = max(max_excess, excess)
            assert excess <= 1e-12
    print(f"  Traceless strain eigenvalue bound (1000 matrices, d=2..5): max ratio excess = {max_excess:.3e} <= 0 (PASS)")

    # Verify Theorem 2(b) Jensen inequality: coarse-grained < pointwise for q=(d+2)/4 > 1 (e.g. d=3, q=5/4)
    # Using exact non-uniform field eps = (0, 2) (mean 1) and a periodic box coarse-graining example
    jensen_results = {}
    for d in [1, 2, 3, 4]:
        q = arb(d + 2) / arb(4)
        coarse_m = ((arb(0) + arb(2)) / arb(2)) ** q
        pointwise_m = (arb(0) ** q + arb(2) ** q) / arb(2)
        if d > 2:
            assert_strict_lt(coarse_m, pointwise_m, f"Jensen d={d} q={fmt_arb(q,2)} coarse < pointwise")
        elif d == 2:
            assert coarse_m.contains(arb(1)) and pointwise_m.contains(arb(1))
        else:
            assert_strict_gt(coarse_m, pointwise_m, f"Jensen d={d} q={fmt_arb(q,2)} coarse > pointwise")
        jensen_results[f"d{d}_q{float(q.mid()):.2f}"] = [float(coarse_m.mid()), float(pointwise_m.mid())]
    # Periodic 1D profile eps(x) = 1 + 0.8*sin(2*pi*x) coarse-grained over window width r=0.25 (q=5/4)
    xs_grid = np.linspace(0.0, 1.0, 4096, endpoint=False)
    eps_prof = 1.0 + 0.8 * np.sin(2.0 * math.pi * xs_grid)
    win = 1024  # r = 0.25
    eps_cg = np.convolve(np.concatenate([eps_prof, eps_prof[: win - 1]]), np.ones(win) / win, mode="valid")
    cg_54 = float(np.mean(eps_cg ** 1.25))
    pt_54 = float(np.mean(eps_prof ** 1.25))
    assert cg_54 < pt_54
    print(f"  Theorem 2(b) Jensen check (eps=(0,2), q=5/4 at d=3): coarse={jensen_results['d3_q1.25'][0]:.6f} < pointwise={jensen_results['d3_q1.25'][1]:.6f} (d=2, q=1: equal)")
    print(f"  Theorem 2(b) periodic box coarse-graining (r=0.25, q=5/4): <eps_r^(5/4)>={cg_54:.6f} < <eps^(5/4)>={pt_54:.6f} (PASS)")

    # Verify Theorem 2(a) controlled-forcing algebraic bound (sigma_f >= 0, Delta_f >= 0)
    d_cf, c_lt, nu_cf, V_cf, A_cf, sf_cf, Df_cf = arb(3), arb("0.1"), arb("1e-3"), arb(8), arb(100), arb(2), arb(5)
    B_cf = A_cf ** (arb(2) / (d_cf + arb(2))) + sf_cf * V_cf ** (arb(2) / (d_cf + arb(2)))
    m_term1 = (arb(2) ** (d_cf / arb(2))) * V_cf * ((((A_cf / V_cf) ** (arb(2) / (d_cf + arb(2)))) + sf_cf) / (c_lt * nu_cf)) ** (d_cf / arb(2))
    m_term2 = (V_cf ** (arb(2) / (d_cf + arb(2)))) * ((arb(2) * Df_cf) / (c_lt * nu_cf)) ** (d_cf / (d_cf + arb(2)))
    m_thr = m_term1 if m_term1 > m_term2 else m_term2
    X_test = (V_cf ** (-arb(2) / d_cf)) * (m_thr ** ((d_cf + arb(2)) / d_cf)) * arb("1.0001")
    rhs_cf = B_cf * (X_test ** (d_cf / (d_cf + arb(2)))) + Df_cf - c_lt * nu_cf * X_test
    assert_strict_lt(rhs_cf, arb(0), "Theorem 2(a) controlled forcing negative past threshold")
    print(f"  Theorem 2(a) controlled-forcing threshold check (d=3, sigma_f=2, Delta_f=5): rhs={float(rhs_cf.mid()):.3e} < 0 (PASS)")

    # Verify Proposition 4: (a) power-law onset overshoot, (b) pure log hinge downward bias
    g0 = arb(223) / arb(100)
    rec = arb(100)
    re = arb(500)
    r_val = (rec / re) ** g0
    slope_local = g0 / (arb(1) - r_val)
    assert_strict_gt(slope_local, g0, "Proposition 4(a) local slope > g0")
    print(f"  Proposition 4(a) power-law offset (g0=2.23, Re/Re_c=5): local log-slope = {fmt_arb(slope_local,6)} > {fmt_arb(g0,6)} (PASS)")

    alpha0 = arb(3) / (arb(2) * ln2)
    # Two points equidistant from cutoff on opposite sides: x = -delta, +delta -> slope = alpha0 / 2
    delta_h = arb("1.5")
    x1, x2 = -delta_h, delta_h
    y1, y2 = arb(0), alpha0 * delta_h
    slope_2pt = (y2 - y1) / (x2 - x1)
    assert slope_2pt.contains(alpha0 / arb(2)), f"Expected alpha0/2, got {slope_2pt}"
    # General asymmetric sample identity: 0 < slope = alpha0 * (Var(x+) + mean(x-)*mean(x+)) / Var(x) < alpha0
    xs_h = np.array([-1.0, -0.5, 0.5, 1.0, 2.0, 3.0])
    xp_h = np.maximum(0.0, xs_h)
    xm_h = np.maximum(0.0, -xs_h)
    ys_h = float(alpha0.mid()) * xp_h
    slope_asym = float(np.cov(xs_h, ys_h, ddof=0)[0, 1] / np.var(xs_h, ddof=0))
    slope_form = float(alpha0.mid()) * (np.var(xp_h, ddof=0) + xm_h.mean() * xp_h.mean()) / (np.var(xp_h, ddof=0) + np.var(xm_h, ddof=0) + 2.0 * xm_h.mean() * xp_h.mean())
    assert abs(slope_asym - slope_form) < 1e-12 and 0.0 < slope_asym < float(alpha0.mid())
    print(f"  Proposition 4(b) hinge law D=alpha0*max(0,ln(Re/Re_c)): 2pt slope={fmt_arb(slope_2pt,6)} (=alpha0/2), asym={slope_asym:.6f} < {fmt_arb(alpha0,6)} (PASS)")

    # Also compute Sabra-specific model note: K62 mu=0.25 at d=3, She-Leveque d=3 exact intervals
    return {
        "k41_sabra_lnRe_slope": float(k41_sabra.mid()),
        "models": summary_models,
        "counterexample_MF_gt_R": [float(g_mf_ce.mid()), float(g_r_ce.mid())],
        "strain_bound_max_excess": max_excess,
        "jensen_coarse_vs_pointwise": jensen_results,
        "jensen_periodic_box_q54": [cg_54, pt_54],
        "prop4b_hinge_2pt_ratio": 0.5,
        "prop4b_hinge_asym_ratio": slope_asym / float(alpha0.mid()),
    }


# ---------------------------------------------------------------------------
# Part 3: Exact algebraic & certified verification of Theorem 3 (Sabra bounds)
# ---------------------------------------------------------------------------
def sabra_alpha_weights(lam: float, eps: float) -> dict[int, float]:
    """Exact rational/real weights alpha_d(lam, eps) in Theorem 3(a)."""
    return {
        -2: 0.5 / lam,
        -1: 0.5 * (abs(eps) / lam + 1.0),
        1: 0.5 * (abs(1.0 - eps) + abs(eps) * lam),
        2: 0.5 * abs(1.0 - eps) * lam,
    }


def sabra_exact_ub_from_S2(nu: float, S2: np.ndarray, lam: float = 2.0, eps: float = 0.5) -> tuple[float, int]:
    """Exact Theorem 3(c) discrete-Lambda bound evaluated directly from empirical S2[n]."""
    wts = sabra_alpha_weights(lam, eps)
    wsum = sum(wts.values())
    N = len(S2)
    kn = np.array([lam ** n for n in range(N)], dtype=np.float64)
    Cn_mean = np.zeros(N)
    Cn_sq = np.zeros(N)
    for n in range(N):
        cm = cs = 0.0
        for d, a in wts.items():
            idx = n + d
            if 0 <= idx < N:
                cm += a * kn[n] * math.sqrt(S2[idx])
                cs += a * (kn[n] ** 2) * S2[idx]
        Cn_mean[n] = cm
        Cn_sq[n] = wsum * cs
    best = float("inf")
    best_ns = -1
    for ns in range(N):
        Lam = nu * kn[ns] ** 2
        head = 2.0 * np.sum(Cn_mean[: ns + 1]) - 2.0 * nu * np.sum(kn[: ns + 1] ** 2)
        tail = 0.0
        for n in range(ns + 1, N):
            tail += Cn_sq[n] / (2.0 * nu * (kn[n] ** 2 - kn[ns] ** 2))
        m_ub = 2.0 * (ns + 1) + (head + tail) / Lam
        if m_ub < best:
            best = m_ub
            best_ns = ns
    return best, best_ns


def sabra_unconditional_ub(nu: float, eps_mean: float, k0: float = 1.0, lam: float = 2.0, eps_hel: float = 0.5) -> float:
    """Exact Theorem 3(b) unconditional mean-dissipation upper bound on D_KY.
    Uses: Tr(J(u) T) <= A_uncond * sqrt(2m) * sqrt(eps/nu) - 2*nu*k0^2*(lam^m - 1)/(lam^2 - 1),
    where A_uncond = sum_{d in {-2,-1,1,2}} alpha_d * lam^(-d).
    """
    wts = sabra_alpha_weights(lam, eps_hel)
    A_unc = sum(a * (lam ** (-d)) for d, a in wts.items())
    k_eta = (eps_mean / (nu ** 3)) ** 0.25
    # Find smallest m > 0 such that 2*(lam^m - 1)/(lam^2 - 1) >= A_unc * sqrt(2m) * (k_eta / k0)^2
    rhs_fac = A_unc * (k_eta / k0) ** 2
    lo, hi = 0.0, 2.0 * math.log(max(k_eta / k0, 2.0)) / math.log(lam) + 20.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        lhs = 2.0 * (lam ** mid - 1.0) / (lam ** 2 - 1.0)
        rhs = rhs_fac * math.sqrt(2.0 * mid)
        if lhs >= rhs:
            hi = mid
        else:
            lo = mid
    return hi


def verify_theorem_3() -> dict:
    print("\n" + "=" * 72)
    print("PART 3: THEOREM 3 (SABRA SHELL-MODEL EXACT IDENTITIES & UPPER BOUNDS)")
    print("=" * 72)
    rng = np.random.default_rng(20261220)

    def eval_nl(u, k, a, b, c):
        N = len(u)
        out = np.zeros(N, dtype=np.complex128)
        for n in range(N):
            s = 0j
            if n + 2 < N:
                s += a * k[n + 1] * u[n + 2] * np.conj(u[n + 1])
            if n + 1 < N and n - 1 >= 0:
                s += b * k[n] * u[n + 1] * np.conj(u[n - 1])
            if n - 2 >= 0:
                s -= c * k[n - 1] * u[n - 1] * u[n - 2]
            out[n] = 1j * s
        return out

    def eval_dnl(u, v, k, a, b, c):
        N = len(u)
        out = np.zeros(N, dtype=np.complex128)
        for n in range(N):
            s = 0j
            if n + 2 < N:
                s += a * k[n + 1] * (v[n + 2] * np.conj(u[n + 1]) + u[n + 2] * np.conj(v[n + 1]))
            if n + 1 < N and n - 1 >= 0:
                s += b * k[n] * (v[n + 1] * np.conj(u[n - 1]) + u[n + 1] * np.conj(v[n - 1]))
            if n - 2 >= 0:
                s -= c * k[n - 1] * (v[n - 1] * u[n - 2] + u[n - 1] * v[n - 2])
            out[n] = 1j * s
        return out

    # Test conservation, quadratic-form identity, and trace bound for 5 (lam, eps) pairs
    param_pairs = [(2.0, 0.5), (1.5, 0.3), (2.0, -0.5), (2.5, 0.8), (2.0, 1.0)]
    max_trace_gap = -1e9
    max_identity_err = 0.0
    max_cons_err = 0.0
    for lam, eps in param_pairs:
        a, b, c = 1.0, -eps, eps - 1.0
        N = 10
        k = np.array([lam ** n for n in range(N)])
        wts = sabra_alpha_weights(lam, eps)
        for _ in range(40):
            u = rng.normal(size=N) + 1j * rng.normal(size=N)
            v = rng.normal(size=N) + 1j * rng.normal(size=N)
            nu_nl = eval_nl(u, k, a, b, c)
            # Energy conservation for all eps (since a + b + c = 0)
            e_err = abs(np.real(np.sum(np.conj(u) * nu_nl)))
            max_cons_err = max(max_cons_err, e_err)
            assert e_err < 1e-10
            if lam == 2.0 and eps == 0.5:
                h_err = abs(np.real(np.sum(((-1.0) ** np.arange(N)) * k * np.conj(u) * nu_nl)))
                assert h_err < 1e-9
            # Exact quadratic-form identity
            lhs = np.real(np.sum(np.conj(v) * eval_dnl(u, v, k, a, b, c)))
            rhs = 0.0
            for r in range(N):
                if r >= 2:
                    rhs += (a + b) * k[r - 1] * np.real(1j * u[r] * np.conj(v[r - 1]) * np.conj(v[r - 2]))
                if r >= 1 and r + 1 < N:
                    rhs -= (a + c) * k[r] * np.real(1j * u[r] * v[r - 1] * np.conj(v[r + 1]))
                if r + 2 < N:
                    rhs -= (b + c) * k[r + 1] * np.real(1j * u[r] * v[r + 1] * np.conj(v[r + 2]))
            id_err = abs(lhs - rhs)
            max_identity_err = max(max_identity_err, id_err)
            assert id_err < 1e-9
            # Trace bound over random self-adjoint contraction 0 <= T <= I
            J = np.zeros((2 * N, 2 * N))
            for j in range(2 * N):
                ej = np.zeros(N, dtype=np.complex128)
                ej[j // 2] = 1.0 if j % 2 == 0 else 1j
                dj = eval_dnl(u, ej, k, a, b, c)
                for i in range(N):
                    J[2 * i, j] = dj[i].real
                    J[2 * i + 1, j] = dj[i].imag
            Q, _ = np.linalg.qr(rng.normal(size=(2 * N, 2 * N)))
            mu = rng.uniform(0.0, 1.0, size=2 * N)
            T = Q @ np.diag(mu) @ Q.T
            tr = float(np.trace(J @ T))
            w = np.array([T[2 * n, 2 * n] + T[2 * n + 1, 2 * n + 1] for n in range(N)])
            assert np.all(w >= -1e-12) and np.all(w <= 2.0 + 1e-12)
            ub = sum(
                w[n] * sum(wt * k[n] * abs(u[n + d]) for d, wt in wts.items() if 0 <= n + d < N)
                for n in range(N)
            )
            assert tr <= ub + 1e-9, f"Trace bound violated: {tr} > {ub}"
            max_trace_gap = max(max_trace_gap, tr - ub)

    # Certified flint.arb verification of Theorem 3(c) closed-form constant for lam=2, eps=1/2, p=2
    lam_a = arb(2)
    ln2 = lam_a.log()
    wts_a = [(-2, arb(1) / arb(4)), (-1, arb(5) / arb(8)), (1, arb(3) / arb(4)), (2, arb(1) / arb(2))]
    A_a = sum(wt for _, wt in wts_a)
    assert A_a.contains(arb(17) / arb(8))
    A_unc = sum(wt * (lam_a ** (-d)) for d, wt in wts_a)
    # 1/4*4 + 5/8*2 + 3/4*(1/2) + 1/2*(1/4) = 1 + 5/4 + 3/8 + 1/8 = 11/4 = 2.75!
    assert A_unc.contains(arb(11) / arb(4)), f"Expected A_unc=11/4, got {A_unc}"

    # Verify synthetic scaling slope of Theorem 3(c) for p=2, zeta_2=0.725, K_2=0.75
    zp = arb("0.725")
    p_a = arb(2)
    K2 = arb("0.75")
    A2 = sum(wt * (lam_a ** (-d * zp / p_a)) for d, wt in wts_a)
    B2 = A_a * sum(wt * (lam_a ** (-d * zp)) for d, wt in wts_a)
    s0 = arb(2)
    r_head = lam_a ** (arb(1) - zp / p_a)
    head_c = arb(2) * A2 * K2.sqrt() / (arb(1) - arb(1) / r_head) * lam_a ** (-(arb(1) + zp / p_a) * s0)
    # Rigorous tail bound: sum_{l>=1} lam^((2-zp)*l) / (lam^(2l) - 1) <= (4/3) * sum_{l>=1} lam^(-zp*l)
    # because 1/(1 - 4^-l) <= 4/3 for all l >= 1!
    tail_geom_ub = (arb(4) / arb(3)) / (lam_a ** zp - arb(1))
    tail_c_ub = arb(2) * (arb(1) / arb(4)) * B2 * K2 * tail_geom_ub * lam_a ** (-(p_a + zp) * s0)
    neg_c_asym = -arb(2) / (arb(1) - arb(1) / (lam_a ** 2))
    # Universal bound (valid for every n_* >= 0, N >= 1): use -2 instead of -2/(1-lam^-2)
    # 2*(n_*+1) - 2 = 2*n_* < 2*s + 2
    C_univ = arb(2) * s0 + arb(2) + head_c + tail_c_ub
    C_asym = arb(2) * s0 + arb(4) + head_c + tail_c_ub + neg_c_asym
    slope_p2 = arb(2) / ((arb(1) + zp / p_a) * ln2)
    k41 = arb(3) / (arb(2) * ln2)
    assert_strict_lt(slope_p2, k41, "Sabra p=2 slope < K41")
    print(f"  Energy/helicity conservation max error: {max_cons_err:.3e}")
    print(f"  Exact <v, DN(u)v> identity max error (200 trials, 5 param sets): {max_identity_err:.3e}")
    print(f"  Exact Tr(DN(u)T) <= sum w_n C_n max (tr - ub): {max_trace_gap:.3e} <= 0")
    print(f"  Unconditional A_uncond(lam=2, eps=1/2) = 11/4 = {fmt_arb(A_unc, 6)}")
    C_univ_ub = arb_outward_dec(C_univ, 5, "ceil")
    C_asym_ub = arb_outward_dec(C_asym, 5, "ceil")
    assert C_univ <= arb(str(C_univ_ub)) and C_asym <= arb(str(C_asym_ub))
    print(f"  Theorem 3(c) p=2, zeta_2=0.725, K_2=0.75: slope={fmt_arb(slope_p2,6)} < K41={fmt_arb(k41,6)}, C_univ <= {C_univ_ub} (C_asym <= {C_asym_ub}, n_*->inf limit)")

    # Verify Theorem 3(c) p_* qualification:
    # 1) General concave zeta with h_min > -1 can have p_* < 1 (below admissible p > 1):
    #    zeta_low(p) = min(2p, 2 - p/3): zeta(0)=0, zeta(3)=1, h_min=-1/3>-1, p_*=2/3 < 1,
    #    and zeta(p) < p only for p > 3/2, giving inf slope 1/ln(2) > (2/3)/ln(2) = p_*/ln(2).
    def z_low(p: arb) -> arb:
        a = arb(2) * p
        b = arb(2) - p / arb(3)
        return a if a < b else b
    assert z_low(arb(0)).contains(0) and z_low(arb(3)).contains(1)
    assert (z_low(arb(2) / arb(3)) + arb(2) / arb(3) - arb(2)).contains(0)
    assert_strict_gt(z_low(arb(1)), arb(1), "zeta_low(1) > 1 violates zeta_p < p")
    assert (z_low(arb(3) / arb(2)) - arb(3) / arb(2)).contains(0)
    slope_low_adm_inf = arb(2) / ((arb(1) + z_low(arb(3) / arb(2)) / (arb(3) / arb(2))) * ln2)
    slope_low_pstar = (arb(2) / arb(3)) / ln2
    assert_strict_gt(slope_low_adm_inf, slope_low_pstar, "zeta_low admissible inf slope > p_*/ln(2)")
    # 2) Non-decreasing boundary example: zeta_bdry(p) = min(p, 1) -> p_* = 1 (on boundary of p > 1)
    def z_bdry(p: arb) -> arb:
        return p if p < arb(1) else arb(1)
    assert z_bdry(arb(0)).contains(0) and z_bdry(arb(3)).contains(1)
    assert (z_bdry(arb(1)) + arb(1) - arb(2)).contains(0)
    slope_bdry_p1 = arb(1) / ln2
    print(f"  Theorem 3(c) p_* qualification: zeta_low has p_*=2/3 < 1 (adm inf slope={fmt_arb(slope_low_adm_inf,6)} > p_*/ln2={fmt_arb(slope_low_pstar,6)}); zeta_bdry has p_*=1 (lim p->1+ slope={fmt_arb(slope_bdry_p1,6)})")

    # 3) Flat-chord counterexample showing p_k -> p_*+ is sufficient, NOT necessary:
    #    zeta_flat(p) = min(2p/3, 1) with u_n = (n+1)*2^(-2n/3), lam=2, U=k0=1,
    #    and constant additive forcing for arbitrary N >= 1 and nu > 0:
    #    p_* = 6/5, P_adm = (3/2, inf) (distance 3/10 from p_*), yet inf slope = 6/(5*ln 2) = p_*/ln 2.
    def z_flat(p: arb) -> arb:
        a = (arb(2) * p) / arb(3)
        return a if a < arb(1) else arb(1)
    assert z_flat(arb(0)).contains(0) and z_flat(arb(3)).contains(1)
    p_star_flat = arb(6) / arb(5)
    p_kink_flat = arb(3) / arb(2)
    assert (z_flat(p_star_flat) + p_star_flat - arb(2)).contains(0)
    assert (z_flat(p_kink_flat) - arb(1)).contains(0)
    assert (p_kink_flat - p_star_flat - arb(3) / arb(10)).contains(0)
    slope_flat_pstar = p_star_flat / ln2
    slope_flat_adm_inf = arb(2) / ((arb(1) + z_flat(p_kink_flat) / p_kink_flat) * ln2)
    assert (slope_flat_adm_inf - slope_flat_pstar).contains(0)
    # Check exact steady-state forcing cancellation for sample (N, nu) and envelope behavior
    max_steady_res = 0.0
    for N_t in (1, 2, 5, 12):
        for nu_t in (1.0, 1e-3, 1e-8):
            eps_t = 0.5
            a_t, b_t, c_t = 1.0, -eps_t, eps_t - 1.0
            u_t = [complex((n + 1) * (2.0 ** (-2.0 * n / 3.0)), 0.0) for n in range(N_t)]
            def _gu(idx: int) -> complex:
                return u_t[idx] if 0 <= idx < N_t else 0.0j
            nl_t = [
                1j * (
                    a_t * (2.0 ** (n + 1)) * _gu(n + 2) * _gu(n + 1).conjugate()
                    + b_t * (2.0 ** n) * _gu(n + 1) * _gu(n - 1).conjugate()
                    - c_t * (2.0 ** (n - 1)) * _gu(n - 1) * _gu(n - 2)
                )
                for n in range(N_t)
            ]
            f_t = [-(nl_t[n] - nu_t * ((2.0 ** n) ** 2) * u_t[n]) for n in range(N_t)]
            max_steady_res = max(max_steady_res, *(abs(nl_t[n] - nu_t * ((2.0 ** n) ** 2) * u_t[n] + f_t[n]) for n in range(N_t)))
    assert max_steady_res == 0.0
    # Verify envelope divergence on (1, 3/2] and certified finite bound K_p on (3/2, inf)
    for p_ex in (1.1, 1.2, 1.35, 1.5):
        r0 = (1 + 0) ** p_ex
        r100 = (100 + 1) ** p_ex
        assert r100 > r0 * 100.0
    for p_ad in (1.51, 2.0, 3.0, 5.0):
        delta_p = arb(str(p_ad)) * arb(2) / arb(3) - arb(1)
        p_ad_a = arb(str(p_ad))
        K_p_a = (lam_a ** delta_p) * ((p_ad_a / (arb(1).exp() * delta_p * ln2)) ** p_ad_a)
        for n_chk in (0, 1, 5, 20, 100, 500):
            lhs_chk = (arb(n_chk + 1) ** p_ad_a) * (lam_a ** (-delta_p * arb(n_chk)))
            assert lhs_chk <= K_p_a, f"Envelope violated for p={p_ad}, n={n_chk}"
        slope_ad_a = arb(2) / ((arb(1) + arb(1) / p_ad_a) * ln2)
        assert_strict_gt(slope_ad_a, slope_flat_pstar, f"zeta_flat slope at p={p_ad} > p_*/ln(2)")
    print(f"  Theorem 3(c) flat-chord counterexample: zeta_flat=min(2p/3,1) has p_*=6/5, P_adm=(3/2,inf) (gap 3/10), steady_res={max_steady_res:.1e}, inf slope={fmt_arb(slope_flat_adm_inf,6)} == p_*/ln2={fmt_arb(slope_flat_pstar,6)} (sufficient, not necessary)")

    return {
        "max_cons_err": max_cons_err,
        "max_identity_err": max_identity_err,
        "max_trace_gap": max_trace_gap,
        "A_sum": float(A_a.mid()),
        "A_uncond": float(A_unc.mid()),
        "slope_p2_z0725": float(slope_p2.mid()),
        "C_univ_p2_z0725_K075_ub": str(C_univ_ub),
        "C_asym_p2_z0725_K075_ub": str(C_asym_ub),
        "pstar_low_counterexample": "2/3",
        "pstar_low_adm_inf_slope": float(slope_low_adm_inf.mid()),
        "pstar_low_naive_slope": float(slope_low_pstar.mid()),
        "pstar_bdry_example": "1",
        "flat_chord_pstar": "6/5",
        "flat_chord_adm_inf_slope": float(slope_flat_adm_inf.mid()),
        "flat_chord_pstar_slope": float(slope_flat_pstar.mid()),
        "flat_chord_steady_res": max_steady_res,
    }


# ---------------------------------------------------------------------------
# Part 4: Certified Decimal + flint.arb statistical audit of 300 Sabra runs
# ---------------------------------------------------------------------------
def ols_decimal(xs: list[float], ys: list[float]) -> dict:
    """Exact 50-digit Decimal OLS with certified slope, intercept, SE, RMSE."""
    n = len(xs)
    assert n >= 3 and n == len(ys)
    dx = [Decimal(repr(float(v))) for v in xs]
    dy = [Decimal(repr(float(v))) for v in ys]
    dn = Decimal(n)
    mx = sum(dx) / dn
    my = sum(dy) / dn
    sxx = sum((x - mx) ** 2 for x in dx)
    sxy = sum((x - mx) * (y - my) for x, y in zip(dx, dy))
    slope = sxy / sxx
    intercept = my - slope * mx
    rss = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(dx, dy))
    mse = rss / Decimal(n - 2)
    rmse = (rss / dn).sqrt()
    se = (mse / sxx).sqrt()
    return {
        "n": n,
        "slope": float(slope),
        "intercept": float(intercept),
        "se": float(se),
        "rmse": float(rmse),
        "slope_dec": slope,
        "se_dec": se,
    }


def ols_multivariate(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n, p = X.shape
    s2 = float(np.sum(resid ** 2) / (n - p))
    cov = s2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    return beta, se, rmse, cov


def cr1_ols(X: np.ndarray, y: np.ndarray, clusters: list) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """OLS with CR1 cluster-robust standard errors (clustered by viscosity level)."""
    beta, se_iid, rmse, _ = ols_multivariate(X, y)
    resid = y - X @ beta
    n, p = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    uniq = sorted(set(clusters))
    G = len(uniq)
    meat = np.zeros((p, p))
    for g in uniq:
        m = np.array([c == g for c in clusters])
        s = X[m].T @ resid[m]
        meat += np.outer(s, s)
    scale = (G / (G - 1.0)) * ((n - 1.0) / (n - p))
    cov_cr1 = scale * XtX_inv @ meat @ XtX_inv
    se_cr1 = np.sqrt(np.diag(cov_cr1))
    return beta, se_iid, se_cr1, rmse


def cluster_bootstrap_slope(groups: list[tuple[np.ndarray, np.ndarray]], n_boot: int = 10000, seed: int = 12246) -> tuple[float, float]:
    """Deterministic wild/pairs bootstrap resampling whole viscosity levels (conservative cluster CI)."""
    rng = np.random.default_rng(seed)
    k = len(groups)
    slopes = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, k, size=k)
        # Ensure at least 2 distinct levels
        while np.all(idx == idx[0]):
            idx = rng.integers(0, k, size=k)
        xs = np.concatenate([groups[i][0] for i in idx])
        ys = np.concatenate([groups[i][1] for i in idx])
        mx = xs.mean()
        my = ys.mean()
        slopes[b] = np.sum((xs - mx) * (ys - my)) / np.sum((xs - mx) ** 2)
    return float(np.quantile(slopes, 0.005)), float(np.quantile(slopes, 0.995))


def verify_sabra_audit() -> dict:
    print("\n" + "=" * 72)
    print("PART 4: FINITE-TIME, FINITE-WINDOW STATISTICAL AUDIT OF 300 SABRA RUNS")
    print("=" * 72)

    # 1. Verify SHA-256 checksums
    for fname, expected in EXPECTED_SHA256.items():
        fpath = DATA_DIR / fname
        got = sha256_file(fpath)
        assert got == expected, f"SHA-256 mismatch for {fname}: {got} != {expected}"
        print(f"  SHA-256 OK: {fname} ({got[:16]}...)")

    lowre = json.loads((DATA_DIR / "sabra_lowre.json").read_text())["runs"]
    hr0 = json.loads((DATA_DIR / "sabra_highre_0.json").read_text())["runs"]
    hr1 = json.loads((DATA_DIR / "sabra_highre_1.json").read_text())["runs"]
    hr = hr0 + hr1
    all_runs = lowre + hr

    assert len(lowre) == 44 and all(r["valid"] for r in lowre)
    assert len(hr0) == 128 and all(r["valid"] for r in hr0)
    assert len(hr1) == 128 and all(r["valid"] for r in hr1)
    print(
        f"  Validity: lowre={len(lowre)}/44 (Re in [{min(r['Re'] for r in lowre):.2f}, {max(r['Re'] for r in lowre):.3e}]), "
        f"highre={len(hr)}/256 (Re in [{min(r['Re'] for r in hr):.3e}, {max(r['Re'] for r in hr):.3e}])"
    )

    # 2. Internal D_KY consistency, stationarity balance & plausible stiff-tail / QR-floor diagnosis
    max_dky_err = 0.0
    for r in all_runs:
        csum = 0.0
        dky_calc = float(len(r["lyapunov_spectrum"]))
        for j, lv in enumerate(r["lyapunov_spectrum"]):
            if csum + lv < 0.0:
                dky_calc = 0.0 if j == 0 else j + csum / abs(lv)
                break
            csum += lv
        max_dky_err = max(max_dky_err, abs(dky_calc - r["D_KY"]))
    assert max_dky_err < 1e-5
    bals = [abs(r["eps_mean"] / r["eps_inject_mean"] - 1.0) for r in hr]
    tr_errs = [abs(r["sum_lyap"] - r["sum_visc_exact"]) / abs(r["sum_visc_exact"]) for r in hr]
    stiff_fracs = []
    for r in hr:
        nu_r, N_r, dt_r = r["nu"], r["N"], r["t_measure"] / r["n_qr"]
        lam_r = r["lyapunov_spectrum"]
        stiff_diff = sum(
            (lam_r[2 * n] + lam_r[2 * n + 1]) - (-2.0 * nu_r * (4.0 ** n))
            for n in range(N_r)
            if nu_r * (4.0 ** n) * dt_r > 10.0
        )
        stiff_fracs.append(stiff_diff / (r["sum_lyap"] - r["sum_visc_exact"]))
    print(f"  Internal D_KY recomputation max |err| (300 runs): {max_dky_err:.3e}")
    print(f"  Finite measurement window t_measure (highre): {sorted(set(r['t_measure'] for r in hr))}")
    print(f"  Stationarity |eps/eps_inj - 1| (highre): median={np.median(bals):.4f}, max={max(bals):.4f}")
    print(f"  Raw global trace_err (highre): [{min(tr_errs):.4f}, {max(tr_errs):.4f}] (plausible stiff-tail diagnosis; {min(stiff_fracs):.6f}..{max(stiff_fracs):.6f} in shells with nu*k_n^2*dt>10)")

    # Verify exact -nu*k_n^2 matching on unfloored viscous shells well above j_ky, and top-shell ratio to ln(eps_mach)/dt
    by_nu = {}
    for r in all_runs:
        by_nu.setdefault(r["nu"], []).append(r)

    top_floor_ratios = []
    max_unfloored_rel = 0.0
    n_unfloored_checked = 0
    for nu_t in sorted(k for k in by_nu if k <= 2e-6):
        rs = by_nu[nu_t]
        N_t = rs[0]["N"]
        spec = np.mean([r["lyapunov_spectrum"] for r in rs], axis=0)
        dt_avg = float(np.mean([r["t_measure"] / r["n_qr"] for r in rs]))
        floor_est = math.log(2.220446049250313e-16) / dt_avg
        top_floor_ratios.append(float(spec[2 * (N_t - 1)] / floor_est))
        j_max = max(r["j_ky"] for r in rs)
        for n in range(N_t):
            stiff = nu_t * (4.0 ** n) * dt_avg
            if 1.0 <= stiff <= 10.0:
                assert 2 * n > j_max + 4, f"Shell {n} too close to j_ky={j_max}"
                ex = -nu_t * (4.0 ** n)
                for idx in (2 * n, 2 * n + 1):
                    rel = abs(spec[idx] - ex) / abs(ex)
                    max_unfloored_rel = max(max_unfloored_rel, rel)
                    assert rel < 0.005, f"Unfloored shell mismatch nu={nu_t}, n={n}, stiff={stiff:.2f}, rel={rel}"
                n_unfloored_checked += 1
    assert n_unfloored_checked >= 12
    print(f"  Stiffest shell n=N-1 ratio to ln(eps_mach)/dt (8 levels): [{min(top_floor_ratios):.3f}, {max(top_floor_ratios):.3f}] (consistent with QR floor; not exclusive)")
    print(f"  Unfloored viscous shell match to -nu*k_n^2 ({n_unfloored_checked} shells with 1<=nu*k_n^2*dt<=10, >=5 modes past j_ky): max rel err = {max_unfloored_rel:.4%} (< 0.5%)")

    # 3. Exact K41 reference slope in arb and Decimal (ROUND_CEILING/ROUND_FLOOR)
    ln2_arb = arb(2).log()
    k41_arb = arb(3) / (arb(2) * ln2_arb)
    k41_lo = arb_outward_dec(k41_arb, 12, "floor")
    k41_hi = arb_outward_dec(k41_arb, 12, "ceil")
    k41_f = float(k41_arb.mid())
    print(f"  K41 ref 3/(2 ln 2) certified in [{k41_lo}, {k41_hi}]")

    # 4. Complete regression audit
    def report(label: str, sub: list[dict], xfn, yfn, ref: float):
        res = ols_decimal([xfn(r) for r in sub], [yfn(r) for r in sub])
        z = (res["slope"] - ref) / res["se"]
        print(f"  {label:32s} (n={res['n']:3d}): {res['slope']:.6f} ± {res['se']:.6f} | z={z:+7.2f} | ratio={res['slope']/ref:.6f} | rmse={res['rmse']:.4f}")
        return res

    fn_lnRe = lambda r: math.log(r["Re"])
    fn_ln1nu = lambda r: -math.log(r["nu"])
    fn_lnRe_e = lambda r: math.log(r["eps_mean"]) / 3.0 - math.log(r["nu"])
    fn_neta = lambda r: r["n_eta"]
    fn_dky = lambda r: r["D_KY"]

    print("\n  --- Raw D_KY vs ln(Re) and n_eta (showing low-Re onset & EIV effects) ---")
    r_orig_all = report("orig all (nu=1e-2..5e-6) lnRe", lowre, fn_lnRe, fn_dky, k41_f)
    r_orig_ch = report("orig nu<=2e-3 lnRe", [r for r in lowre if r["nu"] <= 2e-3], fn_lnRe, fn_dky, k41_f)
    r_hr0_re = report("highre_0 lnRe", hr0, fn_lnRe, fn_dky, k41_f)
    r_hr1_re = report("highre_1 lnRe", hr1, fn_lnRe, fn_dky, k41_f)
    r_hr_re = report("highre BOTH lnRe", hr, fn_lnRe, fn_dky, k41_f)
    r_hr_ne = report("highre BOTH n_eta (ref=2)", hr, fn_neta, fn_dky, 2.0)

    # Confirm laminar & onset deficits explain orig 2.3161 upward slope, vs hinge law downward bias on same grid
    assert all(r["D_KY"] == 0.0 for r in by_nu[1e-2])
    assert abs(r_orig_all["slope"] - 2.316103) < 1e-5
    assert r_orig_ch["slope"] < k41_f
    assert r_hr0_re["slope"] < k41_f and r_hr1_re["slope"] < k41_f
    lowre_xs = [fn_lnRe(r) for r in lowre]
    xc_hinge = float(np.mean([fn_lnRe(r) for r in by_nu[1e-2]])) + 0.1
    hinge_lowre_slope = ols_decimal(lowre_xs, [2.132314 * max(0.0, x - xc_hinge) for x in lowre_xs])["slope"]
    assert hinge_lowre_slope < 2.132314
    print(f"  Proposition 4(b) hinge on lowre lnRe grid (x_c={xc_hinge:.3f}, alpha0=2.132314): slope={hinge_lowre_slope:.6f} < 2.132314 (downward bias)")

    # Within-level fluctuations (EIV attenuation diagnostic)
    d_dky, d_re = [], []
    for nu in sorted(k for k in by_nu if k <= 2e-6):
        rs = by_nu[nu]
        my = np.mean([r["D_KY"] for r in rs])
        mr = np.mean([math.log(r["Re"]) for r in rs])
        for r in rs:
            d_dky.append(r["D_KY"] - my)
            d_re.append(math.log(r["Re"]) - mr)
    within = ols_decimal(d_re, d_dky)
    within_corr = float(np.corrcoef(d_re, d_dky)[0, 1])
    print(f"  Within-nu fluctuation D_KY vs lnRe (highre): slope={within['slope']:.4f} ± {within['se']:.4f}, corr={within_corr:.4f}")

    print("\n  --- Exact invariant ln(Re_eps) = (1/3) ln(eps) - ln(nu) & -ln(nu) ---")
    r_hr0_e = report("highre_0 lnRe_eps", hr0, fn_lnRe_e, fn_dky, k41_f)
    r_hr1_e = report("highre_1 lnRe_eps", hr1, fn_lnRe_e, fn_dky, k41_f)
    r_hr_e = report("highre BOTH lnRe_eps", hr, fn_lnRe_e, fn_dky, k41_f)
    r_all2e5_e = report("all nu<=2e-5 lnRe_eps", [r for r in all_runs if r["nu"] <= 2e-5], fn_lnRe_e, fn_dky, k41_f)
    r_all5e4_e = report("all nu<=5e-4 lnRe_eps", [r for r in all_runs if r["nu"] <= 5e-4], fn_lnRe_e, fn_dky, k41_f)
    r_hr_nu = report("highre BOTH -ln(nu)", hr, fn_ln1nu, fn_dky, k41_f)
    r_all2e5_nu = report("all nu<=2e-5 -ln(nu)", [r for r in all_runs if r["nu"] <= 2e-5], fn_ln1nu, fn_dky, k41_f)

    # Certified 5-sigma upper bound (strictly below k41_lo!) for highre BOTH and all nu<=5e-4
    for lbl, rr in [("highre BOTH lnRe_eps", r_hr_e), ("all nu<=2e-5 lnRe_eps", r_all2e5_e), ("all nu<=5e-4 lnRe_eps", r_all5e4_e)]:
        ub5 = (rr["slope_dec"] + Decimal(5) * rr["se_dec"]).quantize(Decimal("1e-6"), rounding=ROUND_CEILING)
        assert ub5 < k41_lo, f"{lbl}: 5-sigma upper bound {ub5} not < K41 {k41_lo}"
        print(f"  CERTIFIED 5-sigma UB ({lbl}): {ub5} < {k41_lo} (margin={float(k41_lo - ub5):.6f})")

    # Level-mean OLS (no within-level correlation)
    print("\n  --- Level-mean OLS (viscosity-level averages) ---")
    for lbl, nu_cut in [("highre (8 levels)", 2e-6), ("nu<=2e-5 (11 levels)", 2e-5), ("nu<=5e-4 (15 levels)", 5e-4)]:
        nus = sorted((k for k in by_nu if k <= nu_cut), reverse=True)
        gx_re = [float(np.mean([math.log(r["Re"]) for r in by_nu[nu]])) for nu in nus]
        gx_e = [float(np.mean([fn_lnRe_e(r) for r in by_nu[nu]])) for nu in nus]
        gx_nu = [-math.log(nu) for nu in nus]
        gy = [float(np.mean([r["D_KY"] for r in by_nu[nu]])) for nu in nus]
        re_m = ols_decimal(gx_re, gy)
        e_m = ols_decimal(gx_e, gy)
        nu_m = ols_decimal(gx_nu, gy)
        print(
            f"    {lbl:22s}: lnRe={re_m['slope']:.5f}±{re_m['se']:.5f} (z={(re_m['slope']-k41_f)/re_m['se']:+.2f}) | "
            f"lnRe_eps={e_m['slope']:.5f}±{e_m['se']:.5f} (z={(e_m['slope']-k41_f)/e_m['se']:+.2f}) | "
            f"-ln(nu)={nu_m['slope']:.5f}±{nu_m['se']:.5f} (z={(nu_m['slope']-k41_f)/nu_m['se']:+.2f})"
        )
        assert e_m["slope"] + 5 * e_m["se"] < k41_f

    # Cluster bootstrap 99% CI (resampling whole viscosity levels)
    groups_hr = [
        (np.array([fn_lnRe_e(r) for r in by_nu[nu]]), np.array([r["D_KY"] for r in by_nu[nu]]))
        for nu in sorted(k for k in by_nu if k <= 2e-6)
    ]
    ci_lo, ci_hi = cluster_bootstrap_slope(groups_hr, n_boot=10000)
    assert ci_hi < k41_f
    print(f"  Cluster bootstrap 99% CI (highre 8 levels, 10000 resamples): [{ci_lo:.6f}, {ci_hi:.6f}] < K41={k41_f:.6f}")

    # CR1 cluster-robust SEs (clustering by viscosity level, accounting for shared discrete-shell phase)
    print("\n  --- CR1 cluster-robust SEs (lnRe_eps) ---")
    cr1_summary = {}
    for lbl, cut in [("highre (8 levels)", 2e-6), ("nu<=2e-5 (11 levels)", 2e-5), ("nu<=5e-4 (15 levels)", 5e-4)]:
        sub_c = [r for r in all_runs if r["nu"] <= cut]
        xc_l = np.array([fn_lnRe_e(r) for r in sub_c])
        yc_l = np.array([r["D_KY"] for r in sub_c])
        cl_l = [r["nu"] for r in sub_c]
        bc, _, scc, _ = cr1_ols(np.column_stack([np.ones_like(xc_l), xc_l]), yc_l, cl_l)
        zc = (bc[1] - k41_f) / scc[1]
        ub5_cr1 = (Decimal(repr(float(bc[1]))) + Decimal(5) * Decimal(repr(float(scc[1])))).quantize(Decimal("1e-6"), rounding=ROUND_CEILING)
        assert ub5_cr1 < k41_lo
        print(f"    {lbl:22s}: {bc[1]:.6f} ± {scc[1]:.6f} (CR1 z={zc:+.2f}, 5-sigma CR1 UB={ub5_cr1} < {k41_lo})")
        cr1_summary[lbl] = {"slope": float(bc[1]), "se_cr1": float(scc[1]), "z_cr1": float(zc), "ub5_cr1": str(ub5_cr1)}

    # Multivariate OLS: D_KY ~ -ln(nu) + ln(eps) with exact covariance contrast SE for b_eps - b_nu/3
    xnu = np.array([fn_ln1nu(r) for r in hr])
    xeps = np.array([math.log(r["eps_mean"]) for r in hr])
    yd = np.array([r["D_KY"] for r in hr])
    beta_mv, se_mv, rmse_mv, cov_mv = ols_multivariate(np.column_stack([np.ones_like(xnu), xnu, xeps]), yd)
    w_con = np.array([0.0, -1.0 / 3.0, 1.0])
    con_diff = float(w_con @ beta_mv)
    con_se = float(math.sqrt(w_con @ cov_mv @ w_con))
    con_z = con_diff / con_se
    print(
        f"  Multivariate OLS (highre): D_KY = {beta_mv[0]:.4f} + ({beta_mv[1]:.6f}±{se_mv[1]:.6f})*(-ln nu) "
        f"+ ({beta_mv[2]:.6f}±{se_mv[2]:.6f})*ln(eps), rmse={rmse_mv:.5f}"
    )
    print(f"    Scale-invariance contrast b_eps - b_nu/3 = {con_diff:+.6f} ± {con_se:.6f} (z={con_z:+.3f})")

    # Quadratic curvature & log-transient comparison across viscosity cuts (CR1 + i.i.d.)
    print("  --- Curvature / log-transient sensitivity across viscosity cuts ---")
    quad_summary = {}
    for lbl, cut in [("nu<=5e-4", 5e-4), ("nu<=1e-4", 1e-4), ("nu<=2e-5", 2e-5), ("highre", 2e-6)]:
        sub_q = [r for r in all_runs if r["nu"] <= cut]
        xq = np.array([fn_lnRe_e(r) for r in sub_q])
        yq = np.array([r["D_KY"] for r in sub_q])
        clq = [r["nu"] for r in sub_q]
        xc = xq - xq.mean()
        bq, seq_iid, seq_cr1, rmseq = cr1_ols(np.column_stack([np.ones_like(xc), xc, xc ** 2]), yq, clq)
        lx = np.log(xq)
        blog, _, _, rmse_log = cr1_ols(np.column_stack([np.ones_like(lx), lx]), yq - k41_f * xq, clq)
        _, _, _, rmse_lin = cr1_ols(np.column_stack([np.ones_like(xq), xq]), yq, clq)
        print(
            f"    {lbl:9s} (n={len(sub_q):3d}, G={len(set(clq)):2d}): b2={bq[2]:+.6f} "
            f"(iid±{seq_iid[2]:.6f} z={bq[2]/seq_iid[2]:+.2f}; CR1±{seq_cr1[2]:.6f} z={bq[2]/seq_cr1[2]:+.2f}) | "
            f"log-trans c={-blog[1]:.4f} rmse={rmse_log:.5f} vs lin {rmse_lin:.5f}"
        )
        quad_summary[lbl] = {"b2": float(bq[2]), "se_iid": float(seq_iid[2]), "se_cr1": float(seq_cr1[2]), "c_log": float(-blog[1]), "rmse_log": rmse_log, "rmse_lin": rmse_lin}
    bq_5e4 = quad_summary["nu<=5e-4"]

    # Discrete-shell harmonic sensitivity on highre lnRe_eps
    xh = np.array([fn_lnRe_e(r) for r in hr])
    yh = np.array([r["D_KY"] for r in hr])
    phase_exog = 2.0 * math.pi * 1.5 * (-np.log2([r["nu"] for r in hr]))
    bh, seh, rmseh, _ = ols_multivariate(np.column_stack([np.ones_like(xh), xh, np.cos(phase_exog), np.sin(phase_exog)]), yh)
    print(f"  Exogenous discrete-shell harmonic fit (highre): slope={bh[1]:.6f}±{seh[1]:.6f} (z vs K41={(bh[1]-k41_f)/seh[1]:+.2f}), amp={math.hypot(bh[2], bh[3]):.4f}, rmse={rmseh:.5f}")

    # Anomalous exponents (nu=1e-8, n=[4,14]), lambda_max & h_KS scaling
    rs_top = by_nu[1e-8]
    S2_top = np.mean([r["S2"] for r in rs_top], axis=0)
    S4_top = np.mean([r["S4"] for r in rs_top], axis=0)
    S6_top = np.mean([r["S6"] for r in rs_top], axis=0)
    ks_log = np.arange(4, 15) * math.log(2.0)
    z2 = float(-np.polyfit(ks_log, np.log(S2_top[4:15]), 1)[0])
    z4 = float(-np.polyfit(ks_log, np.log(S4_top[4:15]), 1)[0])
    z6 = float(-np.polyfit(ks_log, np.log(S6_top[4:15]), 1)[0])
    assert z2 > 2.0 / 3.0 and z4 < 4.0 / 3.0 and z6 < 2.0
    print(f"  Sabra inertial exponents (nu=1e-8, n=4..14): zeta_2={z2:.4f}, zeta_4={z4:.4f}, zeta_6={z6:.4f}")

    r_lmax = ols_decimal([math.log(r["Re"]) for r in hr], [math.log(r["lambda_max"]) for r in hr])
    r_hks = ols_decimal([math.log(r["Re"]) for r in hr], [math.log(r["h_KS"]) for r in hr])
    print(f"  highre lambda_max vs Re: alpha_1 = {r_lmax['slope']:.5f} ± {r_lmax['se']:.5f} (Ruelle K41: 0.500, CJVP 1993: ~0.459)")
    print(f"  highre h_KS vs Re:       alpha_h = {r_hks['slope']:.5f} ± {r_hks['se']:.5f}")

    # Verify Theorem 3(b) unconditional bound & Theorem 3(c) empirical UB_S2 across ALL nu<=5e-4
    gaps_s2 = []
    min_unc_gap = 1e9
    for nu in sorted((k for k in by_nu if k <= 5e-4), reverse=True):
        rs = by_nu[nu]
        S2 = np.mean([r["S2"] for r in rs], axis=0)
        dky = float(np.mean([r["D_KY"] for r in rs]))
        eps_m = float(np.mean([r["eps_mean"] for r in rs]))
        ub_s2, _ = sabra_exact_ub_from_S2(nu, S2)
        ub_unc = sabra_unconditional_ub(nu, eps_m)
        assert dky < ub_s2, f"Theorem 3(c) empirical UB violated at nu={nu}"
        assert dky < ub_unc, f"Theorem 3(b) unconditional UB violated at nu={nu}"
        gaps_s2.append(ub_s2 - dky)
        min_unc_gap = min(min_unc_gap, ub_unc - dky)
    print(f"  Theorem 3(c) empirical UB_S2 - D_KY (15 levels, nu=5e-4..1e-8): [{min(gaps_s2):.3f}, {max(gaps_s2):.3f}] (ALL > 0)")
    print(f"  Theorem 3(b) unconditional UB - D_KY (15 levels, nu=5e-4..1e-8): min = {min_unc_gap:.3f} (> 0)")

    # Also check K2_env (with U=1, k0=1) across ALL 15 levels nu<=5e-4
    E_top = float(np.mean([r["E_mean"] for r in rs_top]))
    K2_top = float(max(S2_top[n] * (2.0 ** (0.725 * n)) for n in range(len(S2_top))))
    k2_env_all = {}
    for nu in sorted((k for k in by_nu if k <= 5e-4), reverse=True):
        S2_m = np.mean([r["S2"] for r in by_nu[nu]], axis=0)
        k2_env_all[f"{nu:.1e}"] = float(max(S2_m[n] * (2.0 ** (0.725 * n)) for n in range(len(S2_m))))
    k2_max_hr = max(k2_env_all[f"{nu:.1e}"] for nu in sorted(k for k in by_nu if k <= 2e-6))
    print(f"  Empirical envelope max_n S2[n]*2^(0.725*n) (U=1,k0=1): nu=1e-8 -> {K2_top:.4f} (E_mean={E_top:.4f}, K2_norm={K2_top/E_top:.4f}), max across highre={k2_max_hr:.4f} (at nu=1e-6: {k2_env_all['1.0e-06']:.4f})")

    # Check highre_0 vs highre_1 consistency in lnRe_eps
    z_rep = abs(r_hr0_e["slope"] - r_hr1_e["slope"]) / math.hypot(r_hr0_e["se"], r_hr1_e["se"])
    print(f"  Ensemble replication highre_0 vs highre_1 (lnRe_eps): diff={r_hr0_e['slope']-r_hr1_e['slope']:+.6f} ({z_rep:.2f} sigma)")
    assert z_rep < 2.0

    # Check independent comparison of slopes against 2.164043
    return {
        "orig_all_lnRe_slope": r_orig_all["slope"],
        "orig_all_lnRe_se": r_orig_all["se"],
        "orig_chaotic_lnRe_slope": r_orig_ch["slope"],
        "highre_0_lnRe_slope": r_hr0_re["slope"],
        "highre_1_lnRe_slope": r_hr1_re["slope"],
        "highre_both_lnRe_slope": r_hr_re["slope"],
        "highre_both_lnRe_se": r_hr_re["se"],
        "highre_both_neta_slope": r_hr_ne["slope"],
        "highre_both_neta_se": r_hr_ne["se"],
        "highre_0_lnRe_eps_slope": r_hr0_e["slope"],
        "highre_1_lnRe_eps_slope": r_hr1_e["slope"],
        "highre_both_lnRe_eps_slope": r_hr_e["slope"],
        "highre_both_lnRe_eps_se": r_hr_e["se"],
        "highre_both_lnRe_eps_ratio": r_hr_e["slope"] / k41_f,
        "highre_both_lnRe_eps_z": (r_hr_e["slope"] - k41_f) / r_hr_e["se"],
        "all_5e4_lnRe_eps_slope": r_all5e4_e["slope"],
        "all_5e4_lnRe_eps_se": r_all5e4_e["se"],
        "all_2e5_lnRe_eps_slope": r_all2e5_e["slope"],
        "all_2e5_lnRe_eps_se": r_all2e5_e["se"],
        "cluster_boot_99ci": [ci_lo, ci_hi],
        "cr1_lnRe_eps": cr1_summary,
        "multivariate_b_nu": float(beta_mv[1]),
        "multivariate_b_eps": float(beta_mv[2]),
        "contrast_b_eps_minus_b_nu_3": [con_diff, con_se, con_z],
        "quadratic_summary": quad_summary,
        "quadratic_b2_5e4": bq_5e4["b2"],
        "quadratic_b2_5e4_cr1_z": bq_5e4["b2"] / bq_5e4["se_cr1"],
        "harmonic_slope_highre": float(bh[1]),
        "k2_env_highre_max": k2_max_hr,
        "zeta_2_4_6": [z2, z4, z6],
        "alpha_lambda_max": r_lmax["slope"],
        "alpha_h_KS": r_hks["slope"],
        "ub_s2_gap_range": [min(gaps_s2), max(gaps_s2)],
        "ub_uncond_min_gap": min_unc_gap,
        "max_unfloored_viscous_rel_err": max_unfloored_rel,
        "max_dky_recompute_err": max_dky_err,
        "stiff_shell_trace_diff_frac_range": [min(stiff_fracs), max(stiff_fracs)],
        "top_shell_floor_ratio_range": [min(top_floor_ratios), max(top_floor_ratios)],
        "lowre_hinge_grid_slope": hinge_lowre_slope,
        "max_stationarity_err": max(bals),
        "raw_trace_err_range": [min(tr_errs), max(tr_errs)],
        "replication_z": z_rep,
    }


def main() -> int:
    s12 = verify_theorems_1_and_2()
    s3 = verify_theorem_3()
    s4 = verify_sabra_audit()
    summary = {
        "status": "PASS",
        "problem": "PC-12246",
        "theorems_1_2": s12,
        "theorem_3": s3,
        "sabra_audit": s4,
    }
    print("\n" + "=" * 72)
    print("SUMMARY_JSON: " + json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
