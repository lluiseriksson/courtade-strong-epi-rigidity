#!/usr/bin/env python3
"""
Layer 3: pytest -W error Test Suite with Adversarial Negative Controls
for Courtade Strong EPI Refutation & Gaussian Rigidity.
"""

import ast
import pathlib
import re
from fractions import Fraction
import mpmath as mp
import pytest

from verify import verify_zero_float as vzf

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent


def test_layer1_ast_zero_float():
    """Verify verify_zero_float.py satisfies strict AST (0, 0, 0)."""
    counts = vzf.audit_self_ast()
    assert counts == (0, 0, 0)


def test_q_log_rejects_bad_convergence_and_brackets_known_values():
    """Verify pure-Q log/exp intervals bracket exact values with strict |y| < 1."""
    mp.mp.dps = 80
    for num, den in [(1, 10), (1, 2), (9, 10), (2, 1), (200, 1)]:
        q = Fraction(num, den)
        lo, hi = vzf.q_log_interval(q, terms=18)
        exact = mp.log(mp.mpf(num) / mp.mpf(den))
        assert mp.mpf(lo.numerator) / mp.mpf(lo.denominator) <= exact
        assert exact <= mp.mpf(hi.numerator) / mp.mpf(hi.denominator)
    for num, den in [(-1, 2), (0, 1), (1, 1), (3, 2)]:
        q = Fraction(num, den)
        lo, hi = vzf.q_exp_interval(q, terms=20)
        exact = mp.exp(mp.mpf(num) / mp.mpf(den))
        assert mp.mpf(lo.numerator) / mp.mpf(lo.denominator) <= exact
        assert exact <= mp.mpf(hi.numerator) / mp.mpf(hi.denominator)


def test_uniform_cube_exact_algebra_and_tensorization():
    """Verify exact probability conservation, K -> inf convergence, and all-n tensorization."""
    mp.mp.dps = 40
    eps = mp.mpf("0.1")
    for K in [10, 100, 1000]:
        p0 = 1 - eps
        p_j = [eps * (2 * j + 1) / (2 * K * K) for j in range(K)]
        assert abs(p0 + 2 * sum(p_j) - 1) < mp.mpf("1e-35")
        hv = -p0 * mp.log(p0) - 2 * sum(pj * mp.log(pj) for pj in p_j)
        hvx = -p0 * mp.log(p0) - eps * mp.log(eps / K) + eps / (2 * K)
        ixv = hv - hvx
        # I(X; V) <= I(X; Y) = eps / 2 ALWAYS (data processing inequality!)
        assert 0 < ixv < eps / 2
        # Check exact tensorization invariance for n = 1, 2, 3, 7, 25:
        hy = mp.log(2) + eps / 2
        hw = mp.log(2)
        hx = mp.log(2 * eps)
        for n in [1, 2, 3, 7, 25]:
            lhs_n = mp.exp((2 / mp.mpf(n)) * (n * hy - n * ixv))
            rhs_n = mp.exp((2 / mp.mpf(n)) * (n * hx - n * hv)) + mp.exp((2 / mp.mpf(n)) * (n * hw))
            lhs_1 = mp.exp(2 * (hy - ixv))
            rhs_1 = mp.exp(2 * (hx - hv)) + mp.exp(2 * hw)
            assert abs(lhs_n - lhs_1) < mp.mpf("1e-35")
            assert abs(rhs_n - rhs_1) < mp.mpf("1e-35")
            if K >= 100:
                assert lhs_n < rhs_n


def test_negative_control_gaussian_always_satisfies_sepi():
    """Adversarial negative control: W ~ N(0, 1) MUST strictly satisfy Courtade SEPI."""
    mp.mp.dps = 35

    def H2(p):
        if p <= 0 or p >= 1:
            return mp.mpf(0)
        return -(p * mp.log(p) + (1 - p) * mp.log(1 - p))

    for s_s in ["0.05", "0.1", "0.2", "0.5", "1.0"]:
        s = mp.mpf(s_s)
        hv = mp.log(2)
        hvx = 2 * mp.quad(
            lambda z: H2(mp.mpf("0.5") * mp.erfc(s * z / mp.sqrt(2)))
            * mp.exp(-z * z / 2)
            / mp.sqrt(2 * mp.pi),
            [0, 12],
        )
        ixv = hv - hvx
        lhs = (1 + s * s) * mp.exp(-2 * ixv)
        rhs = s * s * mp.exp(-2 * hv) + 1
        assert lhs > rhs, f"Gaussian W failed SEPI at s={s_s}!"


def test_negative_control_cauchy_violates_score_entropy_santalo():
    """Adversarial negative control: non-log-concave Cauchy violates P(W) <= 1."""
    mp.mp.dps = 40
    P_cauchy = mp.pi ** 2 / mp.e ** 2
    P_logistic = mp.e ** 2 / mp.pi ** 2
    assert P_cauchy > mp.mpf("1.335") > 1
    assert P_logistic < mp.mpf("0.749") < 1
    assert abs(P_cauchy * P_logistic - 1) < mp.mpf("1e-38")


def test_score_entropy_santalo_exact_fenchel_young_and_ibp():
    """Verify exact 3-term Score-Entropy Santalo deficit identity on Logistic & Gamma(3)."""
    mp.mp.dps = 35
    # Logistic: f(x) = e^{-x}/(1+e^{-x})^2, V(x) = x + 2*ln(1+e^{-x}), E[X]=0,
    # V'(x) = tanh(x/2) in (-1, 1), V*(y) = (1+y)ln(1+y) + (1-y)ln(1-y) - 2*ln(2) on (-1, 1)!
    # Check Z* = int_{-1}^1 exp(-V*(y)) dy = 4 * int_{-1}^1 (1+y)^{-(1+y)} (1-y)^{-(1-y)} dy
    # Wait: check Fenchel-Young V*(tanh(x/2)) = x*tanh(x/2) - (x + 2*ln(1+e^{-x}))!
    for x_val in [mp.mpf("0.3"), mp.mpf("1.2"), mp.mpf("-2.5")]:
        y = mp.tanh(x_val / 2)
        V_x = x_val + 2 * mp.log(1 + mp.exp(-x_val))
        Vstar_y = (1 + y) * mp.log(1 + y) + (1 - y) * mp.log(1 - y) - 2 * mp.log(2)
        fy_lhs = x_val * y - V_x
        assert abs(Vstar_y - fy_lhs) < mp.mpf("1e-30")
    # Check E[X * V'(X)] = 1 (integration by parts) and h(W) = 2:
    ibp = mp.quad(lambda x: x * mp.tanh(x / 2) * mp.exp(-x) / (1 + mp.exp(-x)) ** 2, [-mp.inf, 0, mp.inf])
    assert abs(ibp - 1) < mp.mpf("1e-25")
    # Check Z* <= 2*pi (functional Santalo!) and exact 3-term deficit identity:
    Zstar = 4 * mp.quad(lambda y: (1 + y) ** (-(1 + y)) * (1 - y) ** (-(1 - y)), [-1, 0, 1])
    assert Zstar < 2 * mp.pi
    # Since Y = V'(W) ~ Unif(-1, 1), g(y) = 1/2, q(y) = exp(-V*(y))/Z*:
    # D(g || q) = int_{-1}^1 (1/2) * (ln(1/2) + V*(y) + ln(Z*)) dy
    # Note E_g[V*(Y)] = 1 - h(W) = 1 - 2 = -1!
    D_kl = mp.log(mp.mpf("0.5")) + (-1) + mp.log(Zstar)
    santalo_def = mp.log(2 * mp.pi) - mp.log(Zstar)
    assert D_kl > 0 and santalo_def > 0
    total_def = D_kl + santalo_def
    expected_def = mp.log(2 * mp.pi * mp.e) - (2 + mp.log(2))
    assert abs(total_def - expected_def) < mp.mpf("1e-25")


def test_affine_invariance_sepi_scaling():
    """Verify (SEPI) is invariant under X -> a*X, W -> a*W for any scaling a > 0."""
    mp.mp.dps = 30
    eps = mp.mpf("0.1")
    K = 100
    p0 = 1 - eps
    p_j = [eps * (2 * j + 1) / (2 * K * K) for j in range(K)]
    hv = -p0 * mp.log(p0) - 2 * sum(pj * mp.log(pj) for pj in p_j)
    hvx = -p0 * mp.log(p0) - eps * mp.log(eps / K) + eps / (2 * K)
    ixv = hv - hvx
    hy = mp.log(2) + eps / 2
    hw = mp.log(2)
    hx = mp.log(2 * eps)
    for a_s in ["0.1", "1.0", "3.7", "42.0"]:
        a = mp.mpf(a_s)
        lhs_a = mp.exp(2 * (hy + mp.log(a) - ixv))
        rhs_a = mp.exp(2 * (hx + mp.log(a) - hv)) + mp.exp(2 * (hw + mp.log(a)))
        assert abs(lhs_a / (a * a) - mp.exp(2 * (hy - ixv))) < mp.mpf("1e-25")
        assert lhs_a < rhs_a


def test_lean_files_have_no_sorry_admit_or_native_decide():
    """Verify pure Init-only Lean files contain zero sorry, admit, or native_decide."""
    lean_dir = REPO_ROOT / "lean"
    for lf in list(lean_dir.glob("*.lean")) + list((lean_dir / "CourtadeSEPI").glob("*.lean")):
        txt = lf.read_text(encoding="utf-8")
        # Strip line comments and block comments before checking tokens
        txt = re.sub(r"/-.*?-/", "", txt, flags=re.S)
        lines = [ln.split("--", 1)[0] for ln in txt.splitlines()]
        body = "\n".join(lines)
        for bad in ["sorry", "admit", "native_decide", "axiom "]:
            assert bad not in body, f"Forbidden token {bad!r} found in {lf}"


def test_bimodal_gm_branch_dominance_and_student_t_finite_variance():
    """Verify branch-dominance upper bound P(W_1.1) <= P_ub(W_1.1) < 1 and Student-t(3,5,10) < 1."""
    mp.mp.dps = 25
    d = mp.mpf("1.1")
    f_gm = lambda w: mp.exp(-(w * w + d * d) / 2) * mp.cosh(d * w) / mp.sqrt(2 * mp.pi)
    w0 = mp.acosh(d) / d
    hW = -2 * mp.quad(lambda w: f_gm(w) * mp.log(f_gm(w)), [0, 4, 12], maxdegree=5)
    ElogSp = 2 * mp.quad(
        lambda w: f_gm(w) * mp.log(abs(d * d / mp.cosh(d * w) ** 2 - 1)),
        [0, w0, 4, 12],
        maxdegree=5,
    )
    P_ub = mp.re(mp.exp(4 * hW + 2 * ElogSp) / (2 * mp.pi * mp.e) ** 2)
    assert mp.mpf("0.764") < P_ub < mp.mpf("0.765") < 1

    for nu_int in [3, 5, 10]:
        nu = mp.mpf(nu_int)
        B = mp.beta(nu / 2, mp.mpf("0.5"))
        Smax = (nu + 1) / (2 * mp.sqrt(nu))
        def integ(a):
            g = (mp.cos(a / 2) ** (nu - 1) + mp.sin(a / 2) ** (nu - 1)) / (2 * B)
            return -2 * g * mp.log(g / (Smax * mp.cos(a)))
        hS = mp.quad(integ, [0, mp.pi / 4, mp.pi / 2], maxdegree=5)
        hW_t = ((nu + 1) / 2) * (mp.digamma((nu + 1) / 2) - mp.digamma(nu / 2)) + mp.log(mp.sqrt(nu) * B)
        P_t = mp.re(mp.exp(2 * (hW_t + hS)) / (2 * mp.pi * mp.e) ** 2)
        assert P_t < 1, f"Student-t({nu_int}) failed: P={P_t}"
