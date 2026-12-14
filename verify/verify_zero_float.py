#!/usr/bin/env python3
"""
Layer 1 Rigorous Zero-Float Certificate Suite for:
  Complete Refutation and Gaussian Rigidity of Courtade's Strong Entropy Power Inequality.

Strict AST (0, 0, 0) discipline:
  - 0 floating-point literals
  - 0 forbidden imports (math, numpy, scipy, mpmath, decimal, cmath)
  - 0 float() calls

Uses ONLY:
  1) Exact rational arithmetic (fractions.Fraction) with explicit |y| < 1 assertions
     and rigorous remainder bounds (Certs 1-2: Logistic vs Cauchy, Uniform Cube Witness);
  2) FLINT-Arb/Acb rigorous outward-rounded ball arithmetic (flint.arb, flint.acb.integral)
     with explicit analytical tail and endpoint bounds documented verbatim in paper/main.tex
     (Certs 3-6: Uniform Cube, Laplace+Gaussian+Sign, Exponential Ramp, Parametric Families).
"""

import ast
import pathlib
from fractions import Fraction
from flint import acb, arb, ctx

ctx.dps = 50

FORBIDDEN_IMPORTS = {"math", "numpy", "scipy", "mpmath", "decimal", "cmath"}


def audit_self_ast() -> tuple[int, int, int]:
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    float_lits = 0
    bad_imports = 0
    float_calls = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in FORBIDDEN_IMPORTS:
                    bad_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] in FORBIDDEN_IMPORTS:
                bad_imports += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
    assert (float_lits, bad_imports, float_calls) == (0, 0, 0), (
        f"AST audit failed: {(float_lits, bad_imports, float_calls)}"
    )
    return (float_lits, bad_imports, float_calls)


# ---------------------------------------------------------------------------
# Pure-Q Exact Rational Interval Arithmetic (zero floats, zero FLINT needed)
# ---------------------------------------------------------------------------

def q_log_interval(x: Fraction, terms: int = 20) -> tuple[Fraction, Fraction]:
    """
    Rigorous rational enclosure [lo, hi] of ln(x) for x > 0.
    Reduces x = 2^k * m with m in [2/3, 4/3], so y = (m-1)/(m+1) satisfies |y| <= 1/5 < 1.
    Uses ln((1+y)/(1-y)) = 2 * sum_{j=0}^{terms-1} y^{2j+1}/(2j+1) + R_terms,
    with exact geometric remainder |R_terms| <= 2 * |y|^{2*terms+1} / ((2*terms+1)*(1 - y^2)).
    """
    assert x > 0

    def atanh2_bounds(y: Fraction, n_terms: int) -> tuple[Fraction, Fraction]:
        assert abs(y) < 1, f"Convergence violated: |y| = {abs(y)} >= 1"
        y2 = y * y
        s = Fraction(0)
        p = y
        for j in range(n_terms):
            s += Fraction(2, 2 * j + 1) * p
            p *= y2
        rem = Fraction(2, 2 * n_terms + 1) * abs(p) / (1 - y2)
        if y >= 0:
            return (s, s + rem)
        return (s - rem, s)

    ln2_lo, ln2_hi = atanh2_bounds(Fraction(1, 3), terms + 8)
    k = 0
    m = x
    while m > Fraction(4, 3):
        m /= 2
        k += 1
    while m < Fraction(2, 3):
        m *= 2
        k -= 1
    y = (m - 1) / (m + 1)
    assert abs(y) <= Fraction(1, 5) < 1
    lm_lo, lm_hi = atanh2_bounds(y, terms)
    if k >= 0:
        return (k * ln2_lo + lm_lo, k * ln2_hi + lm_hi)
    return (k * ln2_hi + lm_lo, k * ln2_lo + lm_hi)


def q_exp_interval(x: Fraction, terms: int = 24) -> tuple[Fraction, Fraction]:
    """
    Rigorous rational enclosure [lo, hi] of exp(x) via range reduction
    exp(x) = (exp(x / 2^s))^{2^s} with |x / 2^s| <= 1/4 < 1, |R_N| <= 2 * |u|^N / N!.
    """
    s = 0
    u = x
    while abs(u) > Fraction(1, 4):
        u /= 2
        s += 1
    assert abs(u) <= Fraction(1, 4) < 1
    partial = Fraction(0)
    term = Fraction(1)
    for j in range(terms):
        partial += term
        term = term * u / (j + 1)
    rem = 2 * abs(term)
    lo = partial - rem
    hi = partial + rem
    assert lo > 0
    for _ in range(s):
        lo = lo * lo
        hi = hi * hi
    return (lo, hi)


def q_atan_interval(y: Fraction, terms: int = 25) -> tuple[Fraction, Fraction]:
    """Rigorous alternating-series enclosure of arctan(y) for 0 < y < 1."""
    assert 0 < y < 1, f"Requires 0 < y < 1, got {y}"
    y2 = y * y
    s = Fraction(0)
    p = y
    for j in range(terms):
        t = p / (2 * j + 1)
        if j % 2 == 0:
            s += t
        else:
            s -= t
        p *= y2
    rem = p / (2 * terms + 1)
    if terms % 2 == 0:
        return (s, s + rem)
    return (s - rem, s)


def cert_pure_q_logistic_vs_cauchy() -> None:
    """Pure-Q proof that e^2 < pi^2 (Logistic P = e^2/pi^2 < 1 < pi^2/e^2 = Cauchy P)."""
    e_lo, e_hi = q_exp_interval(Fraction(1), terms=22)
    a5_lo, a5_hi = q_atan_interval(Fraction(1, 5), terms=22)
    a239_lo, a239_hi = q_atan_interval(Fraction(1, 239), terms=12)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    e2_hi = e_hi * e_hi
    pi2_lo = pi_lo * pi_lo
    assert e2_hi < pi2_lo
    ratio_hi = e2_hi / pi2_lo
    assert ratio_hi < Fraction(75, 100)
    print(f"[CERT 1 - Pure-Q] e^2/pi^2 <= {arb(ratio_hi.numerator)/arb(ratio_hi.denominator)} < 1 (PASS)")


def cert_pure_q_uniform_cube(eps: Fraction, K: int) -> None:
    """Pure-Q exact rational certificate for Theorem 4(a) (Uniform Cube K-bin ramp witness)."""
    p0 = 1 - eps
    p_ramp = [eps * Fraction(2 * j + 1, 2 * K * K) for j in range(K)]
    assert p0 + 2 * sum(p_ramp) == Fraction(1)

    lp0_lo, lp0_hi = q_log_interval(p0, terms=14)
    hv_hi = -p0 * lp0_lo

    base = eps / Fraction(2 * K * K)
    lb_lo, lb_hi = q_log_interval(base, terms=16)
    sum_2p_ln_2j1_lo = Fraction(0)
    sum_2p_ln_2j1_hi = Fraction(0)
    for j in range(K):
        l_lo, l_hi = q_log_interval(Fraction(2 * j + 1), terms=12)
        w2 = 2 * p_ramp[j]
        sum_2p_ln_2j1_lo += w2 * l_lo
        sum_2p_ln_2j1_hi += w2 * l_hi
    hv_hi += -eps * lb_lo - sum_2p_ln_2j1_lo

    l2k_lo, l2k_hi = q_log_interval(Fraction(2 * K), terms=16)
    ixv_lo = eps * l2k_lo - sum_2p_ln_2j1_hi - eps / Fraction(2 * K)
    _, lhs_exp_hi = q_exp_interval(eps - 2 * ixv_lo, terms=18)
    lhs_hi = 4 * lhs_exp_hi

    rhs_exp_lo, _ = q_exp_interval(-2 * hv_hi, terms=18)
    rhs_lo = 4 + 4 * eps * eps * rhs_exp_lo

    margin = rhs_lo - lhs_hi
    assert margin > 0, f"Pure-Q Uniform Cube cert failed: margin={margin}"
    print(
        f"[CERT 2 - Pure-Q] Uniform Cube eps={eps}, K={K}: "
        f"RHS_lo - LHS_hi >= {arb(margin.numerator)/arb(margin.denominator)} > 0 (PASS)"
    )


# ---------------------------------------------------------------------------
# FLINT-Arb / Acb Certified Ball Enclosures
# ---------------------------------------------------------------------------

def arb_from_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def arb_enclose_pair(lo_ball: arb, hi_ball: arb) -> arb:
    lo = lo_ball.lower()
    hi = hi_ball.upper()
    assert lo <= hi
    mid = (lo + hi) / arb(2)
    rad = (hi - lo) / arb(2)
    return mid + arb(0, rad)


def arb_interval(a: Fraction, b: Fraction) -> arb:
    assert a <= b
    mid = arb_from_frac((a + b) / 2)
    rad = arb_from_frac((b - a) / 2)
    return mid + arb(0, rad)


def cert_arb_uniform_cube(eps: Fraction, K: int) -> None:
    ae = arb_from_frac(eps)
    aK = arb(K)
    p0 = arb(1) - ae
    hv = -p0 * p0.log()
    sum_2p_l = arb(0)
    base = ae / (arb(2) * aK * aK)
    for j in range(K):
        pj = base * arb(2 * j + 1)
        hv -= arb(2) * pj * pj.log()
        sum_2p_l += arb(2) * pj * arb(2 * j + 1).log()
    ixv = ae * (arb(2) * aK).log() - sum_2p_l - ae / (arb(2) * aK)
    lhs = arb(4) * (ae - arb(2) * ixv).exp()
    rhs = arb(4) + arb(4) * ae * ae * (-arb(2) * hv).exp()
    diff = rhs - lhs
    assert diff > 0, f"Arb Uniform Cube failed: {diff}"
    print(f"[CERT 3 - Arb] Uniform Cube eps={eps}, K={K}: RHS - LHS = {diff} > 0 (PASS)")


def cert_arb_laplace_gaussian(sigma: Fraction) -> None:
    """
    Rigorous FLINT-Arb/Acb certificate for Theorem 4(b):
      W ~ Laplace(1), X ~ N(0, sigma^2), V = sign(X + W), tensorized to all n >= 1.
    Integrals certified on compact segments via Johansson's rigorous acb.integral
    plus explicit analytical tail bounds:
      1) Tail of h(X+W) on [L, inf) (L = 25, sigma <= 1/2):
         0 <= -2 * int_L^inf f_{X+W}(y) ln f_{X+W}(y) dy <= 2*(L + 1)*exp(-L).
      2) Tail of H(V | X) on [Z0, inf) (Z0 = 10):
         0 <= 2 * int_{Z0}^inf H_2(0.5*exp(-sigma*z)) * phi(z) dz
           <= (2*ln(2) / (sqrt(2*pi)*Z0)) * exp(-Z0^2 / 2).
    """
    assert sigma <= Fraction(1, 2)
    s = arb_from_frac(sigma)
    cs = acb(s)
    sqrt2 = acb(2).sqrt()
    sqrt2pi = (acb(2) * acb.pi()).sqrt()
    quarter = acb(1) / acb(4)
    half = acb(1) / acb(2)
    es2 = (cs * cs / acb(2)).exp()
    assert (arb(3) / arb(4)) * (s * s / arb(2)).exp() < arb(1)

    def f_XW_c(y: acb) -> acb:
        t1 = (-y).exp() * ((cs * cs - y) / (sqrt2 * cs)).erfc()
        t2 = y.exp() * ((cs * cs + y) / (sqrt2 * cs)).erfc()
        return quarter * es2 * (t1 + t2)

    def int_h(y: acb, analytic: bool) -> acb:
        fv = f_XW_c(y)
        return -acb(2) * fv * fv.log()

    # Segment [0, 25] split into analytic subintervals
    h_xw_main = (
        acb.integral(int_h, 0, 1).real
        + acb.integral(int_h, 1, 5).real
        + acb.integral(int_h, 5, 12).real
        + acb.integral(int_h, 12, 25).real
    )
    aL = arb(25)
    h_tail_ub = arb(2) * (aL + arb(1)) * (-aL).exp()
    h_xw = arb_enclose_pair(h_xw_main, h_xw_main + h_tail_ub)

    def int_hvx(z: acb, analytic: bool) -> acb:
        p = half * (-cs * z).exp()
        h2 = -(p * p.log() + (acb(1) - p) * (acb(1) - p).log())
        phi = (-z * z / acb(2)).exp() / sqrt2pi
        return acb(2) * h2 * phi

    hvx_main = (
        acb.integral(int_hvx, 0, 2).real
        + acb.integral(int_hvx, 2, 6).real
        + acb.integral(int_hvx, 6, 10).real
    )
    aZ0 = arb(10)
    hvx_tail_ub = (arb(2) * arb(2).log() / ((arb(2) * arb.pi()).sqrt() * aZ0)) * (-aZ0 * aZ0 / arb(2)).exp()
    hvx = arb_enclose_pair(hvx_main, hvx_main + hvx_tail_ub)

    ixv = arb(2).log() - hvx
    lhs = (arb(2) * (h_xw - ixv)).exp()
    e1 = arb(1).exp()
    rhs = (arb.pi() * e1 / arb(2)) * s * s + arb(4) * e1 * e1
    diff = rhs - lhs
    assert diff > 0, f"Arb Laplace cert failed at sigma={sigma}: diff={diff}"
    print(f"[CERT 4 - Arb] Laplace+Gauss sigma={sigma}: RHS - LHS = {diff} > 0 (PASS)")


def cert_arb_exponential_ramp(eps: Fraction, M: int) -> None:
    """
    Rigorous FLINT-Arb/Acb certificate for Witness C:
      W ~ Exp(1), X ~ Unif[0, eps], M-bin ramp quantizer on [0, eps].
    Handles the endpoint y = 0 (where f(y) -> 0) via an exact monotone envelope on [0, delta]
    and Johansson's rigorous acb.integral on [delta, eps] and [delta_h, h].
    """
    ae = arb_from_frac(eps)
    ce = acb(ae)
    h = eps / M
    ah = arb_from_frac(h)

    c = (ae.exp() - arb(1)) / ae
    p0 = (arb(1) - (-ae).exp()) / ae
    h_tail = p0 * (ae + arb(1) - c.log())

    # h_head = -int_0^eps f(y) ln f(y) dy, f(y) = (1 - e^{-y})/eps.
    # Split at d1 = eps / 10000: on [0, d1], 0 <= f(y) <= f(d1) < e^{-1},
    # so 0 <= -int_0^{d1} f ln f <= d1 * (-f(d1) ln f(d1)).
    d1 = eps / 10000
    ad1 = arb_from_frac(d1)
    fd1 = (arb(1) - (-ad1).exp()) / ae
    assert fd1 < (-arb(1)).exp()
    hh_end_ub = ad1 * (-fd1 * fd1.log())

    def int_hhead(y: acb, analytic: bool) -> acb:
        f = (acb(1) - (-y).exp()) / ce
        return -f * f.log()

    hh_main = acb.integral(int_hhead, acb(ad1), ce).real
    hy = arb_enclose_pair(hh_main, hh_main + hh_end_ub) + h_tail

    hv = -p0 * p0.log()
    for j in range(M):
        aj = arb(j) * ah
        bj = arb(j + 1) * ah
        pj = (ah - ((-aj).exp() - (-bj).exp())) / ae
        hv -= pj * pj.log()

    term0 = (arb(1) - (arb(1) + ae) * (-ae).exp()) / ae
    term_full = arb(0)
    for j in range(1, M):
        aj = arb(j) * ah
        bj = arb(j + 1) * ah
        dj = (-aj).exp() - (-bj).exp()
        I1 = (aj - arb(1)) * aj.exp() + arb(1)
        I0 = aj.exp() - arb(1)
        term_full += -(dj / ae) * (I1 + dj.log() * I0)

    # term_part = -(1/h) * int_0^h (1 - e^{-u}) ln(1 - e^{-u}) du
    d2 = h / 10000
    ad2 = arb_from_frac(d2)
    qd2 = arb(1) - (-ad2).exp()
    assert qd2 < (-arb(1)).exp()
    tp_end_ub = ad2 * (-qd2 * qd2.log())

    def int_tp(u: acb, analytic: bool) -> acb:
        q = acb(1) - (-u).exp()
        return -q * q.log()

    tp_main = acb.integral(int_tp, acb(ad2), acb(ah)).real
    term_part = arb_enclose_pair(tp_main, tp_main + tp_end_ub) / ah

    hvx = term0 + term_full + term_part
    ixv = hv - hvx
    lhs = (arb(2) * (hy - ixv)).exp()
    rhs = (arb(2) * (ae.log() - hv)).exp() + arb(2).exp()
    diff = rhs - lhs
    assert diff > 0, f"Arb Exp(1) cert failed at eps={eps}, M={M}: diff={diff}"
    print(f"[CERT 5 - Arb] Exp(1) ramp eps={eps}, M={M}: RHS - LHS = {diff} > 0 (PASS)")


def cert_arb_parametric_families() -> None:
    """Rigorous Arb/Acb certificates for Theorem 5 (Score-Entropy Product P(W))."""
    e1 = arb(1).exp()
    twopie_sq = (arb(2) * arb.pi() * e1) ** 2

    P_log = (e1 * e1) / (arb.pi() * arb.pi())
    P_cau = (arb.pi() * arb.pi()) / (e1 * e1)
    assert P_log < arb(1) and P_cau > arb(1)
    assert abs(P_log * P_cau - arb(1)) < arb(1) / arb(10**40)
    print(f"[CERT 6 - Arb] Logistic P={P_log} < 1, Cauchy P={P_cau} > 1 (PASS)")

    for num, den in [(3, 2), (2, 1), (3, 1), (4, 1)]:
        p = arb(num) / arb(den)
        invp = arb(den) / arb(num)
        hW = invp - (p / (arb(2) * invp.gamma())).log()
        ElogSp = (p * (p - arb(1))).log() + ((p - arb(2)) / p) * invp.digamma()
        P_gg = (arb(2) * (arb(2) * hW + ElogSp)).exp() / twopie_sq
        if num == 2 and den == 1:
            assert abs(P_gg - arb(1)) < arb(1) / arb(10**40)
        else:
            assert P_gg < arb(1)
        print(f"  GG(p={num}/{den}): P = {P_gg}")

    for k_int in [2, 3, 5]:
        k = arb(k_int)
        hW = k + k.gamma().log() + (arb(1) - k) * k.digamma()
        ElogSp = (k - arb(1)).log() - arb(2) * k.digamma()
        P_gam = (arb(2) * (arb(2) * hW + ElogSp)).exp() / twopie_sq
        assert P_gam < arb(1)
        print(f"  Gamma(k={k_int}): P = {P_gam}")

    # Student-t(nu) via trigonometric fold substitution s = S_max * sin(beta) on [0, pi/2]:
    # Split off [0, a_lo] and [a_cut, pi/2] with explicit monotone/analytic endpoint enclosures
    for num, den, expect_gt1 in [(11, 10, True), (23, 20, False), (2, 1, False), (3, 1, False), (5, 1, False), (10, 1, False)]:
        nu = arb(num) / arb(den)
        cnu = acb(nu)
        B = (nu / arb(2)).gamma() * (arb(1) / arb(2)).gamma() / ((nu + arb(1)) / arb(2)).gamma()
        cB = acb(B)
        Smax = (nu + arb(1)) / (arb(2) * nu.sqrt())
        cSmax = acb(Smax)
        eps_frac = Fraction(1, 10000)
        pi_half = arb.pi() / arb(2)
        a_lo = pi_half * arb_from_frac(eps_frac)
        a_cut = pi_half * arb_from_frac(Fraction(1) - eps_frac)

        def int_t(a: acb, analytic: bool) -> acb:
            g = ((a / acb(2)).cos() ** (cnu - acb(1)) + (a / acb(2)).sin() ** (cnu - acb(1))) / (acb(2) * cB)
            return -acb(2) * g * (g / (cSmax * a.cos())).log()

        hS_main = (
            acb.integral(int_t, acb(a_lo), acb(pi_half / arb(2))).real
            + acb.integral(int_t, acb(pi_half / arb(2)), acb(a_cut)).real
        )
        # Explicit enclosure on [0, a_lo] where sin(a/2)^{nu-1} is non-analytic at 0
        delta_lo = a_lo
        cos_p = arb_enclose_pair((delta_lo / arb(2)).cos() ** (nu - arb(1)), arb(1))
        sin_p = arb_enclose_pair(arb(0), (delta_lo / arb(2)).sin() ** (nu - arb(1)))
        g_lo = (cos_p + sin_p) / (arb(2) * B)
        c_lo = arb_enclose_pair(delta_lo.cos(), arb(1))
        hS_main += -arb(2) * delta_lo * g_lo * (g_lo / (Smax * c_lo)).log()
        # Explicit analytic enclosure on [a_cut, pi/2]
        delta = pi_half * arb_from_frac(eps_frac)
        a_tail = pi_half * arb_interval(Fraction(1) - eps_frac, Fraction(1))
        g_tail = ((a_tail / arb(2)).cos() ** (nu - arb(1)) + (a_tail / arb(2)).sin() ** (nu - arb(1))) / (arb(2) * B)
        t1_tail = -arb(2) * delta * g_tail * (g_tail / Smax).log()
        I_lo = delta * ((arb(2) * delta / arb.pi()).log() - arb(1))
        I_hi = delta * (delta.log() - arb(1))
        t2_tail = arb(2) * g_tail * arb_enclose_pair(I_lo, I_hi)
        hS = hS_main + t1_tail + t2_tail

        hW = ((nu + arb(1)) / arb(2)) * (((nu + arb(1)) / arb(2)).digamma() - (nu / arb(2)).digamma()) + (nu.sqrt() * B).log()
        P_t = (arb(2) * (hW + hS)).exp() / twopie_sq
        if expect_gt1:
            assert P_t > arb(1), f"Expected P(t_{num}/{den}) > 1, got {P_t}"
        else:
            assert P_t < arb(1), f"Expected P(t_{num}/{den}) < 1, got {P_t}"
        print(f"  Student-t(nu={num}/{den}): P = {P_t}")
    print("[CERT 6 - Arb] All parametric Score-Entropy Product certificates PASS")



def cert_arb_bimodal_gaussian_mixture(d_frac: Fraction) -> None:
    """
    Rigorous FLINT-Arb/Acb certificate that the non-log-concave bimodal symmetric
    Gaussian mixture W_d = B*d + G (d > 1) satisfies P(W_d) <= P_ub(W_d) < 1, where
      P_ub(W_d) = exp(4*h(W_d) + 2*E[log|S_d'(W_d)|]) / (2*pi*e)^2
    via the two-line branch-dominance upper bound h(S_d(W_d)) <= h(W_d) + E[log|S_d'(W_d)|].
    """
    assert d_frac > 1
    d = arb_from_frac(d_frac)
    cd = acb(d)
    inv_sqrt2pi = arb(1) / (arb(2) * arb.pi()).sqrt()
    cinv_sqrt2pi = acb(inv_sqrt2pi)
    e1 = arb(1).exp()
    twopie_sq = (arb(2) * arb.pi() * e1) ** 2

    def f_acb(w: acb) -> acb:
        return cinv_sqrt2pi * (-(w * w + cd * cd) / acb(2)).exp() * (cd * w).cosh()

    def f_arb(w: arb) -> arb:
        return inv_sqrt2pi * (-(w * w + d * d) / arb(2)).exp() * (d * w).cosh()

    # 1) Differential entropy h(W_d) = -2 * int_0^inf f_d(w) log f_d(w) dw
    L_int = 12
    L = arb(L_int)
    U = L - d
    assert U > arb(4)

    def int_h(w: acb, analytic: bool) -> acb:
        fw = f_acb(w)
        return -acb(2) * fw * fw.log()

    h_main = (
        acb.integral(int_h, acb(0), acb(4)).real
        + acb.integral(int_h, acb(4), acb(L)).real
    )
    # Tail on [L, inf): f_d(w) <= inv_sqrt2pi * exp(-(w-d)^2/2) < 1/e
    tail_h_hi = (
        arb(2) * inv_sqrt2pi
        * ((U + arb(1) / U) / arb(2) + (arb(2) * arb.pi()).log() / (arb(2) * U))
        * (-(U * U) / arb(2)).exp()
    )
    hW = h_main + arb_enclose_pair(arb(0), tail_h_hi)

    # 2) E[log|S_d'(W_d)|] = 2 * int_0^inf f_d(w) log|d^2 sech^2(dw) - 1| dw
    # Unique positive zero w0 = arcosh(d) / d = log(d + sqrt(d^2 - 1)) / d
    w0 = (d + (d * d - arb(1)).sqrt()).log() / d
    delta = arb_from_frac(Fraction(1, 10000))
    w_lo = w0 - delta
    w_hi = w0 + delta
    assert w_lo > arb(0) and w_hi < L

    def int_pos(w: acb, analytic: bool) -> acb:
        ch = (cd * w).cosh()
        sp = (cd * cd) / (ch * ch) - acb(1)
        return acb(2) * f_acb(w) * sp.log()

    def int_neg(w: acb, analytic: bool) -> acb:
        ch = (cd * w).cosh()
        sp_abs = acb(1) - (cd * cd) / (ch * ch)
        return acb(2) * f_acb(w) * sp_abs.log()

    I_left = acb.integral(int_pos, acb(0), acb(w_lo)).real
    I_right = (
        acb.integral(int_neg, acb(w_hi), acb(4)).real
        + acb.integral(int_neg, acb(4), acb(L)).real
    )

    # Singularity enclosure on [w0 - delta, w0 + delta]:
    # S_d'(w) is strictly decreasing with |S_d''(w)| = 2 d^3 sech^2(dw) tanh(dw)
    # By MVT: m1 |w - w0| <= |S_d'(w)| <= M1 |w - w0| < 1 on [w_lo, w_hi]
    W_sing = arb_enclose_pair(w_lo, w_hi)
    f_sing = f_arb(W_sing)
    ch_s = (d * W_sing).cosh()
    slope_s = arb(2) * (d ** 3) * (d * W_sing).tanh() / (ch_s * ch_s)
    m1 = arb(slope_s.lower())
    M1 = arb(slope_s.upper())
    f_min = arb(f_sing.lower())
    f_max = arb(f_sing.upper())
    assert m1 > arb(0) and M1 * delta < arb(1) and f_min > arb(0)
    # int_{w0-delta}^{w0+delta} log(c |w - w0|) dw = 2 * delta * (log(c * delta) - 1) < 0
    I_sing_lo = arb(4) * f_max * delta * ((m1 * delta).log() - arb(1))
    I_sing_hi = arb(4) * f_min * delta * ((M1 * delta).log() - arb(1))
    assert I_sing_lo <= I_sing_hi < arb(0)
    I_sing = arb_enclose_pair(I_sing_lo, I_sing_hi)

    # Tail on [L, inf): log(1 - d^2 sech^2(dL)) <= log|S_d'(w)| <= 0
    chL = (d * L).cosh()
    log_sp_L = (arb(1) - (d * d) / (chL * chL)).log()
    mass_tail_hi = arb(2) * inv_sqrt2pi * (-(U * U) / arb(2)).exp() / U
    I_tail = arb_enclose_pair(mass_tail_hi * log_sp_L, arb(0))

    ElogSp = I_left + I_sing + I_right + I_tail
    P_ub = (arb(4) * hW + arb(2) * ElogSp).exp() / twopie_sq
    assert P_ub < arb(1), f"Bimodal GM cert failed at d={d_frac}: P_ub={P_ub}"
    print(f"[CERT 7 - Arb] Bimodal Gaussian mixture d={d_frac} (>1, non-log-concave): P(W_d) <= P_ub = {P_ub} < 1 (PASS)")

def main() -> None:
    counts = audit_self_ast()
    print(f"AST_ZERO_FLOAT_AUDIT: {counts} PASS")
    cert_pure_q_logistic_vs_cauchy()
    cert_pure_q_uniform_cube(Fraction(1, 10), 100)
    cert_arb_uniform_cube(Fraction(1, 10), 100)
    cert_arb_uniform_cube(Fraction(1, 10), 1000)
    cert_arb_laplace_gaussian(Fraction(1, 10))
    cert_arb_laplace_gaussian(Fraction(1, 5))
    cert_arb_exponential_ramp(Fraction(1, 10), 100)
    cert_arb_exponential_ramp(Fraction(1, 10), 200)
    cert_arb_parametric_families()
    cert_arb_bimodal_gaussian_mixture(Fraction(11, 10))
    print("ZERO_FLOAT_ALL_PASS")


if __name__ == "__main__":
    main()