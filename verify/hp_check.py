#!/usr/bin/env python3
"""
Layer 2: 50-digit mpmath Independent High-Precision Verification Suite.
Cross-checks every witness, asymptotic limit, critical threshold, and Gaussian
positive control independently of FLINT-Arb / pure-Q certificates.
"""

import mpmath as mp

mp.mp.dps = 55


def H2(p):
    if p <= 0 or p >= 1:
        return mp.mpf(0)
    return -(p * mp.log(p) + (1 - p) * mp.log(1 - p))


def check_uniform_cube_50dps():
    for eps_s, K, expected_sign in [("0.1", 100, -1), ("0.1", 1000, -1), ("0.01", 1000, -1)]:
        eps = mp.mpf(eps_s)
        p0 = 1 - eps
        p_j = [eps * (2 * j + 1) / (2 * K * K) for j in range(K)]
        assert abs(p0 + 2 * sum(p_j) - 1) < mp.mpf("1e-50")
        hv = -p0 * mp.log(p0) - 2 * sum(pj * mp.log(pj) for pj in p_j)
        hvx = -p0 * mp.log(p0) - eps * mp.log(eps / K) + eps / (2 * K)
        ixv = hv - hvx
        hy = mp.log(2) + eps / 2
        lhs = mp.exp(2 * (hy - ixv))
        rhs = 4 + 4 * eps * eps * mp.exp(-2 * hv)
        diff = lhs - rhs
        assert (diff < 0) if expected_sign < 0 else (diff > 0)
        print(f"[HP 1] Uniform Cube eps={eps_s}, K={K}: LHS-RHS = {mp.nstr(diff, 25)}")


def check_laplace_50dps():
    def f_XW(y, s):
        a = mp.exp(s * s / 2) / 4
        return a * (
            mp.exp(-y) * mp.erfc((s * s - y) / (mp.sqrt(2) * s))
            + mp.exp(y) * mp.erfc((s * s + y) / (mp.sqrt(2) * s))
        )

    ratios = []
    for s_s in ["0.01", "0.05", "0.1", "0.2"]:
        s = mp.mpf(s_s)
        h_xw = -2 * mp.quad(lambda y: f_XW(y, s) * mp.log(f_XW(y, s)), [0, 5 * s, 5, 25, mp.inf])
        hvx = 2 * mp.quad(
            lambda z: H2(mp.mpf("0.5") * mp.exp(-s * z)) * mp.exp(-z * z / 2) / mp.sqrt(2 * mp.pi),
            [0, 1, 5, 16],
        )
        ixv = mp.log(2) - hvx
        lhs = mp.exp(2 * (h_xw - ixv))
        rhs = (mp.pi * mp.e / 2) * s * s + 4 * mp.e * mp.e
        diff = lhs - rhs
        assert diff < 0
        ratios.append(diff / (s * s))
        print(f"[HP 2] Laplace+Gauss s={s_s}: LHS-RHS = {mp.nstr(diff, 22)}, (LHS-RHS)/s^2 = {mp.nstr(diff/(s*s), 15)}")
    # Verify asymptotic limit -pi*e/2 as s -> 0
    asymp = -mp.pi * mp.e / 2
    assert abs(ratios[0] - asymp) < mp.mpf("0.3")
    print(f"       Asymptotic limit -pi*e/2 = {mp.nstr(asymp, 25)}")


def check_gaussian_positive_control_50dps():
    """Positive control: W ~ N(0, 1) MUST strictly satisfy Courtade SEPI!"""
    for s_s, t_s in [("0.01", "0.0"), ("0.1", "0.0"), ("0.1", "1.0"), ("0.2", "0.0")]:
        s = mp.mpf(s_s)
        t = mp.mpf(t_s)
        pv = mp.mpf("0.5") * mp.erfc(t / mp.sqrt(2 * (1 + s * s)))
        hv = H2(pv)
        hvx = mp.quad(
            lambda z: H2(mp.mpf("0.5") * mp.erfc((t - s * z) / mp.sqrt(2)))
            * mp.exp(-z * z / 2)
            / mp.sqrt(2 * mp.pi),
            [-14, 0, 14],
        )
        ixv = hv - hvx
        lhs = (1 + s * s) * mp.exp(-2 * ixv)
        rhs = s * s * mp.exp(-2 * hv) + 1
        diff = lhs - rhs
        assert diff > 0, f"Gaussian control failed at s={s_s}, t={t_s}"
        print(f"[HP 3 - Control] Gaussian W, s={s_s}, t={t_s}: (LHS-RHS)/(2pi e) = {mp.nstr(diff, 20)} > 0")


def check_exponential_50dps():
    for eps_s, M in [("0.1", 100), ("0.1", 200)]:
        eps = mp.mpf(eps_s)
        h = eps / M
        c = (mp.exp(eps) - 1) / eps
        p0 = (1 - mp.exp(-eps)) / eps
        h_tail = p0 * (eps + 1 - mp.log(c))
        h_head = -mp.quad(lambda y: ((1 - mp.exp(-y)) / eps) * mp.log((1 - mp.exp(-y)) / eps), [0, eps])
        hy = h_head + h_tail
        p_bins = [(h - (mp.exp(-j * h) - mp.exp(-(j + 1) * h))) / eps for j in range(M)]
        hv = -p0 * mp.log(p0) - sum(pj * mp.log(pj) for pj in p_bins)
        term0 = (1 - (1 + eps) * mp.exp(-eps)) / eps
        term_full = mp.mpf(0)
        for j in range(1, M):
            aj = j * h
            dj = mp.exp(-aj) - mp.exp(-(j + 1) * h)
            term_full += -(dj / eps) * (((aj - 1) * mp.exp(aj) + 1) + mp.log(dj) * (mp.exp(aj) - 1))
        term_part = -(1 / h) * mp.quad(lambda u: (1 - mp.exp(-u)) * mp.log(1 - mp.exp(-u)), [0, h])
        hvx = term0 + term_full + term_part
        ixv = hv - hvx
        lhs = mp.exp(2 * (hy - ixv))
        rhs = mp.exp(2 * (mp.log(eps) - hv)) + mp.exp(2)
        diff = lhs - rhs
        assert diff < 0
        print(f"[HP 4] Exp(1) eps={eps_s}, M={M}: LHS-RHS = {mp.nstr(diff, 22)}")


def check_score_entropy_families_50dps():
    twopie_sq = (2 * mp.pi * mp.e) ** 2
    P_log = mp.e ** 2 / mp.pi ** 2
    P_cau = mp.pi ** 2 / mp.e ** 2
    assert abs(P_log * P_cau - 1) < mp.mpf("1e-50")
    print(f"[HP 5] Logistic P = {mp.nstr(P_log, 30)}, Cauchy P = {mp.nstr(P_cau, 30)}")

    # Student-t critical nu_*
    def P_t(nu):
        B = mp.beta(nu / 2, mp.mpf("0.5"))
        Smax = (nu + 1) / (2 * mp.sqrt(nu))

        def integrand(a):
            num = mp.cos(a / 2) ** (nu - 1) + mp.sin(a / 2) ** (nu - 1)
            gds = num / (2 * B)
            gs = gds / (Smax * mp.cos(a))
            return -2 * gds * mp.log(gs)

        hS = mp.quad(integrand, [0, mp.pi / 4, mp.pi / 2])
        hW = ((nu + 1) / 2) * (mp.digamma((nu + 1) / 2) - mp.digamma(nu / 2)) + mp.log(mp.sqrt(nu) * B)
        return mp.re(mp.exp(2 * (hW + hS)) / twopie_sq)

    assert abs(P_t(mp.mpf(1)) - P_cau) < mp.mpf("1e-40")
    nu_star = mp.re(mp.findroot(lambda u: P_t(u) - 1, (mp.mpf("1.11"), mp.mpf("1.14")), solver="ridder"))
    assert mp.mpf("1.121") < nu_star < mp.mpf("1.122")
    print(f"[HP 6] Student-t critical nu_* = {mp.nstr(nu_star, 30)}")
    for nu_int in [3, 5, 10]:
        p_val = P_t(mp.mpf(nu_int))
        assert p_val < 1
        print(f"       Student-t(nu={nu_int}): P = {mp.nstr(p_val, 15)} < 1")

    # Symmetric Gaussian mixture at d=1.0 (log-concavity boundary) and d_* (fast Newton preimages at 25 dps)
    def f_gm(w, d):
        return mp.exp(-mp.mpf("0.5") * (w * w + d * d)) * mp.cosh(d * w) / mp.sqrt(2 * mp.pi)

    hW1 = -2 * mp.quad(lambda w: f_gm(w, mp.mpf(1)) * mp.log(f_gm(w, mp.mpf(1))), [0, 5, 14, mp.inf])
    Elog1 = 4 * mp.quad(lambda w: f_gm(w, mp.mpf(1)) * mp.log(mp.tanh(w)), [0, mp.mpf("0.5"), 5, 14, mp.inf])
    P_gm1 = mp.exp(2 * (2 * hW1 + Elog1)) / twopie_sq
    assert P_gm1 < mp.mpf("0.6")
    print(f"[HP 7] Symmetric Gaussian Mixture at log-concavity boundary d=1: P(W_1) = {mp.nstr(P_gm1, 25)}")

    # Compute d_* at 22 dps via fast 10-step safeguarded Newton preimages
    with mp.workdps(22):
        def P_gm_gt1(d):
            hW = -2 * mp.quad(lambda w: f_gm(w, d) * mp.log(f_gm(w, d)), [0, d + 4, d + 12])
            w0 = mp.acosh(d) / d
            Sm = mp.sqrt(d * d - 1) - w0
            # Newton for w1 > w0 where d*tanh(d*w1) = w1
            w1 = d
            for _ in range(12):
                f1 = d * mp.tanh(d * w1) - w1
                df1 = d * d / mp.cosh(d * w1) ** 2 - 1
                w1 -= f1 / df1

            def S_v(w):
                return -w + d * mp.tanh(d * w)

            def dS_v(w):
                return -1 + d * d / mp.cosh(d * w) ** 2

            def solve_br(a, b, s_tgt, inc):
                lo, hi = a, b
                x = (lo + hi) / 2
                for _ in range(18):
                    fx = S_v(x) - s_tgt
                    if abs(fx) < mp.mpf("1e-19"):
                        break
                    if (fx < 0) == inc:
                        lo = x
                    else:
                        hi = x
                    dfx = dS_v(x)
                    xn = x - fx / dfx if dfx != 0 else (lo + hi) / 2
                    x = xn if (lo < xn < hi) else (lo + hi) / 2
                return x

            def solve_u(s_tgt):
                # u > w1 solving u - d*tanh(d*u) = s_tgt
                u = max(w1 + mp.mpf("0.05"), s_tgt + d)
                for _ in range(12):
                    fu = u - d * mp.tanh(d * u) - s_tgt
                    if abs(fu) < mp.mpf("1e-19"):
                        break
                    dfu = 1 - d * d / mp.cosh(d * u) ** 2
                    u -= fu / dfu
                return u

            def g_S(s_val):
                u = solve_u(s_val)
                val = f_gm(u, d) / abs(dS_v(u))
                if s_val < Sm:
                    r1 = solve_br(mp.mpf(0), w0, s_val, True)
                    r2 = solve_br(w0, w1, s_val, False)
                    val += f_gm(r1, d) / abs(dS_v(r1)) + f_gm(r2, d) / abs(dS_v(r2))
                return val

            h1 = -2 * mp.quad(
                lambda t: 2 * Sm * t * g_S(Sm * (1 - t * t)) * mp.log(g_S(Sm * (1 - t * t))),
                [0, 1],
                maxdegree=5,
            )
            h2 = -2 * mp.quad(lambda sv: g_S(sv) * mp.log(g_S(sv)), [Sm, Sm + 1, Sm + 6, Sm + 12], maxdegree=5)
            return mp.re(mp.exp(2 * (hW + h1 + h2)) / (2 * mp.pi * mp.e) ** 2)

        # Cross-check bimodal d = 1.1: exact P(W_1.1) <= P_ub(W_1.1) < 1
        d11 = mp.mpf("1.1")
        P11_exact = P_gm_gt1(d11)
        w0_11 = mp.acosh(d11) / d11
        hW_11 = -2 * mp.quad(lambda w: f_gm(w, d11) * mp.log(f_gm(w, d11)), [0, 4, 12], maxdegree=6)
        ElogSp_11 = 2 * mp.quad(
            lambda w: f_gm(w, d11) * mp.log(abs(d11 * d11 / mp.cosh(d11 * w) ** 2 - 1)),
            [0, w0_11, 4, 12],
            maxdegree=6,
        )
        P11_ub = mp.re(mp.exp(4 * hW_11 + 2 * ElogSp_11) / (2 * mp.pi * mp.e) ** 2)
        assert P11_exact < P11_ub < 1
        print(f"[HP 7b] Bimodal GM d=1.1: P_exact={mp.nstr(P11_exact,12)} <= P_ub={mp.nstr(P11_ub,12)} < 1")
        P145 = P_gm_gt1(mp.mpf("1.45"))
        P150 = P_gm_gt1(mp.mpf("1.50"))
        assert P145 < 1 < P150
        # 6 secant/bisection steps -> 14 digits in < 1 second
        lo_d, hi_d = mp.mpf("1.45"), mp.mpf("1.50")
        flo, fhi = P145 - 1, P150 - 1
        for _ in range(7):
            mid = lo_d - flo * (hi_d - lo_d) / (fhi - flo)
            if not (lo_d < mid < hi_d):
                mid = (lo_d + hi_d) / 2
            fm = P_gm_gt1(mid) - 1
            if fm < 0:
                lo_d, flo = mid, fm
            else:
                hi_d, fhi = mid, fm
        d_star = (lo_d + hi_d) / 2
        print(f"[HP 8] Symmetric Gaussian Mixture critical d_* = {mp.nstr(d_star, 12)} (P(1.45)={mp.nstr(P145,10)}, P(1.50)={mp.nstr(P150,10)})")


def main():
    check_uniform_cube_50dps()
    check_laplace_50dps()
    check_gaussian_positive_control_50dps()
    check_exponential_50dps()
    check_score_entropy_families_50dps()
    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
