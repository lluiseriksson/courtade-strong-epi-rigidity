#!/usr/bin/env python3
"""Generate publication-grade vector PDF figures for paper/main.tex."""

import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import gamma, digamma

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 9,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.linewidth": 0.9,
})

twopie_sq = (2.0 * np.pi * np.e) ** 2

# ---------------------------------------------------------------------------
# Figure 1: Score-Entropy Product P(W) = N(W) * N(S(W)) across families
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0))

# Panel A: Log-concave Generalized Gaussian exp(-|w|^p) and Gamma(k)
ax = axes[0]
ps = np.linspace(1.03, 6.0, 250)
P_gg = []
for p in ps:
    hW = 1.0 / p - np.log(p / (2.0 * gamma(1.0 / p)))
    Elog = np.log(p * (p - 1.0)) + ((p - 2.0) / p) * digamma(1.0 / p)
    P_gg.append(np.exp(2.0 * (2.0 * hW + Elog)) / twopie_sq)

ks = np.linspace(1.05, 6.0, 250)
P_gam = []
for k in ks:
    hW = k + np.log(gamma(k)) + (1.0 - k) * digamma(k)
    Elog = np.log(k - 1.0) - 2.0 * digamma(k)
    P_gam.append(np.exp(2.0 * (2.0 * hW + Elog)) / twopie_sq)

ax.axhline(1.0, color="#333333", ls="--", lw=1.0, label="Gaussian optimum $P(\\mathcal{N}) = 1$")
ax.plot(ps, P_gg, color="#1f4e79", lw=2.1, label="Gen. Gaussian $e^{-|w|^p}$ ($p > 1$)")
ax.plot(ks, P_gam, color="#b84a14", lw=2.1, ls="-.", label="Gamma$(k)$ ($k > 1$)")
ax.scatter([2.0], [1.0], color="#1f4e79", s=45, zorder=5)
ax.annotate("Gaussian ($p=2$)\nUnique equality", xy=(2.0, 1.0), xytext=(2.85, 0.87),
            arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9), fontsize=8.8)
ax.axhline(np.e**2 / np.pi**2, color="#2c7a4b", ls=":", lw=1.4,
           label="Logistic $e^2/\\pi^2 \\approx 0.7487$")
ax.set_xlim(1.0, 6.0)
ax.set_ylim(0.0, 1.12)
ax.set_xlabel("Shape parameter ($p$ or $k$)")
ax.set_ylabel("Score-entropy product $P(W) = N(W)N(S(W))$")
ax.set_title("(a) Log-concave laws: $P(W) \\leq 1$ (Gaussian unique)")
ax.legend(loc="lower right", frameon=True, framealpha=0.92)
ax.grid(alpha=0.25, lw=0.6)

# Panel B: Non-log-concave Student-t(nu) crossing at nu_* = 1.1210 and Cauchy pi^2/e^2
ax2 = axes[1]
mp.mp.dps = 20

def P_t_fast(nu_val):
    nu = mp.mpf(nu_val)
    B = mp.beta(nu / 2, mp.mpf("0.5"))
    Smax = (nu + 1) / (2 * mp.sqrt(nu))
    def integ(a):
        num = mp.cos(a / 2) ** (nu - 1) + mp.sin(a / 2) ** (nu - 1)
        gds = num / (2 * B)
        gs = gds / (Smax * mp.cos(a))
        return -2 * gds * mp.log(gs)
    hS = mp.quad(integ, [0, mp.pi / 4, mp.pi / 2], maxdegree=5)
    hW = ((nu + 1) / 2) * (mp.digamma((nu + 1) / 2) - mp.digamma(nu / 2)) + mp.log(mp.sqrt(nu) * B)
    return float(mp.re(mp.exp(2 * (hW + hS)) / (2 * mp.pi * mp.e) ** 2))

nus = np.concatenate([np.linspace(1.0, 1.4, 25), np.linspace(1.5, 10.0, 35)])
P_ts = [P_t_fast(u) for u in nus]

ax2.axhline(1.0, color="#333333", ls="--", lw=1.0, label="Threshold $P = 1$")
ax2.plot(nus, P_ts, color="#7a1f5c", lw=2.2, label="Student-$t(\\nu)$ ($\\nu \\geq 1$)")
ax2.scatter([1.0], [np.pi**2 / np.e**2], color="#c0392b", s=50, zorder=5,
            label="Cauchy ($\\nu=1$): $\\pi^2/e^2 \\approx 1.3357$")
ax2.scatter([1.121024788], [1.0], color="#1f4e79", s=45, zorder=5)
ax2.axvspan(2.0, 10.0, color="#d6eaf8", alpha=0.35, label="Finite variance ($\\nu > 2$; cert. $\\nu=3,5,10$)")
ax2.scatter([3.0, 5.0, 10.0], [P_t_fast(3.0), P_t_fast(5.0), P_t_fast(10.0)], color="#1f4e79", marker="D", s=34, zorder=6)
ax2.annotate("$\\nu_* \\approx 1.1210$", xy=(1.121, 1.0), xytext=(2.15, 1.12),
             arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=0.9), fontsize=8.8)
ax2.set_xlim(0.9, 10.0)
ax2.set_ylim(0.30, 1.45)
ax2.set_xlabel("Degrees of freedom $\\nu$")
ax2.set_ylabel("Score-entropy product $P(t_\\nu)$")
ax2.set_title("(b) Non-log-concave Student-$t(\\nu)$ family")
ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.3)
ax2.grid(alpha=0.25, lw=0.6)

fig.tight_layout()
fig.savefig("paper/fig1_score_santalo.pdf", bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# Figure 2: Certified SEPI Violations (Uniform Cube, Laplace vs Gaussian Control)
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0))

# Panel A: Laplace + Gaussian + Sign witness vs Gaussian positive control
ax = axes[0]
mp.mp.dps = 25
def H2(p):
    if p <= 0 or p >= 1:
        return mp.mpf(0)
    return -(p * mp.log(p) + (1 - p) * mp.log(1 - p))

def lap_gap_over_s2(s_val):
    s = mp.mpf(s_val)
    def f_XW(y):
        a = mp.exp(s * s / 2) / 4
        return a * (mp.exp(-y) * mp.erfc((s * s - y) / (mp.sqrt(2) * s))
                    + mp.exp(y) * mp.erfc((s * s + y) / (mp.sqrt(2) * s)))
    h_xw = -2 * mp.quad(lambda y: f_XW(y) * mp.log(f_XW(y)), [0, 5 * s, 5, 22], maxdegree=5)
    hvx = 2 * mp.quad(lambda z: H2(mp.mpf("0.5") * mp.exp(-s * z)) * mp.exp(-z * z / 2) / mp.sqrt(2 * mp.pi),
                      [0, 1, 5, 12], maxdegree=5)
    ixv = mp.log(2) - hvx
    lhs = mp.exp(2 * (h_xw - ixv))
    rhs = (mp.pi * mp.e / 2) * s * s + 4 * mp.e * mp.e
    return float((lhs - rhs) / (s * s))

def gauss_gap_over_s2(s_val):
    s = mp.mpf(s_val)
    hvx = 2 * mp.quad(lambda z: H2(mp.mpf("0.5") * mp.erfc(s * z / mp.sqrt(2))) * mp.exp(-z * z / 2) / mp.sqrt(2 * mp.pi),
                      [0, 10], maxdegree=5)
    ixv = mp.log(2) - hvx
    lhs = (1 + s * s) * mp.exp(-2 * ixv) * (2 * mp.pi * mp.e)
    rhs = (s * s * mp.mpf("0.25") + 1) * (2 * mp.pi * mp.e)
    return float((lhs - rhs) / (s * s))

sigs = np.linspace(0.015, 0.35, 24)
lap_vals = [lap_gap_over_s2(s) for s in sigs]
gau_vals = [gauss_gap_over_s2(s) for s in sigs]

ax.axhline(0.0, color="#333333", ls="--", lw=1.0)
ax.axhline(-np.pi * np.e / 2, color="#c0392b", ls=":", lw=1.2, label="Laplace limit $-\\pi e / 2 \\approx -4.2699$")
ax.plot(sigs, lap_vals, color="#c0392b", lw=2.1, marker="o", ms=3.5, label="$W \\sim \\mathrm{Laplace}(1)$ (SEPI violated)")
ax.plot(sigs, gau_vals, color="#1f4e79", lw=2.1, marker="s", ms=3.5, label="$W \\sim \\mathcal{N}(0, 1)$ (control: holds)")
ax.fill_between(sigs, lap_vals, 0, where=[v < 0 for v in lap_vals], color="#f5b7b1", alpha=0.4)
ax.set_xlim(0.0, 0.36)
ax.set_ylim(-4.8, 3.0)
ax.set_xlabel("Gaussian perturbation scale $\\sigma$")
ax.set_ylabel("Scaled SEPI gap $(\\mathrm{LHS} - \\mathrm{RHS})/\\sigma^2$")
ax.set_title("(a) Laplace witness vs. Gaussian control ($V = \\mathrm{sgn}(X+W)$)")
ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.3)
ax.grid(alpha=0.25, lw=0.6)

# Panel B: Uniform Cube K-bin ramp witness at eps = 0.1
ax2 = axes[1]
Ks = np.unique(np.round(np.geomspace(10, 5000, 45)).astype(int))
gaps_u = []
eps = 0.1
for K in Ks:
    j = np.arange(K, dtype=float)
    p0 = 1.0 - eps
    pj = eps * (2 * j + 1) / (2.0 * K * K)
    hv = -p0 * np.log(p0) - 2.0 * np.sum(pj * np.log(pj))
    hvx = -p0 * np.log(p0) - eps * np.log(eps / K) + eps / (2.0 * K)
    ixv = hv - hvx
    lhs = 4.0 * np.exp(eps - 2.0 * ixv)
    rhs = 4.0 + 4.0 * eps * eps * np.exp(-2.0 * hv)
    gaps_u.append((lhs - rhs) * 1e3)

ax2.axhline(0.0, color="#333333", ls="--", lw=1.0)
ax2.semilogx(Ks, gaps_u, color="#2c7a4b", lw=2.2, label="Uniform cube $W \\sim \\mathrm{Unif}([-1,1]^n)$, $\\varepsilon=0.1$")
ax2.scatter([100, 1000], [-3.56479, -4.34593], color="#c0392b", s=45, zorder=5,
            label="Certified Arb/Q points ($m=100, 1000$)")
ax2.fill_between(Ks, gaps_u, 0, where=[v < 0 for v in gaps_u], color="#abebc6", alpha=0.45)
ax2.set_xlabel("Number of ramp quantization bins $m$ (log scale)")
ax2.set_ylabel("SEPI gap $(\\mathrm{LHS} - \\mathrm{RHS}) \\times 10^3$")
ax2.set_title("(b) Uniform cube $m$-bin ramp witness (all $n \\geq 1$)")
ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.3)
ax2.grid(alpha=0.25, lw=0.6)

fig.tight_layout()
fig.savefig("paper/fig2_witnesses.pdf", bbox_inches="tight")
plt.close(fig)
print("FIGURES GENERATED OK")