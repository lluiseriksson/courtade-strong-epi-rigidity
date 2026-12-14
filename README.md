# Negative Resolution and Gaussian Rigidity for Courtade's Strong Entropy Power Inequality

Companion five-layer verification repository for the manuscript:

> **Negative Resolution and Gaussian Rigidity for Courtade's Strong Entropy Power Inequality**
> Lluis Eriksson (December 2026)

Resolving the open problem posed by T. A. Courtade (*A Strong Entropy Power Inequality*, arXiv:1602.03033, Section I following Theorem 2; *IEEE Trans. Inf. Theory* **64**(4), 2173 to 2192, 2018) across all dimensions $n \ge 1$.

## Main Results Verified

1. **Score Rate-Distortion Obstruction (Theorem 1.2):** Any noise vector $W$ on $\mathbb{R}^n$ with density $f_W \in W^{1,1}(\mathbb{R}^n)$, finite second moment, and finite Sobolev Fisher information $J(W) < \infty$ satisfying Courtade's Strong EPI must obey $N(W) N(S(W) + \sqrt{\delta} Z) \ge 1$ for every $\delta > 0$, hence $P(W) = N(W) N(S(W)) \ge 1$ (and fails whenever $S(W)$ has a singular or atomic component).
2. **Score-Entropy Santalo Inequality (Theorem 1.3):** Regularity extension of Artstein-Avidan, Klartag, Schutt, and Werner (2012) beyond $C^2$ potentials with an explicit three-term nonnegative deficit identity via Kullback-Leibler divergence, Fenchel-Young duality, radial integration by parts, and Artstein-Klartag-Milman (2004, Theorem 1.2), giving $P(W) \le 1$ with equality if and only if $W$ is non-degenerate Gaussian.
3. **Gaussian Rigidity and Infinite-Fisher Refutations (Theorem 1.4):** A log-concave vector $W \in \mathbb{R}^n$ with $f_W \in W^{1,1}(\mathbb{R}^n)$ and $J(W) < \infty$ satisfies Courtade's Strong EPI if and only if $W$ is non-degenerate Gaussian. Every uniform measure on a compact convex body $K \subset \mathbb{R}^n$ and every affine product exponential law also violates Courtade's Strong EPI in all $n \ge 1$ by purely analytic boundary-shell quantizer proofs.
4. **Explicit Certified Witnesses (Theorem 1.5):** Closed-form Uniform Cube $m$-bin ramp witness ($\varepsilon = 1/10$, $m = 100, 1000$), Laplace-Gaussian binary-sign witness ($\sigma = 1/10, 1/5$), and Exponential ramp witness ($\varepsilon = 1/10$, $m = 100, 200$), lifting verbatim to all $n \ge 1$ by tensorization.
5. **Non-Log-Concave Families (Theorem 1.6):** Exact reciprocal relation $P(\mathrm{Logistic}) = e^2/\pi^2 < 1 < \pi^2/e^2 = P(\mathrm{Cauchy})$, certified Student-$t(\nu)$ violations at $\nu \in \{3, 5, 10\}$ with a crossing bracketed in $(11/10, 23/20)$ (numerically $\nu_* \approx 1.121025$), a certified bimodal non-log-concave Gaussian mixture violation at $d = 11/10$ via branch dominance ($P(W_{11/10}) \le 0.764664 < 1$, numerically crossing near $d_* \approx 1.494630$), and a rigorous proof that $\lim_{d \to \infty} P(W_d) = 4$.

## Verification Layers

- **Layer 1 (`verify/verify_zero_float.py`):** Strict AST `(0, 0, 0)` pure-$\mathbb{Q}$ rational arithmetic and FLINT-Arb outward-rounded ball arithmetic certificates with explicit tail and endpoint bounds.
- **Layer 2 (`verify/hp_check.py`):** Independent 50-digit `mpmath` high-precision verification (`HP_ALL_PASS`).
- **Layer 3 (`tests/test_sepi.py`):** `pytest -W error` adversarial test suite (9/9 passing) with Gaussian positive controls and Cauchy negative controls.
- **Layer 4 (`lean/`):** Pure `Init`-only Lean 4.36.0 combinatorial and cleared-denominator rational verification (`-DwarningAsError=true`, zero `sorry`, zero `admit`, zero `native_decide`, axioms strictly in `{propext, Quot.sound}`). No measure-theoretic or real-analytic statement is formalized in Lean.
- **Layer 5 (`paper/main.tex`, `paper/main.pdf`):** Zero-warning LaTeX manuscript with publication-grade vector figures.

## Quick Run

```bash
python3 verify/verify_zero_float.py
python3 verify/hp_check.py
PYTHONPATH=. pytest -W error -v
cd lean && lake build && lake env lean -DwarningAsError=true AuditAxioms.lean
```
