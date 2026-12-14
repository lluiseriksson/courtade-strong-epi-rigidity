# Gaussian Rigidity and Complete Refutation of Courtade's Strong Entropy Power Inequality

Companion five-layer verification repository for the manuscript:

> **Gaussian Rigidity and Complete Refutation of Courtade's Strong Entropy Power Inequality for Non-Gaussian Noise**
> Lluis Eriksson (December 2026)

Resolving the open problem posed by T. A. Courtade (*A Strong Entropy Power Inequality*, arXiv:1602.03033, 2016; *IEEE Trans. Inf. Theory* **64**(4), 2173 to 2192, 2018, Section II) across all dimensions $n \ge 1$.

## Main Results Verified

1. **Score Rate-Distortion Obstruction (Theorem 1.2):** Any noise vector $W$ on $\mathbb{R}^n$ with finite second moment and finite Fisher information $J(W) < \infty$ satisfying Courtade's Strong EPI must obey $N(W) N(S(W) + \sqrt{\delta} Z) \ge 1$ for every $\delta > 0$, hence $P(W) = N(W) N(S(W)) \ge 1$ (and immediately fails whenever $S(W)$ has a singular or atomic component).
2. **Score-Entropy Santalo Inequality (Theorem 1.3):** Extending Artstein-Avidan, Klartag, Schutt, and Werner (2012) beyond $C^2$ via a three-line Kullback-Leibler, Fenchel-Young, and functional Blaschke-Santalo proof, every log-concave $W$ satisfies $P(W) \le 1$ with an exact three-term nonnegative deficit identity and equality if and only if $W$ is non-degenerate Gaussian.
3. **Complete Gaussian Rigidity and Infinite-Fisher Refutation (Theorem 1.4):** A finite-Fisher log-concave vector $W \in \mathbb{R}^n$ satisfies Courtade's Strong EPI if and only if $W$ is non-degenerate Gaussian. Every uniform measure on an arbitrary convex body $K \subset \mathbb{R}^n$ and every affine product exponential law also violates Courtade's Strong EPI in all $n \ge 1$.
4. **Explicit Certified Witnesses (Theorem 1.5):** Closed-form Uniform Cube $K$-bin ramp witness ($\varepsilon = 1/10$, $K = 100, 1000$), Laplace-Gaussian binary-sign witness ($\sigma = 1/10, 1/5$), and Exponential ramp witness ($\varepsilon = 1/10$, $M = 100, 200$), lifting identically to all $n \ge 1$ by tensorization.
5. **Beyond Log-Concavity (Theorem 1.6):** Exact reciprocal duality $P(\mathrm{Logistic}) = e^2/\pi^2 < 1 < \pi^2/e^2 = P(\mathrm{Cauchy})$, Student-$t(\nu)$ critical threshold $\nu_* = 1.121024788167\dots$ (refuting all finite-variance $\nu > 2$), and symmetric Gaussian mixture critical threshold $d_* = 1.494630495\dots$.

## Verification Layers

- **Layer 1 (`verify/verify_zero_float.py`):** Strict AST `(0, 0, 0)` pure-$\mathbb{Q}$ rational arithmetic and FLINT-Arb outward-rounded ball arithmetic certificates with explicit tail and endpoint bounds.
- **Layer 2 (`verify/hp_check.py`):** Independent 50-digit `mpmath` high-precision verification (`HP_ALL_PASS`).
- **Layer 3 (`tests/test_sepi.py`):** `pytest -W error` test suite with Gaussian positive controls and Cauchy negative controls.
- **Layer 4 (`lean/`):** Pure `Init`-only Lean 4.36.0 formalization (`-DwarningAsError=true`, zero `sorry`, zero `admit`, zero `native_decide`, axioms strictly in `{propext, Quot.sound}`).
- **Layer 5 (`paper/main.tex`, `paper/main.pdf`):** Zero-warning LaTeX manuscript with publication-grade vector figures.

## Quick Run

```bash
python3 verify/verify_zero_float.py
python3 verify/hp_check.py
PYTHONPATH=. pytest -W error -v
cd lean && lake build && lake env lean -DwarningAsError=true AuditAxioms.lean
```