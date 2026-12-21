# PC-12246: Intermittency Correction to the Lyapunov Dimension of Isotropic Turbulence

**Claim type:** Partial result (analytical theorems + exact Sabra shell-model bounds + finite-time, finite-window audit of 300 Sabra shell-model runs).

## Summary

This package addresses **PC-12246** (*Intermittency correction to the Lyapunov dimension of isotropic turbulence*, restated as open in Ho, Clark, & Berera, *Atmosphere* 15, 1053 (2024), [arXiv:2406.09885](https://arxiv.org/abs/2406.09885)). It does **not** settle the full 3D Navier–Stokes asymptotic exponent $\gamma$ unconditionally; instead, it establishes three conditional/exact theorems, a corrected onset-bias proposition, and a finite-time, finite-window high-$\mathrm{Re}$ Sabra shell-model benchmark (explicitly distinguished from 3D Navier–Stokes):

1. **Theorem 1 (Multifractal fixed-point law & sharp concavity bounds):** For any admissible concave $\zeta$ with $\zeta(0)=0, \zeta(3)=1, h_{\min} > -1$, the active-dimension exponent $\gamma_{\mathrm{MF}}(d) = \sup_{h \ge h_{\min}} \frac{d-c(h)}{1+h}$ is the unique positive root of $\zeta(\gamma) + \gamma = d$, crossing $3d/4$ at $d_{\mathrm{MF}} = 4$. At $d = 3$, $\gamma_{\mathrm{MF}}(3)$ obeys the **sharp** bounds $\frac{6}{2+\zeta(2)} \le \gamma_{\mathrm{MF}}(3) \le \frac{5-3\zeta(2)}{2-\zeta(2)} < \frac{9}{4}$ (both endpoints attained by explicit concave scaling functions) and the quadratically tight $\zeta(9/4)$ bracket $\frac{18-12q}{7-4q} \le \gamma_{\mathrm{MF}}(3) \le \frac{27}{9+4q}$ (giving She–Leveque: $\gamma_{\mathrm{MF}}(3) = 2.231367 \in [2.22557, 2.23317]$ from $\zeta_2$ alone). We also prove the exact comparison criterion against the uniform-scale Ruelle exponent $\gamma_{\mathrm{R}}(3) = \frac{45}{16} - \frac{3}{4}\zeta(9/4)$ and give an explicit counterexample $\zeta_{\mathrm{ce}}(p)=\min(2p/5,1)$ with $\gamma_{\mathrm{MF}}(3) = 15/7 > 171/80 = \gamma_{\mathrm{R}}(3)$.
2. **Theorem 2 (Conditional periodic Lieb–Thirring estimate & critical-dimension gap $d_{\mathrm{LT}} = 2 < 3 < 4 = d_{\mathrm{MF}}$):** Conditionally on smooth, resolved, statistically stationary dynamics with existing Lyapunov sums (CFMT volume-element trace bound) and either velocity-independent forcing ($Df=0$) or a controlled tangent forcing term ($\sigma_f, \Delta_f$ tracked explicitly), we recall the periodic $d$-dimensional incompressible Navier–Stokes scalar trace estimate in terms of $\langle V^{-1}\int_{\mathbb{T}^d}\varepsilon^{(d+2)/4}\,dx\rangle^{d/(d+2)}$ with exact traceless-strain factor $\sqrt{(d-1)/(2d)}$. Under conditional cutoff models, this yields $\gamma_{\mathrm{LT}}(d) = \frac{3d}{4} + \frac{3d}{4(d+2)}\bigl(\frac{d+2}{4} - \zeta(\frac{3(d+2)}{4})\bigr)$ and $\gamma_{\mathrm{LT}}^{\mathrm{sc}}(d) = \frac{d}{d+2}\gamma_{\mathrm{MF}}(d+2)$, both crossing $3d/4$ at $d_{\mathrm{LT}} = 2 < 4 = d_{\mathrm{MF}}$ (She–Leveque: $2.231367 < 2.25 < 2.267161 < 2.267966$). By Jensen's inequality, $\langle \varepsilon_r^q \rangle \le \langle \varepsilon^q \rangle$ for $q = (d+2)/4 > 1$ ($q = 5/4$ at $d = 3$), so matching equality between pointwise and coarse-grained scaling is not proved unconditionally; the obstruction is limited strictly to the displayed scalar estimate.
3. **Theorem 3 (Exact Sabra shell-model upper bounds):** For the viscous Sabra model ($\lambda > 1$, $\epsilon \in \mathbb{R}$, arbitrary $N \ge 1$), we prove an exact Jacobian trace inequality giving (b) an unconditional mean-dissipation bound $D_{\mathrm{KY}} \le 2\log_\lambda(k_\eta/k_0) + \frac{1}{2}\log_\lambda(2\log_\lambda(k_\eta/k_0)+c) + C$, and (c) an $S_p$-conditional bound $D_{\mathrm{KY}} \le \frac{2}{(1+\zeta_p/p)\ln\lambda}\ln\mathrm{Re} + C_p$ that strictly beats the K41 slope $\frac{3}{2\ln\lambda}$ for every $p \in \mathcal{P}_{\mathrm{adm}} \cap (1, 3)$ with $\zeta_p/p > 1/3$ and flips sign for $p > 3$ with $\zeta_p/p < 1/3$. Optimizing gives $\limsup_{\mathrm{Re}\to\infty} D_{\mathrm{KY}}/\ln\mathrm{Re} \le \inf_{p \in \mathcal{P}_{\mathrm{adm}}} \frac{2}{(1+\zeta_p/p)\ln\lambda}$, requiring admissible $p_k \downarrow p_*$ with uniform-in-$(\mathrm{Re}, N)$ envelopes $K_{p_k}$ to reach $p_*/\ln\lambda$ (general concave $\zeta$ allows $p_* < 1$, e.g. $\zeta_{\mathrm{low}}(p)=\min(2p, 2-p/3)$ has $p_* = 2/3 < 1$).
4. **Proposition 4 (Onset bias) & finite-time, finite-window Sabra audit (300 runs, $\mathrm{Re} \in [52.5, 9.44\times 10^7]$):** Proposition 4 proves upward local log-slope overshoot for power-law offsets $c(\mathrm{Re}^{\gamma_0}-\mathrm{Re}_c^{\gamma_0})$, corrects the logarithmic onset-bias claim (the pure hinge $D = \alpha_0\max(0, \ln(\mathrm{Re}/\mathrm{Re}_c))$ is biased **downward**, giving exact slope $\alpha_0/2$ for two equidistant points across $\mathrm{Re}_c$ and $2.119678 < 2.132314$ on the `lowre` grid), and states the exact covariance criterion $\operatorname{Cov}(\ln\mathrm{Re}, \Delta) < 0$ for upward bias from decaying low-$\mathrm{Re}$ deficits. Auditing 44 low/moderate-$\mathrm{Re}$ and 256 independent high-$\mathrm{Re}$ Sabra runs ($\lambda=2, \epsilon=1/2$, $t_{\mathrm{meas}} \in [35, 100]$; solver source and 10 exploratory `qr`/`dt`/`N` spot checks are unbundled) gives a plausible stiff-tail diagnosis for raw `trace_err` ($0.6300\text{--}0.9403$: $99.9999\%\text{--}100.0028\%$ of the trace discrepancy lies in shells $\nu k_n^2 \overline{\Delta t} > 10$, $n = N-1$ sits at $0.959\text{--}0.997$ of $\ln(\varepsilon_{\mathrm{mach}})/\overline{\Delta t}$, and 13 unfloored viscous shells match $-\nu k_n^2$ to $< 0.20\%$), without claiming exclusive QR-floor attribution or bundled convergence certification at $j_{\mathrm{KY}}$. On this finite window, OLS against $\ln\mathrm{Re}_\varepsilon = \frac{1}{3}\ln\bar\varepsilon - \ln\nu$ yields slope **$2.132314$** (i.i.d. SE $0.001521$, $z = -20.87$; CR1 SE $0.003356$, $z = -9.46$; ratio $0.985338$ vs K41 $\frac{3}{2\ln 2} = 2.164043$; independent halves: $2.134115$ and $2.130511$, $1.19\sigma$ apart; cluster bootstrap 99% CI $[2.122504, 2.144811]$; `highre` curvature is flat, while over $\nu \le 5\times 10^{-4}$ quadratic $b_2 = -0.001054 \pm 0.000584$ CR1, $z = -1.80$, driven by $\nu = 5\times 10^{-4}, 2\times 10^{-4}$), alongside $\lambda_{\max} \propto \mathrm{Re}^{0.45371 \pm 0.00162}$ and $\zeta_2 = 0.7252, \zeta_4 = 1.2701, \zeta_6 = 1.7370$.

## Scope Clarification

Shell-model Sabra computations provide rigorous-in-model evidence and diagnostic insight into low-$\mathrm{Re}$ onset and errors-in-variables pitfalls; they do **not** prove $\gamma < 9/4$ for 3D incompressible Navier–Stokes.

## Files

- `proof.md` — Complete proofs of Theorems 1–3, Proposition 4, the numerical/statistical audit of all 300 Sabra runs, and verified references.
- `verify.py` — Standalone verification script using 256-bit `flint.arb` interval arithmetic, 50-digit `Decimal` outward-rounded regression bounds, exact random-Jacobian trace checks, and SHA-256 verification of bundled datasets.
- `verify.sh` — Runs `verify.py` cleanly.
- `check_output.txt` — Recorded output of `sh verify.sh`.
- `data/sabra_lowre.json` — 44 low/moderate-$\mathrm{Re}$ Sabra runs (SHA-256 `e27f2109ce49b6835eb2aa1bae34a508cbaebbcc373c59d3076f48982b8367f0`).
- `data/sabra_highre_0.json` — 128 high-$\mathrm{Re}$ Sabra runs, ensemble 0 (SHA-256 `0d262072742b1ee7acbe4bef01e6b2fa50a2292bb70b36451e957f74bd1bca06`).
- `data/sabra_highre_1.json` — 128 high-$\mathrm{Re}$ Sabra runs, ensemble 1 (SHA-256 `408572919e8efc3a3afa329d16e7ffc15960290fcbad3d19540431acfb4c2eae`).
- `candidate.json` — Machine-readable summary metadata.
- `log.md` — Work and verification log.

## Reproduction

Requires Python 3 with `python-flint` (`flint.arb`) and `numpy`.

```sh
sh verify.sh
```

Expected exit code `0`, ending with `SUMMARY_JSON: {..., "status": "PASS", ...}`.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) (original, preserved untouched) includes the recoverable research tool calls, their outputs and final verification. [Revision 1 redacted trajectory](trace/revision_1_events.jsonl) records the revision-1 repair steps and fresh verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
