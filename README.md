# PC-12246: Intermittency Correction to the Lyapunov Dimension of Isotropic Turbulence

**Claim type:** Partial result (analytical theorems + exact Sabra shell-model bounds + error-controlled audit of 300 Sabra shell-model runs).

## Summary

This package addresses **PC-12246** (*Intermittency correction to the Lyapunov dimension of isotropic turbulence*, restated as open in Ho, Clark, & Berera, *Atmosphere* 15, 1053 (2024), [arXiv:2406.09885](https://arxiv.org/abs/2406.09885)). It does **not** settle the full 3D Navier–Stokes asymptotic exponent $\gamma$ unconditionally; instead, it establishes three rigorous theorems, an onset-overshoot proposition, and a fully audited high-$\mathrm{Re}$ Sabra shell-model benchmark (explicitly distinguished from 3D Navier–Stokes):

1. **Theorem 1 (Multifractal fixed-point law & sharp concavity bounds):** For any admissible concave $\zeta$ with $\zeta(0)=0, \zeta(3)=1, h_{\min} > -1$, the active-dimension exponent $\gamma_{\mathrm{MF}}(d) = \sup_{h \ge h_{\min}} \frac{d-c(h)}{1+h}$ is the unique positive root of $\zeta(\gamma) + \gamma = d$, crossing $3d/4$ at $d_{\mathrm{MF}} = 4$. At $d = 3$, $\gamma_{\mathrm{MF}}(3)$ obeys the **sharp** bounds $\frac{6}{2+\zeta(2)} \le \gamma_{\mathrm{MF}}(3) \le \frac{5-3\zeta(2)}{2-\zeta(2)} < \frac{9}{4}$ (both endpoints attained by explicit concave scaling functions) and the quadratically tight $\zeta(9/4)$ bracket $\frac{18-12q}{7-4q} \le \gamma_{\mathrm{MF}}(3) \le \frac{27}{9+4q}$ (giving She–Leveque: $\gamma_{\mathrm{MF}}(3) = 2.231367 \in [2.22557, 2.23317]$ from $\zeta_2$ alone). We also prove the exact comparison criterion against the uniform-scale Ruelle exponent $\gamma_{\mathrm{R}}(3) = \frac{45}{16} - \frac{3}{4}\zeta(9/4)$ and give an explicit counterexample $\zeta_{\mathrm{ce}}(p)=\min(2p/5,1)$ with $\gamma_{\mathrm{MF}}(3) = 15/7 > 171/80 = \gamma_{\mathrm{R}}(3)$.
2. **Theorem 2 (Critical-dimension gap $d_{\mathrm{LT}} = 2 < 3 < 4 = d_{\mathrm{MF}}$):** Reducing the periodic $d$-dimensional incompressible Navier–Stokes trace bound via the periodic Lieb–Thirring inequality and exact traceless-strain factor $\sqrt{(d-1)/(2d)}$ yields $\gamma_{\mathrm{LT}}(d) = \frac{3d}{4} + \frac{3d}{4(d+2)}\bigl(\frac{d+2}{4} - \zeta(\frac{3(d+2)}{4})\bigr)$ and self-consistent counterpart $\gamma_{\mathrm{LT}}^{\mathrm{sc}}(d) = \frac{d}{d+2}\gamma_{\mathrm{MF}}(d+2)$, both crossing $3d/4$ at $d_{\mathrm{LT}} = 2$. Physical $d = 3$ lies strictly inside $(2, 4)$, so $\gamma_{\mathrm{MF}}(3) < \frac{9}{4} < \gamma_{\mathrm{LT}}(3) < \gamma_{\mathrm{LT}}^{\mathrm{sc}}(3)$ (She–Leveque: $2.231367 < 2.25 < 2.267161 < 2.267966$), showing global $L^{5/2}$-strain Lieb–Thirring bounds cannot prove $\gamma < 9/4$ for 3D intermittent turbulence.
3. **Theorem 3 (Exact Sabra shell-model upper bounds):** For the viscous Sabra model ($\lambda > 1$, $\epsilon \in \mathbb{R}$, arbitrary $N \ge 1$), we prove an exact Jacobian trace inequality giving (b) an unconditional mean-dissipation bound $D_{\mathrm{KY}} \le 2\log_\lambda(k_\eta/k_0) + \frac{1}{2}\log_\lambda(2\log_\lambda(k_\eta/k_0)+c) + C$, and (c) an $S_p$-conditional bound $D_{\mathrm{KY}} \le \frac{2}{(1+\zeta_p/p)\ln\lambda}\ln\mathrm{Re} + C_p$ that strictly beats the K41 slope $\frac{3}{2\ln\lambda}$ for every $p \in (p_*, 3)$ (with optimal $p_*$ solving $\zeta(p_*)+p_*=2$, mirroring Theorem 1 at $d=2$) and flips sign for $p > 3$.
4. **Proposition 4 (Onset overshoot) & Sabra audit (300 runs, $\mathrm{Re} \in [52.5, 9.44\times 10^7]$):** Auditing 44 low/moderate-$\mathrm{Re}$ and 256 independent high-$\mathrm{Re}$ Sabra runs ($\lambda=2, \epsilon=1/2$) resolves the low-$\mathrm{Re}$ overshoot ($2.3161 \to 2.1520$ after dropping laminar/onset levels), diagnoses the raw global trace discrepancy ($0.63\text{--}0.94$) as the IEEE-754 double-precision QR floor in stiffest shells (while all 13 unfloored viscous shells $1 \le \nu k_n^2 \overline{\Delta t} \le 10$ match $-\nu k_n^2$ to $< 0.20\%$), and identifies within-level errors-in-variables attenuation. Against the dimensionally exact invariant $\ln\mathrm{Re}_\varepsilon = \frac{1}{3}\ln\bar\varepsilon - \ln\nu$, the slope is **$2.132314$** (i.i.d. SE $0.001521$, $z = -20.87$; CR1 cluster-robust SE $0.003356$, $z = -9.46$; ratio $0.985338$ vs K41 $\frac{3}{2\ln 2} = 2.164043$; independent halves: $2.134115$ and $2.130511$, $1.19\sigma$ apart; cluster bootstrap 99% CI $[2.122504, 2.144811]$; `highre` curvature is flat, while over $\nu \le 5\times 10^{-4}$ quadratic $b_2 = -0.001054 \pm 0.000584$ CR1, $z = -1.80$, driven by $\nu = 5\times 10^{-4}, 2\times 10^{-4}$), alongside $\lambda_{\max} \propto \mathrm{Re}^{0.45371 \pm 0.00162}$ and $\zeta_2 = 0.7252, \zeta_4 = 1.2701, \zeta_6 = 1.7370$.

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

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
