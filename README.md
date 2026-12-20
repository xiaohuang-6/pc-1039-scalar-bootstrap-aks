# PC-001039 — Rigorous Partial Result

Self-contained, independently verifiable partial result on **PC-001039** (*Particle production at the four-dimensional scalar S-matrix bootstrap bound*), certified entirely with `python-flint` ball arithmetic (`ctx.prec = 192`) and `Decimal` directed rounding (`ROUND_FLOOR` / `ROUND_CEILING`), with **zero** external SDP solvers, **zero** spin truncation, and **zero** $L \to \infty$ extrapolation.

## Contents

- `proof.md` — Complete self-contained proof of Theorems 1–3, exact hypotheses, conventions, literature comparison, and honest statement of the remaining open gap.
- `verify.py` — Independent interval-arithmetic verifier checking all rational identities, exact moments, closed-form $\bar{w}_0$, crossing-symmetric `T_box` sum rule, Froissart–Gribov and Mandelstam normalization, all-$v$/all-even-$J$ positivity for $w_0^{(1)}$ and $w_0^{(2)}$, certified bounds $D_1, D_2$, Taylor-model $M_{-3}$ and $L^2_{-2}$ norms, positivity of $H_1, \dots, H_8$ on $[16/3, 16]$, conditional $\lambda$ bounds, and Aks-screening bases.
- `certificate.json` — Compact rational/decimal certificate (2.8 KB) for $w_0^{(1)}$ (deg 10), $w_0^{(2)}$ (deg 5), and $H_1, \dots, H_8$ ($J_{\max} = 2, \dots, 16$).
- `check_output.txt` — Captured output of `python3 -B verify.py` (exit 0, `452.2s`).
- `candidate.json` — Structured summary of verified claims, exact constants, hypotheses, and duplicate-check results.
- `log.md` — Research, audit, bug-fix, and verification log.

## Summary of Verified Results

- **Theorem 1 (All-$v$, all-even-$J$ dual bound & stability):** $\lambda \le 2.747521 < 2.75$ (strictly below Lopez–Mennessier 1977 with no extrapolation or spin cutoff), with $\sum_{J\text{ even}}\int_{16}^\infty \frac{\bar{w}_J^{(1)}(s)}{2\rho_2(s)} P_{\mathrm{inel}, J}(s)\,ds \le 2.747521 - \lambda$ and explicit linear-in-$(2J+1)$ asymptotic penalty $\bar{w}_J^{(1)}(v) \ge \frac{4.056424(2J+1)}{(v-4/3)^3}$ for $v \ge 4000$ and even $2 \le J \le \sqrt{0.16(v-4)+1/4}-1/2$ (i.e. $\sqrt{J(J+1)/(v-4)} \le 0.4$).
- **Theorem 2 (Threshold $S$-wave lower bound):** $\lambda - \frac{1}{5}\int_4^{11/2} \operatorname{Im} f_0(s)\,ds \le 0.969885$, forcing $\int_4^{11/2} \operatorname{Im} f_0(s)\,ds \ge 5(\lambda - 0.969885)_+$ ($\ge 8.450578$ at $\lambda = 2.66$, over $81\%$ of the unitarity ceiling $\approx 10.3798$).
- **Theorem 3 (Unconditional even-spin Aks screening at $s=64$, $t_{\mathrm{MP}}=16$):** Zero-unknown-constant certificates for $K = 1, \dots, 8$ ($J_{\max} = 2, \dots, 16$) using $[4, 11/2]^2 \subseteq D(t, 64)$ on $t \in [289/42, 16)$ (zero Cauchy–Schwarz loss). At $K=5$ ($J_{\max}=10$), $\|\rho_{\mathrm{rem}}(64,\cdot)\|_{M_{-3}} \le 1$ and $P_{\mathrm{inel}, 2..10}(64) = 0$ already force $\lambda \le 2.302375 < 2.661336$; at $K=8$ ($J_{\max}=16$), $\mu_8^{(M_{-3})} \ge 0.7010550$, $\mu_8^{(L^2_{-2})} \ge 110.0932$, $\lambda \le 1.208751$ ($M=1, \varepsilon=0$), $\lambda \le 1.725245$ ($M=10, \varepsilon=0$), and $\lambda < 2.661336$ for all $M \le 50.1431$ ($\varepsilon = 0$). Also proves the exact identical-boson even-spin Aks base $B_{\mathrm{even}}(s) = \sqrt{\chi(2R(s)^2-1)} \in [2.612446, 2.612447]$ at $s=64$ (vs $B_{\mathrm{all}} \in [3.721769, 3.721770]$).

## Reproduction

Requires Python 3 with `python-flint` (`flint 0.9.0` used in verification; standard library otherwise):

```sh
python3 -B verify.py
```

Expected exit code: `0`, ending with:

```text
SUMMARY status=VERIFIED problem=PC-001039 lambda_cert_hi=2.747521 D2_cert_hi=0.969885 int_Imf0_4_5p5_at_2p66_lo=8.450578 K8_mu_M3_lo=7.010550e-1 K8_lam_ub_M1_eps0=1.208751 K8_M_crit_lo=5.01431e+1 B_even_64_lo=2.612446 elapsed_sec=452.2
```

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
