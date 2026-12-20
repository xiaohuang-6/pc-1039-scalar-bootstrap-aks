# Research & Verification Log — PC-001039

## 1. Duplicate & Prior-Art Check
- GitHub issue searches on `OpenRSI-Foundation/physics-commons` (`--state all`):
  - `"PC-1039"`: 7 unrelated hits (none for PC-001039).
  - `"PC-001039"`: no matching issues.
  - Related keyword searches (`"S-matrix bootstrap"`, `"inelastic"`, `"Aks"`, `"quartic coupling"`, `"production"`, `"scalar"`): 0 prior PC-1039 submissions.
- Local accepted index and `commons_contributions.json` (`problems: 472, solutions: 1913, revisions: 4, reviews: 1`): 0 hits for `PC-0*1039`.
- Literature opened and checked directly: `arXiv:1708.06765`, `1810.12849`, `2006.08221`, `2103.11484`, `2106.10257v2` (HTML Sec. II + classical refs Lopez–Mennessier 1977, Roy 1971, Martin 1965/1966), `1710.07140`, `2203.02421`, `2210.01502`, `2301.13219v2`, `2601.22145v1` (HTML Sec. 5.2, 5.3, 6.4, App. C + Aks 1965 ref), and `2605.06613v1`.

## 2. Iterative Mathematical & Verification Fixes Caught During Self-Audit
Every flaw discovered while constructing and re-deriving the proof from scratch was fixed before the final certified run:

1. **Test amplitude decay:** Replaced a single spin-2 pole ($\Theta(s^2)$, violating $o(|s|^2)$ twice-subtracted dispersion) with the crossing-symmetric $O(1/s)$ all-spin amplitude $T_{\mathrm{box}}(s, t) = \sum_{6\text{ perms}} \frac{1}{(M_1-s)(M_2-t)}$ ($M_1=13, M_2=17$); sum rule passed to `2.13e-20`.
2. **Kernel range:** Verified $\mu_e^2 > 12$ fails $\bar{w}_J(v) \ge 0$ near $v = 4.05$ because $2v+t-4 < 0$ for $t < -4$; restricted to $\mu_e^2 = 12$.
3. **Mandelstam channel identification (`A_s` vs `A_t`) — major catch:** Re-deriving $\rho_{\mathrm{el}}^{(t)}(t, s)$ from scratch revealed the integrand carries $A_s(s_1, t)^* A_s(s_2, t)$, bounding $\operatorname{Im} f_0(s_1)\operatorname{Im} f_0(s_2)$ rather than $(\operatorname{Im} f_0(t))^2$. Redesigning Theorem 2 onto the threshold interval $[4, 11/2]$ ($\gamma = 1/5$, deg-5 Bernstein weight with only 3 nonzero integers) and Theorem 3 onto $[4, 11/2]^2 \subseteq D(t, 64)$ for $t \in [289/42, 16)$ both eliminated the channel error and eliminated the Cauchy–Schwarz factor-of-2 loss, yielding a dramatically stronger bound ($D_2 \le 0.969885$, $\int_4^{11/2}\operatorname{Im} f_0 \ge 8.450578$ at $\lambda=2.66$, and $\mu_8^{(M_{-3})} \ge 0.7010550$).
4. **Exact $s$-channel elastic subtraction (`P_{inel}` vs `Im f_{2k}`) — major catch:** Re-deriving the Aks-screening sum rule showed $P_{\mathrm{inel}, 2k}(64) = 0$ does not imply $\operatorname{Im} f_{2k}(64) = 0$; rather, $\operatorname{Im} f_{2k} = \frac{1}{2}\rho_2|f_{2k}|^2 + \frac{P_{\mathrm{inel},2k}}{2\rho_2}$, and subtracting the exact $s$-channel elastic Mandelstam representation (justified by Tonelli/Fubini) leaves $d\rho_{\mathrm{rem}}(64, t) = (d\rho(64, t) - \rho_{\mathrm{el}}^{(s)}(64, t)\,dt)|_{[16,\infty)}$. Also tightened `sum_alpha` to `sum_{alpha_k > 0} alpha_k` since $P_{\mathrm{inel}, 2k} \ge 0$.
5. **Bernstein/power basis bug at $u \to 1^-$:** Fixed `c_1mu` in `certify_D0` to expand $w_0(4+8(1-t))$ into exact power basis before calling `power_to_bernstein`, and handled endpoint intervals intersecting `ab`.
6. **Case 1/2 exponent bug:** Fixed `** 3` $\to$ `** 2` in `k1_lo, k1_hi, k2_lo, k2_hi` (and numerator `1` for $v \ge V_0$ upper bounds).
7. **Case 1c Bessel tail:** Tightened `bessel_err_bound` tail allowance from `term/3` to `term` (since $\frac{c_{m+1}}{c_m} \le \frac{13}{10}$ for $m > 10$, giving ratio $< 0.325 < 0.5$).
8. **Case 2 wrapping & precision:** Replaced centered-ball `v_iv` division with monotone endpoint bounds `K1_l, K1_h, K2_l, K2_h`, replaced `legendre_P_arb` with cancellation-free `legendre_P_gt1_arb` for $x > 1$, refined $v$-slice steps to $\le v/16$ for $v \ge 200$, and added exact monotone $K_1$ for $s_h < v_l$ plus signed-coefficient `q_hi` on $[12, 12.5]$.
9. **Case 3 proofs & wrapping:**
   - Proved exact 1-line $\cos\phi_0(y) < 2\gamma_0^{1-\beta} - 1$ Laplace bound (no unproved monotonicity of $\cos\phi_0(y)$ needed) with $\beta = 0.80$.
   - Proved exact uniform bound $w_0(s)/(s-v) \le c_u/4$ on $s > 2v - 4$ (eliminating $1/(v-4)$ singularity as $v \to 4^+$).
   - Proved monotonicity of $K_{12}$ in $(s, t)$ and along $t = -(s-4)/2$ on $E_-$ (with midpoint MVT in $v$).
   - Derived all-positive cancellation-free scaled formulas for $d^J P_J(x_t)$ and $d^J(P_J(x_0)-P_J(x_t))/(v-8/3+t)$ for $t \le -d$, introduced `phi_J_tbig_lower_arb` on $(4, 5.2]$, used cell-wise $P_J$-ratio checks on $[5.2, 12]$, and fixed `t_iv.upper() <= -d_hi` ball comparison.
   - Added `K = 8` ($J_{\max} = 16$) to `certificate.json` and adaptive subdivision on `w_el_cells` in `certify_theorem3`.
   - Bumped `certify_D0` for Theorem 1 to `n_sub = 32000` to push `D1_cert_hi` strictly below `2.75` (`2.747521`).
10. **Aks base clarification:** Corrected asymptotic high-$R$ comparison to $B_{\mathrm{even}}(s) = \sqrt{\chi(2R^2-1)} \sim 2R$ vs $B_{\mathrm{all}}(s) = \chi(2R-1) \sim 4R$.
11. **Theorem 3 $L^2$ norm scaling:** Fixed factor to $\|\rho_{\mathrm{rem}}(64,\cdot)\|_{L^2_{-2}} = (\int_{16}^\infty t^{-2}|\rho_{\mathrm{rem}}|^2\,dt)^{1/2} = \frac{1}{4}\|g\|_{L^2([0,1], dy)}$ for $g(y) = \rho_{\mathrm{rem}}(64, 16/y)$.

## 3. Referee-Audit Fixes (Addressing All 4 Items)
1. **Certified lower-bound divisors for `kappa_K`:** Added `N_inf_lo` and `N2_lo` enclosures inside `certify_theorem3` (now emitted in `check_output.txt`), divided `c_FG_inv * sum_alpha_pos` by `N_inf_lo` and `N2_lo` (instead of `N_inf_hi`, `N2_hi`), guarded `sum_alpha_pos` with `a.upper() > 0`, and updated `proof.md` and `candidate.json` verbatim.
2. **Exact Case 1a spin range:** Updated `proof.md` (Theorems 1(3) & 2, Case 2 wording), `README.md`, and `verify.py` comments to state the exact Case 1a condition $\tilde{\lambda} = \sqrt{J(J+1)/(v-4)} \le 0.4$, equivalently $J \le J_*(v) \equiv \sqrt{0.16(v-4)+1/4} - 1/2$.
3. **Prose/docstring fixes:** Fixed `proof.md` `(s-4)(t-4)=64` $\to$ exact Karplus boundary `(s-16)(t-4)=64` (showing explicitly both $t < t_{\mathrm{el}}(s_i)$ for $16 < s_i < s_{\mathrm{el}}(t)$ and $s_{\mathrm{el}}(s_i) > 20 > 16 > t$ since $s_i < 17.68 < 20$); `4/(v-4) P_J'(x_0)` $\to$ `2/(v-4) P_J'(x_0)`; `A_t(v, 4/3)` $\to$ `A_s(v, 4/3)`; and `verify.py` docstring `135/169` $\to$ `135/199`.
4. **Endpoint log bound & pure `Decimal` scientific formatting:** Fixed `verify.py` `mag2` from `(arb(8)/(arb(8)-d_hi)).log()` to `arb(8).log()` and added `arb_lo_sci` / `arb_hi_sci` using `Decimal(f"1e{exp-(sig-1)}")` with `ROUND_FLOOR` / `ROUND_CEILING`, removing all round-to-nearest `float` formatting from certified outputs (which also corrected `min_HK_el_lo` 1-ulp rounding on $K=1..4$ and `M3_lb` / `L2_lb` / `M_crit` 1-ulp rounding).

## 4. Final Verification Run
- Command: `python3 -B verify.py` (output saved to `check_output.txt`).
- Exit code: `0`, runtime `452.2s`.
- Summary line: `SUMMARY status=VERIFIED problem=PC-001039 lambda_cert_hi=2.747521 D2_cert_hi=0.969885 int_Imf0_4_5p5_at_2p66_lo=8.450578 K8_mu_M3_lo=7.010550e-1 K8_lam_ub_M1_eps0=1.208751 K8_M_crit_lo=5.01431e+1 B_even_64_lo=2.612446 elapsed_sec=452.2`.
