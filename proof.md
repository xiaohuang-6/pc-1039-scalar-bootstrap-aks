# Rigorous Partial Results for PC-001039: Certified All-Spin Dual Stability, Threshold $S$-Wave Lower Bound, and Non-Asymptotic Even-Spin Aks Screening

**Status:** Rigorous, self-contained **partial result** (does **not** unconditionally resolve full PC-001039; see Section 6 for the exact remaining open gap).
**Verification:** All rational identities, all-$v$/all-even-$J$ positivity proofs, dual bounds, Taylor-model supremum/$L^2$ norms, and Aks-screening certificates are independently checked in `verify.py` using `python-flint` ball arithmetic (`ctx.prec = 192`, $\approx 57$ decimal digits) and `Decimal` directed rounding (`ROUND_FLOOR` / `ROUND_CEILING`), reading only the tiny rational/decimal certificate `certificate.json`. No external SDP solvers, no spin truncation, and no $L \to \infty$ extrapolation are used.

---

## 1. Problem Setup, Conventions, and Exact Hypotheses

We consider the $2 \to 2$ scattering amplitude $M(s, t, u)$ of a single real $\mathbb{Z}_2$-symmetric ($\phi \to -\phi$) scalar boson of mass $m = 1$ in $3+1$ dimensions with no bound states, where $s + t + u = 4$ and the crossing-symmetric subtraction point is $s_0 = t_0 = u_0 = 4/3$. Define the quartic coupling parameter
$$\lambda \equiv \frac{M(4/3, 4/3, 4/3)}{32\pi}.$$
In the physical $s$-channel ($s > 4$), $t(z) = \frac{s-4}{2}(z-1)$, $u(z) = -\frac{s-4}{2}(z+1)$, and the even-spin partial-wave expansion is
$$M(s, t(z)) = 16\pi \sum_{J \ge 0,\; J\text{ even}} (2J+1)\, f_J(s)\, P_J(z), \qquad S_J(s) = 1 + i\rho_2(s)\, f_J(s), \qquad \rho_2(s) = \sqrt{\frac{s-4}{s}}.$$
Partial-wave unitarity $|S_J(s)| \le 1$ ($s \ge 4$, even $J \ge 0$, with equality on the elastic strip $4 < s < 16$) is equivalent to
$$\operatorname{Im} f_J(s) = \frac{1}{2}\rho_2(s)\, |f_J(s)|^2 + \frac{P_{\mathrm{inel}, J}(s)}{2\rho_2(s)}, \qquad P_{\mathrm{inel}, J}(s) \equiv 1 - |S_J(s)|^2 \in [0, 1],$$
which implies $\operatorname{Im} f_J(s) \ge \frac{P_{\mathrm{inel}, J}(s)}{2\rho_2(s)} \ge 0$ and $\operatorname{Im} f_J(s) \le \frac{2}{\rho_2(s)}$. Writing $S_0(s) = |S_0(s)| e^{i\delta_0(s)}$ gives $\rho_2 \operatorname{Re} f_0 = |S_0|\sin\delta_0$ and $\rho_2 \operatorname{Im} f_0 = 1 - |S_0|\cos\delta_0$.

For identical bosons, the elastic and inelastic cross sections satisfy (from $\sigma_{\mathrm{el}} = \frac{1}{2}\frac{1}{64\pi^2 s}\int |M|^2 d\Omega$ and $\sigma_{\mathrm{tot}} = \frac{16\pi}{\sqrt{s(s-4)}}\sum_{J\text{ even}}(2J+1)\operatorname{Im} f_J(s)$)
$$\sigma_{\mathrm{inel}}(s) = \frac{8\pi}{s-4} \sum_{J \ge 0,\; J\text{ even}} (2J+1)\, P_{\mathrm{inel}, J}(s) \qquad (s > 16).$$

**Hypotheses for Theorems 1 and 2.** We assume that $M(s, t, u)$ is completely crossing-symmetric, has no bound states (cuts only on $s, t, u \ge 4$), satisfies partial-wave unitarity $|S_J(s)| \le 1$ for all $s \ge 4$ and even $J \ge 0$, and obeys fixed-$t$ twice-subtracted dispersion relations for $t \in [-4, 0]$ with $M(s, t) = o(|s|^2)$ as $|s| \to \infty$ (as established by Martin 1965, 1966 under axiomatic analyticity and unitarity). Note that for every $v > 4$, the interval $t \in [-4, 4/3]$ lies strictly inside the proven Martin ellipse of convergence of the $v$-channel absorptive part $A_v(v, t)$: for $4 < v < 16$, the right extremity is $t = 16$ and the left extremity is $4 - v - 16 = -v - 12 < -16 < -4$; for $v \ge 16$, the right extremity is $t = 4 > 4/3$ and the left extremity is $4 - v - 4 = -v \le -16 < -4$.

**Additional Hypotheses for Theorem 3.** We additionally assume elastic unitarity $|S_J(s)| = 1$ on $(4, 16)$ (in both $s$- and $t$-channels), the Mandelstam double-spectral representation in the elastic strip ($4 < t < 16$ and $s < s_{\max}(t) = \frac{4(3t+4)^2}{(t-4)^2}$, with multi-particle threshold $t_{\mathrm{MP}} = 16$), twice-subtracted convergence $\int_4^\infty t_1^{-3} |A_t(64+i0, t_1)|\,dt_1 < \infty$ (implied by $M(64+i0, t) = o(|t|^2)$), and finiteness of the weighted remainder norm $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{M_{-3}}$ (or $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{L^2_{-2}}$) defined in Section 4.

### Relation to Prior Literature

Only sources directly opened and inspected in this study are cited:

| Work | Result / Method | Relation to This Contribution |
|---|---|---|
| Lopez & Mennessier, *Nucl. Phys. B* 118, 426–444 (1977) (cited in `arXiv:2106.10257v2`) | Analytical bound $\lambda \le 2.75$ (in $g_0 = \lambda$ normalization). | Theorem 1 proves $\lambda \le 2.747521 < 2.75$ strictly with an explicit all-$v$/all-$J$ stability penalty. |
| Roy, *Phys. Lett. B* 36, 353–356 (1971); Martin, *Nuovo Cim. A* 42, 930–953 (1965) & 44, 1219 (1966) (cited in `arXiv:2106.10257v2`) | Roy equations and enlarged analyticity domain / Martin ellipse. | Foundation for the fixed-$t$ dispersion kernels and convergence domain $t \in [-4, 4/3]$. |
| Paulos et al., *JHEP* 12 (2019) 040 (`arXiv:1708.06765`); Guerrieri, Penedones, Vieira, *PRL* 122, 241604 (2019) (`arXiv:1810.12849`); He & Kruczenski (`arXiv:2103.11484`) | Higher-dimensional primal and dual S-matrix bootstrap frameworks. | Numerical primal/dual context ($\lambda_{\max}^{\mathrm{el}} \approx 2.66$). |
| Correia, Sever, Zhiboedov (`arXiv:2006.08221`); Martin & Roy (`arXiv:1710.07140`); Kruczenski, Penedones, van Rees (`arXiv:2203.02421`); Elias Miro, Guerrieri, Gumus (`arXiv:2210.01502`) | Analytic toolkit, asymptotic inelasticity lower bound in $\pi\pi$, Snowmass review, positivity-bootstrap bridge. | Background on analytic unitarity and elastic-strip double-spectral positivity. |
| Guerrieri & Sever, *PRL* 127, 251601 (2021) (`arXiv:2106.10257v2`) | Dual bound $g_0 \le 2.7272 < 2.75$ at $\mu_e^2 \le 12$ using $L = 0\text{--}4$ with $J_{\max}$ cutoff and $L \to \infty$ extrapolation. | Our Theorem 1 is slightly looser numerically ($2.747521$ vs $2.7272$) but requires **zero** spin truncation, **zero** $L \to \infty$ extrapolation, and certifies every $(v, J)$ via ball arithmetic. |
| Antunes, Costa, Pereira (`arXiv:2301.13219v2`); Elias Miro, Guerrieri, Gumus (`arXiv:2605.06613v1`) | Numerical inelasticity exploration ($\lambda_{\max} \approx 2.66$) and Cusp B characterization ($c_{0,0}^{\max} \simeq 2.66$). | Confirms the target elastic benchmark value. |
| Gumus, Leflot, Tourkine, Zhiboedov (`arXiv:2601.22145v1`); Aks, *J. Math. Phys.* 6, 516–532 (1965) (cited therein) | Primal elastic $\max c_0/(32\pi) = 2.661336$ (2PRR reaches $2.384$; injecting 2PRR $c_0 = 40\pi$ inelasticity lowers it to $2.657629$); rigid Aks screening with all spins $J = 0, \dots, J_{\max}$, asymptotic base $B(s) = \chi(2R(s)-1)$ with unspecified constants $(C, J_0)$ and conjectured planar-cross $t_{\mathrm{MP}}$. | Theorem 3 provides the **unconditional** ($t_{\mathrm{MP}} = 16$), **non-asymptotic**, **zero-unknown-constant**, **even-spin-only** ($J = 2, \dots, 2K$) certificates for $K = 1, \dots, 8$, coupled to Theorem 2's threshold $S$-wave lower bound, and proves the exact even-spin asymptotic base $B_{\mathrm{even}}(s) = \sqrt{\chi(2R(s)^2 - 1)}$. |

---

## 2. Exact Half-Angle Roy Equations and Kernel Factorizations

Projecting the crossing-symmetric twice-subtracted fixed-$t$ dispersion relation onto $J = 0$ (using $t \leftrightarrow u$ symmetry to fold $z \in [-1, 1]$ to $z \in [0, 1]$) gives, for all $s \in (4, 12]$,
$$\operatorname{Re} f_0(s) - 2\lambda - \mathrm{P.V.} \int_4^\infty dv \sum_{J\ge 0,\;J\text{ even}} k_{0, J}(v, s)\, \operatorname{Im} f_J(v) = 0,$$
where, with $t = \frac{s-4}{2}(z-1) \in [-\frac{s-4}{2}, 0] \subseteq [-4, 0]$, $x_t = 1 + \frac{2t}{v-4}$, and $x_0 = 1 + \frac{8}{3(v-4)}$,
$$k_{0, J}(v, s) = \frac{2J+1}{\pi} \int_0^1 dz\, \Bigl[ P_J(x_t)\, K_1(v, s, t) + P_J(x_0)\, K_2(v, t) \Bigr],$$
$$K_1(v, s, t) = \frac{1}{v-s} + \frac{1}{v-4+s+t} - \frac{1}{v-4/3} - \frac{1}{v-8/3+t}, \qquad K_2(v, t) = \frac{1}{v-t} + \frac{1}{v-8/3+t} - \frac{2}{v-4/3}.$$
This sign convention matches `arXiv:2106.10257v2` (verified independently in `verify.py` on the crossing-symmetric, $O(1/s)$-decaying, all-spin test amplitude $T_{\mathrm{box}}(s, t) = \sum_{6\text{ perms}} \frac{1}{(M_1 - s)(M_2 - t)}$ with $M_1 = 13, M_2 = 17$ to relative error $2.13 \times 10^{-20}$).

Given any nonnegative polynomial $w_0 \in C^\infty([4, 12])$ with $w_0(4) = w_0(12) = 0$ and $\int_4^{12} w_0(s)\,ds = \frac{1}{2}$, define
$$\bar{w}_J(v) \equiv \mathrm{P.V.} \int_4^{12} w_0(s)\, k_{0, J}(v, s)\, ds = \frac{2J+1}{\pi}\, \Phi_J(v), \qquad \Phi_J(v) \equiv \mathrm{P.V.} \int_4^{12} w_0(s)\,ds \int_0^1 dz\,\bigl[P_J(x_t) K_1 + P_J(x_0) K_2\bigr].$$
Interchanging the $s$- and $(v, J)$-integrals (justified for $v > 12$ by Tonelli/Fubini using $\operatorname{Im} f_J \ge 0$, uniform geometric convergence in the Martin ellipse, and the $O(v^{-3})$ kernel decay together with $\int_{12}^\infty v^{-3} A_s(v, 4/3)\,dv < \infty$; and on $v \in (4, 12]$ by Hilbert-transform skew-symmetry on $w_0 \in C^\infty_c([4,12])$ and uniform geometric convergence of the $J$-sum for $t \in [-4, 4/3]$) yields the exact dual identity
$$\lambda = \int_4^{12} \bigl[ w_0(s)\operatorname{Re} f_0(s) - \bar{w}_0(s)\operatorname{Im} f_0(s) \bigr]\,ds - \int_{12}^\infty \bar{w}_0(s)\operatorname{Im} f_0(s)\,ds - \sum_{J \ge 2,\;J\text{ even}} \int_4^\infty \bar{w}_J(s)\operatorname{Im} f_J(s)\,ds.$$

### Lemma 1 (Exact Algebraic Factorizations)

For all $v > 4$, $s \in [4, 12]$, $t \in [-\frac{s-4}{2}, 0] \subseteq [-4, 0]$, and $u = 4 - s - t$:

1. **Spin-$0$ sum kernel:**
   $$K_1 + K_2 = \frac{1}{(v-4/3)^2}\left[\frac{(s-4/3)^2}{v-s} + \frac{(u-4/3)^2}{v-u} + \frac{(t-4/3)^2}{v-t}\right].$$
   In particular, for every $v > 12$, $K_1 + K_2 > \frac{(s-4/3)^2}{(v-4/3)^2(v-4)} > 0$.
   *Proof:* Combine $\frac{1}{v-x} - \frac{1}{v-4/3} = \frac{x-4/3}{(v-x)(v-4/3)} = \frac{x-4/3}{(v-4/3)^2} + \frac{(x-4/3)^2}{(v-x)(v-4/3)^2}$ for $x \in \{s, u, t\}$; the linear terms sum to $\frac{s+u+t-4}{(v-4/3)^2} = 0$. $\square$

2. **Exact $z$-integrated smooth spin-$0$ kernel:** Setting $s = 4 + 8u$ ($u \in (0, 1]$),
   $$k_{0,0}^{\mathrm{smooth}}(v, 4+8u) \equiv \frac{1}{\pi}\int_0^1 \left(K_1 + K_2 - \frac{1}{v-s}\right) dz = \frac{1}{\pi}\left[\frac{1}{4u}\ln\!\left(1 + \frac{8u}{v}\right) - \frac{3}{v-4/3}\right].$$
   *Proof:* As $z$ runs over $[0, 1]$, $t$ runs over $[-4u, 0]$ and $u_{\mathrm{M}} = 4 - s - t$ runs over $[-4u, -8u]$ (precisely, $v - 4 + s + t = v + 4u + 4uz$ runs over $[v + 4u, v + 8u]$ while $v - t = v + 4u - 4uz$ runs over $[v, v + 4u]$). The two logarithms combine as $\frac{1}{4u}\bigl[\ln\frac{v+8u}{v+4u} + \ln\frac{v+4u}{v}\bigr] = \frac{1}{4u}\ln(1 + \frac{8u}{v})$. $\square$

   Expanding $w_0(4+8u) = \sum_{j=1}^d a_j u^j$ ($a_0 = 0$) and dividing polynomials gives the exact closed form for $\bar{w}_0(v)$ (with $\alpha = v/8$ and $u_v = (v-4)/8$),
   $$\bar{w}_0(v) = \frac{1}{\pi}\left[2\sum_{j=1}^d \frac{a_j}{j}\left(\bigl(1-(-\alpha)^j\bigr)\ln\!\left(1+\frac{1}{\alpha}\right) - \sum_{r=0}^{j-1}\frac{(-\alpha)^{j-1-r}}{r+1}\right) - \frac{3}{2(v-4/3)} + w_0(v)\ln\!\left|\frac{v-4}{12-v}\right| - \sum_{j=1}^d a_j \sum_{r=0}^{j-1}\frac{u_v^{j-1-r}}{r+1}\right],$$
   verified against direct 48-point Gauss–Legendre 2D quadrature in `verify.py` at $v = 11/2$ and $v = 15$ to maximum error $1.98 \times 10^{-41}$.

3. **Factored $K_1$ and $K_2$:**
   $$K_1(v, s, t) = \frac{(2v + t - 4)(s - 4/3)(s + t - 8/3)}{(v - s)(v - 4 + s + t)(v - 4/3)(v - 8/3 + t)}, \qquad K_2(v, t) = \frac{2(t - 4/3)^2}{(v - t)(v - 8/3 + t)(v - 4/3)}.$$
   *Proof:* Direct common-denominator expansion: in $K_1$, $\frac{1}{v-s} + \frac{1}{v-4+s+t} = \frac{2v+t-4}{(v-s)(v-4+s+t)}$ and $\frac{1}{v-4/3} + \frac{1}{v-8/3+t} = \frac{2v+t-4}{(v-4/3)(v-8/3+t)}$; their difference numerator is $(v-4/3)(v-8/3+t) - (v-s)(v-4+s+t) = (s-4/3)(s+t-8/3)$. In $K_2$, $(v-8/3+t)(v-4/3) + (v-t)(v-4/3) - 2(v-t)(v-8/3+t) = 2(t-4/3)^2$. $\square$

   This factorization explains why $\mu_e^2 = 12$ is exact: $2v + t - 4 > 0$ holds for all $v > 4$ iff $t \ge -4$, which for $t = -(s-4)/2$ is equivalent to $s \le 12$. Moreover, for $v > 4$, $s \in [4, 12]$, $t \in [-\frac{s-4}{2}, 0]$, we have $s - 4/3 > 0$, $s + t - 8/3 \ge \frac{s}{2} - \frac{2}{3} > 0$, $v - 4 + s + t \ge v > 0$, $v - t \ge v > 0$, and $v - 4/3 > 0$.

4. **Universal pole-free identity:** For every even $J \ge 2$, $v > 4$, $s > v$, and $t \in [-\frac{s-4}{2}, 0]$,
   $$P_J(x_t) K_1 + P_J(x_0) K_2 = P_J(x_0)(K_1 + K_2) + \frac{P_J(x_0) - P_J(x_t)}{v - 8/3 + t}\cdot \frac{(2v + t - 4)(s - 4/3)(s + t - 8/3)}{(s - v)(v - 4 + s + t)(v - 4/3)},$$
   where the second term is strictly positive everywhere (including the removable limit $v - 8/3 + t \to 0$).
   *Proof:* Rewrite $P_J(x_t) K_1 + P_J(x_0) K_2 = P_J(x_0)(K_1 + K_2) - (P_J(x_0) - P_J(x_t)) K_1$ and substitute part 3 (using $-(v-s) = s-v$). For even $J \ge 2$, $P_J(x) = P_J(|x|)$ satisfies $|P_J(x)| \le 1 < P_J(x_0)$ on $[-1, 1]$ and is strictly increasing in $|x|$ on $[1, \infty)$. Since $x_t \le 1 < x_0$, we have $|x_t| < x_0 \iff -x_t < x_0 \iff -1 - \frac{2t}{v-4} < 1 + \frac{8}{3(v-4)} \iff v - 8/3 + t > 0$. Thus $P_J(x_0) - P_J(x_t)$ and $v - 8/3 + t$ always have the same strict sign, and at $v - 8/3 + t = 0$ ($x_t = -x_0$) the limit is $\frac{2}{v-4} P_J'(x_0) > 0$. $\square$

### Lemma 2 (Elementary Legendre and Bessel Inequalities)

1. **All-positive expansion:** For $J \ge 0$ and $y \in \mathbb{R}$, $P_J(1 + 2y) = \sum_{k=0}^J \binom{J}{k}\binom{J+k}{k} y^k = \sum_{k=0}^J \frac{(J+k)!}{(J-k)!(k!)^2} y^k$. Hence for $x > 1$, $P_J(x)$ is strictly increasing in both $x$ and $J$. For even $J \ge 2$, $d = v - 4 > 0$, and $t \le -d$ ($x_t \le -1$), setting $w = |t| - d \ge 0$ yields the all-positive, cancellation-free, pole-free identities
   $$d^J P_J(x_t) = \sum_{k=0}^J \binom{J}{k}\binom{J+k}{k} d^{J-k} w^k, \qquad \frac{d^J\bigl(P_J(x_0) - P_J(x_t)\bigr)}{v - 8/3 + t} = \sum_{k=1}^J \binom{J}{k}\binom{J+k}{k} d^{J-k} \sum_{r=0}^{k-1} \left(\frac{4}{3}\right)^r w^{k-1-r},$$
   since $\frac{4}{3} - w = \frac{4}{3} + t + d = v - \frac{8}{3} + t$.
2. **Derivative bounds:** For even $J \ge 2$ and $x \in [-1, 1]$, $P_J'(x) = \sum_{m=0}^{J/2-1}(4m+3)P_{2m+1}(x)$ and $|P_n(x)| \le 1$, so $|P_J'(x)| \le \frac{J(J+1)}{2}$. For all $w \in \mathbb{R}$, $J_0(w) = \frac{1}{\pi}\int_0^\pi \cos(w\cos\theta)\,d\theta$ yields $|J_0'(w)| \le \frac{1}{\pi}\int_0^\pi |\cos\theta|\,d\theta = \frac{2}{\pi}$.
3. **Bessel comparison:** Put $M = J(J+1)$ and $\tilde{\lambda} = \sqrt{M/(v-4)}$, so $M y_t = \tilde{\lambda}^2 |t|$ for $y_t = |t|/(v-4)$ and $M y_0 = \frac{4}{3}\tilde{\lambda}^2$ for $y_0 = \frac{4}{3(v-4)}$. Writing $\frac{(J+k)!}{(J-k)!} = c_k M^k$ with $c_k = \prod_{j=0}^{k-1}(1 - \frac{j(j+1)}{M})$ ($k \le J$) and $c_k = 0$ ($k > J$), the inequality $1 - \prod(1 - a_j) \le \sum a_j$ ($a_j \in [0,1]$) gives
   $$0 \le 1 - c_k \le \min\!\left(1,\, \frac{1}{M}\sum_{j=0}^{k-1} j(j+1)\right) = \min\!\left(1,\, \frac{k(k-1)(k+1)}{3M}\right).$$
   Thus $|P_J(1-2y_t) - J_0(2\tilde{\lambda}\sqrt{|t|})| \le \sum_{k=1}^\infty \min(1, \frac{k(k-1)(k+1)}{3M}) \frac{(\tilde{\lambda}^2 |t|)^k}{(k!)^2}$, and analogously for $|P_J(1+2y_0) - I_0(2\tilde{\lambda}\sqrt{4/3})|$. For $k > 10$ with $x/(k+1)^2 < \frac{1}{4}$, the consecutive coefficient ratio obeys $\frac{c_{k+1}}{c_k} \le \frac{k+2}{k-1} \le \frac{13}{10}$, so the term ratio is $< \frac{13}{40} < \frac{1}{2}$ and the tail is strictly bounded by the last included term.
4. **Generalized Laplace ratio bounds:** From $P_J(\cosh\theta) = \frac{1}{\pi}\int_0^\pi (\cosh\theta + \sinh\theta\cos\phi)^J\,d\phi$ ($\theta > 0$):
   - Restricting to $\phi \in [0, \pi/3]$ gives $P_J(x_0) \ge \frac{1}{3} q_0^J$ where $q_0 = x_0 + \frac{1}{2}\sqrt{x_0^2 - 1}$. For $x_0 = 1 + \frac{8}{3d}$, $\sqrt{x_0^2-1} > \frac{8}{3d}$ gives $q_0 > 1 + \frac{4}{d}$.
   - For $0 \le \alpha < \theta$, $P_J(\cosh\alpha) \le e^{J\alpha}$. For any $\beta \in (0, 1)$, let $\gamma_0 \ge e^{\alpha - \theta} \in (0, 1)$ and set $\phi_0 = \arccos(2\gamma_0^{1-\beta} - 1) \in (0, \pi)$. On $\phi \in [0, \phi_0]$,
     $$\cos\phi \ge 2\gamma_0^{1-\beta} - 1 \ge 2 e^{-(1-\beta)(\theta-\alpha)} - 1 > 1 - \frac{2\bigl(1 - e^{-(1-\beta)(\theta-\alpha)}\bigr)}{1 - e^{-2\theta}} = \frac{e^{\beta\theta + (1-\beta)\alpha} - \cosh\theta}{\sinh\theta},$$
     so $\cosh\theta + \sinh\theta\cos\phi \ge e^{\beta\theta+(1-\beta)\alpha}$ and hence $P_J(\cosh\theta) \ge \frac{\phi_0}{\pi} e^{J(\beta\theta+(1-\beta)\alpha)}$, giving
     $$\frac{P_J(\cosh\alpha)}{P_J(\cosh\theta)} \le \frac{\pi}{\phi_0} (\gamma_0^\beta)^J.$$
   - For any $r \in (0, 1)$ and $y > 0$, $g(y) \equiv \frac{1 + ry + \sqrt{(1+ry)^2-1}}{1 + y + \sqrt{(1+y)^2-1}}$ is strictly decreasing in $y$ with $\lim_{y\to\infty} g(y) = r$, because
     $$\frac{d}{dy}\ln g(y) = \frac{r}{\sqrt{2ry + r^2 y^2}} - \frac{1}{\sqrt{2y + y^2}} = \frac{1}{\sqrt{y}}\left(\frac{1}{\sqrt{2/r + y}} - \frac{1}{\sqrt{2 + y}}\right) < 0.$$
5. **Uniform threshold quotient bound:** Since $w_0(4+8u) = u\, q(u)$ with $c_u = \sup_{u\in[0,1]} |q(u)|$, for every $v \in (4, 12]$ and every $s \in (2v - 4, 12]$ we have $\delta \equiv s - 4 > 2(v - 4)$, hence $s - v = \delta - (v-4) > \delta/2$, and therefore
   $$\frac{w_0(s)}{s - v} < \frac{c_u \delta / 8}{\delta / 2} = \frac{c_u}{4},$$
   with no singularity as $v \to 4^+$.
6. **Monotonicity of $K_{12} \equiv K_1 + K_2$ on $E_-$:** Whenever $s > v > 4$ and $t \in [-\frac{s-4}{2}, 0]$, we have $v - 4 + s + t - (s - v) = 2v + t - 4 > 0$ and $v - 4 + s + t - (v - t) = s + 2t - 4 \ge 0$, so
   $$\partial_s K_{12} = \frac{1}{(s-v)^2} - \frac{1}{(v-4+s+t)^2} > 0, \qquad \partial_t K_{12} = \frac{1}{(v-t)^2} - \frac{1}{(v-4+s+t)^2} \ge 0.$$
   Along the lower boundary $t = -(s-4)/2$, $\frac{d}{ds} K_{12} = \frac{1}{(s-v)^2} - \frac{1}{(v+(s-4)/2)^2} \ge 0$ because $(v + (s-4)/2) - (s-v) = 2(v-4) + \frac{12-s}{2} \ge 0$. Hence on any rectangle $[s_l, s_h] \times [t_l, t_h]$ with $s_l > v$, $K_{12}(v, s, t) \ge K_{12}(v, s_l, \max(t_l, -(s_l-4)/2))$.

---

## 3. Theorems 1 and 2: Certified All-Spin Dual Bound, Stability Penalty, and Threshold $S$-Wave Lower Bound

### Theorem 1 (All-$v$, All-Even-$J$ Dual Upper Bound and Inelasticity Stability)

Let $w_0^{(1)}(4 + 8u) = \mathcal{N}_1 \sum_{k=0}^{10} c_k^{(1)} \binom{10}{k} u^{k+1}(1-u)^{11-k}$ with integer Bernstein vector (from `certificate.json`)
$$c^{(1)} = (4300,\, 0,\, 0,\, 963,\, 0,\, 0,\, 253,\, 299,\, 0,\, 0,\, 973)$$
and exact rational normalization $\mathcal{N}_1$ chosen so that $\int_4^{12} w_0^{(1)}(s)\,ds = \frac{1}{2}$. Then $w_0^{(1)} \ge 0$ on $[4, 12]$, $w_0^{(1)}(4) = w_0^{(1)}(12) = 0$, and:

1. **All-energy, all-even-spin positivity:** $\bar{w}_0^{(1)}(v) > 0$ for all $v \in (12, \infty)$, and $\bar{w}_J^{(1)}(v) > 0$ for all $v \in (4, \infty)$ and **every** even integer $J \ge 2$.
2. **Certified upper bound and stability inequality:** Under the hypotheses of Section 1, every unitary crossing-symmetric amplitude satisfies
   $$\lambda + \int_4^{12} \frac{\sqrt{(w_0^{(1)})^2 + (\bar{w}_0^{(1)})^2}}{\rho_2(s)}\bigl(1 - |S_0(s)|\cos\Delta_0(s)\bigr)\,ds + \int_{12}^\infty \bar{w}_0^{(1)}(s)\operatorname{Im} f_0(s)\,ds + \sum_{J\ge 2,\;J\text{ even}} \int_4^\infty \bar{w}_J^{(1)}(s)\operatorname{Im} f_J(s)\,ds \le 2.747521,$$
   where $\Delta_0(s) = \delta_0(s) - \arg(\bar{w}_0^{(1)}(s) + i w_0^{(1)}(s))$. In particular, $\lambda \le 2.747521 < 2.75$, and using $\operatorname{Im} f_J \ge P_{\mathrm{inel}, J}/(2\rho_2)$ for $s > 16$,
   $$\sum_{J\ge 0,\;J\text{ even}} \int_{16}^\infty \frac{\bar{w}_J^{(1)}(s)}{2\rho_2(s)}\, P_{\mathrm{inel}, J}(s)\,ds \le 2.747521 - \lambda.$$
3. **Explicit linear-in-$(2J+1)$ asymptotic penalty:** Let $J_*(v) \equiv \sqrt{0.16(v-4) + \frac{1}{4}} - \frac{1}{2}$, so that $J \le J_*(v) \iff \tilde{\lambda} = \sqrt{J(J+1)/(v-4)} \le 0.4$. For all $v \ge 4000$ and all even $J$ with $2 \le J \le J_*(v)$,
   $$\bar{w}_J^{(1)}(v) \ge \frac{4.056424\,(2J+1)}{(v - 4/3)^3},$$
   which yields the quantitative total-inelastic-cross-section penalty
   $$\frac{4.056424}{16\pi} \int_{4000}^\infty \frac{\sqrt{s(s-4)}}{(s - 4/3)^3}\, \sigma_{\mathrm{inel}}^{\le J_*(s)}(s)\,ds \le 2.747521 - \lambda,$$
   where $\sigma_{\mathrm{inel}}^{\le J_*(s)}(s) = \frac{8\pi}{s-4}\sum_{J\text{ even},\, 2\le J\le J_*(s)} (2J+1) P_{\mathrm{inel}, J}(s)$.

### Theorem 2 (Certified Threshold $S$-Wave Absorptive Lower Bound on $[4, 11/2]$)

Let $w_0^{(2)}(4 + 8u) = \mathcal{N}_2 \sum_{k=0}^{5} c_k^{(2)} \binom{5}{k} u^{k+1}(1-u)^{6-k}$ with integer Bernstein vector
$$c^{(2)} = (231,\, 1000,\, 0,\, 0,\, 0,\, 322)$$
normalized exactly to $\int_4^{12} w_0^{(2)}(s)\,ds = \frac{1}{2}$, and let $\gamma = \frac{1}{5}$. Then $w_0^{(2)} \ge 0$ on $[4, 12]$, $w_0^{(2)}(4) = w_0^{(2)}(12) = 0$, $\bar{w}_0^{(2)}(v) > 0$ on $(12, \infty)$, $\bar{w}_J^{(2)}(v) > 0$ on $(4, \infty)$ for all even $J \ge 2$ (with $\bar{w}_J^{(2)}(v) \ge \frac{4.222711(2J+1)}{(v-4/3)^3}$ for $v \ge 4000$ and even $2 \le J \le J_*(v) = \sqrt{0.16(v-4) + \frac{1}{4}} - \frac{1}{2}$), and under the hypotheses of Section 1:
$$\lambda - \frac{1}{5}\int_4^{11/2} \operatorname{Im} f_0(s)\,ds \le 0.969885.$$
Equivalently,
$$\int_4^{11/2} \operatorname{Im} f_0(s)\,ds \ge 5\,(\lambda - 0.969885)_+.$$
At the numerical elastic benchmark $\lambda = 2.66$, this forces $\int_4^{11/2} \operatorname{Im} f_0(s)\,ds \ge 8.450578$ (over $81\%$ of the exact unitarity ceiling $\int_4^{11/2} \frac{2}{\rho_2(s)}\,ds \approx 10.3798$).

### Proof of Theorems 1 and 2 (Exhaustive Case Decomposition Verified in `verify.py`)

Let $w_0 \in \{w_0^{(1)}, w_0^{(2)}\}$ and define the exact rational moments
$$C_0^J = \int_4^{12} w_0(s)(s-4/3)^2\,ds, \quad C_1 = \int_4^{12}\!\!ds\,w_0(s)\int_0^1\!\!dz\,2(s-4/3)(s+t-8/3), \quad C_2 = \int_4^{12}\!\!ds\,w_0(s)\int_0^1\!\!dz\,2(t-4/3)^2.$$
For $w_0^{(1)}$: $C_0^J = \frac{293270912}{16890615}$, $C_1 = \frac{377834528}{16890615}$, $C_2 = \frac{11368336}{2412945}$ ($C_1/C_2 \le 4.747957$).
For $w_0^{(2)}$: $C_0^J = \frac{5426624}{299655}$, $C_1 = \frac{6989936}{299655}$, $C_2 = \frac{162816}{33295}$ ($C_1/C_2 \le 4.770168$).

- **Case 0 ($J = 0, v > 12$):** By Lemma 1(1), $\bar{w}_0(v) \ge \frac{C_0^J}{\pi(v-4/3)^2(v-4)} > 0$.
- **Case 1 ($v \ge V_0 = 4000$, all even $J \ge 2$):** Define $c_1(s, t) = 2(s-4/3)(s+t-8/3)$ and $c_2(t) = 2(t-4/3)^2$. By Lemma 1(3), for $v \ge V_0$, $s \in [4, 12]$, $t \in [-\frac{s-4}{2}, 0]$,
  $$\frac{(v-4/3)^3 K_1}{c_1(s, t)} = \frac{(v-4/3)^2(v + t/2 - 2)}{(v-s)(v-4+s+t)(v-8/3+t)} \in [k_{1,\mathrm{lo}},\, k_{1,\mathrm{hi}}], \qquad \frac{(v-4/3)^3 K_2}{c_2(t)} = \frac{(v-4/3)^2}{(v-t)(v-8/3+t)} \in [k_{2,\mathrm{lo}},\, k_{2,\mathrm{hi}}],$$
  with explicit rational endpoints $k_{1,\mathrm{lo}} = \frac{(1-4/(3V_0))^2(1-4/V_0)}{(1-4/V_0)(1+8/V_0)(1-8/(3V_0))}$, $k_{1,\mathrm{hi}} = \frac{1-2/V_0}{(1-12/V_0)(1-20/(3V_0))}$, $k_{2,\mathrm{lo}} = \frac{(1-4/(3V_0))^2}{(1+4/V_0)(1-8/(3V_0))}$, $k_{2,\mathrm{hi}} = \frac{1}{1-20/(3V_0)}$. Split by $\tilde{\lambda} = \sqrt{J(J+1)/(v-4)}$:
  - *Subcase 1a ($\tilde{\lambda} \le 0.4$):* Since $M y_t = \tilde{\lambda}^2 |t| \le 0.16 \cdot 4 = 0.64 < 1$, the alternating series $P_J(1-2y_t)$ has strictly decreasing term magnitudes, so $P_J(x_t) \ge 1 - 0.64 = 0.36$; also $P_J(x_0) \ge 1$. Hence $(v-4/3)^3 \Phi_J(v) \ge 0.36 k_{1,\mathrm{lo}} C_1 + k_{2,\mathrm{lo}} C_2$ ($\ge 12.743633$ for $w_0^{(1)}$, $\ge 13.266038$ for $w_0^{(2)}$). Dividing by $\pi$ yields the explicit linear-in-$(2J+1)$ constants $c_{\mathrm{lin}}^{(1)} \ge 4.056424$ and $c_{\mathrm{lin}}^{(2)} \ge 4.222711$.
  - *Subcase 1b ($\tilde{\lambda} \ge 1.6$):* Here $M = J(J+1) \ge 2.56 \cdot 3996 > 10229$, so $J \ge 100$. For $0 \le k \le 8$, $j(j+1) \le 56 < \frac{1}{4} M$, so $\frac{(J+k)!}{(J-k)!} \ge (\frac{3}{4} M)^k$ and $\frac{3}{4} M y_0 = \tilde{\lambda}^2 \ge 2.56$. Truncating the all-positive series for $P_J(x_0)$ at $k = 8$ gives $(v-4/3)^3 \Phi_J(v) \ge (\sum_{k=0}^8 \frac{2.56^k}{(k!)^2}) k_{2,\mathrm{lo}} C_2 - k_{1,\mathrm{hi}} C_1$ ($\ge 4.587287$ for $w_0^{(1)}$, $\ge 4.652220$ for $w_0^{(2)}$).
  - *Subcase 1c ($0.4 \le \tilde{\lambda} \le 1.6$):* Partition $[0.4, 1.6]$ into 48 subintervals and $[4,12]\times[0,1]$ into $24\times 24$ cells. Using Lemma 2(2)–(3) with $M_{\mathrm{lo}} = \tilde{\lambda}_{\mathrm{lo}}^2(V_0 - 4)$, `verify.py` certifies $(v-4/3)^3 \Phi_J(v) \ge 4.369254$ ($w_0^{(1)}$) and $\ge 9.430375$ ($w_0^{(2)}$).
- **Case 2 ($v \in [12, 4000]$, all even $J \ge 2$):** On each slice $[v_l, v_h]$ (covering $[12.5, 4000]$ with step $\le v/16$ for $v \ge 200$; $[12, 12.5]$ is covered separately using $0 \le w_0(s)/(v-s) \le w_0(s)/(12-s) = q(u)/8$ and exact monotone $K_1$ for $s_h < v_l$), both $K_1, K_2 > 0$. For $\tilde{\lambda} \le 0.4$, $P_J(x_t) \ge 0.36 > 0$ gives immediate pointwise positivity. For $J \ge J_{\mathrm{hi}}$, where $P_{J_{\mathrm{hi}}}(x_0(v_h)) > I_{1,\mathrm{hi}} / I_{2,\mathrm{lo}}$ (verified via the cancellation-free series Lemma 2(1)), monotonicity of $P_J(x_0)$ in $J$ proves $\Phi_J(v) > 0$ for all even $J \ge J_{\mathrm{hi}}$. For the finitely many remaining even $J$ with $J(J+1) > 0.16(v_l - 4)$ and $J < J_{\mathrm{hi}}$, `verify.py` certifies positivity via Lemma 2(3) Bessel bounds ($v \ge 200, J \ge 16$) or adaptive `arb` interval integration ($2485$ boxes, max $J_{\mathrm{hi}} = 150$ for $w_0^{(1)}$; $1702$ boxes, max $J_{\mathrm{hi}} = 130$ for $w_0^{(2)}$).
- **Case 3 ($v \in (4, 12]$, all even $J \ge 2$):** Split at $v = 5.2$:
  - *Case 3-low ($v \in (4, 5.2]$):* On each slice $[v_l, v_h]$ of width $0.1$ ($v < 5.2$, with $t_{\mathrm{big}} \in \{-2.4, -2.6, -2.8, -3.0\}$ strictly below $8/3 - v_h$), the region $\{t \le t_{\mathrm{big}}\}$ satisfies $v - 8/3 + t < 0$ and $s \ge 4 - 2t > 2v - 4/3 > v$, so $K_1 > 0$ and $P_J(x_t) > 0$ strictly, giving a strictly positive lower bound $L_{\mathrm{big}} P_J(X_{\mathrm{big}})$ with $w_{\mathrm{big}} = |t_{\mathrm{big}}| - (v_h - 4)$. On the transition strip around $v - 8/3 + t = 0$, Lemma 1(4) reduces the integrand to $P_J(x_0)(K_1 + K_2)$ plus a strictly positive term. On $E_+ = \{v - 8/3 + t \ge \varepsilon\}$ ($\varepsilon = 1/4$), $|t| - d \le \frac{4}{3} - \varepsilon = \frac{13}{12} < w_{\mathrm{big}}$ for $x_t < -1$, and Lemma 2(5) bounds $w_0(s)/(s-v) \le c_u/4$ uniformly as $v \to 4^+$. For $v \in (4, 8)$, the principal-value logarithm vanishes identically because $v_{\mathrm{hi,cut}} = 2v - 4$ gives $\ln\frac{v-4}{v_{\mathrm{hi,cut}}-v} = \ln 1 = 0$, and on $s \in [4, 2v-4]$ the $z$-averaged $\psi_J(s, v) = \int_0^1 P_J(x_t)\,dz$ satisfies $|\psi_J| \le 1$ and $|\partial_s \psi_J| \le \frac{J(J+1)}{4(v-4)}$, yielding $|\mathrm{P.V.}\int_4^{2v-4} w_0 \psi_J \frac{ds}{v-s}| \le (2v-8)\|w_0'\|_\infty + \frac{1}{2}\|w_0\|_\infty J(J+1)$ (plus $2c_u$ for the tail $s \in [2v-4, 12]$). By Lemma 2(4) with $\beta = 0.80$, this yields an explicit $J_3$ above which $\Phi_J(v) > 0$ for all even $J \ge J_3$. All finite even $J < J_3$ are certified via `phi_J_tbig_lower_arb` (large $J$, no PV cancellation) or `phi_J_direct_arb` (small $J$, using Lemma 2(1) scaled pole-free formulas and exact `Fraction` polynomial MVT).
  - *Case 3-mid ($v \in [5.2, 12]$):* Partition $(s, z)$ into $E_- = \{v - 8/3 + t < \varepsilon\}$ and $E_+ = \{v - 8/3 + t \ge \varepsilon\}$ ($\varepsilon = 1/4$). On $E_-$, $s \ge 4 - 2t > 2v - 11/6 > v + 13/6 > v$ strictly, so Lemma 1(4) bounds the integrand below by $P_J(x_0) K_{12}$, and Lemma 2(6) yields a cancellation-free cell lower bound on $K_{12}$ (with midpoint MVT in $v$). On $E_+$, $K_2 > 0$ contributes $P_J(x_0) K_2$, giving a strictly certified $L_\varepsilon(v) > 0$ on every slice. On $[8, 12]$, $x_t \ge -1$ everywhere so $M_{\mathrm{neg}} = 0$, while $|w_0(v)\ln\frac{v-4}{12-v}|$ is bounded using $w_0(12) = 0$. Lemma 2(4) ($\beta = 0.80$) determines $J_3$ covering all even $J \ge J_3$ (max $J_3 = 36$ for both $w_0^{(1)}$ and $w_0^{(2)}$). Each finite even $J < J_3$ is certified by an exact cell-wise $P_J(|x_t^{\mathrm{hi}}|)/P_J(x_0(v_h))$ ratio check or adaptive `phi_J_direct_arb` ($770$ boxes for $w_0^{(1)}$; $651$ boxes for $w_0^{(2)}$).
- **Dual bound evaluation:** Setting $\tilde{w}_0 = \bar{w}_0 + \gamma \mathbf{1}_{[a,b]}$ ($\gamma = 0$ for Theorem 1; $\gamma = \frac{1}{5}, [a,b] = [4, 11/2]$ for Theorem 2) and writing $s = 4 + 8r^2$ ($r \in [0, 1]$) gives $\frac{ds}{\rho_2(s)} = 8\sqrt{2(1+2r^2)}\,dr$. By Cauchy–Schwarz and $|S_0| \le 1$,
  $$w_0 \operatorname{Re} f_0 - \tilde{w}_0 \operatorname{Im} f_0 = \frac{|S_0|(w_0\sin\delta_0 + \tilde{w}_0\cos\delta_0) - \tilde{w}_0}{\rho_2} \le \frac{\sqrt{w_0^2 + \tilde{w}_0^2} - \tilde{w}_0}{\rho_2},$$
  with exact deficit $\frac{\sqrt{w_0^2+\tilde{w}_0^2}}{\rho_2}(1 - |S_0|\cos\Delta_0) \ge 0$. In `certify_D0`, `s_1(v) = \int_0^1 \frac{w_0(4+8u)}{u}\ln(1+\frac{8u}{v})\,du` is enclosed by exact decreasing monotonicity in $v$, `w_0` and `pv_poly` by exact Bernstein-hull global derivative bounds (Mean Value Form), and the endpoints $r \in [0, 1/20000]$ and $r \in [1 - 10^{-6}, 1]$ by exact $c_u, c_{1-u}$ bounds on $|t\ln\frac{t}{1-t}| \le t\ln(1/t) - t\ln(1-t)$ (strictly increasing on $(0, 1/10)$). Exact splitting handles the jump at $s = 11/2$. Rounding up via `ROUND_CEILING` gives $D_1 \le 2.747521$ ($n_{\mathrm{sub}} = 32000$) and $D_2 \le 0.969885$ ($n_{\mathrm{sub}} = 16000$). $\square$

---

## 4. Theorem 3: Unconditional Non-Asymptotic Even-Spin Aks-Screening Certificates

### Exact Froissart–Gribov and Mandelstam Elastic-Unitarity Identities

For even $J = 2k \ge 2$ and $s > 4$ (with $s + i0$ understood for $s > 16$), the twice-subtracted Froissart–Gribov representation is
$$f_{2k}(s) = \frac{1}{4\pi^2(s-4)} \int_4^\infty dt'\, Q_{2k}\!\left(1 + \frac{2t'}{s-4}\right) A_t(s + i0, t'),$$
verified in `verify.py` on a $t$/$u$-symmetric pole to relative error $6.12 \times 10^{-36}$. For $x > 1$,
$$Q_J(x) = \frac{2^J (J!)^2}{(2J+1)!\, x^{J+1}}\, {}_2F_1\!\left(\frac{J+1}{2}, \frac{J+2}{2}; J + \frac{3}{2}; \frac{1}{x^2}\right) > 0,$$
with all-positive terms and $Q_{2k}(x) = O(x^{-(2k+1)}) = O(t^{-(2k+1)})$.

By the Mandelstam elastic-unitarity identity (verified in `verify.py` to relative error $1.56 \times 10^{-17}$):
1. In the $s$-channel ($s > 4$), whenever $\int_4^\infty t_1^{-3}|A_t(s+i0, t_1)|\,dt_1 < \infty$, Tonelli's theorem gives
   $$\int_{s_{\mathrm{el}}(s)}^\infty dt\, Q_{2k}(z_s(t)) \iint_{D(s, t)} \frac{|A_t(s+i0, t_1)|\,|A_t(s+i0, t_2)|}{\sqrt{K_t(s; t, t_1, t_2)}}\,dt_1\,dt_2 = \left(\int_4^\infty dt_1\, Q_{2k}(z_s(t_1))\,|A_t(s+i0, t_1)|\right)^2 < \infty,$$
   where $s_{\mathrm{el}}(s) = \frac{16s}{s-4}$, $z_s(t) = 1 + \frac{2t}{s-4}$, and
   $$K_t(s; t, t_1, t_2) = t^2 + t_1^2 + t_2^2 - 2(tt_1 + tt_2 + t_1 t_2) - \frac{4 t t_1 t_2}{s-4},$$
   $D(s, t) = \{t_1 \ge 4,\, t_2 \ge 4,\, t_2 \le t_2^-(s; t, t_1)\}$ with $t_2^-$ the smaller root of $K_t = 0$. Therefore Fubini yields the exact representation
   $$\frac{1}{2}\rho_2(s)\, |f_{2k}(s)|^2 = \frac{1}{4\pi^2(s-4)} \int_{s_{\mathrm{el}}(s)}^\infty dt\, Q_{2k}(z_s(t))\, \rho_{\mathrm{el}}^{(s)}(s, t), \qquad \rho_{\mathrm{el}}^{(s)}(s, t) \equiv \frac{\rho_2(s)}{8\pi^2(s-4)} \iint_{D(s, t)} \frac{dt_1\,dt_2}{\sqrt{K_t}}\, A_t(s+i0, t_1)^* A_t(s+i0, t_2).$$
2. Taking the imaginary part of Froissart–Gribov at $s = 64$ and subtracting $\frac{1}{2}\rho_2(64)|f_{2k}(64)|^2$ (note $s_{\mathrm{el}}(64) = \frac{256}{15} > 16$) gives, with exact cancellation of the $s$-channel elastic piece,
   $$4\pi^2(60)\, \frac{P_{\mathrm{inel}, 2k}(64)}{2\rho_2(64)} = \int_{16/3}^{16} Q_{2k}\!\left(1 + \frac{2t}{60}\right) \rho_{\mathrm{el}}^{(t)}(t, 64)\,dt + \int_{16}^\infty Q_{2k}\!\left(1 + \frac{2t}{60}\right) d\rho_{\mathrm{rem}}(64, t),$$
   where $d\rho_{\mathrm{rem}}(64, t) \equiv \bigl(d\rho(64, t) - \rho_{\mathrm{el}}^{(s)}(64, t)\,dt\bigr)\big|_{[16, \infty)}$ collects all $t \ge t_{\mathrm{MP}} = 16$ double-spectral contributions after subtracting $\rho_{\mathrm{el}}^{(s)}$ (and $\rho(64, t) = 0$ on $[4, t_{\mathrm{el}}(64)) = [4, 16/3)$).
3. In the $t$-channel elastic strip $t \in [16/3, 16)$, elastic unitarity gives
   $$\rho_{\mathrm{el}}^{(t)}(t, 64) = \frac{\rho_2(t)}{8\pi^2(t-4)} \iint_{D(t, 64)} \frac{ds_1\,ds_2}{\sqrt{K_s(t; 64, s_1, s_2)}}\, A_s(s_1, t)^* A_s(s_2, t).$$
   For $t \in (4, 16)$, the Karplus curve where $s_m(t, s) = s_{\mathrm{el}}(t) = \frac{16t}{t-4}$ is obtained from $z_{\mathrm{el}} = 1 + \frac{32t}{(t-4)^2} = 2z_0^2 - 1 = \cosh(2\theta_0)$ ($z_0 = 1 + \frac{8}{t-4} = \cosh\theta_0$), giving $z_+ = \cosh(3\theta_0) = 4z_0^3 - 3z_0$ and hence
   $$s_{\max}(t) = \frac{t-4}{2}(z_0 - 1)(2z_0 + 1)^2 = \frac{4(3t+4)^2}{(t-4)^2}.$$
   This is strictly decreasing on $(4, \infty)$ with $s_{\max}(16) = \frac{676}{9} \approx 75.111 > 64$. Thus for every $t \in [16/3, 16)$ and every $(s_1, s_2) \in D(t, 64)$, we have $4 \le s_1, s_2 \le s_m(t, 64) \le s_m(16, 64) \le 17.676823 < \frac{64}{3} = s_{\mathrm{el}}(16) \le s_{\mathrm{el}}(t)$. For $s_i \le 16$, $s_{\mathrm{el}}(s_i) = \frac{16 s_i}{s_i - 4} \ge \frac{64}{3} > 16 > t$; for $16 < s_i < s_{\mathrm{el}}(t)$, the Karplus boundary $(s - 16)(t - 4) = 64$ implies $t < \frac{4 s_i}{s_i - 16} = t_{\mathrm{el}}(s_i)$, while $s_i < 17.68 < 20$ implies $s_{\mathrm{el}}(s_i) > 20 > 16 > t$. Together with $t < 16 = t_{\mathrm{MP}}$, every component of $\rho(s_i, t)$ vanishes below $t$, so $t$ lies strictly inside the $s$-channel convergence ellipse of $A_s(s_i, t)$, and
   $$A_s(s_i, t) = 16\pi \sum_{J \ge 0,\;J\text{ even}} (2J+1)\operatorname{Im} f_J(s_i)\, P_J\!\left(1 + \frac{2t}{s_i - 4}\right) \ge 16\pi \operatorname{Im} f_0(s_i) \ge 0,$$
   proving $\rho_{\mathrm{el}}^{(t)}(t, 64) \ge 0$ on ALL of $[16/3, 16)$.
4. Furthermore, on $t \in [\frac{289}{42}, 16)$ (note $\frac{289}{42} = 4 + \frac{4(11/2)^2}{64 - 22} \approx 6.880952$), we have $[4, 11/2]^2 \subseteq D(t, 64)$: indeed, $K_s(\frac{289}{42}; 64, \frac{11}{2}, \frac{11}{2}) = 0$ (with $\frac{11}{2}$ strictly below the midpoint of the roots), $K_s(t; 64, s_1, s_2)$ is strictly increasing in $t$, and for $s_1 < 64$ the lower root $s_2^-(t; 64, s_1)$ is strictly decreasing in $s_1$ (since $\frac{d}{dz_1}(z z_1 - \sqrt{(z^2-1)(z_1^2-1)}) < 0 \iff z_1 < z$). On $[4, 11/2]^2$, $\partial_{s_i} K_s = 2(s_i - 64 - s_j - \frac{128 s_j}{t-4}) < 0$, so $K_s$ attains its maximum at $(4, 4)$:
   $$K_s(t; 64, s_1, s_2) \le K_s(t; 64, 4, 4) = 3072 - \frac{4096}{t - 4}.$$
   Restricting the integral to $[4, 11/2]^2$ yields, with **zero Cauchy–Schwarz loss**,
   $$\rho_{\mathrm{el}}^{(t)}(t, 64) \ge w_{\mathrm{el}}(t) \left(\int_4^{11/2} \operatorname{Im} f_0(s)\,ds\right)^2, \qquad w_{\mathrm{el}}(t) \equiv \frac{32\rho_2(t)}{t - 4} \left(3072 - \frac{4096}{t - 4}\right)^{-1/2} \qquad \left(t \in \left[\tfrac{289}{42}, 16\right)\right).$$

### Theorem 3 (Certified Non-Asymptotic Even-Spin Aks-Screening Inequalities)

For each $K \in \{1, \dots, 8\}$ ($J_{\max} = 2K \in \{2, \dots, 16\}$), let $H_K(t) = \sum_{k=1}^K \alpha_k^{(K)} Q_{2k}(1 + \frac{2t}{60})$ with the rational coefficients $\alpha_k^{(K)}$ stored in `certificate.json`. Define
$$N_K^{(\infty)} \equiv \sup_{t \ge 16} t^3 |H_K(t)|, \qquad N_K^{(2)} \equiv \left(\int_{16}^\infty t^2 |H_K(t)|^2\,dt\right)^{1/2}, \qquad \mu_K^{(\mathrm{raw})} \equiv \int_{289/42}^{16} w_{\mathrm{el}}(t)\, H_K(t)\,dt,$$
and the normalized constants $\mu_K^{(M_{-3})} = \mu_K^{(\mathrm{raw})} / N_K^{(\infty)}$, $\mu_K^{(L^2_{-2})} = \mu_K^{(\mathrm{raw})} / N_K^{(2)}$, $\kappa_K^{(M_{-3})} = \frac{240\pi^2}{2\rho_2(64) N_K^{(\infty)}}\sum_{\alpha_k^{(K)} > 0} \alpha_k^{(K)}$, $\kappa_K^{(L^2_{-2})} = \frac{240\pi^2}{2\rho_2(64) N_K^{(2)}}\sum_{\alpha_k^{(K)} > 0} \alpha_k^{(K)}$. Then for each $K = 1, \dots, 8$, $H_K(t) > 0$ holds on **all** of $[16/3, 16]$, and under the hypotheses of Section 1 (together with Theorem 2):
$$\|\rho_{\mathrm{rem}}(64, \cdot)\|_{M_{-3}} + \kappa_K^{(M_{-3})} \max_{1\le k\le K} P_{\mathrm{inel}, 2k}(64) \ge \mu_K^{(M_{-3})} \Bigl[5\,(\lambda - 0.969885)_+\Bigr]^2,$$
$$\|\rho_{\mathrm{rem}}(64, \cdot)\|_{L^2_{-2}} + \kappa_K^{(L^2_{-2})} \max_{1\le k\le K} P_{\mathrm{inel}, 2k}(64) \ge \mu_K^{(L^2_{-2})} \Bigl[5\,(\lambda - 0.969885)_+\Bigr]^2,$$
where $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{M_{-3}} = \int_{16}^\infty t^{-3} |d\rho_{\mathrm{rem}}(64, t)|$ and $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{L^2_{-2}} = \bigl(\int_{16}^\infty t^{-2}|\rho_{\mathrm{rem}}(64, t)|^2\,dt\bigr)^{1/2} = \frac{1}{4}\|g\|_{L^2([0,1], dy)}$ for $g(y) = \rho_{\mathrm{rem}}(64, 16/y)$. Consequently, whenever $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{M_{-3}} \le M$ and $\max_{1\le k\le K} P_{\mathrm{inel}, 2k}(64) \le \varepsilon$,
$$\lambda \le 0.969885 + \frac{1}{5}\sqrt{\frac{M + \kappa_K^{(M_{-3})}\varepsilon}{\mu_K^{(M_{-3})}}}.$$

*Proof of the Taylor-Model Norm Enclosure.* Set $y = 16/t \in [0, 1]$, so $\frac{1}{x} = \frac{15y}{8+15y} \in [0, \frac{15}{23}]$ and
$$t^3 Q_{2k}\!\left(1 + \frac{2t}{60}\right) = \frac{2^{2k}((2k)!)^2}{(4k+1)!}\, 16^3\, 15^{2k+1}\, \frac{y^{2k-2}}{(8+15y)^{2k+1}}\, {}_2F_1\!\left(k+\tfrac{1}{2}, k+1; 2k+\tfrac{3}{2}; \left(\tfrac{15y}{8+15y}\right)^2\right),$$
which is holomorphic at $y = 0$ for all $k \ge 1$ ($2k - 2 \ge 0$). For every $y \in [0, 1]$ and $|\zeta - y| \le \rho = \frac{1}{8}$, put $w = 15\zeta$, so $|w - 15y| \le \frac{15}{8}$ and $\operatorname{Re}(8+w) \ge \frac{49}{8} > 0$. The Möbius map $w \mapsto \frac{w}{8+w} = 1 - \frac{8}{8+w}$ sends this closed disk to a closed disk symmetric about $\mathbb{R}$, so its maximum modulus occurs at the real endpoints $w = 15y \pm \frac{15}{8} \in [-\frac{15}{8}, \frac{135}{8}]$; since $w/(8+w)$ increases strictly on $(-8, \infty)$, $|1/x(\zeta)| \le \max(\frac{15}{49}, \frac{135}{199}) = \frac{135}{199} < 0.80$, hence $|z(\zeta)| \le (\frac{135}{199})^2 < 0.461 < 0.64$. Truncating ${}_2F_1$ at $n = 140$, the tail satisfies $|T(\zeta)| \le a_{141}(0.64)^{141}/(1 - \frac{b+140}{141}\cdot 0.64)$ (with $b = k+1 \ge 2$, using $\frac{a+m}{c+m} < 1$ and $\frac{b+m}{m+1} \le \frac{b+140}{141}$ for $m \ge 140$), and Cauchy's inequality bounds $|T^{(r)}(y)/r!| \le \text{tail\_val}/\rho^r$. In `verify.py`, `Q_even_t3_taylor` builds a degree-5 Taylor model in `arb_poly` on each of $96$ uniform sections of $[0, 1]$ and subdivides each section into 8 subintervals to obtain certified two-sided enclosures $N_{K,\mathrm{lo}}^{(\infty)} \le N_K^{(\infty)} \le N_{K,\mathrm{hi}}^{(\infty)}$ and $N_{K,\mathrm{lo}}^{(2)} \le N_K^{(2)} \le N_{K,\mathrm{hi}}^{(2)}$. The reported lower bounds $\mu_K$ divide $\mu_K^{(\mathrm{raw})}$ by the upper bounds $N_{K,\mathrm{hi}}^{(\infty)}, N_{K,\mathrm{hi}}^{(2)}$, while the reported upper bounds on $\kappa_K$ divide $\frac{240\pi^2}{2\rho_2(64)}\sum_{\alpha_{k,\mathrm{hi}}^{(K)}>0} \alpha_{k,\mathrm{hi}}^{(K)}$ by the lower bounds $N_{K,\mathrm{lo}}^{(\infty)}, N_{K,\mathrm{lo}}^{(2)}$. Positivity on $[16/3, 16]$ and $\mu_K^{(\mathrm{raw})}$ are certified by adaptive `arb` subdivision (using the all-positive ${}_2F_1$ series). The spin-sum bound drops terms with $\alpha_{k,\mathrm{hi}}^{(K)} \le 0$ since $P_{\mathrm{inel}, 2k}(64) \ge 0$. All scientific-notation and fixed-point entries in `check_output.txt` are formatted directly via `Decimal` `ROUND_FLOOR` / `ROUND_CEILING` with no `float` rounding. $\square$

### Certified Table for Theorem 3 ($s = 64$, $t_{\mathrm{el}} = 16/3$, $t_{\mathrm{MP}} = 16$, $s$-interval $[4, 11/2]$, $t$-interval $[289/42, 16]$)

All bounds below are copied verbatim from `check_output.txt` (`ROUND_FLOOR` for `_lo` / `_lb`, `ROUND_CEILING` for `_hi` / `_ub`):

| $K$ | $J_{\max}$ | Pos. boxes | $\min_{[16/3,16]} H_K \ge$ | $N_K^{(\infty)} \in$ | $N_K^{(2)} \in$ | $\mu_K^{(M_{-3})} \ge$ | $\mu_K^{(L^2_{-2})} \ge$ | $\kappa_K^{(M_{-3})} \le$ | $\kappa_K^{(L^2_{-2})} \le$ | $\lambda_{\mathrm{ub}}(M{=}1,\varepsilon{=}0)$ | $\lambda_{\mathrm{ub}}(M{=}10,\varepsilon{=}0)$ | $M_{-3,\mathrm{lb}}(\lambda{=}2.66)$ | $L^2_{-2,\mathrm{lb}}(\lambda{=}2.66)$ | $M_{\mathrm{crit}}(2.661336) \ge$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 64 | $1.610\times 10^{-5}$ | $[0.99269616, 1.00000001]$ | $[0.00119558, 0.00120424]$ | $2.187233\times 10^{-5}$ | $1.816288\times 10^{-2}$ | $3.422761\times 10^{-1}$ | $2.841926\times 10^{2}$ | $43.734287$ | $136.202800$ | $1.561953\times 10^{-3}$ | $1.297052$ | $1.56442\times 10^{-3}$ |
| 2 | 4 | 64 | $2.082\times 10^{-4}$ | $[1.00000048, 1.00040988]$ | $[0.00833902, 0.00836030]$ | $4.520140\times 10^{-4}$ | $5.408892\times 10^{-2}$ | $4.501761\times 10^{1}$ | $5.398426\times 10^{3}$ | $10.376948$ | $30.717629$ | $3.227934\times 10^{-2}$ | $3.862612$ | $3.23304\times 10^{-2}$ |
| 3 | 6 | 64 | $2.327\times 10^{-4}$ | $[1.00002282, 1.00098251]$ | $[0.00593868, 0.00597588]$ | $1.340922\times 10^{-3}$ | $2.246096\times 10^{-1}$ | $1.175707\times 10^{3}$ | $1.979789\times 10^{5}$ | $6.431589$ | $18.241310$ | $9.575830\times 10^{-2}$ | $1.603988\times 10^{1}$ | $9.59097\times 10^{-2}$ |
| 4 | 8 | 64 | $1.314\times 10^{-4}$ | $[1.00000091, 1.00182655]$ | $[0.00587662, 0.00593601]$ | $5.308304\times 10^{-3}$ | $8.958884\times 10^{-1}$ | $3.832148\times 10^{4}$ | $6.521002\times 10^{6}$ | $3.714946$ | $9.650532$ | $3.790780\times 10^{-1}$ | $6.397742\times 10^{1}$ | $3.79677\times 10^{-1}$ |
| 5 | 10 | 87 | $9.517\times 10^{-6}$ | $[1.00013053, 1.00286003]$ | $[0.00615923, 0.00623688]$ | $2.252850\times 10^{-2}$ | $3.622474$ | $1.247669\times 10^{6}$ | $2.025953\times 10^{8}$ | **$2.302375$** | $5.183587$ | $1.608811$ | $2.586891\times 10^{2}$ | $1.61135$ |
| 6 | 12 | 264 | $7.075\times 10^{-7}$ | $[1.00037125, 1.00407573]$ | $[0.00624199, 0.00633920]$ | $8.920186\times 10^{-2}$ | $1.412882\times 10^{1}$ | $4.006265\times 10^{7}$ | $6.420624\times 10^{9}$ | **$1.639527$** | $3.087481$ | $6.370107$ | $1.008971\times 10^{3}$ | $6.38018$ |
| 7 | 14 | 1074 | $3.372\times 10^{-7}$ | $[1.00037556, 1.00547065]$ | $[0.00626660, 0.00638426]$ | $2.722896\times 10^{-1}$ | $4.288351\times 10^{1}$ | $1.275404\times 10^{9}$ | $2.036005\times 10^{11}$ | **$1.353163$** | **$2.181918$** | $1.944482\times 10^{1}$ | $3.062408\times 10^{3}$ | $1.94755\times 10^{1}$ |
| 8 | 16 | 4613 | $2.611\times 10^{-7}$ | $[1.00005437, 1.00704438]$ | $[0.00627150, 0.00641269]$ | $7.010550\times 10^{-1}$ | $1.100932\times 10^{2}$ | $4.039167\times 10^{10}$ | $6.440854\times 10^{12}$ | **$1.208751$** | **$1.725245$** | $5.006392\times 10^{1}$ | $7.862007\times 10^{3}$ | $5.01431\times 10^{1}$ |

In particular, already at $K = 5$ ($J_{\max} = 10$), any amplitude with $P_{\mathrm{inel}, 2..10}(64) = 0$ and $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{M_{-3}} \le 1$ is strictly bounded below the elastic benchmark: $\lambda \le 2.302375 < 2.661336$. At $K = 8$ ($J_{\max} = 16$), $\lambda \le 1.208751$ for $M = 1$, $\lambda \le 1.725245$ for $M = 10$, and strictly below $2.661336$ for all $M \le 50.1431$.

---

## 5. Exact Identical-Boson Even-Spin Aks-Screening Base

Let $\chi(x) \equiv x + \sqrt{x^2 - 1}$ ($x > 1$), $t_{\mathrm{el}}(s) = \frac{4s}{s-16}$, $z_{\mathrm{el}} = 1 + \frac{2t_{\mathrm{el}}(s)}{s-4}$, $z_{16} = 1 + \frac{32}{s-4}$, and $R(s) \equiv \frac{\chi(z_{16})}{\chi(z_{\mathrm{el}})} > 1$. In the variable $u = \chi(z(t))^{-1} \in [0, u_{16}]$, $Q_J(z(t)) \sim c_J u^{J+1}$.

- When **all** spins $J = 1, \dots, J_{\max}$ are permitted (as in `arXiv:2601.22145v1`, Sec. 5.2 / App. C), the shifted Chebyshev extremal polynomial $T_{J_{\max}}(2u/u_{16} - 1)$ bounded by $1$ on $[0, u_{16}]$ grows at $u = u_{\mathrm{el}}$ as $\frac{1}{2}[\chi(2R(s) - 1)]^{J_{\max}}$, giving base $B_{\mathrm{all}}(s) = \chi(2R(s) - 1) \sim 4R(s)$ as $R \to \infty$.
- For identical $\mathbb{Z}_2$-symmetric bosons, **only even spins** $J = 2, 4, \dots, 2K = J_{\max}$ occur (with $J = 0$ subtracted). The screening kernel is therefore a degree-$K$ polynomial in $u^2$, and the shifted Chebyshev extremal polynomial $T_K(2u^2/u_{16}^2 - 1)$ bounded by $1$ on $u^2 \in [0, u_{16}^2]$ grows at $u = u_{\mathrm{el}}$ as
  $$\tfrac{1}{2}\bigl[\chi(2R(s)^2 - 1)\bigr]^K = \tfrac{1}{2}\Bigl(\sqrt{\chi(2R(s)^2 - 1)}\Bigr)^{J_{\max}}.$$
  Hence the exact even-spin Aks-screening base per unit spin $J_{\max}$ is $B_{\mathrm{even}}(s) = \sqrt{\chi(2R(s)^2 - 1)} \sim 2R(s)$ as $R \to \infty$ (half the high-$R$ base of $B_{\mathrm{all}}$).

Certified `flint.arb` values from `verify.py`:

| $s$ | $t_{\mathrm{el}}(s)$ | $R(s)$ | $B_{\mathrm{all}}(s) = \chi(2R-1)$ | $B_{\mathrm{even}}(s) = \sqrt{\chi(2R^2-1)}$ | $B_{\mathrm{even}}(s)^2$ |
|---:|---:|---:|---:|---:|---:|
| 48 | $6$ | $[1.522133,\, 1.522134]$ | $[3.827250,\, 3.827251]$ | $[2.669692,\, 2.669693]$ | $[7.127255,\, 7.127256]$ |
| 64 | $16/3$ | $[1.497614,\, 1.497615]$ | $[3.721769,\, 3.721770]$ | $[2.612446,\, 2.612447]$ | $[6.824875,\, 6.824876]$ |

Notice that our certified finite-$K$ ratios on $[289/42, 16]$ track this asymptote precisely: $\mu_8^{(M_{-3})} / \mu_7^{(M_{-3})} \approx 2.57$ (lower bound vs upper bound; raw optimization ratio $\approx 4.95$, approaching the effective strip base $B_{\mathrm{even, eff}}^2(t = 289/42) \approx 5.50 < 6.8249$).

---

## 6. Scope and Open Gap

This work **does not** unconditionally resolve PC-001039. Specifically, it leaves open whether there exists a sequence of fully unitary $2 \to 2$ (plus multi-particle) amplitudes $M_n$ with $\lambda_n \to \lambda_{\max}^{\mathrm{el}} \approx 2.661336$ while simultaneously exhibiting:
1. unboundedly growing or oscillatory $t \ge 16$ remainder norms $\|\rho_{\mathrm{rem}, n}(64, \cdot)\|_{M_{-3}} \to \infty$ (and analogously at other $s > 16$), and/or
2. small nonzero even-spin inelasticities $P_{\mathrm{inel}, 2k}(64) > 0$ whose suppression can evade the finite-$K$ certificates because $\kappa_K^{(M_{-3})}$ grows exponentially with $K$ ($\le 4.039167 \times 10^{10}$ at $K = 8$).

What is proved unconditionally (under the standard axiomatic analyticity, unitarity, and Mandelstam elastic-strip hypotheses stated in Section 1) is: (i) the first extrapolation-free, truncation-free, ball-arithmetic-certified bound $\lambda \le 2.747521 < 2.75$ with explicit all-$v$/all-even-$J$ inelasticity and $\sigma_{\mathrm{inel}}$-integral stability penalties; (ii) a certified threshold $S$-wave lower bound $\int_4^{11/2} \operatorname{Im} f_0(s)\,ds \ge 5(\lambda - 0.969885)_+$ ($\ge 8.450578$ at $\lambda = 2.66$); (iii) explicit non-asymptotic even-spin Aks-screening certificates at $s = 64$ for $K = 1, \dots, 8$ ($J_{\max} = 2, \dots, 16$) forcing quantitative lower bounds on $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{M_{-3}}$ and $\|\rho_{\mathrm{rem}}(64, \cdot)\|_{L^2_{-2}}$ (and conditional strict decreases well below $2.661336$); and (iv) the exact even-spin Aks-screening asymptotic base $B_{\mathrm{even}}(s) = \sqrt{\chi(2R(s)^2 - 1)}$.
