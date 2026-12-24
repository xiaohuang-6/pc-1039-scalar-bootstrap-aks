#!/usr/bin/env python3
"""Independent interval-arithmetic verifier for PC-001039 partial results.

Verifies (with zero external SDP solvers, zero extrapolation, and zero spin
truncation, using python-flint ball arithmetic and Decimal directed rounding):

  1. Exact algebraic and analytic self-checks:
       - normalization int_4^{12} w_0(s) ds = 1/2 (exact Fraction) for both weights;
       - nonnegativity w_0(s) >= 0 on [4, 12] (Bernstein coefficients >= 0);
       - closed-form bar_w_0(v) matches independent 2D arb integration;
       - dispersion relation & dual sum rule on an all-spin crossing-symmetric
         test amplitude T_box(s, t) = sum_{perms} 1/((M1-s)(M2-t));
       - Froissart-Gribov formula, Mandelstam Q-kernel identity, and Mandelstam
         elastic unitarity normalization on exact test poles.

  2. Theorem 1 (all-v, all-even-J certified dual upper bound & stability):
       - proves bar_w_0(v) > 0 for all v in (12, inf) via exact Jensen bound;
       - proves bar_w_J(v) > 0 for all v in (4, inf) and ALL even J >= 2 across
         every regime (Case 1: v >= V0 split by tilde_lam = sqrt(J(J+1)/(v-4));
         Case 2: v in [12, V0] via arb interval checks + J0/I0 bound;
         Case 3: v in (4, 12] via exact pole-free identity, E_+/E_- split with
         elementary Laplace-integral ratio bounds for J >= J0, and direct arb
         interval verification of (v-4)^J Phi_J(v) > 0 for finite even J < J0);
       - certifies upper bound lambda <= lambda_cert (ROUND_CEILING);
       - certifies explicit asymptotic linear-in-(2J+1) lower bound on bar_w_J(v).

  3. Theorem 2 (certified lower bound on elastic-strip Im f_0 on [4, 11/2]):
       - same complete all-v, all-even-J positivity proof for w_0^(2) on [4, 12];
       - certifies lambda - (1/5) int_4^{11/2} Im f_0(s) ds <= D2_cert (ROUND_CEILING).

  4. Theorem 3 (even-spin non-asymptotic Aks-screening certificates, t_MP = 16):
       - defines physical Mandelstam support D(t, s) = {s_1, s_2 >= 4 : z >= eta_+}
         (equivalently theta(s_1) + theta(s_2) <= theta(s)), proves
         [4, 11/2]^2 subset D(t, 64) for all t in [289/42, 16) via
         2 z(t, 11/2)^2 - 1 <= z(t, 64), verifies the (8, 64, 512, 5) branch
         separation, and certifies w_el(t) = 32 rho2(t)/(t-4) / sqrt(3072 - 4096/(t-4));
       - verifies exact hypergeometric Q_{2k} series certificates H_K(t) for
         K = 1..8 (Jmax = 2..16): H_K(t) > 0 on ALL of [16/3, 16], certified
         upper bounds on N_K^(inf) = sup_{t >= 16} t^3 |H_K(t)| and
         N_K^(2) = (int_{16}^inf t^2 |H_K(t)|^2 dt)^{1/2}, certified lower bound
         mu_K = int_{289/42}^{16} w_el(t) H_K(t) dt (normalized by N_K), and
         positive-coefficient bounds kappa_K on max_{k<=K} P_{inel,2k}(64);
       - certifies conditional strict-decrease bounds on lambda for bounded
         remainder norm ||rho_rem(64,.)||_{M_{-3}} <= M, where
         rho_rem(64,.) = (d rho(64,.) - rho_el^(s)(64,.) dt)|_{[16, inf)}.

  5. Exact Aks-screening base checks (Proposition 1, Mehler-Dirichlet / Abel proof):
       - checks Q_2((u + u^{-1})/2)/u = (16/15)u^2 + (16/35)u^4 + (32/105)u^6 + ...
         (non-monomial), confirming the monomial reduction is not exact;
       - checks the Mehler-Dirichlet representation for Q_0, Q_2, Q_4, Q_6 in arb;
       - certifies R(s; t_0), B_all(s; t_0) = chi(2R-1), and
         B_even(s; t_0) = sqrt(chi(2R^2-1)) at (s=48, t_0=6), (s=64, t_0=16/3),
         and the Theorem 3 strip endpoint (s=64, t_0=289/42).
"""
from __future__ import annotations

import json
import math
import time
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_poly, ctx

getcontext().prec = 50
ctx.prec = 192  # ~57 decimal digits of ball arithmetic

HERE = Path(__file__).resolve().parent
T0 = Fraction(4, 3)
T0_A = arb(4) / arb(3)
PI_A = arb.pi()
EPS_SPLIT = Fraction(1, 4)
V0_HIGH = 4000


def _arf_floor_scaled(arf_val, dec_exp: int) -> int:
    """Exact floor(arf_val * 10**(-dec_exp)) from exact dyadic man_exp()."""
    m, e = arf_val.man_exp()
    m, e = int(m), int(e)
    if m == 0:
        return 0
    if e >= 0:
        num = m << e
        den = 1
    else:
        num = m
        den = 1 << (-e)
    if dec_exp <= 0:
        num *= 10 ** (-dec_exp)
    else:
        den *= 10 ** dec_exp
    return num // den


def _arf_ceil_scaled(arf_val, dec_exp: int) -> int:
    """Exact ceil(arf_val * 10**(-dec_exp)) from exact dyadic man_exp()."""
    return -_arf_floor_scaled(-arf_val, dec_exp)


def _arf_dec_exp(arf_val) -> int:
    """Exact floor(log10(|arf_val|)) for nonzero arf_val."""
    m, e = arf_val.man_exp()
    m, e = abs(int(m)), int(e)
    assert m > 0
    if e >= 0:
        num, den = m << e, 1
    else:
        num, den = m, 1 << (-e)
    # Tight starting estimate from Decimal string of exact integer lengths
    est = int(math.floor((num.bit_length() - den.bit_length()) * math.log10(2)))
    if est >= 0:
        lo_cmp = den * (10 ** est)
        hi_cmp = num
    else:
        lo_cmp = den
        hi_cmp = num * (10 ** (-est))
    while hi_cmp < lo_cmp:
        est -= 1
        if est >= 0:
            lo_cmp = den * (10 ** est)
            hi_cmp = num
        else:
            lo_cmp = den
            hi_cmp = num * (10 ** (-est))
    while True:
        nxt = est + 1
        if nxt >= 0:
            n_lo, n_hi = den * (10 ** nxt), num
        else:
            n_lo, n_hi = den, num * (10 ** (-nxt))
        if n_hi >= n_lo:
            est = nxt
        else:
            return est


def arb_lo_dec(x: arb, places: int = 8) -> Decimal:
    """Certified Decimal lower bound on x via exact dyadic floor."""
    k = _arf_floor_scaled(x.lower(), -places)
    q = Decimal(10) ** (-places)
    return (Decimal(k) * q).quantize(q)


def arb_hi_dec(x: arb, places: int = 8) -> Decimal:
    """Certified Decimal upper bound on x via exact dyadic ceiling."""
    k = _arf_ceil_scaled(x.upper(), -places)
    q = Decimal(10) ** (-places)
    return (Decimal(k) * q).quantize(q)


def arb_lo_sci(x: arb, sig: int = 7) -> str:
    """Certified scientific-notation lower bound on x via exact dyadic floor."""
    lo = x.lower()
    m, _ = lo.man_exp()
    if int(m) == 0:
        return "0"
    dec_exp = _arf_dec_exp(lo) - (sig - 1)
    k = _arf_floor_scaled(lo, dec_exp)
    d = Decimal(k) * (Decimal(10) ** dec_exp)
    return f"{d:e}"


def arb_hi_sci(x: arb, sig: int = 7) -> str:
    """Certified scientific-notation upper bound on x via exact dyadic ceiling."""
    hi = x.upper()
    m, _ = hi.man_exp()
    if int(m) == 0:
        return "0"
    dec_exp = _arf_dec_exp(hi) - (sig - 1)
    k = _arf_ceil_scaled(hi, dec_exp)
    d = Decimal(k) * (Decimal(10) ** dec_exp)
    return f"{d:e}"


def arb_interval(lo, hi) -> arb:
    """Return an arb ball strictly enclosing [lo, hi]."""
    a = lo if isinstance(lo, arb) else arb(lo)
    b = hi if isinstance(hi, arb) else arb(hi)
    return a.union(b)


def arb_nonneg(x: arb) -> arb:
    """Return an arb enclosure of max(x, 0) whose lower bound is strictly >= 0."""
    lo = x.lower().max(arb(0))
    hi = x.upper().max(arb(0))
    return arb_interval(lo, hi)


def arb_sqrt_nonneg(x: arb) -> arb:
    """Certified enclosure of sqrt(max(x, 0)) without ever taking sqrt of negative fuzz."""
    lo = x.lower().max(arb(0))
    hi = x.upper().max(arb(0))
    return arb_interval(lo.sqrt().lower(), hi.sqrt().upper())


def arb_hypot_nonneg(x: arb, y: arb) -> arb:
    """Certified enclosure of sqrt(x^2 + y^2) with exact nonnegativity."""
    def sq(z: arb) -> arb:
        zl, zh = z.lower(), z.upper()
        if zl >= 0:
            return arb_interval((zl * zl).lower(), (zh * zh).upper())
        if zh <= 0:
            return arb_interval((zh * zh).lower(), (zl * zl).upper())
        m = abs(zl).max(abs(zh))
        return arb_interval(arb(0), (m * m).upper())
    return arb_sqrt_nonneg(sq(x) + sq(y))


def arb_frac(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def arb_from_dec_str(s: str) -> arb:
    f = Fraction(Decimal(s))
    return arb_frac(f)


def bernstein_to_power(c_int: list[int], zero_at_4: bool, b_end: int) -> list[Fraction]:
    """Expand sum_k c_k C(d,k) u^{k+z4} (1-u)^{d-k+b_end}, normalized to int_4^{12} w0 ds = 1/2."""
    d = len(c_int) - 1
    z4 = 1 if zero_at_4 else 0
    max_j = d + z4 + b_end
    a = [Fraction(0)] * (max_j + 1)
    for k, ck in enumerate(c_int):
        if ck == 0:
            continue
        p1 = k + z4
        p2 = d - k + b_end
        coef = Fraction(ck * math.comb(d, k))
        for m in range(p2 + 1):
            a[p1 + m] += coef * math.comb(p2, m) * ((-1) ** m)
    norm = Fraction(8) * sum(aj / (j + 1) for j, aj in enumerate(a))
    scale = Fraction(1, 2) / norm
    return [aj * scale for aj in a]


def make_bernstein_norm(c_int: list[int], zero_at_4: bool, b_end: int) -> list[tuple[arb, int, int]]:
    """Return exact normalized nonnegative Bernstein terms (coeff_arb, pow_u, pow_1mu) with int_4^{12} w0 ds = 1/2."""
    d = len(c_int) - 1
    z4 = 1 if zero_at_4 else 0
    raw_int = Fraction(8) * sum(
        Fraction(ck * math.comb(d, k) * math.factorial(k + z4) * math.factorial(d - k + b_end),
                 math.factorial(d + z4 + b_end + 1))
        for k, ck in enumerate(c_int) if ck
    )
    scale = Fraction(1, 2) / raw_int
    return [(arb_frac(scale * ck * math.comb(d, k)), k + z4, d - k + b_end) for k, ck in enumerate(c_int) if ck]


def eval_w0_bern_iv(terms: list[tuple[arb, int, int]], ul: arb, uh: arb) -> arb:
    """Zero-cancellation monotone enclosure of w_0(4+8u) >= 0 on u in [ul, uh]."""
    lo = arb(0)
    hi = arb(0)
    om_l = (1 - uh).lower().max(arb(0))
    om_h = (1 - ul).upper().min(arb(1))
    ul_p = ul.lower().max(arb(0))
    uh_p = uh.upper().min(arb(1))
    for c, p, q in terms:
        lo += c * (ul_p ** p) * (om_l ** q)
        hi += c * (uh_p ** p) * (om_h ** q)
    return arb_interval(lo.lower(), hi.upper())


def power_to_bernstein(pf: list[Fraction]) -> list[Fraction]:
    d = len(pf) - 1
    return [sum(pf[j] * Fraction(math.comb(k, j), math.comb(d, j)) for j in range(k + 1)) for k in range(d + 1)]


def legendre_P_exact_iv(J: int, xl: arb, xh: arb) -> arb:
    """Tight certified enclosure of P_J([xl, xh]) for even J >= 2 via monotonicity and Markov bound."""
    assert J % 2 == 0 and J >= 2
    if xl >= 1:
        return arb_interval(legendre_P_arb(J, xl).lower(), legendre_P_arb(J, xh).upper())
    if xh <= -1:
        return arb_interval(legendre_P_arb(J, -xh).lower(), legendre_P_arb(J, -xl).upper())
    if xl >= -1 and xh <= 1:
        xm = (xl + xh) / 2
        dx = (xh - xl) / 2
        pm = legendre_P_arb(J, xm)
        rad = dx * arb(J * (J + 1)) / 2
        return arb_interval((pm.lower() - rad).max(arb(-1)), (pm.upper() + rad).min(arb(1)))
    parts = []
    if xl < -1:
        parts.append(legendre_P_exact_iv(J, xl, arb(-1)))
    if xl < 1 and xh > -1:
        parts.append(legendre_P_exact_iv(J, xl.max(arb(-1)), xh.min(arb(1))))
    if xh > 1:
        parts.append(legendre_P_exact_iv(J, arb(1), xh))
    return arb_interval(min(p.lower() for p in parts), max(p.upper() for p in parts))


def legendre_P_scaled_exact_iv(J: int, v_iv: arb, t_iv: arb, d_lo: arb, d_hi: arb) -> arb:
    """Zero-wrapping enclosure of (v-4)^J P_J(1 + 2t/(v-4)) for even J >= 2 and d in [d_lo, d_hi].

    When t <= -d_hi (i.e. x_t <= -1), uses the all-positive identity
      d^J P_J(1 + 2t/d) = sum_{k=0}^J C(J,k)C(J+k,k) d^{J-k} (|t| - d)^k
    which eliminates d^J * d^{-J} wrapping near d = 0 completely.
    When t >= 0 (i.e. x_t >= 1), uses the same all-positive series in d^{J-k} t^k.
    """
    assert J % 2 == 0 and J >= 2
    d_iv = arb_interval(d_lo, d_hi)
    tl, th = t_iv.lower(), t_iv.upper()
    if tl >= 0:
        # All terms >= 0 and strictly increasing in d and t
        def eval_pos(d_p: arb, t_p: arb) -> arb:
            c = arb(1)
            dp = [arb(1)]
            for _ in range(J):
                dp.append(dp[-1] * d_p)
            tp = arb(1)
            acc = dp[J]
            for k in range(1, J + 1):
                c = c * arb((J - k + 1) * (J + k)) / arb(k * k)
                tp *= t_p
                acc += c * dp[J - k] * tp
            return acc
        return arb_interval(eval_pos(d_lo, tl).lower(), eval_pos(d_hi, th).upper())
    if th <= -d_hi:
        # All terms >= 0; w = |t| - d in [max(0, -th - d_hi), -tl - d_lo]
        wl = (-th - d_hi).lower().max(arb(0))
        wh = (-tl - d_lo).upper()
        def eval_pos2(d_p: arb, w_p: arb) -> arb:
            c = arb(1)
            dp = [arb(1)]
            for _ in range(J):
                dp.append(dp[-1] * d_p)
            wp = arb(1)
            acc = dp[J]
            for k in range(1, J + 1):
                c = c * arb((J - k + 1) * (J + k)) / arb(k * k)
                wp *= w_p
                acc += c * dp[J - k] * wp
            return acc
        return arb_interval(eval_pos2(d_lo, wl).lower(), eval_pos2(d_hi, wh).upper())
    if d_lo > 0:
        xl = (1 + 2 * tl / (d_hi if tl >= 0 else d_lo)).lower()
        xh = (1 + 2 * th / (d_lo if th >= 0 else d_hi)).upper()
        p_iv = legendre_P_exact_iv(J, xl, xh)
        return arb_interval(d_lo ** J, d_hi ** J) * p_iv
    return legendre_P_scaled_arb(J, v_iv, t_iv)


def dq_scaled_pos_iv(J: int, d_lo: arb, d_hi: arb, t_iv: arb) -> arb:
    """All-positive, zero-cancellation, zero-pole enclosure of d^J (P_J(x_0) - P_J(x_t)) / (v - 8/3 + t).

    Valid for even J >= 2 and t <= -d_hi (so x_t <= -1 and w = |t| - d >= 0):
      d^J (P_J(x_0) - P_J(x_t)) / (v - 8/3 + t)
        = sum_{k=1}^J C(J,k)C(J+k,k) d^{J-k} sum_{r=0}^{k-1} (4/3)^r (|t| - d)^{k-1-r}.
    """
    tl, th = t_iv.lower(), t_iv.upper()
    assert th <= -d_hi
    wl = (-th - d_hi).lower().max(arb(0))
    wh = (-tl - d_lo).upper()
    def eval_dq(d_p: arb, w_p: arb) -> arb:
        c = arb(1)
        dp = [arb(1)]
        for _ in range(J):
            dp.append(dp[-1] * d_p)
        t0p = [arb(1)]
        wp = [arb(1)]
        for _ in range(J):
            t0p.append(t0p[-1] * T0_A)
            wp.append(wp[-1] * w_p)
        acc = arb(0)
        for k in range(1, J + 1):
            c = c * arb((J - k + 1) * (J + k)) / arb(k * k)
            g = arb(0)
            for r in range(k):
                g += t0p[r] * wp[k - 1 - r]
            acc += c * dp[J - k] * g
        return acc
    return arb_interval(eval_dq(d_lo, wl).lower(), eval_dq(d_hi, wh).upper())


def eval_poly_arb(coeffs: list[arb], x: arb) -> arb:
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def eval_w0_arb(a_arb: list[arb], s: arb) -> arb:
    u = (s - 4) / 8
    return eval_poly_arb(a_arb, u)


def eval_dw0_arb(da_arb: list[arb], s: arb) -> arb:
    u = (s - 4) / 8
    return eval_poly_arb(da_arb, u)


def bar_w0_closed_arb(a_frac: list[Fraction], a_arb: list[arb], v: arb,
                      ul_f: Fraction | None = None, uh_f: Fraction | None = None) -> arb:
    """Exact closed-form bar_w_0(v) for w_0(4+8u) = sum_{j>=1} a_j u^j (a_0 = 0).

    bar_w_0(v) = (1/pi) [ 2 sum_{j>=1} (a_j/j) ((1 - (-a)^j) ln(1 + 1/a) - sum_{r=0}^{j-1} (-a)^{j-1-r}/(r+1))
                          - 3/(2(v - 4/3))
                          + w_0(v) ln((v-4)/(12-v))
                          - sum_{j>=1} a_j sum_{r=0}^{j-1} uv^{j-1-r}/(r+1) ]
    where a = v/8, uv = (v-4)/8.
    If ul_f, uh_f in (0, 1) are supplied, ln(u/(1-u)) is enclosed by monotonicity on [ul_f, uh_f].
    """
    assert a_frac[0] == 0
    alpha = v / 8
    neg_a = -alpha
    log_1pa = (1 + 1 / alpha).log()
    d = len(a_arb) - 1
    s1 = arb(0)
    pow_na = arb(1)  # (-a)^0
    for j in range(1, d + 1):
        pow_na_next = pow_na * neg_a  # (-a)^j
        inner_sum = arb(0)
        p = arb(1)
        for r in range(j - 1, -1, -1):
            inner_sum += p / (r + 1)
            p *= neg_a
        term = (1 - pow_na_next) * log_1pa - inner_sum
        s1 += (a_arb[j] / j) * term
        pow_na = pow_na_next
    uv = (v - 4) / 8
    pv_poly = arb(0)
    for j in range(1, d + 1):
        p = arb(1)
        inner = arb(0)
        for r in range(j - 1, -1, -1):
            inner += p / (r + 1)
            p *= uv
        pv_poly += a_arb[j] * inner
    wv = eval_poly_arb(a_arb, uv)
    if ul_f is not None and uh_f is not None:
        log_lo = (arb_frac(ul_f) / arb_frac(1 - ul_f)).log()
        log_hi = (arb_frac(uh_f) / arb_frac(1 - uh_f)).log()
        log_pv = arb_interval(log_lo, log_hi)
    else:
        log_pv = ((v - 4) / (12 - v)).log()
    return (2 * s1 - arb(3) / (2 * (v - T0_A)) + wv * log_pv - pv_poly) / PI_A


def bar_w0_tail_closed_arb(a_frac: list[Fraction], a_arb: list[arb], v: arb) -> arb:
    """Exact closed-form bar_w_0(v) for v > 12 (no P.V. pole)."""
    assert a_frac[0] == 0
    alpha = v / 8
    neg_a = -alpha
    log_1pa = (1 + 1 / alpha).log()
    d = len(a_arb) - 1
    s1 = arb(0)
    pow_na = arb(1)
    for j in range(1, d + 1):
        pow_na_next = pow_na * neg_a
        inner_sum = arb(0)
        p = arb(1)
        for r in range(j - 1, -1, -1):
            inner_sum += p / (r + 1)
            p *= neg_a
        s1 += (a_arb[j] / j) * ((1 - pow_na_next) * log_1pa - inner_sum)
        pow_na = pow_na_next
    uv = (v - 4) / 8
    pv_poly = arb(0)
    for j in range(1, d + 1):
        p = arb(1)
        inner = arb(0)
        for r in range(j - 1, -1, -1):
            inner += p / (r + 1)
            p *= uv
        pv_poly += a_arb[j] * inner
    wv = eval_poly_arb(a_arb, uv)
    log_pv = ((v - 4) / (v - 12)).log()
    return (2 * s1 - arb(3) / (2 * (v - T0_A)) + wv * log_pv - pv_poly) / PI_A


def legendre_P_coeffs(J: int) -> list[Fraction]:
    """Exact polynomial coefficients of P_J(x) = sum_{r=0}^J c_r x^r."""
    if J == 0:
        return [Fraction(1)]
    if J == 1:
        return [Fraction(0), Fraction(1)]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), Fraction(1)]
    for n in range(1, J):
        p2 = [Fraction(0)] * (n + 2)
        for r, c in enumerate(p1):
            p2[r + 1] += Fraction(2 * n + 1, n + 1) * c
        for r, c in enumerate(p0):
            p2[r] -= Fraction(n, n + 1) * c
        p0, p1 = p1, p2
    return p1


def legendre_P_arb(J: int, x: arb) -> arb:
    """Evaluate Legendre P_J(x) in arb via three-term recurrence (exact ball enclosure)."""
    if J == 0:
        return arb(1)
    if J == 1:
        return x
    p0 = arb(1)
    p1 = x
    for n in range(1, J):
        p2 = ((2 * n + 1) * x * p1 - n * p0) / (n + 1)
        p0, p1 = p1, p2
    return p1


def legendre_P_gt1_arb(J: int, x: arb) -> arb:
    """Cancellation-free all-positive series for P_J(x) when x >= 1."""
    assert J >= 0 and x.lower() >= 1
    y = (x - 1) / 2
    s = arb(1)
    term = arb(1)
    for k in range(1, J + 1):
        term = term * arb((J - k + 1) * (J + k)) / arb(k * k) * y
        s += term
    return s


def legendre_P_scaled_arb(J: int, v: arb, t: arb) -> arb:
    """Evaluate (v - 4)^J P_J(1 + 2t/(v - 4)) smoothly even at v = 4 (exact!)."""
    d = v - 4
    num = d + 2 * t  # d * x = d + 2t
    if J == 0:
        return arb(1)
    if J == 1:
        return num
    p0 = arb(1)
    p1 = num
    d2 = d * d
    for n in range(1, J):
        p2 = ((2 * n + 1) * num * p1 - n * d2 * p0) / (n + 1)
        p0, p1 = p1, p2
    return p1


def legendre_P_scaled_diff_arb(J: int, coeffs: list[Fraction], v: arb, t: arb) -> arb:
    """Exact pole-free evaluation of (v-4)^J * (P_J(x_0) - P_J(x_t)) / (v - 8/3 + t).

    Note: d*x_0 = d + 8/3, d*x_t = d + 2t.
    And (d*x_0) + (d*x_t) = 2d + 8/3 + 2t = 2*(v - 8/3 + t)!
    Since J is EVEN, P_J(x) = sum_{m=0}^{J/2} c_{2m} x^{2m}, so
      d^J (P_J(x_0) - P_J(x_t)) = sum_{m=1}^{J/2} c_{2m} d^{J-2m} (A^{2m} - B^{2m})
    where A = d*x_0, B = d*x_t, and A^2 - B^2 = (A - B)(A + B) = (8/3 - 2t) * 2*(v - 8/3 + t)!
    Hence dividing by (v - 8/3 + t) cancels EXACTLY with zero division by zero!
    """
    assert J % 2 == 0
    d = v - 4
    A = d + arb(8) / 3
    B = d + 2 * t
    A2 = A * A
    B2 = B * B
    d2 = d * d
    factor = 2 * (arb(8) / 3 - 2 * t)
    # sum_{m=1}^{J/2} c_{2m} d^{J-2m} * factor * sum_{r=0}^{m-1} A^{2r} B^{2(m-1-r)}
    total = arb(0)
    pow_d = [arb(1)]
    for _ in range(J // 2):
        pow_d.append(pow_d[-1] * d2)
    pow_A = [arb(1)]
    pow_B = [arb(1)]
    for _ in range(J // 2):
        pow_A.append(pow_A[-1] * A2)
        pow_B.append(pow_B[-1] * B2)
    for m in range(1, J // 2 + 1):
        c2m = arb_frac(coeffs[2 * m])
        if c2m == 0:
            continue
        geom = arb(0)
        for r in range(m):
            geom += pow_A[r] * pow_B[m - 1 - r]
        total += c2m * pow_d[J // 2 - m] * geom
    return factor * total


def Q_even_arb(J: int, x: arb) -> arb:
    """Certified evaluation of Legendre Q_J(x) for x > 1 using all-positive 2F1 series.

    Q_J(x) = sqrt(pi) * J! / (Gamma(J + 3/2) * (2x)^{J+1}) * 2F1((J+1)/2, (J+2)/2; J+3/2; 1/x^2).
    """
    # Compute prefactor c_J = sqrt(pi)*J!/Gamma(J+3/2) = 2^{J+1} (J!)^2 / (2J+1)! (exact rational!)
    # Check: Gamma(J+3/2) = (2J+1)! sqrt(pi) / (4^J J! * 2) => sqrt(pi) J! / Gamma(J+3/2) = 2^{2J+1} (J!)^2 / (2J+1)!
    # So c_J / 2^{J+1} = 2^J (J!)^2 / (2J+1)!.
    num = (1 << J) * (math.factorial(J) ** 2)
    den = math.factorial(2 * J + 1)
    pref = arb_frac(Fraction(num, den)) / (x ** (J + 1))
    z = 1 / (x * x)  # strictly in (0, 1) for x > 1
    z_hi = z.upper()
    assert z_hi < arb(1), f"Need x > 1, got z_hi={z_hi}"
    a = arb(J + 1) / 2
    b = arb(J + 2) / 2
    c = arb(2 * J + 3) / 2
    # Term ratio: r_n = (a+n)(b+n)/((c+n)(n+1)) * z < z (strictly for all n >= 0 since a < c and b < n+1? check b=J/2+1 <= J+3/2=c!)
    # Actually (a+n)/(c+n) < 1 and (b+n)/(n+1): for n >= 1, b/(n+1) can be > 1, so wait until r_n * z_hi < 1!
    s = arb(1)
    term = arb(1)
    n = 0
    while True:
        ratio = (a + n) * (b + n) / ((c + n) * (n + 1))
        term_next = term * ratio * z
        # Since a < c and b > 1, for all m >= n: (a+m)/(c+m) < 1 and (b+m)/(m+1) <= (b+n)/(n+1).
        r_bound = (((b + n) / (n + 1)) * z_hi).upper()
        if r_bound < arb("0.98"):
            tail_hi = term_next.upper() / (1 - r_bound)
            if tail_hi < arb("1e-35") * abs(s).lower().max(arb("1e-300")):
                s += arb_interval(arb(0), tail_hi)
                break
        s += term_next
        term = term_next
        n += 1
        if n > 2000:
            raise RuntimeError(f"Q_even_arb did not converge for J={J}, x={x}")
    return pref * s


def Q_even_t3_arb(J: int, y: arb) -> arb:
    """Certified evaluation of t^3 Q_J(1 + 2t/60) for t = 16/y, y in [0, 1] (no singularity at y=0!)."""
    # Let t = 16/y, x = 1 + t/30 = 1 + 8/(15 y) = (8 + 15 y)/(15 y).
    # So 1/x = 15 y / (8 + 15 y) in [0, 15/23]!
    # And t^3 / x^{J+1} = 16^3 * 15^{J+1} * y^{J-2} / (8 + 15 y)^{J+1}!
    # For ALL even J >= 2, J - 2 >= 0, so this is completely analytic at y = 0!
    assert J >= 2 and J % 2 == 0
    num = (1 << J) * (math.factorial(J) ** 2)
    den = math.factorial(2 * J + 1)
    inv_x = (15 * y) / (8 + 15 * y)
    pref = arb_frac(Fraction(num, den)) * (arb(16) ** 3) * (arb(15) ** (J + 1)) * (y ** (J - 2)) / ((8 + 15 * y) ** (J + 1))
    z = inv_x * inv_x  # in [0, (15/23)^2] = [0, 225/529] < 0.43!
    z_hi = z.upper()
    a = arb(J + 1) / 2
    b = arb(J + 2) / 2
    c = arb(2 * J + 3) / 2
    s = arb(1)
    term = arb(1)
    n = 0
    while True:
        ratio = (a + n) * (b + n) / ((c + n) * (n + 1))
        term_next = term * ratio * z
        r_bound = (((b + n) / (n + 1)) * z_hi).upper()
        if r_bound < arb("0.98"):
            tail_hi = term_next.upper() / (1 - r_bound)
            if tail_hi < arb("1e-35"):
                s += arb_interval(arb(0), tail_hi)
                break
        s += term_next
        term = term_next
        n += 1
        if n > 500:
            raise RuntimeError("Q_even_t3_arb did not converge")
    return pref * s


def Q_even_t3_abs_tail_check(J: int, y: arb) -> arb:
    """Same as Q_even_t3_arb, returning t^3 Q_J(1 + 2t/60) for any interval y subset [0, 1]."""
    return Q_even_t3_arb(J, y)


def certify_D0(a_frac: list[Fraction], a_arb: list[arb], gamma_frac: Fraction = Fraction(0),
               ab: tuple[Fraction, Fraction] | None = None, n_sub: int = 8000) -> arb:
    """Certified Riemann-Darboux upper bound on int_4^{12} X_0(s) ds via r = sqrt((s-4)/8) in [0, 1].

    Uses exact monotonicity of s_1(v) = int_0^1 (w_0/u) ln(1+8u/v) du (decreasing in v),
    exact Bernstein-hull global derivative bounds for w_0 and pv_poly (Mean Value Form),
    exact endpoint |x ln x| bounds at r -> 0+ and r -> 1-, and exact splitting at ab.
    """
    gam = arb_frac(gamma_frac)
    ab_f = (Fraction(str(ab[0])), Fraction(str(ab[1]))) if (ab is not None and gamma_frac != 0) else None
    d = len(a_frac) - 1

    def s1_pt(v: arb) -> arb:
        alpha = v / 8
        neg_a = -alpha
        log_1pa = (1 + 1 / alpha).log()
        s1 = arb(0)
        pow_na = arb(1)
        for j in range(1, d + 1):
            pow_na_next = pow_na * neg_a
            inner = arb(0)
            p = arb(1)
            for r in range(j - 1, -1, -1):
                inner += p / (r + 1)
                p *= neg_a
            s1 += (a_arb[j] / j) * ((1 - pow_na_next) * log_1pa - inner)
            pow_na = pow_na_next
        return s1

    pv_pf = [Fraction(0)] * d
    for j in range(1, d + 1):
        for r in range(j):
            pv_pf[j - 1 - r] += a_frac[j] / (r + 1)
    pv_pa = [arb_frac(x) for x in pv_pf]
    dpv_sup = arb_frac(max(abs(x) for x in power_to_bernstein([(m + 1) * pv_pf[m + 1] for m in range(d - 1)])))
    dw_sup = arb_frac(max(abs(x) for x in power_to_bernstein([j * a_frac[j] for j in range(1, d + 1)])))

    w_bf = power_to_bernstein(a_frac)
    assert w_bf[0] == 0 and w_bf[-1] == 0
    c_u = max(abs(x) for x in power_to_bernstein(a_frac[1:]))
    # Exact power-basis expansion of w_0(4 + 8(1 - t)) in powers of t = 1 - u
    b_pf = [Fraction(0)] * (d + 1)
    for j_, aj in enumerate(a_frac):
        for m_ in range(j_ + 1):
            b_pf[m_] += aj * math.comb(j_, m_) * ((-1) ** m_)
    assert b_pf[0] == 0
    c_1mu = max(abs(x) for x in power_to_bernstein(b_pf[1:]))

    eps_r = Fraction(1, 20000)
    pts = [Fraction(0), eps_r]
    for i in range(1, n_sub):
        pts.append(eps_r + Fraction(i, n_sub) * (Fraction(99, 100) - eps_r))
    pts.append(Fraction(99, 100))
    rem = Fraction(1, 100)
    cur = Fraction(99, 100)
    while rem > Fraction(1, 10**6):
        step = rem / 2
        cur += step
        pts.append(cur)
        rem -= step
    jump_pts = [((arb_frac(pt) - 4) / 8).sqrt() for pt in ab_f if 4 < pt < 12] if ab_f is not None else []

    def endpoint_upper(rl_f: Fraction, rh_f: Fraction, side: str) -> arb:
        ul_f, uh_f = rl_f * rl_f, rh_f * rh_f
        sl_f, sh_f = 4 + 8 * ul_f, 4 + 8 * uh_f
        um_f, du_f = (ul_f + uh_f) / 2, (uh_f - ul_f) / 2
        jac_hi = (8 * (2 * (1 + 2 * arb_frac(uh_f))).sqrt()).upper()
        s1_lo = s1_pt(arb_frac(sh_f)).lower()
        s1_hi = s1_pt(arb_frac(sl_f)).upper()
        pv_m = eval_poly_arb(pv_pa, arb_frac(um_f))
        pv_iv = arb_interval(pv_m.lower() - dpv_sup * arb_frac(du_f), pv_m.upper() + dpv_sup * arb_frac(du_f))
        t3_iv = arb_interval(arb(3) / (2 * (arb_frac(sl_f) - T0_A)), arb(3) / (2 * (arb_frac(sh_f) - T0_A)))
        bw_nl = (2 * arb_interval(s1_lo, s1_hi) - t3_iv - pv_iv) / PI_A
        if side == "left":
            u_hi = arb_frac(uh_f)
            assert uh_f < Fraction(1, 10)
            w_iv = arb_interval(arb(0), arb_frac(c_u) * u_hi)
            b_mag = arb_frac(c_u) * (u_hi * (1 / u_hi).log() - u_hi * (1 - u_hi).log()) / PI_A
        else:
            t_hi_f = 1 - ul_f
            assert t_hi_f < Fraction(1, 10)
            t_hi = arb_frac(t_hi_f)
            w_iv = arb_interval(arb(0), arb_frac(c_1mu) * t_hi)
            b_mag = arb_frac(c_1mu) * (t_hi * (1 / t_hi).log() - t_hi * (1 - t_hi).log()) / PI_A
        bw_base = bw_nl + arb_interval(-b_mag, b_mag)
        if ab_f is not None and ab_f[0] <= sl_f and sh_f <= ab_f[1]:
            bw = bw_base + gam
            return arb_frac(rh_f - rl_f) * jac_hi * (arb_hypot_nonneg(w_iv, bw) - bw).upper()
        if ab_f is not None and (sh_f > ab_f[0] and sl_f < ab_f[1]):
            v0 = (arb_hypot_nonneg(w_iv, bw_base) - bw_base).upper()
            v1 = (arb_hypot_nonneg(w_iv, bw_base + gam) - (bw_base + gam)).upper()
            return arb_frac(rh_f - rl_f) * jac_hi * v0.max(v1)
        return arb_frac(rh_f - rl_f) * jac_hi * (arb_hypot_nonneg(w_iv, bw_base) - bw_base).upper()

    total_hi = endpoint_upper(Fraction(0), eps_r, "left")
    for i in range(1, len(pts) - 1):
        rl_f, rh_f = pts[i], pts[i + 1]
        ul_f, uh_f = rl_f * rl_f, rh_f * rh_f
        sl_f, sh_f = 4 + 8 * ul_f, 4 + 8 * uh_f
        um_f, du_f = (ul_f + uh_f) / 2, (uh_f - ul_f) / 2
        jac_hi = (8 * (2 * (1 + 2 * arb_frac(uh_f))).sqrt()).upper()
        s1_lo = s1_pt(arb_frac(sh_f)).lower()
        s1_hi = s1_pt(arb_frac(sl_f)).upper()
        pv_m = eval_poly_arb(pv_pa, arb_frac(um_f))
        pv_iv = arb_interval(pv_m.lower() - dpv_sup * arb_frac(du_f), pv_m.upper() + dpv_sup * arb_frac(du_f))
        t3_iv = arb_interval(arb(3) / (2 * (arb_frac(sl_f) - T0_A)), arb(3) / (2 * (arb_frac(sh_f) - T0_A)))
        wm = eval_poly_arb(a_arb, arb_frac(um_f))
        w_iv = arb_interval((wm.lower() - dw_sup * arb_frac(du_f)).max(arb(0)),
                            (wm.upper() + dw_sup * arb_frac(du_f)).max(arb(0)))
        log_lo = (arb_frac(ul_f) / arb_frac(1 - ul_f)).log()
        log_hi = (arb_frac(uh_f) / arb_frac(1 - uh_f)).log()
        log_iv = arb_interval(log_lo, log_hi)
        bw_base = (2 * arb_interval(s1_lo, s1_hi) - t3_iv + w_iv * log_iv - pv_iv) / PI_A
        rl_a, rh_a = arb_frac(rl_f), arb_frac(rh_f)
        hit = [jp for jp in jump_pts if (jp.upper() >= rl_a and jp.lower() <= rh_a)]
        if not hit:
            s_mid = 4 + 8 * ((rl_f + rh_f) / 2) ** 2
            bw = bw_base + gam if (ab_f is not None and ab_f[0] <= s_mid <= ab_f[1]) else bw_base
            total_hi += arb_frac(rh_f - rl_f) * jac_hi * (arb_hypot_nonneg(w_iv, bw) - bw).upper()
        else:
            v0 = (arb_hypot_nonneg(w_iv, bw_base) - bw_base).upper()
            v1 = (arb_hypot_nonneg(w_iv, bw_base + gam) - (bw_base + gam)).upper()
            total_hi += arb_frac(rh_f - rl_f) * jac_hi * v0.max(v1)
    total_hi += endpoint_upper(pts[-1], Fraction(1), "right")
    return total_hi


def GL_nodes_arb(n: int) -> tuple[list[arb], list[arb]]:
    """Compute n-point Gauss-Legendre nodes/weights on [0, 1] in arb (for exact identity checks)."""
    # Use Newton iteration from cosine guess in arb
    nodes = []
    weights = []
    for i in range(1, n + 1):
        x = (PI_A * (arb(i) - arb("0.25")) / (arb(n) + arb("0.5"))).cos()
        for _ in range(8):
            xm = x.mid()
            p0, p1 = arb(1), xm
            for k in range(1, n):
                p0, p1 = p1, ((2 * k + 1) * xm * p1 - k * p0) / (k + 1)
            dp = n * (xm * p1 - p0) / (xm * xm - 1)
            x = xm - p1 / dp
        xm = x.mid()
        p0, p1 = arb(1), xm
        for k in range(1, n):
            p0, p1 = p1, ((2 * k + 1) * xm * p1 - k * p0) / (k + 1)
        dp = n * (xm * p1 - p0) / (xm * xm - 1)
        w = arb(2) / ((1 - xm * xm) * dp * dp)
        # map [-1, 1] -> [0, 1]
        nodes.append((1 - xm) / 2)
        weights.append(w / 2)
    return nodes, weights


def exact_moments_w0(a_frac: list[Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    """Compute exact rational C_0^J, C_1, C_2 for w_0(4+8u) = sum_{j>=1} a_j u^j.

    C_0^J = int_4^{12} w_0(s) (s - 4/3)^2 ds
    C_1   = int_4^{12} w_0(s) ds int_0^1 dz  2(s - 4/3)(s + t - 8/3)
    C_2   = int_4^{12} w_0(s) ds int_0^1 dz  2(t - 4/3)^2
    with s = 4 + 8u, t = 4u(z - 1).
    """
    # int_0^1 dz (s + t - 8/3) = 4 + 8u - 2u - 8/3 = 4/3 + 6u
    # int_0^1 dz (t - 4/3)^2 = int_0^1 (16 u^2 (z-1)^2 - (32/3) u (z-1) + 16/9) dz = (16/3) u^2 + (16/3) u + 16/9
    def int_u_pow(m: int) -> Fraction:
        return Fraction(8) * sum(aj / (j + m + 1) for j, aj in enumerate(a_frac))

    m0 = int_u_pow(0)
    m1 = int_u_pow(1)
    m2 = int_u_pow(2)
    assert m0 == Fraction(1, 2)
    # (s - 4/3)^2 = (8/3 + 8u)^2 = 64/9 + (128/3) u + 64 u^2
    C0J = Fraction(64, 9) * m0 + Fraction(128, 3) * m1 + Fraction(64) * m2
    # 2(s - 4/3)(4/3 + 6u) = 2(8/3 + 8u)(4/3 + 6u) = 64/9 + (160/3) u + 96 u^2
    C1 = Fraction(64, 9) * m0 + Fraction(160, 3) * m1 + Fraction(96) * m2
    # 2((16/3)u^2 + (16/3)u + 16/9) = 32/9 + (32/3) u + (32/3) u^2
    C2 = Fraction(32, 9) * m0 + Fraction(32, 3) * m1 + Fraction(32, 3) * m2
    return C0J, C1, C2


def exact_w0_sup_and_dsup(a_frac: list[Fraction]) -> tuple[arb, arb]:
    """Rigorous upper bounds on sup_{s in [4,12]} w_0(s) and sup_{s in [4,12]} |w_0'(s)|."""
    a_arb = [arb_frac(aj) for aj in a_frac]
    da_arb = [arb_frac(j * aj / 8) for j, aj in enumerate(a_frac[1:], start=1)]
    w_hi = arb(0)
    dw_hi = arb(0)
    n = 128
    for i in range(n):
        u_iv = arb_interval(arb(i) / n, arb(i + 1) / n)
        w_hi = w_hi.max(eval_poly_arb(a_arb, u_iv).upper())
        dw_hi = dw_hi.max(abs(eval_poly_arb(da_arb, u_iv)).upper())
    return w_hi, dw_hi


def bessel_err_bound(x_hi: arb, M_lo: arb) -> arb:
    """Certified upper bound on sum_{k=1}^inf min(1, k(k-1)(k+1)/(3 M_lo)) * x_hi^k / (k!)^2."""
    total = arb(0)
    pow_x = arb(1)
    fac2 = arb(1)
    k = 1
    while True:
        pow_x *= x_hi
        fac2 *= arb(k * k)
        c = (arb(k * (k - 1) * (k + 1)) / (3 * M_lo)).min(arb(1))
        term = c * pow_x / fac2
        total += term
        if k > 10 and (x_hi / ((k + 1) * (k + 1))).upper() < arb("0.25") and term.upper() < arb("1e-18"):
            # For m >= k > 10, c_{m+1}/c_m <= (m+2)/(m-1) <= 13/10, so ratio <= 1.3 * 0.25 < 0.5 => tail <= term.
            total += arb_interval(arb(0), term.upper())
            break
        k += 1
        if k > 200:
            raise RuntimeError("bessel_err_bound did not converge")
    return total


def bessel_J0_arb(w: arb) -> arb:
    """Evaluate J_0(w) = sum_{k=0}^inf (-1)^k (w^2/4)^k / (k!)^2 using arb."""
    return arb.bessel_j(arb(0), w) if hasattr(arb, "bessel_j") else _j0_series(w)


def _j0_series(w: arb) -> arb:
    x = (w * w) / 4
    s = arb(1)
    term = arb(1)
    k = 1
    while True:
        term = -term * x / (k * k)
        s += term
        if k > 8 and (x.upper() / (k * k)) < arb("0.25"):
            rem = abs(term).upper() * (x.upper() / ((k + 1) * (k + 1))) / (1 - x.upper() / ((k + 1) * (k + 1)))
            s += arb_interval(-rem, rem)
            break
        k += 1
    return s


def _i0_series(w: arb) -> arb:
    x = (w * w) / 4
    s = arb(1)
    term = arb(1)
    k = 1
    while True:
        term = term * x / (k * k)
        s += term
        if k > 8 and (x.upper() / (k * k)) < arb("0.25"):
            rem = term.upper() * (x.upper() / ((k + 1) * (k + 1))) / (1 - x.upper() / ((k + 1) * (k + 1)))
            s += arb_interval(arb(0), rem)
            break
        k += 1
    return s


def _j0_iv(wl: arb, wh: arb) -> arb:
    """Zero-wrapping enclosure of J_0([wl, wh]) using |J_0'(w)| = |J_1(w)| <= 2/pi."""
    wm = (wl + wh) / 2
    hw = (wh - wl) / 2
    jm = _j0_series(wm)
    rad = (hw * 2 / PI_A).upper()
    return arb_interval((jm.lower() - rad).max(arb(-1)), (jm.upper() + rad).min(arb(1)))


def _i0_iv(wl: arb, wh: arb) -> arb:
    """Zero-wrapping monotone enclosure of I_0([wl, wh]) for 0 <= wl <= wh."""
    return arb_interval(_i0_series(wl.lower().max(arb(0))).lower(), _i0_series(wh.upper()).upper())


def _poly_pow(p: arb_poly, e: int, N: int) -> arb_poly:
    res = arb_poly([arb(1)])
    base = p.truncate(N)
    while e > 0:
        if e & 1:
            res = (res * base).truncate(N)
        e >>= 1
        if e:
            base = (base * base).truncate(N)
    return res


def Q_even_t3_taylor(J: int, ym: arb, h: arb, deg: int = 4) -> list[arb]:
    """Rigorous degree-(deg+1) Taylor-model of t^3 Q_J(1 + 2t/60) on [ym-h, ym+h] subset [0, 1].

    Uses exact geometric series for 1/(8 + 15(y+t)), hypergeometric sum to n=140, and exact
    Cauchy disk bound on |zeta - y| <= 1/8 (where |15 zeta/(8+15 zeta)| <= 135/199 < 0.80 => |z| <= 0.64).
    """
    assert J >= 2 and J % 2 == 0
    N = deg + 2
    num = (1 << J) * (math.factorial(J) ** 2)
    den = math.factorial(2 * J + 1)
    c_pref = arb_frac(Fraction(num, den)) * (arb(16) ** 3) * (arb(15) ** (J + 1))

    def eval_series(y_val: arb) -> arb_poly:
        d0 = arb(8) + arb(15) * y_val
        r_d = -arb(15) / d0
        inv_denom = arb_poly([(1 / d0) * (r_d ** m) for m in range(N)])
        y_p = arb_poly([y_val, arb(1)])
        inv_x = (arb_poly([arb(15)]) * y_p * inv_denom).truncate(N)
        z = (inv_x * inv_x).truncate(N)
        pref = (arb_poly([c_pref]) * _poly_pow(y_p, J - 2, N) * _poly_pow(inv_denom, J + 1, N)).truncate(N)
        a = arb(J + 1) / 2
        b = arb(J + 2) / 2
        c = arb(2 * J + 3) / 2
        s = arb_poly([arb(1)])
        term = arb_poly([arb(1)])
        an = arb(1)
        for n in range(140):
            an = an * (a + n) * (b + n) / ((c + n) * (n + 1))
            term = (term * z).truncate(N)
            s = s + arb_poly([an]) * term
        rho = arb(1) / 8
        z_ball = arb("0.64")
        an_next = an * (a + 140) * (b + 140) / ((c + 140) * 141)
        tail_val = (an_next * (z_ball ** 141) / (1 - ((b + 140) / 141) * z_ball)).upper()
        tail_poly = arb_poly([arb_interval(-tail_val / (rho ** r), tail_val / (rho ** r)) for r in range(N)])
        return (pref * (s + tail_poly)).truncate(N)

    p_mid = eval_series(ym)
    y_iv = arb_interval((ym - h).lower().max(arb(0)), (ym + h).upper().min(arb(1)))
    p_rem = eval_series(y_iv)
    return [p_mid[r] * (h ** r) for r in range(deg + 1)] + [p_rem[deg + 1] * (h ** (deg + 1))]


def make_pv_and_H_polys(a_frac: list[Fraction], J: int) -> tuple[list[Fraction], list[Fraction], arb, arb]:
    """Exact Fraction polynomials P_pv(uv) and P_H(uv) in uv = (v-4)/8, plus global Bernstein |P'| bounds."""
    # g_q(v) = C(J,q) C(J+q,q) (-4)^q / (q+1) * (8 uv)^{J-q}
    d_w = len(a_frac) - 1
    deg_H = d_w + J
    # P_H(uv) = sum_{i_w, q} a_{i_w} * cq * 8^{J-q} * uv^{i_w + J}  (WHOA: independent of q in power of uv!)
    # Wait: P_pv(uv) = sum_{m>=1} sum_{i_w+q=m} a_{i_w} cq 8^{J-q} uv^{J-q} sum_{r=0}^{m-1} uv^{m-1-r}/(r+1)
    #                = sum_{i_w, q: i_w+q>=1} a_{i_w} cq 8^{J-q} sum_{r=0}^{i_w+q-1} uv^{J + i_w - 1 - r}/(r+1)!
    p_H = [Fraction(0)] * (deg_H + 1)
    p_pv = [Fraction(0)] * deg_H
    for q in range(J + 1):
        cq8 = Fraction(math.comb(J, q) * math.comb(J + q, q) * ((-4) ** q) * (8 ** (J - q)), q + 1)
        for i_w, aw in enumerate(a_frac):
            if aw == 0:
                continue
            m = i_w + q
            term = aw * cq8
            p_H[i_w + J] += term
            if m >= 1:
                for r in range(m):
                    p_pv[J + i_w - 1 - r] += term / (r + 1)
    # Compute global Bernstein derivative bounds on uv in [0, 1]
    dp_H_f = [k * p_H[k] for k in range(1, len(p_H))]
    dp_pv_f = [k * p_pv[k] for k in range(1, len(p_pv))]
    dH_sup = arb_frac(max(abs(x) for x in power_to_bernstein(dp_H_f))) if dp_H_f else arb(0)
    dpv_sup = arb_frac(max(abs(x) for x in power_to_bernstein(dp_pv_f))) if dp_pv_f else arb(0)
    return p_pv, p_H, dpv_sup, dH_sup


def phi_J_direct_arb(a_frac: list[Fraction], a_arb: list[arb], bern_terms: list[tuple[arb, int, int]],
                     J: int, vlf: Fraction, vhf: Fraction, n_s: int = 24, n_z: int = 16,
                     pv_cache: dict | None = None) -> arb:
    """Rigorous Riemann-Darboux ball enclosure of (v-4)^J Phi_J(v) (or Phi_J(v) if vlf >= 12).

    Uses exact Bernstein-basis w_0 enclosure (zero cancellation) and monotone/Markov P_J enclosure.
    """
    assert J % 2 == 0 and J >= 2
    vl, vh = arb_frac(vlf), arb_frac(vhf)
    v_iv = arb_interval(vl, vh)
    if vlf > 12:
        total = arb(0)
        x0_l = (1 + arb(8) / (3 * (vh - 4))).lower()
        x0_h = (1 + arb(8) / (3 * (vl - 4))).upper()
        P2 = legendre_P_exact_iv(J, x0_l, x0_h)
        for i in range(n_s):
            ul = arb(i) / n_s
            uh = arb(i + 1) / n_s
            sl = 4 + 8 * ul
            sh = 4 + 8 * uh
            wv = eval_w0_bern_iv(bern_terms, ul, uh)
            inner = arb(0)
            for j in range(n_z):
                zl = arb(j) / n_z
                zh = arb(j + 1) / n_z
                tl = 4 * uh * (zl - 1)
                th = 4 * ul * (zh - 1)
                xt_l = (1 + 2 * tl / (vl - 4)).lower()
                xt_h = (1 + 2 * th / (vh - 4)).upper()
                P1 = legendre_P_exact_iv(J, xt_l, xt_h)
                K1_l = (2 * vl + tl - 4) * (sl - T0_A) * (sl + tl - arb(8) / 3) / (
                    (vh - sl) * (vh - 4 + sh + th) * (vh - T0_A) * (vh - arb(8) / 3 + th))
                K1_h = (2 * vh + th - 4) * (sh - T0_A) * (sh + th - arb(8) / 3) / (
                    (vl - sh) * (vl - 4 + sl + tl) * (vl - T0_A) * (vl - arb(8) / 3 + tl))
                K1 = arb_interval(K1_l.lower().max(arb(0)), K1_h.upper())
                K2_l = 2 * ((th - T0_A) ** 2) / ((vh - tl) * (vh - arb(8) / 3 + th) * (vh - T0_A))
                K2_h = 2 * ((tl - T0_A) ** 2) / ((vl - th) * (vl - arb(8) / 3 + tl) * (vl - T0_A))
                K2 = arb_interval(K2_l.lower().max(arb(0)), K2_h.upper())
                inner += (zh - zl) * (P1 * K1 + P2 * K2)
            total += (sh - sl) * wv * inner
        return total

    if vlf == 12:
        d_w = len(a_frac) - 1
        q_frac = [Fraction(0)] * d_w
        acc = Fraction(0)
        for k in range(d_w):
            acc = a_frac[k] + acc
            q_frac[k] = acc
        assert acc + a_frac[d_w] == 0
        q_bf = power_to_bernstein(q_frac)
        q_terms = [(arb_frac(qk * math.comb(d_w - 1, k)), k, d_w - 1 - k) for k, qk in enumerate(q_bf) if qk]
        total = arb(0)
        x0_l = (1 + arb(8) / (3 * (vh - 4))).lower()
        x0_h = (1 + arb(8) / (3 * (vl - 4))).upper()
        P2 = legendre_P_exact_iv(J, x0_l, x0_h)
        for i in range(n_s):
            ul = arb(i) / n_s
            uh = arb(i + 1) / n_s
            sl = 4 + 8 * ul
            sh = 4 + 8 * uh
            wv = eval_w0_bern_iv(bern_terms, ul, uh)
            if sh < vl:
                # Strictly below v_l: use exact monotone K1 (zero cancellation!).
                inner = arb(0)
                for j in range(n_z):
                    zl = arb(j) / n_z
                    zh = arb(j + 1) / n_z
                    tl = 4 * uh * (zl - 1)
                    th = 4 * ul * (zh - 1)
                    xt_l = (1 + 2 * tl / (vl - 4)).lower()
                    xt_h = (1 + 2 * th / (vh - 4)).upper()
                    P1 = legendre_P_exact_iv(J, xt_l, xt_h)
                    K1_l = (2 * vl + tl - 4) * (sl - T0_A) * (sl + tl - arb(8) / 3) / (
                        (vh - sl) * (vh - 4 + sh + th) * (vh - T0_A) * (vh - arb(8) / 3 + th))
                    K1_h = (2 * vh + th - 4) * (sh - T0_A) * (sh + th - arb(8) / 3) / (
                        (vl - sh) * (vl - 4 + sl + tl) * (vl - T0_A) * (vl - arb(8) / 3 + tl))
                    K1 = arb_interval(K1_l.lower().max(arb(0)), K1_h.upper())
                    K2_l = 2 * ((th - T0_A) ** 2) / ((vh - tl) * (vh - arb(8) / 3 + th) * (vh - T0_A))
                    K2_h = 2 * ((tl - T0_A) ** 2) / ((vl - th) * (vl - arb(8) / 3 + tl) * (vl - T0_A))
                    K2 = arb_interval(K2_l.lower().max(arb(0)), K2_h.upper())
                    inner += (zh - zl) * (P1 * K1 + P2 * K2)
                total += (sh - sl) * wv * inner
                continue
            q_hi = sum(
                (c * (uh ** p) * ((1 - ul) ** q)) if c >= 0 else (c * (ul ** p) * ((1 - uh) ** q))
                for c, p, q in q_terms
            ).upper()
            wv_over_vs = arb_interval(arb(0), (q_hi / 8).upper())
            inner = arb(0)
            for j in range(n_z):
                zl = arb(j) / n_z
                zh = arb(j + 1) / n_z
                tl = 4 * uh * (zl - 1)
                th = 4 * ul * (zh - 1)
                s_iv = arb_interval(sl, sh)
                t_iv = arb_interval(tl, th)
                xt_l = (1 + 2 * tl / (vl - 4)).lower()
                xt_h = (1 + 2 * th / (vh - 4)).upper()
                P1 = legendre_P_exact_iv(J, xt_l, xt_h)
                K1_rest = 1 / (v_iv - 4 + s_iv + t_iv) - 1 / (v_iv - T0_A) - 1 / (v_iv - arb(8) / 3 + t_iv)
                K2_l = 2 * ((th - T0_A) ** 2) / ((vh - tl) * (vh - arb(8) / 3 + th) * (vh - T0_A))
                K2_h = 2 * ((tl - T0_A) ** 2) / ((vl - th) * (vl - arb(8) / 3 + tl) * (vl - T0_A))
                K2 = arb_interval(K2_l.lower().max(arb(0)), K2_h.upper())
                inner += (zh - zl) * (P1 * (wv_over_vs + wv * K1_rest) + P2 * wv * K2)
            total += (sh - sl) * inner
        return total

    # Case vlf >= 4, vhf <= 12: scaled (v-4)^J Phi_J(v) with exact pole-free identity and exact P.V.!
    coeffs = legendre_P_coeffs(J)
    d_lo = (vl - 4).lower().max(arb(0))
    d_hi = (vh - 4).upper()
    total = arb(0)
    P2_s = legendre_P_scaled_exact_iv(J, v_iv, T0_A, d_lo, d_hi)
    for i in range(n_s):
        ul = arb(i) / n_s
        uh = arb(i + 1) / n_s
        sl = 4 + 8 * ul
        sh = 4 + 8 * uh
        s_iv = arb_interval(sl, sh)
        wv = eval_w0_bern_iv(bern_terms, ul, uh)
        inner = arb(0)
        for j in range(n_z):
            zl = arb(j) / n_z
            zh = arb(j + 1) / n_z
            tl = 4 * uh * (zl - 1)
            th = 4 * ul * (zh - 1)
            t_iv = arb_interval(tl, th)
            P1_s = legendre_P_scaled_exact_iv(J, v_iv, t_iv, d_lo, d_hi)
            # Use exact pole-free dq_s for J <= 6 (and near v - 8/3 + t = 0 for J >= 8);
            # for J >= 8 away from v - 8/3 + t = 0 (|denom| > 0.5), combine P1_s ONCE with K1_sm.
            denom_dq = v_iv - arb(8) / 3 + t_iv
            if J >= 8 and (denom_dq.lower() > arb("0.5") or denom_dq.upper() < arb("-0.5")):
                K1_sm = 1 / (v_iv - 4 + s_iv + t_iv) - 1 / (v_iv - T0_A) - 1 / denom_dq
                K2 = 2 * (t_iv - T0_A) ** 2 / ((v_iv - t_iv) * denom_dq * (v_iv - T0_A))
                inner += (zh - zl) * (P1_s * K1_sm + P2_s * K2)
            else:
                dq_s = dq_scaled_pos_iv(J, d_lo, d_hi, t_iv) if t_iv.upper() <= -d_hi else legendre_P_scaled_diff_arb(J, coeffs, v_iv, t_iv)
                inner += (zh - zl) * (
                    P1_s * (1 / (v_iv - 4 + s_iv + t_iv) - 1 / (v_iv - T0_A))
                    + P2_s * (1 / (v_iv - t_iv) - 2 / (v_iv - T0_A))
                    + dq_s
                )
        total += (sh - sl) * wv * inner

    # Zero-wrapping exact polynomial MVT for pv_poly(uv) and H_uv(uv)!
    if pv_cache is not None and J in pv_cache:
        p_pv_a, p_H_a, dpv_sup, dH_sup, p_pv_f, p_H_f = pv_cache[J]
    else:
        p_pv_f, p_H_f, dpv_sup, dH_sup = make_pv_and_H_polys(a_frac, J)
        p_pv_a = [arb_frac(x) for x in p_pv_f]
        p_H_a = [arb_frac(x) for x in p_H_f]
        if pv_cache is not None:
            pv_cache[J] = (p_pv_a, p_H_a, dpv_sup, dH_sup, p_pv_f, p_H_f)

    ul_v = (vlf - 4) / 8
    uh_v = (vhf - 4) / 8
    um_v = (ul_v + uh_v) / 2
    du_v = arb_frac((uh_v - ul_v) / 2)
    pv_m = eval_poly_arb(p_pv_a, arb_frac(um_v))
    pv_poly = arb_interval(pv_m.lower() - dpv_sup * du_v, pv_m.upper() + dpv_sup * du_v)
    H_m = eval_poly_arb(p_H_a, arb_frac(um_v))
    H_uv = arb_interval(H_m.lower() - dH_sup * du_v, H_m.upper() + dH_sup * du_v)

    if vlf > 4 and vhf < 12:
        log_lo = (arb_frac(vlf - 4) / arb_frac(12 - vlf)).log()
        log_hi = (arb_frac(vhf - 4) / arb_frac(12 - vhf)).log()
        log_term = H_uv * arb_interval(log_lo, log_hi)
    elif vlf == 4:
        d_hi = arb_frac(vhf - 4)
        assert vhf - 4 < Fraction(1, 5)
        uv_hi = d_hi / 8
        # Exact H(uv) = O(uv^{J+1}) since a_0 = 0! Use exact p_H_f[1:]!
        h_slope = sum(abs(arb_frac(p_H_f[m])) * (uv_hi ** (m - 1)) for m in range(1, len(p_H_f))).upper()
        mag1 = h_slope * uv_hi * (1 / d_hi).log()
        mag2 = h_slope * uv_hi * arb(8).log()
        log_term = arb_interval(-(mag1 + mag2), mag1 + mag2)
    else:
        assert vhf == 12 and (12 - vlf) < Fraction(1, 5)
        # Expand p_H_f(1 - t) in exact Fraction arithmetic (constant term is EXACTLY 0)!
        deg_H = len(p_H_f) - 1
        B_f = [Fraction(0)] * (deg_H + 1)
        for m in range(deg_H + 1):
            if p_H_f[m] == 0:
                continue
            for k in range(m + 1):
                B_f[k] += p_H_f[m] * math.comb(m, k) * ((-1) ** k)
        assert B_f[0] == 0
        e_hi = arb_frac(12 - vlf)
        t_hi = e_hi / 8
        b_slope = sum(abs(arb_frac(B_f[k])) * (t_hi ** (k - 1)) for k in range(1, len(B_f))).upper()
        mag1 = b_slope * t_hi * (1 / e_hi).log()
        mag2 = b_slope * t_hi * arb(8).log()
        log_term = arb_interval(-(mag1 + mag2), mag1 + mag2)
    return total - pv_poly + log_term


def phi_J_tbig_lower_arb(a_frac: list[Fraction], bern_terms: list[tuple[arb, int, int]],
                         w_inf: arb, dw_inf: arb, c_u_a: arb, J: int,
                         vlf: Fraction, vhf: Fraction, eps_a: arb,
                         n_s: int = 48, n_z: int = 48) -> arb:
    """Fast, zero-PV-cancellation certified lower bound on (v-4)^J Phi_J(v) for v in [4, 5.2].

    Avoids principal-value cancellation completely by keeping the strictly positive
    t < 8/3 - v_h region directly multiplied by d^J P_J(x_t), using the pole-free
    identity on the transition strip, and bounding the PV term on x_t in [-1, 1]
    by ((2 v_h - 8) ||w_0'||_inf + 2 c_u + ||w_0||_inf J(J+1)) d_hi^J.
    """
    assert J % 2 == 0 and J >= 2 and vhf <= Fraction(26, 5)
    vl, vh = arb_frac(vlf), arb_frac(vhf)
    v_iv = arb_interval(vl, vh)
    d_lo = (vl - 4).lower().max(arb(0))
    d_hi = (vh - 4).upper()
    P2_s = legendre_P_scaled_exact_iv(J, v_iv, T0_A, d_lo, d_hi)
    d_hi_J = (d_hi ** J).upper()
    total = arb(0)
    for i in range(n_s):
        ul = arb(i) / n_s
        uh = arb(i + 1) / n_s
        sl = 4 + 8 * ul
        sh = 4 + 8 * uh
        s_iv = arb_interval(sl, sh)
        wv = eval_w0_bern_iv(bern_terms, ul, uh)
        for j in range(n_z):
            zl = arb(j) / n_z
            zh = arb(j + 1) / n_z
            tl = 4 * uh * (zl - 1)
            th = 4 * ul * (zh - 1)
            t_iv = arb_interval(tl, th)
            cw = (sh - sl) * (zh - zl)
            if th < arb(8) / 3 - vh:
                # Strictly in {v - 8/3 + t < 0} => s >= 4 - 2t > 2v - 4/3 > v strictly, K_1 > 0, K_2 > 0, P_1 > 0, P_2 > 0!
                assert sl > vh
                P1_s = legendre_P_scaled_exact_iv(J, v_iv, t_iv, d_lo, d_hi)
                num_lo = (2 * vl + tl - 4) * (sl - T0_A) * (sl + tl - arb(8) / 3).lower().max(arb(0))
                den_hi = (sh - vl) * (vh - 4 + sh + th) * (vh - T0_A) * (arb(8) / 3 - vl - tl)
                K1_lo = (num_lo / den_hi).lower()
                # Here v - 8/3 + t < 0 strictly, so K_2 < 0 strictly; take its exact lower (most negative) bound.
                K2_neg_lo = (2 * ((T0_A - tl) ** 2) / ((vl - th) * (vh - arb(8) / 3 + th) * (vl - T0_A))).lower()
                total += cw * (wv.lower() * P1_s.lower() * K1_lo + wv.upper() * P2_s.upper() * K2_neg_lo).lower()
            elif tl >= arb(8) / 3 - vl + eps_a:
                # Strictly in E_+ => K_2 > 0 strictly!
                d_l_k = vl - arb(8) / 3 + tl
                d_h_k = vh - arb(8) / 3 + th
                K2_lo = (2 * ((T0_A - th) ** 2) / ((vh - tl) * d_h_k * (vh - T0_A))).lower()
                total += cw * (wv.lower() * P2_s.lower() * K2_lo).lower()
                K1_sm = 1 / (v_iv - 4 + s_iv + t_iv) - 1 / (v_iv - T0_A) - 1 / arb_interval(d_l_k, d_h_k)
                ksm_hi = abs(K1_sm).upper()
                if (vl + tl - 4) >= 0:
                    # Strictly x_t in [-1, 1]
                    total -= cw * (wv.upper() * ksm_hi * d_hi_J).upper()
                else:
                    # Could have x_t < -1 (where w_0/(s-v) <= min(w_hi/(sl-vh), c_u/4)!)
                    P1_hi = legendre_P_scaled_exact_iv(J, v_iv, t_iv, d_lo, d_hi).upper().max(d_hi_J)
                    w_over_sv = (wv.upper() / (sl - vh)).min(c_u_a / 4) if sl > vh else (c_u_a / 4)
                    total -= cw * ((w_over_sv + wv.upper() * ksm_hi) * P1_hi).upper()
            else:
                # Transition strip (contains or near v - 8/3 + t = 0): always s > 2v - 11/6 > v strictly!
                assert sl > vh
                # Exact pole-free identity: P_1 K_1 + P_2 K_2 = P_2 (K_1 + K_2) + (positive!)
                t_eff = tl.max(-(sl - 4) / 2)
                vm, hv = (vl + vh) / 2, (vh - vl) / 2
                val_m = 1 / (vm - sl) + 1 / (vm - 4 + sl + t_eff) + 1 / (vm - t_eff) - 3 / (vm - T0_A)
                dA = (3 / ((vl - T0_A) ** 2)).upper()
                dB = (1 / ((sl - vh) ** 2) + 1 / ((vl - 4 + sl + t_eff) ** 2) + 1 / ((vl - t_eff) ** 2)).upper()
                K12_lo = (val_m - hv * dA.max(dB)).lower()
                p2_eff = P2_s.lower() if K12_lo >= 0 else P2_s.upper()
                w_eff = wv.lower() if K12_lo >= 0 else wv.upper()
                total += cw * (w_eff * p2_eff * K12_lo).lower()
    # Subtract rigorous PV bound on x_t in [-1, 1] (since v_h <= 5.2 < 8, log_pv = 0 identically!)
    pv_bound = (((2 * vh - 8) * dw_inf + 2 * c_u_a + w_inf * arb(J * (J + 1))) * d_hi_J).upper()
    return total - pv_bound


def certify_all_v_all_J_positivity(label: str, a_frac: list[Fraction], a_arb: list[arb],
                                   bern_terms: list[tuple[arb, int, int]]) -> dict:
    """Prove bar_w_0(v) > 0 on (12, inf) and bar_w_J(v) > 0 on (4, inf) for ALL even J >= 2."""
    C0J, C1, C2 = exact_moments_w0(a_frac)
    C0J_a, C1_a, C2_a = arb_frac(C0J), arb_frac(C1), arb_frac(C2)
    ratio_C1C2 = C1_a / C2_a

    # --- CASE 0: J = 0, v in (12, inf) ---
    # Exact Jensen / strong-convexity bound: bar_w_0(v) >= (C0J / pi) / ((v-4/3)^2 (v-4)) > 0
    assert C0J > 0

    # --- CASE 1: v >= V0_HIGH = 4000, ALL even J >= 2 ---
    V0 = arb(V0_HIGH)
    # Exact rational brackets for (v-4/3)^3 K_1 / c_1(s,t) and (v-4/3)^3 K_2 / c_2(t) for v >= V0, s in [4,12], t in [-(s-4)/2,0]:
    #   (v-4/3)^3 K_1 / c_1 = (v-4/3)^2 (v + t/2 - 2) / ((v-s)(v-4+s+t)(v-8/3+t))
    #   (v-4/3)^3 K_2 / c_2 = (v-4/3)^2 / ((v-t)(v-8/3+t))
    # Factor out v^3 (resp. v^2) on v >= V0:
    k1_lo = ((1 - arb(4) / (3 * V0)) ** 2 * (1 - arb(4) / V0)) / ((1 - arb(4) / V0) * (1 + arb(8) / V0) * (1 - arb(8) / (3 * V0)))
    k1_hi = (1 - arb(2) / V0) / ((1 - arb(12) / V0) * arb(1) * (1 - arb(20) / (3 * V0)))
    k2_lo = ((1 - arb(4) / (3 * V0)) ** 2) / ((1 + arb(4) / V0) * (1 - arb(8) / (3 * V0)))
    k2_hi = arb(1) / (1 - arb(20) / (3 * V0))
    assert k1_lo > 0 and k2_lo > 0

    # 1a: tilde_lam = sqrt(J(J+1)/(v-4)) <= 0.4 => P_J(1-2yt) >= 1 - tilde_lam^2 |t| >= 1 - 0.16*4 = 0.36 > 0!
    # Also P_J(x_0) >= 1! So Phi_J(v) >= (0.36 k1_lo C1 + k2_lo C2) / (v-4/3)^3 > 0!
    c1a_lb = arb("0.36") * k1_lo * C1_a + k2_lo * C2_a
    assert c1a_lb > 0

    # 1b: tilde_lam >= 1.6 => since v >= 4000, M = J(J+1) >= 2.56*3996 > 10229 => J >= 100 => floor(J/2) >= 50.
    # For k <= 8 <= J/2: (J+k)!/(J-k)! >= (3/4 M)^k, so P_J(x_0) >= sum_{k=0}^8 (1.6^{2k})/(k!)^2!
    p_1b = arb(0)
    lam2_1b = arb("1.6") ** 2
    pk = arb(1)
    fk = arb(1)
    for k in range(9):
        if k > 0:
            pk *= lam2_1b
            fk *= arb(k * k)
        p_1b += pk / fk
    c1b_lb = p_1b * k2_lo * C2_a - k1_hi * C1_a
    assert c1b_lb > 0, f"Case 1b failed: {c1b_lb}"

    # 1c: 0.4 <= tilde_lam <= 1.6 on v >= V0 = 4000!
    # M = J(J+1) = tilde_lam^2 (v - 4) >= tilde_lam^2 * 3996.
    # Subdivide tilde_lam in [0.4, 1.6] into 48 subintervals.
    # On each subinterval L_iv, certify:
    #   int_4^{12} w_0(s) ds int_0^1 dz [ c1 k1_lo_hi * J0(2 L sqrt(|t|)) + c2 k2_lo_hi * I0(2 L sqrt(4/3)) ]
    #   - err_1 * k1_hi * C1 - err_2 * k2_hi * C2 > 0!
    n_s_b, n_z_b = 24, 24
    # Precompute exact cell integrals of w_0(s)*c1(s,t) and w_0(s)*c2(t) via box enclosure
    b_cells = []
    for i in range(n_s_b):
        ul = arb(i) / n_s_b
        uh = arb(i + 1) / n_s_b
        sl = 4 + 8 * ul
        sh = 4 + 8 * uh
        s_iv = arb_interval(sl, sh)
        ds = sh - sl
        wv = eval_w0_bern_iv(bern_terms, ul, uh)
        for j in range(n_z_b):
            zl = arb(j) / n_z_b
            zh = arb(j + 1) / n_z_b
            z_iv = arb_interval(zl, zh)
            dz = zh - zl
            t_iv = (s_iv - 4) * (z_iv - 1) / 2
            c1_iv = 2 * (s_iv - T0_A) * (s_iv + t_iv - arb(8) / 3)
            c2_iv = 2 * (t_iv - T0_A) ** 2
            tl = (4 * uh * (zl - 1)).lower()
            th = (4 * ul * (zh - 1)).upper().min(arb(0))
            b_cells.append((ds * dz * wv, c1_iv, c2_iv, arb_sqrt_nonneg(-th).lower(), arb_sqrt_nonneg(-tl).upper()))
    c1c_min = arb(10**9)
    n_lam = 48
    sqrt_4_3 = (arb(4) / 3).sqrt()
    for il in range(n_lam):
        ll = arb("0.4") + arb("1.2") * il / n_lam
        lh = arb("0.4") + arb("1.2") * (il + 1) / n_lam
        M_lo = (ll * ll * (V0 - 4)).lower()
        x1_hi = (4 * lh * lh).upper()
        x2_hi = (arb(4) / 3 * lh * lh).upper()
        err1 = bessel_err_bound(x1_hi, M_lo)
        err2 = bessel_err_bound(x2_hi, M_lo)
        i0_val = _i0_iv((2 * ll * sqrt_4_3).lower(), (2 * lh * sqrt_4_3).upper())
        val = arb(0)
        for wds, c1_iv, c2_iv, snt_l, snt_h in b_cells:
            j0_val = _j0_iv((2 * ll * snt_l).lower(), (2 * lh * snt_h).upper())
            k1_eff = k1_lo if j0_val.lower() >= 0 else (k1_hi if j0_val.upper() <= 0 else arb_interval(k1_lo, k1_hi))
            val += wds * (c1_iv * k1_eff * j0_val + c2_iv * k2_lo * i0_val)
        lb = (val - err1 * k1_hi * C1_a - err2 * k2_hi * C2_a).lower()
        assert lb > 0, f"Case 1c failed at lam=[{ll},{lh}]: lb={lb}"
        c1c_min = c1c_min.min(lb)

    # --- CASE 2: v in [12, V0_HIGH = 4000], ALL even J >= 2 ---
    # 2a: tilde_lam <= 0.4 => P_J(x_t) >= 0.36 > 0, K_1 > 0, K_2 > 0 => pointwise POSITIVE!
    # 2b: tilde_lam >= 2.0 => for v >= 12, J >= 2*sqrt(8) => J >= 6 => floor(J/2) >= 3 => P_J(x_0) >= 97/9!
    # Check k1_hi / k2_lo at v = 12? Wait: K_1 has 1/(v-s) blowing up at v = 12, s = 12, so use Case 2b only for v >= 20
    # (or compute exact I_1(v)/I_2(v) on v in [12, 4000])!
    # Actually at v >= 32: k1_hi(32)/k2_lo(32) * C1/C2: let's check at v = 28!
    # Better: compute exact I_1(v) = int_4^{12} w0 K1, I_2(v) = int_4^{12} w0 K2 on geometric v-slices from 12 to 4000,
    # find exact J_2(v) where P_J(x_0) > I_1(v)/I_2(v) using P_J(x_0) >= sum_{k=0}^{floor(J/2)} (3/4 M y)^k / (k!)^2!
    # And for finite even J with sqrt(J(J+1)/(vl-4)) > 0.4 and J < J_2(v), certify phi_J_direct_arb > 0!
    v_cur = arb(12)
    c2_checks = 0
    max_J2 = 0
    # For v in [200, 4000], use the Bessel comparison with actual M_lo = J(J+1) >= max(42, ll^2 (v_lo - 4))!
    # Actually check v in [12, 4000] directly via geometric slices!
    pv_cache: dict = {}
    v_edges = []
    vv = Fraction(12)
    while vv < V0_HIGH:
        # Step size: finer near 12 (where 1/(v-s) varies fast) and <= vv/16 for vv >= 200 (so Bessel J0 doesn't wrap)
        if vv < 14:
            vv_next = vv + Fraction(1, 2)
        elif vv < 24:
            vv_next = vv + Fraction(1)
        elif vv < 60:
            vv_next = vv + Fraction(4)
        elif vv < 200:
            vv_next = vv + Fraction(20)
        else:
            step = max(Fraction(20), Fraction(int(vv) // 16))
            vv_next = vv + step
        if vv_next > V0_HIGH:
            vv_next = Fraction(V0_HIGH)
        v_edges.append((vv, vv_next))
        vv = vv_next

    for vlf, vhf in v_edges:
        vl, vh = arb_frac(vlf), arb_frac(vhf)
        v_iv = arb_interval(vl, vh)
        # Compute I_2(v) lower bound and I_1(v) upper bound on v_iv (both K_1, K_2 > 0 for v >= 12!)
        I2_lo = arb(0)
        I1_hi = arb(0)
        if vlf > 12:
            for i in range(16):
                ul = arb(i) / 16
                uh = arb(i + 1) / 16
                sl = 4 + 8 * ul
                sh = 4 + 8 * uh
                wv = eval_w0_bern_iv(bern_terms, ul, uh)
                for j in range(8):
                    zl = arb(j) / 8
                    zh = arb(j + 1) / 8
                    tl = 4 * uh * (zl - 1)
                    th = 4 * ul * (zh - 1)
                    K1_h = (2 * vh + th - 4) * (sh - T0_A) * (sh + th - arb(8) / 3) / (
                        (vl - sh) * (vl - 4 + sl + tl) * (vl - T0_A) * (vl - arb(8) / 3 + tl)
                    )
                    K2_l = 2 * ((th - T0_A) ** 2) / ((vh - tl) * (vh - arb(8) / 3 + th) * (vh - T0_A))
                    I1_hi += (sh - sl) * (zh - zl) * wv.upper() * K1_h.upper()
                    I2_lo += (sh - sl) * (zh - zl) * wv.lower() * K2_l.lower().max(arb(0))
            assert I2_lo > 0, f"I2_lo <= 0 on [{vlf}, {vhf}]"
            ratio_12 = (I1_hi / I2_lo).upper()
        else:
            # vlf == 12: handled by the dedicated [12, 12.5] block below!
            continue
        # Find smallest even J_hi >= 2 such that P_{J}(x_0(v_hi)) > ratio_12 for ALL J >= J_hi!
        # (P_J(x) strictly increases in J for x > 1 by its all-positive series in (x-1)/2.)
        x0_lo = (1 + arb(8) / (3 * (vh - 4))).lower()
        J_hi = 2
        while True:
            if legendre_P_gt1_arb(J_hi, x0_lo).lower() > ratio_12:
                break
            J_hi += 2
            if J_hi > 600:
                raise RuntimeError(f"J_hi overflow on [{vlf}, {vhf}]: ratio_12={ratio_12}")
        max_J2 = max(max_J2, J_hi)
        # Lower limit of J: only need J such that tilde_lam > 0.4, i.e. J(J+1) > 0.16 * (vl - 4)!
        J_lo = 2
        while J_lo * (J_lo + 1) <= 0.16 * float(vlf - 4) and J_lo < J_hi:
            J_lo += 2
        # For large v slices (vlf >= 200), use Bessel comparison for any J with J(J+1) >= 0.16*(vl-4) and J < J_hi!
        if vlf >= 200:
            k1l = ((1 - arb(4) / (3 * vl)) ** 2 * (1 - arb(4) / vl)) / ((1 - arb(4) / vl) * (1 + arb(8) / vl) * (1 - arb(8) / (3 * vl)))
            k1h = ((1 - arb(4) / (3 * vh)) ** 2 * (1 - arb(2) / vh)) / ((1 - arb(12) / vl) * arb(1) * (1 - arb(20) / (3 * vl)))
            k2l = ((1 - arb(4) / (3 * vl)) ** 2) / ((1 + arb(4) / vl) * (1 - arb(8) / (3 * vl)))
            k2h = ((1 - arb(4) / (3 * vh)) ** 2) / (arb(1) * (1 - arb(20) / (3 * vl)))
            for J in range(J_lo, J_hi, 2):
                M = arb(J * (J + 1))
                ll = (M / (vh - 4)).sqrt().lower()
                lh = (M / (vl - 4)).sqrt().upper()
                if ll >= arb("1.8"):
                    if legendre_P_gt1_arb(J, x0_lo).lower() > ratio_12:
                        c2_checks += 1
                        continue
                # Try Bessel bound first (fast!), else direct arb check!
                if J >= 16:
                    err1 = bessel_err_bound((4 * lh * lh).upper(), M)
                    err2 = bessel_err_bound((arb(4) / 3 * lh * lh).upper(), M)
                    i0_val = _i0_iv((2 * ll * sqrt_4_3).lower(), (2 * lh * sqrt_4_3).upper())
                    val = arb(0)
                    for wds, c1_iv, c2_iv, snt_l, snt_h in b_cells:
                        j0_val = _j0_iv((2 * ll * snt_l).lower(), (2 * lh * snt_h).upper())
                        k1_eff = k1l if j0_val.lower() >= 0 else (k1h if j0_val.upper() <= 0 else arb_interval(k1l, k1h))
                        val += wds * (c1_iv * k1_eff * j0_val + c2_iv * k2l * i0_val)
                    if (val - err1 * k1h * C1_a - err2 * k2h * C2_a).lower() > 0:
                        c2_checks += 1
                        continue
                # Fallback: direct arb evaluation with adaptive subdivision in v if needed
                stack = [(vlf, vhf)]
                while stack:
                    a_, b_ = stack.pop()
                    ns_ = 32 if (b_ - a_) > Fraction(1, 2) else 64
                    nz_ = 16 if (b_ - a_) > Fraction(1, 2) else 24
                    lb = phi_J_direct_arb(a_frac, a_arb, bern_terms, J, a_, b_, n_s=ns_, n_z=nz_, pv_cache=pv_cache).lower()
                    if lb > 0:
                        c2_checks += 1
                    else:
                        assert b_ - a_ > Fraction(1, 1024), f"Case 2 failed at J={J}, v=[{float(a_)},{float(b_)}], lb={lb}"
                        mid = (a_ + b_) / 2
                        stack.append((a_, mid))
                        stack.append((mid, b_))
        else:
            # v in [12.5, 200]: direct arb check with adaptive subdivision in v
            for J in range(J_lo, J_hi, 2):
                stack = [(vlf, vhf)]
                while stack:
                    a_, b_ = stack.pop()
                    w_ab = b_ - a_
                    ns_ = 32 if w_ab >= Fraction(1, 2) else (64 if w_ab >= Fraction(1, 8) else 96)
                    nz_ = 16 if w_ab >= Fraction(1, 2) else (24 if w_ab >= Fraction(1, 8) else 32)
                    lb = phi_J_direct_arb(a_frac, a_arb, bern_terms, J, a_, b_, n_s=ns_, n_z=nz_, pv_cache=pv_cache).lower()
                    if lb > 0:
                        c2_checks += 1
                    else:
                        assert b_ - a_ > Fraction(1, 2048), f"Case 2 failed at J={J}, v=[{float(a_)},{float(b_)}], lb={lb}"
                        mid = (a_ + b_) / 2
                        stack.append((a_, mid))
                        stack.append((mid, b_))

    # --- CASE 3: v in (4, 12.5], ALL even J >= 2 ---
    # 3a: On (4, 12], use exact E_+/E_- partition with eps = 1/4!
    #     For J >= J3(v_slice), prove Phi_J(v) / P_J(x_0) > 0 unconditionally for ALL even J >= J3!
    #     (Using elementary Laplace integral bounds:
    #        P_J(cosh alpha) / P_J(cosh theta) <= (pi / phi_0) exp(-J (theta - alpha)/2),
    #        1 / P_J(x_0) <= 3 / (x_0/2 + sqrt(x_0^2-1)/4 + x_0/2)^J = 3 / (x_0 + sqrt(x_0^2-1)/2)^J.)
    eps_a = arb_frac(EPS_SPLIT)
    w_inf, dw_inf = exact_w0_sup_and_dsup(a_frac)
    c_u_a = arb_frac(max(abs(x) for x in power_to_bernstein(a_frac[1:])))
    c3_edges = []
    vv = Fraction(4)
    while vv < 12:
        if vv < 7:
            vv_n = vv + Fraction(1, 10)
        elif vv < Fraction(23, 2):
            vv_n = vv + Fraction(1, 2)
        else:
            vv_n = vv + Fraction(1, 10)
        c3_edges.append((vv, min(vv_n, Fraction(12))))
        vv = vv_n
    max_J3 = 0
    c3_checks = 0
    for vlf, vhf in c3_edges:
        vl, vh = arb_frac(vlf), arb_frac(vhf)
        vm, hv = (vl + vh) / 2, (vh - vl) / 2
        v_iv = arb_interval(vl, vh)
        if vhf <= Fraction(26, 5):
            # Case 3-low (v in [4, 5.2]): use the strictly positive t <= t_big region inside {v - 8/3 + t < 0}
            # with beta = 0.80 Laplace ratio bound and uniform w_0(s)/(s-v) <= c_u/4!
            tb_f = Fraction(-12, 5) if vhf <= Fraction(21, 5) else (
                Fraction(-13, 5) if vhf <= Fraction(22, 5) else (
                    Fraction(-14, 5) if vhf <= Fraction(24, 5) else Fraction(-3)
                )
            )
            tb = arb_frac(tb_f)
            assert vh - arb(8) / 3 + tb < 0
            L_big, M_neg, M_mid, M_osc = arb(0), arb(0), arb(0), arb(0)
            n_s3, n_z3 = 48, 48
            for i in range(n_s3):
                ul = arb(i) / n_s3
                uh = arb(i + 1) / n_s3
                sl = 4 + 8 * ul
                sh = 4 + 8 * uh
                s_iv = arb_interval(sl, sh)
                wv = eval_w0_bern_iv(bern_terms, ul, uh)
                for j in range(n_z3):
                    zl = arb(j) / n_z3
                    zh = arb(j + 1) / n_z3
                    tl = 4 * uh * (zl - 1)
                    th = 4 * ul * (zh - 1)
                    t_iv = arb_interval(tl, th)
                    cw = (sh - sl) * (zh - zl)
                    if th <= tb:
                        assert sl > vh
                        # P_1 K_1 + P_2 K_2 = P_2 (K_1 + K_2) + dq_s * factor; here K_1 > 0, K_2 < 0,
                        # and since P_1(x_t) > P_2(x_0) on {v - 8/3 + t < 0}, we keep (K_1 - |K_2|)?
                        # Wait: K_2 < 0 can be bounded by |K_2| * P_2 (added to M_mid!), while K_1 * P_1 goes into L_big!
                        num_lo = (2 * vl + tl - 4) * (sl - T0_A) * (sl + tl - arb(8) / 3).lower().max(arb(0))
                        den_hi = (sh - vl) * (vh - 4 + sh + th) * (vh - T0_A) * (arb(8) / 3 - vl - tl)
                        L_big += cw * wv.lower() * (num_lo / den_hi).lower()
                        K2_abs_hi = (2 * ((T0_A - tl) ** 2) / ((vl - th) * (arb(8) / 3 - vh - th) * (vl - T0_A))).upper()
                        M_mid += cw * wv.upper() * K2_abs_hi
                    elif tl >= arb(8) / 3 - vl + eps_a:
                        d_l_k = vl - arb(8) / 3 + tl
                        d_h_k = vh - arb(8) / 3 + th
                        K1_sm = 1 / (v_iv - 4 + s_iv + t_iv) - 1 / (v_iv - T0_A) - 1 / arb_interval(d_l_k, d_h_k)
                        M_osc += cw * (wv * abs(K1_sm)).upper()
                        if (vl + tl - 4) < 0:
                            w_over_sv = (wv.upper() / (sl - vh)).min(c_u_a / 4) if sl > vh else (c_u_a / 4)
                            M_neg += cw * (w_over_sv + (wv * abs(K1_sm)).upper())
                    elif th < arb(8) / 3 - vh:
                        # Still in {v - 8/3 + t < 0}: K_1 P_1 >= 0 (drop!), K_2 P_2 < 0 (put in M_mid!).
                        K2_abs_hi = (2 * ((T0_A - tl) ** 2) / ((vl - th) * (arb(8) / 3 - vh - th) * (vl - T0_A))).upper()
                        M_mid += cw * wv.upper() * K2_abs_hi
                    else:
                        # Transition strip around v - 8/3 + t = 0: pole-free identity P_1 K_1 + P_2 K_2 >= P_2 (K_1 + K_2)
                        assert sl > vh
                        t_eff = tl.max(-(sl - 4) / 2)
                        val_m = 1 / (vm - sl) + 1 / (vm - 4 + sl + t_eff) + 1 / (vm - t_eff) - 3 / (vm - T0_A)
                        dA = (3 / ((vl - T0_A) ** 2)).upper()
                        dB = (1 / ((sl - vh) ** 2) + 1 / ((vl - 4 + sl + t_eff) ** 2) + 1 / ((vl - t_eff) ** 2)).upper()
                        K12_lo = (val_m - hv * dA.max(dB)).lower()
                        if K12_lo < 0:
                            M_mid += cw * wv.upper() * (-K12_lo)
            assert L_big > 0
            d_hi = vh - 4
            w_big = (-tb - d_hi).lower()
            w_pos = (arb(4) / 3 - eps_a).upper()
            w_mid = arb(4) / 3  # since w_pos = 4/3 - eps < 4/3
            assert w_big > w_mid
            Xb = 1 + 2 * w_big / d_hi
            Xp = 1 + 2 * w_pos / d_hi
            Xm = 1 + 2 * w_mid / d_hi
            eb = Xb + (Xb * Xb - 1).sqrt()
            ep = Xp + (Xp * Xp - 1).sqrt()
            em = Xm + (Xm * Xm - 1).sqrt()
            g_p = (ep / eb).max(w_pos / w_big).upper()
            g_m = (em / eb).max(w_mid / w_big).upper()
            beta = arb("0.80")
            rho_p = (g_p ** beta).upper()
            rho_m = (g_m ** beta).upper()
            phi0_p = (2 * (g_p ** (1 - beta)) - 1).acos().lower()
            phi0_m = (2 * (g_m ** (1 - beta)) - 1).acos().lower()
            qb = (Xb + (Xb * Xb - 1).sqrt() / 2).lower()
            J3 = 4
            while True:
                b_neg = (PI_A / phi0_p) * M_neg * (rho_p ** J3)
                b_mid = (PI_A / phi0_m) * M_mid * (rho_m ** J3)
                b_osc = 3 * (M_osc + (2 * vh - 8) * dw_inf + 2 * c_u_a) / (qb ** J3) + 3 * w_inf * arb(J3 * (J3 + 1)) / (qb ** J3)
                if (L_big - b_neg - b_mid - b_osc).lower() > 0:
                    if arb((J3 + 2) * (J3 + 3)) / arb(J3 * (J3 + 1)) <= qb * qb:
                        break
                J3 += 2
                if J3 > 200:
                    raise RuntimeError(f"Case 3-low J3 overflow on [{vlf}, {vhf}]: L={L_big}, neg={M_neg}, mid={M_mid}, rho_p={rho_p}, rho_m={rho_m}")
            max_J3 = max(max_J3, J3)
            for J in range(2, J3, 2):
                stack = [(vlf, vhf)]
                while stack:
                    a_, b_ = stack.pop()
                    lb = phi_J_tbig_lower_arb(a_frac, bern_terms, w_inf, dw_inf, c_u_a, J, a_, b_, eps_a, n_s=48, n_z=48).lower()
                    if lb > 0:
                        c3_checks += 1
                        continue
                    ns_d = 48 if J <= 4 else 96
                    nz_d = 32 if J <= 4 else 64
                    lb_d = phi_J_direct_arb(a_frac, a_arb, bern_terms, J, a_, b_, n_s=ns_d, n_z=nz_d, pv_cache=pv_cache).lower()
                    if lb_d > 0:
                        c3_checks += 1
                    else:
                        assert b_ - a_ > Fraction(1, 2048), f"Case 3-low failed at J={J}, v=[{float(a_)},{float(b_)}], tbig={lb}, direct={lb_d}"
                        mid = (a_ + b_) / 2
                        stack.append((a_, mid))
                        stack.append((mid, b_))
            continue

        # Case 3-mid (v in [5.2, 12]): E_+ / E_- partition with L_eps > 0 and exact monotone K12!
        n_s3, n_z3 = (48, 48) if vlf < 7 else (32, 32)
        L_lo = arb(0)
        M_osc_hi = arb(0)
        M_neg_hi = arb(0)
        neg_cells = []
        for i in range(n_s3):
            ul = arb(i) / n_s3
            uh = arb(i + 1) / n_s3
            sl = 4 + 8 * ul
            sh = 4 + 8 * uh
            s_iv = arb_interval(sl, sh)
            ds = sh - sl
            wv = eval_w0_bern_iv(bern_terms, ul, uh)
            for j in range(n_z3):
                zl = arb(j) / n_z3
                zh = arb(j + 1) / n_z3
                z_iv = arb_interval(zl, zh)
                dz = zh - zl
                tl = 4 * uh * (zl - 1)
                th = 4 * ul * (zh - 1)
                t_iv = arb_interval(tl, th)
                d_lo = vl - arb(8) / 3 + tl
                d_hi = vh - arb(8) / 3 + th
                d_iv = arb_interval(d_lo, d_hi)
                cell_w = ds * dz
                if d_hi < eps_a:
                    assert sl > vh
                    t_eff = tl.max(-(sl - 4) / 2)
                    val_m = 1 / (vm - sl) + 1 / (vm - 4 + sl + t_eff) + 1 / (vm - t_eff) - 3 / (vm - T0_A)
                    dA = (3 / ((vl - T0_A) ** 2)).upper()
                    dB = (1 / ((sl - vh) ** 2) + 1 / ((vl - 4 + sl + t_eff) ** 2) + 1 / ((vl - t_eff) ** 2)).upper()
                    K12_lo = (val_m - hv * dA.max(dB)).lower()
                    L_lo += cell_w * (wv * K12_lo).lower()
                elif d_lo >= eps_a:
                    K2_lo = (2 * ((T0_A - th) ** 2) / ((vh - tl) * (vh - arb(8) / 3 + th) * (vh - T0_A))).lower()
                    L_lo += cell_w * (wv * K2_lo).lower()
                    K1_sm = 1 / (v_iv - 4 + s_iv + t_iv) - 1 / (v_iv - T0_A) - 1 / d_iv
                    ksm_hi = (wv * abs(K1_sm)).upper()
                    M_osc_hi += cell_w * ksm_hi
                    if (vl + tl - 4) < 0:
                        w_over_sv = (wv.upper() / (sl - vh)).min(c_u_a / 4) if sl > vh else (c_u_a / 4)
                        wt_neg = (cell_w * (w_over_sv + ksm_hi)).upper()
                        M_neg_hi += wt_neg
                        # Upper bound on |x_t| on this cell (restricted to E_+ and x_t < -1)
                        x_cell_hi = ((1 + 2 * (-tl) / (vl - 4)) - 2).min(1 + 2 * (arb(4) / 3 - eps_a) / (vl - 4)).upper()
                        # Wait: -x_t = -1 - 2t/(v-4) = 1 + 2(-t - d)/d <= 1 + 2(-tl - (vl-4))/(vl-4)!
                        neg_cells.append((wt_neg, x_cell_hi.max(arb(1))))
                else:
                    assert sl > vh
                    t_eff = tl.max(-(sl - 4) / 2)
                    val_m = 1 / (vm - sl) + 1 / (vm - 4 + sl + t_eff) + 1 / (vm - t_eff) - 3 / (vm - T0_A)
                    dA = (3 / ((vl - T0_A) ** 2)).upper()
                    dB = (1 / ((sl - vh) ** 2) + 1 / ((vl - 4 + sl + t_eff) ** 2) + 1 / ((vl - t_eff) ** 2)).upper()
                    K12_lo = (val_m - hv * dA.max(dB)).lower()
                    d_pos_hi = d_hi.max(eps_a)
                    K2_lo = (2 * ((T0_A - th) ** 2) / ((vh - tl) * (vh - arb(8) / 3 + th) * (vh - T0_A))).lower()
                    L_lo += cell_w * (wv * K12_lo.min(K2_lo)).lower()
                    d_pos = arb_interval(eps_a, d_pos_hi)
                    K1_sm = 1 / (v_iv - 4 + s_iv + t_iv) - 1 / (v_iv - T0_A) - 1 / d_pos
                    ksm_hi = (wv * abs(K1_sm)).upper()
                    M_osc_hi += cell_w * ksm_hi
                    if (vl + tl - 4) < 0:
                        w_over_sv = (wv.upper() / (sl - vh)).min(c_u_a / 4) if sl > vh else (c_u_a / 4)
                        wt_neg = (cell_w * (w_over_sv + ksm_hi)).upper()
                        M_neg_hi += wt_neg
                        x_cell_hi = ((1 + 2 * (-tl) / (vl - 4)) - 2).min(1 + 2 * (arb(4) / 3 - eps_a) / (vl - 4)).upper()
                        neg_cells.append((wt_neg, x_cell_hi.max(arb(1))))
        assert L_lo > 0, f"L_lo <= 0 on [{vlf}, {vhf}]: {L_lo}"
        # Add rigorous bound on the PV term on s in [4, v_hi_cut], where v_hi_cut = min(12, 2*v - 4)
        # On [4, v_hi_cut], x_t in [-1, 1], so |P1_avg| <= 1 and |d/ds P1_avg| <= J(J+1)/(2(v-4)).
        # Note: w0(v) * ln((v-4)/(v_hi_cut - v)):
        #   For v in (4, 8): v_hi_cut = 2v - 4, so (v-4)/(v_hi_cut - v) = (v-4)/(v-4) = 1 => ln(1) = 0!!
        #   OH WHAT A GIFT! For v in (4, 8), ln((v-4)/(2v-4-v)) = ln(1) = 0 IDENTICALLY!
        #   And for v in [8, 12], v_hi_cut = 12, so |w0(v) ln((v-4)/(12-v))| <= max(|w0(v) ln(v-4)|, |w0(v) ln(12-v)|)!
        if vhf <= 8:
            log_pv_hi = arb(0)
            # (v_hi_cut - 4)/(2(v-4)) = 2(v-4)/(2(v-4)) = 1!
            M_pv_hi = w_inf
            # Tail s in [2v-4, 12] for x_t in [-1, 1]: 1/(s-v) <= 1/(v-4), int w0 ds <= 1/2
            # Wait: for v -> 4+, 1/(v-4) blows up, but w_0(s) = O(s-4) OR we note M_osc_tail <= 1/(2(vl-4)) for vlf > 4;
            # on [4, 4.1], the cell s in [2v-4, 12] has x_t >= -1 only if s <= 2v-4! So for s in [2v-4, 12], x_t < -1 ALWAYS!
            # WAIT: for ALL s > 2v-4, x_t < -1 ALWAYS (at z = 0, t = -(s-4)/2 < -(v-4) => x_t < -1)!
            # Actually for z close to 1, x_t >= -1! So bound 1/(s-v) for s in [2v-4, 12] by 1/(v-4),
            # multiplied by (v-4) from 1/P_J(x_0) <= 3 / (1 + 4/(3(v-4)))^J <= 3 (v-4)^J!
            # So for vlf == 4, we absorb the single factor 1/(v-4) into 1/P_J(x_0) <= 3 (3/4)^J (v-4)^J (valid for ALL J >= 2)!
        else:
            # v in [8, 12]: v_hi_cut = 12, (v_hi_cut - 4) = 8, so M_pv_hi = 4 w_inf / (vl - 4) <= w_inf!
            M_pv_hi = (4 * w_inf / (vl - 4)).upper()
            # Bound |w_0(v) ln((v-4)/(12-v))| on [vl, vh] using w_0(12) = 0 -> w_0(v) <= c_1mu * (12-v)/8
            # and ln(v-4) in [ln 4, ln 8], while |(12-v) ln(12-v)| <= max(e^{-1}, (12-vl) |ln(12-vl)|)!
            # Compute c_1mu = sum |b_j|
            d_w = len(a_frac) - 1
            b_frac = [Fraction(0)] * (d_w + 1)
            for j_, aj in enumerate(a_frac):
                for m_ in range(j_ + 1):
                    b_frac[m_] += aj * math.comb(j_, m_) * ((-1) ** m_)
            assert b_frac[0] == 0
            c_1mu_a = arb_frac(sum(abs(bj) for bj in b_frac[1:]))
            t_max = (12 - vl).upper()
            t_ln_t = (t_max * abs(t_max.log())).max(arb(1) / arb(1).exp())
            if vhf < 12:
                t_min = (12 - vh).lower()
                t_ln_t = (t_max * abs(t_max.log())).max(t_min * abs(t_min.log()))
                if t_min < arb(1) / arb(1).exp() < t_max:
                    t_ln_t = t_ln_t.max(arb(1) / arb(1).exp())
            log_pv_hi = (w_inf * (vh - 4).log() + (c_1mu_a / 8) * t_ln_t).upper()
        assert vhf <= 8 or vlf >= 8
        M_osc_hi += ((vh.min(arb(8)) * 2 - 8) if vhf <= 8 else arb(8)) * dw_inf + log_pv_hi
        # Extra tail bound for s in [2v-4, 12] when v < 8:
        has_tail_inv = (vhf <= 8)
        if has_tail_inv:
            tail_len = (arb(16) - 2 * vl).upper().max(arb(0))
            M_osc_hi += (tail_len * c_u_a / 4).upper().min(arb("0.5") / (vl - 4))
        # Compute uniform upper bound on P_J(X_+)/P_J(x_0) and 1/P_J(x_0) on [vl, vh]:
        #   If M_neg_hi == 0 (true whenever vl >= 20/3 - 2 eps = 6.167, or actually checked above):
        #   For x_0 >= x0_lo = 1 + 8/(3(vh-4)):
        #     P_J(x_0) >= (1/3) * q_0^J,  where q_0 = x0_lo + sqrt(x0_lo^2 - 1)/2 (taking phi_0 = pi/3).
        x0_lo = (1 + arb(8) / (3 * (vh - 4))).lower()
        q0 = (x0_lo + (x0_lo * x0_lo - 1).sqrt() / 2).lower()
        # For ratio P_J(X_+)/P_J(x_0) when M_neg_hi > 0:
        #   Remember X_+ / x_0 = (v - 4 + 8/3 - 2 eps)/(v - 4 + 8/3) <= r_max = (vh - 4 + 8/3 - 2 eps)/(vh - 4 + 8/3)!
        #   In fact, e^{theta_0} = x_0 + sqrt(x_0^2 - 1), e^{alpha} = X_+ + sqrt(X_+^2 - 1).
        #   Let g(y) = (1 + r y + sqrt((1+ry)^2 - 1)) / (1 + y + sqrt((1+y)^2 - 1)) where y = 8/(3(v-4)) >= y_lo = 8/(3(vh-4)), r = 1 - 3 eps/4.
        #   As y decreases (v increases), g(y) INCREASES toward 1! Check at y_lo:
        r_fac = 1 - 3 * eps_a / 4
        if M_neg_hi > 0:
            y_lo = (arb(8) / (3 * (vh - 4))).lower()
            if (1 + r_fac * y_lo) > arb(1):
                Xp_lo = 1 + r_fac * y_lo
                x0_check = 1 + y_lo
                ea = Xp_lo + (Xp_lo * Xp_lo - 1).sqrt()
                et = x0_check + (x0_check * x0_check - 1).sqrt()
                # Check: e^{alpha} / e^{theta} = g(y) is strictly increasing in v for v in (4, 12]!
                # Choose phi_0 so cosh(theta) + sinh(theta) cos(phi_0) = sqrt(ea * et) (for ALL v in [vl, vh],
                # ratio (ea/sqrt(ea*et)) = sqrt(ea/et) <= rho_hi = sqrt(ea/et) evaluated at vh!
                # And cos(phi_0) = (sqrt(ea*et) - x0)/(sqrt(x0^2-1)) — check upper bound at y = y_lo (largest cos_phi0)
                # AND at y -> inf (cos_phi0 -> 2 sqrt(r_fac) - 1)!
                # Elementary 1-line upper bound valid for ALL y >= y_lo (no monotonicity of cos_phi needed!):
                #   cos_phi_0(y) = 1 - 2(1-s)/(1-u) < 2s - 1 <= 2 s(y_lo) - 1, where s(y) = sqrt(ea/et) decreases in y!
                g0_hi = (ea / et).sqrt().upper()
                g0_raw = (ea / et).max(r_fac).upper()
                beta_m = arb("0.80")
                rho_hi = (g0_raw ** beta_m).upper()
                cos_phi_hi = (2 * (g0_raw ** (1 - beta_m)) - 1).upper()
                assert cos_phi_hi < arb(1), f"cos_phi_hi >= 1: {cos_phi_hi}"
                phi0_lo = cos_phi_hi.acos().lower()
            else:
                rho_hi = arb(0)
                phi0_lo = arb(1)
        else:
            rho_hi = arb(0)
            phi0_lo = arb(1)
        # Find smallest even J3 >= 4 such that our monotone upper bound < L_lo!
        # Note: if vlf == 4 (so has_tail_inv and vlf == 4), for the tail term 0.5/(v-4) * (1/P_J(x_0)):
        #   Since x_0 = 1 + 8/(3d), q0(d) = 1 + 8/(3d) + sqrt(...)/2 >= 4/(3d) + 2/(3d) = 2/d!
        #   Wait: check sqrt(x0^2-1) = sqrt(16/(3d) + 64/(9d^2)) >= 8/(3d), so q0 >= 1 + 8/(3d) + 4/(3d) = 1 + 4/d > 4/d!
        #   So (1/P_J(x_0)) * (0.5/(v-4)) <= 3 * (d/4)^J * (0.5/d) = 1.5 * (d/4)^{J-1} / 4 <= 1.5 / (4 * 40^{J-1}) (since d <= 0.1)!
        #   Check monotonicity: strictly decreasing in J for ALL J >= 2!
        J3 = 4
        while True:
            osc_b = 3 * M_osc_hi / (q0 ** J3)
            pv_b = 3 * M_pv_hi * arb(J3 * (J3 + 1)) / (q0 ** J3)
            if has_tail_inv and vlf == 4:
                # d <= 0.1 => 4/d >= 40, so q0 >= 1 + 4/d >= 41; extra 0.5/d <= 0.5 * 0.1^{J3-1} / 4^{J3} * 3
                d_hi = (vh - 4).upper()
                tail_b = arb("1.5") * (d_hi ** (J3 - 1)) / (arb(4) ** J3)
                osc_b += tail_b
            neg_b = (PI_A / phi0_lo) * M_neg_hi * (rho_hi ** J3) if M_neg_hi > 0 else arb(0)
            if (L_lo - osc_b - pv_b - neg_b).lower() > 0:
                # Also verify J3*(J3+1)/q0^J3 is decreasing for all J >= J3:
                # ratio (J+2)(J+3)/(J(J+1)) <= q0^2!
                if arb((J3 + 2) * (J3 + 3)) / arb(J3 * (J3 + 1)) <= q0 * q0:
                    break
            J3 += 2
            if J3 > 200:
                raise RuntimeError(f"J3 overflow on [{vlf}, {vhf}]: L={L_lo}, osc={M_osc_hi}, neg={M_neg_hi}, q0={q0}, rho={rho_hi}")
        max_J3 = max(max_J3, J3)
        # Verify finite even J in [2, J3 - 2]: fast exact P_J-ratio bound first (passes J>=8 in 0.2ms!),
        # then direct scaled (v-4)^J Phi_J(v) > 0 for remaining small J!
        for J in range(2, J3, 2):
            p0_lo = legendre_P_gt1_arb(J, x0_lo).lower()
            neg_exact = sum((wt_n * legendre_P_gt1_arb(J, xc_h).upper() for wt_n, xc_h in neg_cells), arb(0))
            if (L_lo - (neg_exact + M_osc_hi + M_pv_hi * arb(J * (J + 1))) / p0_lo).lower() > 0:
                c3_checks += 1
                continue
            stack = [(vlf, vhf)]
            while stack:
                a_, b_ = stack.pop()
                w_ab = b_ - a_
                if J <= 4:
                    ns_, nz_ = (32, 24) if w_ab >= Fraction(1, 10) else (64, 32)
                elif J == 6:
                    ns_, nz_ = (48, 32) if w_ab >= Fraction(1, 20) else (64, 48)
                else:
                    ns_, nz_ = (64, 48) if w_ab >= Fraction(1, 40) else (96, 64)
                lb = phi_J_direct_arb(a_frac, a_arb, bern_terms, J, a_, b_, n_s=ns_, n_z=nz_, pv_cache=pv_cache).lower()
                if lb > 0:
                    c3_checks += 1
                else:
                    lb2 = phi_J_direct_arb(a_frac, a_arb, bern_terms, J, a_, b_, n_s=min(256, ns_ * 2), n_z=min(128, nz_ * 2), pv_cache=pv_cache).lower()
                    if lb2 > 0:
                        c3_checks += 1
                    else:
                        assert b_ - a_ > Fraction(1, 4096), f"Case 3 failed at J={J}, v=[{float(a_)},{float(b_)}], lb={lb2}"
                        mid = (a_ + b_) / 2
                        stack.append((a_, mid))
                        stack.append((mid, b_))

    # Also cover the skipped Case 2 slice [12, 12.5]:
    vlf, vhf = Fraction(12), Fraction(25, 2)
    vl, vh = arb_frac(vlf), arb_frac(vhf)
    v_iv = arb_interval(vl, vh)
    # On [12, 12.5], since w0(12)=0, use scaled phi_J_direct for J up to J_hi_12, and Bessel/P_J bound above!
    # Wait: compute I_1(v) upper bound on [12, 12.5] using exact PV subtraction? No, for v >= 12, w0(s)/(v-s) <= c_1mu*(12-s)/(8*(12-s)) = c_1mu/8!
    d_w = len(a_frac) - 1
    b_frac = [Fraction(0)] * (d_w + 1)
    for j_, aj in enumerate(a_frac):
        for m_ in range(j_ + 1):
            b_frac[m_] += aj * math.comb(j_, m_) * ((-1) ** m_)
    assert b_frac[0] == 0
    c_1mu_a = arb_frac(sum(abs(bj) for bj in b_frac[1:]))
    I1_hi = arb(0)
    I2_lo = arb(0)
    for i in range(16):
        ul = arb(i) / 16
        uh = arb(i + 1) / 16
        sl = 4 + 8 * ul
        sh = 4 + 8 * uh
        wv = eval_w0_bern_iv(bern_terms, ul, uh)
        # w_0(s) / (v - s) <= c_1mu * (12 - s) / (8 * (12 - s)) = c_1mu / 8 for ALL v >= 12, s in [4, 12)!
        for j in range(8):
            zl = arb(j) / 8
            zh = arb(j + 1) / 8
            tl = 4 * uh * (zl - 1)
            th = 4 * ul * (zh - 1)
            K1_f_hi = (2 * vh + th - 4) * (sh - T0_A) * (sh + th - arb(8) / 3) / (
                (vl - 4 + sl + tl) * (vl - T0_A) * (vl - arb(8) / 3 + tl)
            )
            K2_lo = 2 * ((th - T0_A) ** 2) / ((vh - tl) * (vh - arb(8) / 3 + th) * (vh - T0_A))
            I1_hi += (sh - sl) * (zh - zl) * (c_1mu_a / 8) * K1_f_hi.upper()
            I2_lo += (sh - sl) * (zh - zl) * wv.lower() * K2_lo.lower().max(arb(0))
    ratio_12 = (I1_hi / I2_lo).upper()
    x0_lo = (1 + arb(8) / (3 * (vh - 4))).lower()
    J_hi_12 = 2
    while legendre_P_gt1_arb(J_hi_12, x0_lo).lower() <= ratio_12:
        J_hi_12 += 2
    for J in range(2, J_hi_12, 2):
        # Split [12, 12.5] into two halves [12, 12.25] and [12.25, 12.5] (12.25 > 12 uses pole-free path!)
        for a_, b_ in [(Fraction(12), Fraction(49, 4)), (Fraction(49, 4), Fraction(25, 2))]:
            stack = [(a_, b_)]
            while stack:
                aa, bb = stack.pop()
                lb = phi_J_direct_arb(a_frac, a_arb, bern_terms, J, aa, bb, n_s=96, n_z=32, pv_cache=pv_cache).lower()
                if lb > 0:
                    c2_checks += 1
                else:
                    lb2 = phi_J_direct_arb(a_frac, a_arb, bern_terms, J, aa, bb, n_s=192, n_z=48, pv_cache=pv_cache).lower()
                    if lb2 > 0:
                        c2_checks += 1
                    else:
                        assert bb - aa > Fraction(1, 2048), f"Slice [12, 12.5] failed at J={J}, v=[{float(aa)},{float(bb)}], lb={lb2}"
                        mid = (aa + bb) / 2
                        stack.append((aa, mid))
                        stack.append((mid, bb))

    # Explicit linear-in-(2J+1) asymptotic constant for sqrt(J(J+1)/(v-4)) <= 0.4, v >= V0_HIGH:
    c_lin_lb = (arb("0.36") * k1_lo * C1_a + k2_lo * C2_a) / PI_A
    return {
        "label": label,
        "C0J_exact": str(C0J),
        "C1_exact": str(C1),
        "C2_exact": str(C2),
        "C1_over_C2_hi": str(arb_hi_dec(ratio_C1C2, 6)),
        "case1a_lb_lo": str(arb_lo_dec(c1a_lb, 6)),
        "case1b_lb_lo": str(arb_lo_dec(c1b_lb, 6)),
        "case1c_min_lb_lo": str(arb_lo_dec(c1c_min, 6)),
        "case2_max_J_checked": max_J2,
        "case2_boxes_verified": c2_checks,
        "case3_max_J3": max_J3,
        "case3_boxes_verified": c3_checks,
        "asymptotic_c_lin_lo": str(arb_lo_dec(c_lin_lb, 6)),
        "all_v_all_J_positive": True,
    }


def I_mandelstam_arb(tl_f: Fraction, th_f: Fraction, s_val: int, n_sub: int = 24) -> arb:
    """Certified lower bound on I(t, s) for all t in [tl, th] over physical D(t, s) = {z >= eta_+}.

    Uses the exact 1-line inclusion/comparison bound:
      D(t, s) >= D(tl, s)  and  K_s(t; s, s1, s2) <= K_s(th; s, s1, s2)
    where D(t, s) = {(s1, s2) in [4, inf)^2 : z(t, s) >= eta_+(z(t, s1), z(t, s2))}
    (equivalently s1 in [4, s_m(t, s)] and 4 <= s2 <= s_2^-(t; s, s1)),
    so I(t, s) >= iint_{D(tl, s)} ds1 ds2 / sqrt(K_s(th; s, s1, s2)),
    whose inner s2-integral is evaluated in exact elementary arsinh form!
    """
    tl, th = arb_frac(tl_f), arb_frac(th_f)
    s = arb(s_val)
    # Endpoints of s1 on D(tl, s): s1 in [4, s_m(tl)]
    z0_l = 1 + arb(8) / (tl - 4)
    z_l = 1 + 2 * s / (tl - 4)
    zm_l = (z_l * z_l + z0_l * z0_l - 1) / (z_l * z0_l + ((z_l * z_l - 1) * (z0_l * z0_l - 1)).sqrt())
    sm_l = (tl - 4) * (zm_l - 1) / 2
    assert sm_l.lower() > arb(4)

    # At th, compute z(th)
    z_h = 1 + 2 * s / (th - 4)

    def s2_minus(t_a: arb, z_a: arb, s1_a: arb) -> tuple[arb, arb]:
        z1 = 1 + 2 * s1_a / (t_a - 4)
        rad = ((z_a * z_a - 1) * (z1 * z1 - 1)).sqrt()
        # Rationalized z_- = (z^2 + z1^2 - 1) / (z*z1 + rad)
        zmin = (z_a * z_a + z1 * z1 - 1) / (z_a * z1 + rad)
        return (t_a - 4) * (zmin - 1) / 2, (t_a - 4) * rad

    total_lo = arb(0)
    for i in range(n_sub):
        ul = arb(i) / n_sub
        uh = arb(i + 1) / n_sub
        u_iv = arb_interval(ul, uh)
        s1_iv = 4 + (sm_l - 4) * u_iv
        s2m_l, _ = s2_minus(tl, z_l, s1_iv)
        s2m_h, c_h = s2_minus(th, z_h, s1_iv)
        # On s2 in [4, s2m_l], K_s(th) = (s2^+ - s2)(s2m_h - s2); substitute u = s2m_h - s2 in [s2m_h - s2m_l, s2m_h - 4]
        u1 = arb_nonneg(s2m_h - 4)
        u0 = arb_nonneg(s2m_h - s2m_l)
        # Exact antiderivative: 2 * (arsinh(sqrt(u1/c_h)) - arsinh(sqrt(u0/c_h)))
        # To avoid cancellation between u1 and u0 when s1 is near sm_l, use midpoint bound:
        #   if u1 <= u0, lower bound is 0; else take lower endpoint of the monotone difference
        if s2m_l.lower() > arb(4):
            a1 = arb_sqrt_nonneg(u1 / c_h).asinh()
            a0 = arb_sqrt_nonneg(u0 / c_h).asinh()
            val = (2 * (a1 - a0)).lower().max(arb(0))
            total_lo += (uh - ul) * val
    return ((sm_l - 4) * total_lo).lower()


def certify_theorem3(t3_cfg: dict, D2_hi: arb, gam_frac: Fraction,
                     s_int_frac: tuple[Fraction, Fraction]) -> dict:
    """Certify Theorem 3: exact Mandelstam elastic-strip lower bound and even-spin H_K certificates.

    Uses [s_a, s_b]^2 subset D(t, s=64) for all t in [t_min, 16) where t_min = 4 + 4 s_b^2 / (64 - 4 s_b),
    and the exact corner maximum K_s(t; 64, s_1, s_2) <= K_s(t; 64, s_a, s_a) on [s_a, s_b]^2.
    For s_a = 4, s_b = 11/2: t_min = 289/42, K_s(t; 64, 4, 4) = 3072 - 4096/(t-4).
    """
    s_val = int(t3_cfg["s"])
    sa_f, sb_f = s_int_frac
    assert sa_f == Fraction(str(t3_cfg["s_interval"][0])) and sb_f == Fraction(str(t3_cfg["s_interval"][1]))
    ta_f = Fraction(str(t3_cfg["t_obj_interval"][0]))
    tb_f = Fraction(str(t3_cfg["t_obj_interval"][1]))
    t_el = Fraction(t3_cfg["t_el"])
    t_mp = int(t3_cfg["t_MP"])
    assert s_val == 64 and t_el == Fraction(16, 3) and t_mp == 16 and tb_f == 16
    assert 4 <= sa_f < sb_f < 16
    # Verify exact Karplus boundary s_max(16) = 4*(3*16+4)^2 / (16-4)^2 = 676/9 > 64
    smax16 = Fraction(4 * (3 * 16 + 4) ** 2, (16 - 4) ** 2)
    assert smax16 > s_val
    # Verify exact t_min where 2*z(t_min, s_b)^2 - 1 == z(t_min, s_val), confirming [s_a, s_b]^2 subset physical D(t, 64) = {z >= eta_+}
    t_min_exact = Fraction(4) + Fraction(4 * s_val * sb_f * sb_f, s_val * (s_val - 4 * sb_f))
    assert t_min_exact == ta_f and t_el < ta_f < tb_f
    z_tmin_s = Fraction(1) + Fraction(2 * s_val, 1) / (ta_f - 4)
    z_tmin_sb = Fraction(1) + Fraction(2) * sb_f / (ta_f - 4)
    assert 2 * z_tmin_sb * z_tmin_sb - 1 == z_tmin_s
    Ks_corner_check = (s_val ** 2 + 2 * sb_f ** 2 - 2 * (2 * s_val * sb_f + sb_f ** 2)
                       - 4 * s_val * sb_f ** 2 / (ta_f - 4))
    assert Ks_corner_check == 0
    # Verify exact closed form s_m(t, 64) = (s-4)^2 / (s + 4 + 8s/(t-4) + 4*sqrt(s*(1+s/(t-4))*(1+4/(t-4)))),
    # which is manifestly strictly increasing in t > 4, and s_m(16, 64) < s_el(16) = 64/3.
    z0_16 = arb(1) + arb(8) / arb(12)
    z_16 = arb(1) + arb(2 * s_val) / arb(12)
    zm_16 = (z_16 * z_16 + z0_16 * z0_16 - 1) / (z_16 * z0_16 + ((z_16 * z_16 - 1) * (z0_16 * z0_16 - 1)).sqrt())
    sm_16 = arb(6) * (zm_16 - 1)
    sm_16_closed = (arb(s_val - 4) ** 2) / (
        arb(s_val + 4) + arb(8 * s_val) / arb(12)
        + 4 * (arb(s_val) * (1 + arb(s_val) / arb(12)) * (1 + arb(4) / arb(12))).sqrt()
    )
    assert abs(sm_16 - sm_16_closed).upper() < arb("1e-50")
    assert sm_16.upper() < arb(64) / arb(3)
    # Also verify t_el^(s)(64) = 16*64/60 = 256/15 > 16
    s_el_64 = Fraction(16 * s_val, s_val - 4)
    assert s_el_64 > 16

    # Certify Aks-screening bases at (s=48, t_0=6), (s=64, t_0=16/3), and (s=64, t_0=289/42)
    def chi_a(x: arb) -> arb:
        return x + (x * x - 1).sqrt()

    bases = {}
    for key, ss, t0_a in [
        ("48", 48, arb(4 * 48) / arb(48 - 16)),
        ("64", 64, arb(4 * 64) / arb(64 - 16)),
        ("64_strip_289_42", 64, arb_frac(ta_f)),
    ]:
        z0 = 1 + 2 * t0_a / (ss - 4)
        z16 = 1 + arb(32) / (ss - 4)
        R = chi_a(z16) / chi_a(z0)
        B_all = chi_a(2 * R - 1)
        B_even = (chi_a(2 * R * R - 1)).sqrt()
        bases[key] = {
            "t_el": str(arb_lo_dec(t0_a, 6)),
            "R_lo": str(arb_lo_dec(R, 6)),
            "R_hi": str(arb_hi_dec(R, 6)),
            "B_all_lo": str(arb_lo_dec(B_all, 6)),
            "B_all_hi": str(arb_hi_dec(B_all, 6)),
            "B_even_lo": str(arb_lo_dec(B_even, 6)),
            "B_even_hi": str(arb_hi_dec(B_even, 6)),
            "B_even_sq_lo": str(arb_lo_dec(B_even * B_even, 6)),
            "B_even_sq_hi": str(arb_hi_dec(B_even * B_even, 6)),
        }

    # Exact closed-form corner lower bound on w_el(t) for t in [ta_f, 16]:
    #   w_el(t) = 32 rho_2(t) / (t - 4) / sqrt(K_s(t; 64, s_a, s_a)).
    # For t in [tl, th]: rho_2(t) increases, (t-4) increases, K_s(t) increases.
    n_obj = 128
    w_el_cells = []
    for i in range(n_obj):
        tl_f = ta_f + Fraction(i, n_obj) * (tb_f - ta_f)
        th_f = ta_f + Fraction(i + 1, n_obj) * (tb_f - ta_f)
        tl, th = arb_frac(tl_f), arb_frac(th_f)
        dt = th - tl
        t_iv = arb_interval(tl, th)
        rho2_lo = ((tl - 4) / tl).sqrt().lower()
        sa_a = arb_frac(sa_f)
        Ks_hi = (arb(s_val) ** 2 + 2 * sa_a ** 2 - 2 * (2 * arb(s_val) * sa_a + sa_a ** 2)
                 - 4 * arb(s_val) * sa_a ** 2 / (th - 4)).upper()
        w_el_lo = (32 * rho2_lo / (th - 4) / Ks_hi.sqrt()).lower()
        assert w_el_lo > 0
        w_el_cells.append((tl_f, th_f, w_el_lo))

    c_FG_inv = 4 * PI_A * PI_A * arb(s_val - 4)
    rho2_s = (arb(s_val - 4) / arb(s_val)).sqrt()
    lam_ref = arb("2.66")
    lam_el_ref = arb("2.661336")
    gam_a = arb_frac(gam_frac)
    int_imf0_ref_lo = ((lam_ref - D2_hi) / gam_a).lower()
    assert int_imf0_ref_lo > 0
    int_sq_ref_lo = (int_imf0_ref_lo * int_imf0_ref_lo).lower()

    results = []
    for entry in t3_cfg["kernels"]:
        K = int(entry["K"])
        Jmax = int(entry["Jmax"])
        assert Jmax == 2 * K
        alphas = [arb_from_dec_str(s) for s in entry["alpha_dec"]]
        assert len(alphas) == K

        def eval_HK_t(t_iv: arb) -> arb:
            x = 1 + 2 * t_iv / arb(s_val - 4)
            return sum(alphas[k - 1] * Q_even_arb(2 * k, x) for k in range(1, K + 1))

        # 1. Certify H_K(t) > 0 on ALL of [16/3, 16] with adaptive subdivision
        el_boxes = 0
        init_n = 64
        stack = [
            (t_el + Fraction(i, init_n) * (Fraction(16) - t_el),
             t_el + Fraction(i + 1, init_n) * (Fraction(16) - t_el))
            for i in range(init_n)
        ]
        min_el_lo = arb(10**9)
        while stack:
            tlf, thf = stack.pop()
            t_iv = arb_interval(arb_frac(tlf), arb_frac(thf))
            val = eval_HK_t(t_iv)
            if val.lower() > 0:
                el_boxes += 1
                min_el_lo = min_el_lo.min(val.lower())
            else:
                assert thf - tlf > Fraction(1, 2**14), f"H_{K} positivity failed on [{float(tlf)}, {float(thf)}]: {val}"
                mid = (tlf + thf) / 2
                stack.append((tlf, mid))
                stack.append((mid, thf))

        # 2. Certify both upper and lower bounds on N_K^(inf) = sup_{y in [0, 1]} |t^3 H_K(16/y)|
        #    and N_K^(2) = (int_0^1 (y^2/16^3) |t^3 H_K(16/y)|^2 dy)^{1/2} via exact arb_poly Taylor-model
        n_sec = 96
        deg_tm = 4
        N_inf_hi = arb(0)
        N_inf_lo = arb(0)
        N2_sq_hi = arb(0)
        N2_sq_lo = arb(0)
        for i in range(n_sec):
            ym = (arb(i) + arb("0.5")) / n_sec
            h = arb(1) / (2 * n_sec)
            tot = [arb(0)] * (deg_tm + 2)
            for k in range(1, K + 1):
                ck = Q_even_t3_taylor(2 * k, ym, h, deg=deg_tm)
                for r in range(deg_tm + 2):
                    tot[r] += alphas[k - 1] * ck[r]
            for j in range(8):
                tl_f = arb(-1) + arb(2 * j) / 8
                th_f = arb(-1) + arb(2 * (j + 1)) / 8
                t_iv = arb_interval(tl_f, th_f)
                v = arb(0)
                for c in reversed(tot):
                    v = v * t_iv + c
                av = abs(v)
                af_hi = av.upper()
                af_lo = av.lower().max(arb(0))
                N_inf_hi = N_inf_hi.max(af_hi)
                N_inf_lo = N_inf_lo.max(af_lo)
                yh_sub = (ym + h * th_f).upper()
                yl_sub = (ym + h * tl_f).lower().max(arb(0))
                dy_sub = h * arb(2) / 8
                N2_sq_hi += dy_sub * (yh_sub * yh_sub / arb(16 ** 3)) * (af_hi * af_hi)
                N2_sq_lo += dy_sub * (yl_sub * yl_sub / arb(16 ** 3)) * (af_lo * af_lo)
        N2_hi = N2_sq_hi.sqrt().upper()
        N2_lo = N2_sq_lo.sqrt().lower()
        assert N_inf_lo > 0 and N2_lo > 0

        # 3. Certify mu_K^(raw) = int_{ta_f}^{16} w_el(t) H_K(t) dt (zero Cauchy-Schwarz loss, adaptive near zeros!)
        mu_raw_lo = arb(0)
        for tl_f, th_f, w_el_lo in w_el_cells:
            stack_w = [(tl_f, th_f)]
            while stack_w:
                af_, bf_ = stack_w.pop()
                t_sub = arb_interval(arb_frac(af_), arb_frac(bf_))
                hv_lo = eval_HK_t(t_sub).lower()
                if hv_lo > 0:
                    mu_raw_lo += ((arb_frac(bf_) - arb_frac(af_)) * w_el_lo * hv_lo).lower()
                else:
                    assert bf_ - af_ > Fraction(1, 2**14), f"H_{K} obj cell failed on [{float(af_)}, {float(bf_)}]"
                    mid_f = (af_ + bf_) / 2
                    stack_w.append((af_, mid_f))
                    stack_w.append((mid_f, bf_))
        assert mu_raw_lo > 0

        # Normalized bounds: divide mu_raw_lo by certified UPPER bounds N_hi (for lower bounds mu_lo),
        # and divide c_FG_inv * sum_alpha_pos by certified LOWER bounds N_lo (for upper bounds kappa_hi)!
        mu_M3_lo = (mu_raw_lo / N_inf_hi).lower()
        mu_L2_lo = (mu_raw_lo / N2_hi).lower()
        # Positive-coefficient bound on max_{1<=k<=K} P_{inel, 2k}(64):
        #   include any alpha_k whose upper endpoint > 0 (since P_{inel, 2k}(64) >= 0).
        sum_alpha_pos = sum((a.upper() for a in alphas if a.upper() > 0), arb(0)).upper()
        kappa_M3_hi = (c_FG_inv * sum_alpha_pos / (2 * rho2_s * N_inf_lo)).upper()
        kappa_L2_hi = (c_FG_inv * sum_alpha_pos / (2 * rho2_s * N2_lo)).upper()
        # Conditional upper bounds on lambda when ||rho_rem(64,.)||_{M_{-3}} <= M and P_{inel, 2..2K}(64) = 0:
        lam_ub_M1 = (D2_hi + gam_a * (arb(1) / mu_M3_lo).sqrt()).upper()
        lam_ub_M10 = (D2_hi + gam_a * (arb(10) / mu_M3_lo).sqrt()).upper()
        # Lower bounds on ||rho_rem(64,.)|| at lambda = 2.66 and P_{inel, 2..2K}(64) = 0:
        rho_lb_266 = (mu_M3_lo * int_sq_ref_lo).lower()
        rho_L2_lb_266 = (mu_L2_lo * int_sq_ref_lo).lower()
        # Critical M at which lam_ub(M, eps=0) = 2.661336:
        int_el_lo = ((lam_el_ref - D2_hi) / gam_a).lower()
        M_crit_el_lo = (mu_M3_lo * int_el_lo * int_el_lo).lower()

        results.append({
            "K": K,
            "Jmax": Jmax,
            "el_boxes_verified": el_boxes,
            "min_HK_el_lo": arb_lo_sci(min_el_lo, 4),
            "N_inf_lo": str(arb_lo_dec(N_inf_lo, 8)),
            "N_inf_hi": str(arb_hi_dec(N_inf_hi, 8)),
            "N_L2_lo": str(arb_lo_dec(N2_lo, 8)),
            "N_L2_hi": str(arb_hi_dec(N2_hi, 8)),
            "mu_M3_lo": arb_lo_sci(mu_M3_lo, 7),
            "mu_L2_lo": arb_lo_sci(mu_L2_lo, 7),
            "kappa_M3_hi": arb_hi_sci(kappa_M3_hi, 7),
            "kappa_L2_hi": arb_hi_sci(kappa_L2_hi, 7),
            "lam_ub_at_M1_eps0": str(arb_hi_dec(lam_ub_M1, 6)),
            "lam_ub_at_M10_eps0": str(arb_hi_dec(lam_ub_M10, 6)),
            "M3_lb_at_lam266_eps0": arb_lo_sci(rho_lb_266, 7),
            "L2_lb_at_lam266_eps0": arb_lo_sci(rho_L2_lb_266, 7),
            "M_crit_for_2p661336_lo": arb_lo_sci(M_crit_el_lo, 6),
            "max_abs_alpha_hi": arb_hi_sci(max(abs(a) for a in alphas).upper(), 5),
        })
    return {
        "s": s_val,
        "s_interval": [str(sa_f), str(sb_f)],
        "t_obj_interval": [str(ta_f), str(tb_f)],
        "smax_at_16": str(smax16),
        "s_el_at_64": str(s_el_64),
        "sm_16_64_hi": str(arb_hi_dec(sm_16, 6)),
        "aks_bases": bases,
        "int_imf0_at_lam266_lo": str(arb_lo_dec(int_imf0_ref_lo, 6)),
        "int_imf0_sq_at_lam266_lo": str(arb_lo_dec(int_sq_ref_lo, 6)),
        "kernels": results,
    }


def run_identity_self_checks(a1_frac: list[Fraction], a1_arb: list[arb]) -> dict:
    """Verify closed-form bar_w_0, dispersion sum rule on T_box, FG, and Mandelstam Q-identity."""
    # 1. Check bar_w_0 closed-form vs direct 2D GL quadrature at v = 5.5 and v = 15.0
    gn, gw = GL_nodes_arb(48)
    bar_w0_errs = []
    for v_f in [Fraction(11, 2), Fraction(15)]:
        v = arb_frac(v_f)
        closed = bar_w0_closed_arb(a1_frac, a1_arb, v) if v_f < 12 else bar_w0_tail_closed_arb(a1_frac, a1_arb, v)
        # Direct 2D integration using exact z-integrated k00_smooth(v, s) = ((1/(4u)) ln(1+8u/v) - 3/(v-4/3))/pi
        sm = arb(0)
        for u, wu in zip(gn, gw):
            s = 4 + 8 * u
            wv = eval_poly_arb(a1_arb, u)
            ks = (1 / (4 * u) * (1 + 8 * u / v).log() - 3 / (v - T0_A)) / PI_A
            sm += 8 * wu * wv * ks
        if v_f < 12:
            uv = (v - 4) / 8
            wv_v = eval_poly_arb(a1_arb, uv)
            pv = arb(0)
            for u, wu in zip(gn, gw):
                s = 4 + 8 * u
                wv = eval_poly_arb(a1_arb, u)
                pv += 8 * wu * (wv - wv_v) / (v - s)
            pv += wv_v * ((v - 4) / (12 - v)).log()
            direct = sm + pv / PI_A
        else:
            pv = arb(0)
            for u, wu in zip(gn, gw):
                s = 4 + 8 * u
                wv = eval_poly_arb(a1_arb, u)
                pv += 8 * wu * wv / (v - s)
            direct = sm + pv / PI_A
        err = float(abs(closed - direct).upper())
        assert err < 1e-25, f"bar_w0 mismatch at v={v_f}: {err}"
        bar_w0_errs.append(err)

    # 2. Check exact dual sum rule on crossing-symmetric all-spin T_box(M1=13, M2=17)
    M1, M2 = arb(13), arb(17)
    def T_box(s, t):
        u = 4 - s - t
        return (1 / ((M1 - s) * (M2 - t)) + 1 / ((M1 - t) * (M2 - s))
                + 1 / ((M1 - s) * (M2 - u)) + 1 / ((M1 - u) * (M2 - s))
                + 1 / ((M1 - t) * (M2 - u)) + 1 / ((M1 - u) * (M2 - t)))
    def res1(t): return 1 / (M2 - t) + 1 / (M2 - 4 + M1 + t)
    def res2(t): return 1 / (M1 - t) + 1 / (M1 - 4 + M2 + t)
    g0 = T_box(T0_A, T0_A) / (32 * PI_A)
    lhs = arb(0)
    for u, wu in zip(gn, gw):
        s = 4 + 8 * u
        wv = eval_poly_arb(a1_arb, u)
        rf0 = arb(0)
        for z, wz in zip(gn, gw):
            rf0 += wz * T_box(s, (s - 4) * (z - 1) / 2)
        lhs += 8 * wu * wv * (rf0 / (16 * PI_A))
    rhs = arb(0)
    for M, res in [(M1, res1), (M2, res2)]:
        for J in range(0, 36, 2):
            ImfJ = arb(0)
            for z, wz in zip(gn, gw):
                ImfJ += wz * legendre_P_arb(J, z) * res((M - 4) * (z - 1) / 2)
            ImfJ /= 16
            bwJ = arb(0)
            for u, wu in zip(gn, gw):
                s = 4 + 8 * u
                wv = eval_poly_arb(a1_arb, u)
                k0J = arb(0)
                P2 = legendre_P_arb(J, 1 + 2 * T0_A / (M - 4))
                for z, wz in zip(gn, gw):
                    t = (s - 4) * (z - 1) / 2
                    K1 = 1 / (M - s) + 1 / (M - 4 + s + t) - 1 / (M - T0_A) - 1 / (M - arb(8) / 3 + t)
                    K2 = 1 / (M - t) + 1 / (M - arb(8) / 3 + t) - 2 / (M - T0_A)
                    k0J += wz * (legendre_P_arb(J, 1 + 2 * t / (M - 4)) * K1 + P2 * K2)
                bwJ += 8 * wu * wv * ((2 * J + 1) / PI_A) * k0J
            rhs += bwJ * ImfJ
    sumrule_rel_err = float((abs(g0 - (lhs - rhs)) / abs(g0)).upper())
    assert sumrule_rel_err < 1e-18, f"Sum rule failed: {sumrule_rel_err}"

    # 3. Verify Froissart-Gribov & Mandelstam elastic unitarity identity in arb
    s_fg, M2_fg = arb(32), arb(10)
    fg_errs = []
    for J in [2, 4, 6]:
        lhs_fg = arb(0)
        for z, wz in zip(gn, gw):
            t1 = (s_fg - 4) * (z - 1) / 2
            t2 = (s_fg - 4) * (-z - 1) / 2
            # integrate on [0,1] and multiply by 2 (even J)
            lhs_fg += 2 * wz * legendre_P_arb(J, z) * (1 / (M2_fg - t1) + 1 / (M2_fg - t2))
        lhs_fg /= (32 * PI_A)
        rhs_fg = Q_even_arb(J, 1 + 2 * M2_fg / (s_fg - 4)) / (4 * PI_A * (s_fg - 4))
        err = float((abs(lhs_fg - rhs_fg) / rhs_fg).upper())
        assert err < 1e-25
        fg_errs.append(err)

    # Mandelstam Q-kernel check for J = 2, 4 on (t=12, s1=5, s2=7)
    t_p, s1_p, s2_p = arb(12), arb(5), arb(7)
    z1_p = 1 + 2 * s1_p / (t_p - 4)
    z2_p = 1 + 2 * s2_p / (t_p - 4)
    zp_p = z1_p * z2_p + ((z1_p * z1_p - 1) * (z2_p * z2_p - 1)).sqrt()
    sp = (t_p - 4) * (zp_p - 1) / 2
    rho2_t = ((t_p - 4) / t_p).sqrt()
    mand_errs = []
    for J in [2, 4]:
        lhs_m = rho2_t * (1 / (4 * PI_A * (t_p - 4))) ** 2 * Q_even_arb(J, z1_p) * Q_even_arb(J, z2_p)
        # Substitute s = sp + sinh^2(u) -> smooth integral, truncated at u = 12 for self-check
        # Better: u in [0, 1], s = sp + (u / (1-u))^2!
        rhs_m = arb(0)
        for u, wu in zip(gn, gw):
            w = u / (1 - u)
            dw = 1 / ((1 - u) ** 2)
            sv = sp + w * w
            Ks = sv * sv + s1_p * s1_p + s2_p * s2_p - 2 * (sv * s1_p + sv * s2_p + s1_p * s2_p) - 4 * sv * s1_p * s2_p / (t_p - 4)
            rhs_m += wu * 2 * w * dw * Q_even_arb(J, 1 + 2 * sv / (t_p - 4)) / Ks.sqrt()
        rhs_m *= (1 / (4 * PI_A * PI_A * (t_p - 4))) * (rho2_t / (4 * (t_p - 4)))
        err = float((abs(lhs_m - rhs_m) / lhs_m).upper())
        assert err < 1e-10
        mand_errs.append(err)

    # 4. Exact non-monomial Q_2((u + u^{-1})/2)/u power-series check
    def q_u_series_coeffs(J: int, max_deg: int) -> list[Fraction]:
        M = max_deg + 2
        def poly_mul(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
            r = [Fraction(0)] * M
            for i, pi in enumerate(p):
                if pi == 0:
                    continue
                for j, qj in enumerate(q):
                    if i + j < M:
                        r[i + j] += pi * qj
            return r
        inv = [Fraction((-1) ** (k // 2)) if k % 2 == 0 else Fraction(0) for k in range(M)]
        inv_x = [Fraction(0)] * M
        for k in range(M - 1):
            inv_x[k + 1] = 2 * inv[k]
        z_p = poly_mul(inv_x, inv_x)
        pref = [Fraction(0)] * M
        pref[0] = Fraction((1 << J) * (math.factorial(J) ** 2), math.factorial(2 * J + 1))
        for _ in range(J + 1):
            pref = poly_mul(pref, inv_x)
        a_p, b_p, c_p = Fraction(J + 1, 2), Fraction(J + 2, 2), Fraction(2 * J + 3, 2)
        s_p, term_p, an_p = [Fraction(0)] * M, [Fraction(0)] * M, Fraction(1)
        s_p[0] = term_p[0] = Fraction(1)
        for n in range(1, max_deg + 2):
            an_p = an_p * (a_p + n - 1) * (b_p + n - 1) / ((c_p + n - 1) * n)
            term_p = poly_mul(term_p, z_p)
            for i in range(M):
                s_p[i] += an_p * term_p[i]
        return poly_mul(pref, s_p)[1:]

    q2_u = q_u_series_coeffs(2, 8)
    assert q2_u[2] == Fraction(16, 15) and q2_u[4] == Fraction(16, 35) and q2_u[6] == Fraction(32, 105)

    # 5. Mehler-Dirichlet integral check for Q_J(cosh theta) at s=64, t=16 (J = 0, 2, 4, 6)
    # Using the exact singularity-free substitution exp(-phi) = exp(-theta)*(1 - v^2), v in (0, 1):
    #   Q_J(cosh theta) = 2 exp(-(J+1)theta) int_0^1 (1 - v^2)^J / sqrt(1 - exp(-2 theta)(1 - v^2)) dv.
    x_md = arb(1) + arb(32) / arb(60)
    theta_md = x_md.acosh()
    em_md = (-theta_md).exp()
    em2_md = em_md * em_md
    md_errs = []
    for J in [0, 2, 4, 6]:
        qm = arb(0)
        for v, wv in zip(gn, gw):
            omv2 = 1 - v * v
            qm += wv * 2 * (em_md ** (J + 1)) * (omv2 ** J) / (1 - em2_md * omv2).sqrt()
        qh = Q_even_arb(J, x_md)
        err = float((abs(qm - qh) / qh).upper())
        assert err < 1e-30, f"Mehler-Dirichlet mismatch at J={J}: {err}"
        md_errs.append(err)

    # 6. Physical Mandelstam support branch-separation check at (t=8, s=64, s1=512, s2=5)
    t_ce, s_ce, s1_ce, s2_ce = Fraction(8), Fraction(64), Fraction(512), Fraction(5)
    K_ce = (s_ce ** 2 + s1_ce ** 2 + s2_ce ** 2
            - 2 * (s_ce * s1_ce + s_ce * s2_ce + s1_ce * s2_ce)
            - 4 * s_ce * s1_ce * s2_ce / (t_ce - 4))
    z_ce = arb_frac(1 + 2 * s_ce / (t_ce - 4))
    z1_ce = arb_frac(1 + 2 * s1_ce / (t_ce - 4))
    z2_ce = arb_frac(1 + 2 * s2_ce / (t_ce - 4))
    rad_ce = ((z1_ce * z1_ce - 1) * (z2_ce * z2_ce - 1)).sqrt()
    eta_m_ce = z1_ce * z2_ce - rad_ce
    eta_p_ce = z1_ce * z2_ce + rad_ce
    assert K_ce == 31129 and z_ce.upper() < eta_m_ce.lower() and eta_m_ce.upper() < eta_p_ce.lower()

    return {
        "bar_w0_closed_vs_2D_max_err": max(bar_w0_errs),
        "T_box_sum_rule_rel_err": sumrule_rel_err,
        "froissart_gribov_max_rel_err": max(fg_errs),
        "mandelstam_unitarity_max_rel_err": max(mand_errs),
        "Q2_u_coeff_u2_exact": str(q2_u[2]),
        "Q2_u_coeff_u4_exact": str(q2_u[4]),
        "Q2_u_coeff_u6_exact": str(q2_u[6]),
        "mehler_dirichlet_max_rel_err": max(md_errs),
        "D_8_64_counterexample_Ks": int(K_ce),
        "D_8_64_counterexample_z_lt_etam_lt_etap": True,
    }


def main() -> None:
    t_start = time.time()
    cert = json.loads((HERE / "certificate.json").read_text())

    # Build exact Fraction and arb representations of w_0^(1) and w_0^(2)
    t1 = cert["theorem1"]
    a1_frac = bernstein_to_power(t1["bernstein_int"], t1["zero_at_4"], t1["b_end"])
    a1_arb = [arb_frac(aj) for aj in a1_frac]
    assert 8 * sum(aj / (j + 1) for j, aj in enumerate(a1_frac)) == Fraction(1, 2)
    assert all(c >= 0 for c in t1["bernstein_int"]) and a1_frac[0] == 0

    t2 = cert["theorem2"]
    a2_frac = bernstein_to_power(t2["bernstein_int"], t2["zero_at_4"], t2["b_end"])
    a2_arb = [arb_frac(aj) for aj in a2_frac]
    gam2_frac = Fraction(t2["gamma"])
    ab2 = (Fraction(str(t2["interval"][0])), Fraction(str(t2["interval"][1])))
    assert 8 * sum(aj / (j + 1) for j, aj in enumerate(a2_frac)) == Fraction(1, 2)
    assert all(c >= 0 for c in t2["bernstein_int"]) and a2_frac[0] == 0

    # 1. Self-checks
    checks = run_identity_self_checks(a1_frac, a1_arb)

    # 2. Theorem 1: D1 upper bound + all-v, all-even-J positivity proof
    b1_terms = make_bernstein_norm(t1["bernstein_int"], t1["zero_at_4"], t1["b_end"])
    pos1 = certify_all_v_all_J_positivity("w0^(1)", a1_frac, a1_arb, b1_terms)
    D1_hi = certify_D0(a1_frac, a1_arb, Fraction(0), None, n_sub=32000)
    D1_cert = arb_hi_dec(D1_hi, 6)
    assert D1_cert < Decimal("2.75"), f"Expected < 2.75, got {D1_cert}"

    # 3. Theorem 2: D2 upper bound + all-v, all-even-J positivity proof
    b2_terms = make_bernstein_norm(t2["bernstein_int"], t2["zero_at_4"], t2["b_end"])
    pos2 = certify_all_v_all_J_positivity("w0^(2)", a2_frac, a2_arb, b2_terms)
    D2_hi = certify_D0(a2_frac, a2_arb, gam2_frac, ab2, n_sub=16000)
    D2_cert = arb_hi_dec(D2_hi, 6)
    assert D2_cert < Decimal("1.10"), f"Expected < 1.10, got {D2_cert}"

    # 4. Theorem 3: exact Mandelstam + even-spin Aks-screening certificates
    th3 = certify_theorem3(cert["theorem3"], D2_hi, gam2_frac, ab2)

    elapsed = round(time.time() - t_start, 2)
    out = {
        "status": "VERIFIED",
        "problem": cert["problem"],
        "elapsed_sec": elapsed,
        "identity_checks": checks,
        "theorem1": {
            "lambda_cert_hi": str(D1_cert),
            "beats_lopez_mennessier_2p75": bool(D1_cert < Decimal("2.75")),
            "positivity": pos1,
        },
        "theorem2": {
            "gamma": str(gam2_frac),
            "interval": [str(ab2[0]), str(ab2[1])],
            "D2_cert_hi": str(D2_cert),
            "int_imf0_at_lam2p66_lo": str(arb_lo_dec((arb("2.66") - D2_hi) / arb_frac(gam2_frac), 6)),
            "positivity": pos2,
        },
        "theorem3": th3,
    }
    print(json.dumps(out, indent=2))
    print(
        f"SUMMARY status=VERIFIED problem=PC-001039 "
        f"lambda_cert_hi={D1_cert} D2_cert_hi={D2_cert} "
        f"int_Imf0_4_5p5_at_2p66_lo={out['theorem2']['int_imf0_at_lam2p66_lo']} "
        f"K8_mu_M3_lo={th3['kernels'][-1]['mu_M3_lo']} "
        f"K8_lam_ub_M1_eps0={th3['kernels'][-1]['lam_ub_at_M1_eps0']} "
        f"K8_M_crit_lo={th3['kernels'][-1]['M_crit_for_2p661336_lo']} "
        f"B_even_64_lo={th3['aks_bases']['64']['B_even_lo']} "
        f"elapsed_sec={elapsed}"
    )


if __name__ == "__main__":
    main()
