"""Certified evaluation of the PORS+FP security predicate sigma.

security.sage (PORS / scheme_type 'pors') defines, for query budget qs,
tree height parameter h and PORS parameters (k, a), t = k * 2**a:

    sigma(qs, h, k, a) = sum_{r >= 1} Binom(qs, r) 2^{-h r} (1 - 2^{-h})^{qs-r}
                                   * C(min(r k, t), k) / C(t, k)

and the scheme is 128-bit secure iff sigma <= 2**-128 (the preimage term
2**-128 is the max's other branch, so security >= 128 bits iff
sigma <= 2**-128 exactly).

This module returns a rigorous interval [lo, hi] with lo <= sigma <= hi:

* the summand factors F(r) = C(min(rk, t), k) / C(t, k) are exact Fractions,
  converted to intervals by dyadic rounding at 2**-220 (width < 2**-219);
* the binomial probabilities Pr[R = r], R ~ Binom(qs, 2**-h), are computed
  by the exact recurrence Pr[r+1] = Pr[r] * (qs - r)/(r + 1) * 1/(2**h - 1)
  in mpmath interval arithmetic at 260-bit precision (every operation is
  outward-rounded, so the enclosure is rigorous);
* the tail r > R is bounded analytically: F(r) <= 1 and, with
  rho = ((qs - R)/(R + 1)) / (2**h - 1) < 1 (checked in interval
  arithmetic), Pr[R = r + 1] <= rho * Pr[R = r] for all r >= R, hence
  tail <= Pr[R = R] * rho / (1 - rho).

Feasibility decisions are made by comparing the interval against 2**-128
in mpmath (no float conversion): certified feasible iff hi < 2**-128 is
False and hi <= 2**-128 with the endpoint comparison done exactly on
mpmath numbers; certified infeasible iff lo > 2**-128.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Dict, List, Tuple

import mpmath as mp

mp.iv.prec = 260
_DYADIC_BITS = 220


def _frac_to_iv(fr: Fraction):
    """Interval [lo, hi] with lo <= fr <= hi, lo/hi dyadic with denominator
    2**_DYADIC_BITS (exactly representable at the working precision)."""
    scaled = fr * (1 << _DYADIC_BITS)
    lo_num = scaled.numerator // scaled.denominator
    hi_num = -(-scaled.numerator // scaled.denominator)
    lo = mp.iv.mpf([lo_num, lo_num]) / mp.iv.mpf(1 << _DYADIC_BITS)
    hi = mp.iv.mpf([hi_num, hi_num]) / mp.iv.mpf(1 << _DYADIC_BITS)
    return mp.iv.mpf([lo.a, hi.b])


def _int_to_iv(n: int):
    """Exact point interval for an integer that fits the precision."""
    return mp.iv.mpf([n, n])


_F_CACHE: Dict[Tuple[int, int], List[Fraction]] = {}
_F_CACHE_MAX = 24  # bound memory: boundary work touches few (k, t) at a time


def f_table(k: int, t: int, r_max: int) -> List[Fraction]:
    """F(r) for r = 0..r_max as exact Fractions (F(0) = 0 for k >= 1;
    F(r) = 1 once r*k >= t).  Cached per (k, t); extended on demand."""
    key = (k, t)
    tab = _F_CACHE.get(key)
    if tab is not None and len(tab) > r_max:
        return tab
    if len(_F_CACHE) >= _F_CACHE_MAX:
        _F_CACHE.pop(next(iter(_F_CACHE)))
    big = math.comb(t, k)
    tab = [Fraction(0)] * (r_max + 1)
    # C(rk, k) by the exact recurrence C((r+1)k, k) = C(rk, k) * Prod / Prod
    c_rk = 1  # C(0, k) is 0 for k >= 1; track C(rk, k) from r = 1 on.
    # r = 1: C(k, k) = 1
    if r_max >= 1:
        c_rk = 1
        tab[1] = Fraction(1, big)
    r = 1
    while r < r_max:
        if r * k >= t:
            tab[r + 1] = Fraction(1)
            r += 1
            continue
        num = 1
        den = 1
        base = r * k
        for i in range(1, k + 1):
            num *= base + i
            den *= base - k + i
        c_rk = c_rk * num // den if (c_rk * num) % den == 0 else None
        if c_rk is None:
            # fall back to direct exact computation (rare; keeps code simple)
            c_rk = math.comb((r + 1) * k, k)
        tab[r + 1] = Fraction(c_rk, big) if (r + 1) * k < t else Fraction(1)
        r += 1
    _F_CACHE[key] = tab
    return tab


def _iv_pow_int(base, n: int):
    """base**n in interval arithmetic by binary exponentiation (rigorous:
    every multiplication is outward-rounded)."""
    result = _int_to_iv(1)
    b = base
    while n > 0:
        if n & 1:
            result = result * b
        n >>= 1
        if n:
            b = b * b
    return result


def sigma_bounds(qs: int, h: int, k: int, a: int,
                 window_extra: int = 500):
    """Rigorous (lo, hi) mpmath interval endpoints with lo <= sigma <= hi.

    Also returns a diagnostics dict (window size, tail bound, rho)."""
    t = k * (1 << a)
    lam = qs / (1 << h)
    R = int(math.ceil(lam + 50.0 * math.sqrt(lam + 1.0) + window_extra))
    R = min(R, qs)
    ft = f_table(k, t, R)

    two_h = 1 << h
    p_iv = _int_to_iv(1) / _int_to_iv(two_h)            # 2**-h exactly
    q_iv = _int_to_iv(1) - p_iv                          # 1 - 2**-h
    pr = _iv_pow_int(q_iv, qs)                           # Pr[R = 0]
    ratio_base = _int_to_iv(1) / _int_to_iv(two_h - 1)   # p / (1 - p)

    total = _int_to_iv(0)
    pr_at_R = pr
    for r in range(1, R + 1):
        # Pr[R = r] from Pr[R = r - 1]
        factor = (_int_to_iv(qs - r + 1) / _int_to_iv(r)) * ratio_base
        pr = pr * factor
        if r == R:
            pr_at_R = pr
        f_iv = _frac_to_iv(ft[r])
        total = total + pr * f_iv

    # Tail bound: Pr[R = r+1] / Pr[R = r] <= rho for all r >= R.
    rho = (_int_to_iv(qs - R) / _int_to_iv(R + 1)) * ratio_base
    assert rho.b < 1, f"tail ratio not < 1 (h={h}, k={k}, a={a}, R={R})"
    tail = pr_at_R * rho / (_int_to_iv(1) - rho)
    total = total + mp.iv.mpf([0, tail.b])

    return total.a, total.b, {"R": R, "tail_hi": float(tail.b),
                              "rho_hi": float(rho.b), "lam": lam}


_THRESHOLD = mp.mpf(2) ** -128


def sigma_certified(qs: int, h: int, k: int, a: int):
    """Returns (decision, lo, hi, diag) with decision in
    {'feasible', 'infeasible', 'undecided'}: 'feasible' iff the rigorous
    upper bound satisfies hi <= 2**-128; 'infeasible' iff lo > 2**-128."""
    lo, hi, diag = sigma_bounds(qs, h, k, a)
    if hi <= _THRESHOLD:
        return "feasible", lo, hi, diag
    if lo > _THRESHOLD:
        return "infeasible", lo, hi, diag
    return "undecided", lo, hi, diag


def sigma_decide(qs: int, h: int, k: int, a: int):
    """Decision procedure that always terminates with a proof:
    returns (decision, lo, hi, method) with decision in
    {'feasible', 'infeasible'}.

    Fallbacks when the interval evaluation straddles 2**-128:
    * k = 1: F(r) = min(r, t)/t <= r/t, hence
      sigma = E[min(R, t)]/t <= E[R]/t = (qs / 2**h) / t, with strict
      inequality whenever Pr[R > t] > 0 (always).  So lambda/t <= 2**-128
      certifies feasibility (strictly, even at equality).  If
      lambda/t > 2**-128, the single exact term Pr[R = 1] * F(1) is a
      rigorous lower bound and is decisive except in a razor band, which
      does not occur for the parameters of this study (asserted).
    * k >= 2: retry the interval evaluation at 600-bit precision.
    """
    dec, lo, hi, diag = sigma_certified(qs, h, k, a)
    if dec != "undecided":
        return dec, lo, hi, "interval"
    t = k * (1 << a)
    if k == 1:
        # lambda / t  vs  2**-128   <=>   qs * 2**128  vs  t * 2**h
        lhs = qs << 128
        rhs = t << h
        if lhs <= rhs:
            return "feasible", lo, hi, "analytic-k1-upper"
        # single-term lower bound Pr[R = 1] * F(1), F(1) = 1/t
        two_h = 1 << h
        p_iv = _int_to_iv(1) / _int_to_iv(two_h)
        q_iv = _int_to_iv(1) - p_iv
        pr1 = _iv_pow_int(q_iv, qs - 1) * _int_to_iv(qs) * p_iv
        low = pr1 * _frac_to_iv(Fraction(1, t))
        if low.a > _THRESHOLD:
            return "infeasible", low.a, hi, "analytic-k1-lower"
        raise RuntimeError(
            f"sigma undecided even with k=1 analytics at "
            f"qs={qs}, h={h}, k={k}, a={a}")
    # k >= 2: higher-precision retry
    global _DYADIC_BITS
    old_prec, old_dy = mp.iv.prec, _DYADIC_BITS
    try:
        mp.iv.prec = 600
        _DYADIC_BITS = 500
        _F_CACHE.clear()
        dec, lo, hi, diag = sigma_certified(qs, h, k, a)
    finally:
        mp.iv.prec = old_prec
        _DYADIC_BITS = old_dy
        _F_CACHE.clear()
    if dec == "undecided":
        raise RuntimeError(
            f"sigma undecided at 600-bit precision at qs={qs}, h={h}, "
            f"k={k}, a={a}")
    return dec, lo, hi, "interval-600bit"
