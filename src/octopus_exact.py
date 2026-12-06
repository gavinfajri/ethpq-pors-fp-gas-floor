"""Exact rational Octopus (PORS+FP authentication-set) work distribution.

This is a line-by-line exact-arithmetic transcription of the pinned study file
`sources/octopus_pmf.py` (itself copied from https://github.com/MehdiAbri/PORS-FP,
MIT).  The only change is the number type: every probability that the original
computes as a float is here a `fractions.Fraction`, so the returned PMF is the
*exact* distribution of the authentication-set size of a uniform random
k-subset of a left-filled binary tree with t leaves.  No rounding occurs
anywhere: all weights are ratios of binomial coefficients, and the recursion
only adds and multiplies them.

Consequences used by the rest of the artifact:

* CDF(m) = sum_{s <= m} PMF(s) is an exact Fraction.
* The study's expected grinding attempts at authentication-set cap m,
  ceil(2 ** log2work(m)) with log2work(m) = -log2(CDF(m)) (costs.sage
  `log2_exp_work_from_mmax` / `exp_work_from_mmax`), equals exactly
  ceil(1 / CDF(m)) whenever CDF(m) > 0, because 2 ** (-log2 CDF) = 1 / CDF.
  We compute that ceiling in integers: ceil(p/q) for CDF = q/p in lowest
  terms is -(-p // q) on the reciprocal Fraction.
* The study raises ValueError when no table entry is <= m, i.e. exactly when
  CDF(m) = 0 (m below the support minimum).  `attempts` returns None there,
  mirroring the exception.
"""

from __future__ import annotations

import math
import sys
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from typing import Dict, Optional

sys.setrecursionlimit(1_000_000)

ZERO = Fraction(0)
ONE = Fraction(1)


def comb(n: int, k: int) -> int:
    if n < 0 or k < 0 or k > n:
        return 0
    return math.comb(n, k)


def P(x: int, j: int, s: int) -> Fraction:
    """Exact version of octopus_pmf.P: probability that among j chosen leaves
    of an x-leaf complete pair block, exactly s full sibling pairs occur."""
    if x % 2 != 0 or j < 0 or s < 0 or j > x or 2 * s > j:
        return ZERO
    num = comb(x // 2, j - s) * comb(j - s, s) * (2 ** (j - 2 * s))
    den = comb(x, j)
    if den == 0:
        return ZERO
    return Fraction(num, den)


@lru_cache(maxsize=None)
def _M(ell: int, L: int, R: int, kL: int, kR: int, c: int) -> Dict[int, Fraction]:
    """Exact version of octopus_pmf.M (upper-level recursion, c in {-1,0,+1})."""
    if ell == 0:
        return {0: ONE}
    if not (0 <= kL <= L and 0 <= kR <= R):
        return {}

    out: Dict[int, Fraction] = defaultdict(Fraction)

    if L % 2 == 0:
        # -------- Even L: boundary does NOT cut a sibling pair
        if c == 0:
            for rL in range(0, kL // 2 + 1):
                wL = P(L, kL, rL)
                if wL == 0:
                    continue
                for rR in range(0, kR // 2 + 1):
                    wR = P(R, kR, rR)
                    if wR == 0:
                        continue
                    singles = (kL + kR) - 2 * (rL + rR)
                    nxt = _M(ell - 1, L // 2, R // 2, kL - rL, kR - rR, 0)
                    w = wL * wR
                    for m_sub, p_sub in nxt.items():
                        out[singles + m_sub] += w * p_sub

        elif c == +1:
            # Boundary index is forced selected
            if R < 1 or kR < 1:
                return {}
            if R == 1:
                for rL in range(0, kL // 2 + 1):
                    wL = P(L, kL, rL)
                    if wL == 0:
                        continue
                    rR = 0
                    singles = (kL + kR) - 2 * (rL + rR)
                    nxt = _M(ell - 1, L // 2, 0, kL - rL, kR - rR, +1)
                    for m_sub, p_sub in nxt.items():
                        out[singles + m_sub] += wL * p_sub
            else:
                denom = comb(R - 1, kR - 1)
                if denom == 0:
                    return {}
                wY1 = Fraction(comb(R - 2, kR - 2), denom)
                wY0 = Fraction(comb(R - 2, kR - 1), denom)
                for rL in range(0, kL // 2 + 1):
                    wL = P(L, kL, rL)
                    if wL == 0:
                        continue
                    for y, wy in ((1, wY1), (0, wY0)):
                        if wy == 0:
                            continue
                        # Interior on the right has size R-2 and kR-1-y picks
                        for rRprime in range(0, (kR - 1 - y) // 2 + 1):
                            wRprime = P(R - 2, kR - 1 - y, rRprime)
                            if wRprime == 0:
                                continue
                            rR = y + rRprime
                            singles = (kL + kR) - 2 * (rL + rR)
                            nxt = _M(
                                ell - 1, L // 2, R // 2, kL - rL, kR - rR, +1
                            )
                            w = wL * wy * wRprime
                            for m_sub, p_sub in nxt.items():
                                out[singles + m_sub] += w * p_sub

        else:  # c == -1
            # Boundary index is forbidden
            if R == 0:
                if kR != 0:
                    return {}
                for rL in range(0, kL // 2 + 1):
                    wL = P(L, kL, rL)
                    if wL == 0:
                        continue
                    rRprime = 0
                    singles = (kL + kR) - 2 * (rL + rRprime)
                    nxt = _M(ell - 1, L // 2, 0, kL - rL, kR - rRprime, -1)
                    for m_sub, p_sub in nxt.items():
                        out[singles + m_sub] += wL * p_sub
            elif R == 1:
                if kR != 0:
                    return {}
                for rL in range(0, kL // 2 + 1):
                    wL = P(L, kL, rL)
                    if wL == 0:
                        continue
                    rRprime = 0
                    singles = (kL + kR) - 2 * (rL + rRprime)
                    nxt = _M(ell - 1, L // 2, 0, kL - rL, kR - rRprime, -1)
                    for m_sub, p_sub in nxt.items():
                        out[singles + m_sub] += wL * p_sub
            else:
                denom = comb(R - 1, kR)
                if denom == 0:
                    return {}
                wZ0 = Fraction(comb(R - 2, kR - 0), denom)
                wZ1 = Fraction(comb(R - 2, kR - 1), denom)
                for rL in range(0, kL // 2 + 1):
                    wL = P(L, kL, rL)
                    if wL == 0:
                        continue
                    for z, wz in ((0, wZ0), (1, wZ1)):
                        if wz == 0:
                            continue
                        for rRprime in range(0, (kR - z) // 2 + 1):
                            wRprime = P(R - 2, kR - z, rRprime)
                            if wRprime == 0:
                                continue
                            singles = (kL + kR) - 2 * (rL + rRprime)
                            c_next = +1 if z == 1 else -1
                            nxt = _M(
                                ell - 1, L // 2, R // 2, kL - rL, kR - rRprime, c_next
                            )
                            w = wL * wz * wRprime
                            for m_sub, p_sub in nxt.items():
                                out[singles + m_sub] += w * p_sub

    else:
        # -------- Odd L: boundary DOES cut a sibling pair
        denomL = comb(L, kL)
        if denomL == 0:
            return {}

        if c == 0:
            denomR = comb(R, kR)
            if denomR == 0:
                return {}
            for xL in (0, 1):
                w_xL = (
                    Fraction(comb(L - 1, kL - xL), denomL)
                    if 0 <= kL - xL <= L - 1
                    else ZERO
                )
                if w_xL == 0:
                    continue
                for xR in (0, 1):
                    w_xR = (
                        Fraction(comb(R - 1, kR - xR), denomR)
                        if 0 <= kR - xR <= R - 1
                        else ZERO
                    )
                    if w_xR == 0:
                        continue
                    kL_in = kL - xL
                    kR_in = kR - xR
                    for rL in range(0, kL_in // 2 + 1):
                        wL = P(L - 1, kL_in, rL)
                        if wL == 0:
                            continue
                        for rR in range(0, kR_in // 2 + 1):
                            wR = P(R - 1, kR_in, rR)
                            if wR == 0:
                                continue
                            boundary_merge = xL * xR
                            singles = (kL + kR) - 2 * (rL + rR + boundary_merge)
                            kL_next = kL - xL - rL
                            kR_next = kR - xR - rR + (xL + xR - boundary_merge)
                            L_next = (L - 1) // 2
                            R_next = (R - 1) // 2 + 1
                            c_next = +1 if (xL + xR) >= 1 else -1
                            nxt = _M(ell - 1, L_next, R_next, kL_next, kR_next, c_next)
                            w = w_xL * w_xR * wL * wR
                            for m_sub, p_sub in nxt.items():
                                out[singles + m_sub] += w * p_sub

        elif c == +1:
            if R < 1 or kR < 1:
                return {}
            for xL in (0, 1):
                w_xL = (
                    Fraction(comb(L - 1, kL - xL), denomL)
                    if 0 <= kL - xL <= L - 1
                    else ZERO
                )
                if w_xL == 0:
                    continue
                kL_in = kL - xL
                kR_in = kR - 1  # xR = 1 fixed
                for rL in range(0, kL_in // 2 + 1):
                    wL = P(L - 1, kL_in, rL)
                    if wL == 0:
                        continue
                    for rR in range(0, kR_in // 2 + 1):
                        wR = P(R - 1, kR_in, rR)
                        if wR == 0:
                            continue
                        boundary_merge = xL  # xR=1
                        singles = (kL + kR) - 2 * (rL + rR + boundary_merge)
                        kL_next = kL - xL - rL
                        kR_next = kR - rR  # = kR - 1 - rR + 1
                        L_next = (L - 1) // 2
                        R_next = (R - 1) // 2 + 1
                        c_next = +1
                        nxt = _M(ell - 1, L_next, R_next, kL_next, kR_next, c_next)
                        w = w_xL * wL * wR
                        for m_sub, p_sub in nxt.items():
                            out[singles + m_sub] += w * p_sub

        else:  # c == -1
            if R < 1:
                return {}
            for xL in (0, 1):
                w_xL = (
                    Fraction(comb(L - 1, kL - xL), denomL)
                    if 0 <= kL - xL <= L - 1
                    else ZERO
                )
                if w_xL == 0:
                    continue
                kL_in = kL - xL
                kR_in = kR  # xR = 0 fixed
                for rL in range(0, kL_in // 2 + 1):
                    wL = P(L - 1, kL_in, rL)
                    if wL == 0:
                        continue
                    for rR in range(0, kR_in // 2 + 1):
                        wR = P(R - 1, kR_in, rR)
                        if wR == 0:
                            continue
                        boundary_merge = 0  # xR=0
                        singles = (kL + kR) - 2 * (rL + rR + boundary_merge)
                        kL_next = kL - xL - rL
                        kR_next = kR - rR + (xL + 0 - 0)
                        L_next = (L - 1) // 2
                        R_next = (R - 1) // 2 + 1
                        c_next = +1 if xL == 1 else -1
                        nxt = _M(ell - 1, L_next, R_next, kL_next, kR_next, c_next)
                        w = w_xL * wL * wR
                        for m_sub, p_sub in nxt.items():
                            out[singles + m_sub] += w * p_sub

    return dict(out)


def pmf_leftfilled_exact(t: int, k: int) -> Dict[int, Fraction]:
    """Exact PMF of the Octopus authentication-set size (cf. pmf_leftfilled)."""
    if not (1 <= k <= t):
        return {}

    h = (t - 1).bit_length()
    p = 1 << (h - 1) if h > 0 else 1
    L = t - p
    x = 2 * L

    pmf: Dict[int, Fraction] = defaultdict(Fraction)
    denom = comb(t, k)
    if denom == 0:
        return {}

    for j in range(0, min(k, x) + 1):
        wj = Fraction(comb(x, j) * comb(t - x, k - j), denom)
        if wj == 0:
            continue
        for s in range(0, j // 2 + 1):
            ws = P(x, j, s)
            if ws == 0:
                continue
            singles_bottom = j - 2 * s
            upper = _M(
                max(h - 1, 0),
                L if h > 0 else 0,
                (p - L) if h > 0 else 0,
                j - s,
                k - j,
                0,
            )
            w = wj * ws
            for m_up, p_up in upper.items():
                pmf[singles_bottom + m_up] += w * p_up

    return dict(pmf)


class OctopusTable:
    """Exact CDF / attempts table for one (t, k), mirroring
    costs.sage's interleave_cost_table semantics in exact arithmetic."""

    def __init__(self, t: int, k: int):
        self.t = t
        self.k = k
        self.pmf = pmf_leftfilled_exact(t, k)
        self.support_min = min(self.pmf) if self.pmf else None
        self.support_max = max(self.pmf) if self.pmf else None
        # Exact CDF at every integer m in [support_min, support_max].
        self._cdf: Dict[int, Fraction] = {}
        run = ZERO
        for m in range(self.support_min, self.support_max + 1):
            run += self.pmf.get(m, ZERO)
            self._cdf[m] = run
        assert run == 1, f"PMF for (t={t}, k={k}) does not sum to 1"

    def cdf(self, m: int) -> Fraction:
        if not self.pmf or m < self.support_min:
            return ZERO
        if m >= self.support_max:
            return ONE
        return self._cdf[m]

    def attempts(self, m: int) -> Optional[int]:
        """ceil(2 ** log2work(m)) exactly = ceil(1 / CDF(m)); None where the
        study's table lookup raises (CDF(m) = 0)."""
        c = self.cdf(m)
        if c == 0:
            return None
        inv = ONE / c
        return -(-inv.numerator // inv.denominator)

    def log2work_bounds(self, m: int):
        """Rigorous (lo, hi) floats with lo <= log2(1/CDF(m)) <= hi, for
        reporting only (never used in a decision)."""
        c = self.cdf(m)
        if c == 0:
            return None
        import math as _math

        lo = _math.log2(c.numerator) - _math.log2(c.denominator)
        return (-lo - 1e-9, -lo + 1e-9)


_TABLE_CACHE: Dict[tuple, OctopusTable] = {}


def get_table(t: int, k: int) -> OctopusTable:
    key = (t, k)
    tab = _TABLE_CACHE.get(key)
    if tab is None:
        tab = OctopusTable(t, k)
        _TABLE_CACHE[key] = tab
    return tab
