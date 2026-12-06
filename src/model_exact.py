"""Exact integer/rational re-implementation of the pinned SPHINCS- study model
(nconsigny/EVM-SPHINCs-Parameters @ 00d42449; sources in ../sources/).

Every decisive quantity is an integer or a Fraction:

* B (compute_size), H (compute_verification_time), ops
  (estimate_contract_verify_gas) and signing_hashes (compute_signing_time)
  are exact integers;
* the calibrated fit uses ASM_INTERCEPT = 36117.58115183245 and
  ASM_PER_OP = 194.2041884816754 (costs.sage:60-61) as the exact rationals
  those decimal literals denote; round() is evaluated on the rational
  (the verifier asserts every reported value is > 10^-6 away from a .5 tie,
  so the float and rational roundings coincide);
* nu(l, S, w) is an exact integer (compute_nu inclusion-exclusion);
* compute_mmax is evaluated with the exact Octopus CDF (octopus_exact.py):
  Sage's ceil(exp_work_from_mmax(t, k, m)) is exactly ceil(1 / CDF(m))
  because exp_work = 2 ** (-log2 CDF) = 1 / CDF, and the 1.11 ratio test
  is the exact integer inequality 100 * X < 111 * Y.  The function also
  returns the integer margin 111 * Y - 100 * X at the accepted m and at
  m - 1, so a reader can see the decision is not a rounding artifact.

Two EIP-7623 totals (compute_total_verify_gas, model "7623", zero_bytes=0,
i.e. TotalGas = max(16*B + exec, 40*B)) are reported for every tuple:

* gas_contract: exec = estimate_contract_verify_gas(...) -- the pinned
  study's own contract-operations proxy.  For W+C_P+FP,
      ops = 2*m + k + 5*ceil_log2(t) + 27 + d*((w-1)*l - S + 2 + h/d);
  for W+C_F+C,
      ops = (k-1)*(a+1) + 3 + d*((w-1)*l - S + 2 + h/d)  (= H + 1).
  THIS is the primary gas model of the revised note.

* gas_hashcount: exec = round(INTERCEPT + PER_OP * H) -- the substitution
  ops := H under which the track's credited anchors (pr-134, pr-135,
  pr-137, C13 baseline) reproduce exactly.  Kept only as a cross-check.

Adaptations vs. the Sage text (documented, none numerical):
* l is an explicit parameter with the track predicate w**l >= 2**128
  (compute_wots_l is not called; the credited ledger's l values, e.g.
  w=24 -> l=28 in pr-137, are the minimal l with w**l >= 2**128).
* Sage float intermediates in exp_work / ratio are replaced by exact
  rationals as described above.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Optional

from octopus_exact import OctopusTable, get_table

ASM_INTERCEPT = Fraction(3611758115183245, 10**11)   # 36117.58115183245
ASM_PER_OP = Fraction(1942041884816754, 10**13)      # 194.2041884816754


def _keccak_gas(nbytes: int) -> int:
    return 30 + 6 * (-(-nbytes // 32))


G_TH1 = _keccak_gas(28 + 16)        # th_bytes(1) = 44   -> 42
G_TH1C = _keccak_gas(28 + 16 + 4)   # + counter_size     -> 42
G_TH2 = _keccak_gas(28 + 32)        # th_bytes(2) = 60   -> 42
G_PRF = _keccak_gas(44)             # prf_bytes() = 44   -> 42
G_HMSG = _keccak_gas(96)            # hmsg_bytes() = 96  -> 48
G_PRFMSG = _keccak_gas(84)          # prfmsg_bytes()     -> 48
G_MSG2 = G_HMSG + G_PRFMSG          # 96


def gas_thl(l: int) -> int:
    return _keccak_gas(28 + 16 * l)


def gas_thk1(k: int) -> int:
    return _keccak_gas(28 + 16 * (k - 1))


def round_exact(x: Fraction) -> int:
    """round() of a positive rational, half away from zero (Python's round
    on the corresponding float agrees unless x is within float error of a
    .5 tie; the verifier asserts that never happens for reported values)."""
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


def exec_from_ops(ops: int) -> int:
    return round_exact(ASM_INTERCEPT + ASM_PER_OP * ops)


def total_gas(size_bytes: int, exec_gas: int) -> int:
    return max(16 * size_bytes + exec_gas, 40 * size_bytes)


def gas_contract(size_bytes: int, ops: int) -> int:
    return total_gas(size_bytes, exec_from_ops(ops))


def gas_hashcount(size_bytes: int, hashes: int) -> int:
    return total_gas(size_bytes, exec_from_ops(hashes))


def ceil_log2_int(x: int) -> int:
    if x <= 1:
        return 0
    return (x - 1).bit_length()


def l_min(w: int) -> int:
    """Smallest l with w**l >= 2**128."""
    l, p = 1, w
    while p < (1 << 128):
        p *= w
        l += 1
    return l


def nu_exact(l: int, s: int, w: int) -> int:
    """compute_nu: exact # of base-w length-l digit vectors with sum s."""
    if s < 0 or s > l * (w - 1):
        return 0
    total = 0
    for j in range(l + 1):
        n = (s + l) - j * w - 1
        b2 = math.comb(n, l - 1) if n >= l - 1 >= 0 else 0
        total += ((-1) ** j) * math.comb(l, j) * b2
    return total


def nu_table(w: int, l_max: int, s_max: int):
    """Exact DP table tab[l][s] = nu(l, s, w), sliding-window recurrence."""
    tab = [[0] * (s_max + 1) for _ in range(l_max + 1)]
    tab[0][0] = 1
    for l in range(1, l_max + 1):
        prev, cur = tab[l - 1], tab[l]
        run = 0
        for s in range(s_max + 1):
            run += prev[s]
            if s - w >= 0:
                run -= prev[s - w]
            cur[s] = run
    return tab


# ---------------------------------------------------------------------------
# PORS+FP (W+C_P+FP)
# ---------------------------------------------------------------------------

def compute_mmax_exact(h_prime: int, l: int, w: int,
                       d_wots_expected_search: int, d: int, k: int, a: int,
                       table: OctopusTable):
    """costs.sage compute_mmax in exact arithmetic.

    Returns (m, attempts_at_m, margin) with margin = 111*Y - 100*X > 0 at
    the returned m (unless m is the window end, forced at i == 19), or
    None if the study raises (m below the Octopus support minimum at the
    first probe).  X = hyper + pors_total(m), Y = hyper + fors_total.
    """
    g_thl = gas_thl(l)
    merkle_fixed = (2 ** h_prime) * (l * G_PRF + l * (w - 1) * G_TH1 + g_thl) \
        + (2 ** h_prime - 1) * G_TH2
    hyper = d * merkle_fixed + d_wots_expected_search * G_TH1C
    fors_fixed = (k - 1) * (2 ** a) * G_PRF + (k - 1) * (2 ** a) * G_TH1 \
        + (k - 1) * (2 ** a - 1) * G_TH2 + gas_thk1(k)
    fors_total = fors_fixed + (2 ** a) * G_MSG2
    spx_fc = hyper + fors_total
    t = k * (2 ** a)
    sh = t.bit_length() - 1
    extra = t - (1 << sh)
    pors_fixed = t * G_PRF + t * G_TH1 + ((2 ** sh - 1) + extra) * G_TH2

    start = (k - 1) * a - 22  # (k-1)*a - ceil(350/16)
    for i in range(20):
        m = start + i
        att = table.attempts(m)
        if att is None:
            return None
        x = hyper + pors_fixed + att * G_MSG2
        margin = 111 * spx_fc - 100 * x
        if margin > 0 or i == 19:
            return m, att, margin
    raise AssertionError("unreachable")


def pors_eval(h: int, d: int, k: int, a: int, w: int, l: int, s: int,
              table: Optional[OctopusTable] = None,
              nu: Optional[int] = None):
    """Exact evaluation of one PORS+FP tuple.  Returns a dict of exact
    values, or None if the study cannot evaluate it (compute_mmax raises
    or nu = 0)."""
    assert h % d == 0 and d >= 1
    hp = h // d
    t = k * (1 << a)
    if table is None:
        table = get_table(t, k)
    if nu is None:
        nu = nu_exact(l, s, w)
    if nu <= 0:
        return None
    wots_search1 = -(-(w ** l) // nu)          # ceil(w**l / nu) per layer
    d_search = d * wots_search1

    mm = compute_mmax_exact(hp, l, w, d_search, d, k, a, table)
    if mm is None:
        return None
    m, att, margin = mm

    B = 32 + 16 * (k + m) + d * (16 * l + 16 * hp + 4)
    delta = (w - 1) * l - s
    H = 1 + (k + m) + d * (delta + 2) + h
    ops = 2 * m + k + 5 * ceil_log2_int(t) + 27 + d * (delta + 2 + hp)

    h_merkle = (1 << hp) * (l * w + 1) + ((1 << hp) - 1)
    signing = d * h_merkle + d_search + (3 * t - 1) + 2 * att

    return {
        "h": h, "d": d, "k": k, "a": a, "w": w, "l": l, "S": s,
        "m": m, "t": t, "nu": nu,
        "wots_search_per_layer": wots_search1,
        "pors_attempts": att, "mmax_margin": margin,
        "B": B, "H": H, "ops": ops,
        "gas_contract": gas_contract(B, ops),
        "gas_hashcount": gas_hashcount(B, H),
        "signing": signing,
    }


def pors_eval_at_m(h: int, d: int, k: int, a: int, w: int, l: int, s: int,
                   m: int, table: Optional[OctopusTable] = None,
                   nu: Optional[int] = None):
    """Evaluation with m fixed (for anchor tuples whose m is published)."""
    assert h % d == 0 and d >= 1
    hp = h // d
    t = k * (1 << a)
    if table is None:
        table = get_table(t, k)
    if nu is None:
        nu = nu_exact(l, s, w)
    if nu <= 0:
        return None
    att = table.attempts(m)
    if att is None:
        return None
    wots_search1 = -(-(w ** l) // nu)
    d_search = d * wots_search1
    B = 32 + 16 * (k + m) + d * (16 * l + 16 * hp + 4)
    delta = (w - 1) * l - s
    H = 1 + (k + m) + d * (delta + 2) + h
    ops = 2 * m + k + 5 * ceil_log2_int(t) + 27 + d * (delta + 2 + hp)
    h_merkle = (1 << hp) * (l * w + 1) + ((1 << hp) - 1)
    signing = d * h_merkle + d_search + (3 * t - 1) + 2 * att
    return {
        "h": h, "d": d, "k": k, "a": a, "w": w, "l": l, "S": s,
        "m": m, "t": t, "nu": nu,
        "wots_search_per_layer": wots_search1,
        "pors_attempts": att,
        "B": B, "H": H, "ops": ops,
        "gas_contract": gas_contract(B, ops),
        "gas_hashcount": gas_hashcount(B, H),
        "signing": signing,
    }


# ---------------------------------------------------------------------------
# FORS+C (W+C_F+C) -- for the like-for-like comparison with pr-135
# ---------------------------------------------------------------------------

def fors_eval(h: int, d: int, k: int, a: int, w: int, l: int, s: int):
    """Exact B / H / ops for a FORS+C tuple (no mmax; z-grinding is a
    security-side parameter and does not enter the cost formulas)."""
    assert h % d == 0 and d >= 1
    hp = h // d
    B = 32 + 16 * (k - 1) * (a + 1) + d * (16 * l + 16 * hp + 4)
    delta = (w - 1) * l - s
    H = 1 + ((k - 1) + (k - 1) * a + 1) + d * (delta + 2) + h
    ops = (k - 1) * (a + 1) + 3 + d * (delta + 2 + hp)
    return {
        "h": h, "d": d, "k": k, "a": a, "w": w, "l": l, "S": s,
        "B": B, "H": H, "ops": ops,
        "gas_contract": gas_contract(B, ops),
        "gas_hashcount": gas_hashcount(B, H),
    }
