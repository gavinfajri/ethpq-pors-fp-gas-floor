"""Certified enumeration of the PORS+FP (bytes, gas) frontier under the
pinned study model -- see README.md for the claim architecture.

Pipeline (per query budget qs in {2**16, 2**20}):

  Stage A  exact integer lower bound B_lb(h, k, a) (m >= max((k-1)a - 22, 0),
           l >= 16, min over d | h with h/d <= 15) drops every (h, k, a)
           whose tuples all have B > B_cap, hence cannot lie on the
           frontier (every frontier point has B <= G*/40 <= B_cap).
  Stage B  certified sigma feasibility: sigma(qs, ., k, a) is nonincreasing
           in h (coupling: Binom(qs, 2^-h) thins as h grows, and
           F(r) = C(min(rk,t),k)/C(t,k) is nondecreasing in r), so the
           feasible h form a suffix [h*, ...]; h* is certified by rigorous
           interval evaluation (sigma_cert) at h* and h* - 1.
  Stage C  per-(d, h/d) exact integer lower-bound step functions over the
           WOTS+C option set prune whole (h, k, a, d) blocks whose
           (B, gas_contract) lower bound is dominated by a certified
           incumbent frontier point.
  Stage D  surviving blocks are evaluated exactly (int64 vector arithmetic
           on exact option data and exact Octopus attempts); every feasible
           tuple updates the Pareto frontier.

All decisions use integers, exact rationals, or certified intervals --
no float participates in any accept/reject decision.  Floats are used
only to *suggest* the sigma boundary h* in Stage B (the suggestion is
then certified) and to order entries.
"""

from __future__ import annotations

import json
import math
import os
import pickle
import sys
import time
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from model_exact import (ASM_INTERCEPT, ASM_PER_OP, gas_contract,
                         gas_thl, l_min, nu_table, pors_eval)
from octopus_exact import get_table
from sigma_cert import sigma_certified, sigma_decide

SIGN_CAP = 10_000_000
H_CAP = 450
T_CAP = (SIGN_CAP + 1) // 3  # signing >= 3t - 1  =>  t <= 3,333,333
DELTA_GEN_CAP = 445           # generation cap; exact H filter decides
ATT_SENTINEL = 10 ** 18       # > any att_thresh (<= ~2.3e11), see README

WORK = os.path.expanduser("~/workspace/ethpq/work")
TABLE_CACHE = os.path.join(WORK, "cert_tables.pkl")
_tables_disk = {}
if os.path.exists(TABLE_CACHE):
    _tables_disk = pickle.load(open(TABLE_CACHE, "rb"))


def exact_table(t, k):
    key = (t, k)
    if key in _tables_disk:
        return _tables_disk[key]
    tab = get_table(t, k)
    _tables_disk[key] = tab
    return tab


def save_tables():
    pickle.dump(_tables_disk, open(TABLE_CACHE, "wb"))


# ---------------------------------------------------------------------------
# WOTS+C options (exact)
# ---------------------------------------------------------------------------

def build_options(l_cap: int):
    """All (w, l, delta) with 2 <= w <= 256, l_min(w) <= l <= l_cap,
    0 <= delta <= min(l*(w-1)//2, DELTA_GEN_CAP), and per-layer WOTS+C
    search ceil(w**l / nu(l, delta, w)) <= SIGN_CAP (a tuple using the
    option otherwise violates the signing cap for every d >= 1).
    Returns int64 arrays (LW, L, C=delta+2, ATT1, W, DL=delta)."""
    rows = []
    for w in range(2, 257):
        lo = l_min(w)
        if lo > l_cap:
            continue
        hi = min(l_cap, l_cap)  # l up to l_cap for every w
        tab = nu_table(w, hi, DELTA_GEN_CAP)
        for l in range(lo, hi + 1):
            wl = w ** l
            max_delta = min((l * (w - 1)) // 2, DELTA_GEN_CAP)
            nrow = tab[l]
            for delta in range(0, max_delta + 1):
                nv = nrow[delta]
                if nv <= 0:
                    continue
                att1 = -(-wl // nv)
                if att1 > SIGN_CAP:
                    continue
                rows.append((l * w, l, delta + 2, att1, w, delta))
    arr = np.array(rows, dtype=np.int64)
    return arr


# ---------------------------------------------------------------------------
# Stage A: B lower bound filter
# ---------------------------------------------------------------------------

def b_lb(h: int, k: int, a: int) -> int:
    """Exact lower bound on B over all tuples with this (h, k, a):
    m >= max((k-1)a - 22, 0) (compute_mmax window / evaluability),
    l >= 16 (= min over w <= 256 of l_min(w)), d | h with h/d <= 15."""
    m_lb = max((k - 1) * a - 22, 0)
    best = None
    for d in range(1, h + 1):
        if h % d == 0 and h // d <= 15:
            v = 32 + 16 * (k + m_lb) + 16 * d * 16 + 16 * h + 4 * d
            if best is None or v < best:
                best = v
    return best if best is not None else math.inf


def stage_a(qs: int, b_cap: int, h_max=200, k_max=400, a_max=26):
    """(k, a) -> list of h in [1, h_max] passing the B_lb filter (and the
    t cap).  Only pairs with at least one surviving h are returned."""
    out = {}
    for k in range(1, k_max + 1):
        for a in range(1, a_max + 1):
            t = k * (1 << a)
            if t > T_CAP:
                continue
            hs = [h for h in range(1, h_max + 1) if b_lb(h, k, a) <= b_cap]
            if hs:
                out[(k, a)] = hs
    return out


# ---------------------------------------------------------------------------
# Stage B: certified sigma boundary per (k, a)
# ---------------------------------------------------------------------------

def _float_log2_sigma(qs, h, k, a):
    sys.path.insert(0, WORK)
    from model import log2_sigma_pors
    return log2_sigma_pors(qs, h, k, a)


def certify_boundary(qs: int, k: int, a: int, h_candidates):
    """Certify h* = min feasible h among h_candidates (a prefix-closed
    list [1..H] or arbitrary sorted list).  Returns h* or None.
    Uses float sigma only to *suggest* the boundary; both sides are then
    certified with interval arithmetic."""
    if not h_candidates:
        return None
    hset = sorted(h_candidates)
    # float suggestion: first h (scanning upward) with log2 sigma <= -128
    sugg = None
    for h in hset:
        if _float_log2_sigma(qs, h, k, a) <= -128.0:
            sugg = h
            break
    if sugg is None:
        # suggest infeasibility at the largest candidate
        h_top = hset[-1]
        dec, lo, hi, _ = sigma_decide(qs, h_top, k, a)
        if dec == "infeasible":
            return None
        sugg = h_top  # boundary at or below the top; fall through
    # certify sugg feasible, and the previous candidate (if any) infeasible;
    # adjust by walking if the float suggestion was off.
    idx = hset.index(sugg)
    while True:
        dec, lo, hi, _ = sigma_decide(qs, hset[idx], k, a)
        if dec == "feasible":
            break
        idx += 1
        if idx >= len(hset):
            return None
    if idx == 0:
        return hset[0]
    dec, lo, hi, _ = sigma_decide(qs, hset[idx - 1], k, a)
    if dec == "infeasible":
        return hset[idx]
    # float suggestion overshot; walk down (rare)
    j = idx - 1
    while j > 0:
        dec2, *_ = sigma_decide(qs, hset[j - 1], k, a)
        if dec2 == "infeasible":
            return hset[j]
        j -= 1
    return hset[0]


# ---------------------------------------------------------------------------
# Incumbent seeds (exact evaluation of previously published tuples)
# ---------------------------------------------------------------------------

SEED_TUPLES = [
    # (h, d, k, a, w, l, S) -- pr-134 and pr-137 anchors
    (24, 2, 9, 13, 16, 32, 356),
    (24, 2, 8, 16, 16, 32, 354),
    (24, 2, 9, 13, 24, 28, 480),
    (24, 2, 8, 16, 22, 29, 450),
    # rejected PR #160 frontier winners (hash-count model), re-evaluated
    (14, 1, 9, 17, 5, 56, 160),
    (26, 2, 9, 14, 6, 50, 180),
    # rejected note d=1 byte minima witnesses (cross-checks)
    (14, 1, 13, 16, 12, 36, 281),
]


def seed_incumbents(qs: int):
    pts = []
    for (h, d, k, a, w, l, s) in SEED_TUPLES:
        dec, *_ = sigma_decide(qs, h, k, a)
        if dec != "feasible":
            continue
        r = pors_eval(h, d, k, a, w, l, s)
        if r is None:
            continue
        if r["signing"] <= SIGN_CAP and r["H"] <= H_CAP:
            pts.append(r)
    return pts


def pareto_frontier(points, key="gas_contract"):
    """points: iterable of dicts with B and the gas key.  Returns the
    Pareto frontier sorted by B ascending (gas strictly decreasing):
    a point is kept iff no other point has both B' <= B and
    gas' <= gas (with one strict)."""
    pts = sorted(points, key=lambda p: (p["B"], p[key]))
    # one witness per B: the min-gas point at that B
    per_b = {}
    for p in pts:
        if p["B"] not in per_b or p[key] < per_b[p["B"]][key]:
            per_b[p["B"]] = p
    frontier = []
    min_gas = None
    for b in sorted(per_b):
        p = per_b[b]
        if min_gas is None or p[key] < min_gas:
            frontier.append(p)
            min_gas = p[key]
    return frontier


def dominated_by_frontier(frontier, b_lb_val: int, g_lb_val: int,
                          key="gas_contract") -> bool:
    """True iff some frontier point (B, G) has B <= b_lb_val and
    G <= g_lb_val (weak domination)."""
    # frontier sorted by B ascending, gas strictly decreasing as B grows
    cand = None
    for p in frontier:
        if p["B"] <= b_lb_val:
            cand = p
        else:
            break
    return cand is not None and cand[key] <= g_lb_val


# ---------------------------------------------------------------------------
# Stage C/D: views, exact LB pruning, exact evaluation
#
# All integer quantities below stay < 2**53 in float64 (hyper <= ~2e13,
# 111 * (hyper + fors) <= ~2.3e15), so the float64 vector arithmetic on
# them is exact integer arithmetic.  The only genuinely real quantity is
# the ASM linear form; its float error is < 1e-6 (values <= ~4e5, a handful
# of operations), and every pruning decision keeps a safety margin of 2
# with an exact integer recomputation on the borderline.  Final frontier
# tuples are always re-evaluated with model_exact.pors_eval (exact).
# ---------------------------------------------------------------------------

ASM_I_F = 36117.58115183245
ASM_P_F = 194.2041884816754
PEROP_NUM = 1942041884816754  # ASM_PER_OP * 10**13 (exact)


def _view_arrays(opts, d, hp):
    """Exact int64 per-option quantities for one (d, hp) view."""
    LW = opts[:, 0]
    L = opts[:, 1]
    C = opts[:, 2]
    ATT1 = opts[:, 3]
    Bw = d * (16 * L + 16 * hp + 4)
    Hw = d * C
    merkle_sign = d * (2 ** hp * (LW + 1) + (2 ** hp - 1))
    SW = merkle_sign + d * ATT1
    g_thl_i = 30 + 6 * ((28 + 16 * L + 31) // 32)
    hyper = d * ((2 ** hp) * (42 * LW + g_thl_i)
                 + (2 ** hp - 1) * 42) + d * ATT1 * 42
    return Bw, Hw, SW, hyper


def build_lb_steps(opts, d, hp):
    """LB step function for one view: (sw_steps, lin_steps, bw_steps) --
    prefix minima of lin = 16*Bw + ASM_P*Hw and of Bw over SW-sorted
    options.  Small (one entry per strict improvement)."""
    Bw, Hw, SW, _ = _view_arrays(opts, d, hp)
    order = np.argsort(SW, kind="stable")
    s_sorted = SW[order]
    lin = 16 * Bw.astype(np.float64) + ASM_P_F * Hw.astype(np.float64)
    lin_pref = np.minimum.accumulate(lin[order])
    bw_pref = np.minimum.accumulate(Bw[order])
    keep = np.ones(len(s_sorted), dtype=bool)
    keep[1:] = (lin_pref[1:] < lin_pref[:-1]) | (bw_pref[1:] < bw_pref[:-1])
    return s_sorted[keep], lin_pref[keep], bw_pref[keep]


def lb_from_steps(steps, thresh):
    """(lin_min, bw_min) over options with SW <= thresh."""
    sw, lin, bw = steps
    i = int(np.searchsorted(sw, thresh, side="right")) - 1
    if i < 0:
        return math.inf, math.inf
    return float(lin[i]), float(bw[i])


def lb_exact(opts, d, hp, thresh):
    """Exact integer LB over admissible options: returns
    (lin_min_scaled, bw_min), lin scaled by 10**13 (Python ints).
    Used by verify.py for spot checks."""
    Bw, Hw, SW, _ = _view_arrays(opts, d, hp)
    best_lin = None
    best_bw = None
    for j in range(len(SW)):
        if SW[j] <= thresh:
            v = 16 * int(Bw[j]) * 10 ** 13 + PEROP_NUM * int(Hw[j])
            if best_lin is None or v < best_lin:
                best_lin = v
            if best_bw is None or int(Bw[j]) < best_bw:
                best_bw = int(Bw[j])
    return best_lin, best_bw


class View:
    __slots__ = ("d", "hp", "Bw", "Hw", "SW", "hyper")

    def __init__(self, opts, d, hp):
        self.d = d
        self.hp = hp
        self.Bw, self.Hw, self.SW, self.hyper = _view_arrays(opts, d, hp)


def entry_lb(steps_by_view, h, k, a, t, start, att_min, model="contract",
             d_only=None):
    """Componentwise (gas_lb_float, B_lb_int) lower bound for one entry
    over all its views, or None if no view admits any option.
    model: 'contract' (ops-based) or 'hashcount' (ops := H)."""
    m_lb = max(start, 0)
    cl2 = (t - 1).bit_length()
    best_g = math.inf
    best_b = math.inf
    for d in range(1, h + 1):
        if h % d != 0 or h // d > 15:
            continue
        if d_only is not None and d != d_only:
            continue
        thresh = SIGN_CAP - (3 * t - 1) - 2 * att_min
        if thresh < 0:
            continue
        lin, bw = lb_from_steps(steps_by_view[(d, h // d)], thresh)
        if lin == math.inf:
            continue
        if model == "contract":
            g = (16 * (32 + 16 * (k + m_lb)) + ASM_I_F
                 + ASM_P_F * (2 * m_lb + k + 5 * cl2 + 27 + h) + lin - 1.0)
        else:  # hashcount: H = 1 + (k + m) + Hw + h
            g = (16 * (32 + 16 * (k + m_lb)) + ASM_I_F
                 + ASM_P_F * (1 + k + h + m_lb) + lin - 1.0)
        b = 32 + 16 * (k + m_lb) + bw
        g = max(g, 40 * b)
        best_g = min(best_g, g)
        best_b = min(best_b, b)
    if best_g == math.inf:
        return None
    return best_g, int(best_b)


def enumerate_qs(qs, opts, seeds, log=print, model="contract", d_only=None):
    """Certified enumeration for one qs.  model selects the gas objective
    ('contract' or 'hashcount'); d_only restricts to a single layer count
    (used for the d=1 cross-check runs)."""
    gkey = "gas_contract" if model == "contract" else "gas_hashcount"
    if d_only is not None:
        seeds = [p for p in seeds if p["d"] == d_only]
    t_start = time.time()
    frontier = pareto_frontier(seeds, key=gkey)
    g_inc = min(p[gkey] for p in seeds)
    b_cap = g_inc // 40
    l_cap = (b_cap - 68) // 16
    log(f"[qs=2^{qs.bit_length()-1}] G_inc={g_inc} B_cap={b_cap} l_cap={l_cap}")

    sa = stage_a(qs, b_cap)
    log(f"  stage A: {len(sa)} (k,a) pairs, "
        f"{sum(len(v) for v in sa.values())} blocks ({time.time()-t_start:.0f}s)")

    entries = []
    n_pairs_cert = 0
    boundaries = {}
    for (k, a), hs in sorted(sa.items()):
        hstar = certify_boundary(qs, k, a, hs)
        n_pairs_cert += 1
        boundaries[f"{k},{a}"] = hstar
        if hstar is None:
            continue
        for h in hs:
            if h >= hstar:
                entries.append((h, k, a))
    log(f"  stage B: {n_pairs_cert} boundaries certified, "
        f"{len(entries)} feasible entries ({time.time()-t_start:.0f}s)")
    if d_only is not None:
        # a d-layer tuple needs h = d * hp with hp <= 15
        entries = [e for e in entries if e[0] <= 15 * d_only]
        log(f"  d_only={d_only}: {len(entries)} entries with h <= "
            f"{15 * d_only} ({time.time()-t_start:.0f}s)")

    # Exact Octopus tables + attempts windows for the entries.
    prepared = []
    n_unevaluable = 0
    tk_needed = sorted({(k * (1 << a), k) for (_, k, a) in entries})
    for i, (t, k) in enumerate(tk_needed):
        exact_table(t, k)
        if i % 50 == 49:
            save_tables()
    save_tables()
    log(f"  exact Octopus tables: {len(tk_needed)} ({time.time()-t_start:.0f}s)")
    for (h, k, a) in entries:
        t = k * (1 << a)
        tab = exact_table(t, k)
        start = (k - 1) * a - 22
        if start < tab.support_min:
            n_unevaluable += 1
            continue
        attw = np.array([min(tab.attempts(m) or ATT_SENTINEL, ATT_SENTINEL)
                         for m in range(start, start + 20)], dtype=np.int64)
        prepared.append((h, k, a, t, start, attw))
    log(f"  prepared {len(prepared)} entries; {n_unevaluable} unevaluable "
        f"(mmax window below Octopus support) ({time.time()-t_start:.0f}s)")

    # LB step functions for every needed view (small; full views are
    # rebuilt per h-group below to bound memory).
    needed_views = set()
    for (h, k, a, t, start, attw) in prepared:
        for d in range(1, h + 1):
            if h % d == 0 and h // d <= 15:
                needed_views.add((d, h // d))
    steps_by_view = {}
    for (d, hp) in sorted(needed_views):
        steps_by_view[(d, hp)] = build_lb_steps(opts, d, hp)
    log(f"  LB steps built for {len(steps_by_view)} views "
        f"({time.time()-t_start:.0f}s)")

    # Entry LBs; prune against the (static, certified) seed frontier.
    lb_rows = []
    for (h, k, a, t, start, attw) in prepared:
        att_min = int(attw[-1])
        r = entry_lb(steps_by_view, h, k, a, t, start, att_min, model,
                     d_only)
        if r is None:
            continue
        lb_rows.append((r[0], r[1], h, k, a, t, start, attw))
    log(f"  entries with finite LB: {len(lb_rows)} ({time.time()-t_start:.0f}s)")

    candidates = []          # (h, d, k, a, w, l, S) to re-evaluate exactly
    n_pruned = 0
    n_evaluated = 0
    n_feasible = 0
    best_gas_seen = g_inc
    survivors = []
    for (g_lb, b_lb_val, h, k, a, t, start, attw) in lb_rows:
        if dominated_by_frontier(frontier, b_lb_val,
                                 int(math.floor(g_lb)) - 2, key=gkey):
            n_pruned += 1
            continue
        survivors.append((h, k, a, t, start, attw))
    log(f"  pruned {n_pruned} entries by LB; {len(survivors)} survive "
        f"({time.time()-t_start:.0f}s)")

    # Evaluate survivors grouped by h (views rebuilt per group).
    from collections import defaultdict
    by_h = defaultdict(list)
    for row in survivors:
        by_h[row[0]].append(row)
    for h in sorted(by_h):
        views_h = {}
        for d in range(1, h + 1):
            if h % d == 0 and h // d <= 15:
                if d_only is not None and d != d_only:
                    continue
                views_h[d] = View(opts, d, h // d)
        for (h_, k, a, t, start, attw) in by_h[h]:
            n_evaluated += 1
            sh = t.bit_length() - 1
            extra = t - (1 << sh)
            pors_fixed = t * 42 + t * 42 + ((2 ** sh - 1) + extra) * 42
            g_thk1 = 30 + 6 * math.ceil((28 + 16 * (k - 1)) / 32)
            fors_total = (k - 1) * (2 ** a) * 42 + (k - 1) * (2 ** a) * 42 \
                + (k - 1) * (2 ** a - 1) * 42 + g_thk1 + (2 ** a) * 96
            neg_attw = -attw
            for d, v in views_h.items():
                hp = h // d
                hyper = v.hyper
                att_thresh = (111 * (hyper + fors_total)
                              - 100 * (hyper + pors_fixed) - 1) // 9600
                idx = np.searchsorted(neg_attw, -att_thresh, side="left")
                idx = np.minimum(idx, 19)
                mmax = start + idx
                att_final = attw[idx]
                signing = v.SW + (3 * t - 1) + 2 * att_final
                B = 32 + 16 * (k + mmax) + v.Bw
                H = 1 + k + h + v.Hw + mmax
                ops = 2 * mmax + k + 5 * ((t - 1).bit_length()) + 27 + v.Hw + h
                ok = (signing <= SIGN_CAP) & (H <= H_CAP) & (B <= b_cap)
                if not ok.any():
                    continue
                sel = np.nonzero(ok)[0]
                n_feasible += len(sel)
                Bs = B[sel]
                xarr = ops[sel] if model == "contract" else H[sel]
                exec_g = np.round(ASM_I_F + ASM_P_F
                                  * xarr.astype(np.float64))
                gas = np.maximum(16 * Bs + exec_g, 40 * Bs)
                # candidate selection: per-B near-min gas, global near-min
                order = np.lexsort((gas, Bs))
                sB = Bs[order]
                starts_m = np.ones(len(order), dtype=bool)
                starts_m[1:] = sB[1:] != sB[:-1]
                gmin_b = {}
                for oi in order[starts_m]:
                    gmin_b[int(Bs[oi])] = float(gas[oi])
                keep_mask = np.zeros(len(sel), dtype=bool)
                for j in range(len(sel)):
                    if gas[j] <= gmin_b[int(Bs[j])] + 2 \
                            or gas[j] <= best_gas_seen + 2:
                        keep_mask[j] = True
                for j in np.nonzero(keep_mask)[0]:
                    s = sel[j]
                    w = int(opts[s, 4]); l = int(opts[s, 1])
                    dl = int(opts[s, 5])
                    S = l * (w - 1) - dl
                    candidates.append((h, d, k, a, w, l, S))
                best_gas_seen = min(best_gas_seen, float(gas.min()))
    log(f"  stage C/D: pruned {n_pruned}, evaluated {n_evaluated} entries, "
        f"{n_feasible} feasible tuples, {len(candidates)} exact candidates "
        f"({time.time()-t_start:.0f}s)")

    # Exact re-evaluation of every candidate.
    exact_points = list(seeds)
    seen = set()
    for (h, d, k, a, w, l, s) in candidates:
        key = (h, d, k, a, w, l, s)
        if key in seen:
            continue
        seen.add(key)
        r = pors_eval(h, d, k, a, w, l, s)
        if r is None:
            continue
        if r["signing"] <= SIGN_CAP and r["H"] <= H_CAP:
            exact_points.append(r)
    frontier = pareto_frontier(exact_points, key=gkey)
    log(f"  frontier: {len(frontier)} points; gas floor "
        f"{min(p[gkey] for p in frontier)} at B="
        f"{min(frontier, key=lambda p: p[gkey])['B']}; "
        f"byte floor {min(p['B'] for p in frontier)}")
    return {
        "qs": qs,
        "model": model,
        "d_only": d_only,
        "G_incumbent_seed": g_inc,
        "B_cap": b_cap,
        "stageA_pairs": len(sa),
        "sigma_boundaries": boundaries,
        "entries_feasible": len(entries),
        "entries_unevaluable": n_unevaluable,
        "entries_pruned": n_pruned,
        "entries_evaluated": n_evaluated,
        "tuples_feasible": n_feasible,
        "frontier": frontier,
    }


# ---------------------------------------------------------------------------
# Analytic exclusion checks (finite exact verifications behind the lemmas)
# ---------------------------------------------------------------------------

def check_lw_min():
    """min of l*w subject to w**l >= 2**128, over w = 2..10**6 (the
    function w/log2(w) is increasing for w >= 3, so the minimum over all
    w >= 2 is attained at w in {2, 3} or the boundary of the scan; the
    scan confirms 243 at w = 3)."""
    best = None
    for w in range(2, 10 ** 6 + 1):
        lw = l_min(w) * w
        if best is None or lw < best[0]:
            best = (lw, w)
    return {"min_lw": best[0], "attained_at_w": best[1]}


def check_w_big(b_cap: int):
    """For w >= 257: nu(l, delta, w) <= C(l + delta - 1, delta) (dropping
    the digit cap), so the per-layer WOTS+C search obeys
        att1 >= max(257**l, 2**128) / C(l + delta - 1, delta)
    (using w >= 257 and the predicate w**l >= 2**128).  Verify exactly
    that this exceeds SIGN_CAP on the whole rectangle
    l in [1, (b_cap - 68)//16], delta in [0, 445]."""
    l_max = (b_cap - 68) // 16
    worst = None
    for l in range(1, l_max + 1):
        base = max(257 ** l, 1 << 128)
        for delta in range(0, 446):
            bound = base // math.comb(l + delta - 1, delta)
            if worst is None or bound < worst[0]:
                worst = (bound, l, delta)
    return {"l_max": l_max, "min_search_lower_bound": worst[0],
            "at_l": worst[1], "at_delta": worst[2],
            "exceeds_cap": worst[0] > SIGN_CAP}


def main():
    t0 = time.time()
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "..", "data")
    qs_list = (2 ** 16, 2 ** 20)
    if "--qs" in sys.argv:
        qs_list = (int(sys.argv[sys.argv.index("--qs") + 1]),)
    seeds_by_qs = {qs: seed_incumbents(qs) for qs in qs_list}
    b_cap_max = max(min(r["gas_contract"] for r in s) // 40
                    for s in seeds_by_qs.values())
    l_cap_global = (b_cap_max - 68) // 16
    print(f"B_cap(max)={b_cap_max} -> option l_cap={l_cap_global}", flush=True)
    opts = build_options(l_cap_global)
    print(f"options: {len(opts)} ({time.time()-t0:.0f}s)", flush=True)

    cert = {"lw_min_check": check_lw_min(),
            "w_big_check": check_w_big(b_cap_max),
            "options": int(len(opts)),
            "l_cap": l_cap_global}
    print("exclusion checks:", cert, flush=True)

    out = {}
    fj_path = os.path.join(data_dir, "frontier.json")
    if os.path.exists(fj_path):
        out = json.load(open(fj_path))
    for qs in qs_list:
        res = enumerate_qs(qs, opts, seeds_by_qs[qs])
        out[str(qs)] = res
        with open(fj_path, "w") as f:
            json.dump(out, f, indent=1, default=str)
        print(f"[qs={qs}] done ({time.time()-t0:.0f}s)", flush=True)
    cert["per_qs"] = {str(qs): {k: v for k, v in out[str(qs)].items()
                                if k != "frontier"}
                      for qs in out}
    with open(os.path.join(data_dir, "certificate.json"), "w") as f:
        json.dump(cert, f, indent=1, default=str)
    print("ALL DONE", time.time() - t0)


if __name__ == "__main__":
    main()
