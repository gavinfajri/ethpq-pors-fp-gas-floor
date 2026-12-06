"""Standalone verifier for the revised PORS+FP gas-floor note.

Recomputes, from the pinned study sources and first principles:

  1. the credited anchors (pr-134, pr-137 PORS+FP; C13, pr-111, pr-119,
     pr-132 FORS+C) -- exact m, B, H, signing, and both gas totals;
  2. pr-135's FORS+C frontier tuples under the contract-ops model
     (its stated gas must equal gas_contract of the study formulas);
  3. every frontier tuple in data/frontier.json -- full exact
     re-derivation (pors_eval), certified sigma feasibility
     (sigma_cert), cap checks, and the .5-tie distance of the ASM fit;
  4. the analytic exclusion checks (min l*w = 243; the w >= 257 search
     bound; the t and delta cap arithmetic);
  5. the full certified enumeration (certify.enumerate_qs) -- the
     resulting frontier must equal data/frontier.json exactly.

Usage:  python3 verify.py [--skip-enumeration]
Exit code 0 iff every check passes.
"""

from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from model_exact import (ASM_INTERCEPT, ASM_PER_OP, fors_eval, gas_contract,
                         pors_eval)
from sigma_cert import sigma_decide
import certify as C

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
FAIL = []


def check(name, cond, detail=""):
    print(f"  [{'PASS' if cond else 'FAIL'}] {name} {detail}")
    if not cond:
        FAIL.append(name)


def tie_distance(ops):
    """Distance of INTERCEPT + PER_OP * ops to the nearest .5 rounding
    tie (must be >> float error for the round() to be model-faithful)."""
    x = ASM_INTERCEPT + ASM_PER_OP * ops
    frac = x - math.floor(x)
    return abs(frac - Fraction(1, 2))


def main():
    skip_enum = "--skip-enumeration" in sys.argv

    print("== 1. PORS+FP credited anchors (pr-134, pr-137) ==")
    anchors = [
        ("pr-134 @2^16", (24, 2, 9, 13, 16, 32, 356), 83, 2920, 369,
         9352009, 154499, 192175),
        ("pr-134 @2^20", (24, 2, 8, 16, 16, 32, 354), 95, 3096, 384,
         9470293, 160228, 202176),
        ("pr-137 @2^16", (24, 2, 9, 13, 24, 28, 480), 83, 2792, 449,
         9698479, 167987, 205663),
        ("pr-137 @2^20", (24, 2, 8, 16, 22, 29, 450), 95, 3000, 450,
         9903881, 171509, 213458),
    ]
    for (lab, tup, m, B, H, SG, GH, GC) in anchors:
        r = pors_eval(*tup)
        check(lab, (r["m"], r["B"], r["H"], r["signing"],
                    r["gas_hashcount"], r["gas_contract"])
              == (m, B, H, SG, GH, GC),
              f"-> m={r['m']} B={r['B']} H={r['H']} signing={r['signing']} "
              f"gasH={r['gas_hashcount']} gasC={r['gas_contract']}")
        check(lab + " tie distance", tie_distance(r["ops"]) > Fraction(1, 10 ** 6),
              f"ops={r['ops']} dist={float(tie_distance(r['ops'])):.2e}")

    print("== 2. FORS+C anchors + pr-135 frontier (contract-ops model) ==")
    fc_anchors = [
        ("C13", (24, 2, 8, 16, 8, 43, 151), 3704, 450, 182773),
        ("pr-111", (20, 2, 8, 16, 16, 32, 335), 3288, 436, 173399),
        ("pr-119", (26, 2, 7, 17, 24, 34, 660), 3272, 385, 163238),
        ("pr-132", (13, 1, 10, 16, 16, 32, 335), 3204, 316, 148750),
    ]
    for (lab, tup, B, ops_stated, G) in fc_anchors:
        r = fors_eval(*tup)
        check(lab, (r["B"], r["ops"], r["gas_contract"]) == (B, ops_stated, G),
              f"-> B={r['B']} H={r['H']} ops={r['ops']} gasC={r['gas_contract']}")
    pr135_frontier_16 = [
        ((13, 1, 10, 16, 36, 25, 629), 3092, 166573),
        ((13, 1, 10, 16, 32, 26, 584), 3108, 162168),
        ((13, 1, 10, 16, 28, 27, 525), 3124, 158928),
        ((13, 1, 10, 16, 25, 28, 485), 3140, 155883),
        ((13, 1, 10, 16, 22, 29, 435), 3156, 153614),
        ((13, 1, 10, 16, 20, 30, 408), 3172, 151540),
        ((14, 1, 9, 17, 10, 39, 247), 3188, 138978),
        ((14, 1, 9, 17, 9, 41, 232), 3220, 137936),
        ((14, 1, 9, 17, 8, 43, 210), 3252, 137477),
        ((14, 1, 9, 17, 7, 46, 192), 3300, 136886),
        ((14, 1, 9, 17, 6, 50, 174), 3364, 136356),
    ]
    for (tup, B, G) in pr135_frontier_16:
        r = fors_eval(*tup)
        check(f"pr-135 frontier {tup}", (r["B"], r["gas_contract"]) == (B, G),
              f"-> B={r['B']} ops={r['ops']} gasC={r['gas_contract']}")
    for (tup, B, G) in [((24, 2, 7, 18, 16, 32, 335), 3272, 172948),
                        ((24, 2, 7, 18, 6, 50, 174), 3848, 155364)]:
        r = fors_eval(*tup)
        check(f"pr-135 @2^20 extreme {tup}", (r["B"], r["gas_contract"]) == (B, G),
              f"-> B={r['B']} ops={r['ops']} gasC={r['gas_contract']}")

    print("== 3. Frontier tuples in data/frontier.json ==")
    frontier_data = json.load(open(os.path.join(DATA, "frontier.json")))
    for qs_key, res in frontier_data.items():
        qs = int(qs_key)
        for p in res["frontier"]:
            tup = (p["h"], p["d"], p["k"], p["a"], p["w"], p["l"], p["S"])
            r = pors_eval(*tup)
            same = all(r[key] == p[key] for key in
                       ("m", "B", "H", "ops", "gas_contract", "gas_hashcount",
                        "signing"))
            check(f"qs={qs} tuple {tup}", same,
                  f"-> (B={r['B']}, H={r['H']}, gasC={r['gas_contract']}, "
                  f"signing={r['signing']}, {qs})")
            dec, lo, hi, method = sigma_decide(qs, p["h"], p["k"], p["a"])
            check(f"qs={qs} sigma certified {tup}", dec == "feasible",
                  f"method={method}")
            check(f"qs={qs} caps {tup}",
                  r["signing"] <= 10_000_000 and r["H"] <= 450)
            check(f"qs={qs} tie distance {tup}",
                  tie_distance(r["ops"]) > Fraction(1, 10 ** 6))

    print("== 3b. Extra runs in data/extra.json ==")
    extra_path = os.path.join(DATA, "extra.json")
    if os.path.exists(extra_path):
        extra = json.load(open(extra_path))
        for name, res in sorted(extra.items()):
            gkey = ("gas_hashcount" if name.startswith("hashcount")
                    else "gas_contract")
            qs_e = int(res["qs"])
            pts = res["frontier"]
            for p in pts:
                tup = (p["h"], p["d"], p["k"], p["a"], p["w"], p["l"],
                       p["S"])
                r = pors_eval(*tup)
                same = all(r[key] == p[key] for key in
                           ("m", "B", "H", "ops", "gas_contract",
                            "gas_hashcount", "signing"))
                check(f"{name} tuple {tup}", same)
                dec, *_ = sigma_decide(qs_e, p["h"], p["k"], p["a"])
                check(f"{name} sigma {tup}", dec == "feasible")
            for i, p in enumerate(pts):
                for j, q in enumerate(pts):
                    if i != j:
                        check(f"{name} pareto {i}v{j}", not (
                            q["B"] <= p["B"] and q[gkey] <= p[gkey]
                            and (q["B"] < p["B"] or q[gkey] < p[gkey])))
            if name == "d1_contract_1048576":
                floor = min(p["gas_contract"] for p in pts)
                check("d1 2^20 floor exceeds 189,168 (one-tree lemma)",
                      floor > 189168, f"floor={floor}")
                check("d1 2^20 byte floor is 3,764",
                      min(p["B"] for p in pts) == 3764)
            if name == "hashcount_65536":
                check("Model H 2^16 floor is 127,520 (PR #160 point)",
                      min(p["gas_hashcount"] for p in pts) == 127520)
            if name == "hashcount_1048576":
                check("Model H 2^20 floor is 147,693 (PR #160 point)",
                      min(p["gas_hashcount"] for p in pts) == 147693)

    print("== 4. Exclusion checks ==")
    lw = C.check_lw_min()
    check("min l*w = 243 (hp >= 16 exclusion)",
          lw["min_lw"] == 243 and 2 ** 16 * (243 + 1) > 10_000_000,
          str(lw))
    b_cap_max = max(int(res["B_cap"]) for res in frontier_data.values())
    wb = C.check_w_big(b_cap_max)
    check("w >= 257 search exclusion", wb["exceeds_cap"], str(wb))
    check("t cap arithmetic", 3 * 3333333 - 1 <= 10_000_000 < 3 * 3333334 - 1)
    check("delta cap arithmetic", 1 + 1 + (446 + 2) + 1 > 450)

    if not skip_enum:
        print("== 5. Full enumeration rerun ==")
        seeds_by_qs = {qs: C.seed_incumbents(qs) for qs in (2 ** 16, 2 ** 20)}
        b_cap_max2 = max(min(r["gas_contract"] for r in s) // 40
                         for s in seeds_by_qs.values())
        opts = C.build_options((b_cap_max2 - 68) // 16)
        for qs in (2 ** 16, 2 ** 20):
            res = C.enumerate_qs(qs, opts, seeds_by_qs[qs],
                                 log=lambda *a: print("   ", *a))
            old = frontier_data[str(qs)]["frontier"]
            new = res["frontier"]
            same = len(old) == len(new) and all(
                all(o[k] == n[k] for k in ("h", "d", "k", "a", "w", "l", "S",
                                           "m", "B", "H", "ops", "gas_contract",
                                           "gas_hashcount", "signing"))
                for o, n in zip(old, new))
            check(f"enumeration rerun qs={qs} frontier identical", same,
                  f"{len(new)} points")

    print()
    if FAIL:
        print(f"VERIFICATION FAILED: {len(FAIL)} checks failed: {FAIL}")
        return 1
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
