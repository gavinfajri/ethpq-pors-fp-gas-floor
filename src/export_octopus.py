"""Export the Octopus work data for every (t, k) pair that the note's
results depend on: the credited anchors, the seed tuples, and every
frontier tuple in data/frontier.json.

For each (t, k) the export contains the exact PMF support range and the
exact expected-attempts table attempts(m) = ceil(1 / CDF(m)) over the
whole support, computed by src/octopus_exact.py (exact rational PMF).
For each reported tuple it also records the exact CDF at its mmax as a
fraction string, so the grinding figure in its signing count can be
checked with integer arithmetic alone.

Output: data/octopus_tables.json
"""

from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from octopus_exact import get_table

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")

PAIRS = set()
TUPLES = []  # (label, h, d, k, a, w, l, S)


def add_tuple(label, h, d, k, a, w, l, s):
    PAIRS.add((k * (1 << a), k))
    TUPLES.append((label, h, d, k, a, w, l, s))


def main():
    add_tuple("pr-134 @2^16", 24, 2, 9, 13, 16, 32, 356)
    add_tuple("pr-134 @2^20", 24, 2, 8, 16, 16, 32, 354)
    add_tuple("pr-137 @2^16", 24, 2, 9, 13, 24, 28, 480)
    add_tuple("pr-137 @2^20", 24, 2, 8, 16, 22, 29, 450)

    frontier_data = json.load(open(os.path.join(DATA, "frontier.json")))
    for qs_key, res in frontier_data.items():
        for p in res["frontier"]:
            add_tuple(f"frontier qs={qs_key}", p["h"], p["d"], p["k"],
                      p["a"], p["w"], p["l"], p["S"])

    tables = {}
    for (t, k) in sorted(PAIRS):
        tab = get_table(t, k)
        tables[f"{t},{k}"] = {
            "t": t, "k": k,
            "support_min": tab.support_min,
            "support_max": tab.support_max,
            "attempts": {str(m): tab.attempts(m)
                         for m in range(tab.support_min,
                                        tab.support_max + 1)},
        }
        print(f"(t={t}, k={k}): support [{tab.support_min}, "
              f"{tab.support_max}]")

    from model_exact import pors_eval
    tuple_rows = []
    for (label, h, d, k, a, w, l, s) in TUPLES:
        r = pors_eval(h, d, k, a, w, l, s)
        tab = get_table(r["t"], k)
        cdf = tab.cdf(r["m"])
        tuple_rows.append({
            "label": label, "h": h, "d": d, "k": k, "a": a, "w": w,
            "l": l, "S": s, "m": r["m"],
            "cdf_at_m": f"{cdf.numerator}/{cdf.denominator}",
            "attempts_at_m": r["pors_attempts"],
            "mmax_margin": r["mmax_margin"],
        })

    out = {"tables": tables, "tuples": tuple_rows}
    with open(os.path.join(DATA, "octopus_tables.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote data/octopus_tables.json")


if __name__ == "__main__":
    main()
