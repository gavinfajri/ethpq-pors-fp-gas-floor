#!/usr/bin/env python3
"""Extra certified runs over the same region and machinery as certify.py:

* the hash-count (Model H) Pareto frontiers at both query budgets --
  the secondary cross-check numbers quoted in the note;
* the d = 1 (single-tree) contract-model (Model C) minima at both
  budgets -- cross-check against the track's one-tree impossibility
  lemma at 2**20 (no d = 1 profile fits 189,168 gas).

Writes ../data/extra.json.  Run after certify.py (reuses its on-disk
exact-Octopus table cache).
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify as C


def main():
    t0 = time.time()
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "..", "data")
    seeds_by_qs = {qs: C.seed_incumbents(qs) for qs in (2 ** 16, 2 ** 20)}
    b_cap_max = max(min(p["gas_contract"] for p in s)
                    for s in seeds_by_qs.values()) // 40
    opts = C.build_options((b_cap_max - 68) // 16)
    print(f"options: {len(opts)} ({time.time()-t0:.0f}s)", flush=True)
    out = {}
    for qs in (2 ** 16, 2 ** 20):
        r = C.enumerate_qs(qs, opts, seeds_by_qs[qs], model="hashcount")
        out[f"hashcount_{qs}"] = r
        print(f"[hashcount qs={qs}] done ({time.time()-t0:.0f}s)",
              flush=True)
        r = C.enumerate_qs(qs, opts, seeds_by_qs[qs], model="contract",
                           d_only=1)
        out[f"d1_contract_{qs}"] = r
        print(f"[d1 qs={qs}] done ({time.time()-t0:.0f}s)", flush=True)
        with open(os.path.join(data_dir, "extra.json"), "w") as f:
            json.dump(out, f, indent=1, default=str)
    print(f"ALL DONE {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
