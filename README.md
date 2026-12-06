# PORS+FP EIP-7623 gas floor under the study's contract-ops model — reproducible artifact

This repository is the reproducible artifact for the revised research
note *"The PORS+FP gas floor under the pinned study's contract-operations
model"* (track `post-quantum-signatures`, MuncleUscles/post-quantum-signatures;
a revision of PR #160, whose adjudication it answers point by point).

## What is claimed

Under the pinned SPHINCS- study model
(`nconsigny/EVM-SPHINCs-Parameters @ 00d42449`, `costs.sage` +
`security.sage`, copies in `sources/`), with PORS+FP gas priced by the
study's own contract-operations proxy
(`estimate_contract_verify_gas` → `compute_total_verify_gas`, model
"7623", zero bytes):

    ops       = 2*m + k + 5*ceil_log2(t) + 27 + d*((w-1)*l - S + 2 + h/d)
    TotalGas  = max(16*B + round(36117.58115183245 + 194.2041884816754*ops), 40*B)

the exact (bytes, TotalGas) Pareto frontier of the W+C_P+FP family
inside the track benchmark box (σ_PORS ≤ 2^-128, signing_hashes ≤ 10^7,
verifier_hashes ≤ 450, w^l ≥ 2^128, m = the pinned `compute_mmax`
selection) is computed and certified at q_s = 2^16 and q_s = 2^20:

* q_s = 2^16: gas floor **174,111** at 3,284 bytes (11 frontier points);
* q_s = 2^20: gas floor **184,724** at 4,008 bytes (21 frontier points).

Full tables are in `data/frontier.json` and in the note.

The hash-count substitution (ops := H) under which PR #160's numbers
were computed is enumerated over the same certified region as a
cross-check (`src/run_extra.py` → `data/extra.json`): its floors are
127,520 (2^16) and 147,693 (2^20) — exactly PR #160's winning points,
so the earlier sweep's arithmetic was right and only its gas model was
wrong. The same file holds the d = 1 (single-tree) contract-model
runs: floor 174,111 at 2^16 (the overall floor is attained at d = 1)
and **208,009** at 2^20, consistent with the track's one-tree lemma
(no d = 1 profile fits 189,168 gas at 2^20). No floor claim is made
under the hash-count model.

## How the certification works (no float decides anything)

* `src/model_exact.py` — the study model in exact integers/rationals
  (B, H, ops, signing, ν, `compute_mmax` with exact Octopus CDF).
  Validated against every credited anchor (pr-134, pr-137, C13,
  pr-111, pr-119, pr-132, pr-135's frontier): exact agreement.
* `src/octopus_exact.py` — the Octopus authentication-set PMF of
  `sources/octopus_pmf.py` transcribed to exact rational arithmetic
  (`fractions.Fraction`); attempts(m) = ceil(1/CDF(m)) in integers.
  The full work data for every (t, k) the results depend on is in
  `data/octopus_tables.json` (generator: `src/export_octopus.py`).
* `src/sigma_cert.py` — the security predicate σ_PORS evaluated in
  rigorous interval arithmetic (mpmath, 260-bit; exact-rational F(r)
  factors; analytic binomial tail bound). Feasibility is certified,
  never approximated. One knife-edge (k = 1, where σ = E[min(R, t)]/t
  can fall within 2^-942080 relative of 2^-128) is decided by the
  analytic bound σ ≤ E[R]/t instead; the decider records which method
  settled each boundary.
* `src/certify.py` — the enumeration. Stage A drops (h, k, a) blocks
  by an exact byte lower bound; Stage B certifies the σ-feasibility
  boundary h*(k, a) (σ is nonincreasing in h by a coupling argument);
  Stage C prunes blocks by exact lower bounds on (B, TotalGas) against
  certified incumbents; Stage D evaluates survivors in exact integer
  arithmetic and re-derives every reported tuple with `model_exact`.
  Analytic exclusions cover everything outside the enumerated region:
  h/d ≥ 16 (signing, via min l·w = 243), t > 3,333,333 (signing ≥ 3t−1),
  δ ≥ 446 (verifier hashes), δ beyond the digit-complement half-range
  (mirror domination), w ≥ 257 (WOTS+C search lower bound, verified
  exactly on a finite rectangle), and l beyond the byte-cap bound.
* `src/verify.py` — standalone verifier: re-checks the anchors, the
  pr-135 FORS+C frontier under the same model, every frontier tuple,
  the exclusion checks, and (unless `--skip-enumeration`) re-runs the
  whole enumeration and asserts the frontier is identical.

## Reproduce

```sh
python3 -m pip install numpy mpmath   # only dependencies
python3 src/certify.py                # writes data/frontier.json + data/certificate.json
python3 src/run_extra.py              # writes data/extra.json (Model H + d=1 runs)
python3 src/export_octopus.py         # writes data/octopus_tables.json
python3 src/verify.py                 # full check (re-runs the enumeration)
python3 src/verify.py --skip-enumeration   # fast check (anchors, tuples, exclusions)
```

Expected runtime: ~1 hour on one core for `certify.py` (the exact
Octopus tables and the interval-σ boundary certifications dominate),
a similar amount for `run_extra.py`; `verify.py --skip-enumeration`
finishes in minutes.

## Layout

* `sources/` — pinned study sources + `PROVENANCE.md`.
* `src/` — model, exact Octopus PMF, certified σ, enumeration, extra
  runs, export, verifier.
* `data/` — `frontier.json` (contract-model results), `extra.json`
  (hash-count frontiers and d = 1 runs), `certificate.json`
  (enumeration counts, certified σ boundaries per (k, a), exclusion
  check outcomes), `octopus_tables.json` (exact Octopus work data).
