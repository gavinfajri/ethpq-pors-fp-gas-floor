# Pinned sources — provenance

All model sources are pinned and copied verbatim into this directory.

| File | Source | Pin |
|---|---|---|
| `costs.sage` | https://github.com/nconsigny/EVM-SPHINCs-Parameters/blob/00d4244949b27dd5e419d988037f55918b8aa7a6/costs.sage | commit `00d42449` (full: `00d4244949b27dd5e419d988037f55918b8aa7a6`) |
| `security.sage` | https://github.com/nconsigny/EVM-SPHINCs-Parameters/blob/00d4244949b27dd5e419d988037f55918b8aa7a6/security.sage | commit `00d42449` |
| `octopus_pmf.py` | Copied inside the study repository (header: "Copied from https://github.com/MehdiAbri/PORS-FP", SPDX-License-Identifier: MIT); imported by `costs.sage` as `interleave_cost_table` | commit `00d42449` |

The track itself (MuncleUscles/post-quantum-signatures, config commit
`2daf02b1` at the time of the original submission) pins the same study
commit for its flagship question. The submission tooling used for the
research note is pnp.fun at protocol commit
`5c34c5d6d50e8e4da0932cbbf3d692315ea662f7` / client commit
`e48e360c59536e557e36bd38bb22077cc2b20d60`.

`src/octopus_exact.py` is an exact-arithmetic transcription of
`octopus_pmf.py` (same recursion, `fractions.Fraction` instead of
`float`); `src/model_exact.py` transcribes the `costs.sage` functions
named in its docstring. Every transcription decision is documented in
those files' docstrings, and `src/verify.py` validates the transcription
against every credited anchor on the track ledger.
