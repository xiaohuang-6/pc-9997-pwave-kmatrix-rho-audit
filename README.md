# PC-009997 — Partial Result: Two-Channel $P$-Wave $K$-Matrix Uniformization Audit, Universal $\rho$ Ghost-Pole Theorem, and $B\to\rho$ Kinematic Obstructions

This repository contains a deterministic, machine-verified **partial result** for [PC-009997](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9997) (*Physical-mass $B\to\rho$ semileptonic form factors*).

It does **not** perform a physical-mass, continuum-extrapolated lattice QCD calculation of the $B\to\pi\pi\ell\bar\nu$ weak-current form factors or extract $|V_{ub}|$ at the physical point; the full open problem remains unresolved (`arXiv:2605.26213`, Sec. 5.2).

## Contents

- `archive/` — Immutable copy of the original exploratory `solve.cpp`, `problem.json`, `README.md`, and lossless `gzip -9 -n` archives of `results_0..3.json` (48,000 rows, 1,200 40-step paths). Original scheduler scripts and raw scheduler logs are omitted to avoid exposing cluster metadata.
- `solve_fixed.cpp.gz` — Repaired standalone ISO C++17 exact degree-12 uniformization solver (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, zero warnings), using simultaneous `long double` Aberth–Ehrlich root finding and 2D analytic Newton polishing.
- `data/archive_audit.json` — SHA-256 manifest (compressed + decompressed) and exact 576,000-pole bipartite accounting across all 48,000 rows (`204,712` unique matched + `230,611` missed inside `|z| < 4` + `140,677` missed at `|z| >= 4` = `576,000`; `4,270` branch-cut-alias duplicates; `108,669 / 208,982` wrong sheet labels).
- `data/theorem1_uniformization.json` — 100-dps `python-flint` Arb/ACB certifications of 7 extreme/rational witness models, the single-channel cubic Sheet-I ghost bracket ($\kappa_0 > 1/g_1^2$), the asymptotic $-(c_1/\Delta_c)^2$ law, and a 40-step resonance trajectory.
- `data/theorem2_rho_ghost_and_cm.json` — 100-dps Arb/ACB proof certificates for the universal subthreshold Sheet-I ghost pole in `BW I` (`C13`: `85.98 MeV`, `PDG`: `8.463156 MeV`) and `BW II` (`C13`: `144.11 MeV`), plus exact dispersive Chew–Mandelstam / Gounaris–Sakurai equivalence and ghost removal (`keyhole_winding = 0.0`).
- `data/theorem3_2501_2611_audit.json` — Independent audit of `arXiv:2501.00903/anc/params.dat` (confirming `#8037`'s `2.4243 sigma` $q^2=0$ violation, finding a new `4.4957 sigma` zero-recoil $A_1$–$A_{12}$ endpoint violation, and quantifying the `+50.56%` $s$-independent $R_0(s)$ swing), full 84-model HDF5 audit of `arXiv:2611.21112/anc/fit_results.h5` (84/84 Sheet-I ghost poles; AIC pole `744.16(6.92) - i 68.82(2.94) MeV`; $|c_\rho/k_\rho|$ ratio `1.08022 ± 0.02409`), and 7 verbatim upstream typos.
- `proof.md` — Full mathematical statements, proofs, and primary-source audits.
- `summary.json` — Canonical machine-readable summary matching `SUMMARY_JSON`.
- `verify.py`, `verify.sh` — Independent, self-contained, fail-closed deterministic verifier and `14/14` `--tamper` suite.
- `check_output.txt` — Reference verifier output (byte-identical across two consecutive runs and fresh remote clone).
- `manifest.json` — SHA-256 digest table covering every package artifact.
- `log.md`, `trace/events.jsonl` — Iteration log and structured AI trajectory.

## Verification

Requires `g++` (C++17), Python 3.10+, `numpy`, and `python-flint` (Arb/ACB).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

## Original Archive Compute Configuration

The archived exploratory files `results_0..3.json.gz` were generated as a 4-task array (`task = 0..3`, 12,000 rows per task, 128 OpenMP threads per task, 1-hour walltime limit) compiled from `archive/solve.cpp`. The repaired verifier runs single-threaded and deterministically.
