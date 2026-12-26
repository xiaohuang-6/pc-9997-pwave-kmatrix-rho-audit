# PC-009997 — Partial Result: Two-Channel $P$-Wave $K$-Matrix Uniformization Audit, $\rho$ Phase-Space Singularity & Landau Ghost Analysis, and $B\to\rho$ Kinematic Obstructions

This repository contains a deterministic, machine-verified **partial result** for [PC-009997](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9997) (*Physical-mass $B\to\rho$ semileptonic form factors*).

It does **not** perform a physical-mass, continuum-extrapolated lattice QCD calculation of the $B\to\pi\pi\ell\bar\nu$ weak-current form factors or extract $|V_{ub}|$ at the physical point; the full open problem remains unresolved (`arXiv:2605.26213`, Sec. 5.2).

## Contents

- `archive/` — Immutable copy of the original exploratory `solve.cpp`, `problem.json`, `README.md`, and lossless `gzip -9 -n` archives of `results_0..3.json` (48,000 rows, 1,200 40-step paths). Original scheduler scripts and raw scheduler logs are omitted to avoid exposing cluster metadata.
- `solve_fixed.cpp.gz` — Repaired standalone ISO C++17 exact degree-12 uniformization solver (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, zero warnings), using simultaneous `long double` Aberth–Ehrlich root finding and 2D analytic Newton polishing.
- `scripts/reproduce_all.py` (with `scripts/README.md`) — Portable deterministic generator script that regenerates every file in `data/` and `summary.json` from `archive/`, `solve_fixed.cpp.gz`, and `--sources-dir` (SHA-256-verified upstream arXiv files).
- `data/archive_audit.json` — SHA-256 manifest (compressed + decompressed) and exact 576,000-pole bipartite accounting across all 48,000 rows (`204,712` unique matched + `230,611` missed inside `|z| < 4` + `140,677` missed at `|z| >= 4` = `576,000`; `4,270` branch-cut-alias duplicates; `108,669 / 208,982` wrong sheet labels).
- `data/theorem1_uniformization.json` — 100-dps `python-flint` Arb/ACB certifications of 7 extreme/rational witness models, the single-channel cubic Sheet-I ghost bracket ($\kappa_0 > 1/g_1^2$), the asymptotic $-(c_1/\Delta_c)^2$ law, and a 40-step resonance trajectory.
- `data/theorem2_rho_ghost_and_cm.json` — 100-dps Arb/ACB certificates for Theorem 2, framed as a **$\rho$-specific instantiation of the known $s = 0$ phase-space singularity problem** (`arXiv:1507.02599`, Wilson et al., PRD 92, 094502 (2015); `arXiv:1810.00016`, JPAC / Mikhasenko et al., PRD 98, 096021 (2018), Appendix A), not a new universal theorem. Records the subthreshold Sheet-I ghost poles in `BW I` (`C13`: `85.98 MeV`, `PDG`: `8.463156 MeV`) and `BW II` (`C13`: `144.11 MeV`), exact `CM == GS` matching, and **corrected Part 2**: matched once-subtracted Chew–Mandelstam / twice-subtracted Gounaris–Sakurai forms clear $[0, 4m_\pi^2)$ (local keyhole winding $= 0$ at $R = 20 m_\rho^2$) **but move the physical-sheet pole deep into the Euclidean region rather than removing it**, creating a unique Sheet-I Landau ghost pole at $s_{\mathrm{L}} < 0$ (`C13`: $a^2 s_{\mathrm{L}} = -240{,}483.33$, $\sqrt{-s_{\mathrm{L}}} = 848.613\text{ GeV}$; `PDG`: $\sqrt{-s_{\mathrm{L}}} = 917.424\text{ GeV}$; global keyhole winding $= +1$ at $R = 2|s_{\mathrm{L}}|$ and $100|s_{\mathrm{L}}|$).
- `data/theorem3_2501_2611_audit.json` — Independent audit of `arXiv:2501.00903/anc/params.dat` (including published 10-vector + $10\times 10$ covariance matrix so `verify.py` recomputes `#8037`'s `2.4243 sigma` $q^2=0$ violation, the new `4.4957 sigma` zero-recoil $A_1$–$A_{12}$ endpoint violation, and the `+50.56%` $s$-independent $R_0(s)$ swing offline), 84-model audit of `arXiv:2611.21112/anc/fit_results.h5` (tabulated `(mR, gK, chi2, dof)` summaries enabling offline pole/ghost/Landau/AIC recomputation: `84/84` subthreshold `BW I`/`K`-matrix ghosts, `84/84` matched `CM` deep-Euclidean Landau ghosts, AIC pole `744.16(6.92) - i 68.82(2.94) MeV`, $|c_\rho/k_\rho|$ ratio `1.08022 ± 0.02409`), SHA-256 digests of the 6 raw upstream arXiv files, and 7 verbatim upstream typos.
- `proof.md` — Full mathematical statements, proofs (including strict concavity $D_{\mathrm{CM}}''(s) < 0$ for the Landau ghost pole), prior-literature framing, and verification scope table.
- `summary.json` — Canonical machine-readable summary matching `SUMMARY_JSON`.
- `verify.py`, `verify.sh` — Independent, fail-closed, deterministic verifier and `20/20` `--tamper` suite.
- `check_output.txt` — Reference offline verifier output (byte-identical across two consecutive runs and fresh remote clone).
- `manifest.json` — SHA-256 digest table covering every package artifact.
- `log.md`, `trace/events.jsonl` — Iteration log (including rev-1 corrections) and structured AI trajectory.

## Verification

Requires `g++` (C++17), Python 3.10+, `numpy`, and `python-flint` (Arb/ACB). Pass `--sources-dir` (which additionally requires `h5py`) to verify raw upstream arXiv files directly.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --sources-dir /path/to/arxiv_sources
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

## Verification Scope (Offline vs. `--sources-dir`)

| Headline result | Default offline `verify.sh` | `verify.sh --sources-dir <dir>` |
| --- | --- | --- |
| Archive SHA-256 (7 files, compressed + raw) | Recomputed from `archive/` | Recomputed from `archive/` |
| `576,000`-pole accounting, `4,270` dupes, confusion matrix, `AXIS` resolution | **Fully recomputed** (compiles `solve_fixed.cpp.gz`, replays all 48,000 rows, exact 1-to-1 matching, 100-dps `AXIS` check) | Same |
| Theorem 1 (7 witnesses, cubic Sheet-I ghost, asymptote, trajectory) | **Fully recomputed** at 100 dps via `acb_poly.roots()` | Same |
| Theorem 2 (`BW I`/`BW II` ghosts, `CM == GS`, Landau $s_{\mathrm{L}}<0$, concavity, `BW I` $+1$ & `CM` local `0` / global `+1` keyhole windings, fit window) | **Fully recomputed** at 100 dps (note: `BWII.dat` parameters checked against stored inputs) | Additionally verifies raw `BWII.dat` SHA-256 & values |
| Theorem 3 `2501.00903` (`2.4243 sigma`, **`4.4957 sigma`**, `+50.56%` swing, $R_0(s_\rho)$) | **Recomputed from scratch** from the published 10-vector + $10\times 10$ covariance matrix embedded in JSON | Additionally verifies raw `params.dat` SHA-256 & re-parses it |
| Theorem 3 `2611.21112` (84 poles, `84/84` ghosts, `84/84` Landau poles, AIC weights/averages, `da2_p1` shift) | **Recomputed from scratch** from tabulated `(mR, gK, chi2, dof)` summaries (not raw `.h5`) | Additionally verifies raw `fit_results.h5` SHA-256 & re-evaluates `mR, gK` from HDF5 parameters |
| 7 verbatim upstream typos | Count checked only (raw `.tex`/anc files not redistributed) | **Directly re-verified** against raw `.tex` lines & `anc/suplemental_material.pdf` |

Upstream arXiv ancillary files carry `http://arxiv.org/licenses/nonexclusive-distrib/1.0/` and are therefore not redistributed raw inside this repository.

## Original Archive Compute Configuration

The archived exploratory files `results_0..3.json.gz` were generated as a 4-task array (`task = 0..3`, 12,000 rows per task, 128 OpenMP threads per task, 1-hour walltime limit) compiled from `archive/solve.cpp`. The repaired verifier runs single-threaded and deterministically.
