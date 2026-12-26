# Generator Scripts (`scripts/`)

`reproduce_all.py` deterministically regenerates every derived JSON artifact in `data/` and `summary.json` from:
1. the immutable archived inputs in `../archive/` (`solve.cpp`, `problem.json`, `README.md`, `results_0..3.json.gz`),
2. the repaired portable ISO C++17 solver in `../solve_fixed.cpp.gz` (compiled with `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`), and
3. the external arXiv source files passed via `--sources-dir` (checked against the SHA-256 digests hardcoded in `EXPECTED_SOURCES_SHA256`).

Those upstream arXiv files (`2501.00903/anc/params.dat`, `1807.08357/anc/BWII.dat`, `2611.21112/anc/fit_results.h5`, and the three LaTeX files checked for typos) are licensed under `http://arxiv.org/licenses/nonexclusive-distrib/1.0/` and are not redistributed raw in this repository.

## Usage

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/reproduce_all.py --sources-dir /path/to/arxiv_sources
```

Requires `g++` (C++17), Python 3.10+, `numpy`, `h5py`, and `python-flint` (Arb/ACB).
