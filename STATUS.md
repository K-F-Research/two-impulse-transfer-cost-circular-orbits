# Status

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

Two independent fields are tracked for every result in this repository.
**Scientific status** describes the mathematical result itself.
**Reproducibility status** describes whether the computational part (if any)
has been re-executed from a clean copy. The scripts, their logs and the software
versions are provided so that readers can re-run the computations themselves.

## Nomenclature

Scientific status:
- `PROVEN -- ANALYTICALLY` -- established by handwritten mathematical proof.
- `PROVEN -- COMPUTATIONALLY CERTIFIED` -- established using exact symbolic
  algebra or certified (rigorous) interval arithmetic, without approximation.

No result is published in this repository unless its reproducibility status
is `REPRODUCED` or `NOT APPLICABLE`.

## Numbering note (read this before matching folder names to the article)

This repository's internal folder names and historical file names for the
first two theorems were set before a later renumbering of the manuscript and
were never renamed to match it. Concretely:

- `circular/hohmann_local_minimum/` is filed internally as "Theorem 1", but
  its content is the article's **Theorem 2** (closed-form local curvature at
  the Hohmann configuration).
- `circular/global_monotonicity/` is filed internally as "Theorem 2", but its
  content is the article's **Theorem 1** (global monotonicity).

Theorem 3 (`circular/universal_convexity_z/`), Theorem 4
(`circular/theorem_4/`) and Theorem 5
(`circular/curvature_sign_change_general_R/`) are numbered consistently with
the article. See
`docs/mathematical_conventions.md` ("Flagged cross-document numbering
inconsistency") for the full detail. The table below uses the **article's
own numbering** throughout (Theorem 1 = global monotonicity, Theorem 2 =
local curvature), regardless of which folder
contains the supporting files for a given result.

## Circular case

| # | Result | Scientific status | Reproducibility status |
|---|---|---|---|
| 1 | Theorem 1 -- global monotonicity of V_R on (0,pi), for every R>1 (content lives in `circular/global_monotonicity/`, filed there as "Theorem 2" -- see numbering note above) | PROVEN -- ANALYTICALLY | REPRODUCED |
| 2 | Theorem 2 -- closed-form local curvature coefficient K(r1,r2) at the Hohmann configuration, with remainder O(phi^4) (content lives in `circular/hohmann_local_minimum/`, filed there as "Theorem 1" -- see numbering note above) | PROVEN -- ANALYTICALLY | NOT APPLICABLE (hand proof, no script) |
| 3 | Theorem 3 -- universal convexity in z | PROVEN -- COMPUTATIONALLY CERTIFIED | REPRODUCED (see `circular/universal_convexity_z/certificate/`) |
| 4 | Theorem 4, R=2 only -- existence and uniqueness of the curvature inflection on the full physical domain | PROVEN -- COMPUTATIONALLY CERTIFIED: a Krawczyk-certified isolated sign-change point, flanked on each side by a certified interval mesh, with the two domain endpoints handled by an exact symbolic identity (lower endpoint) and a certified asymptotic limit of the correct sign (Hohmann endpoint) (see `circular/theorem_4/README.md` and `circular/theorem_4/06_global_audit/global_coverage_summary.md` for the precise statement and region-by-region coverage) | REPRODUCED -- the chain was re-executed from a clean start on 2026-12-30, including the two scripts that build the symbolic inputs (`build_F0_dummy.py`, `hohmann_build_Rta.py`); the regenerated meshes are identical to the archived ones. The files are listed with their SHA-256 in `SHA256SUMS.txt`; run `python3 verify_sha256.py` to check them. |
| 5 | Theorem 3.24 of the article -- existence and uniqueness of the minimizer p*(phi), for every R>1 and phi in (0,pi), with C_pp>0 there (`circular/existence_uniqueness_minimizer/`). Theorem 1 does not need it; Theorems 3, 4 and 5 use it to identify the physical branch, and the numerical solver (`otca_c.core`) relies on it. | PROVEN -- ANALYTICALLY | REPRODUCED (technical audit, 2026-10-25) |
| 6 | Theorem 5 of the article -- for every R>1, the angular curvature of V_R changes sign exactly once on (0,pi), at a simple zero (`circular/curvature_sign_change_general_R/`). The position of the zero is certified only for R=2 (result #4). | PROVEN -- COMPUTATIONALLY CERTIFIED | REPRODUCED -- scripts re-executed from a clean copy on 2026-12-30 (Python 3.13, python-flint 0.9.0, cypari 2.5.7, SymPy 1.14.0, mpmath 1.3.0), completed without error. Scripts, logs and software versions are provided so that readers can re-run the computations themselves. |

## Software

| Component | Scientific status | Reproducibility status |
|---|---|---|
| `2i-OTCA-C-v1.0-algorithm/` (2i-OTCA-C) | Implements results #1, #2, #3, #4 and #5 above (circular case only; article numbering), plus a closed-form surrogate valid near the Hohmann transfer | REPRODUCED -- full automated test suite included (`tests/`); three independent validation layers (geometry, Lambert, RK4 propagation) are run on every solved transfer; the JavaScript port is kept in sync with the Python library by a parity test. Full suite (629 cases, including the JS/Python parity tests) was re-executed from the repository root on 2026-12-30: 629 passed, 0 skipped, 0 failed -- see `2i-OTCA-C-v1.0-algorithm/docs_atbd/VERIFICATION_SUMMARY.md`. |
