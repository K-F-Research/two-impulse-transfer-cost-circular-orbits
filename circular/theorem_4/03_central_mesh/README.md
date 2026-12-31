# Theorem 4 (R=2) — Region 03_central_mesh

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

**Scope:** `w in [0.15, 1.144701]` (`w := sqrt(p)`), continuing
`02_lower_bridge` (`H<0` on `[0.00015, 0.15]`). Establishes that the
curvature determinant `H(p,phi)` changes sign **exactly once** on this
segment, at a Krawczyk-certified point `K_1` (`w_c`), with `H<0` for
`w<w_c` and `H>0` for `w>w_c`.

## Contents

- `central_mesh_proof.md` — the complete argument: the Krawczyk-certified
  sign-change point, the per-tile certification method (interval-Newton
  branch root, `S1,S2>0`, mean-value sign enclosure of `H`, tile-to-tile
  continuity), the results of the two walks, and the junction with
  `02_lower_bridge`.
- `mesh_certificate_R2.py` — the certificate-producing script: builds the
  adaptive mesh in both directions from the Krawczyk-certified `K_1` box
  and certifies the sign of `H` on every tile. Its output is recorded in
  `central_mesh_certificate.json`.
- `mesh_certificate_R2_log.txt` — the complete execution trace: the
  Krawczyk certificate, both walks' tile counts and sign sets, the audit
  counters, and the final summary.
- `mesh_certificate_R2_60digits.py`, `mesh_certificate_R2_60digits_log.txt` —
  the same certificate run in 60-digit interval arithmetic, the precision
  stated in Section 5.6.2 of the article (run of 2026-12-29). Same code and
  tolerances as `mesh_certificate_R2.py`, which uses 50 digits; same result:
  2052 + 3090 tiles, no sign failure. The proof document and
  `central_mesh_certificate.json` describe the original 50-digit run.
- `krawczyk_certificate_R2.py`, `krawczyk_certificate_R2_log.txt` — the two
  Krawczyk certificates of Section 5.6.3 of the article: box of half-width
  `1e-8` in `(p, cos phi)` and box of half-width `1e-9` in `(p, phi)`. They are
  independent of the mesh, whose own starting box has half-width `1e-7`.
- `junction_w015_R2.py`, `junction_w015_R2_log.txt` — certifies that this
  region and `02_lower_bridge` follow the same branch at `w = 0.15`.
- `central_mesh_certificate.json` — certification record: domain, claims,
  method, artifact hashes, dependencies.

## Notation

This region works directly in the native variables `(p, phi)` of the
cost model; `w := sqrt(p)` is used only to describe the domain and
report results, consistently with the rest of `theorem_4`.

## How to reproduce

```
python3 krawczyk_certificate_R2.py   # a few seconds
python3 junction_w015_R2.py          # a few seconds
python3 mesh_certificate_R2_60digits.py   # 60-digit interval arithmetic
python3 mesh_certificate_R2.py            # original run, 50 digits
```

Each mesh script takes about 10 to 20 minutes (interval certification of 5142
tiles with adaptive rescaling). It checkpoints each half-walk (DOWN,
then UP) to disk as it completes; if interrupted, rerunning it resumes
from the last completed half-walk rather than recomputing it.
Dependencies: `sympy`, `mpmath`.
