# Theorem 5 -- Single Curvature Sign Change for Every R>1

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

**Statement (Theorem 5 of the article, Section 5.8).** For every
`R>1`, the second derivative in `phi` of the optimized transfer cost
`V_R(phi)` has exactly one zero on `(0,pi)`, and this zero is simple.

- **Scientific status:** `PROVEN -- COMPUTATIONALLY CERTIFIED`.
- **Reproducibility status:** `REPRODUCED`. The scripts were re-executed from a
  clean copy on 2026-12-30 and completed without error. Scripts, logs and
  software versions are provided so that readers can re-run the
  computations themselves.

## Structure of the proof

1. The curvature is positive at `phi=0` (Theorem 2) and negative at
   `phi=pi` (Proposition 5.11), for every `R>1`.
2. Every zero is simple (Lemma 5.14). This is the computational step.
3. Hence the number of zeros does not depend on `R`; it is 1 at `R=2`
   (Theorem 4, and independently step 4 of the second script).

The zero `phi_c(R)` is an analytic function of `R`. Its position is certified at
`R=2` only; its apparent decrease with `R` is not proved.

## Contents of `certificate/`

| File | Role |
|---|---|
| `theorem5_01_build_W.py` | derives the polynomial `W` from the cost function (about 2 s) |
| `theorem5_02_unique_sign_change.py` | resultant, exceptional ratios, Jacobians, count at `R=2` and `R=4` (about 2 min) |
| `theorem5_03_second_tool.py` | repeats the root counts with PARI/GP, tests the two resultant identities at random points modulo primes, confirms every isolating interval in integer arithmetic (about 1 min) |
| `F.txt`, `W.txt`, `Gamma.txt` | the polynomials, one line per term: exponents (`t`, `w`, `rho`; no `rho` in `Gamma.txt`), then the coefficient |
| `disc_Gamma_factors.txt` | irreducible factors of `Res_w(Gamma, dGamma/dw)` |
| `eliminant_w1.txt`, `eliminant_L0.txt` | the resultants on the lines `w=1` and `L=0`, coefficients from degree 0 |
| `isolating_intervals.txt` | rational intervals of width 10^-30 for the seven exceptional values of `t` |
| `theorem5_0*_log.txt` | recorded outputs |
| `numerical_crosscheck.py`, `numerical_crosscheck_log.txt` | direct minimization of the cost for 14 ratios from 1.0001 to 10^6; not part of the proof |

```
pip install sympy python-flint cypari mpmath
python3 theorem5_01_build_W.py .
python3 theorem5_02_unique_sign_change.py .
python3 theorem5_03_second_tool.py .
python3 numerical_crosscheck.py
```

Tested on Linux (Intel Xeon, 2.1 GHz) with Python 3.13, sympy 1.14.0,
python-flint 0.9.0, mpmath 1.3.0 and cypari 2.5.7 (PARI 2.15.4). Timings are
indicative.

`conjecture2_curvature_sign_change_general_R.md` keeps
the original statement of the problem (file name from before the proof).

Notation: `t=sqrt(R)`, `w=sqrt(p)`, `z=cot^2(phi/2)`,
`rho=(sqrt S1-sqrt S2)/(sqrt S1+sqrt S2)`, as in the article.
