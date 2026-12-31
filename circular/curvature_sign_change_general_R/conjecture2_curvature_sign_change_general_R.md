# Problem Statement -- Single Curvature Sign Change for Every R>1

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

> **This statement is proved.** It is Theorem 5 of the article (Section 5.8).
> The file name dates from before the proof, when the statement was a
> conjecture. See `README.md` and `certificate/`.

## Statement

Let `V_R(phi) := min_p C(p,phi)` be the optimized two-impulse transfer cost for
radius ratio `R>1`.

**Theorem 5.** *For every `R>1`, `V_R''(phi)` has exactly one zero `phi_c(R)` in
`(0,pi)`. It is simple, `V_R''` is positive before it and negative after it, and
`phi_c` is an analytic function of `R`.*

For `R=2` this is Theorem 4 (`circular/theorem_4/`), which also encloses the
zero rigorously.

## Why it is not a mechanical extension of the R=2 proof

The certificates of Theorem 4 (endpoint limits, interval mesh, Krawczyk box) are
computed for `R=2`. Repeating them on a grid of ratios would only cover finitely
many values of `R`. The proof of Theorem 5 is uniform in `R`:

1. `V_R''` is positive at `phi=0` (Theorem 2) and negative at `phi=pi`
   (Proposition 5.11), for every `R>1`.
2. In the variables `t = sqrt(R)`, `w = sqrt(p)`, `rho` already used for
   Theorem 3, every zero of `V_R''` is shown to be simple (Lemma 5.14), by exact
   resultants and certified root isolation.
3. The number of zeros therefore cannot change with `R`, and it is 1 at `R=2`.

## Status

- **Scientific status:** `PROVEN -- COMPUTATIONALLY CERTIFIED`.
- **Not certified:** the position of `phi_c(R)` for `R != 2`. The values in
  Table 4 of the article are numerical.
- **Not proved:** that `phi_c(R)` decreases as `R` increases, as the
  computations suggest.

## Notation

`R`, `phi`, `w := sqrt(p)`, `t := sqrt(R)`, `z := cot^2(phi/2)`, `rho`: see
`docs/mathematical_conventions.md`.
