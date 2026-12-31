# Theorem 3 -- Universal Strict Convexity in the Reciprocal-Angle Variable

> **Where to start.** `certificate/` reproduces all computations of the proof given in the article (Sections 5.1-5.5) from
> the cost function, in one to two minutes. `certificate_data/` and `derivation_scripts/` belong to an equivalent
> formulation in another variable.

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

## What this folder contains

`theorem3_universal_convexity_proof.md` proves that the optimized
two-impulse transfer cost, re-parametrized in z := cot^2(phi/2) (phi being
the angular deviation from the Hohmann angle), is **strictly convex on the
entire physical domain, for every radius ratio R>1** -- not only near the
Hohmann angle, and not only for a specific ratio.

This is distinct from the
angular results of Theorems 4 and 5 (`circular/theorem_4/`,
`circular/curvature_sign_change_general_R/`): they concern curvature in the
angle phi itself, which changes sign exactly once for every R>1, while this one concerns
curvature in z, which does not change sign for any R>1. These results
describe two different functions of the same physical transfer cost and do
not contradict one another.

The proof is an exact algebraic argument: it reduces convexity to the sign
of an explicit polynomial on the physical branch of a defining quartic,
closes most of the domain by an exact modular reduction and a
rational-arithmetic positivity certificate, and closes the remaining case
by isolating the real roots of a degree-1807 resultant with certified
ball-arithmetic (an exact method, not a floating-point heuristic) combined
with a topological continuity argument.

## Status

- **Scientific status:** `PROVEN -- COMPUTATIONALLY CERTIFIED`. Every step
  of the proof rests on an exact computation (resultants, gcd, certified
  root isolation, a rational-arithmetic positivity certificate) or a
  standard topological continuity argument -- no step depends on a
  numerical approximation as its underlying justification.
- **Reproducibility status:** `REPRODUCED` (`certificate/`).

## Reproducibility note

The complete proof is that of the article (Sections 5.1-5.5), reproduced by
`certificate/`. The proof document of this folder is an earlier version of the
same argument: it does not treat the line `w=1`, settled by Lemma 5.4a of the
article.

The raw polynomial certificate data behind Sec. 4's resultant chain is
included in this repository (`certificate_data/`) and has been used for a
genuine independent re-verification, not just read and cited: the four
exact identities `A*G==RH`, `B*G==RJ`, `gcd(A,B)==1`, and `gcd(RH,RJ)==G`
have been recomputed from the stored objects -- the last two via a
freshly-run `gcd` computation, not by re-reading a previously reported
value. All four passed. `gcd(A,B)==1` is exactly the coprimality fact the
proof document's Lemma 4.2 topological-continuity argument relies on. See
`certificate_data/README.md` for the full detail and for the one piece not
re-executed: the expensive upstream resultant computation that originally
produced `RJ` from the two source polynomials.

Two further independent checks, written from the proof document's own
definitions, directly confirm the theorem's content:

1. Symbolic and dense numerical re-confirmation that the leading
   coefficient of the defining quartic, F4(t,w), is strictly positive on
   the physical domain (2000 random sample points, zero exceptions).
2. A direct, independent numerical confirmation of the theorem's actual
   conclusion: the optimized transfer cost was minimized over the
   semi-latus rectum at 8 radius ratios and 400 angles each, re-parametrized
   to z, and checked for strict convexity via second divided differences
   on the resulting non-uniform grid (3184 interior checks, zero sign
   violations).

The single most expensive step of that older chain (the resultant producing
`RJ`) was not rerun from scratch. This does not affect the theorem: the scripts
of `certificate/` rerun the article's proof entirely.

## Notation used in this folder

`R := r2/r1`, `t := sqrt(R)`, `phi := pi - Delta_theta` (consistent with
`docs/mathematical_conventions.md`). The variable `z := cot^2(phi/2)` is
specific to this folder and to `circular/theorem_4/`; see
`docs/mathematical_conventions.md`. `circular/existence_uniqueness_minimizer/`
uses `z` for `sqrt(p)` in one of its proofs, an unrelated meaning.

## Reproduction

```
cd certificate
pip install sympy python-flint
python3 theorem3_01_build_Q.py .
python3 theorem3_02_close_proof.py .
```

One to two minutes in total. See `certificate/README.md`.

Separate numerical check, not part of the proof (requires `numpy`, `scipy`,
`sympy`):

```
python3 verify_convexity_independent.py
```

Expected output: `F4>0` at 2000 sample points and no convexity violation over
3184 checked points.
