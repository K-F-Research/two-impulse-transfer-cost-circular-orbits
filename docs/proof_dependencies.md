# Proof Dependencies

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

This document maps, for each result in `circular/`, the hypotheses it
relies on and the other results it depends on. See
`mathematical_conventions.md` for the article-vs-folder numbering
correspondence before reading theorem numbers below, and
`script_article_correspondence.md` for script-level notation.

## Independent results (no dependency on another `circular/` result)

- **Article Theorem 1 -- global monotonicity**
  (`circular/global_monotonicity/`, filed internally as "Theorem 2"). Proved
  directly from the cost function's own definition; explicitly does **not**
  assume uniqueness of the minimizer `p*(phi)` (see the proof document's
  Section 3 and this folder's own README).
- **Article Theorem 2 -- strict local minimum at Hohmann**
  (`circular/hohmann_local_minimum/`, filed internally as "Theorem 1"). A
  self-contained analytic argument (five lemmas plus one local
  characterization), independent of every other folder in `circular/`. The article's own proof
  (Section 4.4) uses, in addition, the localization step of Theorem 1
  (Theorem 3.12) to confine the minimizers.

## Article Theorem 3.24 -- existence and uniqueness of the minimizer

`circular/existence_uniqueness_minimizer/` proves that, for every `R>1` and
every `phi` in `(0,pi)`, the cost function admits a unique minimizer
`p*(phi,R)`, with `C_pp>0` there. Theorem 1 does not require it. It is used by:

- **Theorems 3, 4 and 5**, to identify the certified curves with the
  physical branch (see also `circular/theorem_4/05_upper_bridge/upper_bridge_certificate.json`,
  field `branch_identification_note.closure`);
- the numerical solver (`otca_c.core`), whose root-finding returns the global
  minimum because the stationary point is unique.

## Article Theorem 3 -- universal convexity in `z`

`circular/universal_convexity_z/`. An algebraic argument reducing convexity
of `V(z)` to the sign of an explicit polynomial on the physical branch of a
defining quartic. It depends on **Theorem 3.24** (uniqueness of the
minimizer) and **Corollary 3.25** (position of the branch), which identify the physical branch, and on none of Theorems 1,
2, 4 and 5. It does not contradict Theorem 4: the two results concern the second
derivative of the same cost function in two different variables (`z`, `phi`).

## Article Theorem 4 -- certified curvature sign change (R=2)

`circular/theorem_4/` proves that the curvature determinant `H(p,phi)`
changes sign exactly once along the physical stationary branch `p*(phi)`
at the single ratio `R=2`. It depends on:

- the existence and **uniqueness** of the physical branch `p*(phi)`
  (Theorem 3.24, above);
- no dependency on Theorem 1, 2, or 3.

Internally, the proof is a region-by-region decomposition of the physical
domain into five independently certified regions (`01_lower_endpoint/`
through `05_upper_bridge/`, with cross-cutting checks in `06_global_audit/`), joined at their shared boundaries by explicit
junction certificates; see `circular/theorem_4/README.md` and
`THEOREM4_PROOF_MAP.md` for the exact decomposition and junction structure.

## Article Theorem 5 -- single curvature sign change for every R>1

`circular/curvature_sign_change_general_R/`. It depends on:

- **Theorem 2** (positive curvature at `phi=0`) and **Proposition 5.11** of
  the article (negative curvature at `phi=pi`);
- **Theorem 3.24** (uniqueness of the minimizer), for the optimal branch;
- the `t, w, rho` reduction of **Theorem 3** (the quartic `F`), not its
  conclusion;
- **Theorem 4** for the count at `R=2`. The second script also obtains this
  count directly, without the certificates of `circular/theorem_4/`.
