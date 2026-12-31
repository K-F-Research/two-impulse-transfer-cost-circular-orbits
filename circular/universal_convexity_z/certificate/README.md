# Theorem 3 -- certificate

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

Two self-contained scripts reproduce every computation of Sections 5.1-5.5, starting from the cost function.

    pip install sympy python-flint
    python3 theorem3_01_build_Q.py .      # about 1 s  -> Q.txt
    python3 theorem3_02_close_proof.py .  # about 1-2 min -> Big.txt, disc_Big.txt

Tested on Linux (Intel Xeon, 2.1 GHz) with Python 3.13, sympy 1.14.0 and python-flint 0.9.0. Timings are indicative. Reference logs: `theorem3_01_log.txt`, `theorem3_02_log.txt`.

- Definition: rho = (sqrt(S1)-sqrt(S2))/(sqrt(S1)+sqrt(S2)), i.e. sqrt(S2/S1) = (1-rho)/(1+rho).
- Step 1 derives F, N_rho, P (3692 terms), G and Q (5958 terms; degrees 60, 33, 3).
- Step 2 computes Res_rho(F,Q), its factor Big (740 terms) and the degree-1807 discriminant, isolates their
  real roots in ball arithmetic, counts the zeros of Big in the domain, treats the line w=1, and checks the
  sign of N_rho at the common root on both arcs and the sign of Q at one point of the branch.
- File format: one monomial per line, exponents then integer coefficient (Q: t w rho c; Big: t w c);
  disc_Big.txt lists the coefficients by increasing degree in t.

`../certificate_data/` belongs to an equivalent formulation, with a quartic in lambda = sqrt(S2/S1); it is not needed here.
