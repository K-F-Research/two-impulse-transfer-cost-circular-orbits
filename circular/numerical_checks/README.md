# Numerical and symbolic checks

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

These scripts accompany the article. They are checks and illustrations: no
theorem relies on them.

| Script | Role |
|---|---|
| `check_identities.py` | exact symbolic check of identities used in Sections 2.7, 3.7, 3.13, 4.2-4.3 and 5.8 |
| `numerics_and_figures.py` | Tables 4, 6 and 7, numerical values of Sections 5.7, 5.8 and 7.2, Figures 1 to 4 |
| `lambert_crosscheck_R2.py` | same comparison as Table 6, written separately in double precision |
| `long_arc_symmetry_check.py` | short and long arcs with the same algebraic cost (Section 6.1) |
| `numerics_log.txt` | recorded output of `numerics_and_figures.py` |

Table 6 comes from `numerics_and_figures.py`, in 30-digit arithmetic: both
methods agree to better than 1e-18. `lambert_crosscheck_R2.py` is a secondary
check in double precision. Its differences, up to about 1e-7 for `T` and 1e-8
for `p` and the radial velocities, are the expected accuracy of a
double-precision minimization and are not the values of Table 6.

```
pip install sympy mpmath numpy scipy matplotlib
python3 check_identities.py
python3 numerics_and_figures.py .
python3 lambert_crosscheck_R2.py
python3 long_arc_symmetry_check.py
```
