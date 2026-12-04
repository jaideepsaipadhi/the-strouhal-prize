# 753 — Second Arnoldi pass on the deflated map: the 0.6–0.81 band, and two neutral strip modes

Script `scripts/a412/floqd.py` (ARPACK on Q E Q, Q = 748's orthogonal deflation + real-field restriction;
k=14, ncv=36, 81 matvecs, ≈ 90 min). Vectors `/tmp/floqd_vecs.npy`.

Multipliers of the deflated map, by modulus:

  1.0000, 1.0000 (real, exact to 1e-8)
  0.7861 (pair, −0.606 ± 0.501i), 0.7854 (real, negative), 0.7655 (pair), 0.7630 (pair), 0.7066 (real)
  0.6043 (pair), 0.5506 (pair)

1. The 0.6–0.81 band. Seven multipliers between 0.70 and 0.79 that 744's Arnoldi never resolved. This is the
   0.81 rate seen in 749/752. Adding them to the deflation basis (dim 13 → 20) leaves a spectral radius of 0.604
   on the complement, so the 752 planning numbers improve as predicted: ≈ 14 periods to converge instead of 33.

2. Two neutral modes, |μ| = 1 exactly, NOT the phase mode. Their overlap with 744's phase-block span is 1e-6.
   Both live almost entirely in the strip state z0 (block share 0.995), concentrated on the lateral boundary rows
   y = ±12 (row norms 0.70/0.66 and 0.76/0.60 on rows 0/N, ≈ 0.15 on the next rows, ≈ 0.004 near the inflow
   column), with their maxima mid-strip in x. Boundary-row data are not dead: perturbing only rows 0 and N
   changes the interior strip state and the other blocks after one period (`cons.py` test), so these are not
   spurious unused dofs like Im(m=0). A quick search for a conserved linear functional among strip-row sums,
   y-moment, circulation and emission records (10 samples) found nothing clean. That search was too small to
   rule anything out.

Why this matters more than cost. A multiplier exactly 1 means I − E is singular on these directions. The
periodic-orbit equation is then degenerate there unless (a) these are artefacts of the strip's lateral boundary
condition, in which case the boundary condition must be fixed, or (b) they are genuine neutral directions (a
conserved quantity of the linearized discrete model), in which case NK needs the matching left functionals and
an unfolding constraint, exactly as for the phase. 749's random-vector decay was partly settling onto this
neutral floor: its z0 norm at k = 16 (0.064) matches the expected share of a random unit vector on two
boundary rows (≈ 0.04–0.06).

Next: compute the two left vectors (adjoint subspace iteration on Q Eᵀ Q, ≈ 60 adjoint maps) and read off the
conserved functional; then decide BC artefact vs genuine.
