# dim_IMAG: the imaginary part of the exact exterior Oseen DtN form (item dtn-imag-part, math only)

Inputs: NIGHT_LOG dtn-accretivity-H1, wall-term-energy, nu-loss-placement; nul_ETA.md.
Constants: d_R=0.197 [E], nu=0.04, U0=1.18, G0=2.62, Omega=0.38249.

## 1. Setup
Harmonic k, interior annulus A={1<r<R}:
  ikOm v - nu Lap v + U.grad v + v.grad U + grad p = f,  div v = 0,  v=0 on r=1.
Exact DtN: w on E={r>R} solves ikOm w - nu Lap w + d_1 w + grad q = 0, div w=0, w=v on r=R, w->0.
The boundary condition on r=R is sigma(v)e_r = sigma(w)e_r (stress continuity) together with the convective flux, which is the exact-DtN coupling.
Define u = v on A and u = w on E. Then u is in H^1_0(D) with D={r>1}, it is continuous across r=R, and div u = 0.
Define Ut = U on A and Ut = e1 on E.

## 2. Full complex boundary form [P]
Test the exterior equation with conj(w). The outward normal of E on r=R is -e_r, and div e1 = 0, so
  B_k(v) := <DtN_k v, v> = ikOm ||w||_E^2 + nu ||grad w||_E^2 + int_E (d_1 w).conj(w).
Integration by parts gives
  Re int_E (d_1 w).conj(w) = -1/2 int_{r=R} (e1.e_r)|v|^2,
while Im int_E (d_1 w).conj(w) =: J_k has no sign.
Adding the interior convective flux +1/2 int_{r=R}(U.e_r)|v|^2 gives
  Re B_k = nu||grad w||_E^2 + 1/2 int_{r=R} ((U-U_inf).e_r)|v|^2      (this is the refereed identity (*))
  Im B_k = kOm ||w||_E^2 + J_k,   |J_k| <= |U_inf| ||w||_E ||grad w||_E = ||w||_E ||grad w||_E.
So Im B_k equals the helpful mass term kOm||w||_E^2 (same sign as kOm) plus an unsigned skew convective term. That term is bounded by exterior norms, not by annulus norms.
A bound of the form a||v||^2 + b||v|| ||grad v|| in annulus norms alone is NOT obtained; it would need exterior-extension bounds for w.
It is also not needed, as Section 3 shows.

## 3. Insertion into Lemma 1' [P, given the Lemma 1' structure]
Run Lemma 1' on the extended field u over D, with the piecewise convecting field Ut.
Since f is supported in A, <f,u> = <f,v> <= ||f|| ||v|| <= ||f|| X, where X = ||u||_D >= ||v|| and Gd = ||grad u||_D.
- Real part: (1-eta) nu Gd^2 <= (sigma0 + Delta_H1(eta)) X^2 + ||f|| X.
  This is unchanged: the trace/Young step of dtn-accretivity-H1 is applied to v on r=R. Since ||v||_A <= X and ||grad v||_A <= Gd, it holds verbatim.
- Imaginary part:
    kOm X^2 = kOm(||v||^2 + ||w||_E^2)
           <= ||f|| X + 1/2 W0 ||v||^2 + |Im int_A (U.grad v).conj(v)| + |J_k|
           <= ||f|| X + 1/2 W0 X^2 + max(U0, 1) X Gd.
  Here U0 = 1.18 >= |U_inf| = 1, and Cauchy-Schwarz is applied across A and E jointly (||v||·||grad v|| + ||w||·||grad w|| <= X Gd).
  The jump of Ut.e_r at r=R produces only the real flux term, so it contributes nothing to Im.
- Therefore
    kOm X <= ||f|| + [ 1/2 W0 + U0 sqrt((sigma0 + Delta)/((1-eta) nu)) ] X + (lower order in ||f||).
  **No additive +Delta appears.** The imaginary part of the boundary form is fully absorbed:
  - the mass part kOm||w||^2 moves to the left, which helps;
  - J_k merges into U0 X Gd.
  The resolvent bound now controls the stronger norm X >= ||v||.

Corrected constant, with the model constants sigma0 = G0 and 1/2 W0 -> G0 as in nul_ETA:
  Y0(eta) = G0 + U0 sqrt((G0 + Delta(eta)) / ((1-eta) nu)),   Delta = d/2 + d^2/(4 eta nu).

## 4. Numbers [E: model constants, d_R not enclosed; grid minimisation of a closed form, <1 s]
- eta* = 0.2225, which gives Delta_H1 = 1.189 and Y0 = 15.678.
- Baseline Y0 = 12.170, so the shift is 3.508 and the **k0 shift is 3.508/Om = 9.17, about 9.2**. The absolute value is Y0/Om = 41.0.
- This is the "~9.2, no additive term" case, so the working estimate of +12 in nu-loss-placement is replaced by +9.2.

## 5. Status and caveats
- [P] The identity for Im B_k, its decomposition into the helpful mass term plus J_k with |J_k| <= ||w|| ||grad w||, and its absorption into Lemma 1' with no additive term.
- The following conditions come from the setup: the exact exterior Oseen DtN with U_inf = e1; div w = 0; w in H^1(E), which holds for decaying k != 0 Oseen solutions (the time-harmonic kernel decays exponentially); and U0 >= 1. k=0 is not affected (kOm = 0). Negative k follows by conjugation.
- The following caveats are inherited:
  - the sups sigma0, W0, U0 are grid values;
  - d_R is not enclosed, and C_d ~ 1.4 is assumed;
  - the model substitution sigma0 = G0;
  - omann.py DtN rows versus the exact DtN is OPEN, so the result applies to the exact DtN, not to the discrete rows;
  - the wall-term/annulus caveats of Lemma 1'.
- The joint Young split in the imaginary part is not optimised; the possible gain is a few tenths of a harmonic.
- No MORNING_RUNS entry: nothing computational is needed.
