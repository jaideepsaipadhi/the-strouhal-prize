# Golden ledger — Re = 65 (Sept 26)
nu = 2/65 = 0.030769 (radius units). Item 0 CLOSED by removal (PHI_RESOLUTION.md, referee CLOSED).

## REMOVED (no longer on the path)
- Item 0 (discrete Hopf point / Re_c), NF seed (nf_seed_spec.py), B4 Hopf enclosures (b4cert*), A2/A3 Re_c diagnostics.
- B3 "near-degenerate amplitude direction" as a risk item: amplitude mode damped at ~2 sigma(65) ~ 0.06 -> inverse ~17 (was ~70).
  (Still MEASURE the scaled second small singular value — see R-work 6.)
- Phi-conjugation / wedge design questions (Phi-budget lemma: no conjugation at large r; physical frame + radial N instead).

## RE-EVALUATE ONLY (formula in nu, Om, D; no new mathematics; seconds each)
Pure OU/Hermite constants are Re-INDEPENDENT and stay: ||T||, C_T, ||T0||, C_T0, C_L, T~, C_T~, ||Z||, C_L~, leak, C_chi, c1, sup->H, gaps.
Recompute with nu=2/65, D=C_D(65), Om(65):
- A (deficit amplitude) = D/sqrt(4 pi nu) ~ 2.30; R0 threshold (2A C_T~)^2 ~ 151 (< R0=200, keep 200).
- Gamma, Gamma_g, Gamma_1, Gamma_1^loc, b0_A, Z2_00, Z2_par, BS loop gain, Dv entrainment, eps0 = A/sqrt(R0).
- A3 flux formula / Oseenlet deficit flux D^2/(2 sqrt(2 pi nu R)); decay lengths 1/(2 nu Om^2), odd-k circulation length ~1/(nu Om^2 k^2) (~x1.3).
- K_ext, Lemma B Oseenlet numbers (deficit, margin, V2 radius), C_rem form.
- Group-A f0 constants that carry nu (sup|f0|, sup W|u0|, nu N f0 term, commutator 5.6e-3, E0 (nu/R0)^2).
- Scripts to re-run with the new nu: agrp_* (7), asm_* (13), mid_* (27), spec_* (8) + ~20 singletons — mechanical.

## REAL WORK (unchanged by the Re switch except where noted)
1. Spectral orbit x-bar at Re=65 (group C): physical frame, exact ring-flux closure, N ~60-75, Np ~1.14x, K ~12 (ratio ~0.27);
   seed by eps-continuation or ported harmonic-balance orbit. Integration fixes from C_GROUP_REPORT still apply.
2. Phase row: phi := conj(om1 of x-bar) (not Hopf mode); redo phase-row number and bordered sigma_min.
3. Residual Y: target loosens ~x10-19 (was 3.2e-7) once scaled ||DF^-1|| is measured; phi-strip likely passes.
4. B2 coupled certificate: 1e6-4e6 unknowns -> dense LU infeasible; needs a new certificate strategy (k0 ~52-55, M* ~51; recheck at Re=65).
5. E_int / DtN-coupled architecture: k=0 wake-corrected DtN; odd k deficit-coupled DtN + k=1,3 first-moment rows; computed true exterior DtN (A1/A2) with causal-march closure.
6. Measure scaled ||DF^-1|| on the Re=65 orbit (second small sv 1.84e-7 at Re=50 is NOT the amplitude mode).
7. Group A remaining (from rounds 8-16): f2 Gamma_g-type constant (Z2 ~3e3 binding), C_par sum, k1 tail write-up, Theorem A composition; s & Phi_nl need x-bar.
8. B3 at Re=65: k0 >~ C_U/Om and C_B recompute (C_U grows with Re); sectorial large-k bound; kernel triviality from certified B2 blocks.
9. Constants to certify in interval arithmetic (group D): EWG/Stokes/L_ext/Bessel/Olver, sup_t enclosures, wall rows, Lemma 3, T2/T5 — at nu=2/65.
10. Fix(S) parity flag (vorticity pseudoscalar vs PHASE_BORDER om0 even) — Re-independent.
## CONTINGENT
- F2 + G1 (nonexistence branch) — unchanged.
