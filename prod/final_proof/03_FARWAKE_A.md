# 03 — Group A: far-wake inverse (k = 0 exterior beyond R₀)

The source chain is A2_FARWAKE → A_GROUP_PROOF (rounds 1–3) → A_ROUND4 (rounds 4–16) → LIP_K0_RESOLUTION. All of these are in sources/.

## Structure (accepted by referees 1–16; details in the sources)

1. **Similarity variables.** Use τ = ln x and η = y/√(νx). The linearised far wake is an Ornstein–Uhlenbeck (Hermite) marching problem. Its zero mode is the momentum flux, which is the A1 border.
2. **Deficit amplitude.** The flow deficit enters through A = D/√(4πν), with ε₀ = A/√R₀.
3. **Three-component split.** Write f = f0 + f2 + k1:
   - f0 is the free exact-Oseen part, estimated in sups;
   - f2 collects the non-Gaussian products, at the first level with a polynomial weight;
   - k1 collects the Gaussian sources, estimated in the Round-7 weight.

   The tail lemma for k1 (OU maximum principle with a physical barrier) was accepted by referee 16.
4. **Constants that do not depend on ν or D.** These are unchanged at Re = 65 and remain COMPUTED-RIGOROUS:
   - ‖T0‖ ≈ 1.566 and C_T0 ≤ 1.6056;
   - C_L ≤ 1.535;
   - ‖T̃‖ ≤ 1.675 and ‖Z‖ ≤ 1.0003 (weighted);
   - the bound states and the form gap.

## Re = 65 re-certification (2026-09-26; scripts/agrp_*.py with env PPL_NU = 2/65 and PPL_D)

- **Checks.** The patched scripts reproduce Re = 50 exactly when the env vars are unset (A = 2.14392041…). Only ν and D enter.
- **Status of the numbers.** COMPUTED-RIGOROUS for each fixed D. **D itself is not yet known**, so the table below brackets it.

Chain r7a/r8c (final Round-7 weight, transferred norm):

| R₀ | D = 1.40 | D = 1.55 |
|---|---|---|
| 100 | FAIL | FAIL |
| 150 | Γ₁ 4.04, b0_A 36.9 | FAIL |
| 200 | Γ 1.68, Γ₁ 2.57, b0_A 20.1 | Γ 1.86, Γ_g 4.68, Γ₁ 3.39, b0_A 29.2 |
| 300 | Γ₁ 1.88, b0_A 12.9 | Γ₁ 2.14, b0_A 15.5 |

For comparison, Re = 50 at R₀ = 200 gives Γ₁ 2.36 and b0_A 17.7.

What the table shows:
- **R₀ = 200 is the design point, and it passes over the whole drag bracket.** Moving to R₀ = 300 halves b0_A (the lever to use if Z₀ is tight).
- **The older Round-4c second-level estimate (agrp_CL) fails at R₀ = 200 when D = 1.55** (a = 1.04). Do not revert to it.

## Open inside group A
- **Final re-run at the measured D.** Needs C_d from FreeFEM, then x̄.
- **Hand-offs that need x̄.** s (the A1 scalar), Φ_nl (A3) and the data rows G_k / ‖D_p g‖ all take x̄ as input: CONDITIONAL.
- **The annulus 100 < r < 200.** The spectral grid ends at r = 100, so this region must be covered by the computed exterior DtN (leaf 5 in 02). That leaf is MISSING.

## Re-certified at the measured drag (2026-09-26)

FreeFEM run A (Re = 65) gives C_d = D = 1.4645 (INDICATIVE; run D and then x̄ will replace it). That puts A = 2.3552 and the φ-level threshold at R₀ > 80.8.

| R₀ | Γ₁ | b0_A |
|---|---|---|
| 150 | 4.48 | 42.6 |
| 200 | 2.86 | 23.2 |
| 300 | 1.98 | 13.9 |

At R₀ = 200: Γ 1.777, Γ_g 4.368.

These values are COMPUTED-RIGOROUS for D = 1.4645. The final value of D comes from the certificate: take its enclosure and use the upper end.
