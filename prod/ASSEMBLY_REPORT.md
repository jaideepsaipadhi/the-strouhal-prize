# ASSEMBLY_REPORT (v2, 2026-09-25 ~13:15): Route B (NK), Re = 50, assembly team

Sources: ASSEMBLY_LOG.md (read to the last referee entry, asm-u0s3-bdry), ASM_THEOREM.md, ASM_LEDGER.md v3 (the single ledger), the ASM_* notes, and asm_nk_inputs_real.json. This version replaces v1 (06:54), which is kept as ASSEMBLY_REPORT_v1_0654.md.bak.
Every status below is taken from the referee line, not from the worker's claim.
MORNING_RUNS: the assembly side has **no PROPOSED or APPROVED entry** (asm_thm_1 was WITHDRAWN). The APPROVED entries in that file belong to the middle team (mid_k0Fi_cert and its variants).

## 1. Target
ν = 1/25. There is a Fix(S) time-periodic solution with Ω* ∈ Ω̄ ± r0, so St = Ω*/π (D = 2, w_Ω = 1; CLOSED).

## 2. Dependency tree with the status of each leaf
Status key:
- PROVED: refereed pure math.
- REDUCED: the logic is done, and named constants remain.
- INDIC: floating-point numbers, or a wrong norm, R or Re.
- OPEN: no valid route yet.
- DEAD: an accepted negative result.

```
THEOREM
├─ T2 regularity (NK zero → classical NS solution)          REDUCED. T2REG §1, §3.0–3.2, §3.4(a,b) and §4 ACCEPTED.
│     Prop 3.3 (uniqueness across r=R) REJECTED until full Cauchy data (ψ,∂rψ,ω,∂rω) are matched. §3.4(c) OPEN.
├─ T3 decay u→e1                                            PROVED given x ∈ X (a₀ correction at k=0 accepted)
├─ T4 Fix(S) reduction, parity                              PROVED (asm_r7_parity)
├─ T5 non-triviality (ω1* ≠ 0, minimal period)              PROVED as an implication. Numeric check waits for r0.
└─ N  NK inequality
   ├─ N0 NK lemma, F exactly quadratic ⇒ r* = ∞              PROVED (asm-nk-lemma)
   │     harness asm_nk_check3: REDUCED (no sign/range validation, Z2=0 not handled)
   ├─ Norms X/Y: R-b, σ=1/4, R-b weights for k≠0             PROVED design (asm-kneq0-weight-decision)
   │     k=0 Y0 row: redesigned wake-scale Hölder row (ASM_Y0R) ACCEPTED as target; "no log" only ESTIMATED.
   │     Radial-weight options (a),(b), Lamb log-split D1^L/A1^L, V-a: all DEAD.
   ├─ N1 certified spectral center x̄ at Re=50                 OPEN (forward). The FD orbit has |F|=52 under exact Λ.
   ├─ N2 ‖F(x̄)‖_Y                                            OPEN. The form is fixed (flux rows; k=0 ψ-interface row in ℓ²_n).
   ├─ N3 Ω̄                                                   OPEN. INDIC: 0.382 (FD) vs 0.451; one interval not fixed (C8/O2).
   ├─ N4 Lip(DF) = max(1+l1+m1, 1+θ_H L_q, l2+m2) + L_ext + L_mix
   │     L_q ≤ 1.527 PROVED. L_ext ≤ 49.13·ā1 (R=200), 194.2·ā1 (R=50): PROVED formula, but ā1 is MISSING.
   │     Y0R path: L_ext = 25.4·C_A + 1.40 (R=50), and C_A has no value.
   │     m1 ≤ 873–2.3e3, m2 ≤ 3.4e5–1.1e7 (float). l1 ≈ 1.4e4|k| (poor). l2, L_mix, C_sec: MISSING.
   └─ N5 ‖A‖ and Z0 (bordered inverse)
      ├─ N5.0 border, injectivity, Fredholm index 0          REDUCED (the H1 isomorphism L_ref is needed in the final norm pair)
      ├─ N5.1 coupled finite-block certificate               OPEN. ccert REJECTED. N5.2 spectral operator: OPEN.
      ├─ N5.3/5.4 tails, Schur/band                          REDUCED (structure). k0 ≥ 64–72, M ≥ 44–78. All numbers INDIC.
      │     H4 on the exterior (k_min): OPEN
      ├─ N5.6 exterior coupling
      │   ├─ k=0 kernel: C_ΦC_tot = 1234.4 (R=200), 1242.15 (R=25); C_u 26.7–29.2   PROVED (float quadrature, whole plane)
      │   ├─ Thm V: sup|u0| ≤ 48.35·sup W²|g|                 REDUCED (trace-correction h-velocity, b̄1 missing)
      │   ├─ cylinder: C_D ~ √R PROVED; e0 ≈ 4.95e6 at R=200  REDUCED, and fatal for the Schur step as constituted
      │   ├─ k=0 moment rows: n≥2 bounded; n=1 unbounded on X0 (DEAD). The DtN-row identity has gaps G1 (log far field)
      │   │     and G2 (outflow layer on Γ, O(√R·e)), so "|m1| ≤ 0.416 G" must not be quoted.
      │   ├─ η_coup, sup-weight Neumann                       DEAD (every subexponential weight, R ≤ 200)
      │   ├─ ū0 inside the exterior operator L♯ (F3/UA1)      OPEN. ε_k: the Theorem-2 bound does not close for k=1..4; ε_k = ∞ on L².
      │   └─ anisotropic pair η^α_β (UA2)                      OPEN. Weight facts PROVED; the convolution lemma is unproved.
      ├─ N5.7 k=0 inverse, div(W⁻²)⊕ℝ → W                    REDUCED (whole plane). Mean-flow loop E6: μ≈1.97, so Neumann fails. OPEN.
      └─ wake group A1–A3 (A_GROUP_PROOF)                     CONDITIONAL. C_T ≤ 2.067 and ‖T‖ ≤ 2.064 are ACCEPTED only if the
            Gaussian-erf constants are interval-certified. V′(0)=0 is decided. The forcing constant, ε_ell, s, C_tr and Φ_nl are OPEN.
```

## 3. The NK inequality with every input filled
Closing condition: (1 − Z0)² > 2·‖A‖²·Lip·‖F‖_Y. Radius r0 ≈ ‖A‖‖F‖/(1 − Z0). Enclosure St ∈ (Ω̄ ± r0)/π.

| input | rigorous | indicative | binding? |
|---|---|---|---|
| ‖F(x̄)‖_Y | MISSING (no center) | none measured. Target ≤ 1e-9 (≥ 2.4e-10 needed under the Ŵ cap). | not in principle |
| ‖A‖ | MISSING. Only the lower bound ‖A‖ ≥ (1 − Z0)/\|λ_amp\| is PROVED. | 50–150 (old norms), up to 5e3 | **yes** |
| Lip(DF) | formula PROVED. L_q ≤ 1.527; L_ext ≤ 194.2·ā1 (R=50) | 25–1e3, but l2 could reach ~1e7 (β_k unbounded) | secondary |
| Z0 | MISSING | the current decomposition gives ≥ 1 (e0·‖E0n‖ ≈ 7.3e5·a1 at R=50, and η_coup ≫ 1) | **yes** |
| Ω̄ | MISSING | 0.382 or 0.451 (unreconciled) | no |
| necessary cap | ‖F‖ < λ_amp²/4 ≈ 1e-4 to 4e-4 (λ_amp is estimated) | | |

Every numeric field in asm_nk_inputs_real.json still reads MISSING, so the inequality **cannot be evaluated**. None of the four core inputs has a rigorous value.

## 4. Binding input
**Z0, and with it ‖A‖, which fails on the k ∈ {0, ±1} wake/exterior coupling.**
- Every isotropic or capped radial weight fails on the k=0 wake. Seven accepted negative results make this one obstruction.
- Sup-weight η_coup is DEAD.
- The cylinder correction grows like √R, so enlarging R does not help.
- Two live routes remain: UA2 (an anisotropic weight pair) followed by UA1 (ū0 inside L♯, with the wake flux as a bordered unknown), and the Y0R wake-scale Hölder row. Both are unproved.
- If UA2's 2D convolution lemma fails, the truncated exact-DtN problem (J2) becomes the ceiling of the theorem.
- ‖F‖ binds only because N1 and N2 do not exist yet.

## 5. Remaining assembly-side items (math only)
1. UA2: prove the convolution lemma η^{-1/2}_{-1/2} * η^{-a}_{-b} ≲ η^{-1/2}_{-1/2} and its gradient analogue. This is the decisive item.
2. UA1: define ε_k from the resolvent, prove the L²→sup transfer, add the single layer at r=R to T3, and build the k=0 block from steady Oseen (c♯0 = 0).
3. k=0 DtN n=1 row: close gaps G1 (far-field flux → 0) and G2 (the outflow-layer term on Γ), or border m1 as a scalar unknown.
4. Y0R: extract the Gaussian constants for "no log", treat the Hölder row near Γ_R, and bound C_A.
5. The mean-flow loop E6: a variable-speed parametrix or an anisotropic ∂1 treatment. Also the ASM_BOUT cylinder term.
6. Lipschitz inputs l2 (β_k, t_k), L_mix, C_sec. A sharper dispersive l1.
7. Schur on the R-b path: the e-row of 𝒟⁻¹, H4 on the exterior (k_min), and G_h and c.
8. T2 Prop 3.3: match the full Cauchy data. Also T2 §3.4(c).
9. Harness: sign/range and MISSING rejection, and the Z2 = 0 case (needs a new asm_ file).
10. Final interval pass over every float constant (K0F, MPRIME, DTNM1, C_T integrals, C_ΦC_tot at the adopted R).

Waiting on the forward team: N1 spectral orbit, N2 certified residual, ā1 and b̄1 and the orbit sups (B8), λ_amp and ‖P_amp‖, and a coupled spectral certificate to replace ccert.

**Verdict.** The skeleton is complete and refereed: F is exactly quadratic, the NK lemma holds, the parity and T3 are proved, and T2 is mostly proved. **No NK input is rigorous.** The binding obstruction is Z0 < 1 on the k=0 and k=±1 wake coupling. Its only open routes are UA2→UA1 and Y0R, and both are unproved.
