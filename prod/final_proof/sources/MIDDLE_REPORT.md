# MIDDLE_REPORT: bridging lemmas for Route B (Re=50 cylinder, NK)

Sources: MIDDLE_LOG.md (all ~110 items to line 2413), the mid_* files, ASM_THEOREM.md (§§3–12) and MORNING_RUNS.md. Nothing was run to write this report. This version supersedes the 06:59 report, which covered log lines up to 1258; that report is kept as mid_report_prev_0659.bak.md.

Status words used below:
- **RIG**: proved, with constants done by hand or interval arithmetic.
- **PROVED/float**: the proof is refereed, but the constant is a floating-point evaluation.
- **IND**: indicative or estimated.
- **OPEN**: not done.

## 0. MORNING_RUNS (middle team)

| Entry | Status | What it closes |
|---|---|---|
| mid_k0Fi_cert | APPROVED | rigorous C_grad(±1) (float preview 404.0; a 7 s iv smoke run already gives M1 ≤ 343.03) |
| mid_k0Fo_cert | APPROVED | the same, uniformly in Ω ∈ [0.380, O+] (O+ ≤ 0.437 keeps the budget of 467) |
| mid_kge2_blocks | APPROVED | sup over \|k\| ≥ 2 of C_grad (float 284.8; k ≥ 81 is covered by Lemma U, D ≤ 89.3) |
| mid_k0Fxs_cert | REJECTED | would close sup-over-x of the exterior T_A, T_B; rejected for unbounded runtime at a 1% margin and no rounding lemma |

No middle-team run has been executed. Everything that depends on these runs is float until they run.

## 1. Bridging lemmas: status

### A. Proved (ACCEPTED or ACCEPTED_WITH_CAVEATS) and usable as they stand

**Time tail (N5.3)**
- Items: lemma1-t, -hilbert, -fix, -inputs, c3, adj-check, n53.
- Result: ‖𝒟⁻¹‖ ≤ C_f/(k₀Ω − Y₀).
- Requires the k-dependent DtN symbol γ_k.
- Pinned values (kpin): K = 8, k₀ = 36, k₀ − K = 28.
- C_ω* ≤ 7.93 (R=100) and 4.00 (R=25) at Ω_lo = 0.3825. **RIG**: mpmath.iv, together with Lemma M monotonicity and ntx-G1.
- C_E ≤ 20.0 and 16.43. **RIG**: iv. The earlier "16.4" was not an upper bound.
- ĉ_E = 2A_u^E ρ_t^{−28}·max(C_E, C_ω*). PROVED (pnorm, pnorm28).

**Spatial tail and coercivity (N5.4)**
- Items: coercive, coern-*, hw-full.
- Coercivity holds on the annulus and in the exterior for k ≠ 0.
- n₀ ≈ 37–73 physical modes. **IND**.

**Truncation, norms and Schur closure (N2, N5.5)**
- Items: trunc, tb-*, ty-*, ms-*, nt-*, n55, divcert, cdf, cplh, ndh, prow.
- The closure form is θ = ‖A⁻¹B‖‖D⁻¹‖‖C‖ < 1. PROVED.
- E_g ≤ 3.21e3. RIG.
- E_Q = 1.515. RIG.
- R_K is finite and exact.
- Only the transport row couples Q to P.

**Bordering (N5.0)**
- phase-VV: δ_B ≤ β*/(1 − β*p). PROVED.

**Exterior, k ≠ 0 (N5.6)**
- Debye remainder ρ̂ = 1.59e-5 for |k| ≤ 5. RIG (Arb).
- Oseen-kernel ratio bounds, proved by hand:
  - HK∞: C_HK = 1 for all m and all k.
  - HE: C_E = 5.1164.
  - HKG: gradient factor ≤ 1.106.
  - These are PROVED/float, from mpmath closed forms.
- Mirror/DtN-defect functionals: bmir (Thm M) and bmirH (a Hilbert trace norm that is M-free and R-free). PROVED.
- Bookkeeping: each r > R entry is counted exactly once.

**Lemma A / R2 (asm7, lemA-*)**
- FFA Lemma A0 covers all x ∈ ℝ², so red flag R2 is closed.
- Two-layer form: K(2,25) ≤ 0.9068 and K_Γ(25) + K_Γ(100) ≤ 4.01. RIG (hand, directed rounding).
- FFA §4 was missing a factor 2 in Z₀. This is fixed.
- Outer layer, conditional on G7-ext: 1.8136 a₁d₁ + 2.6833 a₁² + 0.4496 α₁δ₁.

**k=0 kernel constants**
- k0-gradout: K_F = 650, J_N = 6479.
- k0gradcirc: B(a|z|) with no r cap; limsup 20.21.
- k0-Fnorm, Fh, Fj, Fx, Fxk:
  - F ≤ max(ā, b̄)‖h‖_X, with c = 1 in the §9.1 sum norm.
  - Exterior correction: T_A ≈ 19.9, νT_B ≈ 0.68 (float; the sup over x is sampled).
- lamb-const: C_Lamb ≤ 800. PROVED/float.
- cylcorr (Lemma S₀, Lemma B), cylcorr25, capfix: Ĉ_B = 34.39 at R=25 (analytic; 96.3 at R=200).
- Lemma H: C_H = 5.1011.
- tail-mweight: w_m ≤ 11.624 + 2.1552(|m| + ½). This replaces the invalid 12.2 + 1.08|m|.

**Regularity (T2)**
- Items: T2reg, T2circ, T2cite, T2ext.
- Lemma T2 gives a classical C^∞ solution, analytic in t.
- The circulation row G_k = ν∮∂_rω_k = 0 (weight 1/(2πν)) replaces the need for decay.
- Reading G: F is posed on all of r > 1, and the DtN lives only inside A.
- Theorem numbers are marked VERIFY-NUMBER; they have not been checked against the books.

**Exterior DtN defect (tauR)**
- The defect is additive: ≤ (1/ν)·sup Ŵ|G_θ| = 50·a₁g₁. It is not a factor "× b_in".
- Open: the row weight (Ŵ vs W²) is inconsistent between ASM_LIPSCHITZ and ASM_YNORM_K0DTN.

**Convention and structure**
- k0conv: the exterior ω₀ is derived as ω_P + ω_c[α], and the I2 value-matching rows replace the k=0 DtN row. Caveat: the row count still has to be recounted.
- lamboseen:
  - Drop the k=0 W|∇ψ| row.
  - Constraint Σα_n/κ_n = 0 is NECESSARY.
  - One missing K-mode w* has been identified.
- walpha: the Z₂-optimal weight is λ = C_H.

### B. Proved NEGATIVE results (obstructions, all accepted)

1. **k0F-jconv: j = 0 is not perturbative at any R.**
   - Model wake: ā₀ ≥ D/√(4πν) ≈ 1.97, and b̄₀ ≈ 1.7 at R=200 and 3.5 at R=50.
   - This gives q₁ ≈ 920 ≫ 1.
   - The sufficient Neumann condition fails by about 3 decades. This does not prove that the operator is non-invertible.
2. **k0-budget, Lemma P: rescaling cannot fix the 0↔±1 loop.**
   - No row rescaling brings the loop gain below ρ(Γ) ≳ 2e5·ō₁ (IND).
   - The coupling must go into A.
3. **k0-lip: L_quad = ∞ at σ = 1/4.**
   - The F row grows upstream like r^{1−2σ}.
   - σ = 1/2 is required, which costs 14.2× in the k ≠ 0 residual weight at R=200.
4. **gcyl: the cylinder-factor gap.**
   - The only proved factor is 27.6 (1 + C_B). The 1e-10 budget needs ≤ ~4.7.
   - The true ratios are about 1.4–1.8 (IND, lower bounds only).
   - The α route requalifies: ‖α‖₁ can exceed the field by e^{2aρ} (7.5e10 at ρ = 1). So "+5.1011‖α‖" and the β coordinates need a trace norm instead of ℓ¹-α.
5. **k0Fx-Xnorm: two routes fail.**
   - The "X_tail ↪ sup" option in ASM §2.2 is false.
   - The P→tail cross term diverges on the unbounded exterior. The Schur block therefore lives on 1 ≤ r ≤ R.
   - c = 1 fails on the R-b path, because b₀ is dropped.
6. **k0F2: C_grad is not monotone in k.** Lemma U and the block lemma replace the monotonicity argument.
7. **T2circ: the uncapped k ≠ 0 weights do not force Γ_k = 0.** A G_k row is required.
8. **bmir-dtnrow: the implemented DtN rows are not the proved ones.**
   - The implemented rows (spec_core l.242–266) are strong-collocation Robin rows with an FD ∂_ξ, not the weak-conormal rows.
   - The correction C_{k,m} is nonzero. It is small only for k ≥ 29; at low k the prefactor is about 50–2e3.
9. **etacoup-m1/m1b: ASM_ETACOUP is missing coupling terms.**
   - It omits the k←k∓1 terms and the |m| ≥ 3 terms.
   - Corrected with the min(div, non-div) form: O(1/R) decay, conditional on H_mom.
10. **coerx-norm-glue: REJECTED** (Im z identity false). schurk survives only as a conditional result.

### C. Gaps (open leaves on the middle side)

- G1: a sharp trace-extension lemma (cylinder factor ≤ 4.7), or an α route in trace norm.
- G2: an exterior k=0 inverse that is non-perturbative about ū₀ (the jconv consequence).
- G3: the leaf (L-αw), the α-tail in ℓ¹_w. No existing bound controls Σ|m||α_m|.
- G4: a rounding lemma plus hand domain-cutting for mid_k0Fxs, i.e. rigorous sup over x of T_A and T_B.
- G5: gradient rows for |m| > 25.
- G6: the Debye block for |k| > 5.
- G7: an FD-defect bound for the implemented DtN rows, and a Γ-trace bound on q.
- G8: T_3(x̄) ≤ 2e-5, and the k=1 wake-sheet strength γ̃. Both need x̄.
- G9: the H_mom hypothesis, and G7-ext (α₁, δ₁).

## 2. Plug-in to ASM_THEOREM (dependency tree)

```
THEOREM
├ T1 ⇐ N                              OPEN
├ T2 regularity                       PROVED (T2reg+T2circ+T2ext); needs G_k row in F, reading G adopted, cites VERIFY-NUMBER
├ T3 u→e1                             PROVED given X
├ T4 Fix(S)                           PROVED (all rows equivariant, mid-norms)
├ T5 non-triviality                   trivial once N closes (r ≲ 2e-5 ≪ 0.185)
└ N p(r)<0
  ├ N1 x̄ spectral orbit               MISSING (forward) — numerical binding input
  ├ N2 ‖F(x̄)‖_Y                        methods PROVED; eval MISSING; target ≤1e-9, hard cap λ_amp²/4
  ├ N3 Ω̄, r_Ω                          output; mid constants need Ω̄−r_Ω ≥ 0.380 (C_grad) / 0.3825 (C_ω*)
  ├ N4 Lip/Z₂                          Lip ≤1 k≠0 (ASM §10.3); k=0 quadratic: L_quad=∞ at σ=1/4 → σ=1/2 needed (OPEN decision)
  └ N5 ‖A‖, Z₀
     ├ N5.0 bordering                  PROVED form; transversality IND
     ├ N5.1 coupled LU                 MISSING (forward ccert)
     ├ N5.2 spectral DF                MISSING; implemented DtN rows ≠ proved rows (G7)
     ├ N5.3 time tail                  PROVED; C_ω*, C_E RIG; Y₀ IND
     ├ N5.4 spatial tail               PROVED annulus + k≠0 exterior; α-tail leaf (L-αw) MISSING (G3)
     ├ N5.5 Schur θ<1                  PROVED form; numbers MISSING; block on 1≤r≤R only
     ├ N5.6 exterior
     │   ├ k≠0: Debye |k|≤5 RIG; HK∞/HE/HKG PROVED/float; |k|>5 OPEN
     │   ├ Lemma A (R2) RIG ≤4.01; τ_R additive ≤50a₁g₁ (row weight unsettled)
     │   ├ C_grad(±1) ≤404, |k|≥2 ≤285: float, APPROVED runs pending
     │   └ exterior T_A≈19.9, νT_B≈0.68: float (sup_x sampled; G4)
     └ N5.7 k=0 exterior inverse       OPEN, BLOCKING (jconv, Lemma P, gcyl) — G1, G2
```

## 3. NK inequality, every input

The target is (1 − Z₀)² > 4 Z₂ Y₀*, with Z₂ = ‖A‖·Lip and Y₀* ≤ ‖A‖‖F‖. The working cap is ‖F‖ < 1/(2B²·Lip).

| Input | Value | Status |
|---|---|---|
| Lip (k ≠ 0) | ≤ 1 | RIG (ASM §10.3) |
| Lip (k = 0 quadratic) | ∞ at σ = 1/4; finite at σ = 1/2 (c_F ≤ 1) | RIG negative; σ = 1/2 not yet adopted |
| Lip used in budgets | 4.666 or 3.167 | IND |
| ‖F(x̄)‖_Y | target 1e-9; the FD orbit sits at 3e-2 | spectral value MISSING |
| ‖A‖ lower bound | ≥ (1 − Z₀)/\|λ_amp\|, λ_amp ∈ [−0.04, −0.02] | PROVED, conditional; λ is IND |
| B_base | 50–100 | IND |
| B_0 (k=0 row) | K_F = 650, J_N = 6479, C_Lamb ≤ 800, C_Φ C_tot = 1242.15, E_m = 8.06 | PROVED/float |
| Cylinder factor | 27.6 proved; ≤ 4.7 needed | **GAP (G1)** |
| C_grad(±1), \|k\| ≥ 2 | 404 and 285 against a budget of 467 | float; APPROVED iv runs pending |
| Exterior T_A, νT_B | 19.9 and 0.68 | float |
| Lemma A | ≤ 4.01 (a₁² coefficient); K(2,25) ≤ 0.9068 | RIG |
| τ_R | ≤ 50·a₁g₁ | PROVED; g₁ needs x̄ |
| Z₀: time tail | C_f/(k₀Ω − Y₀); C_ω* ≤ 7.93, C_E ≤ 20.0 | form and constants RIG; Y₀ IND |
| Z₀: Schur θ | 2^{3/4} g_B C_ext d c′ < 1 | form PROVED; numbers MISSING |
| E_g, E_Q | 3.21e3, 1.515 | RIG |
| Debye exterior | 1.59e-5 | RIG for \|k\| ≤ 5 |
| η_coup tail | C_1(200) = 490; needs T_3 ≤ 2e-5 | PROVED form; T_3 unmeasured |
| k=0 perturbative loop | q₁ ≈ 920 | IND model; the sufficient condition fails |

Budget verdicts from accepted items. All are IND, because B is only a lower bound:
- α route: cap 2.19e-9 (closes), but the α route is now requalified.
- Dirichlet route with Ĉ_B on the e row: 5.5e-11 (fails by 1.8×).
- Dirichlet route with Ĉ_B on b₀ as well: 1.75e-12 (fails).
- Perturbative k=0: fails by about 3 decades.

## 4. Binding input

**Mathematical.** The binding input is **N5.7, the k = 0 exterior block.** Three accepted results together show that neither perturbation nor reweighting can close it:
- jconv: q₁ ≈ 920.
- Lemma P: row rescaling does not help.
- gcyl: the proved cylinder factor is 27.6, against ≤ 4.7 needed.

What is needed is either a non-perturbative Oseen-about-ū₀ inverse carried inside A, or a sharp trace lemma with factor ≤ 4.7 (G1, G2). A second, smaller decision is needed alongside it: σ = 1/2 for the k=0 quadratic, since L_quad = ∞ at σ = 1/4.

**Numerical.** The binding input is **x̄ (N1)**. Every data constant needs it: ā, b̄, g₁, γ̃, T_3, Y₀ and ‖F‖.

## 5. Remaining items (assembly side, asm_)

1. Decide the k=0 exterior strategy: A-internal ū₀-Oseen inverse or trace norm. Also adopt σ = 1/2 or an equivalent, and redo the budget with its 14.2× residual cost.
2. Apply the T2ext §5 replacement to ASM_THEOREM §2.3 and N5.6 (reading G).
3. Add the G_k circulation row.
4. Fix the §2.1 x₂-parity typo: even k gives odd ω_k and ψ_k.
5. Settle the k=0 ω-DtN row: it is a ∂_r row, and its weight must be chosen as Ŵ or W². τ_R scales linearly with that choice.
6. Recount the rows for the I2 matching (k0conv caveat 1).
7. Confirm that the D/mass row encodes Σα_n/κ_n = 0.
8. Strike the "X_tail ↪ sup" option from §2.2. Pose the Schur block on 1 ≤ r ≤ R, with the exterior closed by the DtN.
9. Rewrite ASM_ETACOUP:
   - add the k←k∓1 terms and the |m| ≥ 3 terms, using the min(div, non-div) form;
   - make k-uniformity explicit.
10. Reword mid_asm7 Y₀/Z₀: τ_R is additive, not "× b_in".
11. Specify the forward DtN rows and bound their FD ∂_ξ defect. Alternatively, switch to weak-conormal rows (bmir-dtnrow).
12. Add the (L-αw) leaf to N5.4, with a consistent |m| ≤ 24 split.
13. Confirm that u_E is k = 0 only, or add ∫ω_E,k to (Z_k).
14. Referee ASM_T2REG Lemma 3.2. Prop E3 depends on it.
15. Run the three APPROVED middle-team runs in the morning. Then require a certified N3 with Ω̄ − r_Ω ≥ 0.3825.
