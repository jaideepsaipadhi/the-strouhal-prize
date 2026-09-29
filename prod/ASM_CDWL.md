# ASM_CDWL — asm-cd-WL: cylinder/Γ correction C_D for output weight Ŵ_L = Ŵ/(1+ln(1+ρ/R)) (asm_cdwl_, round 1, awaiting referee)
Pure math. Only computation: a <1 s floating evaluation of closed forms (inline, not saved). No MORNING_RUNS entry.
Notation as in ASM_K0CYL / ASM_RBWB: L = ∂₁ − νΔ, ν = 0.04, E = {ρ=|x| > R}, Γ = {ρ = R}, Ŵ² = (1+ρ)(1+tanh σ), σ = ρ − x₁, ℓ = ln(1+ρ/R), Ŵ_L = Ŵ/(1+ℓ).
Lh = 0 in E, h → 0 at ∞, M := sup_Γ Ŵ|h| (= sup_Γ Ŵ_L|h|, since ℓ = 0 on Γ). Wanted: sup_E Ŵ_L|h| ≤ C_D^L·M.

## 1. Lemma CL [PROVED, given Lemma C Ŵ-variant (K0CYL §3(v), accepted with caveats)]
C_D^L(R) ≤ max( √(2e), C_D(R)/(1+ln(1+ρ*/R)) ),  where 1+ρ* := C_D(R)²(1+R)/2, C_D = Lemma C constant.
Proof.
(a) On Γ, Ŵ ≥ √(1+R) (tanh σ ≥ 0), so |h| ≤ M(1+R)^{-1/2} on Γ. Constants are L-harmonic; the weak max principle on E∩B_ρ (ρ → ∞, h → 0) gives |h| ≤ M(1+R)^{-1/2} on E. With the cap Ŵ ≤ √(2(1+ρ)):  Ŵ|h| ≤ √(2(1+ρ)/(1+R))·M.
(b) Lemma C (Ŵ variant): Ŵ|h| ≤ C_D·M on E.
(c) So Ŵ_L|h| ≤ M·min(F₁(ρ), C_D)/(1+ℓ), F₁ := √(2(1+ρ)/(1+R)).
  d/dρ ln(F₁/(1+ℓ)) = 1/(2(1+ρ)) − 1/((R+ρ)(1+ℓ)) ≥ 0 once ℓ ≥ 1 (because 2(1+ρ)/(R+ρ) ≤ 2 for R ≥ 1). For ρ ≤ (e−1)R, F₁/(1+ℓ) ≤ F₁ ≤ √(2e).
  So on [R, ρ*] the bound is ≤ max(√(2e), F₁(ρ*)/(1+ℓ(ρ*))), and on [ρ*, ∞) it is ≤ C_D/(1+ℓ(ρ*)). Also F₁(ρ*) = C_D. ∎
Numbers (δ = 0.012, c₀ = 0.09372, floating):
| R | C_D (Lemma C) | ρ*/R | C_D^L bound |
|---|---|---|---|
| 50 | 1999.0 | 2.04e6 | **128.7** |
| 200 | 4008.3 | 8.07e6 | **237.1** |
That is 15.5× / 16.9× below C_D. The step is elementary; the only inputs are Lemma C and the cap.

## 2. Assembled k=0 exterior constant in the RBWB (option b) pairing [PROVED given accepted inputs]
In (R) of K0CYL with Ŵ_L output: sup_E Ŵ_L|ω| ≤ Ĉ·G + C_D^L(sup_Γ Ŵ|φ| + sup_Γ Ŵ|T1_Eg|). On Γ, Ŵ = Ŵ_L, so sup_Γ Ŵ|T1_Eg| ≤ Ĉ·G with the accepted RBWB Ĉ = C_ΦĈ_tot = 909.7 (R=200) / 909.3 (R=50). Whole-plane kernel only; the RBWB caveats carry over.
  e₀^L ≤ Ĉ(1+C_D^L) = 909.7·238.1 ≈ **2.17e5 (R=200)**; 909.3·129.7 ≈ **1.18e5 (R=50)**. Compare e₀ ≈ 4.95e6 (K0CYL, W weight).
Trace row (DtN/Schur) coefficient: C_D^L on sup_Γ Ŵ|φ|.

## 3. How good is this? [ESTIMATED, heuristic]
Lower bound: Ŵ-data allow |h| ≈ (2R)^{-1/2} on the whole downstream half of Γ away from the axis. Advected along x₂ ≈ R/2, it stays O(R^{-1/2}) up to x₁ = cR with c ≲ R/(16ν). There Ŵ ≈ √(2cR) and ℓ = ln(1+c), which gives Ŵ_L|h| ≈ √c/(1+ln(1+c)). At c ≈ 1.5R this is **≈ 1.6 (R=50), 2.6 (R=200)**, and it grows like √R/ln R. So the true C_D^L lies in roughly [2, 237] at R=200. The cap on Ŵ means that Ŵ-data are NOT small on the flanks, so C_D^L cannot be O(1) uniformly in R. The log weight still removes the ln(ρ/R) growth of the near-axis wake.
The gap between 237 and the heuristic ~3–10 comes from Lemma C's √R near-field (K0CYL; CDLN N2). Closing it needs a new barrier (CDLN §5 sketch adapted to Ŵ: flank density ~R^{-1/2}). NOT done.

## 4. Status
| piece | status |
|---|---|
| sup_E Ŵ_L\|h\| ≤ C_D^L sup_Γ Ŵ\|h\|, C_D^L ≤ 128.7 (R=50), 237.1 (R=200) | PROVED given Lemma C (Ŵ); numbers floating (K₀ at one point) |
| e₀^L ≤ 909.7(1+C_D^L) ≈ 2.17e5 (R=200), 1.18e5 (R=50) | PROVED given the accepted RBWB constant |
| true C_D^L ~ √R/ln R, ≈ 2.6 at R=200 | ESTIMATED |
| L♯₀ variant, Hölder part of e_L | NOT covered (same as K0CYL/RBWB) |
