# mid_asm7x — Do the Lemma-A seminorms a_h, d_h sit below ‖h‖_X with weight 1? (item mid-asm7-Xweights)
Pure math. The only computation was a <1 s evaluation of closed forms. No MORNING_RUNS entry.
Answers referee caveat (1) on mid-asm7-R2-patch (MIDDLE_LOG l.1535).

## 1. Definitions being compared
- Lemma A (H2) (mid_asm7_LEMMA_A_LEAF §1), on the annulus R0 ≤ r ≤ R:
  a_h := sup Ŵ|h_{±1}|,  d_h := sup Ŵ³|ω(h_{±1})|.
- X, adopted k≠0 weights (ASM_THEOREM §10.2-KW / ASM_KW §5, R-b, σ = 1/4; ρ = 1 per ASM_THM_RHO, in general ρ ≥ 1):
  a_X = Σ_{k≠0} ρ^{|k|} sup Ŵ²V|∇ψ_k|,  d_X = Σ_{k≠0} ρ^{|k|}|k| sup Ŵ³V|ω_k|,  V = (1+r)^σ,
  and ‖h‖_X = a_X + b + c + d_X + e + graph terms, so a_X + d_X ≤ ‖h‖_X.
  Here |∇ψ_k| = |u_k|, and Ŵ² ≥ 1+r (ASM_KW conventions).

## 2. Lemma (weight check) [PROVED]
On r ≥ R0, for real h (h_{−1} = conj h_1, so the k = ±1 sups coincide):
  a_h ≤ α‖h‖_X,  α := (2ρ)⁻¹(1+R0)^{−1/2−σ};    d_h ≤ δ‖h‖_X,  δ := (2ρ)⁻¹(1+R0)^{−σ}.
Proof. Ŵ|h_1| = (ŴV)⁻¹·Ŵ²V|∇ψ_1| ≤ (1+R0)^{−1/2−σ} sup Ŵ²V|∇ψ_1|. The k = +1 and k = −1 terms of a_X both carry
ρ, so 2ρ sup Ŵ²V|∇ψ_1| ≤ a_X. The d case is the same, with V⁻¹ ≤ (1+R0)^{−σ} and |k| = 1. ∎
Without the realness pairing, drop the factor 1/2. With the uncapped §9.1 weights (a in W, d in W³), Ŵ ≤ W still
gives α, δ ≤ (2ρ)⁻¹.
**Verdict: weight 1 is VALID (α, δ ≤ 1 whenever ρ ≥ 1 and R0 ≥ 0), so the printed Z0 line is correct but loose.** No κ_W
enlargement is needed. The X weights only help here, since they are stronger than the Lemma-A weights on r ≥ R0.
Caveat: the input weights are the X-norm weights. κ_W from ASM_K0 is an input/output ratio at the k = 0 side and belongs
in τ_R (Y0 output norm), not here.

## 3. Restated Z0^A (sharp weights)
From (A-Z0), 2[K(a1 d_h + a_h d1) + KΓ a1 a_h], with K = K(2,R0) and KΓ = K_Γ(R0)+K_Γ(R):
  Z0^A ≤ B_in·τ_R·2[ α(K d1 + KΓ a1) + δ K a1 ].
Since this is linear in (a_X, d_X) and a_X + d_X ≤ ‖h‖_X, it can be sharpened to
  B_in·τ_R·2·max{α(K d1 + KΓ a1), δ K a1}.
Here a1 and d1 are background sups in the Lemma-A weights on the annulus (not X seminorms).
Closed-form values (σ = 1/4, ρ = 1, real h):
| R0 | α | δ |
|---|---|---|
| 25 | 0.0434 | 0.2214 |
| 100 | 0.0157 | 0.1577 |
So compared with the weight-1 line, the a_h channel gains about 23× and the d_h channel about 4.5× at R0 = 25.
(Double α and δ for complex h. With the 2|v̂1| amplitude convention, apply the leaf's §4 item 6 factors.)

## 4. Status
- PROVED: §2 lemma and the restated Z0^A.
- VERIFIED (1 s eval): the α and δ table.
- OPEN (unchanged): τ_R; B_in in the correct norm pair; a1 and d1 at Re = 50.
- Dependence: uses the R-b decision (§10.2-KW, pending referee). If σ changes, α and δ follow the formula.
