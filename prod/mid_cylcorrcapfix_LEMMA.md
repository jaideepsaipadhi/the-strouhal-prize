# mid-cylcorrcap-fix (prefix mid_cylcorrcapfix_): erratum to mid_cylcorrcap_LEMMA.md §1(c)
Pure math. The only evaluation is 1/√tanh1 (a one-line float). No MORNING_RUNS entry.
Notation as in mid_cylcorrcap_LEMMA.md: h=1, d=r−x₁≥0, Ŵ_c²=(1+r)(1+min(d,1)), Ŵ_h²=(1+r)(1+tanh d).

## 0. The error (retracted)
§1(c) claimed S_c=(1+min(d,1))^{-1/2}=min(S₀,(1+h)^{-1/2}). This is false. Since t↦(1+t)^{-1/2} is decreasing, S_c = **max**(S₀,(1+h)^{-1/2}). A max of supersolutions is not a supersolution in general, so the comparison argument in §1(c) is void. **RETRACTED:** the "hard-cap f₀ unchanged" claim and the hard-cap Ĉ_B column (32.63 / 45.84 / 64.47 / 90.78). Those numbers are no longer proved values.

## 1. Weight comparison (ASM_WNORM (i)) [PROVED]
Lemma W. For all d≥0: tanh d ≤ min(d,1) ≤ tanh d / tanh 1. Hence
  Ŵ_h ≤ Ŵ_c ≤ Ŵ_h/√tanh1,  with 1/√tanh1 = 1.14588 ≤ **1.1459**.
Proof. The inequality tanh d ≤ min(d,1) is elementary. For d∈[0,1], tanh is concave on [0,∞), so tanh d ≥ d·tanh1, i.e. d ≤ tanh d/tanh1. For d≥1: 1 ≤ tanh d/tanh1 because tanh is increasing. Next, 1+min(d,1) ≤ 1+tanh d/tanh1 ≤ (1+tanh d)/tanh1, since 1 ≤ 1/tanh1. Multiply by (1+r) and take square roots. ∎

## 2. Hard-cap results routed through the smooth cap [PROVED]
Set T̂_• := sup_θ Ŵ_•(R,θ)|v(R,θ)|. By Lemma W, T̂_h ≤ T̂_c.
(a) Barrier (i). The smooth barrier S_h is a classical supersolution (§1(h), referee-VERIFIED) and gives Ŵ_h|v| ≤ T̂_h f₀(ρ). Therefore
  Ŵ_c|v| ≤ 1.1459·Ŵ_h|v| ≤ 1.1459·T̂_h f₀(ρ) ≤ **1.1459·T̂_c f₀(ρ)**.
(b) Lemma B. The smooth-cap statement sup_{r≥R} Ŵ_h|v| ≤ Ĉ_B,h T̂_h holds with Ĉ_B,h as in the analytic smooth column. The same argument gives
  sup Ŵ_c|v| ≤ 1.1459·Ĉ_B,h·T̂_c,  i.e. hard-cap constant ≤ 39.41 (R=25), 55.55 (50), 78.28 (100), 110.36 (200). These are rounded up.
(c) Lemma H. This part is unaffected. It used only Ŵ ≤ W, and Ŵ_c ≤ W holds, so C_H = 5.1011 (R=25) for either cap.
(d) κ, K₀ and Q̂ (§2) did not use §1(c) and stand as referee-verified.

## 3. Binding designation
ASM_WNORM, ASM_NORM_RB, ASM_K0CAP and ASM_K0CX2 all use Ŵ = Ŵ_h (h=1). **The binding constant everywhere downstream is Ĉ_B := 34.39 at R=25 (smooth cap, analytic Q̂ bound).** At other R the values are 48.47 (50), 68.31 (100) and 96.31 (200). The hard-cap numbers in §2(b) are only for a consumer who insists on Ŵ_c, and no current consumer does. Never use 32.63 or the quad columns.

## 4. Status
VERIFIED (by hand): Lemma W and the chain in §2. The factor 1.1459 is a float evaluation of 1/√tanh1 = 1.145877…, rounded up. INHERITED/OPEN: the float-level (not interval) evaluation of 34.39; the √R growth of Ĉ_B; gradient rows. The question of whether max(S₀,const) is a viscosity supersolution is not needed and is not addressed.
