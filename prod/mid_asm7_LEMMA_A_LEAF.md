# mid_asm7 — Replacement leaf for ASM_THEOREM §7 R2 / N5.6 "K_ext(25) ≈ 2.4 (Lemma A)"
Status: MATH (hand), no computation beyond evaluating closed forms (double precision, not interval).
Source results reused (accepted): FFA_LEMMA_A §2 Lemma A0, §3 (D-in), §4 (A-Lamb) [ff3-lemmaA, ff3-lemmaA-fix];
mid-lemmaA-geom (R2 -> A0 mapping, ACCEPTED_WITH_CAVEATS; caveat (1) is what this leaf fixes).

## 1. Replacement text (to paste over ASM_THEOREM lines "K_ext(25) ≈ 2.4 (Lemma A) [PROVED form; DOUBT]" and red flag R2)

**Lemma A (corrected, two-layer form).** Hypotheses:
- (H1) 2 ≤ R0 < R; k := 1/(2ν) (= 12.5 at ν = 0.04); E = free-space steady Oseen tensor.
- (H2) (D-in) a, b ∈ {v̄_{±1}, h_{±1}} satisfy on the CLOSED annulus R0 ≤ r ≤ R:
  |a| ≤ a_a Ŵ⁻¹ ≤ a_a(1+r)^{-1/2}, |ω_a| ≤ d_a Ŵ⁻³ ≤ d_a(1+r)^{-3/2} (same for b). These are X-seminorm sups; nothing on r > R is used.
- (H3) Source f = −[(a·∇)b + (b·∇)a]·1_{R0<|y|<R} (sharp cut on BOTH circles).
Conclusion, for ALL x ∈ ℝ² (including R0/2 < |x| ≤ R0 and the rows r = R):
  sup|E∗f| ≤ K(2,R0)(a_a d_b + a_b d_a) + [K_Γ(R0) + K_Γ(R)] a_a a_b.     (A-bil)
Quadratic case a = v̄1, b = v̄_{−1} = conj v̄1:
  sup|u| ≤ 2 a1 d1 K(2,R0) + a1² [K_Γ(R0) + K_Γ(R)].                          (A-quad)
Constants: K(q,R0) as in FFA Lemma A0; K_Γ(ρ) = ½[2√(π/2)+4+log(2kρ)+4√(πk/2)√(2ρ)+√(π/2)]/(1+ρ).

**Proof.** Lamb: (a·∇)b+(b·∇)a = ∇(a·b) + ω_b a^⊥ + ω_a b^⊥. (i) Volume part: |ω_b a^⊥ + ω_a b^⊥| ≤ (a_a d_b + a_b d_a)(1+|y|)^{-2}
on the annulus; extend by 0 and apply Lemma A0 (q = 2, support |y| > R0, uniform in x) -> K(2,R0)(a_a d_b + a_b d_a).
(ii) Gradient part: E∗∇ = 0 on H¹ data (∂_jE_ij = 0, E symmetric), so E∗(1_A ∇φ) = −E∗(φ∇1_A) = two single layers,
∮_{|y|=R0} E n φ dS − ∮_{|y|=R} E n φ dS, φ = a·b. By (H2) on the closed annulus, |φ| ≤ a_a a_b/(1+ρ) on |y| = ρ, ρ ∈ {R0, R}.
The FFA §4 layer bound (arc of circle radius ρ inside B(x,s) has length ≤ πs; kr ≤ 1 refinement of §1) uses only ρ ≥ 2,
so it applies verbatim with R0 -> R. Sum -> [K_Γ(R0)+K_Γ(R)] a_a a_b. ∎
Why the old one-layer form was wrong: the R-circle layer disappears only if the source continues past R with the same
bounds, i.e. only under (D-ext) (G7/H1, OPEN). With (D-ext) one may replace K_Γ(R) by 0 and the annulus by r > R0.

## 2. Z0 coupling form (Fréchet derivative) — note the factor 2
DF_ext[h] = B(h1, v̄_{−1}) + B(v̄1, h_{−1}), with h_{−1} = conj h1 (real fields), so both terms share (a_h, d_h):
  sup|E∗DF_ext[h]| ≤ 2[ K(2,R0)(a1 d_h + a_h d1) + (K_Γ(R0)+K_Γ(R)) a1 a_h ].     (A-Z0)
FFA §4's printed Z0 version omits this 2 (it bounds one term). Correction PROVED (triangle inequality).
Z0 entry (k = 0 <- k = ±1):
  Z0^{A} ≤ B_in · τ_R · 2[ K(2,R0)(a1 + d1) + (K_Γ(R0)+K_Γ(R)) a1 ] · ‖h‖_X-normalised,
where a_h, d_h ≤ ‖h‖_X (seminorm weights of X), B_in = b̃/(1 − b̃ ε(R)) (ASSEMBLY single-R form; b̃ = 29.3 is the
OLD-norm INDICATIVE value, wrong norm pair per ASM_K0 M5), and τ_R = cost of turning a sup-bound on u = E∗f into the
Y-norm of the DtN-row defect (trace + ∂_r trace at r = R, weighted). τ_R is NOT PROVED (FFA §6 item 2); writing
"× b_in" alone, as the task statement / old Prop. D does, is only valid once τ_R is supplied.
Residual (Y0) entry: Y0^{A} ≤ τ_R · [2 a1 d1 K(2,R0) + a1²(K_Γ(R0)+K_Γ(R))] (x̄ data), before multiplying by ‖A‖.

## 3. Numbers (closed forms, double precision, k = 12.5; NOT interval)
| R0, R | K(2,R0) | K_Γ(R0) | K_Γ(R) | K_Γ sum |
|---|---|---|---|---|
| 25, 100 | 0.9067 | 2.683 | 1.318 | 4.001 |
| 25, 200 | 0.9067 | 2.683 | 0.922 | 3.606 |
| 100, 200 | 0.2247 | 1.318 | 0.922 | 2.240 |
No Re = 50 values of a1, d1 exist (no spectral orbit): no numeric coupling size claimed.

## 4. Downstream consumers (must be updated to (A-quad)/(A-Z0))
1. ASM_THEOREM §4 tree N5.6, k = 0 leaf "Prop. D: ‖L0⁻¹‖ ≤ b_in/(1−η_in) + K_ext A1² b_in" and sub-leaf "K_ext(25) ≈ 2.4":
   delete; A1² term goes to Y0 (§2 residual), the linear term to Z0 (§2 A-Z0). Red flag R2 -> CLOSED modulo τ_R and with K_Γ sum.
2. ASM_THEOREM §5 (I1) Z0 bullet "exterior η terms (N5.6)": add Z0^{A}. (I2) Y0: add Y0^{A}.
3. ASM_K0.md (K0-Y) [line ~58, "K_near·G1·A1(R)²"] and (K0-Z) [line 60, "2·K_near(R)·G1·A1(R)·κ_W"]: the K_near·G1 route
   (gradient form, M2) is superseded by the Lamb form, which needs no G1; replace by (A-quad)/(A-Z0) with the τ_R caveat.
4. ASM_K0.md (K0-Z2) and ASM_LIPSCHITZ §6 L_ext (line 107-113, "2K_ext/W²", and its GAP at r = R): Lipschitz constant of
   DF_ext is 2[2K(2,R0) + K_Γ(R0)+K_Γ(R)]·τ_R (bilinear in (h,h')); the r = R log GAP is closed by A0 uniformity.
5. MID_EXTERIOR §1 Lemma A-op (i) K_A(R) and §2 A-res: these are the flux/div-form alternative; if Lemma A (Lamb/sup) is
   used instead, its constants above replace K_A only after τ_R. Do not add both (double count).
6. ASM_THEOREM §7 R6 (A1 amplitude convention): (A-quad) uses a1 = sup Ŵ|v̄1| for the complex harmonic v̄1 (|v̂1|
   convention). With 2|v̂1| convention multiply the a1² and a1d1 terms by 4 and (A-Z0) by 2.

## 5. Verified vs open
PROVED (hand): (A-bil), (A-quad), (A-Z0) incl. the factor 2 and the second layer. VERIFIED (1 s eval): table.
OPEN: τ_R (weighted DtN-row defect from sup u, incl. ∂_r u at r=R); (D-ext); interval constants; a1, d1 at Re = 50.
