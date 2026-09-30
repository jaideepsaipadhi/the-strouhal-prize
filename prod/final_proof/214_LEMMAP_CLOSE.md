# 214. Lemma P closeout: δ-uniform comparison (all m), certified α/γ/β̂ incl. δ ↓ 0, exterior trace bound, 105 gauge fix

Inputs: 203 (Lemma P, §3–4 + Referee), 209 (§1 Step 4_w, §3, §4 + Referee), 210 (Referee: 0F), scripts pin203b.py, tail209.py, g3_209.py.
New script: `scripts/lemmap214.py` (items 1–2 RIGOROUS: python-flint arb, acb.integral, monotone enclosures on a 120-interval cover of
(0, δ₀]; item 3 numbers float, same label as g3_209). Run: `python3 lemmap214.py 0.1` (0.4 s). Edited: 105 l.56 (backup
105_PARAMETRIX.md.bak_v51). Setting: smoothstep S(t) = 3t² − 2t³, layer [1, 1+δ], ring S = [S₀, S₁]; κ := (S₁² − S₀²)/(4π).

## 0. Verdict
| item | status |
|---|---|
| 1. Lemma P, \|m\| ≥ 13, δ-uniform incl. δ ↓ 0 | **CLOSED** (δ ∈ (0, δ₀], δ₀ = 0.1: every δ used by g3_209). Comparison is now against a rigorous *lower* bound of the exact m = 0 constants, not sampled IND values. Bonus: **m = 1..12 also CLOSED** by the same route (finite-S majorant), so A* = a₀, B* = β₀ on (0, 0.1] rigorously |
| 2. α, γ, β̂ | **CERTIFIED (arb), with corrections**: α = 26.0 is **false** (a₀√δ → √678.6 = 26.04995 as δ ↓ 0); certified **α = 26.05**. β̂ = 14.5 ✓ (14.49286). γ = 13.5 is **false on δ₀ = 0.1** (13.5531); certified **γ = 13.56** (γ ≤ 13.5 holds for δ₀ ≤ 0.08: 13.4547). Ext: α 10.2762, β̂ 5.7172, γ 5.3465 (209's 5.34 slightly low) |
| 3. Exterior trace bound | **PROVED**: ‖u‖²_{L²(1<r<1+δ)} ≤ 2δ‖u‖_{L²(r>1)}‖∂_r u‖_{L²(r>1)} (whole plane, no wall). Plus whole-plane Lemma P for m ≠ 0 is trivial (a_m = 1, β_m = 0). New T1 aggregate: Ωβ̂√2·δ₀K^{1/4}√(TY) replaces Ωγδ₀^{3/2}K^{1/2}Y. **Cost ×1.11–1.14 on T1** (float). E_{e→c} itself stays **REDUCED** (exterior far-field sups, 209 §2) |
| 4. 105 gauge text | **FIXED** (ψ(1) = 0, core free flux 0F, X constant ψ₀(1) = 0, Ê output cut in the same gauge) |

## 1. m = 0 in closed form (the key new fact)
For m = 0, v_g = G̃e_θ, G̃ = r⁻¹∫_r^{S₁}gs ds, K := ∫_S gs ds; G̃ = K/r on r < S₀. On S, (rG̃)′ = −gr gives the identity
  |∇v|² = G̃′² + G̃²/r² = g² − (G̃²)′/r  ⇒  ‖∇v‖²_S = ‖g‖² + 2πK²/S₀².
Adding [1+δ, S₀] (2πK²((1+δ)⁻² − S₀⁻²); the S₀⁻² terms **cancel**) and the ramp layer, every g-dependence except ‖g‖² is through K,
and sup K²/‖g‖² = κ (Cauchy–Schwarz, attained at g ≡ const). Hence, **exactly**:
  **a₀²(δ) = 1 + 2πκ[(1+δ)⁻² + q(δ)/(2π)],   β₀²(δ) = 2πκ·δ·P₀(δ)**,  q(δ) = 2π∫₁^{1+δ} r[((φ/r)′)² + φ²/r⁴]dr (ramp energy, φ = S((r−1)/δ));
in the variable s = (r−1)/δ:
  δ(a₀² − 1)/(2πκ) = δ/(1+δ)² + T₁ − 2T₂ + 2T₃,
  T₁ = ∫₀¹S′²/(1+δs), T₂ = δ∫₀¹SS′/(1+δs)², T₃ = δ²∫₀¹S²/(1+δs)³, P₀ = ∫₀¹(1−S)²/(1+δs).
Check vs pin203b (float Gram): δa₀² = 675.23627 / 646.59523 / 460.86121 at δ = 0.01 / 0.1 / 1 — agrees to 1e-11.
Limits: T₁(0) = ∫36t²(1−t)² = **6/5**, P₀(0) = ∫(1−S)² = **13/35**, T₂, T₃ → 0:
  **δa₀² → 0.6(S₁² − S₀²),  β₀²/δ → (13/35)(S₁² − S₀²)/2.**  Core: 678.6 → a₀√δ → 26.04995; β₀/√δ → 14.49286. Ext: 105.6 → 10.27619; 5.71714.

**Monotonicity in δ (all on δ < 1):** T₁ ↓ (1/(1+δs)); T₂ ↑ (∂_δ[δ/(1+δs)²] ∝ 1 − δs > 0); T₃ ↑ (∝ 2 − δs > 0); P₀ ↓; δ/(1+δ)² ↑.
So on [δ_a, δ_b]:
  δ(a₀² − 1)/(2πκ) ∈ [min_{ends}δ/(1+δ)² + T₁(δ_b) − 2T₂(δ_b) + 2T₃(δ_a),  δ_b/(1+δ_b)² + T₁(δ_a) − 2T₂(δ_a) + 2T₃(δ_b)],
  β₀²/(2πκδ) ∈ [P₀(δ_b), P₀(δ_a)],
and on the first cell (0, δ₁] the δ_a-values are the limits (6/5, 0, 13/35). A one-line global bound also follows from
T₂ ≥ δ/(2(1+δ)²) (∫SS′ = ½): δ(a₀² − 1) ≤ 2πκ(6/5 + 26δ²/35), i.e. δa₀² exceeds its δ ↓ 0 limit by at most δ + O(δ²).

## 2. Item 2 — α, γ, β̂ (sup over δ ∈ (0, δ₀], arb, cover of 120 geometric cells from 1e-9 plus (0, 1e-9])
α = sup √δ·a₀, β̂ = sup β₀/√δ, γ = sup β₀ℓ(δ)/δ^{3/2} with ℓ(δ) = (2δ/π)√(2(1+δ)) (203; γ-cell bound uses P₀(δ_a)·√(1+δ_b)).
| δ₀ | core α | core β̂ | core γ | ext α | ext β̂ | ext γ |
|---|---|---|---|---|---|---|
| 0.1 | **26.04995** | **14.49286** | **13.55306** | 10.27619 | 5.71714 | 5.34641 |
| 0.08 | 26.04995 | 14.49286 | 13.45473 | 10.27619 | 5.71714 | 5.30762 |
| 0.05 | 26.04995 | 14.49286 | 13.30475 | 10.27619 | 5.71714 | 5.24846 |
| used in 209/g3_209 (IND) | 26.05 | 14.49 | 13.53 | 10.28 | 5.72 | 5.34 |
| the "26.0 / 13.5 / 14.5" of the task | **26.0 FAILS** (sup is the δ ↓ 0 limit 26.04995 > 26) | 14.5 ✓ | **13.5 FAILS at δ₀ = 0.1**, ✓ for δ₀ ≤ 0.08 | | | |
- α and β̂ are attained only in the limit δ ↓ 0 (δa₀² and β₀²/δ are decreasing, cf. 675.2 at 0.01, 646.6 at 0.1): the sampled grid
  (δ ≥ 1e-6) happened to catch them to 5 digits, but the sup is the limit. γ is attained at δ = δ₀ (√(1+δ) growth).
- These are A*, B* (sup over **all** m) because of §3: m ≥ 1 is dominated by m = 0 rigorously on (0, 0.1].
- **Certified values to use: α = 26.05, β̂ = 14.50, γ = 13.56 (core, δ₀ = 0.1); ext 10.28 / 5.72 / 5.35.** g3_209's 13.53 → 13.56 changes
  ‖E_c‖ by < 0.1 % (γ-term is minor at the optimal δ₀); not rerun here.
- Remaining IND in the Lemma-P → E chain: none from pinning. (Orbit constants: 209's pol_k16/POD caveat unchanged.)

## 3. Item 1 — Lemma P for |m| ≥ 13 (and m = 1..12), δ-uniform
**Majorant monotone in δ.** In tail209's majorant (walls: inner z = K_in u_<, outer z = K_out u_>) write z₁ = |K_in|2m(1+δ)^m. Then exactly
  δ·Q_in = z₁²(2s₁ + s₂ + s₁δ)²π(2+δ),   P_in/δ = z₁²((s₁+1)² + m²δ²)π(2+δ)   (s₁ = 3/2, s₂ = 6),
both increasing in δ; outer: δQ_out = y₁²(2s₁+s₂+s₁δ/(R−δ))²π(2R−δ) ≤ …·2πR, P_out/δ likewise, y₁ = |K_out|w₁(δ) increasing. So
sup_{δ' ≤ δ_b} δ'(a_m² − 1) and sup β_m²/δ' are bounded by the δ_b-evaluation (with 2πR). Together with §1's lower bounds for
δ(a₀² − 1) and β₀²/δ on each cell, the ratio is enclosed on every cell, including (0, 1e-9] (limit values; δ ↓ 0 is covered because both
sides carry the same δ^{∓1} scaling — exactly the referee's point, now written).

**Monotone in m (m ≥ 13, any δ ≤ 3).** Factor by factor in the 209 closed forms: |K_in|_{m+1}/|K_in|_m ≤ 1/S₀ (the factors m/(m+1),
√((2m−2)/2m), corr ratio are ≤ 1), so z ratio ≤ (1+δ)/S₀ ⇒ Q_in ratio ≤ ((1+δ)/S₀)², P_in ratio ≤ ((1+δ)/S₀)²(14/13)².
|K_out| ratio ≤ S₁/R and w₁ ratio ≤ (14/13)R/(R−δ) ⇒ Q_out, P_out ratios ≤ (S₁/(R−δ)·14/13)²(14/13)². Bound (arb): **core 0.3574,
ext 0.0464 < 1**, so sup_{m≥13} = the m = 13 value, componentwise.

**Results** (max over all cells of δ ∈ (0, 0.1]; majorant / rigorous m = 0 lower bound):
| | (a₁₃² − 1)/(a₀² − 1) | β₁₃²/β₀² |
|---|---|---|
| core R = 100 | ≤ 1.71e-9 | ≤ 4.11e-10 |
| ext (inner wall, R = ∞) | ≤ 2.6e-32 | ≤ 7.7e-33 |
**Lemma P m-tail: CLOSED** (all |m| ≥ 13, all δ ∈ (0, 0.1], δ ↓ 0 included; both sides rigorous).

**m = 1..12 (bonus, same route).** Finite-S Cauchy–Schwarz version of the majorant: |K_in| ≤ (∫_S s^{1−2m}ds/2π)^{1/2}/(2m(1−R^{−2m}))
(∫ = log(S₁/S₀) at m = 1; uses |u_>| ≤ (R/s)^m), |K_out| ≤ ((S₁^{2m+2} − S₀^{2m+2})/((2m+2)2π))^{1/2}/(2mR^m(1−R^{−2m})); rest as above.
| m | 1 | 2 | 3 | 4 | 6 | 12 |
|---|---|---|---|---|---|---|
| core: a-ratio / β-ratio ≤ | 0.189 / 0.045 | 2.8e-2 / 6.7e-3 | 5.7e-3 / 1.4e-3 | 1.2e-3 / 2.8e-4 | 5.5e-5 / 1.3e-5 | 7.4e-9 / 1.8e-9 |
| ext: a / β ≤ | 0.195 / 0.045 | 4.9e-4 / 1.2e-4 | 1.3e-6 / 3e-7 | 3.3e-9 / 7.8e-10 | 2.3e-14 | 9e-30 |
All < 1 ⇒ **A*(δ) = a₀(δ), B*(δ) = β₀(δ) on (0, 0.1], RIGOROUS.** (209's "m ≤ 12 IND via pin203b" is superseded. The failure 209 saw for ext
at δ = 3 is outside the range used.) Restriction: statements hold for δ ≤ δ₀ = 0.1; g3_209's optimiser only uses δ₀ ≤ 0.1, and δ_k ≤ δ₀.

## 4. Item 3 — exterior: trace bound replacing 203's wall-layer (W2) row
X is whole-plane (105: "It is whole-plane … used only on supp χ₂"), so ℓ(δ) (1-D Poincaré from u = 0 at r = 1) is unavailable.

**Lemma T (trace).** For u ∈ H¹(ℝ²) (vector or scalar) and δ > 0:
  **‖u‖²_{L²(1<r<1+δ)} ≤ 2δ‖u‖_{L²(r>1)}‖∂_r u‖_{L²(r>1)} ≤ 2δ‖u‖‖∇u‖.**
*Proof.* By density take u ∈ C_c^∞. F(r) := ∫₀^{2π}|u(r,θ)|²dθ has F(∞) = 0, F′ = 2Re∫ū·∂_r u dθ, so for r ≥ 1
F(r) ≤ 2∫_r^∞∫|u||∂_r u|dθds ≤ (2/r)∫_r^∞∫|u||∂_r u|s dθds ≤ (2/r)‖u‖‖∂_r u‖ (Cauchy–Schwarz). Then ∫₁^{1+δ}F(r)r dr ≤ 2δ‖u‖‖∂_r u‖. ∎
(Constant 2δ, no (1+δ) factor; for an H¹ limit both sides are continuous.)

**Whole-plane Lemma P.** m = 0: gauge ψ₀(1) := 0 (a constant — legal); ⟨ψ₀, g⟩_S = ⟨u_θ, G̃⟩_{r>1} + 2πψ₀(1)G̃(1)·1 and the boundary term
vanishes; v_φ = φG̃e_θ is solenoidal, supported in r ≥ 1, so a₀, β₀ are **identical** to §1 with S₂ (the region r < 1 is never used).
m ≠ 0: v_g = ∇^⊥z, z the whole-plane solution of −Δz = g (u_< = r^m, u_> = r^{−m}), ∇^⊥z ∈ Ḣ¹, ‖∇∇^⊥z‖ = ‖Δz‖ = ‖g‖, no layer:
**a_m = 1, β_m = 0** (needs ε measured by the whole-plane Stokes inverse, which is X's Step-3 K). So the exterior Lemma P needs only the m = 0
layer at r = 1, and u₁ = u there (data supported in r ≥ ρ_a = 28.9 ⇒ μ = 0, W2).

**T1 aggregate (209 Step 4_w with Lemma T).** Per harmonic, B*(δ_k)‖u_k‖_layer ≤ β̂√δ_k·(2δ_k‖u_k‖‖∇u_k‖)^{1/2}; with δ_k = δ₀(K/|k|)^{1/2},
Σ_k k²·2β̂²δ_k²‖u_k‖‖∇u_k‖ = 2β̂²δ₀²K Σ|k|‖u_k‖‖∇u_k‖ ≤ 2β̂²δ₀²K·T·‖∇u‖ ≤ 2β̂²δ₀²K^{1/2}TY. Hence
  **T1_ext = C_χ[Ωα δ₀^{−1/2}K^{−1/4}X + Ωβ̂√2·δ₀K^{1/4}√(TY)]**  (replaces the γ-term; constant γ_tr := √2β̂ = 8.086 ext).
Rate: optimising δ₀ still gives K^{−1/4} (X ~ K^{−3/4}, √(TY) ~ const).
| K | 120 | 240 | 960 | 7680 | 1.23e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|---|---|
| T1/C_χ trace form | 24.65 | 11.33 | 4.211 | 1.603 | 0.663 | 0.377 | 0.209 |
| T1/C_χ 203 wall form (invalid for X) | 22.16 | 10.25 | 3.789 | 1.423 | 0.584 | 0.331 | 0.184 |
| ratio | 1.112 | 1.105 | 1.111 | 1.127 | 1.135 | 1.137 | 1.137 |
(Ω = 0.4355, certified pol_k16 constants as g3_209; float.) So ext T1 grows ~11–14 %; with C_χ = 4.130, T1_ext(120) ≈ 102 (was ≈ 91.5 in the
97.5 row of 209); the ext x·y ≤ 2.5 threshold moves up by ≈ (1.14)⁴ ≈ ×1.7 in K. Not re-swept (T2/T3 unchanged in form).
- C_χ and Λ_S (209 §2e) are adjoint constants over the **core** test space (E_{e→c} is measured in core data norms, v|_{r=1} = 0), so they
  are unaffected by X being whole-plane. If instead the residual is measured in a whole-plane dual, m ≠ 0 test fields are unpinned and the
  rigorous replacement is C_χ ≤ √((3/(aL))² + (6/(aL²))²) = 9.062 (Hardy ‖v/r‖ ≤ ‖∇v‖/|m|), Λ_S ≤ S₁ = 24 — flagged, not needed if the
  core-norm reading is right.
- The walled-exterior variant (y_direct2's x-block, inner wall, R = ∞) is also covered by §3 (ext rows), but it is not the operator X.
- **Status: Lemma T PROVED; exterior Lemma P PROVED (constants rigorous); E_{e→c} REDUCED** (still needs 209 §2's exterior far-field sups
  on [100, R_e] and [ρ_a, ρ_b] — group-A mean flow).

## 5. Item 4 — 105 gauge text
105 l.56 ("circle mean of ψ_m at mid-ring 0 for m ≠ 0, ψ₀(mid-ring) = 0") replaced (backup .bak_v51) by: ψ|_{r=1} = 0 (only the m = 0
constant is free; ψ_m, m ≠ 0, fixed by u_{r,m} = imψ_m/r); core m = 0 flux ψ₀(R₂) **free** (0F, 72 P3 / BASIS_SPEC, single-valued
pressure) — physical parametrix is 0F, not y_direct2's 0Z clamp; X output gets ψ₀(1) = 0 before 𝒞_{χ₂}; **Ê (high-k tail) output is cut
with the same ψ(1) = 0, free-flux stream function**, the gauge in which 203/209's decay bound is proved. Old text kept as a superseded note.
Consequence (unchanged from 210): measured 0Z numbers (E(120) ≈ 0.014, N₀, N₁) must be recomputed in 0F — OPEN (210).

## 6. Status summary
- Lemma P, |m| ≥ 13, δ-uniform: **CLOSED**. m = 1..12: **CLOSED** (δ ∈ (0, 0.1]).
- α, β̂, γ: **CERTIFIED** — α = 26.05 (not 26.0), β̂ = 14.50, γ = 13.56 at δ₀ = 0.1 (13.5 only for δ₀ ≤ 0.08). Ext 10.28 / 5.72 / 5.35.
- Exterior trace Lemma T (constant 2δ) and whole-plane Lemma P: **PROVED**; T1_ext ×1.11–1.14 (float); E_{e→c}: **REDUCED**.
- 105 gauge: **FIXED**. 0F recomputation of measured blocks: **OPEN** (210).
- Decay lemma: **REDUCED** (pinning now rigorous; remaining: production-orbit POD rerun, exterior far-field sups, 0F N₀/N₁). Items 9/11: **OPEN**.

## Referee 214
| item | verdict |
|---|---|
| §1 closed forms | ✓. Identity \|∇v\|² = g² − (G̃²)′/r checked from (rG̃)′ = −gr; C–S sup K²/‖g‖² = (S₁²−S₀²)/(4π) = κ ✓ (ext: 105.6/0.6 = 176 = 24²−20²). Limits T₁(0) = 6/5, P₀(0) = 13/35 ✓ |
| monotone-in-δ cover | ✓. ∂_δ[δ/(1+δs)²] ∝ 1−δs, ∂_δ[δ²/(1+δs)³] ∝ δ(2−δs) verified; endpoint choice in the enclosures is the correct direction for lower/upper bounds |
| m ≥ 13 and m = 1..12 ratios | ✓ (rerun `lemmap214.py 0.1`: ext 2.6e-32/7.7e-33, m-step ratio 0.0464; m = 1 ext 0.195). Majorant formulas taken from tail209 (reviewed there), not re-derived here |
| α = 26.05, β̂ = 14.49, γ = 13.56; 26.0 / 13.5 fail | ✓ (26.04995 > 26; 13.553 > 13.5 at δ₀ = 0.1) |
| Lemma T | ✓. F(r) ≤ (2/r)‖u‖‖∂_r u‖ via s ≥ r, then ∫₁^{1+δ}F r dr ≤ 2δ‖u‖‖∂_r u‖. Correct |
| m ≠ 0 no wall layer | ✓ **only in a whole-plane test space** (v_g = ∇^⊥z extends into r < 1). If E_{e→c} is measured against the core test space (v\|_{r=1} = 0), m ≠ 0 still needs the §3 pinning (ext rows cover it). m = 0 layer needed in either reading (K/r e_θ ∉ H¹ near 0) ✓ |
| C_χ/Λ_S ambiguity | flagged correctly; unresolved → the fallback 9.062 / 24 must be used until the dual norm of E_{e→c} is fixed in writing |
| 105 gauge diff | ✓ ψ\|_{r=1} = 0, core 0F free flux, X output ψ₀(1) = 0, Ê cut in same gauge; old text marked superseded |
Final: Lemma P (all m, δ ∈ (0, 0.1]) **CLOSED**; α/β̂/γ **CLOSED** (26.05/14.49→use 14.50/13.56); Lemma T **CLOSED**; exterior Lemma P **CLOSED modulo test-space reading** (REDUCED to that choice); T1_ext ×1.11–1.14 **IND**; E_{e→c} **REDUCED**; 105 gauge **FIXED**; 0F recompute **OPEN**.
