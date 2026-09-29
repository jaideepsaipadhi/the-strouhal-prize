# mid_coerx — coercivity with the FULL mean flow outside R (item mid-coer-exterior)

This is pure mathematics. The only computation was a sympy check (a few seconds) of the minimisation in (1.3). No MORNING_RUNS entry is made.
Setting and notation are those of MID_COERCIVE §0, MID_EXTERIOR §1 and MID_L1H §0. U₀ is the time-mean flow (full: Oseen, drag Oseenlet and remainder). U^osc = Σ_{j≠0} x̄_j e^{ijΩt}.

## 0. Diagnosis of the conflict
- MID_COERCIVE needs β = sup r²s/ν < ∞. It gets this only by using U_R = e₁ for r > R.
- MID_EXTERIOR §1(iii) proves that cutting U₀ is an O(1) error.
- With the full U₀, the wake strain is s₀ ~ 2.1/r, so r²s₀/ν ~ 53r. That gives β = ∞, and Lemma C fails globally at every finite n₀.
  - The L¹ thin-wake refinement also fails: κ ~ √r.
- **Resolution.** In each time harmonic the mean-flow block is steady. For k ≠ 0, the term ikΩ‖v‖² controls the L² norm, so the outer strain never has to be compared with ‖∇v‖ (2D has no usable Hardy inequality). The ring weight is needed only for r ≤ R.

## 1. Lemma X1 (full mean-flow block, k ≠ 0, whole exterior) — PROVED
Let 𝒟_k v := ikΩv − νΔv + (U₀·∇)v + (v·∇)U₀ + ∇p on D = {r > 1}, with v ∈ H¹₀,σ(D) (complex).
Let G_s := sup_D max(0, −λ_min S₀), where S₀ = sym∇U₀. G_s is finite because |∇U₀| is bounded and decays.
Then for every k ≠ 0:
(1.1) |⟨𝒟_k v, v⟩| ≥ ν cosθ_k ‖∇v‖², with cosθ_k = |k|Ω / √(k²Ω² + G_s²).
𝒟_k is an isomorphism H¹₀,σ → H⁻¹. In the homogeneous pairing,
(1.2) ‖𝒟_k⁻¹‖_{Ḣ⁻¹→Ḣ¹} ≤ √(k²Ω² + G_s²) / (ν|k|Ω).

Proof.
- Write z = ⟨𝒟_k v, v⟩ = [ν g² + ∫ v·S₀v] + i kΩ s², with g = ‖∇v‖ and s = ‖v‖.
  - The advection ⟨(U₀·∇)v, v⟩ is purely imaginary. This holds by density from C_c^∞, because U₀ is bounded, div U₀ = 0 and U₀ = 0 at the wall.
  - The pressure pairs to 0.
- So Re z ≥ A := ν g² − G_s t, with t = s², and Im z = kΩ t.
- Hence |z|² ≥ (A)₊² + k²Ω²t². Minimise over t ≥ 0:
(1.3) min_t [(νg² − G_s t)² + (kΩt)²] = ν²g⁴ k²Ω² / (G_s² + k²Ω²)   (sympy-checked; the minimiser lies at t > 0, where A > 0).
- Existence: apply Lax–Milgram to e^{−iθ}⟨𝒟_k ·, ·⟩ with tanθ = 2G_s/(|k|Ω). It is coercive in the full H¹ norm, since it controls both ν g² cosθ and (sinθ|k|Ω − cosθ G_s)s² = cosθ G_s s² > 0. Skewness of the advection term gives boundedness on H¹.
- **No DtN, no cut and no R are used.** ∎
- Remark. The bound is sharp for this method: (1.3) is attained whenever v·S₀v ≈ −G_s|v|² on supp v.

## 2. Lemma X2 (ring-weighted angular tail, full mean flow, k ≠ 0) — PROVED
Split the domain at R:
- β_R := sup_{1≤r≤R, θ} r²s₀/ν. This is finite, and it is the old β restricted to r ≤ R.
- σ_R := sup_{r>R} max(0, −λ_min S₀).

Build Lemma C′ with the pencil a_n(f) = ∫₀^∞ e^{−2ξ}|f″ − n²f|² over the WHOLE half-line (clamped at ξ = 0, finite energy) and b_n(f) = ∫₀^{ln R} (σ̃/ν)(|f′|² + n²|f|²).
- b_n is compact relative to a_n: a_n controls H²(0, ln R) through the clamped Poincaré inequality, and H² embeds compactly in H¹ there. So the spectrum is discrete.
- (2.3)/(2.4) of MID_COERCIVE hold on [0, ∞) by density. The boundary terms at ∞ vanish for C_c^∞.

Define W_R = Ran Q_{n₀} ⊕ span{λ_{n,j} > Λ} (|n| < n₀), with n₀² > 4 + β_R. Then for v ∈ W_R and k ≠ 0:
  Re z ≥ μ_R g² − σ_R s²,  μ_R := ν(1 − max(β_R/(n₀² − 4), 1/Λ)),
and, by (1.3) with (ν, G_s) → (μ_R, σ_R):
(2.1) |⟨𝒟_k v, v⟩| ≥ μ_R |k|Ω / √(k²Ω² + σ_R²) · ‖∇v‖².
- The Galerkin tail on W_R is uniquely solvable (Lax–Milgram as in §1), with ‖𝒟⁻¹‖_{W_R′→Ḣ¹} ≤ √(k²Ω² + σ_R²)/(μ_R|k|Ω).
- Here n₀ and dim V_Λ are the MID_COERCIVE table entries with β → β_R. **The R that sets them is now a free design choice, not a truncation.**
- The far-wake strain costs only the factor √(1 + (σ_R/kΩ)²). ∎

## 3. k = 0 — the energy method provably FAILS (negative result, PROVED at the level of the inequality)
- At k = 0 there is no ikΩ‖v‖² term.
- Any bound ∫ s₀|v|² ≤ c ν‖∇v‖² on angular tails would need r²s₀(r) ≤ C(n₀² − 4) (per-mode sharp; (2.4) is equality for suitable test profiles) at all r. That is impossible with s₀ ~ 2.1/r.
- The 2D exterior Hardy weight 1/(r² ln² r) is weaker still.
- So **k = 0 coercivity on the full exterior with the uncut mean flow is not obtainable by energy/angular truncation at any n₀, Λ.** It must come from steady exterior Oseen theory (GALDI_B, MID_LEMMA1 T-rows for k = 0), or from a Schur treatment that keeps k = 0, r > R out of the energy tail.
- This is the precise residue of the MID_COERCIVE/MID_EXTERIOR conflict.

## 4. Is the cut admissible in H⁻¹ → H¹? — NO for the mean flow (consistent with MID_EXTERIOR (iii))
- Let δU = U₀ − U_{0,R}, which is supported in r > R.
- In the energy norm N(v)² = ν g² + |k|Ω s², the perturbation δ𝒟 = (δU·∇) + (·∇δU) has ‖δ𝒟‖_{N→N′} ≥ c sup_{r>R}|δU|/√(ν|k|Ω) for suitable test pairs (a wake-localised v with w = its phase-shift).
- On the wake axis |δU| ~ 1.97/√R, which is 0.39 at R = 25. That gives ≈ 3.2 ≫ 1 against an O(1) inverse bound. **So the cut is not a small perturbation. It is also unnecessary for k ≠ 0**, by §1–§2.
- The oscillating coefficients j ≠ 0 may still be cut, with cost K_B(R) (MID_EXTERIOR (ii)). They enter only off-diagonal in k.
- The lower-bound half of this claim (for suitable test pairs) is a sketch: ESTIMATED, not a full proof.

## 5. Numbers — INDICATIVE (G_s = ν·8.1² = 2.62, Ω = 0.3825, ν = 0.04, from MID_LEMMA1 §6, not orbit sups; σ_R ≈ 2.1/R from Oseen asymptotics)
- Bound (1.2), with no projector at all: k = 1: 173; k = 2: 89; k = 3: 62; k = 5: 42; k = 7: 35. The universal lower bound is 1/ν = 25 (MID_L1H).
- Loss factor √(1 + (σ_R/kΩ)²) in (2.1): R = 25: 1.024 (k = 1), 1.006 (k = 2). R = 50: 1.006. R = 100: 1.0015.
- Hence, for k ≠ 0, R can be taken SMALL (the n₀ and dim V_Λ counts drop with β_R). The earlier linear growth of β with R came from the cut, not from the problem.

## 6. Status
- **PROVED:**
  - X1: full mean-flow block for k ≠ 0, whole exterior, explicit (1.2), existence without DtN.
  - X2: ring-weighted angular tail with the uncut mean flow, k ≠ 0.
  - §3: energy coercivity at k = 0 is impossible.
- **ESTIMATED:**
  - the lower bound on the cut perturbation in §4;
  - all numbers in §5.
- **REMAINS:**
  - (a) k = 0 exterior block with the full U₀. It needs a steady exterior Oseen-linearisation estimate (GALDI_B), and it is not energy-provable.
  - (b) Rigorous G_s, β_R and σ_R from the orbit (tail_/spec_; this is a finite evaluation of MID_COERCIVE (1.4) for r ≤ R plus an asymptotic Oseen bound for r > R).
  - (c) The coupling across k through U^osc (a Schur/K_B step), as in MID_COERCIVE Remains (c).
- **MORNING_RUNS:** none. No small computation is certain to close any of (a)–(c).
