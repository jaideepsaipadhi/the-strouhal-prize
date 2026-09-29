# 09 — B4-wall, T-surj, T2 reading (three x̄-free items)

2026-09-26. Pure mathematics plus a few lines of arithmetic (python, under a second). No other file was edited.
Inputs: 04 (Lemma T), 02, REFEREE_LOG, B_REDUCTION (B4), ASM_T2REG, ASM_THEOREM §§2–3, 8–12, ASM_NORM_RB, ASM_WNORM, 07, A1A2A4B3, spec_core.py.

Summary of verdicts
| item | verdict |
|---|---|
| (2) T-surj | **PROVED** (method of continuity; needs only β > 0, the hypothesis of Lemma T) |
| (3) T2 reading | **DECIDED: the code implements reading D, the theorem needs reading G.** Architecture fix specified (§3.4); it creates a new MISSING leaf EXT-XBAR and dissolves N4-Ω |
| (1) B4-wall | **GAP**, and larger than recorded. B_REDUCTION's chain has four defects (§1.1). Two structural obstructions are PROVED (§1.2, §1.3): one of them is a **new blocking norm inconsistency (Y1 → a₁)**. A usable far-field engine (Lemma CT) is PROVED (§1.4). The near-wall part and the ℓ¹_k/|k| output are still missing (§1.5) |

---

## 1. B4-wall: the L² → weighted-sup conversion

### 1.1 What is wrong with B_REDUCTION B4 (round 2)
Four defects, each of which invalidates the chain by itself.
- **(D1) Wall term.** On 𝒟 = {r > 1}, Re⟨−νΔω, ω⟩ = ν‖∇ω‖² − ν∮_{r=1} ∂_rω·ω̄ dθ. No-slip gives no boundary condition on ω, so this trace term has no sign and no L² bound. Step 2 of the chain (vorticity energy) is false near the wall, and steps 3–4 inherit the error.
- **(D2) Agmon on R².** Agmon's inequality is applied to W²ω "on R²". But ω lives on 𝒟, and its extension by zero jumps at r = 1, so it is not in H²(R²). The constant ½ is not available without an extension operator, and that operator has its own constant.
- **(D3) Per-harmonic energy.** The per-harmonic Lemma 1 ignores the harmonic coupling through U(t). Lemma T (04) replaces it by a space-time argument; that part is already fixed.
- **(D4) Obsolete weights.** The data constants 0.2851 = ‖W⁻⁴‖₂ and 1.718 = ‖W⁻²‖₂ belong to the §8 W⁴ data norm. The adopted Y1 is C^α_{Ŵ³V} in flux + pointwise form (ASM_NORM_RB §2). So those numbers are not the constants of the current proof.

The ledger line "B4 closed modulo orbit sups" must therefore be withdrawn. Sections 1.2 and 1.3 show that the problem is structural, not only a missing wall term.

### 1.2 Obstruction A: Y1 data are not in Lemma T's data class [PROVED]
Lemma T takes velocity data f ∈ L²_σ. A vorticity-row datum g corresponds to the functional ℓ_g(φ) = ∫ g Φ on test fields φ = ∇^⊥Φ with Φ = 0 on the wall. It lies in the velocity-L² class only if |ℓ_g(φ)| ≤ C‖φ‖₂ = C‖∇Φ‖₂.

**Claim.** For g = (Ŵ³V)⁻¹ (smooth, with Y1 norm ≤ 1 + θ_H·(Hölder part), finite), ℓ_g is unbounded.

*Proof.* Ŵ_h² ≤ (1+r)(1+h), so g ≥ c(1+r)^{−3/2−σ}. Take the radial Φ_R:
- Φ_R = log r/√(log R) on 1 ≤ r ≤ R;
- Φ_R = √(log R) on R ≤ r ≤ R²;
- Φ_R = √(log R)·(2 − log r/log R) on R² ≤ r ≤ R⁴, and 0 beyond.

Then ‖∇Φ_R‖₂² = 2π + 2π = 4π, while ∫gΦ_R ≥ c√(log R)∫_R^{R²} r^{−1/2−σ} dr → ∞ for every σ < 1/2. ∎

**Consequence.** The response to such data has velocity ~ r^{−1/2−σ}, which is not in L²(𝒟). So "start from Lemma T's L² bound" cannot apply to general Y1 data. The data have to be split: a compactly supported part goes through Lemma T, and a far part through a vorticity-level argument with no wall (§1.4).

### 1.3 Obstruction B (NEW, blocking): the R-b pair Y1 → a₁ admits no bounded inverse [PROVED]
Take an odd harmonic, k = ±1. By the Fix(S) parity (ω_k(x,−y) = (−1)^{k+1}ω_k), odd-k vorticity is even in y, so a positive, y-even datum is admissible. Take ρ = 1, σ ∈ (0, 1).

Let f_R = χ_R(r)(Ŵ³V)⁻¹ in harmonics ±1, where χ_R is a smooth cut-off equal to 1 on [R, 2R], supported in [R/2, 4R], with |χ_R′| ≤ 4/R. Then ‖f_R‖_{Y1} ≤ C₁, uniformly in R.

Suppose DF(x̄)h = f_R with h ∈ X, and write A_* := ‖h‖_X/‖f_R‖_Y. Let Γ(ρ) := ∮_{r=ρ} u₁·τ = ∫_{1<r<ρ} ω₁ (no-slip gives zero wall circulation). By the a₁ seminorm,

  |u₁| ≤ a₁/(Ŵ²V) ≤ a₁(1+r)^{−1−σ},  so  |Γ(ρ)| ≤ 2π a₁ ρ^{−σ}.

Integrate the k = 1 vorticity row over the annulus R < r < 2R. The operator is iΩ̄ + U·∇ + u·∇Ω_U − νΔ, together with the coupling to the other harmonics through Ū_j. All the non-time terms are divergences: U·∇ω = ∇·(Uω), u·∇Ω = ∇·(uΩ) and Δω = ∇·∇ω. So their integrals are boundary fluxes on r = R and r = 2R, bounded by the X seminorms:
- ∮|U||ω| ≲ C_U d R^{−1/2−σ};
- ν∮|∇ω| ≲ ν b R^{−σ};
- ∮|u||Ω_U| ≲ sup|Ω_U| a₁ R^{−σ}.

The time term gives iΩ̄(Γ(2R) − Γ(R)), and ∫_{R<r<2R} f_R ≥ c R^{1/2−σ}. Hence

  c R^{1/2−σ} ≤ (4πΩ̄ + C₂) A_* C₁ R^{−σ},  so  A_* ≥ c′R^{1/2} → ∞.

So **DF(x̄) : X → Y is not onto, and ‖A‖_{Y→X} = ∞ for every approximate inverse**. The mechanism is circulation accumulation: Ŵ³V data (∼ r^{−7/4} at σ = 1/4, isotropic because Ŵ_h is capped) are not integrable, and a₁ demands |u| ≲ r^{−1−σ}. ∎

**Where the error entered.** ASM_NORM_RB §5(ii) argues that "Γ_j = 0 holds on X; the inverse must deliver it, and it does by the same identity." That is circular: the identity holds for elements of X, but the preimage of f_R is not in X. The remark "Ŵ⁻³ is not L¹ in the wake" is correct for the uncapped W; under the capped Ŵ_h it fails in every direction, not only in the wake.

**Repair options** (x̄-free design decision; I recommend (i)):
- (i) Give the pointwise part f_k of Y1 a stronger weight, Ŵ³V·(1+r)^{1/2+ε}, and move every bilinear pointwise monomial into the flux part G_k. This works because J(ψ,ω) = ∇·(ω∇^⊥ψ):
  - Ŵ³V|ω_m||∇ψ₀| ≤ d·a₀/Ŵ;
  - Ŵ³V|ω_l||∇ψ_j| ≤ d·a₁/(Ŵ²V).

  The Ω-row term mΩω_m is not a J-term. Write it as ∇·(−mΩ u_m^⊥) (vorticity is a divergence of the rotated velocity). This needs a |k|-weighted velocity seminorm Σ|k| sup Ŵ³V|u_k|, i.e. a new X row. Whether A can deliver that row is OPEN.
- (ii) Weaken a₁ to Ŵ^{1/2}V-type decay. This breaks the l = 0 monomial Ŵ³V ω₀∇ψ_m = (Ŵω₀)(Ŵ²V∇ψ_m) (ASM_NORM_RB §4). That route is closed unless e gets an anisotropic (off-wake) weight.
- (iii) Add a circulation border per odd k (a potential-vortex column). This is not admissible for k ≠ 0: the pressure of a time-harmonic potential vortex is multivalued (∂_t u = −∇p forces p ∝ θ).

This must be settled before any k ≠ 0 certificate (B2, A-far, DtN-odd) fixes its weights. **New leaf NORM-a₁: GAP, blocking, x̄-free.**

### 1.4 Far-field engine: Lemma CT (exponentially localised energy in vorticity form, no wall) [PROVED]
Setting: R² × 𝕋, range Q (|k| ≥ k₀). U is extended by 0 into the disc. This extension is divergence-free in 𝒟′(R²), because U = 0 on r = 1, and it is bounded by C_U. Let ζ ∈ L²(𝕋; H¹(R²)) ∩ Q solve

  ∂_tζ + U·∇ζ − νΔζ = h.

Fix x₀, μ > 0 and φ(y) = e^{−μ⟨y−x₀⟩}, where ⟨z⟩ = (1+|z|²)^{1/2}. Then |∇φ| ≤ μφ, and |Δφ| ≤ (μ² + 2μ)φ, because Δ⟨z⟩ = (2+|z|²)/⟨z⟩³ ≤ 2.

**Lemma CT.** Put p := C_Uμ + ν(3μ² + 2μ) and

  β_μ := k₀Ω − p − (C_U + 2νμ)(2μ + √(p/ν)).

If β_μ > 0, then

  ‖φζ‖ ≤ (‖φh‖/β_μ)·((c+√(c²+4))/2)²,  c = (C_U + 2νμ)/√(νβ_μ).

*Proof.* Set z = φζ. Then

  ∂_tz + U·∇z − νΔz = φh + (U·∇φ/φ)z − 2ν(∇φ/φ)·∇z + [2ν|∇φ/φ|² − νΔφ/φ]z.

The z-coefficients are bounded by C_Uμ and ν(3μ² + 2μ); their sum is p. Write x = ‖z‖, y = ‖∇z‖ and a = ‖φh‖.
- Pairing with z. Here ⟨U·∇z, z⟩ = 0 and ⟨∂_tz, z⟩ ∈ iℝ, so νy² ≤ ax + 2νμxy + px². Hence y ≤ (2μ + √(p/ν))x + √(ax/ν).
- Pairing with Hz. H is skew, so ⟨−νΔz, Hz⟩ has zero real part, and ⟨∂_tz, Hz⟩ ≥ k₀Ωx² (with the sign convention of §2.0). So k₀Ωx² ≤ ax + (C_U + 2νμ)xy + px².
- Substituting the bound on y gives β_μ x ≤ a + (C_U+2νμ)√(a/ν)·√x. Solving this quadratic in √x gives the claim, exactly as in Lemma T. ∎

At μ = 0 this is Lemma T without the stretching terms, which here sit in h.

**Localisation to data weights.** ASM_NORM_RB §5(i) gives Ŵ(x₀) ≤ √(1+h)Ŵ(y)Ŵ(x₀−y) and V(x₀) ≤ V(y)V(x₀−y). Hence, for |h| ≤ H/(Ŵ³V),

  ‖φh‖ ≤ H·(1+h)^{3/2}·K_μ/(Ŵ³V)(x₀),  K_μ² := ∫_{R²} e^{−2μ⟨z⟩}(Ŵ³V)(z)² dz < ∞ for every μ > 0.

So ‖ζ‖_{L²(B₁(x₀))} ≤ e^{μ√2}·(same bound). **The local L² norm inherits the data decay 1/(Ŵ³V)(x₀).**
- This is the extra ingredient that the task asked for: a global L² bound can never give a weighted sup, and exponential localisation can.
- At Re = 65, with C_U = 1.5, Ω = 0.44 and k₀ = 26 (INDICATIVE), β_μ = 7.58, 5.67, 4.08 and 1.28 for μ = 0.1, 0.2, 0.3 and 0.5. So μ ≈ 0.2–0.3 is usable.

### 1.5 What remains open in B4 (GAP list, all x̄-free)
- **(G1) NORM-a₁ (§1.3).** No conversion can produce a₁ from Y1 as currently defined.
- **(G2) ℓ¹_k with the |k| weight.**
  - X is ℓ¹ in k with the factor |k| on d, while any space-time L² argument gives ℓ² in k. So ℓ¹ must come from a per-harmonic argument: the mean flow U₀ goes in the diagonal block, and the Ū_j·∇ couplings, which decay like 0.12^j, are handled by an ℓ¹ Neumann series.
  - L²/Agmon on the diagonal block gives sup|ω_k| ≲ ‖f_k‖/√(νkΩ), so |k|·sup|ω_k| grows like √k. **The d-row is NOT uniformly bounded along the Agmon route.**
  - Recommended replacement: a frozen-coefficient Galilean L∞ parametrix at scale ℓ_k = √(ν/kΩ) (≈ 0.05 at k = 26), with the kernel constant ∫|K₀(e^{iπ/4}s)|s ds = 1.739 (B_REDUCTION). The cost of the drift variation is ~G/(kΩ), not C_U/√(νkΩ).
  - This is a new lemma to write, with explicit constants. For small k it is reinforced by Lemma CT for the local L² input.
- **(G3) Near-wall regularity (r ≤ 3).** The X seminorms need sup and C^α of ω, ∇ω and ∇ψ up to r = 1 from C^α data. That is Schauder-level boundary regularity for the time-harmonic Stokes system with no-slip; energy methods cannot give it.
  - Route with explicit constants: ℓ_k ≤ 0.05 ≪ 1, so the wall is flat at the resolvent scale. Use the half-plane time-harmonic Stokes kernel (Solonnikov; explicit Stokes-layer kernel), plus a curvature perturbation of relative size O(ℓ_k).
  - The compactly supported data part is fed by Lemma T (velocity form, u = 0 on the wall, no wall term). The far part comes from Lemma CT through a cut-off whose commutators live in 2 < r < 3, where only interior regularity is needed.
- **(G4) Nonlocal coupling u·∇Ω_U** inside Lemma CT's h. It needs a weighted sup of u, i.e. the a₁ row, and so it waits on G1. The inputs C_U, G, s, sup|∇ω_U| stay as symbols.

**Status of (1): GAP.** The requested chain L²(u) → H¹ → H² → weighted sup is not correct as posed: Obstruction A (§1.2), Obstruction B (§1.3) and the √k loss (G2). What is PROVED: §1.1 (diagnosis), §1.2, §1.3 and Lemma CT.

### Self-referee (1)
- R1. The §1.3 contradiction uses flux bounds on circles for an element of X. d, b and a₁ are sups with weights, and ∫_{circle} ≤ 2πR·sup. ✓ The coupling to other harmonics through Ū_j·∇ω_{1−j} is also a divergence, ∇·(Ū_j ω_{1−j}), bounded by C_U d R^{−1/2−σ}. ✓ The Ω-row (h_Ω) is a border scalar; its column Ω∂_sω̄ is integrable against the orbit's own decay, so it gives an R^{−σ}-small flux. ✓
- R2. Could the Y1 inf over representations make ‖f_R‖_Y larger than C₁? No: an inf is ≤ the value at the representation (f_R, G = 0). ✓
- R3. Does Fix(S) kill the example? No: the example sits at odd k, even in y. At even k, Γ = 0 by parity, and Obstruction B does not apply there. ✓
- R4. Lemma CT: the ⟨∂_t z, Hz⟩ sign depends on the convention for H (§2.0). Both H and −H are admissible, so this is not an issue. The zero extension of U is Lipschitz only on 𝒟, but ∇U is never used in CT. ✓
- R5. Honest limit: CT gives L² on unit discs, not sup. G2 and G3 are real work.

---

## 2. T-surj: surjectivity of QLQ [PROVED]

### 2.0 Conventions
- ℋ := L²_σ(𝒟 × 𝕋) ∩ ran Q, with the real or complex L² inner product ⟨a,b⟩ = ∫∫ a·b̄.
- P is the Leray projection L²(𝒟) → L²_σ(𝒟). It is the orthogonal Helmholtz projection, valid for any domain, including this exterior one.
- A_S is the Stokes operator: the Friedrichs extension of the form ⟨∇u,∇v⟩ on V := closure of C^∞_{c,σ}(𝒟) in the H¹ norm. It is self-adjoint and ≥ 0 on L²_σ(𝒟). **No H²-regularity of the exterior Stokes problem is used.**
- H is fixed by ⟨∂_t u, Hu⟩ = +Σ_k|k|Ω‖u_k‖². With ⟨·,·⟩ conjugate-linear in the second slot, this means H: e^{iks} ↦ +i sgn(k)e^{iks}. The 04 convention (−i sgn k) gives −Σ|k|Ω‖u_k‖²; replacing H by −H fixes it. Both are skew isometries of ℋ that commute with P, ∇ and Q (the referee note on the sign of H).

### 2.1 Spaces and operators
- 𝔇 := {u ∈ ℋ ∩ L²(𝕋; V) : L₀u := ∂_t u + νA_S u ∈ ℋ}. Harmonic-wise, u_k ∈ D(A_S) and Σ‖ikΩu_k + νA_S u_k‖² < ∞. Norm: ‖u‖_𝔇 := ‖u‖ + ‖L₀u‖.
- B u := QP[U·∇u + u·∇U].
- L_τ := L₀ + τB, for τ ∈ [0,1]. Then L₁ = QLQ, with domain 𝔇.

### 2.2 Lemmas
**Lemma S0 (L₀ is an isomorphism 𝔇 → ℋ).** A_S is self-adjoint and ≥ 0, so for |k| ≥ k₀ ≥ 1 the operator ikΩ + νA_S is invertible on L²_σ with ‖(ikΩ + νA_S)⁻¹‖ ≤ 1/(|k|Ω). (Its numerical range lies in {Re ≥ 0, Im = kΩ}.) So u_k := (ikΩ + νA_S)⁻¹f_k defines u ∈ 𝔇 with L₀u = f. Injectivity is immediate. ∎

**Lemma S1 (B is bounded 𝔇 → ℋ).**
- For u ∈ 𝔇, Re⟨L₀u, u⟩ = ν‖∇u‖², because ⟨∂_tu, u⟩ = Σ ikΩ‖u_k‖² is purely imaginary. So ‖∇u‖² ≤ ‖L₀u‖‖u‖/ν ≤ ‖u‖²_𝔇/ν.
- Then ‖Bu‖ ≤ C_U‖∇u‖ + G‖u‖ ≤ (C_U/√ν + G)‖u‖_𝔇.
- Here U ∈ L^∞ is enough. U → e₁ at infinity (non-decaying) is harmless, because only sup|U| enters and no compactness is used. ∎

**Lemma S2 (uniform a priori bound).** Assume β := k₀Ω − G − C_U√(s/ν) > 0, the hypothesis of Lemma T. Then for all τ ∈ [0,1] and all u ∈ 𝔇:

  ‖u‖ ≤ M‖L_τu‖,  M := β⁻¹((c+√(c²+4))/2)²,  c = C_U/√(νβ),
  ‖u‖_𝔇 ≤ C_𝔇‖L_τu‖,  C_𝔇 := 1 + M + (C_U/√ν)·√(M + sM²) + G M.

*Proof.* Repeat Lemma T for L_τ.
- Every pairing is legitimate on 𝔇:
  - ⟨∂_tu, u⟩ and ⟨∂_tu, Hu⟩ are absolutely convergent harmonic sums. Indeed |k|Ω‖u_k‖² = |Im⟨(ikΩ+νA_S)u_k, u_k⟩| ≤ ‖(L₀u)_k‖‖u_k‖, which is summable by Cauchy–Schwarz.
  - ⟨U·∇u, u⟩ = 0 for u ∈ V, by density of C^∞_{c,σ} in V, div U = 0 and U|_{r=1} = 0.
  - ν⟨A_S u, Hu⟩ = ν⟨∇u, ∇Hu⟩ has zero real part (H skew, commuting with ∇).
- The τ-scaled constants give β_τ = k₀Ω − τG − τC_U√(τs/ν) ≥ β and c_τ ≤ c. That gives the first bound.
- For the second: ‖L₀u‖ ≤ ‖L_τu‖ + ‖Bu‖. Bound ‖∇u‖ by step 1 of Lemma T, ν‖∇u‖² ≤ ‖L_τu‖x + sx², with x ≤ M‖L_τu‖. ∎

**Theorem S (surjectivity).** Under β > 0, QLQ : 𝔇 → ℋ is a bijection, with ‖(QLQ)⁻¹‖_{ℋ→ℋ} ≤ M (Lemma T's constant).

*Proof.* L_τ : 𝔇 → ℋ is a norm-continuous family of bounded operators (S1), with the uniform bound ‖u‖_𝔇 ≤ C_𝔇‖L_τu‖ (S2), and L₀ is onto (S0). By the method of continuity (Gilbarg–Trudinger Thm 5.2), L₁ is onto. Injectivity and the bound come from S2. ∎

### 2.3 Remarks
- **The weaker Lax–Milgram route.** A route via coercivity of ⟨L·,(1+μH)·⟩ on Galerkin-in-time spaces also works, but it needs k₀Ω − G > C_U√(2s/ν). That is a factor √2 worse, and it FAILS at k₀ = 26–30 with the indicative sups (−2.9, −1.1). The continuity method needs only β > 0 (β = 0.64 at k₀ = 26 and 2.40 at k₀ = 30, INDICATIVE).
  - **Warning:** β = 0.64 at k₀ = 26 is thin. The sups must be certified before k₀ is frozen, and k₀ = 30 is safer.
- **Scope.** Theorem S is an L²-velocity statement. By §1.2 it does not by itself give the tail inverse on Y1 data. It is the L² core that the §1 architecture feeds its compactly supported, near-wall data into.

**Status (2): PROVED.**

### Self-referee (2)
- Is 𝔇 independent of τ? Yes: B is bounded 𝔇 → ℋ, so L_τu ∈ ℋ for every u ∈ 𝔇. ✓
- Is the exterior-domain Stokes operator self-adjoint without regularity theory? Yes: it is the Friedrichs extension. D(A_S) ⊂ H² is never used. ✓
- The a priori bound holds for every element of 𝔇, not only for smooth ones, because each pairing is justified on 𝔇. ✓
- Periodic in t with k₀ ≥ 1: no zero mode appears, so ikΩ ≠ 0 in S0. ✓
- Harmonic coupling (U depends on t) is inside B and is handled by the space-time estimate. There is no per-harmonic assumption. ✓

---

## 3. T2 reading: G or D?

### 3.1 What the code does
In spec_core.py, `Spec.__init__` uses the domain ξ ∈ [0, log Rn] with Rn = 100 (asserted), i.e. 1 ≤ r ≤ 100. In `resid`, the outer-node rows are:
- `G[:, -1, :]`: the ψ ring rows `Dxi ψ + Λψ = source`. Here Λ is the Oseen-about-e₁ annulus DtN from `omann.Ann`. The steady source is `fs = Rn(sin θ_L + Λ sin θ_L) + Rn·ssrc(Re)·D`. When WAKE is on, the modelled wake closure `C_k[ω]` from `spec_pc._wake_C` is added, together with the flux/(2πikΩ) m = 0 term.
- `F[:, -1, :]`: the ω ring rows `ω_ξ − q2ω − tsin ∂_θω − R_m ω = 0`, using the Oseen ring symbol (`symbol`, `ring_m`, resummed).

So **the implemented F eliminates r > 100 and imposes linear, partly modelled DtN rows as equations of F. This is reading D.** Nothing in F sees the exterior nonlinear terms, and the residual has no exterior slot.

### 3.2 Consequence under reading D
- A zero x* of F_D solves NS on 1 < r < 100, with boundary relations at r = 100 that hold for the Oseen-about-e₁ (plus modelled-wake) linear exterior. That exterior does not solve NS: the wake quadratic term and the Reynolds stresses are nonzero there (ASM_T2REG §3.1).
- **T1 fails**: x* is not a periodic solution past the cylinder.
- **T2 fails**: Lemma 3.1 (H_glue automatic) needs a single field on 𝒟. Under D there is no exterior NS field to glue, and Prop 3.3 is vacuous.
- No enlargement of the Y norm repairs this. The model error is an O(1) property of the equation, not a small residual.

### 3.3 Why a naive "reading G" would not close either (NEW, x̄-free arithmetic)
Under G, the centre x̄ needs values on r > 100, and N2 must bound F(x̄) there.

Suppose x̄ is extended by the linear Oseen continuation. The exterior residual then contains the quadratic self-term ∇·(v̄⊗v̄).
- On the wake axis at x = 100, the Oseen wake deficit is |v̄| ≈ F_D/√(4πνx) ≈ 1.4/√(4π·0.0308·100) = 0.225 (C_D ≈ 1.4 at Re = 65 in diameter units; INDICATIVE).
- Its Y_ext (07) momentum-flux norm is W²|v̄⊗v̄| ≈ 101 × 0.051 ≈ **5**. The target is ≤ 1e-9.

So **the exterior part of x̄ must itself be an approximate NONLINEAR solution on r > R₁**, including the k = 0 quadratic term and the Σ_j v̄_j⊗v̄_{−j} Reynolds stress. Its residual must be certified in the 07 (k = 0) and Y1 (k ≠ 0) weights.

### 3.4 Recommended consistent architecture (reading G, domain-decomposed)
Unknown: x = (x_int on 1 ≤ r ≤ R₁, x_ext on r ≥ R₁, Ω, D). The interior is in vorticity/stream form. The exterior is in velocity/momentum-flux form at k = 0 (07) and in the R-b (to be repaired, §1.3) form at k ≠ 0.

F consists of:
1. The interior rows (as now, minus the ring rows).
2. The exterior NS rows on r > R₁, including all nonlinear terms. At k = 0 they are in 07's flux form, which carries the momentum-flux data class.
3. **Transmission rows** at r = R₁: continuity of velocity (ψ and ∂_rψ, i.e. u) and of normal stress/vorticity flux (ω and ∂_rω). These are exact interface identities, not DtN models, so a zero of F is a weak NS solution across r = R₁. ASM_T2REG Prop 3.3 step 2 gives [∂_rω] = 0 from the function-space Y.
4. The borders (phase, Ω, D, Re).

The DtN (Λ, the ring symbol, `_wake_C`, the computed D_true of A1/A2) is used **only inside A**, as the Schur complement that eliminates x_ext in the preconditioner. Its model error enters Z₀ as η (D3 form, L = T_R + Δ_R), not F.

Consequences:
- **T2 Lemma 3.1 holds** (single field). The §3.4(c) decay closes through 07 once EXT-BDRY and C3 close.
- **N4-Ω dissolves.** Lip(DF) no longer contains ∂_Ω of the DtN rows, because A may be built at fixed Ω̄. The Ω-dependence of Λ_k now costs only in Z₀, through ‖A‖·‖DF(x̄) − A⁻¹‖, which is evaluated at x̄ alone.
- **IFACE-ROWS** (collocation vs conormal) becomes a Z₀ accuracy question about A, not a well-posedness question about F. The transmission rows of F must be written in the weak/conormal form to match Y.
- **New leaf EXT-XBAR (MISSING, needs x̄)**: an exterior centre x̄_ext on r > R₁. It is the nonlinear exterior continuation: the group-A OU/similarity march with the quadratic and Reynolds-stress terms kept, time-periodic at k ≠ 0. It needs a certified residual ≲ 1e-9 in the weighted exterior Y, including the transmission mismatch at R₁.
- The code change for the solver itself is optional. spec_core may keep reading D to compute the interior x̄. The certificate must then (a) build x̄_ext, (b) evaluate the reading-G residual of the glued (x̄_int, x̄_ext), and (c) use the D-rows only inside A.

**Status (3): DECIDED.** The implementation is reading D. The theorem requires reading G. The architecture of §3.4 is the consistent choice. EXT-XBAR is a new MISSING leaf, and N4-Ω is DISSOLVED under §3.4. ASM_T2REG §3.1's "reading G is the accepted one" is correct for the theorem, but it is **not** what spec_core implements.

### Self-referee (3)
- Could the ring rows be read as "A-only" already, with the code merely using them to solve? No. `resid` returns them as components of F, and `newton` drives them to zero. So the computed x̄ solves the D-problem. That is fine for a centre, but its reading-G residual is the exterior model error plus the truncation. ✓
- Is the "≈ 5" estimate robust? It is order-of-magnitude (INDICATIVE C_D, Oseen far-wake form). The conclusion only needs the quadratic term to be ≫ 1e-9 in a weight where W² ≈ 100, which holds with enormous margin. ✓
- Does moving the DtN into A break the NK closing? No. NK requires only A injective with Z₀ < 1. η(R) terms already sit in Z₀ in D3/ASM §5 (I1). ✓
- The transmission rows in strong form are not in a sup-weighted Y (a single-layer jump is a measure; ASM_T2REG §3.3). The rows must be written as the conormal (weak) jump conditions. This is flagged, consistent with IFACE-ROWS. ✓

---

## 4. Ledger updates proposed (for 02; not edited here)
| leaf | new status |
|---|---|
| T-surj | PROVED (09 §2; continuity method, β > 0) |
| B4 / B4-wall | GAP (09 §1). "closed modulo sups" WITHDRAWN. Components: G1 (NORM-a₁), G2 (ℓ¹_k L∞ parametrix), G3 (near-wall Schauder via the half-plane kernel), G4. Lemma CT PROVED |
| NORM-a₁ | NEW, GAP, BLOCKING, x̄-free: R-b's Y1 → a₁ admits no bounded inverse at odd k (09 §1.3) |
| T2-readG | DECIDED: the code is reading D; adopt 09 §3.4 |
| EXT-XBAR | NEW, MISSING, needs x̄: nonlinear exterior centre with certified residual |
| N4-Ω | DISSOLVED under 09 §3.4 (moves to Z₀) |
