# MID_EXTPM1 — exterior operator with x̄_{±1} kept exactly; K_B for |j|≥2; the ±1 exterior block (item mid-ext-pm1, prefix mid_extpm1_)

This is pure mathematics. The only computation was a few-second evaluation of the closed-form decay constants c_j, r_j* and F_j (same formulas as MID_EXTERIOR §3). No orbit data was used. There is **no MORNING_RUNS entry**: no small computation is certain to close the remaining gaps (standing rule and user direction acknowledged).

Conventions are those of MID_EXTERIOR:
- ν = 0.04, Ω = 0.3825 (FD value, stated explicitly as the referee asked).
- W = √(1+r)√(1+r−x₁).
- X seminorms: a, b, d (weights W, W², W³ with |k|), and ρ ≥ 1.
- Y: sup W³|f_k| for k ≠ 0; div form sup W²|g| for k = 0.
- E^ω_j, E^ψ_j, E^∇_j are the exterior seminorms of x̄_j on r > R.
- B(h,k) = J(h_ψ,k_ω) + h_Ω∂_s k_ω.

Status tags: PROVED, CONDITIONAL (proved given a named open input), INDICATIVE.

---

## 1. The split (PROVED, definitional)

Write x̄^osc = x̄^{(1)} + x̄^{(≥2)}, where x̄^{(1)} = (x̄_{±1}) and x̄^{(≥2)} = (x̄_j)_{|j|≥2}. Define
- T_R^{(1)} := the linearisation about x̄₀ + x̄^{(1)} **everywhere** (r ≤ R and r > R), plus x̄^{(≥2)} for r ≤ R only;
- 𝒦_{≥2} := χ_R[B(x̄^{(≥2)},·) + B(·,x̄^{(≥2)})] restricted to the J-part.

Then DF(x̄) = T_R^{(1)} + 𝒦_{≥2} exactly. The phase column h_Ω∂_s x̄ is not cut. It sits in T_R^{(1)}.

**Prop. D′ (PROVED, Neumann).** Suppose A₁ is an approximate inverse of T_R^{(1)} with ‖I − A₁T_R^{(1)}‖_{X→X} ≤ η and ‖A₁‖_{Y→X} ≤ b₁. Then

  ‖DF(x̄)⁻¹‖ ≤ b₁ / (1 − η − b₁K_B^{≥2}(R)),  provided η + b₁K_B^{≥2} < 1.

This replaces b/(1 − η_in − b·K_A) of MID_EXTERIOR §1. The ±1 coupling no longer appears in the denominator, but **b₁ is now the inverse bound of the operator with ±1 kept outside R**. Whether that inverse exists is §3.

## 2. K_B restricted to |j| ≥ 2, in NK norms (PROVED)

**Theorem 2.1.** For h ∈ X:

  ‖𝒦_{≥2}h‖_Y ≤ K_B^{≥2}(R)‖h‖_X,

  **K_B^{≥2}(R) = max(S^ψ_{≥2}, S^∇_{≥2}) + (1+R)⁻¹ M₀^{≥2},**

with
- S^ψ_{≥2} = Σ_{|j|≥2} ρ^{|j|}E^ψ_j(R)
- S^∇_{≥2} = Σ_{|j|≥2} ρ^{|j|}E^∇_j(R)
- M₀^{≥2} = max_{|j|≥2} ρ^{−|j|} max(E^ω_j(R), E^ψ_j(R)/|j|)

Proof.

**Targets k ≠ 0.** Pointwise on r > R:
- W³|∇ψ̄_j||∇h_{ω,k−j}| ≤ E^ψ_j · W²|∇h_{ω,k−j}|
- W³|∇h_{ψ,k−j}||∇ω̄_j| ≤ E^∇_j · W|∇h_{ψ,k−j}|

Apply the Wiener step ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|} and sum over k and j. The k ≠ 0 part is then ≤ S^ψ_{≥2}·b + S^∇_{≥2}·a ≤ max(S^ψ, S^∇)(a + b).

**Target k = 0.** This is the div-form flux g = χ_R Σ_{|j|≥2}(ω̄_j∇^⊥h_{ψ,−j} + h_{ω,−j}∇^⊥ψ̄_j). On r > R, W⁻² ≤ (1+R)⁻¹, so

  W²|g| ≤ (1+R)⁻¹ Σ_j [ρ^{−|j|}E^ω_j · ρ^{|j|}W|∇h_{ψ,−j}| + ρ^{−|j|}|j|⁻¹E^ψ_j · |j|ρ^{|j|}W³|h_{ω,−j}|].

Each h-factor is one summand of a (respectively of d, which carries the weight |k|). So the sum is ≤ (1+R)⁻¹M₀^{≥2}(a + d): a **max**, not a sum, over j.

The zero-mass argument is identical to MID_EXTERIOR §1(i).

Adding the two parts gives K_B^{≥2}. ∎

**Remarks.**
- This refines MID_EXTERIOR (ii) in two ways: the k = 0 weight is ρ^{−|j|} (not ρ^{|j|}), and |j|⁻¹ appears on the d-term.
- Put j = ±1 instead of |j| ≥ 2 and M₀ reproduces K_A = ρ⁻¹(1+R)⁻¹max(E^ω₁, E^ψ₁).

**Enclosure (REDUCED, unchanged from MID_EXTERIOR §3).** E^ω_j ≤ S_j b_j^{−1/2}F_j(R). Flag F1 still applies: the a_m^{(j)} must be primary unknowns.

Closed-form decay data (Ω = 0.3825; computed in seconds):

| j | c_j | r_j* | F_j(25)-sup / F_j(25) | e^{−c_j·75} (R: 25 → 100) |
|---|---|---|---|---|
| 1 | 0.00585 | 169.6 | 2.771 | 0.645 |
| 2 | 0.02330 | 41.4 | 1.104 | 0.174 |
| 3 | 0.05213 | 17.6 | 1 | 0.020 |
| 4 | 0.09194 | 9.3 | 1 | 1.0e-3 |
| 5 | 0.1422 | 5.4 | 1 | 2.3e-5 |

- For |j| ≥ 3 the sup sits at r = R.
- For j = 2 the sup lies at r ≈ 41, just outside 25. This is a factor of 1.10.
- The grad-weight factor F^∇ (weight (1+r)r^{−1/2}e^{−cr}) is decreasing from R = 25 for every j ≥ 2, because 1/(1+r) − 1/(2r) − c_j < 0 at r = 25.

**INDICATIVE size.** Use MID_EXTERIOR's indicative K_A(25) ≈ 2.7/ρ and the guessed amplitude ratio |ω̄₂|/|ω̄₁| ≈ 0.12. Then the k = 0 part is

  (1+R)⁻¹M₀^{≥2} ≈ 2.7·(1.104/2.771)·0.12/ρ² ≈ **0.13/ρ²**.

- This is about 20ρ times smaller than K_A.
- With b₁ ~ 50 (the old guessed ‖A‖, not b₁), b₁·0.13/ρ² < 1 needs ρ ≳ 2.6.
- S^ψ_{≥2} and S^∇_{≥2} have **no estimate at all**. They were not estimated in MID_EXTERIOR either, and they grow with ρ^{|j|}.
- So |j| ≥ 2 being perturbative at R = 25 is **plausible, but not established**. It needs the orbit's a_m^{(2)}.

## 3. The ±1 exterior block

The lever only works if T_R^{(1)} is invertible. That requires the exterior problem outside R, with the coupling by x̄_{±1} kept, to be uniquely solvable. Its DtN Λ^{(1)} then couples harmonics. This section gives the explicit criterion.

**Setting.**
- Exterior Ω_R = {r > R}.
- H_k = H¹₀,σ(Ω_R) (complex, zero trace at r = R).
- Norms: N_k(v)² = ν‖∇v‖² + |k|Ω‖v‖² for k ≠ 0, and N₀(v)² = ν‖∇v‖².
- Per-harmonic mean-flow block: D_k v = ikΩv − νΔv + U₀·∇v + v·∇U₀ + ∇p, with U₀ uncut (MID_EXTERIOR (iii)).
- Coupling: C_{k←l} w = U_{k−l}·∇w + w·∇U_{k−l} for |k − l| = 1, where U_{±1} are the velocity coefficients of x̄_{±1}.
- The block operator E^{(1)} = D + C is tridiagonal in k.

Constants of the orbit on r > R:
- u_R := sup_{r>R}|U₁(x)|
- h_R := sup_{r>R} r·ln(r/R)·|∇U₁(x)|, which is finite because ∇U₁ = O(r⁻²) plus a wake part that decays exponentially
- σ_R := sup_{r>R} max(0, −λ_min sym∇U₀)
- τ_k := σ_R/(|k|Ω)

**Lemma 3.1 (diagonal, k ≠ 0; PROVED).** |⟨D_k v, v⟩| ≥ γ_k N_k(v)², with γ_k = 1/√(1 + (1+τ_k)²). Hence D_k : H_k → H_k′ is an isomorphism with ‖D_k⁻¹‖_{N′→N} ≤ δ_k := √(1 + (1+τ_k)²).

Proof.
- As in mid_coerx X1: Re z ≥ νg² − σ_R s² and |Im z| = |k|Ω s².
- Then |z| ≥ cosφ·Re z + sinφ·|Im z| for any φ ∈ [0, π/2].
- Choose tanφ = 1 + τ_k. Then cosφ(νg²) + (sinφ − τ_k cosφ)|k|Ω s² = cosφ·N_k².
- Existence follows by Lax–Milgram for e^{−iφ}⟨D_k·,·⟩. ∎

**Lemma 3.2 (couplings; PROVED).** For v and w vanishing at r = R and divergence-free, integration by parts (no boundary terms) gives:
- |⟨C w, v⟩| ≤ u_R(‖∇w‖‖v‖ + ‖w‖‖∇v‖).
- If w = w₀ (source k = 0): |⟨C w₀, v⟩| ≤ (u_R + 2h_R)‖∇w₀‖‖v‖. This uses the exact 2D log-Hardy inequality ‖w/(r ln(r/R))‖ ≤ 2‖∂_r w‖ for w(R) = 0, which is the 1-D Hardy inequality in s = ln(r/R).
- If the target is k = 0: |⟨C w, v₀⟩| ≤ 2u_R‖w‖‖∇v₀‖.

Hence, with l = k ∓ 1:
- c_{k←l} ≤ u_R(1/√(ν|k|Ω) + 1/√(ν|l|Ω)) for k, l ≠ 0
- c_{±1←0} ≤ (u_R + 2h_R)/√(νΩ)
- c_{0←±1} ≤ 2u_R/√(νΩ) ∎

**Theorem 3.3 (invertibility of the ±1 exterior block; CONDITIONAL on δ₀).** Let δ₀ := ‖D₀⁻¹‖_{N₀′→N₀}. This is the steady exterior Oseen-linearisation about the uncut U₀, and it is OPEN (mid_coerx §3; GALDI_B). Set m_{kl} := δ_k c_{k←l}. If

  q := √(max_k Σ_l m_{kl} · max_l Σ_k m_{kl}) < 1   (Schur test),

then E^{(1)} is invertible on ⊕_k H_k, with ‖(E^{(1)})⁻¹‖ ≤ max_k δ_k/(1 − q). The coupled exterior DtN Λ^{(1)} is then well defined on zero-flux traces, by the same lifting argument as MID_LEMMA1 T1–T3.

- The binding rows are k = ±1 and k = 0:
  - q ≲ max{ δ₁[(u_R + 2h_R) + u_R(1 + 1/√2)]/√(νΩ),  4δ₀u_R/√(νΩ) }
  - √(νΩ) = 0.1237.
- For |k| → ∞, m_{kl} = O(u_R/√(ν|k|Ω)). This is consistent with MID_LEMMA1: high harmonics are always perturbative.

**INDICATIVE evaluation.** Inputs: u_R ≈ 0.185 at R = 25 (old FD A₁), wake decay e^{−c₁(R−25)}√(25/R), σ_R ≈ 2.1/R, h_R neglected, δ₀ = 1 (the pure Oseen value).
- R = 25: δ₁ = 1.58, so q ≈ 1.58 × 4.05 ≈ **6.4**. The criterion **FAILS**.
- q < 1 needs u_R ≲ 0.029 (k = ±1 row) and u_R < 1/(32δ₀) (k = 0 row). That happens at **R ≈ 1.8·10²** (INDICATIVE).
  - Compare R ≈ 1.1·10³ for the sup-norm route of MID_EXTERIOR: the energy norm N_k gains about 6×.

**Consequence (PROVED as a logical reduction; numbers INDICATIVE).** Lever (c) cannot be realised as "x̄_{±1} kept exactly in an exact exterior DtN at R = 25, with invertibility by perturbation". This perturbative route does not give that invertibility, and at R = 25 the non-perturbative content (q ≈ 6) sits in 25 < r < R_*. The rigorous version is a **two-radius scheme**:
1. Theorem 3.3 holds on r > R_* (R_* ~ 2·10², to be fixed by rigorous u_R, h_R, σ_R and δ₀).
2. In R < r < R_*, x̄_{±1} is kept exactly **inside the certified finite operator**, so that its invertibility comes from the certificate η, b₁. This needs a forward-team change: either a computational annulus out to R_*, or harmonic-coupled exterior unknowns.
3. |j| ≥ 2 is cut at R with the cost K_B^{≥2}(R) of §2. By the table, |j| ≥ 2 on r > R_* is negligible (e^{−c₂·155} ≈ 3·10⁻²).

## 4. Status

| piece | status |
|---|---|
| Split DF = T_R^{(1)} + 𝒦_{≥2}; Prop. D′ | PROVED |
| K_B^{≥2}(R) formula (ρ^{−|j|} and 1/|j| refinement at k = 0; max over j) | PROVED |
| c_j, r_j*, F_j ratios for j = 1..5 | computed closed form (seconds); VERIFIED |
| K_B^{≥2}(25) size (0.13/ρ² for the k = 0 part; S^ψ, S^∇ unknown) | INDICATIVE / MISSING (needs a_m^{(2)}, F1) |
| Lemma 3.1 (δ_k = √(1 + (1+τ_k)²)), Lemma 3.2 (couplings with log-Hardy) | PROVED |
| Theorem 3.3 (invertibility of the ±1 block if q < 1) | CONDITIONAL on δ₀ (k = 0 exterior Oseen, OPEN) |
| q ≈ 6.4 at R = 25; R_* ≈ 180 | INDICATIVE |

**Remains:**
- (a) δ₀ with the uncut U₀ (the known k = 0 gap).
- (b) Rigorous u_R, h_R and σ_R from the orbit's exterior modes (needs F1).
- (c) S^ψ_{≥2} and S^∇_{≥2}.
- (d) The forward-team decision on the annulus R < r < R_*.
- (e) b₁ = ‖A₁‖ for T_R^{(1)}.

**MORNING_RUNS:** none. No small run is certain to close (a)–(e).
