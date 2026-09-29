# mid_glue — norm reconciliation for X1 (1.2) (item mid-coerx-norm-glue)
Pure mathematics. The only computation was a 1-second evaluation of closed-form constants. No MORNING_RUNS entry was made.
Setting: D = {r>1}, V := H¹₀,σ(D) (complex), ‖v‖²_{H¹} = ‖v‖² + ‖∇v‖². Ḣ¹₀,σ is the completion of V in ‖∇·‖, which is a norm on V because of the wall trace. V′ = H⁻¹ and (Ḣ¹₀,σ)′ = Ḣ⁻¹. Write a = |k|Ω, G = G_s, and 𝒟_k as in mid_coerx §1.

## 1. What (1.2) means, made precise (PROVED)
(a) Embedding. ‖∇φ‖ ≤ ‖φ‖_{H¹}, so restriction to V maps Ḣ⁻¹ → H⁻¹ with norm ≤ 1. It is injective because V is dense in Ḣ¹₀,σ (by definition of the completion). So Ḣ⁻¹ ⊂ H⁻¹ and ‖f‖_{H⁻¹} ≤ ‖f‖_{Ḣ⁻¹}.
(b) 𝒟_k is NOT an operator Ḣ¹ → Ḣ⁻¹. The term ikΩv needs v ∈ L². The functional φ ↦ ∫vφ is not bounded in ‖∇φ‖ on a 2D exterior domain (there is no Poincaré or Hardy inequality without a log). So "‖𝒟_k⁻¹‖_{Ḣ⁻¹→Ḣ¹}" has to be read as follows:
  **(1.2′)** For every f ∈ Ḣ⁻¹, the unique v ∈ V with 𝒟_k v = f in V′ (Lax–Milgram, mid_coerx §1) satisfies ‖∇v‖ ≤ √(a²+G²)/(νa) · ‖f‖_{Ḣ⁻¹}.
  Proof: |⟨f,v⟩| ≤ ‖f‖_{Ḣ⁻¹}‖∇v‖, then (1.1). The v is in H¹, not merely in Ḣ¹. ∎
(c) Density steps used in (1.1). For v ∈ V, Re⟨(U₀·∇)v, v⟩ = 0. Proof: for φ ∈ C_c^∞,σ it is −½∫div U₀|φ|² = 0. The form b(v,w) = ∫(U₀·∇)v·w̄ satisfies |b| ≤ ‖U₀‖_∞‖∇v‖‖w‖, so it is continuous on V×V, and the identity passes to the H¹-limit. The same holds for ∫v·S₀v̄, with |·| ≤ ‖∇U₀‖_∞‖v‖². Only U₀, ∇U₀ ∈ L^∞ is needed, which holds (mid_coerx §1). The pressure: ⟨∇p, v⟩ = 0 for v ∈ V by the definition of V′ (solenoidal dual). No density on the f side is needed.
(d) An extra L² bound comes for free: Im z = kΩ‖v‖², so |k|Ω‖v‖² ≤ ‖f‖_{Ḣ⁻¹}‖∇v‖.

## 2. Consumer check (VERIFIED by reading)
ROUTE_B_RESIDUAL.md:205–206 (round 7, used by ASM_THEOREM §2.2) writes X_tail with κ‖Qv‖_{H¹} and ‖𝒟⁻¹‖_{H⁻¹→H¹} ≤ 1/μ. That is the INHOMOGENEOUS H¹. ASM_TAILJOINT uses "L²(τ;L²) with H¹ graph", which is also inhomogeneous. **The consumer does NOT use Ḣ¹ on v.** So (1.2) cannot be plugged in as-is, and the constant must be converted (§3). Note also that Ḣ¹ is not a good choice for the consumer anyway: in 2D exterior domains it does not control L², so the sup-weighted/Bernstein coupling (ROUTE_B_RESIDUAL:166) would fail.

## 3. The converted constant, inhomogeneous H¹ → H⁻¹ (PROVED)
**Lemma G.** For k ≠ 0 and f ∈ H⁻¹, 𝒟_k v = f has a unique v ∈ V, and
  ‖v‖_{H¹} ≤ C_H(k) ‖f‖_{H⁻¹},  C_H(k) = √(a² + (ν+G)²)/(νa) ≤ √(a²+G²)/(νa) + 1/a.
Proof. Let z = ⟨𝒟_k v, v⟩. By §1(c), Re z ≥ νg² − Gs², Im z = kΩs² (g = ‖∇v‖, s = ‖v‖). For θ ∈ [0, π/2],
  |z| ≥ Re(e^{∓iθ}z) ≥ cosθ·ν g² + (sinθ·a − cosθ·G) s² ≥ c(θ)(g² + s²),  c(θ) = min(ν cosθ, a sinθ − G cosθ).
The first entry decreases in θ and the second increases, so the max is at equality: tanθ* = (ν+G)/a, which gives c* = νa/√(a²+(ν+G)²). Then c*‖v‖²_{H¹} ≤ |⟨f,v⟩| ≤ ‖f‖_{H⁻¹}‖v‖_{H¹}. The same c* gives existence by Lax–Milgram. The ≤ step is the triangle inequality in ℝ². ∎
Relative cost against (1.2): C_H/C_Ḣ ≤ (ν+G)/G for all k (the ratio is monotone in a). With G = ν·8.1² = 2.6244 this is ≤ 1.0152.

Numbers (INDICATIVE: G_s is not yet a rigorous sup, per MIDDLE_LOG, and Ω = 0.3833 is back-solved from the k=1 value 173 in mid_coerx):
| k | (1.2) Ḣ | Lemma G, H¹ |
|---|---|---|
| 1 | 173.0 | 175.6 |
| 2 | 89.2 | 90.4 |
| 3 | 62.3 | 63.1 |
| 5 | 42.4 | 42.8 |
| 7 | 35.0 | 35.2 |

Weighted variant. If the consumer uses ‖v‖²_{H¹_λ} = λ²‖v‖² + ‖∇v‖², the same proof gives c* = min over the equality point of (ν cosθ, (a sinθ − G cosθ)/λ²), that is, tanθ* = (νλ² + G)/a, and C = √(a² + (νλ²+G)²)/(νa).
X2 (Galerkin tail on W_R): the same conversion holds with (ν, G) → (μ_R, σ_R), where the dual is W_R′ in the inhomogeneous pairing.

## 4. Remains
- The consumer must fix which H¹ (plain, or λ-weighted) κ‖Qv‖ uses. Then take the matching C from §3.
- G_s rigorous sup (MIDDLE_LOG Remains b). Every number above is indicative until that is done.
- Ω here is back-solved, not certified (N3).
- The k=0 block is not covered: a = 0 and Lemma G degenerates. That is consistent with (H_W) at k=0 being OPEN.
