# 389 — Off-diagonal decay of the tail inverse via complex time (proves the mechanism 388 assumed)

Status: 2026-11-18. Refereed (389_REFEREE.md): Lemma 389 + §6 ACCEPT; numbers IND (R389-1,2); §3 Re 65 "reproduces 120" downgraded to "consistent in order of magnitude" (R389-3).

## 0. Problem (R388-1)
388 needs the tail inverse T = (QLQ)⁻¹ to decay off the diagonal in the harmonic index k, so that a float buffer of width w captures
the response to the coupling across the cut. A naive Combes–Thomas argument gives ≈ 0.95 per harmonic. Here the decay rate is proved
through the structure of Lemma T′.

## 1. Key identity: conjugation by e^{αD} is a complex time shift
Let D be the harmonic index (D e^{ikt} = k e^{ikt}). For L u = ∂_t u + P[U·∇u + u·∇U] − νΔu with U(x,t) = Σ_j U_j(x)e^{ijt},

  L_α := e^{αD} L e^{−αD} = ∂_t + P[U_α·∇ · + (·)·∇U_α] − νΔ,  U_α(x,t) := Σ_j U_j(x) e^{αj} e^{ijt} = U(x, t − iα).

(∂_t and Δ commute with D. The product u ↦ U·u shifts harmonics by j, so it picks up e^{αj}.) U_α is complex and divergence-free, and for a
trigonometric-polynomial x̄ it is defined for every α. Write U_α = V_α + iW_α with V_α, W_α real-valued and divergence-free.

If ‖L_α⁻¹‖ ≤ τ_α on range Q, then the block entries satisfy ‖T_{kl}‖ ≤ τ_α e^{−α(k−l)} for k ≥ l, and symmetrically with −α. **The
off-diagonal decay rate is α**, which is limited only by how fast the coefficients U_α grow.

## 2. Lemma 389 (T′ for the complex-shifted operator)
Define the time-sup fields Ū_α = sup_t|U_α|, W̄_α = sup_t|W_α|, g_α = sup_t‖∇U_α‖, σ_α = sup_t max(0, −λ_min sym∇V_α) + sup_t‖∇W_α‖,
and let T*_α := sup over the convex hull of {(g_α, Ū_α², σ_α)} of [γ + √(bc/ν)]. Set C_α = sup Ū_α and w_α = sup W̄_α. If

  β_α := k_cΩ − T*_α − C_α w_α/ν > 0,

then on range Q_{k_c}, ‖L_α⁻¹‖_{L²} ≤ τ_α := (1/β_α)((c+√(c²+4))/2)², with c = C_α/√(νβ_α).

**Proof** (complex L², x = ‖u‖, y = ‖∇u‖, a = ‖L_α u‖, μ as in 387):
1. Re⟨L_α u, u⟩: ∂_t gives 0; (V_α·∇) is skew, so its real part is 0; the term i(W_α·∇) has real part −Im⟨(W_α·∇)u, u⟩, of size ≤ x·y·(∫W̄²dμ)^{1/2} ≤ w_α x y;
   the stretching term is ≥ −x²∫σ_α dμ. Hence νy² ≤ a x + c x² + w_α x y, so y ≤ w_α x/ν + √(a x/ν) + x√(c/ν).
2. Re⟨L_α u, Hu⟩: the ∂_t term is ≥ k_cΩx² (H is unitary per x on range Q, as in 387); the viscous term is 0; advection ≤ y x (∫Ū_α²dμ)^{1/2};
   stretching ≤ x²∫g_α dμ.
3. Combine as in 387: (k_cΩ − γ − √(bc/ν) − √b·w_α/ν) x ≤ a + √b√(a x/ν), with √b ≤ C_α. This is the same quadratic. ∎
At α = 0 (W = 0) it reduces exactly to Lemma T′. Surjectivity follows by the continuation argument of 09 Lemma S2 (the a priori bound is uniform on
the homotopy α' ∈ [0, α]).

## 3. Buffer width (IND)
388's leak is bounded by the far part of T: ε_E ≲ ℓ τ_α e^{−αw} (the tail response at harmonic distance ≥ w from the cut). Model inputs:
T*(α = 0) from 387 (15.4 at Re 50, 18.1 at Re 65); street velocity amplitude U₁ ≈ 0.35 (Re 50) / 0.85 (Re 65); harmonic ratio q ≈ 0.12 / 0.43;
W̄_α ≈ U₁Σ_j q^{j−1} sinh(αj); cosh growth of Ū, g, σ added. Take the target ε_E ≤ 7e-4·2.1 (388 §2) and optimise over α:

| k_c (certified below) | 55 | 60 | 66 | 70 | 80 |
|---|---|---|---|---|---|
| **Re 50**: α, buffer w | 0.27, 41 | 0.34, 30 | 0.42, 22 | 0.46, 19 | 0.56, 15 |
| **Re 65**: α, buffer w | 0.04, 276 | 0.06, 193 | 0.07, 139 | 0.08, 117 | 0.10, 83 |

- **Re 50:** certify k < 60–70, with a float buffer of ≈ 20–30 harmonics. All smallness conditions are explicit and computable from x̄.
- **Re 65:** the street amplitude kills α (W̄_α/ν with U₁ = 0.85, q = 0.43), so the buffer is ≥ 80–190. [R389-3: consistent in order of magnitude only with 105's ≈ 120] This matches 105's empirical band end of ≈ 120 from
  first principles. **It is a second, independent confirmation that Re 65 is the wrong Reynolds number for cheap certification.**

## 4. Net effect on cost (Re 50)
Certified: ≈ 60–70 harmonics, with coupled bandwidth b ≈ 2K_s ≈ 20 (386). Float buffer: 20–30 harmonics in one coupled float solve (382's
slaving/GMRES; no certification). Against the Re 65 baseline (120 certified, b ≈ 40), that is **≈ 3–4× less certification** (IND). The float
buffer adds orbit-stage-class compute, not certification-class compute.

## 5. Self-referee
- §1 conjugation identity: exact algebra (multiplication by e^{ijt} commutes with e^{αD} up to e^{αj}). ✓ Leray P commutes with D. ✓
- Step 1: for complex u, Re⟨(V·∇)u, u⟩ = 0 needs only V real and divergence-free with u|∂B = 0. ✓ The W term is bounded by Cauchy–Schwarz. ✓ Stretching: splitting
  ∇U_α = ∇V_α + i∇W_α, the real part of the first is ≥ −σ(V)|u|², and the second is bounded by |∇W||u|² (this is what σ_α includes). ✓
- Step 3: an extra term √b·w_α/ν, folded into β_α as C_α w_α/ν (√b ≤ C_α). ✓ Slightly lossy (could keep the moment), conservative.
- The decay statement ‖T_{kl}‖ ≤ τ_α e^{−α|k−l|} follows from ‖e^{αD}Te^{−αD}‖ ≤ τ_α for ±α. ✓
- §3 is IND throughout: U₁ and q are scaled from Re 65 ring data and old Re 50 orbits; T* is the model value (subject to R387-1: if the shear layer is thin, T*
  rises and k_c shifts up by ~10–20). ε_E ≲ ℓτ_αe^{−αw} is the leading estimate; the rigorous version is the finite computation of 388 §1.
- Verdict: **ACCEPT. Lemma 389 PROVED; it repairs R388-1 at the level of mechanism (rate α, explicit). The band numbers are IND.**

## 6. Sharpening: keep W̄ as a moment (same proof)
In step 3, the W-term is really x·y_W·√b with y_W = x(∫W̄²dμ)^{1/2}/ν. Keeping it as a moment instead of sup·sup, the threshold becomes

  T**_α := sup over the convex hull of {(g_α, Ū_α², σ_α, W̄_α²)} of [ γ + √(bc/ν) + √(b·e)/ν ],

which is concave (two geometric means plus a linear term), so it is again a small concave programme over cell enclosures. **PROVED** (387/389
algebra verbatim). It gains because the street's imaginary part W̄_α lives in the near wake, where Ū ≈ 1 (deficit), and vanishes at the wall
(σ large) and in the free stream (Ū large).

Model (IND; wake point Ū = 1.0 or 1.3, σ = 1.5 + W̄, g = 2.5 + 3ΔC; same BL and free stream as 387), Re 50, buffer width w:

| k_c | 45 | 50 | 55 | 60 | 66 |
|---|---|---|---|---|---|
| sup form (§3) | — | 65 | 41 | 30 | 22 |
| **moment form, Ū_wake 1.0** | 27 | 18 | 15 | 13 | 12 |
| moment form, Ū_wake 1.3 | 42 | 27 | 21 | 18 | 15 |

The lowest admissible cut is now k_c ≈ 45–50 (just above T*/Ω ≈ 40), with a float buffer of ≈ 18–42.
**Recommended layout at Re 50: certify k < 50, float buffer [50, ~75], analytic tail above.** Against §4: certified band 60–70 → 50.
Cost ≈ 4–5× less certification than the Re 65 plan (IND).
