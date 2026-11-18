# 390 — Cutting the cost of each certified harmonic: (a) coupling-bandwidth truncation [PROVED], (b) near-field-only certification for mid k [REDUCED, one obstacle]

Status: 2026-11-18. Self-refereed (§4). Target: the certified core, ≈ 85 % of the Re 50 budget (389 estimate: 150–500 pod-h). Its cost ∝ (#harmonics)·n²·b.
Note: the a390/ folder already held ts0/ts1 prototype scripts; this doc is new and unrelated to them.

## (a) Lemma 390a — truncate the harmonic coupling bandwidth (PROVED)
DF(x̄) couples harmonic k to k ± j through ū_j, |j| ≤ K_s. Write DF = L_b + N_>, where L_b keeps the couplings |j| ≤ m and N_> = Σ_{m<|j|≤K_s}
[(ū_j·∇)· + (·)·∇ū_j] shifted by j. If C_b is a certified approximate inverse of L_b with ‖I − C_b L_b‖ ≤ z_b and ‖C_b‖ ≤ s, then
‖I − C_b DF‖ ≤ z_b + s·‖N_>‖, with

  ‖N_>‖ ≤ Σ_{m<|j|≤K_s} (sup|ū_j|·c_∇ + sup|∇ū_j|),

where c_∇ is the derivative gain of the core norm (the same constant as in the existing Z₁ rows). ∎ (A one-line perturbation bound. All inputs are orbit sups,
already on the enclosure list.)

**Size (IND).** At Re 50 the harmonics fall at q ≈ 0.12 (0.42 × the Re 65 rate by Landau, 386), with |ū₁| ≈ 0.35. For s ≈ 70 and a defect budget of 3e-3:
Σ_{j>m} 0.35 q^{j−1}·(c_∇ + 1) ≲ 3e-3/70 needs q^m ≲ 1e-5/(c_∇+1), i.e. **m ≈ 5–6**. So the certified bandwidth falls from b ≈ 2K_s + 1 ≈ 21
to b ≈ 11–13: **×0.55–0.6 on all certification.** At Re 65 (q ≈ 0.43) the same rule gives m ≈ 14, so no gain there; another Re 50 advantage.

## (b) Near-field-only certification for mid k (REDUCED)
Idea: for k ≥ k_F, certify only r ≤ R_N + g, and treat r ≥ R_N by a far-region tail lemma. The far region has no wall and only weak near-wake strain, so its
T′ threshold is small. Model (IND) at r ≳ 15, Re 50: Ū ≲ 1.3, σ ≲ 0.5, g ≲ 1, so T*_far ≈ 1 + √(1.7·0.5/0.04) ≈ 5.6 and **k₀_far ≈ 15** (against ≈ 40 globally).

Gluing would follow 105's parametrix (data partition χ̃, solution cuts χ, stream-function cut ψ∇^⊥χ). The commutator terms act on solutions at
a distance g from their data. They are small if the far/near inverses decay spatially at rate a: e^{−ag} ≤ 0.05 with g = 6 needs a ≈ 0.5.

**Spatial decay via T′ (sketch).** Conjugating by e^{a·x} turns U·∇ into U·(∇ − a) (a zeroth-order term of size Ū|a|) and −νΔ into −νΔ + 2νa·∇ − ν|a|²
(a first-order term with coefficient 2ν|a|, which enters like 389's W). The T′ threshold rises by ≈ (Ū + 2C_U)|a| + ν|a|². With a = 0.5 that is +2.3, so
k_F ≈ (5.6 + 2.3)/0.3825 ≈ 21.

**Obstacle (why this is REDUCED, not PROVED).** Conjugation by e^{a·x} does not commute with the Leray projector, so a pressure term
2a⟨p, w²u·e⟩ appears, and the weight e^{a·x} is not uniformly A₂ for Calderón–Zygmund. Possible routes, none written:
(i) a vorticity formulation in the far region (no wall there, so the 04 boundary-term objection does not apply), with a weighted Biot–Savart bound;
(ii) a polynomially weighted energy (A₂-admissible weights), which gives algebraic rather than exponential decay. That needs g larger (≈ 10–15) but is
likely provable; (iii) Bogovskii correction on the ring.

**Size if (b) holds (IND).** Certify k < 21 on the full core (r ≤ 100, as now), and 21 ≤ k < 50 only on r ≤ R_N + g ≈ 21–30. With production radial
meshes (h ≈ 4.5–11 outside the wall layer), the element count on r ≤ 30 is about 0.6 of that on r ≤ 100, so n² is about 0.36. Cost: 21 + 29×0.36 ≈ 31 harmonic-
equivalents instead of 50, i.e. **×0.63**.

## 3. Budget after 390 (Re 50, IND)
| item | 389 | after 390a | after 390a + 390b |
|---|---|---|---|
| certified core | 150–500 h (unmeasured coupling, see §4 iii) | ×0.27 of that | ×0.17 of that |
| everything else (389 table) | 45–120 h | same | same |
| **total** | 200–600 h | **≈ 85–260 h** | **≈ 70–205 h** (all ±×10 on the certified line) |

## 4. Self-referee
- 390a: correct. It is the standard perturbation bound for an approximate inverse. One caution: c_∇ must be the actual derivative-gain constant of the core
  norm (graph norm, ASM §8.2). If that norm has no derivative gain at the core level, ‖N_>‖ must instead be routed through C_b's
  smoothing (‖C_b ∇‖), which is the same certified quantity the existing Z₁ rows use. The truncation conclusion (m ≈ 5–6) is robust: each extra harmonic
  buys ×8.
  **Checked against the code (certinv2.py):** certinv2 certifies **one real harmonic block at a time** (`sebuild PREFIX k`). Its "b" is the
  interface-block size, **not** a harmonic bandwidth. So (i) 390a's gain is not already counted; (ii) the coupled core has no measured cost at all. The
  coupling ū_j acts pointwise in space, so it never couples radial elements (57 §3); the coupled element blocks are block-banded in k with half-width m.
  A flop model gives cost ∝ Σ_elements K·n_e³·(2m+1)² (memory ∝ 2m+1). **The 390a gain is therefore ×(11/21)² ≈ 0.27 in time (×0.5 memory), not ×0.55.**
  (iii) **389's certification line (per-harmonic time × #harmonics) is not a measurement of the coupled cost.** The flop model puts the
  coupled cost at (2m+1)²/κ × the uncoupled one, where κ is certinv2's overhead outside the element LUs (unknown; the 2.7–4.5 h/harmonic is far above the
  ~10¹² element flops, so κ is large). **The certification line is uncertain to ×10 either way until one coupled run (m = 5, production n) is timed.**
- 390b: the decay mechanism is the same algebra as 389, but the Leray/pressure obstacle is real and unresolved. The near/far numbers are model values.
- Verdict: **390a ACCEPT (gain conditional on the certinv2-b check); 390b REDUCED, one named obstacle.**

## 5. Follow-up on (b): the obstacle is deeper than pressure. (b) is CLOSED NEGATIVE for this mesh class
Working the routes in (b):
1. **The potential part does not decay exponentially.** For k ≠ 0 the velocity induced outside the vorticity support is ∇φ with Δφ = 0. It decays only
   algebraically (dipole ~ r⁻²). So no exponential spatial decay holds for the *velocity*, whatever the weight or formulation: only the vorticity decays.
   With data at r ≤ R_N and a ring at R_N + g, the potential leak is ~(R_N/(R_N+g))² ≈ 0.5 at R_N = 15, g = 6. Not small. Handling it exactly
   (multipole/DtN on the near boundary) is precisely what 105's ψ-cut and 174-A potential lemmas already do at ρ ≈ 37–50.
2. **Downstream, the base vorticity gradient ∇Ω does not decay exponentially** (the street persists). In the vorticity formulation the term
   u·∇Ω grows under e^{a·x} or e^{ar} weights along the wake. Only off-wake/upstream weights (e^{β(r−x)}, as in the old Lemma V) are admissible, and they give no
   downstream decay.
3. The polar spectral mesh (global angular Fourier basis) cannot exploit a sector-shaped near region (small upstream and laterally, long downstream).

Net: the near-field radius cannot be taken below the existing core (r ≤ 100, with 105's exterior) for mid k on this architecture. **The ×0.63 is withdrawn.**
Also checked and rejected: localised energy cut-offs to remove the wall/free-stream mixing in T* (387). A cut-off of width δ costs ≈ 3C_U/δ through the
commutator and the pressure (‖p‖ ≤ 2‖Uu‖ by Riesz transforms), which is ≥ the wall strain it removes. So T* ≈ 13–15 is the floor of this lemma family, and
k_c ≈ 45–50 is the floor of the 388/389 layout.

**Budget line after 390 (Re 50, IND): ≈ 85–260 pod-h (390a only), ±×10 on the certified line until one coupled run is timed.**
