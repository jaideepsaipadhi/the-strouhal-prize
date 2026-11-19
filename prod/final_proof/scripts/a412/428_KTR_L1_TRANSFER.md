# 428 — K_tr, L¹ trace rows (L_f, L_d): ring→line transfer reduced to one adjoint supersolution; leading constant 1

Status 2026-11-19. REDUCED (proof structure complete; the supersolution inequality is stated and checked to leading order, not yet verified as an arb inequality).
Continues 367's open item ("L_f, L_d need an L¹ transfer lemma; expected C ≈ 1").

## Setting
- **Domain and equation (367):** E = {r > R₀}, and k = 0 exterior vorticity Lω := ∂ₓω − νΔω = 0 in E, ω → 0 at ∞.
- **Γ = {r = R₀}:** the ring.
- **ℓ = {x = R₀, |y| < R₀}:** the trace line. It touches Γ at (R₀, 0).
- **a(y) = √(R₀² − y²):** the right half-ring is x = a(y).
- **Lens Λ = {a(y) < x < R₀}:** the region between that half-ring and ℓ.

## Target lemma
∫_ℓ |ω| dy ≤ (1 + δ̄) ∫_{Γ ∩ {x > 0}} |ω| n_x dσ ≤ (1 + δ̄) ∫_Γ |ω| dσ, with δ̄ small (O(ν/R₀) plus corner terms).
Here n_x dσ = dy along the arc. **The leading constant is exactly 1:** each horizontal line y = const carries the ring value at (a(y), y) to ℓ, and lateral
diffusion only redistributes mass. 368's crude barrier gave ×15–600.

## Proof structure
1. **Kato:** |ω| is a weak subsolution, L|ω| ≤ 0 (no zeroth-order term). Let v be the exterior solution with v = |ω| on Γ. Then |ω| ≤ v (367's maximum principle).
2. **Duality:** let w ≥ 0 solve L*w = −∂ₓw − νΔw = H¹⌊ℓ in E, with w = 0 on Γ and w → 0. Green's identity gives ∫_ℓ v dy = ∫_Γ v·m dσ,
   with m = ν∂_n w ≥ 0 (n into E). The convective boundary term vanishes since w = 0 on Γ.
3. **Comparison:** if w̄ ≥ 0, L*w̄ ≥ H¹⌊ℓ and w̄ = 0 on Γ, then w ≤ w̄ and m ≤ ν∂_n w̄.
   So the lemma reduces to **one adjoint supersolution with ν∂_n w̄ ≤ (1 + δ)n_x on the right half-arc**.

## Exact 1-D model (leading order)
Per horizontal line (drop ∂_yy): −w′ − νw″ = δ_{x=R₀} on (a, ∞), w(a) = 0, w → 0. Solution:
w = 1 − e^{−(x−a)/ν} on (a, R₀), and w = (1 − e^{−L/ν})e^{−(x−R₀)/ν} beyond, with L = R₀ − a. So νw′(a) = 1 per unit y, i.e. per unit arc
m = n_x, total ∫_Γ m dσ = ∫ dy = 2R₀ = |ℓ| ✓.

## Supersolution candidates and what was checked
- **(A) x-profile w̄ = 1 − e^{−(x−a(y))/ν} in Λ (continued as above beyond ℓ).**
  - The 1-D part is exact.
  - Curvature defect: L*w̄ = −νw̄_yy = e^{−t/ν}[(a′)²/ν + a″]. This is ≥ 0 iff y²a ≥ νR₀². So it fails in the tangency strip |y| < √(νR₀) ≈ 2 and within ≈ ν of the corners y = ±R₀.
    The strip defect is ≥ −e^{−t/ν}/R₀ and is absorbed by adding (R₀ − x)/R₀ (since L* of it = 1/R₀).
  - **But** ν∂_n w̄ on Γ equals ∂_n(x − a(y)) = R₀/a = 1/n_x, not n_x. This w̄ has a steep y-dependence through a(y), so its gradient is not normal to Γ.
    The resulting bound ∫ v/n_x dσ = ∫ v dy/n_x² is useless near the top and bottom of the ring.
  - ⇒ **(A) is valid but too weak. Rejected.**
- **(B) boundary-normal profile w̄ = χ(x, y)·(1 − e^{−d·n_x/ν}).** Here d = r − R₀ and n_x = x/r, so the layer thickness ν/n_x matches the horizontal crossing.
  χ is a cutoff equal to 1 on Λ and decaying past ℓ like (A).
  - On Γ: ν∂_r w̄ = n_x ✓ (the 1-D value).
  - **Not yet verified:** L*w̄ ≥ H¹⌊ℓ in E. The terms come from the angular dependence of n_x (O(ν/R₀) relative), the cutoff χ across ℓ (jump condition: ν[w̄ₓ] ≤ −1 needs
    1 − e^{−d n_x/ν} ≈ 1 on ℓ, true except in the tangency strip, where d ≈ y²/2R₀ ≪ ν), and the corners.
  - Expected δ̄ = O(ν/R₀) + O((ν/R₀)^{1/3}) from the corners ≈ 0.07·C at Re 50, R₀ = 100.
  - **Owed:** these inequalities as explicit 1-D arb checks (same style as 367's sup.py).

## Consequence for K_tr
- **Transfer rows:**
  - sup rows (T_W, S_f, S_φ): factor 1 (367, PROVED);
  - L¹ rows (L_f, L_d): factor 1 + δ̄ in ∫_Γ|ω|dσ (this doc, REDUCED to (B)).
- **K_tr** = (transfer factor ≈ 1 + δ̄) × (interior factor: residual → ring trace norm of J_int⁻¹). The interior factor is an orbit-side number from the
  certified core inverse (certinv2 trace rows).
- **Pass line (380):**
  - The pass line is K_tr ≤ 1.17 (street Z₁ 0.32) to 1.72 (0.174), so the interior factor must be ≲ 1.1–1.6.
  - 380's numbers are at Re 65 / R₀ = 300. They must be re-derived for Re 50 / R₀ = 100, with the street coupling G redone using the true street (425–427).

## Update (same day): candidate (B) checked numerically (supB.py, supC.py; sympy-exact L*, dense sampling, ν = 0.04, R₀ = 100; float, IND)
w̄ = 1 − e^{−t} + c·t e^{−t}, t = (r − R₀)x/(rν) (boundary-normal layer of thickness ν/n_x). On Γ: ν∂_n w̄ = (1 + c)n_x ⇒ m ≤ (1 + c)n_x.
- L*(1 − e^{−t}) alone is slightly negative (≈ −e^{−t}/R₀ near the ring, larger 2-D defects only where e^{−t} is negligible); L*(t e^{−t}) > 0 there, so a small c fixes it.
- Least c (sampled over the lens, restricted to |y| ≤ y_cap):
| y_cap | 50 | 80 | 90 | 95 | 98 | 99 | 99.9 |
|---|---|---|---|---|---|---|---|
| c | 0.006 | 0.016 | 0.029 | **0.049** | 0.091 | 0.141 | 0.78 |
- **⇒ transfer factor ≤ 1.05 for the part of ℓ with |y| ≤ 95**; it degrades only in the corner strips |y| ∈ [95, 100] (n_x ≤ 0.31, ring nearly vertical).
- Corner strips: bound them by the sup rows instead (factor 1, 367): ∫_{ℓ, |y|>95}|ω| ≤ 10·sup_ℓ|ω| ≤ 10·sup_Γ|ω|. (Splitting ℓ requires the adjoint source on
  |y| < 95 only; w̄ is then needed only as a supersolution off ℓ_in — the corner region gets the min of w̄ and the 367 barrier.)
- **Status: L¹ rows: factor ≤ 1.05 (+ a sup-row corner term) — REDUCED to arb verification of two explicit 1-D/2-D inequalities on the lens.**
  Replaces the ×15–600 crude bound; K_tr is now governed by the orbit-side interior trace factor.

## Update 2 (same day): tangency removed; corners still open
- **Tangency fix: put the trace line at x = R₀ + 1** (group A's H₊ starts 1 unit downstream; all group-A constants are continuous in R₀). supE.py, same w̄ = 1 − e^{−t} + c t e^{−t}:
  - L*w̄ ≥ 0 on the lens for |y| ≤ 95 with c = 0.051 (|y| ≤ 90: 0.031; ≤ 98: 0.096);
  - jump across the line: w̄ + νw̄ₓ ≥ 1 − O(e^{−25}) (min 1.00000000) — absorbed by a factor (1 + 1e-9);
  - continuation B(y)e^{−(x−R₀−1)/ν} beyond the line: B = 1 − O(1e-11), ν·max B″ ≈ 3e-13 — absorbed likewise.
  ⇒ **bulk transfer factor ≤ 1.051 for the line part |y| ≤ 95** (float, sampled; arb owed). The x = R₀ tangency strip and its jump/continuation problems (supD.py:
  B″ up to 0.26 at G = 0) are gone.
- **Corners |y| ∈ [95, R₀] (ring nearly vertical, n_x ≤ 0.31): OPEN.** A y-dependent c(y) = c₀ + c₁(y/R₀)^p (supF.py) is feasible only for p = 4, and then c reaches
  1.2–1.8 at |y| ≥ 90 — worse than the constant-c result where it already works. Falling back to the sup rows on |y| > 95 costs 10·sup_Γ|ω|, comparable to
  the main term ∫_Γ|ω| for wake-concentrated data — too lossy for an operator-norm K_tr. Needs a corner-adapted barrier (layer aligned with the near-vertical ring;
  the physical transfer there is still ≈ n_x).
- **K_tr status:** sup rows 1 (PROVED, 367); L¹ rows ≤ 1.05 on |y| ≤ 95 (IND, arb owed), corners OPEN; interior factor (residual → ring trace of J_int⁻¹) orbit-side, OPEN.

## Update 3: eikonal supersolution — m ≈ n_x exactly, corner pushed to the top ~0.1–1 % of the line (eik.py, eik2.py; float, sampled, IND)
- **Profile:** w̄ = 1 − e^{−φ/ν} with the eikonal |∇φ|² = φₓ, φ = 0 on Γ. Then L*w̄ = −e^{−φ/ν}Δφ and **ν∂_n w̄ = n_x exactly on Γ** (the 1-D value).
  Rays leave b(θ) in direction (cos 2θ, sin 2θ) (reflection law), φ = cos²θ · s. No caustics; the lens is covered except 31 sample points at the extreme top.
- **Defect:** Δφ > 0 (≈ n_x/R₀ near Γ, ≤ 0.03 inside).
- **Correction κ(r − R₀)e^{−φ/ν}:** keeps w̄ ≥ 0 and adds L* = e^{−φ/ν}κ[−dₓ − νΔd + 2∇d·∇φ + dΔφ], which is ≈ e·n_x near Γ — the same shape as the defect.
  On Γ it adds an **absolute** κν: m ≤ n_x + κν.

| \|y\| ≤ | 95 | 99 | 99.9 | 99.99 |
|---|---|---|---|---|
| least κ | 0.10 | 0.50 | 4.6 | 28 |
| additive κν | 0.004 | 0.020 | 0.185 | 1.13 |

- **L¹ transfer, against the ring L¹ norm (n_x ≤ 1):** ∫_ℓ|ω| ≤ (1 + κν)∫_Γ|ω|dσ on the part |y| ≤ Y₁. The strip |y| ∈ (Y₁, R₀] goes to the sup rows. In A_ROUND4's row
  max(1.4142 S_f, 0.399 L_f), the strip costs 0.282 × (its η-length = 2(R₀ − Y₁)/√(νR₀)).
  - Y₁ = 99: 1.020 + 0.28 = **1.30**.
  - Y₁ = 99.5: ≈ 1.06 + 0.14 = **≈ 1.20**.
  - Y₁ = 99.9: 1.185 + 0.03 = **1.21**.
  - ⇒ **L¹-row transfer factor ≈ 1.2** (was ×15–600). Sup rows: 1 (367). The L_d row has the same structure (T_W/L_d weights 1.4417/1.4669); same factor to O(1 %).
- **Still owed for this half of K_tr:**
  1. The top region near the ring |y| > Y₁ (and the 31 uncovered points) must still be supersolution-covered with the source restricted to ℓ_in. Plan: take the min of w̄ and a
     367-type barrier that is small there.
  2. An arb version of the sampled inequalities.
  3. The L_d row explicitly.
- **K_tr ≈ 1.2 × (interior factor).** Against the pass line 1.17–1.72 (Re 65 sheet; to be redone at Re 50), the interior factor must be ≲ 1.0–1.4. **K_tr is now decided by
  the orbit-side interior factor.**

## Update 4: L_d row; what is left
- **L_d = ∫√(1 + s)|τ_c| ds** (W-weight, s = r − x). On the shifted line x = R₀ + 1 the weight satisfies s_line(y) = √((R₀+1)² + y²) − (R₀+1) < s_ring(y) = R₀ − a(y) for
  every |y| < R₀ (e.g. 11.8 vs 13.4 at y = 50). Mass is carried along y = const, so the weighted transfer is ≤ the unweighted factor times sup(W_line/W_ring) ≤ 1.
  **The L_d row has the same factor as L_f (≈ 1.2).** Rigour: the weighted adjoint source W(y)·H¹⌊ℓ; W varies on the scale R₀, so the extra y-derivative terms are
  O(ν/R₀) relative.
- **Left open:** (1) the top region near the ring above Y₁ with the source restricted to ℓ_in — a grazing (parabolic-corner) boundary-layer barrier, a classical but
  unbuilt estimate; (2) arb versions of the sampled inequalities (implicit ray map ⇒ arb needs a validated ray inversion).
- Both are technical; neither threatens the ≈ 1.2 value. The decisive K_tr factor is the orbit-side interior factor.
