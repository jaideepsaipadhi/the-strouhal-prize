# 208 — I2 closeout: H8 route decision, C_Y / p_b certification, m = 1 map for general G, w_c in Stein–Weiss; Y-norm type for 204

Parameters: ν = 2/65, D = 1.3635, R₀ = 200, α = ½, W = √(1+r)√(1+r−x₁). Inputs from 201 (X = ‖r^{1/2}∇v‖_{[1,R₀]}, a := ‖r^{-1/2}v‖ ≤ 2X + T_v,
T_v ≤ 0.5588‖v‖_W, C_Y = 4.83 + 0.50463 p_b, 2√I_W = 13.93 IND, κ_b = 219, N_in ≈ 10 IND).
New scratch script (float, arithmetic only): scratchpad/l4dy.py (annular Ladyzhenskaya optimisation). No new orbit runs.

## 1. H8: can the inner inverse output sup W|v|? — NO with Y0 as defined; L⁴ route kept and sharpened ×4.4
**Obstruction (structural, PROVED at the level of norms).** Y0 = ‖r^{1/2}ψ_f̃‖ + w_c|c| is an H⁻¹-type data norm (f = ∇·G, G ∈ r^{-1/2}L²).
The inverse gains one derivative: best possible output is weighted H¹ (= X). In 2-D, H¹ ⊄ L^∞, so no bound sup W|v| ≤ N_W‖f‖_{Y0} exists
for any N_W < ∞ (take G = cut-off of log log(1/|x−x₀|)-type stresses: finite Y0, unbounded v). Both candidate mechanisms need MORE data:
| mechanism | what it needs | constant (formula) | cost |
|---|---|---|---|
| weighted H² → sup (Agmon on unit cells, ‖u‖²_∞ ≤ C_A‖u‖‖u‖_{H²}) | L²-type data (G ∈ H¹ loc) | sup W\|v\| ≤ C_A^{1/2}·sup_cell(‖Wv‖‖Wv‖_{H²})^{1/2} | inverse Y0 → H²_W: a ν⁻¹-scale elliptic gain (Stokes-layer ℓ ~ ν = 0.031 ⇒ ≥ 1/ν = 32.5 per derivative), and every data row (H5, cross term, DF·A) must be re-bounded in L² |
| Oseen-kernel / local W^{1,q} (q > 2, Morrey) | G ∈ W-weighted L^q, q > 2 | sup_Q\|v\| ≤ C₁ℓ⁻¹‖v‖_{L²(2Q)} + C_CZ(q)ν⁻¹ℓ^{1−2/q}‖G‖_{L^q(2Q)} (+ advection ℓ\|ū\|/ν) | extra L^q data row; explicit Stokes CZ constant C_CZ(q) on cells NOT available; boundary layers at r = 1, R₀ need their own traces |
Either way N_W is a NEW, un-measured inverse norm of size ≳ N_in/ν-type, and it must be compared with the gain 81 vs C_Y·(L⁴ constant).

**Sharpened L⁴ route (NEW, PROVED, elementary).** Annular Ladyzhenskaya on A = {ρ < r < λρ}, no boundary conditions:
  ‖g‖⁴_{L⁴(A)} ≤ λρ(∫dθ sup_r g²)(∫dr sup_θ g²),  ∫dθ sup_r g² ≤ ρ⁻¹(N²/((λ−1)ρ) + 2NM),  ∫dr sup_θ g² ≤ N²/(2πρ) + λNM
(1-D: sup f² ≤ L⁻¹∫f² + 2∫|ff′| on an interval, ≤ (2π)⁻¹∫f² + ∫|ff′| on a circle; |∂_θg| ≤ λρ|∇g|; N, M = ‖g‖, ‖∇g‖ on A). So
  **‖g‖²_{L⁴(A)} ≤ √λ·√((N²/((λ−1)ρ) + 2NM)(N²/(2πρ) + λNM))**  (λ = 2: ≤ 2.828NM + 0.820N²/ρ; matches 195's 2.828).
g = r^{1/4}|v|: N ≤ (λρ)^{3/4}a_k, M ≤ ρ^{-1/4}(b_k + a_k/4) (a_k, b_k = annulus pieces of a, X). AM–GM (s = √(λ/2)) makes it a quadratic
form × ρ^{1/2}; sum over geometric annuli [1, R₀] (‖g‖₄² ≤ Σ_k‖g‖²_{4,k}) and Cauchy–Schwarz in k, worst ρ = R₀/λ:
  **‖g‖₄² ≤ 31.10·a(X + a/4) + 26.19·a²,  a = 2X + T_v**  (optimum n = 15 annuli, λ = 1.424; √ρ_top = 11.85).
At T_v = 0: **‖g‖₄² ≤ 198.1 X²** (vs 866.9 X² in 201: ×4.4). Loss now ∝ √R₀ (not R₀^{3/2}).
⇒ Z2_00(inner, Y0) ≤ C_Y·198.1 ≈ **2.2e3 per X²** (was 9.6e3).
**Recommendation: L⁴ route (X only).** It needs nothing beyond N_in and is closed; the W-sup row needs a new data row and a new inverse
norm N_W (OPEN, likely ≥ N_in/ν). Keep W only for the group-A side and for T_v.
Status H8: **CLOSED (constants, L⁴ route; T_v term explicit)**; W-sup route **DECIDED AGAINST** (obstruction as above). Loop value still
needs N_in on the R = 200 orbit.

## 2. C_Y and p_b
**What p_b is.** p_b = ‖r^{1/2}Ψ[G_b]‖_{L²(r>1)}/|c_b|, Ψ = tail-free exterior stream map (ψ_{f_b} minus its sin θ doublet c_b sinθ/r).
Since f_b = L₀v_b with ψ_b compact in [1.15, 20], s_b := curl f_b is compact and splits EXACTLY (ω_b = −Δψ_b, ū = e₁ + ũ):
  s_b = −νΔω_b + ∂₁ω_b + ∇·F_b,  F_b := ũω_b + v_bω̄  (div ũ = div v_b = 0)
  ⇒ ψ_{f_b} = −νω_b − ∂₁ψ_b + Δ⁻¹_ext∇·F_b  (first two compact, zero at r = 1: exact Dirichlet solutions).
So Ψ[G_b] = (−νω_b − ∂₁ψ_b) + Ψ[∇·F_b]; the doublet c_b lives only in the F_b part (Lemma 201-B). Per mode m (Fourier of s):
  Ψ_m(r) = ∫₁^{20} g_m(r,ρ)s_m(ρ)ρdρ − δ_{m1}c_m/r,  g_m = −(r_<^m − r_<^{-m})r_>^{-m}/(2m),  c₁ = −½∫s₁(ρ²−1)dρ;
  for r ≥ 20: Ψ₁ ≡ 0, Ψ_m = a_m r^{-m} (m ≥ 2), tail norm analytic: 2π·2|a_m|²·20^{3−2m}/(2m−3).
p_b² = Σ_m [2π·2∫₁^{20}|Ψ_m|²r²dr + tail_m]/c_b². Every integrand is explicit in (ψ_b spline coefficients, ū, ω̄ on r ≤ 20).
**Rigorous a-priori fallback (PROVED):** p_b ≤ 4.83ρ_b (191 map, valid for arbitrary G by §3) ⇒ C_Y ≤ 4.83 + 2.437ρ_b ≈ 74 (ρ_b = 28.5): the 191 route.
**Certified value: must be computed on the FINAL x̄.** ū, ω̄ are the final x̄'s Galerkin functions; no arb evaluator of that basis exists
yet, so no rigorous number here. Recipe (per mode, radial arb quadrature, ~10³ nodes on [1.15, 20], m ≤ 6+M_ū):
- explicit part −νω_b − ∂₁ψ_b: arb now (polynomial splines); F_b part: arb Green's quadrature (g_m continuous, kink at ρ = r: split the
  integral at r).
- Float version: `scripts/i2_border.py <orbit.npz> 20 12` (prints p_b as ‖r^{1/2}ψ~_b‖/|c_b|); on the final orbit run it at N and 2N.
**IND values and drift:** p_b = 12.33 / 12.46 (N384, G / G+X designs), 11.17 / 11.36 (N192). If O(h²): extrapolated ≈ 12.7–12.8; if O(h): ≈ 13.5.
⇒ **C_Y ∈ [11.1, 11.7] (IND)**; use **C_Y = 11.8** as the planning value (5 % margin over the O(h) extrapolate).
Status: **REDUCED** — exact formula and exact split; value IND; rigorous number = arb run on final x̄ (needs gal-basis arb evaluator, OPEN).

## 3. m = 1 map constant 1.8 for arbitrary G — HOLDS (no correction)
m = 1 Dirichlet exterior Green's function (190): ψ₁(r) = −(1/2r)∫₁^r s₁(ρ²−1)dρ − ½(r − 1/r)∫_r^∞ s₁dρ. Split ∫₁^r = ∫₁^∞ − ∫_r^∞:
  **ψ₁(r) = c₁/r + (1/2r)∫_r^∞ s₁(ρ)(ρ² − r²)dρ = c₁/r + Ψ₁[s](r)**, c₁ = −½∫₁^∞s₁(ρ²−1)dρ   (identity, every s; no c = 0 used).
Ψ₁[s](r) depends only on s on ρ > r. 191's two integrations by parts are on {ρ > r}: the circle term uses G on ρ = r only, the volume term
∇∇φ_r on ρ > r; neither uses c(f) = 0 or G(1) = 0. Hypotheses used: G = o(r⁻¹), ∇G = o(r⁻²) at ∞ (190 referee; automatic for data
truncated at R₀), |A n⊗n|_op ≤ 1. Hence for **every** G:
  ‖r^{1/2}Ψ₁[G]‖ ≤ (1 + 0.8)‖r^{1/2}G‖ = 1.8‖r^{1/2}G‖;  |m| ≥ 2: ≤ 4.48 (190, any G with G = 0 on r = 1); orthogonal ⇒ 4.83.
Therefore ψ_f̃ = Ψ[G] − (c/c_b)Ψ[G_b] and **C_Y = 4.83 + 0.50463·p_b stands**. This is the line the 201 referee asked for.
Status: **CLOSED** (constants exact; decay hypothesis as in 190).

## 4. w_c in the Stein–Weiss constant
**Definition.** w_c > 0 is the free weight on the scalar border row of Y0 (‖f‖_{Y0} = ‖r^{1/2}ψ_f̃‖ + w_c|c(f)|). It is a design choice,
not a quantity to be bounded. With X̂₀f = X̂₀f̃ + (c/c_b)v_b: ‖X̂₀f‖_X ≤ N_in‖r^{1/2}ψ_f̃‖ + κ_b|c| ≤ max(N_in, κ_b/w_c)·‖f‖_{Y0}.
**c-row for the cross term (NEW, direct):** c(f) = −(1/2π)∫G:A∇∇q, |∇∇q|_F = 2√2r⁻³, |G| ≤ 2|ũ|‖v‖_W/W, |ũ| ≤ S r^{-1/2} (S = 2.2485, IND):
  |c| ≤ (√2/π)·2S·∫_{1<r<200} r^{-5/2}W⁻¹dA·‖v‖_W = (√2/π)·2S·3.0629·‖v‖_W = **6.20‖v‖_W**  (mpmath quad) — vs 0.50463·13.93 = 7.03 by 201.
**Corrected constant:**
  ‖f‖_{Y0} ≤ (C_Y·13.93 + 6.20·w_c)‖v‖_W.
| w_c | Y0 constant | ‖X̂₀‖_{Y0→X} | end-to-end X per ‖v‖_W |
|---|---|---|---|
| 1 | 11.8·13.93 + 6.20 = **170.6** (201's "155" + w_c term; 161.9 at C_Y = 11.12) | κ_b = 219 | 3.7e4 |
| w_c* = κ_b/N_in ≈ 21.9 | 164.4 + 135.8 = **300** | N_in ≈ 10 | **3.0e3** |
End-to-end bound is minimised at w_c* and equals 13.93·N_in·C_Y + 6.20·κ_b ≈ 1.64e3 + 1.36e3 (independent of how w_c is reported).
**Use w_c = κ_b/N_in** once N_in (R = 200 orbit) is measured.
Status: **REDUCED / IND** — algebra CLOSED; I_W(ũ,200) splice and S are float grid values; κ_b, N_in from the orbit.

## 5. (separate) Y-norm type in the 204 budget; tail gain
- trr_core.grams: GY = Σ⟨Aφ_i, Aφ_j⟩ with weight 2πw·r·r^{2a} — **plain L² Gram of the test velocities**. Y = Riesz representer of the rows
  in span{Aφ_i} in L² (140 §1: "‖f‖_Y ≤ ‖f‖_{L²(w_Y)}"). bud_budget.py's Y/packed = 0.0173 comes from trr_ynorm with this Gram.
- 154 §1.7 mandates Y_c = H⁻¹ (K_a Stokes a-Gram) but that Gram is **not implemented** (no K_a in scripts); 154 marks the 140 numbers RECOMPUTE.
**Decision: the Y in 204's budget is L²-type (momentum residual, L²).**
Tail gain with X = ‖ζ‖ = ‖∇u‖ (140 X), tail |m| > M, core radius R = 100: test the momentum equation with u (convection skew, as 204):
  ν‖∇u‖² ≤ ‖f‖_{L²}‖u‖ ≤ ‖f‖(R/M′)‖∇u‖ ⇒ **g_t = R/(νM′)**, M′ = M+1 for the stream mode, M for Cartesian velocity components (modes m±1).
**⇒ tail gain = 66 (R/(ν(M+1)) = 66.3; strict Cartesian form 67.7), NOT 135.** The 204 referee's pairing is reversed: R²/(ν(M+1)²) = 135
is the gain for L² VORTICITY data (momentum-H¹); H⁻¹ momentum data gives ‖∇u‖ ≤ ν⁻¹‖f‖₋₁ = 32.5‖f‖₋₁ (no M-gain, but ‖f‖₋₁ ≤ (R/M)‖f‖).
Caveats: (i) k = 0 tail with the r^{∓a} weights: ‖r^{-a}ζ‖ ≤ ‖ζ‖ and ‖r^{-a}u‖ ≤ (R^{1−a}/M)‖∇u‖ give g_t⁰ ≤ R^{1/2}/(νM) ≈ 6.8 (a = ½);
(ii) "convection skew" holds for ū·∇ only; the u·∇ū tail coupling belongs to Z, as 204 already books it.
Status: **CLOSED (decision)** — g_t = 66 (L² Y, as implemented); switches to 32.5·‖·‖₋₁ if the 154 K_a Gram is adopted.

## Summary
| item | status | key numbers |
|---|---|---|
| H8 route | CLOSED (L⁴ constants) / W-sup DECIDED AGAINST | Y0 is H⁻¹-type ⇒ no sup output in 2-D; annular L⁴: ‖g‖₄² ≤ 31.10a(X+a/4) + 26.19a², **198.1X²** at T = 0 (was 866.9) |
| p_b, C_Y | REDUCED (IND value) | exact split Ψ[G_b] = −νω_b − ∂₁ψ_b + Ψ[∇·F_b]; C_Y ∈ [11.1, 11.7] IND, plan 11.8; rigorous fallback ≤ 74; arb on final x̄ OPEN |
| m = 1 map, general G | CLOSED | ψ₁ = c₁/r + Ψ₁ identity; 1.8 and C_Y = 4.83 + 0.50463p_b hold for all G |
| w_c in Stein–Weiss | REDUCED / IND | Y0 ≤ (13.93C_Y + 6.20w_c)‖v‖_W; w_c* = κ_b/N_in; end-to-end ≈ 3.0e3 X per ‖v‖_W |
| 204 Y type | CLOSED (decision) | L²-type (trr_core.grams); tail gain **66**, not 135 |

## Referee 208/209/210 — on 208 (hostile pass, 2026-09-30)
Reruns: l4dy.py (reproduces n = 15, λ = 1.4236, 31.102 / 26.186, **198.05 X²**); mpmath c-row integral (∫r^{-3/2}W⁻¹drdθ = **3.06290**, ⇒ 6.2004);
trr_core.grams and trr_ynorm.py read.
| item | check | verdict |
|---|---|---|
| §1 annular Ladyzhenskaya | Re-derived every line: ∫∫g⁴rdrdθ ≤ λρ(∫dθ sup_r g²)(∫dr sup_θ g²); 1-D interval/circle sup bounds correct; ρ-powers give ρ^{1/2}·(A a² + 2B ac)(C a² + λB ac), A = λ^{3/2}/(λ−1), B = λ^{3/4}, C = λ^{3/2}/2π; AM–GM with s = √(λ/2) and CS over annuli (Σ‖g‖²_{4,k} ≥ ‖g‖₄², Σa_kc_k ≤ a(X + a/4)) valid; bounding ρ_k^{1/2} by ρ_top^{1/2} crude but valid. 198.1 vs 866.9 CONFIRMED. H¹ ⊄ L^∞ obstruction to sup-W output is correct at the norm level | **CLOSED** (explicit float arithmetic of closed-form constants; arb-trivial) |
| §2 p_b / C_Y | split algebra consistent with the g_m kernel of §3; value IND | **REDUCED** (agree) |
| §3 m = 1, general G | ψ₁ = c₁/r + (1/2r)∫_r^∞ s(ρ² − r²)dρ verified from the Green's function (both branches). The 191 IBP (uses only ρ > r) not re-derived here: PLAUSIBLE. **Wording fix:** the \|m\| ≥ 2 constant 4.48 needs G = 0 on r = 1, so "for every G" must read "for every G with G\|_{r=1} = 0 and the 190 decay"; all actual rows satisfy it (v = 0 at wall; ω_b compact in [1.15, 20]) | **CLOSED** (with hypothesis stated) |
| §4 w_c | 6.20 reproduced; min of max(N_in, κ_b/w)(a + bw) at w* = κ_b/N_in correct; S = 2.2485 and κ_b, N_in IND | **REDUCED / IND** (agree) |
| §5 Y type, tail gain | grams(): GY = L² Gram of test velocities with weight r^{2a_y}; **trr_ynorm.py calls grams(core, 0.0) ⇒ plain L²**. 66 = R/(ν(M+1)) correct (also obtained by testing with −Δu); 135 is not the L²-momentum constant. **Caveat (i) is wrong:** Gram weight r^{2a} is the data norm ‖r^{−a}f‖, so pairing needs ‖r^{+a}u‖ ⇒ factor R^{1+a}/(νM′), not R^{1−a}; the "6.8" must be struck. Irrelevant at a_y = 0 (as implemented): k = 0 X-weight r^{−1/2} only helps, so 66 stands for all k | **CLOSED (decision)**, caveat (i) corrected |
Final: 208 = H8 CLOSED; m = 1 CLOSED; Y-type CLOSED; p_b and w_c REDUCED/IND.
