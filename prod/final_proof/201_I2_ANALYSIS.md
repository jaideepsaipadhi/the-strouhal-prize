# 201 — I2 analysis items (k = 0, hybrid α = ½ on r ≤ R₀ = 200 + group A beyond): H5/H8 losses, Stein–Weiss cross term, X̂₀f_b

Parameters: ν = 2/65, D = 1.3635, R₀ = 200, α = ½. A := D/√(4πν) = **2.19276** (193 used D = 1.55 → 2.4927; superseded).
Scripts (new, float): scripts/i2_sw.py (Oseenlet integrals), scripts/i2_utilde.py (orbit ũ = ū − e₁ integrals), scripts/i2_border.py
(border design + tail-free potential). Orbit files: db_orbit_R100_h0.0299_N192 / h0.01495_N384 (PS0 = total mean stream function, ū = 0 on r = 1).

## 0. Conventions fixed here
- Data (k = 0): f = ∇·G, G = 0 on r = 1 (lab-frame ū, 190 referee). ‖f‖_{Y0} := ‖r^{1/2}ψ_f̃‖_{L²(r>1)} + w_c|c(f)| with the 190 doublet
  functional c(f), f̃ = f − (c(f)/c_b) f_b (rank-1 border).
- Inner output norm (proposed): X := ‖r^{1/2}∇v‖_{L²(1<r<R₀)}; wake-sup row ‖v‖_W := sup W|v|, W = √(1+r)·√(1+r−x₁) (group A's weight).
- Trace at R₀: T_v := (R₀∫|v(R₀,θ)|²dθ)^{1/2} ≤ **0.5588‖v‖_W** (exact: R₀/(1+R₀)·2π/√(1+2R₀) = 0.3122).
- **Hardy with live trace** (1-D, per θ, v(1) = 0): a² ≤ t + 2ab ⇒ ‖r^{-1/2}v‖_{[1,R₀]} ≤ 2X + T_v. PROVED (elementary).
- **Map constant (improved over 191's multiplicative border factor).** For every G (no c = 0 needed): ψ_f = Ψ[G] + c(f)sinθ/r with Ψ the
  tail-free map of 190/191 (m = 1 formula depends only on data outside r; |m| ≥ 2 unchanged), so ψ_f̃ = Ψ[G] − (c/c_b)Ψ[G_b] and
  ‖r^{1/2}ψ_f̃‖ ≤ C_Y‖r^{1/2}G‖, **C_Y = 4.83 + 0.50463·p_b**, p_b := ‖r^{1/2}Ψ[G_b]‖/|c_b|; also |c(f)| ≤ 0.50463‖r^{1/2}G‖.
  With §3's border p_b = 11.2–12.5 (IND) ⇒ **C_Y ≈ 11.1** (vs 4.83·(1 + 0.50463ρ_b) ≈ 73 by 191's route).
- **Correction to 193:** the Y0 potential is the EXTERIOR Dirichlet ψ_f (ψ_f(1) = 0), so 193's whole-plane 1.6963 is not the right
  constant; C_Y (or 4.83 on border-free data) replaces it.

## 1. H5 / H8 — explicit loss formulas
Named inputs (source):
| input | meaning | source | value now |
|---|---|---|---|
| S_w | sup_{r≤R₀} r^{1/2}\|w\| (orbit k≠0 harmonics; for DF at general w: 196's r^{1/2}-H² row × embedding C_emb) | R=200 orbit / 196 | 0.87 (r ≤ 100, IND); C_emb OPEN |
| S_∇w | sup_{r≤R₀} r^{1/2}\|∇w\| | R=200 orbit | 0.66 (r ≤ 100, IND, 198) |
| N_in | ‖X̂₀‖: Y0 → X on [1,R₀] with group-A edge | H1/H3 certificate | ≈10 (191 extrapolation, unweighted) |
| ‖v‖_W at r = R₀ | group-A exterior sup (gives T_v) | Theorem A | — |
| p_b, c_b | border (§3) | x̄ near field (r ≤ 20) | 11.2–12.5, see §3 |

**H5 (k = 0 v × k ≠ 0 w → k ≠ 0 data), no R₀ loss in the weighted-gradient output norm:**
- divergence form: ‖v⊗w + w⊗v‖_{L²(r≤R₀)} ≤ 2S_w‖r^{-1/2}v‖ ≤ **2S_w(2X + T_v)** (= 1.74(2X + T_v) with S_w = 0.87);
- L² form: ‖(v·∇)w + (w·∇)v‖ ≤ S_∇w(2X + T_v) + S_wX = **(2S_∇w + S_w)X + S_∇w T_v** (= 2.19X + 0.66T_v).
- Unweighted output (191's α = 0 inside) instead costs ‖v‖_{L²(r≤R₀)} ≤ R₀^{1/2}(2X+T_v): factor **√200 = 14.14** — this is the ×14 of 189.
  With X as output the loss is moved into N_in (the Y0→X inverse norm on the R = 200 orbit), not removed.

**H8 (k = 0 × k = 0 bilinear, Z2_00 inside; also the C¹ constant):** Y0 bound = C_Y·‖r^{1/2}v⊗v′‖_{r≤R₀} with two options:
- (L⁴, X only) g = r^{1/4}|v|: ‖r^{1/2}v⊗v′‖ ≤ ‖g‖₄‖g′‖₄, 195: ‖g‖₄² ≤ 2.828‖g‖‖∇g‖ + (7.348/R₀)‖g‖² (CLOSED), ‖g‖ ≤ R₀^{3/4}(2X+T),
  ‖∇g‖ ≤ 1.5X + 0.25T. At T = 0: **‖g‖₄² ≤ 866.9 X²** (451.2 interior + 415.7 trace term); R₀^{3/4} = 53.18. Loss ≈ R₀^{3/2}·0.0217.
- (W-sup row) ‖r^{1/2}v⊗v′‖ ≤ ‖v‖_W‖v′‖_W·√J, J = ∫_{r≤R₀} r W^{-4} dA = ∫2πr²/((1+r)(1+2r)^{3/2})dr = **53.17 ⇒ √J = 7.29** (exact
  integral, quad), or ≤ ‖v‖_W‖v′‖_{L²} ≤ 10.44‖v‖_W‖v′‖_W.
  ⇒ Z2_00(inner) ≤ C_Y·7.29 ≈ **81** per unit ‖·‖_W² (L⁴ route: C_Y·867 ≈ 9.6e3 per X²). Group A's own Z2_00 = 2.447 (r ≥ R₀).
- The W-sup row requires the inner inverse to output sup W|v| (an Oseen sup estimate on [1, R₀]) — **OPEN** (not implied by X in 2-D).
Status H5: **REDUCED** (formula exact; inputs S_w, S_∇w on r ∈ [100,200] and N_in from the R = 200 orbit; C_emb for general w OPEN).
Status H8: **REDUCED** (both bounds explicit and evaluated; choice of row and the inverse's sup estimate OPEN).

## 2. Stein–Weiss cross term in a wake-admissible norm
Cross term: f = ∇·(ũ⊗v + v⊗ũ), ũ = ū − e₁ (E = the Oseenlet is its far-field model). Kernel is ũ, not ∇ũ (divergence form; 193 check ✓).
**Norm:** ‖v‖_W = sup W|v|. Admissible: v ∉ L² allowed; the Oseenlet itself has **sup W|E| = 2.818** (r ≤ 200, IND), so δD·E (drag
perturbation) is in the class; W is group A's weight, so the norm matches at R₀.
**Lemma 201-SW.** ‖r^{1/2}(ũ⊗v + v⊗ũ)‖_{L²(r≤R₀)} ≤ 2√I_W(R₀)·‖v‖_W, I_W(R) := ∫_{r≤R} r|ũ|²W^{-2}dA.
Proof: |ũ⊗v|_F = |ũ||v| ≤ |ũ|‖v‖_W/W; square, integrate. ∎ Hence ‖f‖_{Y0} ≤ (C_Y + w_c·0.50463)·2√I_W·‖v‖_W.
| quantity | value |
|---|---|
| sup_{r≤200} r^{1/2}\|E\| | 2.1775 < A = 2.1928 (grid, IND) |
| sup_{r≤100} r^{1/2}\|ũ\| (orbit) | **2.2485** at r ≈ 4.8 (N192/N384 agree) — exceeds A: near-wake, use the orbit value not A |
| I_W(E) at R = 10/50/100/200 | 6.23 / 21.04 / 32.68 / **49.44** (θ-grid 2e4 vs 6e4 identical) |
| I_W(ũ) at R = 10/50/100 | 12.13 / 21.18 / 31.70 (N384; N192 within 0.5 %) |
| I_W(ũ, 200) estimate | 31.70 + (49.44 − 32.68) = **48.5** (r ∈ [100,200] from E; R = 200 orbit input) |
| analytic majorant (\|ũ\| ≤ S r^{-1/2}) | S²∫2πr/((1+r)√(1+2r)) = 108.99 S² ⇒ 2√I_W ≤ 20.88 S = **46.9** (S = 2.2485) |
**Constant:** 2√I_W ≈ **13.9** (IND, R₀ = 200) per ‖v‖_W; × C_Y ≈ 11.1 ⇒ ≈ **155** in Y0 (majorant route: 46.9 × 11.1 ≈ 520).
Comparison: 193's L² route 2·A·‖v‖_{L²(r≤R₀)} ≤ 2·2.1928·10.44‖v‖_W = 45.8‖v‖_W (and 1.6963 → C_Y); X-route 2A√R₀(2X+T) = 62.0(2X+T).
**Beyond R₀:** I_W(R) grows like √R (ratio 1.51 ≈ √2 from 100 → 200): the wake strip makes the r^{1/2}-weighted Y0 cross term
DIVERGE globally in any sup-type v norm with r^{-1/2} wake decay. So r > R₀ cross terms must stay in group A's norm (confirms the hybrid split).
Status: **REDUCED / IND** — lemma exact; I_W and the sups are float (grid; 2.2485 converged in N); r ∈ [100,200] from the R = 200 orbit;
the X0 → W-sup output estimate of the inner inverse OPEN (as in §1).

## 3. H9: X̂₀f_b — solved without a solve
What is needed: one datum f_b = ∇·G_b (G_b = 0 on r = 1, Fix(S)) with c_b := c(f_b) ≠ 0, the numbers ‖r^{1/2}G_b‖, p_b, and
‖X̂₀f_b‖_X; X̂₀ = inverse of the k = 0 diagonal block L₀ (mean-flow linearisation, exterior, group A beyond R₀).
**Design (output-first).** Choose an explicit compact solenoidal v_b = ∇^⊥ψ_b (ψ_b = Σ a_i B_i(r) sin mθ, supp ⊂ [1.15, 20]) and DEFINE
f_b := L₀v_b = ∇·G_b, G_b = ū⊗v_b + v_b⊗ū − ν∇v_b (compact; pressure is a gradient). Then **X̂₀f_b = v_b exactly** (given injectivity of
L₀ in the class, which H1 supplies), with no inverse solve and no group-A part (supp ⊂ r ≤ 20).
**Lemma 201-B.** c(f_b) = (1/2π)∫[ω_b (ū − e₁)·∇h + ω̄ v_b·∇h] dA, h = y(1 − 1/r²). The Stokes part −νΔω_b and the e₁-advection
contribute 0 (ψ_b compact, h and ∂₁h harmonic). So a nonzero border needs the non-uniform mean flow; with ū ≡ e₁ c_b = 0 for every
compact v_b. (Checked: c from s = curl f_b incl. −νΔω_b = 1.0021 / 1.0006 vs 1 on N192 / N384.)
**Optimisation** (72 basis fns, m = 1…6, 12 knots on [1.15, 20]; min quadratic form s.t. c_b = 1; float on the R = 100 orbit):
| objective | grid | ρ_b = ‖r^{1/2}G_b‖/\|c_b\| | κ_b = ‖r^{1/2}∇v_b‖/\|c_b\| | p_b = ‖r^{1/2}Ψ[G_b]‖/\|c_b\| |
|---|---|---|---|---|
| G only | N192 / N384 | 27.5 / 28.5 | 308 / 328 | 11.17 / 12.33 |
| G + X | N192 / N384 | 37.5 / 38.7 | 200 / 219 | 11.36 / 12.46 |
(knots to R = 60: ρ_b 25–27, κ_b 350–390 — no gain; lower bound ρ_b ≥ 1/0.50463 = 1.98.)
**Costs in the NK bound (G + X design, N384):** Y0 map C_Y = 4.83 + 0.50463·12.46 = **11.12**; rank-1 output part of X̂₀f:
|c(f)|/|c_b|·‖v_b‖_X ≤ 0.50463·219 = **110.6·‖r^{1/2}G‖**. For comparison the main part is N_in·C_Y ≈ 10·11.1 = 111 — the border
roughly doubles the k = 0 inverse bound. It is the price of a compact border (the tail must be generated by ũ near the body).
**Certification path:** ū, ω̄ on r ≤ 20 are the explicit x̄ (Galerkin) functions, so c_b, ρ_b, p_b, κ_b are integrals of explicit
functions → interval quadrature on the Galerkin representation of the FINAL x̄ (R = 200 orbit). p_b needs per-mode Green's-function
quadrature (i2_border.py does it in float). No small arb run was possible here without the final x̄'s gal-basis evaluator in arb.
Status: **REDUCED** — X̂₀f_b = v_b analytically (no solve); exact c_b formula (verified); numbers IND on the R = 100 orbit (N-drift
≈ 4–10 %); OPEN: arb quadrature on the final x̄, injectivity of L₀ (part of H1), a cheaper border (κ_b ~ 200 is large; a far-out or
Oseenlet-shaped v_b with explicit non-compact tail is the obvious lever).

## Summary
| item | status | key numbers |
|---|---|---|
| Hardy with trace, T_v ≤ 0.559‖v‖_W | CLOSED (elementary) | ‖r^{-1/2}v‖ ≤ 2X + T_v |
| Y0 map with border | CLOSED (structure) / IND (p_b) | C_Y = 4.83 + 0.50463 p_b ≈ 11.1; 193's 1.6963 → C_Y |
| H5 | REDUCED | 2S_w(2X+T) / (2S_∇w+S_w)X + S_∇wT; no R₀ loss with X output; ×14.14 with unweighted output |
| H8 | REDUCED | L⁴: 866.9X² (R₀^{3/4} = 53.2); W-sup: √J = 7.29; needs inverse sup row (OPEN) |
| Stein–Weiss | REDUCED / IND | 2√I_W = 13.9 (majorant 46.9) per ‖v‖_W; sup r^{1/2}\|ũ\| = 2.2485 > A = 2.1928 |
| H9 X̂₀f_b | REDUCED | X̂₀f_b = v_b exactly; ρ_b ≈ 28–39, κ_b ≈ 200–330, p_b ≈ 12.5 (IND) |
Orbit-dependent (R = 200 run): S_w, S_∇w, I_W on [100, 200], N_in, border numbers on the final x̄.

## Referee 201 (hostile; reruns 2026-09-30)
Reran `i2_utilde.py` (N192) and `i2_sw.py`, and checked J and the majorant by quad. Results: sup r^{1/2}|ũ| = 2.2482 at r = 4.74 (N192; the doc's 2.2485 is N384), I_W(ũ) 12.08 / 21.10 / 31.55 (N192), sup r^{1/2}|E| 2.1775, sup W|E| 2.8177, I_W(E) 6.23 / 21.04 / 32.68 / 49.44, J = 53.173, majorant integral 108.985.
| item | verdict | notes |
|---|---|---|
| Hardy with trace, T_v | **ACCEPTED** | Integrating by parts, ∫₁^R v²dr = Rv(R)² − 2∫rvv′ holds since v(1) = 0, and a ≤ b + √(b²+t) ≤ 2b + √t. For T_v, ∫dθ/(1+R₀(1−cosθ)) = 2π/√(1+2R₀), so T_v ≤ √0.3122 = 0.5588. Note: "exact 0.3122" is T_v², not T_v. |
| C_Y correction (1.6963 → exterior) | **ACCEPTED_WITH_NOTES** | 190 (ii) already flagged that 1.6963 is the whole-plane constant. 193's cross-term 8.457 is superseded. C_Y = 4.83 + 0.50463·p_b holds by the triangle inequality, **provided** 191's m = 1 constant 1.8 bounds the tail-free map Ψ[G] for arbitrary G, with c ≠ 0 allowed. The doc asserts this ("depends only on data outside r"), but 191 derived it for G̃, so cite the line. p_b carries 10% N-drift (11.17 → 12.33), so **C_Y ≈ 11.1 is IND**, and N-extrapolation may take it to ≈11.8. |
| H5 | **ACCEPTED** | (w·∇)v ≤ S_w‖r^{−1/2}∇v‖ ≤ S_wX uses r ≥ 1. The formulas are correct. REDUCED. |
| H8 | **ACCEPTED** | J = 53.17 and √J = 7.29 are correct. The sup row of the inverse is OPEN. |
| orbit sup 2.2485 > A | **ACCEPTED** | Converged in N (2.2482 / 2.2485). The sup is near-wake (r ≈ 4.7), so the Oseenlet cannot serve as a majorant there. This correctly overrides 192/193's use of A. |
| Stein–Weiss lemma, 2√I_W | **ACCEPTED_WITH_NOTES** | The lemma is correct. 2√48.5 = 13.93. Note (i): the Y0 constant is (C_Y + 0.50463·w_c)·13.9, while the doc's "155" omits the w_c term. Note (ii): I_W(ũ, 200) is a splice using E on [100, 200], so it needs the R = 200 orbit. The majorant 46.9 is valid only on r ≤ 100, where S is certified by the grid. Status: REDUCED/IND. |
| H9, f_b := L₀v_b | **ACCEPTED_WITH_NOTES** | The trick is legitimate. H9 needs only *some* datum in the data class with c_b ≠ 0 and computable norms. Checks: G_b = ū⊗v_b + v_b⊗ū − ν∇v_b vanishes on r = 1, since ū = 0 there and supp v_b ⊂ [1.15, 20]. Its gradient/pressure part is killed by curl, so c and Ψ ignore it. With sin mθ in ψ_b it lies in Fix(S). X̂₀f_b = v_b needs X̂₀ to be the **exact** inverse of the same L₀ (the ū of the **final** x̄) on a class containing compact v_b. It also needs injectivity (H1). If X̂₀ is an approximate/numerical inverse, define it on span{f_b} as v_b. That is consistent, but it must be stated in the NK operator definition. Remaining costs: the rank-1 output part is 110.6‖r^{1/2}G‖ (κ_b 219), which doubles the k = 0 inverse bound. That is honest and must enter the Z1/Z2 budget. c_b ≈ 1.0021 / 1.0006 is verified numerically only. |
Final: Hardy/T_v CLOSED. C_Y structure CLOSED, value IND (≈11.1–11.8). H5 and H8 REDUCED. Stein–Weiss REDUCED/IND (constant (C_Y + 0.505w_c)·13.9). H9 REDUCED (no solve needed; arb quadrature on the final x̄ and injectivity are OPEN).
