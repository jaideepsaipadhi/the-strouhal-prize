# ASM_EPSK — the stretching perturbation ε_k of the exterior block (asm_epsk3_, round 1, awaiting referee)

Pure math. The only computations were a few seconds of closed-form evaluation and one scipy 2D quadrature of I_k
(inline, not saved; floating point, NOT interval arithmetic). No MORNING_RUNS entry.
Conventions follow ASM_OSEENDTN and ASM_ETACOUP: ν = 0.04, Ω = 0.3825, F = F_D ≈ 1.4, ū₀ = e₁ + w̄₀, the exterior region is r > R.
Fourier convention: f̂(ξ) = ∫ f e^{−ix·ξ}.

## (i) The norm of the exterior block
- **ASM_OSEENDTN (Lemma 2♯ and §4).** P_ee = L♯_k acts on L²(r>R) with ω = 0 on r = R.
  Its inverse is bounded as ‖(L♯_k)⁻¹‖_{L²→L²} ≤ 1/(c♯_k − ε_k), and e♯, δΛ are L² quantities.
- **D3_EXTERIOR / certified blocks.** These use the data norm Y = sup W⁴|g| (vorticity rows) and the output norms X_k (sup weights W³|ω_k|, W²|∇ω_k|).
- **The two differ.** The assembly mixes L² and sup norms, which is the acknowledged norm mismatch.
- **What this file shows.** In plain L², ε_k is infinite for every k (Theorem 1). It must be measured in a norm that controls the Biot–Savart velocity. §2 does this with N(ω) := ‖v[ω]‖_{L^∞(R²)}, where v[ω] = ∇^⊥Δ⁻¹(ω·1_{r>R}).

## (ii) Definition and the requested bound
Take the referee's k-dependent definition (asm-oseendtn E1):
  ε_k := ‖B (L^{e1}_k)⁻¹‖,   Bω := (v[ω]·∇)ω̄₀,   L^{e1}_k = ikΩ + ∂₁ − νΔ.
The symbol of L^{e1}_k is m_k(ξ) = ν|ξ|² + i(kΩ + ξ₁).

### Theorem 1 (PROVED): the requested bound ε_k ≤ C‖∇ω̄₀‖/(kΩ) is false. Two independent failures.
**(a) Resonance.** The claimed bound needs |m_k| ≳ kΩ. The correct lower bound is inf_ξ |m_k| = c_k.
- c_k is attained near ξ = (−kΩ, 0), where m_k(−kΩ, 0) = νk²Ω² (real).
- Numerically c_k is slightly below νk²Ω²: 1/c₁ = 171.07 against 1/(νΩ²) = 170.9. So "|m| ≥ νk²Ω²" is not literally a global lower bound. The exact inf is c_k (ASM_ETACOUP).
- The resonant bound is therefore a lower bound of size νk²Ω². That is smaller than kΩ by the factor νkΩ = 0.0153 at k = 1.
- Any operator bound that passes through 1/|m_k| picks up 1/c_k ≈ 1/(νk²Ω²), not 1/(kΩ).
- Concretely, take a sequence ω_n = (L^{e1})⁻¹f_n with f̂_n concentrated at ξ₀ = (−kΩ, 0). Then ‖ω_n‖/‖f_n‖ → 1/c_k.
  For these, v[ω_n] ≈ iξ₀^⊥ω̂_n/|ξ₀|² has size ‖ω_n‖/(kΩ). So ‖v[(L^{e1})⁻¹f_n]‖/‖f_n‖ → 1/(kΩ·c_k) ≈ 1/(νk³Ω³).
  At k = 1 this is 3.0e3, not 1/(kΩ) = 2.6.

**(b) Low frequency (the L² norm).**
- For ξ → 0, m_k → ikΩ ≠ 0, so ω̂ = f̂/m_k inherits f̂(0) ≠ 0.
- A generic f ∈ L²(r>R) is not integrable against |x−y|⁻¹ at infinity. Then v[ω] = (2π)⁻¹∫(x−y)^⊥ω(y)/|x−y|² dy diverges; the symbol 1/|ξ| is not L²-bounded at 0.
- Hence ε_k = +∞ on L²(r>R) → L²(r>R) for every k. This matches the ASM_OSEENDTN remark that ε_k is infinite on plain L², and the definition used there cannot be repaired by any k-decay.

What the heuristic "ε_k ≈ 24.7R^{−3/2}/(kΩ)" was implicitly doing: it compared ε with c♯_k. The dimensionless ratio it assumes is 24.7R^{−3/2}/(kΩ·c_k), which is ≈ 4.0 at k = 1, R = 200. The correct object is that ratio. §2 bounds it rigorously in a different norm.

## 2. What CAN be proved: a Neumann ratio in the velocity-sup norm
Write the exterior equation L♯ω = L^{e1}ω + Bω (+ the advection part (w̄₀·∇)ω, which is not treated here; see §5).
Set T := (L^{e1}_k)⁻¹B. Since div v = 0, Bω = div(v[ω] ω̄₀). Put g := v[ω]·ω̄₀1_{r>R} (a vector field).

### Theorem 2 (PROVED, whole-plane model of L^{e1}_k)
For every 1 < p ≤ 2 with ω̄₀1_{r>R} ∈ L^p:
  ‖v[Tω]‖_∞ ≤ θ_k ‖v[ω]‖_∞,   θ_k := (2π)^{−2}(2π)^{2/p′} ‖1/m_k‖_{L^p(R²)} ‖ω̄₀‖_{L^p(r>R)}.
For p = 2:   **θ_k = (2π)⁻¹ I_k^{1/2} ‖ω̄₀‖_{L²(r>R)},   I_k := ∫_{R²} dξ/|m_k(ξ)|².**

Proof.
1. The symbol of v[Tω] is (iξ^⊥/|ξ|²)(1/m_k)(iξ·ĝ). The 2×2 matrix ξ^⊥ξᵀ/|ξ|² has norm ≤ 1, so |(v[Tω])^(ξ)| ≤ |ĝ(ξ)|/|m_k(ξ)|.
   The low-frequency 1/|ξ| of Biot–Savart is cancelled by the divergence form. This removes failure (b).
2. Then ‖v[Tω]‖_∞ ≤ (2π)⁻²∫|ĝ|/|m_k| ≤ (2π)⁻²‖ĝ‖_{p′}‖1/m_k‖_p (Hölder).
3. Hausdorff–Young (Riesz–Thorin constant) gives ‖ĝ‖_{p′} ≤ (2π)^{2/p′}‖g‖_p.
4. Finally ‖g‖_p ≤ ‖v[ω]‖_∞‖ω̄₀‖_{L^p(r>R)}. ∎

Finiteness: 1/m_k ∈ L^p for p > 1. Large |ξ| gives |m| ≥ ν|ξ|², and near the resonance the integral is finite.

### Lemma 3 (PROVED): rigorous upper bound for I_k
With a = kΩ:  I_k ≤ 2π²/(νa) + 8√(π/(νa)).
Proof. Put t = a + ξ₁.
- On |t| ≤ a/2 we have |ξ|² ≥ a²/4 + ξ₂². So ∫dt/(ν²|ξ|⁴ + t²) ≤ π/(ν(a²/4 + ξ₂²)), and integrating in ξ₂ gives 2π²/(νa).
- On |t| > a/2 we have |ξ|⁴ ≥ ξ₂⁴. So the inner integral is ≤ min(4/a, π/(νξ₂²)). Integrating in ξ₂ gives 8√(π/(νa)). ∎

Quadrature (scipy, float; ESTIMATED): I_k ≈ π²/(νkΩ)·0.98. The leading-order resonance value is π²/(νa).

### Mean-flow input ‖ω̄₀‖_{L²(r>R)} (ESTIMATED, Oseen far-wake asymptotics)
- Model: ω̄₀ ≈ −F y (4√π)⁻¹(νx)^{−3/2}e^{−y²/4νx}. This reproduces the 24.7x^{−3/2} of ASM_OSEENDTN, with F = 1.4.
- Result: ‖ω̄₀‖²_{L²(r>R)} ≈ (F²√(2π)/(8π)) ν^{−3/2} R^{−1/2} = 24.4 R^{−1/2}.
- At R = 200 this gives ‖ω̄₀‖ ≈ 1.31.
- Only the wake contributes at leading order. The potential and upstream parts of ω̄₀ are exponentially small.
- NOT rigorous. It needs a certified pointwise envelope for ω̄₀ on r > R (for example from the FF/tail team's far-field constants).

## (iii) The R(k) table (Neumann condition θ_k < 1)
θ_k = s_k·‖ω̄₀‖_{L²(r>R)}, where s_k := I_k^{1/2}/(2π). The threshold is R(k) = (s_k·√24.4)⁴.

| k | s_k (quadrature) | s_k (Lemma 3, rigorous) | θ_k(200) quad / rig | R(k) quad | R(k) rig-s | status |
|---|---|---|---|---|---|---|
| 1 | 4.00 | 5.97 | 5.26 / 7.84 | 1.5e5 | 7.6e5 | ESTIMATED (ω̄₀ norm is asymptotic) |
| 2 | 2.80 | 4.29 | 3.68 / 5.64 | 3.7e4 | 2.0e5 | ESTIMATED |
| 3 | 2.27 | 3.55 | 2.98 / 4.66 | 1.6e4 | 9.4e4 | ESTIMATED |
| 4 | 1.94 | 3.10 | 2.55 / 4.08 | 8.5e3 | 5.5e4 | ESTIMATED |

VERIFIED pieces (formula level): Theorem 2 and Lemma 3 (the s_k "rig" column is a proved bound; the arithmetic is floating point).
No entry of the table is VERIFIED as a threshold, because ‖ω̄₀‖_{L²(r>R)} is asymptotic.
Scaling: θ_k ∝ k^{−1/2}R^{−1/4}. The decay in k is only k^{−1/2}, not k^{−1}, because the resonance ring grows with k.

**Verdict.** At R = 200 the stretching Neumann does not close for any k = 1..4, in either column. This is consistent with the corrected heuristic ratio of about 4 at k = 1. The requested 1/(kΩ) bound does not exist (Theorem 1a). R(k) = O(10⁴–10⁵) is far from the working R ≈ 200, but far better than the 10⁷–10⁸ of ASM_ETACOUP.
Only the δΛ route of ASM_OSEENDTN §4, which uses the reflected part only, could still avoid this. That remains open.

## (iv) Transfer L² / velocity-sup → weighted sup W: MISSING
Two directions are needed, and neither is proved here.
- **(T1) Proved easily.** ‖v[ω]‖_∞ ≤ C_W ‖W³ω‖_∞ with C_W := sup_x (2π)⁻¹∫_{r>R} W(y)⁻³|x−y|⁻¹dy. It is finite iff W⁻³ ∈ L^{2−ε} ∩ L^{2+ε}. This must be checked against the exact W of ASM_WNORM. MISSING: the explicit value of C_W.
- **(T2) Required lemma (MISSING).** If L^{e1}_kω = f − div(v ω̄₀) on r > R with ω = 0 on r = R, then
  ‖W³ω‖_∞ + ‖W²∇ω‖_∞ ≤ K_k(‖W⁴f‖_∞ + ‖v‖_∞·‖W⁴ω̄₀‖_{W^{1,∞}}).
  That is, an exterior Dirichlet Oseen-resolvent bound from the Y norm to the X_k norm with a divergence-form source.
  The certified Oseen DtN blocks give the first term. The divergence-form term needs a kernel bound on ∇K_k in the W weights.
- **(T3) Domain (MISSING).** Theorem 2 uses the whole-plane multiplier m_k. The exterior Dirichlet resolvent differs by a boundary-layer (single-layer) correction supported at r = R. It must be bounded, for example via the DtN Λ^{e1}_k already certified, with ‖v[·]‖_∞ of a layer on r = R ≤ C/R.
- The m = 0 advection term (w̄₀·∇)ω of V₀ is not part of ε_k. It needs its own ratio, which is first order and resonance-amplified in the same way.

## 5. Status
| piece | status |
|---|---|
| (i) block norm: L²(r>R), Dirichlet at r = R (OSEENDTN); X/Y sup weights (D3) | STATED |
| Theorem 1: ε_k = ∞ on L²; the 1/(kΩ) bound fails at the resonance (loss 1/c_k ≈ 1/(νk²Ω²)) | PROVED |
| Theorem 2: velocity-sup Neumann ratio θ_k = (2π)⁻¹I_k^{1/2}‖ω̄₀‖_{L²(r>R)} (whole plane) | PROVED |
| Lemma 3: I_k ≤ 2π²/(νkΩ) + 8√(π/(νkΩ)) | PROVED |
| ‖ω̄₀‖_{L²(r>R)} ≈ 4.94 R^{−1/4} | ESTIMATED (Oseen wake) |
| R(k) table, k = 1..4 (≥ 8.5e3; θ_k(200) = 2.5–7.8 > 1) | ESTIMATED; closure at R = 200 FAILS |
| (iv) transfer (T1 constant, T2 lemma, T3 exterior correction) | MISSING |
No MORNING_RUNS entry: no small computation closes a gap. The closure failure is structural (resonance), not numerical.
