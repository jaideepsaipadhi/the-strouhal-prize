# ASM_DTNL1 — rigorous L^∞(Ŵ(R,·)³) bound for ∂_ΩΛ_k, k≠0 (item asm-dtn-lambda-prime-kernel)
Pure math. The only computation is asm_dtnl1_consts.py, a closed-form evaluation that takes under a second. No MORNING_RUNS entry.
Setting and notation follow ASM_DTNOM (ν=0.04, σ=1−cosθ, s=x₁−r, p=x₁+r, L₀=∂₁−νΔ, m=1−e^{−μ(r−R)}, νμ=1+δ).
Capped weight (ASM_WRES, h=1): on r=R, Ŵ³(σ) = (1+R)^{3/2}(1+min(Rσ,1))^{3/2}. It is nondecreasing in σ, and max/min = 2^{3/2} = 2.83.

## 1. Kernel form = operator form
T = ∂_ΩΛ_k is linear on L^∞(S¹). Write it as Tg(θ) = ∫K(θ,θ')g(θ')dθ'. Then its weighted norm is
  ‖T‖_{L^∞(Ŵ³)→L^∞(Ŵ³)} = sup_θ ∫ Ŵ³(θ)|K(θ,θ')|Ŵ^{-3}(θ') dθ'.
So a sup bound over all admissible g is the same thing as the weighted L¹-in-θ' kernel bound. Section 2 bounds T through the full PDE (Kato + maximum principle), so the following are all included automatically, and no symbol or frozen-mode argument is used:
- the θ-mode coupling from the a·sinθ Oseen term: L₀ is the exact operator, not a diagonal symbol;
- the non-commutation with Ŵ-conjugation: the weight enters only through the boundary comparison.

## 2. Theorem (PROVED): for all real Ω, all k≠0, and all g,
  sup_θ Ŵ³|∂_ΩΛ_k g| ≤ Ĉ′|k|·sup_θ Ŵ³|g|,  with Ĉ′ = (μ/2)(2R+τ)·2^{3/2},
where β = ln(2^{3/2})/(2R), τ = 1/(β(1−2νβ)), and δ satisfies μ(τ(δ−ν/R)−4ν) ≥ 2.
Values: **Ĉ′ = 1.39e4 (R=100)** and **2.78e4 (R=200)**.

Proof. Representation (ASM_DTNOM §0): ∂_ΩΛ_k g = ∂_r w₁|_R, where (ikΩ+L₀)w₁ = −ikω, w₁|_R = 0, and ω = ω_k[g].
(i) By Kato, L₀|ω| ≤ 0. Let E = e^{βs}. Then L₀E = βE[σ(1−2νβ)+ν/r] ≥ 0. Set S = cE with c = ‖g‖·max_u e^{βRu}/Ŵ³(u); on r=R, s = −Rσ. By MP, |ω| ≤ S.
(ii) Let G = (p+τ)E. Since ∇p·∇s = 0 and L₀p = (2−σ)−ν/r,
  L₀G = E[(2−σ) − ν/r + (p+τ)β(σ(1−2νβ)+ν/r)] ≥ E[(2−σ) + σ + (ν/r)(τβ−1)] ≥ 2E.
Also ∂_rG = E[(2−σ) − (p+τ)βσ] ≤ 2E, and L₀m ≥ μe^{−μ(r−R)}(δ−ν/R). Hence
  L₀(mG) ≥ E[2m + μe^{−μ(r−R)}(τ(δ−ν/R) − 4ν)] ≥ 2E.
So V = (|k|c/2)mG satisfies L₀V ≥ |k|S ≥ |k||ω|, with V = 0 on r=R. By MP and B, |∂_r w₁| ≤ ∂_rV(R) = (|k|c/2)μ(R(2−σ)+τ)e^{−βRσ}.
(Here τ = 1/(β(1−2νβ)) suffices; ASM_DTNOM used 2/(…), which is conservative.)
(iii) Weight factor. Θ(σ) = Ŵ³(σ)e^{−βRσ}·max_u e^{βRu}/Ŵ³(u) ≤ 2^{3/2}:
- if u ≥ σ, then e^{βR(u−σ)} ≤ e^{2βR} = 2^{3/2}, and Ŵ³(σ)/Ŵ³(u) ≤ 1;
- if u < σ, the exponential is ≤ 1, and the Ŵ ratio is ≤ 2^{3/2}.
Take R(2−σ) ≤ 2R. ∎
Optimality within the family, with x = βR: B ∝ (2+1/x)·max(e^{2x}, 2.83). This is decreasing for x ≤ x* = 0.520 and increasing beyond it (the stationary point of e^{2x}(2+1/x) is x = 0.309 < x*), so x* is optimal.

## 3. Consequences
- ℓ₁ ≈ 1 (symbol heuristic) is REPLACED by the rigorous ℓ₁ ≤ 1.39e4·|k| (R=100), in capped Ŵ³ in/out. This supersedes the ASM_DTNOM capped-Ŵ grid value 2.1e4, which was INDICATIVE; the difference comes from the τ factor and the analytic Θ bound.
- The factor ~μR is structural for any Kato/MP method (ASM_DTNOM §3: the downstream dispersion is invisible to it). The true ℓ₁ is probably much smaller, but that is NOT proved. Lowering it needs the exact Bessel/dispersive representation (ASM_DTNOM §5), which remains open.
- Assembly: Lip ≥ 1 + ℓ₁ ~ 1.4e4·|k|. The DtN ω-rows (k≠0) must therefore be down-weighted in Y by ~1/(1.4e4|k|), with the matching cost in ‖A‖ on those columns (same design issue as ASM_DTNOM).

## 4. Status
| item | status |
|---|---|
| kernel/operator equivalence, θ-coupling handled by the PDE | PROVED |
| Ĉ′ = 1.39e4 / 2.78e4 (R=100/200), all Ω, all k≠0, capped Ŵ³ | PROVED (closed form; evaluated to rounding) |
| sharper (dispersive) ℓ₁ | OPEN |
