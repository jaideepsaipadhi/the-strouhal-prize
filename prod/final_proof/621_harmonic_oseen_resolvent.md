# 621 — Item 6, step 1: rigorous closed-form bounds for the time-harmonic Oseen resolvent in weighted L^∞ and in decay norms. In any growth-free norm the k = 1 exterior constant is ≈ 190, about 11.5 per period. This is intrinsic, not a model artefact.

## Setup
In the Schur (periodic exterior) form, the exterior for harmonic k is the scalar vorticity Oseen resolvent:
  (ikΩ + U∂ₓ − νΔ)ω = f.
Its fundamental solution is
  E_k(x) = (1/2πν) e^{λx} K₀(μ_k r), with λ = U/2ν = 12.5 and μ_k = √(λ² + ikΩ/ν).
Define ε_k = Re μ_k − λ. Then E_k decays upstream like e^{−2λ|x|} and along the wake like e^{−ε_k x}. With ν = 0.04 and Ω = 0.383:

| k | ε_k | 1/ε_k |
|---|---|---|
| 1 | 0.00587 | 170 |
| 2 | 0.0234 | 43 |
| 3 | 0.0523 | 19 |
| 4 | 0.0923 | 11 |

ε_k ≈ ν(kΩ)²/U³, which is the long-wave damping of Lemma O.

## Lemma R (weighted L^∞, closed form) — PROVED
For η ≥ 0 and every k, including k = 0 when η > 0:

  ‖e^{−ηx}E_k‖_{L¹(ℝ²)} ≤ 1/[(ε_k + η)(U + ν(ε_k − η))].

Hence the resolvent maps e^{ηx}L^∞ → e^{ηx}L^∞ with this norm.

*Proof.* K₀(z) = ∫₀^∞ e^{−z cosh t}dt, so |K₀(μr)| ≤ K₀(Re μ·r). Also ∫_{ℝ²} e^{ax}K₀(br)dA = 2π/(b² − a²) for b > |a|. Take a = λ − η and b = λ + ε_k; then b² − a² = (ε_k + η)(2λ + ε_k − η). ∎

The numerical L¹ norms agree with the bound to 0.1%: η = 0.02 gives 50.04, 38.67, 23.03, 13.78 for k = 0–3. So the bound is essentially sharp.

## But exponential growth-weights are inadmissible (620)
A weight that lets ω grow downstream makes Biot–Savart, and the pressure, unbounded. The vorticity norm has to be a **decay** norm, sup |y|^β|ω|, over sources with |y| ≥ R₀.

## Lemma R_β (decay norm) — computed (oseendec.py, R₀ = 200, rigorous majorant |K₀(μr)| ≤ K₀(Re μ r), numerical quadrature)
C_k(β) = sup_x ∫_{|y|≥R₀} |E_k(x−y)|(|x|/|y|)^β dy:

| k | β = ½ | β = 1 | 1/ε_k |
|---|---|---|---|
| 1 | 188 | 213 | 170 |
| 2 | 45 | 47 | 43 |
| 3 | 20 | 20 | 19 |
| 4 | 11.0 | 11.2 | 10.8 |

Decay norms are preserved with constants about 1.1–1.25/ε_k. k = 0 is the classical steady Oseen problem, handled by A2's marching (x^{−3/2} wake forcing maps to x^{−1/2}).

## Consequence for b in an admissible norm
- In a growth-free norm, the k = 1 exterior contributes a resolvent constant of about 190 time units. Divided by the period, that is ≈ 11.5. This is the unweighted 0.93-per-period continuum measured in 612, now with a closed-form origin.
- 613's b_w ≈ 10.5–15 at η = 0.02 used a growth weight. That weight is fine for the disc and strip block, but it is **not admissible for the full exterior.**
- Realistic infinite-domain b ≈ max(disc block ≈ 9–11, exterior k=1 ≈ 11.5) up to coupling, so **b ≈ 15–25**.

## Budget redone in the admissible (unweighted/decay) norm
Unweighted defect 2.5% (617, η = 0), Y₀ = 4e-5, Z₂ = 47:

| b | Z₁ ≈ 0.02 + b·0.025 | (1 − Z₁)² | 2Y₀bZ₂ | margin |
|---|---|---|---|---|
| 15 | 0.40 | 0.36 | 0.056 | 6.4× |
| 20 | 0.52 | 0.23 | 0.075 | 3.1× |
| 25 | 0.65 | 0.12 | 0.094 | 1.3× |

**It closes up to b ≈ 25.** The growth-weighted norm is not needed. The measured tail of 0.93 is exactly the explicit k = 1 long-wave constant, and that constant is finite in decay norms. The weight only lowered b cosmetically, at the cost of admissibility.

## Remaining item-6 pieces
1. **Lemma R_β with a rigorous quadrature.** The integrand majorant is explicit; replace the sampled sup over targets by an analytic bound (split s < x/2 and s > x/2).
2. **Wake production in the decay norm.** The term (u·∇)Ω_W with |u| ≲ |x|^{−β}·(Biot–Savart of the decay norm) uses Biot–Savart from L^∞_β to L^∞_{β−1+...}. Classical 2D potential estimates, and here they are bounded because ω decays.
3. **Coupling of the exterior to the disc through gA/gB** (419, Theorem A), in the same norms.
4. **Z₂ in the decay norm.** It should be fine: products of decaying fields decay faster, which is the reverse of 555's problem with growth weights.

## Piece 1: an analytic (non-sampled) bound for C_k(β)
Split the sources.
- **|y| ≥ |x|/2:** the ratio (|x|/|y|)^β ≤ 2^β, so this part is ≤ 2^β‖E_k‖_{L¹} ≤ 2^β/(ε_k(U + νε_k)) (Lemma R with η = 0).
- **R₀ ≤ |y| < |x|/2:** here |x−y| ≥ |x|/2, so this part is ≤ (|x|/R₀)^β ∫_{|z|≥|x|/2}|E_k|. For the kernel tail, use e^{−ε r} ≤ e^{−ερ/2}e^{−εr/2} together with Lemma R at rate ε/2:
  ∫_{r≥ρ}|E_k| ≤ (2/(ε_k U))·e^{−ε_kρ/2}·(1 + O(ε/λ)).
  The resulting factor (|x|/R₀)^β e^{−ε_k|x|/4} peaks at |x| = 4β/ε_k.

Together:
  C_k(β) ≤ 2^β/ε_k + (2/ε_k)·(4β/(e·ε_k R₀))^β·(1 + O(ε/λ)).

| k | analytic bound, β = ½ | computed C_k |
|---|---|---|
| 1 | 241 + 269 ≈ **510** | 188 |
| 2 | ≈ 61 + 46 ≈ 107 | 45 |

The bound is rigorous but about 2.5× loose. For the certificate, use interval quadrature of the explicit majorant instead, which recovers about 190.

## A correction to piece 2's scope: isotropic decay is not enough for Biot–Savart
With isotropic |ω| ≲ |y|^{−β}, β ≤ 1, the Biot–Savart integral ∫|ω|/|x−y| diverges at infinity. The true wake vorticity perturbation lives in the parabola |y| ≲ √(νx/U) with |ω| ~ x^{−1} there, and decays fast outside it. Then ∫ x^{−1}·√x·(1/x) dx converges. So the norm must be **anisotropic**: Galdi/Farwig weights (1 + r)^a(1 + r − x)^b, as in 00_THEOREM's wake weight W = √(1+r)·√(1+r−x₁), which the Re=65 apparatus already uses.
- Lemma R_β has to be redone with W-type weights.
- E_k is concentrated exactly in that parabola (its e^{λx}K₀ structure). So W-weighted constants should be no worse than the isotropic ones.
- This is next.
