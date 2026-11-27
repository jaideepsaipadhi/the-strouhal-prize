# 540 — The three far-field lemmas of 539: (a) proved in vorticity form, (b) killed and replaced by a wake-strip band, (c) explicit. Net band ≈ 1.2e3.

## Key observation: use vorticity in the far field
In 2D, perturbation vorticity satisfies
  ζ_t + U·∇ζ − νΔζ = −u·∇Ω,  u = BS(ζ) (Biot–Savart, plus the wall image).
- **There is no stretching term.** Transport plus diffusion is a contraction in every L^p, and outflow only removes mass.
- The only source is the induced velocity acting on the **base vorticity gradient** ∇Ω.
- The velocity-L² strain amplification of 530/539 (e^{4.5}) is an artefact of the velocity norm. In vorticity norms the far field is passive
  wherever ∇Ω ≈ 0.

## Regions (from 521's mean-vorticity table and the 530 fields)
- **N (near):** r ≤ 10. Strain, recirculation and the wall boundary layer. Velocity form, local symmetric cut (537/538).
- **W (wake strip):** x ≥ 10, |y| ≤ 8. This is W's own strip. |∇Ω| ~ 0.05–0.3 from the vortex street.
- **P (passive):** the rest of r ≤ 48. Upstream and lateral, |Ω| ≤ 1e-5 and |∇Ω| ≤ δ ≈ 1e-5.

## Lemma (a) — passive region. Proved.
For ζ supported in P (or the P-part of any ζ), with data on ∂P from the N/W dynamics,
  ‖ζ(t)‖_{L^p(P)} ≤ ‖ζ(0)‖_{L^p(P)} + ∫₀ᵗ (‖inflow flux from N ∪ W‖ + δ‖u‖_∞)ds.

*Proof.* Multiply by |ζ|^{p−2}ζ. Transport and outflow give ≤ 0, diffusion gives ≤ 0, and the source is bounded by δ‖u‖_∞‖ζ‖^{p−1}_p. □

So **P needs no band and no decay margin ρ₀.** Its block of the certificate inverse A is the explicit transport–diffusion (Oseen) solution
operator, with norm ≤ 1 per period. Upstream content reaches N within about 48/U ≈ 3 periods, so
(I − M)⁻¹ restricted to P is ≤ 3 + (N/W block)·(coupling). This removes the **ρ₀·area term that was 90% of the band (539).**

## Lemma (b) — analytic far-wake amplification. Killed.
- In W the source u·∇Ω is genuine: it is the vortex-street dynamics.
- The best analytic route is coupled L¹/L^∞ Gronwall, with ‖u‖_∞ ≤ c√(‖ζ‖₁‖ζ‖_∞) and street values |∇Ω|_∞ ≈ 0.2, ∫|∇Ω| ≈ 11 over r ≤ 48.
  It gives a growth rate ≈ c√(G₁G_∞/π) ≈ 0.8 per unit time, i.e. **e^{30+}** over a flushing time.
- The measured amplification is about 2 (Krylov).
- **No analytic bound comes close, so W must be in the computed band.**
- The vorticity form still helps in W: the band criterion becomes "source beats viscosity at scale κ", i.e. |∇Ω|·κ⁻¹ (BS gain) vs νκ².
  This gives **κ_W³ ≳ |∇Ω|/ν ≈ 5, so κ_W ≈ 1.7–2** in the far street, against 3.6 in velocity form.

## Lemma (c) — coupling between regions through Biot–Savart. Explicit.
- P → W, N and W → N: the velocity induced at distance ≥ d from a vorticity patch is |u| ≤ ‖ζ‖_{L¹}/(2πd). With the cylinder's image the constant
  is ≤ 2× that.
- Multipole truncation at order p has relative error (ρ/d)^p, so the coupling is rank ≈ 2p to that accuracy.
- The near-body velocity form needs u from the far ζ: d ≥ 5 between r ≤ 10 and the far field beyond r ≥ 15, so the constant is ≤ 0.064.
- The overlap r ∈ [10, 15] uses a partition of unity, and the commutator terms are of the 538 type, with |∇χ| ≤ 1/5.

## Band count after (a)–(c)
| region | criterion | count |
|---|---|---|
| N (r ≤ 10) | local symmetric form, ρ₀ = 0.25 | ≈ 770 (angle-resolved) – 1390 (separable) |
| W (strip, x ≥ 10) | κ_W ≈ 2 plus ρ₀ inside the strip only, area ≈ 600 | ≈ 2·600·4/(4π) ≈ 380 |
| P | none (Lemma a) | 0 |
| **total band** | | **≈ 1.2e3–1.8e3**; buffer ≈ 2–3e3 |

## Remaining cost (deterministic)
- Columns ≈ band size. One run per column gives M_N exactly; P is handled analytically.
- **Symmetry.** The orbit satisfies x(t + T/2) = R x(t), with R the reflection y → −y. So M = K² with K = RΦ_{T/2}. Only half-period maps are
  needed, which halves the cost.
- **Per column:** H = 0.1 with M = K = 3 SDC is about 1500 RHS evaluations per period (against 12300), so about 135 s per period, or 68 s per half
  period. Batched GEMM at about 10× gives **≈ 7 s per column**.
- **Total ≈ 1.5e3 × 7 s ≈ 3 h floating point, ≈ 6 h validated.** That is down from weeks (536) and from the optimistic 2 h of 539, which assumed the
  far wake was analytic.
- **Probabilistic alternative:** a randomized norm certificate (Halko–Martinsson–Tropp, 20 Gaussian probes, failure probability ≤ 1e-20, constant
  ×≈ 8) would need about 20 runs, i.e. minutes. But it is not a deterministic proof.

## Next on paper
1. Write Lemma (a) with the inflow data term handled as the N/W → P boundary flux. It is downstream-only for P's lateral parts, so P's upstream part
   receives no inflow at all.
2. The N/W band criterion in vorticity form near the wall needs the wall-vorticity boundary condition, which is non-local. Keep velocity form in N,
   as done.
3. Re-derive the 538 creation rates for the W band in vorticity form: [χ(H_W), U·∇] with H_W = −Δ + V_W, V_W ~ (|∇Ω|/ν)^{2/3}.
