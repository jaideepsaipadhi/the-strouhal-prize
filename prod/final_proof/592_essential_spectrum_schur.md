# 592 — Why the closed-map Arnoldi cannot converge: the exterior contributes essential spectrum reaching μ = 1. The right object is the disc Schur complement with a *periodic* exterior, and it is bounded.

## 1. Essential spectrum of the full period map
In the far wake the perturbation obeys Oseen transport to leading order: ζ_t + U ζ_x = νΔζ (+ sources decaying with Ω̄_W).

On L² (or any translation-invariant norm), the symbol −iUk_x − ν|k|² has real part → 0 as |k| → 0. So the time-T map has essential spectrum {e^{−iUk_xT − ν|k|²T}}, which **accumulates at μ = 1** through the long waves. On the truncated grid (strip to 100, conveyor to 400) this becomes a dense cluster of Ritz values just inside the unit circle, plus large non-normal transients (pure shift).

This is exactly what 590/591 show:
- the "phase-like" Ritz values at 0.94 and 0.89, with cosine 0.98–0.99 on the disc but differing exterior parts;
- the leading value wandering between 0.94 and 1.06 as k grows;
- residuals of 0.1–0.6.

**Consequence.** On a translation-invariant exterior norm, ‖(I−DΦ)⁻¹‖ = ∞. The NK constant b has to be defined on a different space. Exponential weights that decay downstream make the shift contractive, ‖D‖ ≤ e^{−αUT}, but the disc feedback B, the multipole sum (R/x)^m, is then unbounded. So no single weight works for the full map.

## 2. The Schur complement on the disc
Write DΦ = [[A, B], [C, D]] for (disc, exterior). Here C is the vorticity shed through R during one period, D is one period of exterior transport, and B is the influence of exterior vorticity on the disc over a period (row A data q_m and the m=0 edge). Eliminating the exterior gives

  (I − DΦ)⁻¹ on the disc component = S⁻¹,  S = I − A − B(I−D)⁻¹C.

(I−D)⁻¹C x_d = Σ_k D^k C x_d is the exterior state produced by the *same* disc shedding repeated every period: the periodic exterior response. S is the linearization of gal's own closure, a disc with a time-periodic exterior (Oseen DtN per harmonic + δgA, δgB). That is the formulation in which the orbit was solved and in which b should be measured.

## 3. Lemma (convergence of the periodic exterior sum)
Let C x_d shed a packet ζ_k into the wake once per period. Its influence on the disc after k periods, with the packet near x ≈ R + kUT, is

  |B D^k C x_d|_m ≲ (1/2m) |∫ ζ_k (R/x)^m e^{−imθ} dA| ≈ (R/(R+kUT))^m |Γ_k^{(m)}| / (2m),

where Γ^{(m)} is the packet's m-th moment.
- For m ≥ 2 the sum over k converges like Σ k^{−m}.
- For m = 1 the term ~ (1/k)·Γ_net. Γ_net is the net circulation shed per period, and the sum converges iff Γ_net = 0.

**Claim: Γ_net = 0 on the range relevant to S.** In the periodic problem, Γ(R,t) is T-periodic, so ∫₀^T dΓ(R)/dt dt = 0. By Kelvin (Γ_total = 0) the net circulation crossing R per period is zero. The m=1 term then behaves like the packet dipole moment, with (R/x)² decay, and the sum converges like Σ k^{−2}.

For a general disc vector x_d, Γ_net = Γ(R,T) − Γ(R,0) ≠ 0. That non-periodic part is the single neutral direction of S: the circulation mode, the m=0 constant-swirl analogue of the phase mode. It has to be removed by the phase/circulation condition, exactly as the phase mode is removed by the Poincaré condition.

So **S is bounded on the disc space, modulo two neutral directions (phase and net circulation)**. b = ‖S⁻¹‖ on their complement is the certificate constant.

## 4. Computing S
One application of S to a disc vector x_d:
1. run one disc period from x_d with the exterior closure;
2. run the exterior for K periods driven by the same shedding: strip ~40 s/period, conveyor in closed form. The strip region (36<x<100) empties in ~4 periods; the conveyor is a shift with an analytic multipole sum, so its Neumann tail is summed exactly, Σ_k over shifted packets;
3. apply B: one disc period with the accumulated exterior as row-A/m=0 data.

That is ~2 disc runs plus ~K strip periods, ≈ 6–8 min. Krylov (GMRES or Arnoldi) on the **disc only** then sees no essential spectrum near 1, apart from the two neutral directions, which are projected out.

## 5. Status
- The closed map (587–589) is right: phase-mode defect ~1% over a full period.
- Its spectrum on the full state is polluted by exterior essential spectrum. That is not a bug, but it makes full-state Arnoldi the wrong tool.
- Next: implement S (periodic-exterior Schur complement) with the phase and circulation projections, then GMRES/Arnoldi on S for μ_a and b.
