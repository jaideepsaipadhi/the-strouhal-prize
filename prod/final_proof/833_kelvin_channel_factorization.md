# 833 — Z₁ through a one-dimensional channel: δ factors through the Kelvin datum, and every factor has an adjoint

## Setting (from 776, 812–814)
The model's one-period map M differs from the true one only through the m = 0 edge swirl u_θ(R,t) = Γ(R,t)/(2πR), the Kelvin datum:
- the 1-D swirl model is exact to 2e-4 given exact edge data (776);
- disc, strip and coupling are each right;
- the datum comes from the strip inventory and is ≈ 2 % off (correlation 0.9998).

## Factorisation
Let w_h(t) = Φ_model(t,0)h be the model linearised trajectory. Define
- E: h ↦ e_h(t) = u_K[w_h](t) − u_true[w_h](t), the scalar time series of the datum error over one period;
- G: e(·) ↦ the change in the end-of-period state caused by perturbing the edge datum by e(t). This is the model's boundary-to-state response, linear.

Then δ = M_true − M_model = G·E + δ_rest, where δ_rest collects:
- the 2e-4 swirl-model error;
- second-order terms;
- everything not routed through the edge datum.
So
  Aδ = (AG)·E + Aδ_rest,  (Aδ)^k = AG·(EAG)^{k−1}·E + (terms with δ_rest).
**EAG is an operator on the time channel**, scalar functions on [0,T]. Its dimension is the number of steps per period, and it is numerically low-rank: e is smooth, correlation 0.9998, so a few Fourier modes. ρ(Aδ) = ρ(EAG), consistent with the measured 0.054.

## The true datum needs no new evaluator: Stokes identity
No-slip on the body gives Γ(1,t) = 0 for every true solution, linearised ones included. So
  u_true[w](t) = (1/R)∫₁^R ω₀[w](r,t) r dr exactly.
ω₀ is the disc's *spectral* m = 0 vorticity, so this integral is exact on the basis (piecewise polynomials ⇒ closed-form moments), with no 3.5e-3 collocation-weight error (814 used the radial collocation weights).
Hence E is an explicit, cheap linear functional of the model trajectory: inventory u_K minus spectral Stokes integral. 814's failure was using the Stokes identity as a *closure*, which leaves the dynamics un-anchored. Here it is only an *evaluator* along model trajectories, which is legitimate.

## Every factor has an adjoint in the existing Floquet code
- **Aᵀ:** the MT Neumann solves used in z2A/gkl.
- **Eᵀ g:** a sourced adjoint run (cpladj with sources via cb['states']) with source ℓ(t)ᵀg(t) on the model adjoint trajectory. ℓ(t) is the inventory functional minus the Stokes moment, both explicit.
- **Gᵀ:** the adjoint state's trace on the edge datum over the period. Same adjoint run.
So the norms are computable by Golub–Kahan with no transpose of the *true* operator: ‖AG‖, ‖E‖, ‖(EAG)^j‖, and hence ‖(Aδ)^k‖ up to δ_rest. The channel dimension is small, so these converge in a handful of steps rather than 15.

## What this replaces
829's requirement (8e-4 evaluator accuracy along v₁) and 832's blocker (sup of ‖δ‖ needs δᵀ) both disappear. Z₁ becomes
  Z₁ ≤ ‖AG‖·‖(EAG)^{k−1}‖·‖E‖ + ‖𝒜_k δ_rest‖,
with every factor certifiable by GKL / KW in the model's own adjoint machinery.

## Open within this route
1. **δ_rest.** 776's 2e-4 is relative error in u on r < 46 given exact edge data. Through A (σ₁ = 666, alignment-weighted as in 807) this could still be O(0.1). It needs its own estimate, again by the Stokes or space-time residual of the model trajectory restricted to the m ≠ 0 / interior parts.
2. **Implementation:** the ℓ(t) functional (inventory and spectral Stokes moment) inside floqc, plus the sourced-adjoint hook for Eᵀ and Gᵀ. Cost per GKL step on the channel: one forward plus one adjoint period plus one A solve, about the same as one GKL step before.
