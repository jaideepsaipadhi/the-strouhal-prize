# 834 — Testing 833's channel evaluator: Stokes is a tautology here; the flux residual has O(1) error

1. **The Stokes identity can't evaluate E under M0BLK.** The disc's m = 0 block is overwritten by ψ₀ = −∫₁^r u dr from the 1-D swirl solve, with u(1) = 0 and u(R) = u_K. So 2π∫₁^R ω₀ r dr = 2πR·u(R) = 2πR·u_K identically, and E ≡ 0 by construction. This is 814's "un-anchored" failure seen from the evaluator side: the true edge swirl is fixed by the *circulation flux* through R, not by the interior m = 0 field.
2. **Replacement evaluator: the flux equation's residual.** Along the model trajectory, take
   ρ(t) = du(R)/dt − [ν (Lu)(R) − F(R)],
   CN-averaged per step, with Lu = u'' + u'/r − u/r² by the one-sided 4-point stencil on the 1-D grid and F the Reynolds-stress forcing (floqc RESG=1, resg.py). Tested along the phase mode, where the model datum has 1.7–1.8 % error against the exact u_θ(R):
   - rms: du/dt 7.4e-4, viscous 1.9e-3, forcing 1.6e-3, **residual 7.6e-4, i.e. 103 % of du/dt**;
   - the structure is right: corr(du/dt, visc − forc) = 0.999;
   - the coefficients are not: a least-squares fit gives du/dt ≈ 1.32·visc − 1.69·forc, with residual 3.9 %.
   So the evaluator's own error is about 100 %, about 50× larger than the 2 % defect it is meant to measure. Both terms are a few times |du/dt| and cancel, and each carries an error of tens of percent at the edge:
   - the one-sided second derivative at R;
   - the forcing at the disc edge.
3. **Consequence.** 833's factorisation δ = G·E + δ_rest stands. But measuring E needs the circulation flux at R to about 1e-3 relative. That is a resolved ∂_r ω₀(R) and Reynolds stress at R, i.e. a field that is accurate *at* the interface. The interface is exactly where disc and strip disagree (813b). This is the 2 % wall again, now as an evaluator-accuracy requirement on a single scalar flux.

Where this leaves Z₁. Every route tried so far meets the same wall: a quantity at the interface r = R that is a cancellation of O(1e-3) terms, needed to about 1e-3 relative. The routes are:
- the model closure (806–814);
- the space-time evaluator, along v₁ (829);
- δ's sup (832);
- the channel functional E (here).

The only data that doesn't live at the interface is the space-time Galerkin orbit (gal, r ≤ 48 with DtN). Its residual at R is a spectral-accuracy quantity (Y₀ = 4.1e-5 class). The way through therefore seems to be to make the *interface value* come from the gal-type full-domain field, not to evaluate the model better. Either:
- the edge datum is supplied by a full-domain linearised solve per period, i.e. the model's exterior is replaced by the DtN boundary; or
- NK is posed for the gal system itself, which needs Jᵀ and a contracting inverse (831).
