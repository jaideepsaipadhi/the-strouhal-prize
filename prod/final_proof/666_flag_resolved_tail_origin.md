# 666 — The |μ| > 1 Ritz pairs are known (596/597); correction to 665's reading of the 0.93 tail

## Flag resolved
/tmp/arnpsi3.log (Nov 29, current config) shows −1.064 ± 0.698i and −0.068 ± 1.190i with residuals ~1e-3. 597 already
identified them as genuine eigenvalues of the Schur-complement operator Ψ used for b (not physical Floquet
instabilities of the orbit). They have |1 − μ| ≥ 1.5, so they are harmless for ‖(I − Ψ)⁻¹‖. They converge in the
block-Krylov space, so they sit inside the 19-dim deflated block V of 612, not in the complement.

## Correction to 665 (origin of the complement's 0.93/period)
665 identified the 0.93 tail with the free-Oseen long wave (e^{−ε₁UT} = 0.908). 600/601 say otherwise:
- ‖Ψ^k x‖ stays in place for 4 periods (centroid r ≈ 23), then drifts outward at ~2 radii per period, not ~14;
- no interface reflection (601: a packet at 35 < r < 45 returns 3.4%);
- the energy at 30–48 is the trailing wave train of a slowly decaying NEAR-BODY source.
So the tail is most likely another weakly damped near-body Floquet-type direction (|μ| ≈ 0.93), and the 0.908
coincidence is not evidence. The transit-exit lemma of 665 does not apply to it as stated.

## Consequence for the rigorous-b route
Treat the tail spectrally, not by transit:
- enlarge V to include every direction with |μ| ≥ q₀ (say q₀ = 0.8). The 0.93 direction is one more pair, found by
  a few more block-Krylov steps or by DMD on the complement iterates (612's 4 iterates already show it);
- the complement then has spectral radius < q₀. A rigorous ‖Ψ_c^k‖ bound needs non-normal transient control
  (pseudospectral or energy envelope), now with a real gap: Σ‖Ψ_c^k‖ ≲ C_tr/(1 − q₀) ≈ 1.2/0.2 = 6, or better.
- b = Schur combination of σ_min on V (rigorous from Krylov residuals) and this complement bound.
Items 2–4 of 665 (error bars on powers, σ_min on V, stepper validation) are unchanged.
