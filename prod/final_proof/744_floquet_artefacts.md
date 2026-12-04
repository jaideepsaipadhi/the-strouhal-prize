# 744 — The slow multipliers near 1 are artefacts: Im(m=0) dofs and the lagged Γ-memory loop. The physical slow band starts at 0.957.

743 worried that multipliers 0.994 and 0.982 would make b ≥ 160. Their eigenvectors say otherwise.

## Disc-only period map (floq.py eigenvectors, m0test.py)
- The m = 0 multipliers (0.9937, 0.9817, 0.9643, 0.9417, 0.9143, 0.8825, 0.8468, 0.8079) have eigenvectors that are **purely imaginary m = 0
  coefficients**: ‖ω‖ ≈ 1e-15, ‖u_θ‖ ≈ 1e-14 in the real-field reconstruction. For a real field the m = 0 coefficient is real. The real
  embedding of the stepper nevertheless carries Im(y_{m=0}) as free dofs. c2r ignores them, so they couple to nothing and decay only by the
  per-m implicit diffusion: a spurious heat-equation spectrum. They also show 0 leakage into m ≠ 0 after 10 steps (1e-12).
- The physical slow modes are **0.9572** (m = 1: 49%, m = 2: 17%), then the pair 0.7902 (m = 1–3), and so on.

## Coupled extended period map (floqc.py; disc + strip + emissions + Γ record + m = 0 edge solver; 337 592 dims; 161 matvecs, 3 h)
|μ| = 1.676 (pair, arg ±0.199), 1.000 (×2), 0.9937, 0.9817, 0.9669 (pair), 0.9643, 0.9574, 0.9417, 0.9143, 0.8838 (pair), 0.8825, …
Composition by carry block (fcomp.py):
- 0.9937, 0.9817, 0.9643, 0.9417, 0.9143: 100% Y with Im(m = 0) = 1.00, **the same spurious subspace**, identical to 4 digits.
- 1.676 pair, 1.000 ×2, 0.9669 pair, 0.9574: 87–99% in the **Γ record GK**. The extended map feeds the previous period's GK to the m = 0
  edge solver as boundary data for the current period. In the fixed-point Ψ that is exact (periodicity). As time evolution it is a
  one-period delay loop, and a delay loop produces spurious oscillatory multipliers (arg 0.2 cycles/period, |μ| = 1.68). It says nothing
  about the physical Floquet spectrum, nor about I − Ψ.
**The extended map is not the right object.** The NK operator is the Schur Ψ (periodic exterior). Its relevant spectrum is the disc-like
part above, once the artefacts are excluded.

## Consequences for 743
1. **Restrict every computation to the real subspace**, Im(y_{m=0}) = 0. That is a constraint the stepper does not impose, so the Arnoldi,
   Lanczos and Neumann pieces must project onto it, at no cost. The dense route needed this too: an unprojected dense (I − M_N)⁻¹ would have
   had b ≥ 160 from pure artefacts.
2. **The physical slow band starts at 0.957** (m = 1), so 1/(1 − μ) ≈ 23. This is consistent with 523/524's amplitude-mode estimate
   (‖A_N‖ ≈ 17 at 0.94).
3. **Deflation rank.** After removing the artefacts, the disc-only physical multipliers above 0.6 number ≈ 10 (0.957, 0.790 ×2, 0.766,
   0.723, 0.682 ×2, 0.677, 0.646 ×2, …). r ≈ 10–20 leaves ρ ≈ 0.6–0.65, so N ≈ 8.
   Cost: ≈ 2·(20 + 30) Arnoldi + Lanczos 25·2·8·2 (Z₁, b) + Z₂ ≈ **≈ 1e3 period maps**, the same as 743's estimate. Now with b ≈ 23·(transient)
   instead of 160.
4. Arnoldi must run on **Ψ** (Schur, periodic exterior: one application is ≈ 16 periods by Picard, or the interface factorization of 697),
   not on the extended map. With 697 the per-application cost is one disc period plus the exterior response.
