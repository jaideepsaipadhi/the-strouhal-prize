# 670 — Rigorous b via Krylov + Schur is blocked: the k=15 block leaks 0.95 into the complement

blkres.py on /tmp/blk_VW.npy (k = 15 block-Krylov vectors, G-orthonormal to 5e-15, Arnoldi relation exact to 3e-14):
- σ_min(I − H₁₁) = 0.1069 (1/σ = 9.36): the projected b, a LOWER bound on the true b.
- ‖H₂₁‖ = ‖P⊥ΨV‖ = **0.95**: the Krylov space is far from invariant.

Schur upper bound: S = (I − H₁₁) − H₁₂(I − Ψ_c)⁻¹H₂₁ needs ‖H₁₂‖·‖(I − Ψ_c)⁻¹‖·‖H₂₁‖ ≪ σ_min(I − H₁₁) = 0.107.
With ‖(I − Ψ_c)⁻¹‖ ≈ 2.6 (665, extrapolated) and ‖H₂₁‖ = 0.95, that needs ‖H₁₂‖ ≲ 0.02. H₁₂ = V*ΨP⊥ is not even
computable from forward applications. **This route cannot give a rigorous upper bound at any affordable k.**
The slow pair is resolved (Ritz values converge), but the operator is strongly non-normal and its range keeps
leaving any small subspace.

## Alternatives for a rigorous b (ranked)
1. **Harmonic-balance certificate of the linear operator.** Write the linearization about the periodic orbit in
   space × time-Fourier form (harmonics |k| ≤ K, the same disc + strip discretization). That is a sparse block
   operator: harmonics coupled by the base flow's own harmonics, which decay geometrically (street coupling ≤ 1% in
   the far field, larger near the body). Then certify σ_min by the same LDL-inertia machinery as 625–638, which
   works at dimension ~1e5–1e6. Handle the time tail |k| > K by its resolvent 1/|kΩ| (dominated, Lemma R-type).
   530 rejected space-time for the NONLINEAR NK (time tail in Z₂). For the LINEAR b alone the time tail is a
   resolvent bound, which is fine. Then b(period map) follows from the harmonic resolvent by the standard
   Floquet/Fourier equivalence.
2. Dense Ψ_c in a reduced basis (radial × m ≤ 4r truncation, ~22k complex): 22k applications — infeasible.
3. Adjoint Krylov to get H₁₂ plus a much larger k: still non-normal leakage; unlikely to close.
Recommend 1. It also unifies the disc with the far-field certificates (same norm, same machinery), and the
interface (657) is then internal to one operator.
