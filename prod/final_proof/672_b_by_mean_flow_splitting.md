# 672 — A mathematical route to a rigorous b: mean-flow splitting plus a critical-subspace Schur complement

## Why pure analysis cannot do it alone
Near the body (recirculation, r ≲ 10) the energy method fails: Re⟨Lv,v⟩ = ν‖∇v‖² + ⟨(v·∇)U_b, v⟩, and the
strain term beats ν‖∇v‖² (the energy-stability Re of the cylinder wake is far below 46). That region is where the
instability lives, so some computation is unavoidable there. What maths can do is shrink it from the 40 GB
harmonic-balance object (671) to pieces this machine can certify.

## Splitting
Harmonic-balance linearization: J = D + E, with
- D = blockdiag_k (ikΩ − L_mean): each block is the linearization about the TIME-MEAN flow at frequency kΩ, a
  single-frequency 2D operator, the same kind as the far-field blocks (625–638);
- E = harmonic coupling through the street amplitudes a_q (q ≠ 0).

Facts we can use:
1. Mean-flow marginality (Barkley 2006, and exact here): ∂_t ū is a null vector of J (the phase mode, removed by
   bordering), and L_mean has a near-marginal eigenvalue at ω ≈ Ω. So D_{±1} is nearly singular on a 1-dim
   direction φ±, and Neumann on E fails only there.
2. Every other harmonic block is uniformly invertible: transport + damping, with the inner region small.
Hence eliminate the critical directions exactly:
- P = projection onto span{φ₊, φ₋} (rank 2 in the k = ±1 blocks), Q = I − P;
- on Q: J_QQ = D_QQ(I + D_QQ⁻¹E_QQ), Neumann if θ := ‖D_QQ⁻¹E_QQ‖ < 1;
- on P: a 2×2 Schur complement S = J_PP − J_PQ J_QQ⁻¹ J_QP, computed in closed form up to the Neumann remainder.
  This is the rigorous version of the Stuart–Landau amplitude equation: its eigenvalue is 1 − μ_a, |1 − μ_a| ≈ 0.20.
- b ≤ block-inverse formula in ‖S⁻¹‖, ‖J_QQ⁻¹‖ ≤ ‖D_QQ⁻¹‖/(1 − θ), ‖J_PQ‖, ‖J_QP‖.

## What must be certified (all single-frequency, sparse)
(a) ‖D_k⁻¹‖ on Q for |k| ≤ K₀ (≈ 3–4), by LDL inertia on the time-mean operator. Size per block about
    (2·4r-truncated m) × n ≈ 1–3e4 complex with banded m-coupling: fits this machine (cf. the far-field blocks at
    ~5e4).
(b) |k| > K₀: ‖D_k⁻¹‖ ≤ C/|kΩ|-type bound (high frequency dominates transport), so no certificate is needed.
(c) θ = ‖D_QQ⁻¹E_QQ‖: E is bounded by the street amplitude, |a_q| and its gradients, times the k-shift.
    Measurable as a product of certified norms.
(d) S: rank-2 algebra plus remainders.

## The risk, stated plainly
θ < 1 is not guaranteed. Near the body the street amplitude is O(0.1–0.3) in velocity, and ‖D_k⁻¹‖ on Q might be
O(10). If θ ≳ 1, enlarge P to the few next-least-stable mean-flow modes (still low rank, still exact algebra) until
the complement Neumann closes. That is the same deflation idea as the Krylov route, but on D, which is a
single-frequency operator whose inverse CAN be certified. It is not on Ψ, whose non-normal leakage blocked 670.

## First concrete step
Build D_1 = iΩ − L_mean from gal_jac.time_mean_block(1) with banded m (bm ≈ 32), certify ‖D_1⁻¹‖ on the
complement of its near-marginal eigenvector, and measure ‖E‖ from the orbit's street amplitudes. Those two
numbers decide θ.
