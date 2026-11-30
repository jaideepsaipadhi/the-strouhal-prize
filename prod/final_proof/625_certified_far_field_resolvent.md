# 625 — First certified far-field constant: ‖𝓛₁⁻¹‖_{W,L²} ≤ 129.1 on the discretized k=1 wake operator over x ∈ [100, 500]. Power iteration gives 122.4, so the certificate is tight.

## Method (cert.py)
1. **Avoid the dense Schur complement.** Certify the block operator B = [[A₀, C_y], [I, Δ]] on (ω, ψ) instead.
2. **Scaling.** B_w = D_out B D_in⁻¹, with D_out = diag(W, g_o W) and D_in = diag(W, g_i W). For forcing in the ω-row only, the ω-output norm is ≤ ‖B_w⁻¹‖.
   - Scan: g_i = 0.01, g_o ≥ 10 gives ‖B_w⁻¹‖ ≈ 122.6.
   - The direct ω→ω norm on the same domain is 122.4 (lnorm.py), so the block route loses only 0.2%.
   - Using a single shared scale instead gives 661, about 5× looser.
3. **Certificate.** σ_min(B_w) ≥ s ⟺ H = B_w*B_w − s²I ≻ 0. Take the real embedding of H and run a sparse LDLᵀ via splu with symmetric MMD ordering and diag_pivot_thresh = 0, checking that no off-diagonal pivots occur (perm_r = perm_c). If all pivots are > 0, H is PD.
4. **Rounding (scaled Rump/Demmel).** Factorize H − c_n·|diag H| with c_n = 1.01·(n_L + 2)ε, where n_L = 2776 is the largest factor column count, so c_n = 3.1e-13. Success certifies PD despite floating-point error.
   - The unscaled shift, (n_L + 2)ε·max diag = 4.1e-5, exceeds the margin σ² − s² = 6.5e-6, so it **fails**.
   - The diagonally scaled version **passes**: min pivot 0.353, 0 negative pivots, no pivot mismatch.

**Result:** σ_min(B_w) ≥ 0.00775, so ‖𝓛₁⁻¹‖_{W,L²}([100, 500], dx = 1, dy = 0.5) ≤ **129.1**.

## What this certifies, and what it doesn't yet
**Certified:** the discrete k=1 far-wake resolvent norm, at the strip discretization, with floating-point error controlled.

**Still needed for the continuum statement:**
1. **Assembly error.** The entries of B_w come from floating-point arithmetic. Use interval assembly, or a relative-perturbation bound; the entries are O(1)-conditioned.
2. **Discretization error.** Bound the gap between the 2nd-order FD operator and the continuum operator, for example by a consistency estimate on smooth inputs plus the certified discrete stability. The numerical sensitivity to dx is about 10% (624).
3. **Domain.**
   - x ∈ [500, 2000]: certify on a coarser grid, which is cheap because b > 9 there.
   - beyond 2000: 622's Neumann tail.
   - lateral |y| ≤ 40: a Gaussian-small truncation error, to be bounded explicitly.
   - The sponge is replaced by the tail.
4. **Other harmonics.** Same procedure for k = 2..K. These are easier (624: ‖T‖ = 0.23 at k = 2). k = 0 is A2.

The memory and time scale is fine: 2.6e5 real unknowns, 22 s per factorization, two factorizations in about 4 GB.
