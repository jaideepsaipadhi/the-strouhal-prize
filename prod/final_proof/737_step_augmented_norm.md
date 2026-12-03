# 737 — Fixing the norm for Z₂: no hidden boundary constraint; the step-augmented energy G₁ = G + SᵀGS cuts the one-step gain from 14.4 to 2.49

## 1. No extra algebraic constraint (codim.py)
Are step outputs confined to a subspace that inputs could be restricted to? Test: 380 random filled inputs, one step (st = 5), then per-m
SVD of the outputs. For every m tested (0, 1, 2, 5, 20, 60), exactly one singular value is at round-off (~1e-18, the CVEC fill). The next
ones are ≥ 3e-5.
So the stepper's Oseen boundary rows impose **no** extra algebraic relation. The near-null directions of 736 are legitimate inputs, and
"restrict to compatible states" is not available.

## 2. Why the plain energy fails
The per-m Galerkin pair (Ms, As) behaves as follows:
- Ms (the energy Gram) is SPD, with eigenvalues in [1e-4, 1.6e3];
- As carries the Oseen boundary terms: it is non-symmetric (asymmetry up to 2.2) and its symmetric part is **indefinite** for m ≥ 1
  (λ_min = −0.059 at m = 1, −0.66 at m = 5).
An implicit step (Ms + dνAs)⁻¹Ms is contractive in Ms only if sym(As) ≥ 0. Here it is not, so the discrete disc-only energy has a
boundary source, and its near-null directions (thin sheets at r = 48) get amplified once.

## 3. Step-augmented energy
Define G₁ = G + S_kᵀGS_k, i.e. ‖x‖²_{G₁} = E(x) + E(S_k x). Then:
- E ≤ G₁, and G₁ is computable with the forward step and the adjoint we already have.
- The one-step gain in G₁ (gprime.py: eigsh with M = G₁, M⁻¹ by preconditioned CG) is **2.49** (2nd value 2.20), down from 14.4 in E.
- On the worst E-vector v: (E(Sv) + E(S²v))/(E(v) + E(Sv)) = (208 + 316)/209 gives 1.58. The G₁ maximiser is a different, delayed-onset
  direction.
- G_K = Σ_{k≤K} (S^k)ᵀGS^k brings the gain down further as K grows: each added term moves the blind spot one step later, and smooth data
  are unaffected.

## 4. Proposal for the NK norm
Run the NK in G_K with K = 2, normalised by 1/(K+1):
- the residual F is smooth, so Y changes by ≲ √(K+1) at worst and in practice by ≈ 1;
- b, Z₁, Z₂ (Γ, Γ*, Φ*) and M_T are all computed directly in G_K from the same forward/adjoint data, since G_K costs K extra steps per
  matvec;
- converting the final ball radius to E costs a factor ≤ √(K+1).
This removes the ~200× inflation that would otherwise hit Γ in route C. m̃ in G₁/G₂ should be re-measured. Here it is slow: 32 min for one
step through the CG-based M⁻¹. In the dense run it is a by-product.
