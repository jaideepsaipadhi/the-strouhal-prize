# 463 — Rigorous near-field count: Young split instead of homotopy

Goal: a rigorous version of the statement used in 456/461. We need a subspace P of dimension N̄ with
a(ψ) − δ b(ψ) ≥ 0 on the complement Q, where
a(ψ) = ν‖Δψ‖² − ⟨s∇ψ,∇ψ⟩ and b(ψ) = ‖∇ψ‖² on H²₀(1<r<b).
Ritz values only give *upper* bounds on eigenvalues, so the Galerkin count of 92 is a lower bound on the true count. It is not yet a certificate.

## What does not work (killed)

- **Lehmann–Goerisch with a homotopy from a separable base.** The base is s̄(r) = max_θ s, and homo_proxy.py runs the homotopy. Near δ the spectrum is dense: 374 eigenvalues below δ at the base, a spacing of about 1e-3. Every homotopy step moves eigenvalues by more than that spacing, so the chain dies after the first step (usable N = 7). Making the steps small enough would take about 400 steps.
- **Comparison with s̄(r), with no splitting.** This gives a rigorous count of 347. It is rigorous but far too large.
- **Vector relaxation u = ∇ψ ∈ (H¹₀)².** This turns the problem into −νΔ − s, which allows bracketing. It gives 212 against the true 92. It is too lossy and still needs its own base.
- **Constant s_max.** This gives 2172. Useless.

## What works: Young's inequality on the strain term

Pick a splitting ψ = ψ_H + ψ_T that is orthogonal in **both** ⟨Δ·,Δ·⟩ and b. Fourier modes in θ are orthogonal in both. Within each m, so is the clamped buckling eigenbasis (ν Δ_m² vs −Δ_m).

Pointwise, s ≥ 0 and |∇ψ|² ≤ (1+ε)|∇ψ_H|² + (1+1/ε)|∇ψ_T|². This gives

a(ψ) − δb(ψ) ≥ [ν‖Δψ_H‖² − (1+ε)⟨s∇ψ_H,∇ψ_H⟩ − δ‖∇ψ_H‖²] + [ν‖Δψ_T‖² − (1+1/ε)⟨s̄(r)∇ψ_T,∇ψ_T⟩ − δ‖∇ψ_T‖²].

The tail bracket is **m-diagonal**, because s̄ is radial. So the tail check reduces to a 1-D test per m: positivity of a matrix, or an explicit bound. The head bracket is a finite 2-D matrix problem, and its count of eigenvalues below δ is the certified N̄. Taking P = the head eigenvectors below δ, P is contained in H, and the b-orthogonality constraint passes to ψ_H unchanged.

Head (H) and tail (T) are as follows:

- **Fourier tail |m| > M.** Use the whole radial space. hi_m.py gives M = 49, 57, 70 and 95 for 1+1/ε = 3, 4, 6 and 11. The margins at m = M+1 are about 0.06–0.08 against δ = 0.05.
- **Radial tail.** For |m| ≤ M, use buckling modes k > K_m (tail_k.py, ε = 0.2). K_m is 48 at m = 0, 26 at m = 20, 13 at m = 40 and 1 at m = 70. The head therefore shrinks to about 2.8k dimensions, against 7k for the uniform polynomial head.
- **Head counts.** stokes_gal2d.py on the polynomial head gives 110 at M = 57 with inflation 4/3, and 103 at M = 36 with inflation 1.2 (the latter is not a valid head, since the Fourier tail at M = 36 is not coercive). For the buckling head at ε = 0.2, see head_buck.py.

## What remains to make this a proof

1. **Far radial tail.** The discrete buckling basis lives in V_J1, the clamped polynomials of degree J1. The complement V_J1^{⊥Δ} is not b-orthogonal to V_J1. A second Young split handles the b- and s-cross terms. It then needs an explicit projection constant ‖∇e‖ ≤ C_h‖Δe‖ for e ⊥_Δ V_J1, with C_h² ≲ ν / ((1+1/ε)(1+1/ε')(s_max+δ)) ≈ 5e-4.
   - Aubin–Nitsche route: use the basis defined through its Laplacian, Δ_m V_h = Π_{H_m^⊥}(polynomials / r). Then ‖∇e‖² = −∫ f (re − q) dr and Jackson's bound give C_h ≈ c·(b−1)/J1 with c ≈ 4.
   - This means J1 ≈ 1000 per m. That is cheap, because it is 1-D.
2. **Rigorous 1-D lower bounds** for the Fourier-tail problems with |m| > M on the full radial space. Same tool: head and tail in 1-D, plus C_h.
3. **Interval arithmetic.**
   - The head count via LDLᵀ inertia of A − δB.
   - The tail positivity via interval Cholesky.
   - An interval enclosure of s ≥ the true orbit strain. This needs the orbit sups from item 3 of 462. The present guard is 2% on s̄.

There is no homotopy and no eigenvalue gap condition. Everything is a matrix inertia or positivity check plus one explicit 1-D constant, so it fits the pipeline.

## Result (head_buck.py, ε = 0.2, J1 = 160)

- **Fourier tail:** coercive for |m| > 70.
- **Head:** K_m = 48, 45, 44, 39, 26, 21, 18, 15, 13, 10, 8, 6, 4, 2, 1 (m = 0, 5, …, 70), for a total dimension of 2740.
- **Head count:** **N̄ = 103** eigenvalues below δ. The lowest is −0.310. The next one above δ is 0.0513, so the margin is thin there. If the interval version needs room, lower δ to 0.045.
- **Cost of rigor:** N̄ = 103 against the Galerkin count of 92, i.e. +11 columns.
