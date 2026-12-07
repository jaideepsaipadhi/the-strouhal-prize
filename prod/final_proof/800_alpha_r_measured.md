# 800 — α_r measured: the orbit residual is orthogonal to the amplified direction to 5e-5

Same machinery as 790 (resw.npz space–time vorticity residual of orbit R48M176 in the windows r<5, r>40;
per-step sources H·M⁻¹b_n; adjoint disc bars of one E-adjoint period), now seeded with w = Dᵀv₁ (rv1.py, rv1post.py).

- v₁·r = −6.81e-7 (per-step contributions ≤ 1.4e-8, no dominant step)
- ‖r‖_D (unpropagated, 790 convention) = 1.26e-2   (raw 1.39e-3)
- relative alignment |v₁·r|/‖r‖_D = **5.4e-5**   (needed ≲ 1.2e-3)
- **α_r = σ₁|v₁·r|/‖r‖ = 0.032** (σ₁ = 600)

So Y_A ≈ (σ_{k+1} + 0.03)·‖r‖: the 600× factor on the residual is gone entirely.

Budget with 798's split (k=4): (σ₅ + α_r)(σ₅ + α₂) ≈ (3 + 0.03)(3 + 5) ≈ 24 < 29.8 — closes, margin ≈ 1.24.

Not yet certified:
1. σ₂…σ₄ (≈ 8–12 in the old runs) enter α_r and α₂ through their own vᵢ; same two computations per vᵢ.
2. σ₅ on the exact complement (old runs: 2.7–4.6) — top-5 Lanczos on AᵀA.
3. α₂ is a sample max over 22 directions, not a certified sup (Hessian Lanczos for v₁·E).
4. Residual windows only (sensitivity < 1 % elsewhere, 789b); orbit R48M176 rather than the refined orbit.
5. Unpropagated-‖r‖ convention (as 790); the propagated ‖r‖ only enlarges the denominator, so α_r is conservative.
The margin is thin (1.24), so items 1–2 decide it.
