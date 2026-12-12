# 841 — Step 1 of 840, scoped: the true DF is J_gal plus a trace-row coupling Γ, and Γ is the build

What exists (419, 433–444, 499+):
- F_true on the near field is gal (r ≤ R, space-time harmonics) with the outer rows A(T) = g_A, B(T) = g_B (GAL_BC_G hook).
- g = g(x) is the exterior response: W wake region (w_s3, per-harmonic marching with mean Newton solve and k = 1..K_W street systems), Biot–Savart for the rest, then the uniform-Oseen closure rows at r = R applied to the exterior traces.
- The production orbit (R = 48, M = 176) uses g from the converged coupled loop: /tmp/g48_M176.npz, gA and gB of shape (21, 353).

Linearising, with g appearing only in the trace rows:
  DF_true = J_gal − E_rows·Γ,  Γ := ∂g/∂x.
- **J_gal**: done both ways (837: Jv 2.5 s, Jᵀw 5 s).
- **E_rows**: injection into the (k, m≠0, ti₀) ∪ (k, ·, ti₁) rows. Explicit.
- **Γ**: the linearised exterior response, x → (inflow samples at x₀, BS sources) → W → traces → closure rows. **Not built.**

Γ in each direction:
- **Forward Γv:** central finite difference of the coupling map, g(x ± εv). That is 2 couple runs. On the R = 100 M = 48 setup a couple run took about 4 min; at R = 48 M = 176 it is larger. g is quadratic at most through W's nonlinearity, so the central FD error is O(ε²) and can be bounded.
- **Transpose Γᵀw:** not available by FD. Γ = Γ_W ∘ S:
  - S: x → W's input data (inflow samples, BS source quadrature) is explicit sampling/quadrature, transposable like 837.
  - Γ_W: W-input → g has moderate input dimension (inflow nodes × harmonics ≤ K_W, plus BS moments: a few thousand) and output dimension about 2·9·353·2 (k ≤ 4 effective, real/imag, rows A and B) ≈ 1.3e4.
  - Materialise Γ_W column by column (one FD pair per input dof), or build a linearised W (w_s3 already has a Newton Jacobian for the mean and linear street systems, so a tangent W is code, not a new solver).

Cost of materialising Γ_W by FD: a few thousand × about 8 min ≈ weeks on this 2-CPU box, hours on the 256-core machine. The columns are independent, so it parallelises trivially. **This is the first place where the big machine is on the critical path.**

What this buys: DF_true and its transpose. Then Z₁ = ‖I − 𝒜·DF_true‖ is measured against the *true* coupled derivative. 𝒜 is any approximate inverse: the Floquet A, or the space-time PC plus low-rank correction. The Kelvin question (806–835) becomes a measured number rather than an accuracy requirement.

Next on this box:
1. Decompose couple.py's input data and count it exactly. That count is Γ_W's column count.
2. Time one couple run at the production setup.
3. Check whether w_s3's Newton Jacobian can serve as a tangent-W. If it can, Γᵀ follows by transposing the sparse W system, with no FD and no big machine.

## Addendum: a tangent W is feasible without FD
w_s3.solve_mean is a Newton solve with an explicit sparse Jacobian J = [[J11, J12], [J21, J22]] (BC and interface rows replaced in-matrix). At convergence that J *is* the mean block of the tangent W. The street systems (street_system(k, u₀, v₀, …)) are linear sparse solves given the mean. Their coupling back to the mean goes through the Reynolds-stress source Src (triads and reynolds, quadratic and explicit). The coupling to gal and Biot–Savart is linear sampling and quadrature.

So the tangent exterior is one block-sparse linear system: mean (J) plus K_W street blocks plus explicit quadratic-coupling Jacobians plus BS. Its transpose is the sparse transpose. **Γ and Γᵀ become sparse solves, with no FD and no big machine for this step.**

Cost: code days, in the same style as 837 (hand adjoint of explicit pieces, dot tests at small W size, then production). That is the next build.
