# nsq_NOTE — Re-fixed square border (item square-border, prefix nsq)
Code: `nsq_border.py`. It is new. corb.py, omann.py and orbit.py are unchanged; F_U and the D-row are reused from `orbit.resid` as they stand. Nothing long was run and there is no MORNING_RUNS entry.

## 1. System (nspec_ROUTEB §0–1)
- Unknowns: Y = (U, D, Ω), with U = (ψ_k, ω_k)_{k=0..K}. The storage is the orbit.fields layout with the Re slot removed. Re = 50 is a fixed parameter.
- Rows: F_sq(Y) = (F_U(U,Ω; Re), g_D(U) − D, p(U)), where p(U) = Im⟨φ, ω₁⟩ = Im Σ_j conj(φ_j) ω₁(z_j). This is one real row.
- It replaces the old complex row ⟨φ,ω₁⟩ = ε. That row supplied 2 real equations for the 2 unknowns (Ω, Re).

## 2. Proof that DF_sq is square [P]
Work over the real space {v_{−k} = conj v_k}. Let n = Nr·Nt.
- **Unknowns:** ψ₀, ω₀ are real (2n); ψ_k, ω_k are complex for k = 1..K (4nK); D and Ω are real (2). Total N_u = 2n + 4nK + 2.
- **Rows:**
  - F_U at k=0 is real-valued (lemma below): 2n.
  - F_U at k ≥ 1 is complex: 4nK.
  - The D-row is real: g_D is a real linear functional of the real ω₀ (drag_of acts on om[0].real). That gives 1.
  - p is real: 1.
  - Total N_r = 2n + 4nK + 2 = N_u.
- **Lemma (k=0 rows are real).** Suppose v_{−k} = conj v_k and the k=0 block is real. Then (F_U)₀ = ν Lω₀ − Σ_{|j|≤K} u_j·∇ω_{−j} plus the wall and DtN rows at λ_e = 0.
  - L and the wall and DtN operators at λ_e = 0 have real coefficients (the k=0 Oseen symbol is real).
  - In the convolution, the terms j and −j are complex conjugates of each other, so the sum is real.
  - Hence (F_U)₀ ∈ ℝ^{2n}. For k ≥ 1, the rows at −k are the conjugates of the rows at k, so they are not independent equations. ∎
- The map Y ↦ F_sq is real-analytic (polynomial in U, affine in D, bilinear in (Ω, U), linear in U for p). So DF_sq(Y) is a real-linear map ℝ^{N_u} → ℝ^{N_r} with N_u = N_r: **square**. [P]
- The Ω-dependence of the DtN symbol at k ≥ 1 is smooth, since λ_e = ikΩ enters through omann.symbol.
- Squareness says nothing about invertibility. Nonsingularity at x̄ is the phase-sufficiency statement (nspec §3, ASM_NORM Props 3–4) together with Z0 < 1. [OPEN numerically]
- **Why this removes the Re column:** with Re fixed, the S¹ time-shift symmetry T_s: ω_k ↦ e^{iks}ω_k leaves F_U invariant. Its generator (ikω_k) spans the kernel of D_U F_U. The phase row p pins that direction because D_U p·(iω̄₁) = Re⟨φ, ω̄₁⟩ ≠ 0 at x̄. Ω is the unknown dual to that row.
- **Phase normalisation:** p is not invariant under T_s. p(T_s x̄) = Im(e^{is}⟨φ,ω̄₁⟩) vanishes at s = 0 and s = π. So x̄ is locally unique as long as Re⟨φ,ω̄₁⟩ ≠ 0. On the old orbit this value is 1.100456. [R]

## 3. Quick check on orbit_Re50_64x32_R100_K3.npy
`cd /root/cyl/prod && timeout 120 python3 nsq_border.py` takes about 1 s wall time and does no Newton solve. Output [R, run tonight]:
- n = 2048, K = 3: real unknowns = 28674 = real rows. The square count is confirmed on the actual layout.
- Re_old = 50.0000000000, D = 1.519545, Ω = 0.38249426, St = 0.121752.
- The imaginary part of the k=0 rows is exactly 0 (checks the lemma).
- Row residuals, max absolute value:

| row | k=0 | k=1 | k=2 | k=3 |
|---|---|---|---|---|
| ω rows | 7.9e-15 | 1.9e-16 | 7.3e-18 | 1.4e-18 |
| ψ rows | 52.2 | 1.26e-3 | 2.6e-8 | 9.8e-9 |

- For the ψ rows at k=0 and k=1, the interior rows are ≤ 3e-12 and the wall rows ≤ 3e-36. The **whole** mismatch sits in the outer ψ DtN row (r = R).
- D-row = 0. p = 2.1e-17, so the old orbit already satisfies the new phase row.
- **Verdict:** the square border is consistent with the orbit in every row except the outer ψ DtN row. That mismatch is the known Lam-swap issue (NIGHT_LOG l.6, l.228) and has nothing to do with the border. Per l.228 it is removed by a linear ψ re-solve with ω held fixed, which is not done here.
- **The eps over-constraint of l.228 is gone:** the new system has no ε, and Re = 50 is simply fixed.

## 4. Remaining work
- (a) Fix the outer ψ-row mismatch (a linear ψ solve), then run a short Newton on F_sq. The Jacobian needs the Re column dropped and the imaginary row of ladjac's amp kept. This is not proposed as a MORNING run: I am not certain that it closes a gap on its own.
- (b) Numerical nonsingularity of DF_sq(x̄): condition number and Z0.
- (c) C_φ = Σ|φ_j| Ŵ(z_j)^{−3} on the saved φ (nspec §3). This is cheap.
