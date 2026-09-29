# 124 — k = 0 exterior about the steady wake: a norm that keeps sign cancellation

2026-09-28, round v22/v23. Answers REFEREE "113–122", decisive item (3): k = 0 exterior needs a divergence-form / ψ norm, a reference inverse, and (T3) uniqueness. Owned: this doc, `scripts/k0e_run.py`, `k0e_crit.py`, `k0e_queue*.sh`, logs `k0e_main.jsonl`, `k0e_res.jsonl`, `k0e_crit.log`. Machinery reused read-only from 113 (`wknp_ops.py`, MAC grid + Leray + banded LU, signed). 02 untouched. All numbers are **float, IND**.

Base flow: the Oseen far wake (Gaussian deficit + ū₂ from continuity + potential source), as in 110/113/114, now with **F = 1.39** (task value, ASSUMED). `/root/cyl/dnsval/pol_k16` does not exist in the sandbox, so there is no DNS mean flow to use.

## 0. Verdict

- **The norm.** Velocity L² on divergence-free fields is *exactly* the Ḣ⁻¹ norm of the vorticity, i.e. vorticity in divergence form ω = ∇·(u₂, −u₁) with the flux in L² (§1). It keeps the zero-circulation cancellation that 114 §4 proved every positive-weight norm loses.
- **In that norm the signed k = 0 wake operator K = S·B is < 1** (S = reference inverse with pressure, B = wake remainder) at every R₁ ∈ {30, 100, 1000} and every window tested (§3):
  - **ref B (ū₁∂₁)**, L/R₁ ≈ 3: ‖K‖ = **0.69 / 0.42 / ~0.25** at R₁ = 30 / 100 / 1000.
  - **‖K²‖ ≤ 0.14 / 0.04 / 0.008**.
  - Plain Oseen about e₁ (ref A) gives ‖K‖ = 1.11 / 0.65 at R₁ = 30 / 100, with ‖K²‖ = 0.30 / 0.11.
- **It is not window-uniform.** ‖K‖ grows about logarithmically in L/R₁: at R₁ = 100 it is 0.34 → 0.42 → 0.48 → ~0.6 over L/R₁ = 1 → 30. This matches a proved criticality: ‖v̄‖³_{L³} grows by 2.78 per dyadic x-block, independent of R₁ (§2). ‖K²‖^{1/2} stays flat (0.18 → 0.22), so a **two-step parametrix is the viable object**.
- **The signed weighted sup norm (12's W on u, no Leray) fails:** 2.4–18, growing with L.
- **(T3).** It reduces to classical Oseen uniqueness plus a window-free contraction ‖(L_O⁻¹B_w)^m‖ < 1 in this class (§5). That contraction is **not proved**, and energy uniqueness provably fails.
- **Overall: REDUCED, not CLOSED.**

## 1. The norm [PROVED]

Take a window Ω = (R₁, R₁+L) × (−Y, Y), divergence-free u with u = 0 on ∂Ω, and u = ∇^⊥ψ with ψ ∈ H¹₀. Then ω = −Δψ and

  ‖ω‖_{H⁻¹(Ω)} = sup_φ ⟨ω, φ⟩/‖∇φ‖ = ‖∇ψ‖ = ‖u‖_{L²}.

Equivalently, ω = ∇·G with G = (u₂, −u₁) ∈ L². This is the "data in divergence form, F ∈ L²" norm. It carries the per-station cancellation, because the norm is invariant under the signed Biot–Savart map. Weighted variants: D = diag((x/R₁)^α, θ(x/R₁)^β) on (u₁, u₂), with 27 weights scanned.

K is defined as in 113 at k = 0:
- ref B: L_B = ū₁∂₁ − νΔ + ∇p, with B u = ū₂∂₂u + (u·∇)ū
- ref C: ū₂∂₂ moved into the reference
- ref A: L_A = ∂₁ − νΔ + ∇p (Oseen about e₁), with B also containing (ū₁−1)∂₁

Norms are ‖M^{1/2}K^mP_MM^{−1/2}‖₂ (Lanczos). Output is exactly discrete-div-free. All kernels are signed; there are no majorants anywhere.

## 2. Criticality of the steady wake [PROVED; numbers exact quadrature]

For the Gaussian deficit d = A x^{−1/2}e^{−y²/(4νx)}:

  ∫|d|³ dy = A³ x^{−3/2}√(4νx)·√(π/3) = A³√(4πν/3)·x⁻¹.

Hence ‖v̄‖³_{L³(x∈[X,2X])} = A³√(4πν/3)·ln 2 = **2.78**, independent of X and R₁ (`k0e_crit.log`: 2.7801 / 2.7798 / 2.7796 at R₁ = 30 / 100 / 1000), and ‖v̄‖³_{L³(R₁, R₁+L)} ~ 4.0·ln(1+L/R₁).

- **L³ is the critical space.** For the Oseen symbol iξ₁ + ν|ξ|², the natural scaling is parabolic (homogeneous dimension 3), and L²-flux data → L⁶ velocity is the Sobolev pair. So ‖v̄⊗u‖_{L²} ≤ ‖v̄‖_{L³}‖u‖_{L⁶} is *log-divergent* in window length for every R₁. There is **no smallness from R₁ in any scale-critical norm**, and at best a log-slow loss in window length. This is the rigorous version of 114's "self-similar, R₁-independent".
- **Energy pair fails outright [PROVED].** Take the pair ∇u ∈ L² ← G ∈ L². For ref A the inverse is exact, ‖∇u‖ ≤ ‖G‖/ν (the transport term is antisymmetric). But the perturbation bound needs ∫|v̄|²|u|² ≤ c²∫|∇u|². Test with u ≈ 1 on [X, 2X] × [−X, X] and cutoffs over length X. Then ∫|∇u|² = O(1), while ∫|v̄|²|u|² ≳ A²√(νX). So c ≳ X^{1/4} → ∞, and ‖K_A‖_{Ḣ¹} = ∞ on the exterior.
- **What is left.** The L² velocity norm (Ḣ⁻¹ vorticity) sits between these. §3 measures it.

## 3. Results (`k0e_main.jsonl`, `k0e_res.jsonl`; ny = 44, hx noted)

| R₁ | L | ref | hx | ρ | ‖K‖ | ‖K²‖^{½} | ‖K³‖^{⅓} | best ‖DKD⁻¹‖ | signed W-sup (rows) |
|---|---|---|---|---|---|---|---|---|---|
| 30 | 100 | B | 0.33 | 0.12 | 0.62 | 0.31 | 0.24 | 0.33 | 5.7 |
| 30 | 300 | B | 1 | 0.12 | **0.69** | 0.32 | 0.25 | 0.40 | 9.6 |
| 30 | 1000 | B | 2 | 0.12 | 0.92* | 0.37 | 0.26 | — | 14.7 |
| 30 | 300 | C | 1 | 0.09 | 0.68 | 0.32 | 0.22 | 0.40 | 9.3 |
| 30 | 300 | A | 1 | 0.29 | **1.11** | 0.55 | 0.44 | 0.60 | 9.8 |
| 100 | 100 | B | 0.33 | 0.05 | 0.34 | 0.18 | 0.13 | 0.18 | 2.6 |
| 100 | 300 | B | 0.5 / 1 / 2 | 0.07 | 0.410 / 0.417 / 0.448 | 0.195 | 0.145 | 0.28 | 5.1 |
| 100 | 1000 | B | 1 / 3 | 0.07 | 0.476 / 0.543 | 0.21 | 0.15 | 0.28 | 9.6 |
| 100 | 3000 | B | 6 | 0.06 | 0.68* | 0.22 | 0.16 | — | 18.0 |
| 100 | 300 | C | 1 | 0.05 | 0.41 | 0.19 | 0.14 | 0.25 | 5.0 |
| 100 | 300 | A | 1 | 0.19 | **0.65** | 0.33 | 0.26 | 0.49 | 5.6 |
| 1000 | 1000 | B | 2 | 0.02 | **0.21** | 0.078 | 0.055 | 0.21 | 2.4 |
| 1000 | 3000 | B | 6 | 0.02 | 0.27* | 0.087 | 0.061 | — | 12.8 |

\* Coarse hx. The hx ladder at (100, 300) and (100, 1000) shows ‖K‖ is over-estimated by about 7–15 % at hx = 2–3, so the starred values are upper-ish. ‖K²‖^{½} and ρ are hx-stable to about 2 %.

What the table shows:
- **R₁ trend.** ‖K‖ falls with R₁ at fixed L/R₁. This is *not* the scale-critical invariance of §2: the L² velocity pair is not scale-critical, and the ν∂₁² and source terms break self-similarity. At L/R₁ ≈ 3 the values are 0.69 → 0.42 → 0.25.
- **L trend.** ‖K‖ − 0.34 ≈ 0.07·log₃(L/R₁) at R₁ = 100. Extrapolated, it reaches 1 near L/R₁ ~ 10⁴ at R₁ = 100. That is IND, not a bound. **‖K²‖^{½} grows only 0.18 → 0.22 over a ×30 window**. The growth of ‖K‖ is a single-step, non-normal (transient) effect.
- **Weights.** x-power weights help at short windows (‖DKD⁻¹‖ ≈ 0.6·‖K‖), with best α = β = −½ and θ = 3. The weight scan was skipped at the long windows because of time.
- **Signed W-sup (12's weight, Leray not applied, rows sampled on the wake axis).** It is > 1 everywhere, and its maximum sits at 0.9L, i.e. at the Dirichlet outflow. It is a lower bound on that matrix norm. **So 12's sup norm stays unusable at k = 0 even with signed kernels.** The Ḣ⁻¹ norm is the one that works.

## 4. What NK can use

- **Operator norm < 1 [IND, window]:** ‖K‖_{Ḣ⁻¹ω} < 1 for refs B and C at R₁ ≥ 30 on every window tested, and at R₁ = 100 for ref A. With K² in place of K (two-step parametrix, as in 113), ‖K²‖ ≤ 0.14 at R₁ = 30 and ≤ 0.05 at R₁ = 100. That leaves margin for the window growth and for the core-coupling defects δ of 117.
- **Reference inverse.** Refs B and C are inverted numerically (banded LU), not by proof. The only *proved* reference bound in this class is ref A's energy identity, which is in the wrong pair (§2). A rigorous bound would be: certify ‖L_B⁻¹‖_{Ḣ⁻¹→L²} via the discrete saddle inverse (certinv2-type, n ≈ 3·10⁴) plus a Galerkin-defect term.
- **Mismatch with the NK norm.** 12/83 is a W-weighted sup norm. The k = 0 exterior would have to be run in Ḣ⁻¹ω = L²u, with an L²→sup lift on the overlap, which is local and bounded by elliptic regularity. That lift is what 117-T needs anyway, since the loop cancels exactly there.

## 5. Uniqueness for the wake operator (117 (T3)) [literature + reduction]

**Known.**
- *2D Oseen, constant drift, exterior domain.* Generalized solutions with ∇v ∈ L², v → 0 (hence Oseen decay) are unique. The proof uses the Oseen fundamental-solution representation (Galdi, *An Introduction to the Mathematical Theory of the NS Equations*, 2nd ed., Ch. VII; Finn–Smith 1967 used this for small-Re existence). There is no Stokes paradox for Oseen.
- *Anisotropic Oseen spaces.* Farwig (1992) and Deuring–Kračmar give weighted L^∞/L^p estimates with the weight (1+r)(1+s) for Oseen in exterior domains. Guillod–Wittwer give wake-adapted asymptotics for the 2D NS far field.
- *2D NS (not the linearized wake operator).* Amick (1988) shows D-solutions are bounded. Korobkov–Pileckas–Russo prove existence and convergence results for D-solutions. **Uniqueness of D-solutions for Re = O(65) is not known.**
- I know of no uniqueness theorem for the variable-drift operator L_w = ū·∇ + (·)·∇ū − νΔ + ∇p with a critical (x^{−1/2}) wake. This doc does not supply one.

**What is needed (reduction) [PROVED as a reduction].** Let Z be the class containing the transparent extension: v = O(r^{−1/2}) wake-shaped, ∇v ∈ L^q (q > 3/2), with v|_{r=ρ} = 0. Suppose L_w v + ∇q = 0. Then v = −L_O⁻¹B_w v, provided B_w v lies in the Oseen data class, so that Oseen uniqueness identifies v with its representation. So **v = 0 if ‖(L_O⁻¹B_w)^m‖_Z < 1 for some m on the whole exterior**. This is exactly §3's ref-A contraction, but window-free (L = ∞) and on the exterior r > ρ rather than a half-strip.

- Energy uniqueness is not available: §2 shows the energy perturbation constant is infinite.
- The window numbers (‖K_A²‖^{½} = 0.55 / 0.33 at R₁ = 30 / 100) are consistent with this, but they are IND, and the window-free statement is exactly the open log-growth question.
- For (T3) itself it suffices to have uniqueness beyond some R₁, because the ring near ρ is covered by the core solver, but that only helps once the far piece is settled.

## Status

| item | status | evidence |
|---|---|---|
| L²-velocity = Ḣ⁻¹-vorticity (divergence-form) norm, keeps cancellation | CLOSED (exact identity) | §1 |
| wake criticality: ‖v̄‖³_{L³} = 2.78 per dyadic block, R₁-independent; log-divergent windows | PROVED (closed form) + checked | §2, k0e_crit.log |
| energy pair (Ḣ¹ ← L² flux) perturbation constant = ∞ | PROVED (test function) | §2 |
| ‖K‖_{Ḣ⁻¹ω} < 1, refs B/C, R₁ = 30 / 100 / 1000 (L/R₁ ≈ 3: 0.69 / 0.42 / ~0.25) | IND (float, window) | §3, k0e_main.jsonl |
| ref A (Oseen about e₁): 1.11 / 0.65 at R₁ = 30 / 100; ‖K²‖^{½} 0.55 / 0.33 | IND | §3 |
| window uniformity (L → ∞) | **OPEN**: ‖K‖ log-growing, ‖K²‖^{½} ≈ flat | §3 L trend |
| signed W-sup (12's norm) | **FAILS** 2.4–18 (lower bound, sampled rows) | §3 |
| rigorous reference inverse L_B⁻¹ in Ḣ⁻¹ → L² | OPEN (numerical LU only; certinv2-type route stated) | §4 |
| (T3) uniqueness for L_w | **REDUCED** to Oseen uniqueness (classical) + window-free ‖(L_O⁻¹B_w)^m‖ < 1 in class Z; not proved | §5 |
| k = 0 exterior overall | **REDUCED**: works in Ḣ⁻¹ω on windows; missing window-free bound, reference certificate, lift to NK norm | §0 |

## Self-referee

1. **Window, not exterior.** u = 0 on the whole box boundary. At k = 0, Dirichlet outflow truncates a wake that never decays exponentially. The growth in L is the honest signal, and the fixed-L numbers are not exterior norms. The inflow u = 0 again replaces the core overlap (the 113 flag), and the half-strip is not r > R₁.
2. **Resolution.** Only the hx ladder was done: 7–15 % drift at hx 2–3, < 2 % at hx ≤ 1. The ny = 88 check timed out, so there is no y-refinement. The centred advection has cell Péclet number up to ~65, so it is under-resolved in the stream direction. The ‖K‖ values could move by about 10 %.
3. **‖K‖ is a spectral norm from Lanczos** (tol 1e-5; 1e-3 for the powers). It is an estimate, not a certified bound. The weight scan used 27 points.
4. **Base flow ASSUMED** (Oseen wake, F = 1.39; there is no DNS mean flow in the sandbox). K is linear in F, so the R₁ = 30 ref-A failure (1.11) would pass with F ≲ 1.25. The near wake (x < 30) is excluded by construction.
5. **Is §2's log compatible with ‖K²‖ flat?** Yes, if the growth comes from non-normal transport of inflow-region errors to the outflow. That is a conjecture, not shown. If ‖K²‖ also grows logarithmically at larger L, then m-step parametrices only delay the problem, and a genuinely critical norm is needed: an L⁶/L^{3/2}-type anisotropic pair, or a norm with an explicit log weight in x.
6. **The sup rows** are sampled (30 per run) and taken without Leray. They are a lower bound on the non-restricted matrix norm, and the Leray-restricted sup norm could be smaller. Still, the outflow maximum shows this is a truncation effect, not the wake itself.
