# MASS.md — k = 0 mass split and weighted Biot–Savart for the mean-flow block (item k0-mass-split, prefix mass_)
Pure math. The only computation was a <1 s quadrature/maximum (M_W and the sup in §3), recorded below. No MORNING_RUNS entry was proposed.
Conventions follow WBS.md: W = √(1+r)·√(1+r−x₁), t = 1+|x|, D = {1<r<R}, R = 100, W_max = 142.48.

## 1. Main structural finding: on Fix(S) the mass is identically zero [PROVED]
- Let M := ∫_D ω₀. By Stokes on the annulus, M = Γ_R − Γ_1, where Γ_ρ is the mean circulation on r = ρ. No-slip gives Γ_1 = 0.
- Fix(S) (ASM_THEOREM line 33) says u₂(x₁,−x₂,t+T/2) = −u₂ and u₁ is even. So ω(x₁,−x₂,t+T/2) = −ω(x₁,x₂,t). Time-averaging gives ω₀(x₁,−x₂) = −ω₀(x₁,x₂), so M = 0 exactly. This is the same statement as "Γ ≡ 0 in Fix(S)" (ASM line 54).
- The same symmetry holds for every NK increment h ∈ X (X ⊂ Fix(S) by T4). So **on the NK space the split ω₀ = M φ₀ + ω̃ has M = 0 and ω̃ = ω₀.** The split is needed only if the symmetry is dropped, for example in an unsymmetric Hopf path.
- Caveat on "matching the Oseen wake": the mean Oseen wake vorticity ~ −∂_y[D (4πνx₁)^{−1/2} e^{−y²/4νx₁}] is odd in y and has zero mass. The mass-carrying far-field term of the Oseen expansion is the potential vortex Γ/(2πr) (the lift/circulation term), not the wake. φ₀ below therefore matches that term.
- This is not the same object as the §9.2 "D-mass". That one is the mass of the k=0 DATA f (the flux/drag direction handled by the D border). The M here is the mass of the SOLUTION ω₀.

## 2. The split when symmetry is not imposed: explicit φ₀ and its velocity [PROVED]
- Let φ₀(r) = e^{1−r} / (2π r (1 − e^{1−R})) on 1 < r < R. This is radial, ∫_D φ₀ = 1, and φ₀ ≥ 0.
- Let ω̃ := ω₀ − M φ₀. Then ∫ω̃ = 0.
- Induced velocity with no-slip at r = 1 (exact; radial vorticity gives purely azimuthal flow):
  u_θ(φ₀)(r) = (1/r)∫_1^r s φ₀(s) ds = (1 − e^{1−r}) / (2π r (1 − e^{1−R})),  u_r = 0.
  It vanishes at r = 1, and for r ≫ 1 it is the potential vortex 1/(2πr). Its trace on r = R is τ_R(φ₀) = 1/(2πR).
- Weighted bound: W ≤ √(1+r)√(1+2r) and 1−e^{1−r} ≤ min(1, r−1). This gives **sup_D W|u(φ₀)| ≤ sup_r √((1+r)(1+2r))/(2πr) · 1.0000 ≤ √2·(1+r)/(2πr)|_{max} ≤ 0.46**. The bound at r=1 is loose, because the true value is 0 there. [PROVED]
- Contribution to the X-norm: W|u(Mφ₀)| ≤ 0.46|M|.

## 3. Weighted Biot–Savart for ω̃ with data in W² (1 < r < 100)
Let N := sup_D W²|ω̃|. Then |ω̃(y)| ≤ N/((1+s)(1+s−y₁)), where s = |y|.

**Mass of the weight.** M_W := ∫_D W^{−2} = 2π∫_0^R s ds/((1+s)√(1+2s)) = **73.81** at R = 100. The θ-integral is exact: ∫dθ/(a − b cosθ) = 2π/√(a²−b²) with a = 1+s, b = s. The radial quadrature is a <1 s float value (ESTIMATED to about 1e-8). Hand bound: the integrand is ≤ 1/√(2s), so M_W ≤ 2π√(2R) = 88.9. Using 88.9 instead changes the numbers below by less than 20%.

**Free-space part u_f = K*ω̃, |K| = 1/(2π|x−y|).**
- Region A, |x−y| < t/2: use 1+s ≥ t/2 and 1+s−y₁ ≥ 1. The integral is at most (1/2π)(2N/t)·2π(t/2) = N.
- Region B, |x−y| ≥ t/2: (1/2π)(2/t)·N·M_W = N M_W/(π t).
- So |u_f(x)| ≤ N(1 + M_W/(π t)). With W ≤ √(1+r)√(1+2r):
  **sup_D W|u_f| ≤ 175.7·N** (float max over r; hand bound: √2·t + √2·M_W/π ≤ 142.8 + 33.3 = 176.1). [PROVED with the hand bound 176.1]
- Boundary values: |u_f| ≤ 12.75N at r = 1 and ≤ 1.23N at r = R.

**Boundary correction.** This is the same maximum-principle argument as WBS §2, which the referee accepted. u − u_f = ∇^⊥h with |∇h| subharmonic, so
  sup W|u − u_f| ≤ W_max(12.75N + 1.23N + τ_R) = 1992N + 142.48 τ_R.

**Result [PROVED, conditional on τ_R exactly as in WBS]:** sup_D W|u(ω̃)| ≤ **2.17e3·N + 142.5·τ_R**.
This is about 46× better than the WBS k=0 constant (9.96e4, with data in W¹). The gain comes from the W² data weight: the weight has finite mass M_W = 73.8 on D, against 657.9·(1+r)^{-1/2}-type mass in WBS.

**What the vanishing mean buys (honest).**
- With ∫ω̃ = 0, u_f(x) = ∫[K(x−y) − K(x)]ω̃ dy. For |y| < |x|/2, |K(x−y) − K(x)| ≤ 2|y|/(π|x|²).
- This improves only the far-field monopole decay, from M_W/t to (∫|y||ω̃|)/t². On W^{−2} data, ∫|y|W^{−2} ~ R^{3/2}, dominated by the wake: (4/3)√2 π R^{3/2}·(1+o(1)) ≈ 5.9e3.
- On R = 100 this is WORSE in the near field than the monopole bound. So the dipole bound is not used in the constant above; the mean-zero property matters only for R-uniformity as R → ∞ (monopole ~ √R·N·log-type growth is removed upstream).
- For the fixed R = 100 box the plain bound is already finite.
- The task premise ("mean zero gives the needed extra decay") is therefore true only asymptotically. It is not a numerical improvement at R = 100.

## 4. X-norm implication for NK_ASSEMBLY
- **No modification is needed.** Reasons:
  - (i) ASM §9.1/§10.4b put ∇ψ in X with the graph norm, so no Biot–Savart constant enters Lip(DF) or Z₂ (WBS verdict, accepted).
  - (ii) On Fix(S), M ≡ 0 (§1), so the split is trivial.
- If the symmetry is ever dropped, the modified k=0 component is
  ‖ω₀‖ := sup Ŵ|ω̃| (+ existing seminorms) + |M|,  with M = ∫ω₀, ω̃ = ω₀ − Mφ₀.
  The circulation border Γ would return with it (the ASM line 54 removal of the L/Γ border is exactly this).
  The velocity cost is W|u(ω₀)| ≤ 0.46|M| + 2.17e3·sup W²|ω̃| + 142.5 τ_R.
- The §3 bound needs W²|ω̃|, which is stronger than the X seminorm e = sup W|ω₀|. It should not be used to replace ∇ψ ∈ X.

## 5. Status
| claim | status |
|---|---|
| M = ∫ω₀ ≡ 0 on Fix(S) (and for all NK increments) | PROVED |
| φ₀ and u(φ₀) in closed form; sup W|u(φ₀)| ≤ 0.46 | PROVED |
| sup W|u_f(ω̃)| ≤ 176.1 N | PROVED (hand); 175.7 float |
| full C ≤ 2.17e3 + 142.5 τ_R/N | PROVED modulo τ_R (same open item as WBS caveat 1) |
| dipole gain from ∫ω̃ = 0 | asymptotic only; no gain at R = 100 |
| NK_ASSEMBLY X-norm change | NOT NEEDED (ASM §9.1 + Fix(S)) |
MORNING_RUNS: nothing proposed.
