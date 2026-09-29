# ASM_NEARW — near field of the ω and ∂_rω trace rows of L_ext at r=R (item asm-near-omega-rows, prefix asm_nearw_)
Round 1, awaiting referee. Pure mathematics. The only computation was a <1 s evaluation of the closed form in §4 (a python one-liner, no file). No MORNING_RUNS entry.
Notation: ν=0.04, a=1/2ν, L_σ = iσ + ∂₁ − νΔ with σ=kΩ, Γ={r=R}, and the exterior E={r>R}. The exterior forcing is in FLUX form (R-b): L_σ w = ∇·g, g = u ω (bilinear), and G = sup_E W²|g|.
Diagnosis: the ASM_DTNOM §6 kernels |z|⁻² and |z|⁻³ come from writing the forcing in NON-divergence form (u·∇ω). In flux form each kernel loses one derivative.

## 1. The ω-level row (trace ω, and ω on a collar): CLOSED at the local level
- k=0: w' = −∇Φ*(g·1_E) has kernel |∇Φ| ≤ C_Φ e^{−ad/2}/|z|. That is |z|⁻¹, locally integrable. K0N §4 gives W|w'| ≤ 338.9·G at every |x| ≥ R for near-shell data [PROVED, reused]. The far shells are O(2^{−j/2}) [form PROVED, sum not done; ≤ 3.42× if the shell constants match, ARGUED].
- Exterior (Dirichlet) correction [PROVED]: w = w' − h, where L_σh = 0 in E, h = w' on Γ, and h → 0. By Kato (L₀|h| ≤ 0, independent of σ) and MP against the constant supersolution, |h| ≤ sup_Γ|w'|. Hence sup_{r≥R}|w| ≤ 2·338.9·G/√(1+R) =: C_w G/√(1+R). The surface layer g_rδ_Γ created by the cutoff 1_E sits on Γ, not in open E, so w solves the right exterior problem.
- k≠0: near z=0, |∇E_k| = |∇Φ|·(1+O(|κ||z|log)), with |K_n(κr)| ≤ K_n(Re κ r). So the LOCAL singularity is again |z|⁻¹ [PROVED]. The global weighted constant is the ETACOUP M0/M1-type constant (whole-plane, R=200 k=1 ~ 5e2), and its exterior transfer is exactly the Kato+MP step above. The number itself is MISSING (it belongs to asm-etacoup).
=> An ω-trace row has no near-field singularity once the forcing is in flux form. The "log-CZ" of ASM_DTNOM §6 is absent at the ω level.

## 2. The ∂_rω row: the pointwise row is NOT bounded; reformulate it as a Fourier flux row
- NEGATIVE [ARGUED, classical]: for w with L_σw=∇·g, w|_Γ=0 and g ∈ L^∞ only, ∂_rw|_Γ lies in BMO, not in L^∞: the kernel ∂_n∇_yG_D ~ |z|⁻² is log-CZ. X controls no Hölder norm of g, because ∇u = ∇²ψ fails CZ (N57 §3). So a sup-in-θ ∂_rω row cannot be bounded by G. The Hölder route ([g]_α via log-Lipschitz u plus local Hölder ω, then a boundary Schauder estimate) would work, but its constants are not explicit. It is NOT pursued.
- REFORMULATION [PROVED]. Take φ_m = χ(r−R)e^{imθ}, χ(t) = (1−t/ℓ)³ on [0,ℓ] and 0 beyond (C² at t=ℓ, χ(0)=1, χ'(0)=−3/ℓ). Green's identity on E for ANY exterior solution L_σω = ∇·g, with outward normal −e_r on Γ, gives
  R∮e^{−imθ}[ν∂_rω + g_r]dθ = R∮e^{−imθ}[cosθ − 3ν/ℓ]ω dθ − ∫_E g·∇φ̄_m − ∫_E ω·conj(L_σ*φ_m),  with conj(L_σ*φ) = iσφ̄ − ∂₁φ̄ − νΔφ̄.
  So the m-th Fourier coefficient of the TOTAL vorticity flux J = ν∂_rω + u_rω at Γ is: a Γ-local linear term in the trace, plus volume integrals of g and ω over the collar R<r<R+ℓ. There are no derivatives of ω or g and no singular kernel.
- The forcing part (ω → w, trace term = 0), with Ĵ_m = (2π)⁻¹∮e^{−imθ}J:
  |Ĵ_m[w]| ≤ ((R+ℓ)/R)·[ G(1+mℓ/4R)/(1+R) + C_w G(1+R)^{−1/2}(|σ|ℓ/4 + 1 + mℓ/4R + ν(3/ℓ + 1/R + m²ℓ/4R²)) ].
  This uses ∫|χ'| = 1, ∫χ = ℓ/4, ∫|χ''| = 3/ℓ, |∇φ| ≤ |χ'| + mχ/r, W² ≥ 1+R on E, and sup|w| from §1. Choose ℓ = R for σ=0, and ℓ = min(R, √(12ν/|σ|)) otherwise (the minimum of |σ|ℓ/4 + 3ν/ℓ is √(3ν|σ|)).
- The row weight in Y is 1/(1+m/4) (or the Galerkin truncation m ≤ M). The rows that remain are the Fourier flux rows ν∂_rω̂_m + (u_rω)^_m = Λ_m-part + E_m. These are what the spectral DtN (a Lam per mode) already uses, with the Γ-local nonlinear flux (u_rω)^_m added: it is a product of traces, bounded by X with no derivative.

## 3. Consistency
The flux row is the weak form of the same PDE, so the solution set is unchanged. It matches R-b (flux-form rows) adopted in ASSEMBLY_LOG (N57 referee). Its Lip contribution is bilinear with the same G, so it adds 2·(bound of §2)/G per unit of the X product, scaled by the row weight.

## 4. Numbers (R=200; closed form, near-shell C_w = 677.8, far-shell factor not included)
| k,m | ℓ | |Ĵ_m[w]|/G |
|---|---|---|
| 0,0 | 200 | 95.7 |
| 0,4 | 200 | 191 (a smaller ℓ improves it) |
| 1,0 | 1.12 | 58.4* |
| 4,8 | 0.56 | 68.8* |
*The k≠0 rows use the k=0 C_w as a PLACEHOLDER. The true value needs the k≠0 constant (asm-etacoup). INDICATIVE.
With the far-shell factor (≤ 3.42, ARGUED) the k=0 value is ≲ 330·G.

## Status
| piece | status |
|---|---|
| ω-level local singularity (all k), flux form | PROVED (|z|⁻¹) |
| exterior transfer w = w'−h by Kato+MP | PROVED |
| k=0 ω-level constant C_w = 677.8 (near shell) | PROVED; far-shell sum ARGUED (≤3.42×) |
| pointwise ∂_rω row bounded by G | FALSE (BMO; ARGUED classical) |
| Fourier flux-row reformulation + explicit bound | PROVED (formula); numbers k=0 PROVED-mod-far-shell, k≠0 INDICATIVE |
| k≠0 ω-level weighted constant | MISSING (asm-etacoup item) |
| forward team: rows must be stated as Fourier flux rows (with (u_rω)^_m) | DESIGN REQUEST |
