# 271 — Unified far field on x ≥ R₀: all harmonics k = 0, ±1, ±2, … in one similarity framework, one graded norm, one inverse theorem

Inputs: 213 §1 (E_int k = 1, C_coh/C_err/C_res), 221 §1 (c_r, ‖M‖ = 1.625e-2 at R₀, C_res 4.67e-2 → 1.6e-3 with u_k·∇Ω̄ in the model), 224 §0
(production row A has no k ≠ 0 source), 232 (Lemmas H/M/O, 1f q_k), 242 (conjugation, Lemma E, S, N, Θ; Referee R1–R7), 250 (M″) + Referee,
251 Referee R8, 254 (w_R, c_N, Lip_{0k}, δD_R) + Referee, 257 §3 (inf Ū_x ≥ 1 − 0.112925·D − a_U), 261 (dipole lemma, a_U) + Referee R6/R7.
Parameters: ν = 2/65, R₀ = 200, β = ⅛ (C_β = 1.5832). Two parameter ends:
- orbit end: Ω = 0.45660, D = 1.4557, γ₁ = 4.75e-3;
- v29 end: Ω = 0.4365432, D = 1.3635, γ₁ = 3.83e-3.

D over 253's interval: μ₁(200) = 1.6622e-3 / 1.6604e-3 / 1.6605e-3 at D = 1.36 / 1.4557 / 1.47 (erate.py, Ω = 0.4566, n = 401, β = ⅛). So **γ₁ is D-insensitive to 2e-6 on [1.36, 1.47]**.
D enters the constants below only through ε in M_k and in s_w (≤ 8 %).

A₁ := A₁(R₀) is the H_β ring trace of the k = 1 harmonic (242 §4). It is treated as a parameter with instances 0.3, 0.86 and 1.63.
**v60 correction note: the majorant below is incomplete and model-only; the corrected, complete majorant (all blocks, σ-weight, c_N = 7.47, nonlocal Biot–Savart block) and the U′ pod spec are in 274_STREET_MAJORANT.md. Items changed here are marked [274].**

Scripts (new, `scripts/a271/`, numpy float, **IND**, < 10 s each, one thread):
- `perron271.py [Ω D]` gives the majorant matrix, the Perron root, the threshold A₁*, the Perron weights and the Grönwall variant;
- `tail271.py [Ω]` gives the core size K_c.

## 0. Verdict
| # | item | status | key numbers |
|---|---|---|---|
| 1 | Unified far-field operator 𝕃 on x ≥ R₀: all k in one system, with the deficit (and u_k·∇Ω̄) inside every diagonal block, and Reynolds/harmonic couplings as off-diagonal blocks linear in x̄ | **DEFINED** (§1) | causal (Volterra in x; group A's 𝓛_A is Volterra in τ) |
| 2 | Duhamel gain lemma with two exponents, sup_s∫₀^s e^{−a(s−t)}e^{−bt}dt = G(a, b) exact | **CLOSED** | defuses the k = 1 → 2 near-resonance: gain used G(γ₂,γ₁) = 26.65; 1/γ₂ = 39 is the bound (was 1/(γ₂−2γ₁) = 62) [274] |
| 3 | **Theorem U** (graded contraction): if the Perron root q := ρ(M) < 1, then 𝕃 is invertible on the graded space with weights = Perron vector, and ‖𝕃⁻¹‖ ≤ ‖𝔇⁻¹‖/(1 − q). Radii condition 4·Y_w·Z2_w < (1 − q)². Needs no causality; the majorant must cover ALL blocks (274 §1) | **CLOSED as a theorem** (standard Neumann/Collatz–Wielandt). Its inputs are the block constants: **IND** | — |
| 4 | Threshold on A₁ for q < 1 | **IND, MODEL constants** (242/254/261). [274] complete majorant: 0.417 / 0.355 / 0.277 (model), **0.085 (c_N = 7.47, Theorem-A chain)**, 0.063 (modulus) | **A₁* = 0.53 / 0.44 / 0.35** (c_J = 0.15 with c_N = 0.023, c_J = 0.15 with c_N = 0.146, c_J = 0.21 with c_N = 0.146); **0.079** (modulus c_J = 1, c_N = 0.97). v29 end: 0.47 / 0.39 / 0.31 / 0.070 |
| 5 | At the three instances (model) | **finding** ([274]: v29 end model-twist q(0.3) = 1.01, fails) | A₁ = 0.3: q = 0.53–0.85 (model) ✓, 5.7 (modulus) ✗. A₁ = 0.86: q = 1.8–3.1 ✗. A₁ = 1.63: q = 4.3–7.7 ✗ |
| 6 | Grönwall/Volterra route (invertibility for any A₁ **for the model operator 𝕃_mod only** — frozen-x local BS, one-way; the true nonlocal BS is not Volterra [274 §3]), Γ = e^{ρ(Q)} | **CLOSED as a lemma; useless numerically** | Γ = 88 (A₁ = 0.3, model), 5e5 (0.86), 1e11 (1.63) |
| 7 | **Theorem U′** (core enclosure): harmonics k ≤ K_c jointly enclosed (a linear Volterra march of the coupled system, POD). Theorem U is applied to the k > K_c tail only | **CLOSED as a theorem; core = POD** | K_c = 1 / 3 / 6 (c_J 0.15; A₁ = 0.3 / 0.86 / 1.63); 1 / 4 / 10 (c_J 0.21); 8 / 49 / ≳200 (modulus) |
| 8 | **Lemma P: ω_R is odd in y** (so 261's dipole lemma applies to w_R) | **CLOSED (lemma)**, conditional on x̄ ∈ Fix(S) and Theorem-A uniqueness | — |
| 9 | Items closed/reduced | see §5 | E_int k = 1: binding cause removed → **REDUCED**; Θ OPEN → **REDUCED** to q < 1 or core POD; w_R becomes the k = 0 block of the fixed point → **REDUCED/POD**; oddness **CLOSED**; M″ on U and a_U → **REDUCED** (unchanged dependence, now with an explicit w_R input) |
| Overall | one far-field framework replaces the per-item patches (242 N, 254 split, 224 DtN) | **REDUCED** | decisive POD input: **A₁(R₀)** (and c_J, c_N from the R = 200 trace) |

## 1. The unified far-field system
### 1.1 Variables
Strip Σ = {x ≥ R₀, |η| ≤ ETA}, η = y/√(νx), τ = ln(x/R₀), s = x − R₀. Unknown Φ = (φ₀, φ₁, φ₂, …) with φ₋ₖ = φ̄ₖ:
- **k = 0 (group A):** φ₀ = ν^{½}x·ω₀^{ext}, with Ω̄ = x̄₀ + h₀ and x̄₀ = u_D-vorticity + w_R[x̄] (254 split built in). The norm is group A's N0 (sup_τ‖·‖_w, w = e^{η²/4} on |η| ≤ 6 and the polynomial tail beyond). The flux mode is bordered (scalar D, δD_R, 254 §5).
- **k ≠ 0 (242 conjugation):** ωₖ = e^{λₖx}φₖ/(x√ν), λₖ = (1 − √(1 + 4iνkΩ))/(2ν). The norm is ‖φₖ‖ₖ := sup_s e^{−κₖs}‖φₖ(s)‖_{H_β}, which equals sup_s Aₖ(s)
  (A_k as in 242, trace units). Parity classes: odd k acts on even φ, even k (0 included) on odd φ (207 §2).
### 1.2 Operator (linearisation about x̄ = x̄₀ + x̄_street; x̄_street = the 242 march from the R₀ traces, with w_R in Ū, 254 §3(iii))
  𝕃Φ := ( 𝔇ₖφₖ − Σ_{l≠k} 𝔈_{kl}[x̄]φ_l )_k,   𝔇ₖ = ∂ₓ − 𝒜ₖ[Ū],
- 𝒜ₖ is the 242 generator: deficit multiplier λεG/c, OU part, V∂_η, and **M_k = u_k·∇Ω̄ (221) inside**. For k = 0, 𝔇₀ = 𝓛_A (OU + εM, 195 §3), a parabolic march in τ.
- 𝔈_{kl}: the linearisation of N_k = Σ_j u_j·∇ω_{k−j} about x̄_street. Its (k, l) block is u[x̄_{k−l}]·∇h_l + u[h_l]·∇x̄_{k−l}, with coefficient x̄_{k−l}.
- 𝔈_{0l}: the Reynolds Lipschitz block 2B(x̄′, h) of 254 §3 (P⊥, flux part to the border).
- 𝔈_{k0}: h₀ enters the k-row through w̃·∇x̄ₖ + uₖ[x̄]·∇ω̃ (the 254 "loop" Lip_{k0}).
- **The Reynolds forcing of x̄ itself (the known block) is not in 𝕃.** It sits in x̄₀ through w_R[x̄], so Y₀ contains only ρ_R, w_R·∇ω_R and the one-way defects (254 §3).
- Nonlinear remainder 𝔑(h, h) = B(h, h) over all k, plus w̃·∇ω̃. Equation: 𝕃h = −Y − 𝔑(h, h), with trace data h_k(R₀) = ball traces (r_NK‖γ_k‖).
### 1.3 Causality
Every diagonal block is an initial-value (Volterra) operator:
- 𝔇ₖ (k ≠ 0) is 242's one-way march, with νφ_xx and the upstream branch dropped into Y (224: Riccati gap 27.9);
- 𝓛_A is the τ-march of group A.
The off-diagonal blocks are multiplications (x-local; the local-α Biot–Savart is frozen-x, IND). **So 𝕃 is lower-triangular in x.** Two consequences:
- (i) the **model** linear problem (frozen-x BS, one-way) is uniquely solvable for any A₁ (§3.3). The true Biot–Savart is nonlocal in x, so the exact 𝕃 is not lower-triangular; its nonlocal part is a non-causal perturbation block, handled in Theorem U (which needs no causality) [274 §3];
- (ii) the only question is the size of the solution operator.

## 2. Gain lemma and diagonal inverse
**Lemma G2 (CLOSED).** For a > 0 and b ≥ 0,
  G(a, b) := sup_{s≥0}∫₀^s e^{−a(s−t)}e^{−bt}dt = 1/a (b = 0);  1/(e·a) (b = a);  (e^{−bs*} − e^{−as*})/(a − b) with s* = ln(a/b)/(a − b) (b ≠ a).
Always G ≤ min(1/a, 1/b). Elementary calculus.

**Diagonal inverse (k ≠ 0).** By Lemma E with source (242 §2, IND through μ_k), d‖φₖ‖/dx ≤ (−κₖ + μₖ)‖φₖ‖ + ‖fₖ‖. Hence for a source with ‖fₖ(s)‖ ≤ F e^{−bs} (in A-units):
  sup_s Aₖ(s) ≤ Aₖ(R₀) + G(γₖ, b)·F.
**k = 0:** N0(h₀) ≤ n0·D_w(f₀) (Theorem A, conditional on A-i…A-vi; 195 §3).
**Couplings (majorant constants, 242 §5 corrected for β = ⅛).**
- C_{j,l} := c_J·C_βR₀^{−½}(|λ_l| + 0.71/√(νR₀)). With c_J = 1: C₁₁ = 0.0831 and C_{2,−1} + C_{−1,2} = 0.2173 (orbit end); 0.0809 / 0.2106 (v29 end).
- c_J is the Jacobian structure factor (0.107–0.21 on model profiles, jac.py; 1 = modulus).
- The x̄ₖ coefficient decays at ρ₁ = γ₁ (k = ±1) and at ρ₂ = 2γ₁ (the slaved k = 2), with amplitude a₂ = 2C₁₁a₁²·G(γ₂, 2γ₁).

## 3. The inverse theorem
### 3.1 Majorant matrix
M_{kl} := e_{kl}·G(γₖ, ρ_{k−l}). Here e_{kl} is the coefficient of 𝔈_{kl} per unit ‖h_l‖_l, and the unknown is sup-normed (no decay weight, σ = 0; see §3.4).
Rows/columns {0, 1, 2, 3⁺} (3⁺ lumps k ≥ 3 at γ₃; §4 replaces the lump by the full tail):
| block | e_{kl} | gain G | orbit value (c_J = 1) |
|---|---|---|---|
| 2 ← 1 via x̄₁ | 2C₁₁a₁ | G(γ₂, γ₁) | 0.166a₁ × 26.65 |
| 1 ← 2 via x̄₋₁ (resonant phase) | (C_{2,−1}+C_{−1,2})a₁ | G(γ₁, γ₁) = 1/(eγ₁) | 0.217a₁ × 77.45 |
| 1 ← 1 (conj) via x̄₂ | (C_{2,−1}+C_{−1,2})a₂ | G(γ₁, 2γ₁) | — |
| 0 ← 1 Reynolds (254 §3) | 2c_N·r_w·a₁ | (Theorem-A gain inside c_N) | c_N = 0.023 (θ = 0), 0.146 (θ = ¼), 0.97 (modulus); r_w = 1.388 |
| 1 ← 0 (mean → street phase) | (\|λ₁\| + ‖M‖/ε)·s_w·a₁ | G(γ₁, γ₁) | (0.456 + 0.105)·0.10·a₁ × 77.45 |
| 3 ← 1, 2; 2 ← 3; 3 ← 3 | C_{·,·}a₁, a₂ | G(γ₃, ·), G(γ₂, γ₁), G(γ₄, γ₁) | — |
| **MISSING [274]:** 1 ← 3 via x̄₋₂ (a₂; 0.124 at A₁ 0.3), 0 ← l Reynolds for l ≥ 3, conjugate blocks k ← −l for all k, nonlocal-BS diagonal δ_k‖M‖/γ_k (0.22 at k = 1). The 3⁺ lump is superseded by explicit rows (274 §1.1) | | | |
Notes:
- r_w = D_w(e^{−γ₁s})/D_w(e^{−2γ₁s}) on the first τ-window, for S ∝ x^{½}. It converts 254's c_N (product of two decaying street factors) to a sup-normed perturbation. **IND.**
- s_w = sup|w̃|/N0 ≤ 0.049 + 0.052 (261 row 1, unweighted wake column, N1 = N0) → 0.10. **IND.**
- ‖M‖/ε = 1.625e-2/0.155 (221). The 1 ← 0 block is the resonant "mean shifts the street's wavenumber" term. As a source it is secular (s e^{−γ₁s}), hence G(γ₁, γ₁).

### 3.2 Theorem U (CLOSED as a theorem; the inputs are IND)
Let M ≥ 0 be a majorant as in §3.1, i.e. ‖(𝔇⁻¹𝔈h)ₖ‖ₖ ≤ Σ_l M_{kl}‖h_l‖_l. Let v > 0 satisfy Mv ≤ q·v with q < 1 (by Collatz–Wielandt, v = the Perron vector
achieves q = ρ(M) + 0 for irreducible M). On X_v := {h : ‖h‖_v := max_k ‖h_k‖_k/v_k < ∞},
  ‖𝔇⁻¹𝔈‖_{X_v→X_v} ≤ q ⇒ 𝕃 = 𝔇(I − 𝔇⁻¹𝔈) is invertible and ‖𝕃⁻¹g‖_v ≤ ‖𝔇⁻¹g‖_v/(1 − q).
Proof:
- (𝔇⁻¹𝔈h)ₖ/vₖ ≤ Σ_l M_{kl}v_l‖h‖_v/vₖ ≤ q‖h‖_v.
- Neumann series. ∎

**Existence.** Put Y_v := ‖𝔇⁻¹Y‖_v + ‖trace defect‖_v and Z2_v := sup_{‖h‖_v≤1}‖𝔇⁻¹𝔑(h, h)‖_v. The radii polynomial p(r) = Y_v + (q − 1)r + Z2_v r² has a
root in (0, (1 − q)/(2Z2_v)) iff **4Y_vZ2_v < (1 − q)²**. Then there is a unique far-field solution in the ball, for all k at once.

Z2_v, with weights v at the IND instance (orbit end, c_J = 0.15, c_N = 0.146, A₁ = 0.3; v = (0.199, 1, 0.409, 0.142) for (0, 1, 2, 3⁺)):
- k = 1 row: C_{2,−1}v₂v₁/(v₁γ₁) ≈ 2.8;
- k = 2 row: 2C₁₁v₁²/(v₂γ₂) ≈ 2.4;
- k = 0 row: c_N r_w v₁²/v₀ ≈ 1.0.

So **Z2_v ≈ 2.8 and Y_v ≲ (1 − 0.652)²/11.2 = 1.1e-2** (in k = 1 trace units) is required. **IND. SUPERSEDED [274 §1.2–1.4]:** the k = 0 row is **infinite** at σ = 0 (sup-normed h·h gives a datum growing like x^{½}; r_w was built for decaying×decaying); with σ = 1e-3 and floored weights Z2_v ≈ 5.2, q′ ≈ 0.96, **Y_max ≈ 1e-4** (A₁ 0.3, model-twist).
### 3.3 Volterra/Grönwall variant (CLOSED as a lemma; numerically useless)
Causality (§1.3) gives invertibility with no smallness at all **for the model operator only** [274 §3]:
  ‖𝕃⁻¹‖ ≤ Γ·‖𝔇⁻¹‖,  Γ = exp(ρ(Q)),  Q_{kl} = e_{kl}/ρ_{k−l}
(Grönwall on the weighted ∞-log-norm; the weights are the Perron vector of Q). It drops the diagonal decay, so it is worse than Theorem U:
| scenario (orbit end) | A₁ = 0.3 | 0.86 | 1.63 | A₁ for Γ ≤ 10 |
|---|---|---|---|---|
| c_J 0.15, c_N 0.146 | Γ = 89 | 5.2e5 | 1.7e11 | 0.155 |
| modulus | 7e13 | 7e47 | 3e121 | 0.023 |
It is recorded only because it proves **uniqueness/solvability of the linear far field for every A₁**. The size must come from Theorem U or U′.
### 3.4 Why σ = 0 (no decay weight) — **REVERSED [274 §1.2]: σ > 0 is required for a finite Z2 k = 0 row; the gains below are then G(γₖ − σ, ·)**
- A weight e^{σₖs} in ‖·‖ₖ turns the gain into G(γₖ − σₖ, ρ + σ_l − σₖ), which is ≥ the σ = 0 gain in every block. Decay is recovered a posteriori from Lemma E blockwise.
- Theorem A's windowed D_w admits non-decaying similarity data, so the k = 0 row needs no weight either.
- The near-resonance 2γ₁ ≈ γ₂ − 0.016 (242 §5) never enters a denominator: G(γ₂, γ₁) = 26.65 and G(γ₂, 2γ₁) = 21.79, against 1/(γ₂ − 2γ₁) = 62.4.

## 4. Numbers: Perron root, threshold, core size (perron271.py, tail271.py; IND)
### 4.1 q = ρ(M) and A₁*
Orbit end (v29 end in brackets):
All rows are MODEL constants except the c_N = 7.47 rows [274]. Last column: A₁* from the complete majorant (274 §1.3, σ = 1e-3, nonlocal BS).

| scenario | A₁* (q = 1) | q at A₁ = 0.3 | q at 0.86 | q at 1.63 | loops 0↔1 / 1↔2 at 0.86 | A₁* [274] |
|---|---|---|---|---|---|---|
| c_J 0.15, c_N 0.023 (phase-cancelling street) | **0.527** [0.466] | 0.53 | 1.81 | 4.26 | 0.21 / 1.24 | 0.417 [0.345] |
| c_J 0.15, c_N 0.146 (θ = ¼ twist) | **0.438** [0.392] | 0.65 | 2.24 | 5.21 | 1.30 / 1.24 | 0.355 [0.296] |
| c_J 0.21, c_N 0.146 (worst model c_J) | **0.345** [0.307] | 0.85 | 3.10 | 7.67 | 1.30 / 2.43 | 0.277 [0.230] |
| c_J 0.15 / 0.21, **c_N 7.47 (Theorem-A gain chain, 254 §4.1)** [274] | — | 3.3 / 3.5 | 10.1 / 11.4 | 23 / 31 | — | **0.085 / 0.083** [0.071 / 0.070] |
| modulus c_J 1, c_N 0.97 | **0.079** [0.070] | 5.73 | 33.6 | 113 | 8.7 / 55 | 0.063 [0.052] |
Readings:
- **The contraction threshold is A₁ ≈ 0.35–0.53 in the model and 0.07–0.08 in modulus majorants.**
- 242 R5's transfer estimate A₁ ≈ 0.86 and the R = 100 stand-in 1.63 both fail Theorem U in every scenario.
- The two loops are of the same size once the Reynolds block is honest (c_N 0.146). Both scale as A₁², so q ∝ A₁ roughly (q/A₁ ≈ 2.1–3.2 at A₁ ≥ 0.86 in the model).
### 4.2 Theorem U′ (core enclosure)
Invert the linear system for k ≤ K_c (with the k = 0 block) **exactly**, as a validated linear march with coefficients from x̄ (POD). Theorem U is then applied
to the tail k > K_c, coupled to the core through x̄_{±1}.

Tail coupling: k ← k ∓ 1 has size c_J(C₁ + C_{k∓1})a₁G(γₖ, γ₁). Since γₖ = κₖ ~ κ₁k² and C_k ~ k, the tail entries decay like 1/k.
Smallest K_c with tail Perron root ≤ ½:
| c_J | A₁ = 0.3 | 0.86 | 1.63 |
|---|---|---|---|
| 0.15 | 1 | 3 | 6 |
| 0.21 | 1 | 4 | 10 |
| 1 (modulus) | 8 | 49 | not found ≤ 199 (KMAX 400 truncation) |
Tail–core couplings at K_c are 0.27–1.06 (in and out). U′'s Z1 = q_tail + Γ_core·(in·out) needs **Γ_core ≲ 1–3**, where Γ_core = ‖core fundamental solution‖ in the
sup norm. The physical expectation (a stable street) is Γ_core = O(1). This is **not** shown. Γ_core is the output of the POD enclosure.
### 4.3 What decides it
Everything scales with A₁ and c_J:
- A₁ is the ring trace (POD; 242 §7 trace242.py on the R = 200 orbit);
- c_J is the Jacobian structure factor of the orbit's own k = 1 arc profile (POD; jac.py on the trace).
The modulus majorant is hopeless for A₁ ≥ 0.1, so the phase/Jacobian structure must be certified, or the core enclosed.

## 5. The listed items
| item (source) | before | in the unified framework | status now |
|---|---|---|---|
| E_int at k = 1 (213 §1, 221 §1.5, 224 §0): binding; needs a deficit-coupled k = 1 DtN + b₁ | BINDING (uniform-Oseen 0.0917; deficit convection only 0.0467) | The k = 1 exterior is the k = 1 block of 𝕃. Its generator carries the deficit **and** u₁·∇Ω̄ (M₁), and N₁ enters through 𝔈. The interior needs the trace-to-flux map of this block (row-A source, 224 §0), not a model DtN. The model error drops to the framework's own Y₁: 221's "u_k·∇Ω̄ in the model" row, **C_res ≈ 1.6e-3 + non-parallel BS (≲ 5e-4, scaling)** | **REDUCED**: η₁ ⊇ b₁·Lip_int‖γ₁‖·C_res < 1 iff Lip_int‖γ₁‖ ≲ 2.4 (b₁ = 260). Remaining: b₁ (POD), Lip_int‖γ₁‖, the trace-to-flux map as enclosed rows (224 §6 OPEN), frozen-x BS (analytic OPEN) |
| True street bounds (Lemma E/S IND) | IND | used as the diagonal inverse (§2); unchanged | **IND** (242 §8 items 1–5 stand) |
| Nonlinear coupling Θ (242 §5, R5: OPEN) | OPEN | replaced by Theorem U: **q = ρ(M) < 1 ⇔ A₁ < A₁*** (0.35–0.53 model), or by Theorem U′ with K_c cores (POD) | **REDUCED** to (A₁, c_J, c_N) or Γ_core (POD). Likely **not** met by U at A₁ ≥ 0.86 |
| Reynolds response w_R must be enclosed (254 §4.4) | REDUCED | w_R[x̄] is part of x̄₀ (the known block). Its Lipschitz part is 𝔈_{0l}, a row of M, not a separate bound. The enclosure of w_R is the k = 0 block of the POD solve | **REDUCED → POD** (254 §6 item 1 unchanged). The 0 ↔ 1 loop is now quantified: 0.21–1.3 at A₁ = 0.86 |
| M″ hypothesis inf Ū_x ≥ u_* on U (250 R2, 257 §3) | REDUCED to a_U | The framework lives on the strip x ≥ R₀. U = {r > R₀, x < R₀} is outside it. It supplies w_R (explicit) and N0(w̃) (residual + O(r)) as inputs to 261 | **REDUCED** (unchanged dependence): a_U ≤ 1 − 0.112925D − u_* (0.034 at u_* = 0.80, D = 1.47) |
| a_U / w_R on U (261 R7) | REDUCED; w_R on U "needs odd ω_R" | Lemma P (below) gives odd ω_R, so 261's dipole lemma applies to w_R. Then **a_U(w_R) ≤ 0.60·N0(w_R)** (261 R6 coefficient, N1 ≈ N0) with N0(w_R) = c_N A₁²: A₁ = 0.3 → 1.2e-3–7.9e-3 ✓; 0.86 → 1.0e-2–6.5e-2 (✓ only θ = 0); 1.63 → 3.6e-2–0.23 ✗. The direct strip sup (254 §4.3) is smaller: 2.4e-3–1.1e-2 at 1.63 | **REDUCED**. Passes u_* = 0.80 at A₁ = 0.3; marginal at 0.86; fails at 1.63 unless θ ≈ 0 |
| Oddness of ω_R (261 R7) | not verified | **Lemma P** | **CLOSED (lemma)** given x̄ ∈ Fix(S) and Theorem-A uniqueness |

**Lemma P (ω_R odd in y).**
- S: (x, y, t) ↦ (x, −y, t + T/2), (u, v, ω) ↦ (u, −v, −ω).
- Fix(S) in harmonics: ωₖ(x, −y) = (−1)^{k+1}ωₖ(x, y), uₖ(x, −y) = (−1)^k uₖ, vₖ(x, −y) = (−1)^{k+1}vₖ.
- If ω(x, −y) = sω(x, y), then ∂_yω(x, −y) = −s∂_yω(x, y).
- For each j ≠ 0:
  - uⱼ∂ₓω₋ⱼ has parity (−1)^j(−1)^{−j+1} = −1;
  - vⱼ∂_yω₋ⱼ has parity (−1)^{j+1}·(−1)^{j} = −1.
  So **q_R[x̄] is odd in y**.
- 𝓛_A commutes with R: η ↦ −η:
  - G is even and V is odd, so V∂_η is parity-preserving;
  - for odd φ, u[φ] is even and v[φ] is odd; ∂_yΩ_D is even and ∂ₓΩ_D is odd. So εMφ is odd;
  - P⊥ removes the flux component ⟨η, ·⟩, which is odd, so P⊥ preserves parity.
- With zero trace at R₀ and uniqueness of 𝓛_A⁻¹ (Theorem A), φ_R = 𝓛_A⁻¹P⊥S_R satisfies Rφ_R = −φ_R. Hence ω_R is odd. ∎
- Conditions:
  - x̄'s traces and the 242 march must be exactly in Fix(S). The march preserves the classes (207 §2); the orbit must be asserted in Fix(S) (a one-line POD check on the npz, below).
  - Any discrete enclosure must use the odd Hermite class. Then the parity is exact.

## 6. POD inputs and commands
```
cd /root/cyl/prod/final_proof/scripts/a242
export GAL_R=200 OMP_NUM_THREADS=1 BETA=0.125
python3 trace242.py <R200.npz> 1.4557 6          # A_1 (decisive), A_2, A_3, W_k
python3 jac.py   # after replacing f by the arc trace of k = 1 (242 §7): c_J of the true profile
cd ../a271
python3 perron271.py 0.45660 1.4557              # then edit a1/cJ/cN to the measured values; prints q, A1*, weights
python3 tail271.py 0.45660                       # K_c for the measured c_J, A1
```
- The core enclosure (Theorem U′): **spec in 274 §5, skeleton `enclose_u_prime.py` written [274]** (originally):
  - it marches the linear coupled system for k ≤ K_c (plus the k = 0 𝓛_A block) with coefficients from the enclosed x̄_street and w_R;
  - Hermite–FD in η, as in erate.py/wr254.py, 3–11 blocks × 161 unknowns;
  - it returns the fundamental-solution norm Γ_core via log-norm steps with enclosed coefficients.
  - Estimated size: 250 march steps × a (K_c·161)² dense log-norm, well under an hour on 128 cores for K_c ≤ 10.
- Fix(S) check on the orbit: ‖ω_k(x, −y) − (−1)^{k+1}ω_k(x, y)‖ on the Galerkin coefficients (parity of the m-modes). POD one-liner.

## 7. What remains (for CLOSED)
1. A₁(R₀), c_J and c_N from the R = 200 orbit (POD). **If A₁ < A₁*(c_J, c_N), Theorem U closes the far-field inverse** (modulo items 3–6). Otherwise run the U′ core enclosure (POD; spec and skeleton `scripts/a271/enclose_u_prime.py` in 274 §5).
2. Y_v ≲ 1e-2 (k = 1 trace units): the one-way defect (νφ_xx ≤ 5.5e-3 relative; 224 Riccati), the c-division (242 R1), frozen-x/non-parallel BS, the Oseenlet-vs-true profile δ (242 §8.4), ρ_R, w_R·∇ω_R. REDUCED; frozen-x BS is analytic OPEN (the 232/242 common gap).
3. Rigorous μₖ (Lemma E) and Lemma S: IND → POD-able once item 2 fixes the operator (242 §8.3).
4. η-tail |η| > ETA / Gaussian decay of the true ωₖ (the trace obstruction, 250 §5): OPEN. The graded norm inherits it through H_β.
5. Theorem A's own conditions (A-i…A-vi) and the D enclosure (253): inherited. γ₁ is D-insensitive, and ε enters M_k and s_w linearly.
6. U = {r > R₀, x < R₀}: outside the framework; a_U stays REDUCED (261), now with w_R as an explicit, odd input.
7. The constants in M are majorants built from IND model quantities (C_{j,l} with ‖∂_η‖_eff = 0.71, s_w, r_w, c_N). None is enclosed. **A₁* is IND.**
No other doc was edited.

## Referee 271
Reran `perron271.py` (both ends) and `tail271.py`: all printed numbers reproduce (A₁* 0.527/0.438/0.345/0.079, v29 0.466/0.392/0.307/0.070; Γ 88/5e5/1e11; K_c table; weights (0.199,1,0.409,0.142)). G values checked by direct quadrature: G(γ₂,γ₁) = 26.646, G(γ₂,2γ₁) = 21.786, G(γ₁,γ₁) = 77.448; 1/γ₂ = 39.1, 1/(γ₂−2γ₁) = 62.3.
| # | item | verdict |
|---|---|---|
| R1 | §1 system + causality | **Accepted only for the MODEL operator.** Lower-triangularity in x needs (a) upstream branch/νφ_xx dropped into Y (224) and (b) frozen-x local Biot–Savart. The true BS is elliptic/nonlocal in x, so the exact 𝕃 is not Volterra; the defect must go in Y/Z1 (it is listed in §7.2 as analytic OPEN). Also k=0 marches in τ, k≠0 in x — same ordering, fine. Row 6 "invertible for any A₁" must read "for the model 𝕃 (frozen-x BS, one-way)". **major (wording/scope)** |
| R2 | Lemma G2 | **CLOSED**. Formula, s*, b=a limit and G ≤ min(1/a,1/b) correct. Verdict row 2 says "1/γ₂ = 39"; the used gain is 26.65 (39 is the bound). minor |
| R3 | Theorem U | **CLOSED as stated** (Neumann on X_v; ‖𝕃⁻¹g‖_v ≤ ‖𝔇⁻¹g‖_v/(1−q) correct; radii condition 4YZ2 ≤ (1−q)² correct, smaller root ≤ (1−q)/(2Z2)). Caveats: Collatz–Wielandt needs v > 0 (M here is irreducible on {0,1,2,3⁺}: ok); the majorant must cover ALL blocks — omitted: 1←3 via x̄₋₂ (a₂), 0←k≥3 Reynolds, the §4 tail feeding row 0. Z2 k=0 row reuses r_w (built for decaying×decaying) on sup-normed h·h — unjustified; recompute with D_w(1)/D_w(e^{−2γ₁s}). minor–moderate |
| R4 | threshold table | **Reproduces; IND**. But scenarios are cherry-picked: 254 row 5 also lists **c_N = 7.47 (Theorem-A gain chain)**, the only non-model value besides modulus; 271 omits it. c_J 0.15/0.21 = jac.py model profiles (242 §5, 0.107–0.21), c_N 0.023/0.146 = 254 model (θ=0/¼). None is from the orbit. Table must add the c_N = 7.47 row and label all rows "model". **major** |
| R5 | Grönwall route | numbers reproduce; model-only (R1). |
| R6 | Theorem U′ / K_c | theorem statement fine (Schur complement with Γ_core). K_c for modulus A₁=1.63: loop hit Kc=199 with tail Perron 0.673 (KMAX=400 truncation) — report "not found ≤ 199", not "≳200". Γ_core unproved ⇒ REDUCED/POD, as stated. |
| R7 | Lemma P | **CLOSED (lemma)** — parity algebra checked: ω_k(−y) = (−1)^{k+1}ω_k from S, u_j∂ₓω₋ⱼ and v_j∂_yω₋ⱼ odd, 𝓛_A (incl. εM with even u[φ], odd v[φ]) and P⊥ parity-preserving, uniqueness ⇒ φ_R odd. Conditions (orbit in Fix(S), odd Hermite class, Ω_D odd) correctly stated; Fix(S) check is POD. |
| R8 | E_int k=1 REDUCED | acceptable as REDUCED, but C_res 1.6e-3 is a model number (221) and the non-parallel ≲5e-4 is a scaling guess. With 2.1e-3 the Lip bound is 1.83, not 2.4. minor |
| R9 | Θ REDUCED | agreed REDUCED; honest reading: **U fails at every evidenced A₁ (0.86, 1.63)** → U′ core enclosure (script unwritten) is the real path. |
| R10 | w_R → POD | agreed. |
| R11 | a_U(w_R) ≤ 0.60 N0 | arithmetic checks (1.2e-3–7.9e-3; 1.0e-2–6.5e-2; 3.7e-2–0.23 vs 0.034). Inherits the model c_N; with c_N 7.47 it fails already at A₁ = 0.3 (0.40). REDUCED stands, pass claim is model-only. |
Overall: **REDUCED** accepted. Required edits: scope causality/Grönwall to the model operator (R1), add c_N = 7.47 scenario (R4), complete the majorant (R3). No CLOSED item beyond G2, Theorem U (abstract), Lemma P.
