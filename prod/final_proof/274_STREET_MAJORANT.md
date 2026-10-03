# 274 — Complete Perron majorant for 271's unified far field, the Z2 k = 0 row, c_N = 7.47, the nonlocal Biot–Savart block, and the Theorem U′ POD spec

Inputs: 271 (+ Referee R1/R3/R4/R6/R11), 254 §3–§4 (c_N = 0.023 / 0.146 / 0.97 / **7.47**), 242 (λ_k, κ_k, γ_k, C_β, Lemma E/S), 221 (‖M‖ = 1.625e-2, ε = 0.155), 261 (s_w).
ν = 2/65, β = ⅛, C² cut convention. Parameter ends: orbit (Ω 0.45660, D 1.4557, γ₁ 4.75e-3), v29 (Ω 0.4365432, D 1.3635, γ₁ 3.83e-3); R₀ = 200 and 300 (at 300, γ₁, μ₁ and ‖M‖ are kept at their R₀ = 200 values: conservative, since μ decreases in x).
**A₁ at R₀ = 300 is the ring trace at r = 300, a different number from A₁(200)** (roughly A₁(200)·e^{−100γ₁}·(model) ≈ 0.6·A₁(200); not measured).
Scripts (new, `scripts/a271/`, numpy float, **IND**, one thread):
- `perron274.py [Ω D [K]]`, env `R0` — full majorant on k = 0..K (K = 40; K = 120 identical to 5 digits), threshold A₁*, q, Perron weights, Z2, floored weights. < 60 s.
- `enclose_u_prime.py` — Theorem U′ core enclosure **skeleton** (§5). Smoke run < 1 min; production POD.

## 0. Verdict
| # | item | status | key numbers |
|---|---|---|---|
| 1 | Missing blocks added (1←3 via x̄₋₂; every k←l via x̄_{k−l} and via x̄_{k+l}; 0←l Reynolds for all l ≥ 1; no 3⁺ lump) | **DONE (IND)** | M₁₃ = 0.124 at A₁ 0.3 (model-twist). Alone (σ = 0, local BS): A₁* 0.527→0.500, 0.438→0.428, 0.345→0.332, 0.079→0.075 |
| 2 | Z2 k = 0 row | **271's value WRONG; fixed (IND)**. With σ = 0 (non-decaying h) the datum ν^{½}x²·(h·h) grows like x^{½}, so D_w (sup over τ-windows) is **infinite**, not r_w·(…) | needs a decay weight σ > 0 on k ≥ 1. σ = 1e-3: row-0 Z2 = 4.5 (Perron weights) |
| 3 | Z2 uniform in k | **finding**: with the pure Perron vector the high-k rows blow up (row 40 = 2.5e3, since v_k decays geometrically) → floor the weights | floored (v_k ≥ 0.02): q′ = 0.96, Z2 = 5.2 (twist, A₁ 0.3) |
| 4 | c_N = 7.47 row (Theorem-A gain chain) | **ADDED (IND)** | A₁* = **0.085 / 0.083** (c_J 0.15 / 0.21), i.e. at the modulus level (0.063); q(0.3) = 3.3 |
| 5 | Nonlocal-in-x Biot–Savart as a perturbation of the causal model | **REDUCED** (Lemma NL: statement + proof sketch; constant C_η IND). Theorem U does **not** need causality, so the non-causal block is admissible there; only the Grönwall variant (271 §3.3) is lost | δ₁ = 0.051 (R₀ 200), 0.037 (300); diagonal block δ₁‖M‖/(γ₁ − σ) = 0.22 (k = 1). Lowers A₁* by 8–11 % |
| 6 | Recomputed A₁* (all corrections, σ = 1e-3) | **IND, model constants** | orbit, R₀ 200: **0.417 / 0.355 / 0.277** (model), **0.085** (c_N 7.47), **0.063** (modulus). Full table §1.3 |
| 7 | Radii room | **IND** | Y_v ≲ **1e-4** (twist, A₁ 0.3) … 2e-3 (cancel, A₁ 0.3) … 9e-3 (twist, A₁ 0.2). 271's "1.1e-2" is superseded |
| 8 | Theorem U′ pod enclosure | **SPECIFIED** (§5); skeleton **written, smoke-tested only** | Γ_core, G_core, Z1′ definitions; RIG-TODO list of 9 items |
| 9 | 271 edits | **APPLIED** (backup `271_UNIFIED_STREET.md.bak_v60`) | §6 list |
| Overall | Θ / far-field inverse | **REDUCED** (unchanged). U fails at every evidenced A₁ (0.86, 1.63) in every scenario; even A₁ = 0.3 fails for c_J 0.21 or c_N ≥ 0.146 at the v29 end. The U′ core enclosure is the path | decisive POD inputs: A₁, c_J, c_N from the R = 200 orbit; Γ_core |

## 1. The complete majorant
### 1.1 Blocks (sup-in-s, σ-weighted norms ‖h_k‖_k = sup_s e^{σs}A_k(s), k ≥ 1; N0 for k = 0)
Street amplitudes: a₁ = A₁; slaved a_k = c_J(C₁ + C_{k−1})a₁a_{k−1}G(γ_k, kγ₁) (k = 2 equals 271's 2C₁₁a₁²G(γ₂,2γ₁)); ρ_j = |j|γ₁.
| block | e_{kl} | gain |
|---|---|---|
| k ← l (k, l ≥ 1, k ≠ l) via x̄_{k−l} | c_J(C_{|k−l|} + C_l)a_{|k−l|}·(1 + max(δ_k, δ_l)) | G(γ_k − σ, ρ_{k−l}) |
| k ← l via x̄_{k+l} (conjugate h₋ₗ) — **includes 1←1 via x̄₂ and 1←3 via x̄₋₂…** | c_J(C_{k+l} + C_l)a_{k+l}·(1 + max δ) | G(γ_k − σ, ρ_{k+l}) |
| k ← k nonlocal part of M_k (new, §3) | δ_k‖M‖ | G(γ_k − σ, 0) = 1/(γ_k − σ) |
| 0 ← l Reynolds via x̄₋ₗ, **all l ≥ 1** (was l ≤ 2) | 2c_N·r_w(l, σ)·a_l | (Theorem-A gain inside c_N) |
| k ← 0 (mean → street) | (\|λ_k\| + ‖M‖/ε)s_w a_k | G(γ_k − σ, ρ_k − σ) |
- r_w(l, σ) := D_w(x^{½}e^{−(lγ₁+σ)s})/D_w(x^{½}e^{−2γ₁s}), D_w = sup over unit τ-windows (computed, not first window only). r_w(1, 0) = 1.388 reproduces 271.
- 271's rows "3←1,2; 2←3; 3←3" with the 3⁺ lump are replaced by the explicit k = 3..K rows.
- Truncation: K = 40 vs 120 agree to 5 digits (tail entries ~1/k, a_k super-geometric).
### 1.2 Why σ > 0 (reverses 271 §3.4)
- For h_l with non-decaying amplitude, q = u[h]·∇h ~ x^{−3/2}A², so S = ν^{½}x²q ~ x^{½}. D_w(S)² = sup_T ∫_T^{T+1} x dτ = ∞.
- So **the Z2 k = 0 row is infinite at σ = 0**, and 271's "c_N r_w v₁²/v₀ ≈ 1.0" (r_w built for a decaying×decaying product) is not a bound.
- Any σ > 0 makes it finite (x e^{−2σ(x−R₀)} is bounded; window sup computed). The price is γ_k → γ_k − σ in every gain. σ ∈ [5e-4, 1e-3] is the useful range (σ = 2e-3 already pushes q ≈ 1 at A₁ = 0.3).
- 271 §3.4's "decay is recovered a posteriori" remains true for the linear map, but the nonlinear estimate needs the weight.
### 1.3 A₁* (q = 1) — all rows labelled by the provenance of (c_J, c_N)
Columns: σ = 0 local BS (only the missing blocks added) | σ = 0 + nonlocal BS | **σ = 1e-3 + nonlocal BS (reference)** | σ = 2e-3.
Orbit end, R₀ = 200 (271 value in brackets):
| scenario | σ0 | σ0+BS | **σ 1e-3** | σ 2e-3 | q at A₁ 0.3 / 0.86 / 1.63 (σ 1e-3) |
|---|---|---|---|---|---|
| model: c_J 0.15, c_N 0.023 [0.527] | 0.500 | 0.449 | **0.417** | 0.374 | 0.72 / 2.45 / 7.1 |
| model: c_J 0.15, c_N 0.146 [0.438] | 0.428 | 0.385 | **0.355** | 0.313 | 0.85 / 2.83 / 7.8 |
| model: c_J 0.21, c_N 0.146 [0.345] | 0.332 | 0.299 | **0.277** | 0.246 | 1.09 / 4.3 / 15 |
| **c_J 0.15, c_N 7.47 (Theorem-A chain, 254 §4.1)** | 0.103 | 0.094 | **0.085** | 0.071 | 3.3 / 10.1 / 23 |
| **c_J 0.21, c_N 7.47** | 0.101 | 0.092 | **0.083** | 0.070 | 3.5 / 11.4 / 31 |
| modulus: c_J 1, c_N 0.97 [0.079] | 0.075 | 0.067 | **0.063** | 0.056 | 10.7 / 436 / 1.1e5 |
| modulus: c_J 1, c_N 7.47 | 0.063 | 0.056 | **0.052** | 0.046 | 11.8 / 445 / 1.2e5 |

v29 end, R₀ = 200 (σ 1e-3, BS): 0.345 / 0.296 / 0.230 / 0.071 / 0.070 / 0.052 / 0.043 (same row order). q at A₁ 0.3: 0.87 / **1.01** / 1.31 / 3.8 / 3.9 / 14 / 15.

R₀ = 300 (σ 1e-3, BS; A₁ = trace at 300): orbit 0.553 / 0.434 / 0.352 / 0.088 / 0.087 / 0.083 / 0.063; v29 0.468 / 0.370 / 0.299 / 0.076 / 0.075 / 0.070 / 0.054.

Readings:
- The complete majorant lowers A₁* by 20–25 % against 271 in the model rows (missing blocks ≈ 3 %, nonlocal BS ≈ 10 %, σ ≈ 8 %).
- **c_N = 7.47 puts the threshold at the modulus level (≈ 0.085) regardless of c_J.** The Reynolds column is then the binding block: only a direct w_R enclosure (254 §4.4) giving c_N ≲ 0.15 keeps U alive.
- At the v29 end, model-twist, **q(0.3) = 1.01: U fails even at 242's guess A₁ = 0.3.**
- M's high-A₁ blow-up in the modulus rows is the slaved a_k (geometric in c_J·A₁): the street itself is not small there.
### 1.4 Z2 and radii room (orbit end, model-twist c_J 0.15/c_N 0.146, BS in)
Z2_v = max_k Z2_k with Z2_0 = Σ_l 2c_N v_l² r_w(2σ/γ₁)/v₀ and Z2_k = Σ_{j} ½c_J(C_j + C_{k−j})v_jv_{k−j}G(γ_k − σ, 2σ)/v_k.
| A₁, weights | σ | q′ | Z2_v | Y_max = (1 − q′)²/(4Z2) |
|---|---|---|---|---|
| 0.3, Perron (unfloored) | 1e-3 | 0.846 | 2.5e3 (row k = 40; row 0 = 4.5) | 2.4e-6 |
| 0.3, floor 0.02 | 5e-4 / 1e-3 | 0.937 / 0.960 | 5.2 / 5.2 | 1.9e-4 / 7.6e-5 |
| 0.3, floor 0.05 | 5e-4 / 1e-3 | 0.891 / 0.944 | 7.3 / 7.4 | 4.1e-4 / 1.0e-4 |
| 0.3 **cancel** (c_N 0.023), floor 0.02 | 5e-4 | 0.756 | 4.3 | **3.4e-3** |
| 0.2, floor 0.02 | 5e-4 | 0.569 | 5.1 | **9.1e-3** |
| R₀ 300, 0.3 twist, floor 0.02 | 1e-3 | 0.715 | 3.9 | 5.2e-3 |
- Y_v is in k = 1 trace units. 271's "Y_v ≲ 1.1e-2" is superseded: the real room at A₁ = 0.3 (model-twist, R₀ 200) is **~1e-4**, well below the one-way defect alone (νφ_xx ≈ 5.5e-3 relative, 271 §7.2).
- **So even where q < 1, Theorem U with a pure majorant does not close at A₁ = 0.3 (R₀ 200, θ = ¼).** It has room at A₁ ≲ 0.2, or at R₀ = 300, or in the cancelling model.

## 3. Nonlocal-in-x Biot–Savart as a perturbation (271 Referee R1)
Setting: the true velocity of ω_k = e^{λ_k(x−R₀)}f_k(x, y) on the strip is u_k = ∇^⊥Δ^{−1}ω_k (plus the field of the core vorticity on x < R₀). The model uses the frozen-x local kernel u_k^{loc} = ∇^⊥(∂_y² + λ_k²)^{−1}·(e^{λ_k x}f)(x, ·), i.e. α_k = √(−λ_k²) (242).

**Lemma NL (REDUCED; proof sketch, constant IND).** Write ψ = e^{λ_k x}g, Δψ = ω. Then (∂_y² + λ_k²)g = f − (2λ_k∂_x g + ∂_x²g). If ‖∂_x f‖ ≤ ϵ_k‖f‖ in H_β, uniformly in x (with the upstream integral bounded as a convolution with the kernel e^{−Re α_k|x−x′|}), then
  ‖u_k − u_k^{loc}‖ ≤ δ_k‖u_k^{loc}‖,  δ_k = 2ϵ_k/|λ_k| + O(ϵ_k²/|λ_k|²),  ϵ_k = μ_k + C_η/x
(μ_k: the envelope growth rate of φ_k, erate; C_η/x: the 1/x prefactor and the η-dilation η∂_η/(2x); C_η = 2 taken, IND).
- Proof sketch: Neumann series in the operator (∂_y² + λ_k²)^{−1}(2λ_k∂_x + ∂_x²), whose relative norm is ≤ 2ϵ_k/|λ_k| on the class. The weight e^{σs}e^{−κ_k s} changes the upstream convolution by ≤ Re α_k/(Re α_k − κ_k − σ) ≤ 1.02 (absorbed in δ_k's O(ϵ²)).
- **Open for CLOSED:** (a) ϵ_k as a proved bound on the ball (it is a property of the solution; the bootstrap is standard but not written); (b) C_η in the H_β norm (η∂_η is unbounded: needs the Gaussian η-tail, 271 §7.4 / 250 §5 — the same OPEN); (c) the core-field term (vorticity on x < R₀) is known data, decays like e^{−Re α_k s}, and enters **Y** (trace defect), not the operator.
Values (R₀ 200): δ₁..₄ = 0.051, 0.022, 0.015, 0.011. R₀ 300: 0.037, 0.015, 0.010, 0.007.

**Where it enters M.**
- Every velocity factor u[h_l] or u[x̄_j] in 𝔈 scales by (1 + δ): coupling blocks × (1 + max(δ_k, δ_l)) (≤ 5 %). The x̄ part (u[x̄_j]'s own nonlocal defect) is a **known** field → Y (Y₁ += δ₁·(street residual), not a Z term).
- The diagonal M_k = u_k·∇Ω̄ becomes M_k^{loc} + M_k^{nl}; M_k^{loc} stays inside 𝔇_k (causal). M_k^{nl} is a **non-causal k ← k block** of size δ_k‖M‖, gain 1/(γ_k − σ): **0.22 (k = 1)**, 0.015 (k = 2), 0.004 (k = 3) at R₀ 200. It is the largest single BS effect.
- Theorem U is a Neumann series in the sup-in-s norm: it never used causality. So the non-causal block is admissible, and q is recomputed with it (§1.3, "+BS" columns). **Causality is used only by 271 §3.3 (Grönwall, "for any A₁"); that statement is now scoped to the model operator.**
- The upstream branch / νφ_xx (224) remain in Y (unchanged, 271 §7.2).

## 4. Theorem U′ (restated with the corrections)
Split harmonics into the core 𝒦 = {0, ±1, …, ±K_c} and the tail 𝒯 (|k| > K_c). Block form 𝕃 = [[𝕃_𝒦, −𝔈_{𝒦𝒯}], [−𝔈_{𝒯𝒦}, 𝔇_𝒯 − 𝔈_{𝒯𝒯}]].
**Theorem U′ (CLOSED as a theorem).** If (i) 𝕃_𝒦 is invertible on X_{v,σ}(𝒦) with ‖𝕃_𝒦^{−1}g‖ ≤ G_core·sup_s‖g(s)‖ (sources) and ‖Φ_𝒦(s, t)‖ ≤ Γ_core (traces), (ii) the tail majorant has Perron root q_T < 1, and (iii) q′ := q_T + G_core·c_in·c_out < 1, where c_in = ‖𝔈_{𝒯𝒦}‖ (per unit s), c_out = the tail→core gain (from M, e.g. M_{K_c,K_c+1}), then 𝕃 is invertible with ‖𝕃^{−1}‖ ≤ max(G_core, ‖𝔇_𝒯^{-1}‖)(1 + …)/(1 − q′). Proof: Schur complement + Theorem U on the tail. ∎
- With the nonlocal BS (§3), 𝕃_𝒦 contains the non-causal M_k^{nl}: the pod march encloses the causal part 𝕃_𝒦^{loc}, and M^{nl}_𝒦 is put in the core's own Neumann step: need G_core·δ‖M‖ < 1 (≈ 0.05·G_core·1.6e-2).
- K_c (271 §4.2, tail271.py) was **not** recomputed; the (1 + δ) factors (≤ 5 %) and σ = 1e-3 move it by at most one step (IND guess, not run). 271 R6's "not found ≤ 199" wording for the modulus row at A₁ 1.63 is adopted.

## 5. Theorem U′ POD enclosure — precise specification
### 5.1 Harmonics and unknowns
- 𝒦 = {0} ∪ {±1, …, ±K_c}, K_c from tail271 at the measured (A₁, c_J): K_c = 1 (A₁ 0.3), 3–4 (0.86), 6–10 (1.63). Negative k carried explicitly (complex-linear system; the conjugate couplings k ← −l are then ordinary blocks). Fix(S) parity classes enforced: odd k on even φ, even k (0 incl.) on odd φ.
- k ≠ 0: ω_k = e^{λ_k s}φ_k/(x√ν), s = x − R₀. Graded unknown ψ_k = e^{(σ−κ_k)s}φ_k/v_k.
- k = 0: φ₀ = ν^{½}xω₀^{ext} (w̃), odd class, P⊥ (flux mode ηe^{−η²/4} removed; δD to the scalar border). ψ₀ = φ₀/v₀, marched in s with dτ = ds/x.
- Weights v from `perron274.py` (floored Perron vector, floor 0.02), σ = 1e-3 (or 5e-4).
### 5.2 Equations (the MODEL operator 𝕃_𝒦^{loc}; linearised about x̄ = x̄_street + w_R)
  ψ′ = B(s)ψ,  B_kk = A_k^{gen}(x) + (σ − κ_k)I  (erate.gen: OU/x, deficit λεG/c, V∂_η, M_k^{loc}, c-division),
  B_kl = −(v_l/v_k)·a_j(s)e^{i(Im λ_j + Im λ_l − Im λ_k)s}·c^{−1}[U[p_j]λ_l + V[p_j]∂_η/√(νx) + λ_j p_j·K_u^l + (p_j′/√(νx))·K_v^l],  j = k − l,
  B_00 = (1/x)P⊥(∂_η² + (η/2)∂_η + 1 + εM)P⊥,  B_0l = (v_l/v₀)·ν^{½}x·[u[x̄₋ₗ]·∇h_l + u[h_l]·∇x̄₋ₗ] (P⊥, 2Re),  B_k0 = u[h₀]·∇x̄_k + u_k[x̄]·∇ω(h₀) rows.
- x̄_street: the 242 march with Ū ∋ w_R from the R = 200 traces (a_j(s), p_j(η) enclosed); w_R from the 254 §4.4 enclosure. Discretisation: Hermite–FD in η, |η| ≤ 14, n = 161 per block (erate's grid), local-α BS kernels K_u^l, K_v^l (frozen x).
### 5.3 Norm and outputs
- Norm: block-max over k of the weighted ℓ² (H_β, β = ⅛ for k ≠ 0; e^{η²/4} for k = 0, polynomial tail beyond 6 — RIG-TODO). The script computes in the stacked weighted ℓ²; block-max ≤ ℓ² ≤ √(2K_c+1)·block-max (convert in Z1′).
- The pod script must output (JSON):
  - **Γ_core = sup_{0≤t≤s≤S_max}‖Φ(s, t)‖** (fundamental solution of ψ′ = Bψ);
  - **G_core = sup_s ∫₀^s‖Φ(s, t)‖dt** (source gain);
  - lognorm profile ℓ(s), its max; S_max chosen with a_j(S_max) < 1e-8 (s ≈ 4000 at γ₁ = 4.75e-3); beyond S_max the diagonal bound ψ decays at κ_k − σ − μ_k (Lemma E) — tail-in-s appended analytically;
  - c_in, c_out at K_c (from perron274 structure) and **Z1′ = q_T + G_core·c_in·c_out** and the nonlocal check G_core·δ‖M‖.
- Two modes: `lognorm` (‖Φ(s,t)‖ ≤ exp∫_t^s ℓ; cheap, pessimistic for non-normal B) and `propagate` (Φ by step exponentials, starts every T_STRIDE steps).
- **RIG-TODO (what separates the pod output from CLOSED):** (1) enclosed x̄ (a_j, p_j) and w_R; (2) εM and flux border in B₀₀ (use wr254's 𝓛_A); (3) coefficient enclosure over each step (sup, not midpoint); (4) interval expm / verified eigen bound of the log-norm (arb or directed rounding + Weyl); (5) η-discretisation remainder (Hermite truncation, OPEN as in 242/250); (6) calibrate script block norms against perron274's e_kl (smoke test: block 1←0 rate 5.6e-4 vs majorant rate ≈ 0.05 — normalisations of ψ₀ differ, must be reconciled before use); (7) k = 0 norm is N0 (sup_τ‖·‖_w) and the data norm is D_w: the skeleton uses sup-ℓ² for both; (8) stride coarse-graining bound for G_core in `propagate`; (9) the non-causal M^{nl} and the BS defect (§3) handled by the Neumann step outside the march.
### 5.4 Script and run commands
`scripts/a271/enclose_u_prime.py` (written; skeleton; env KC N SMAX DS MODE A1 CJ THETA SIGMA TRACE OMEGA D R0 OUT T_STRIDE).
Smoke test (local, done): K_c = 1, n = 161, S_max 1500, ds 20, lognorm: max ℓ = −3.0e-4, Γ_core = 1.0, G_core = 1.1e3 at A₁ 0.3 and 0.86 (identical to 1e-6 — the couplings are ~1e-3 per unit s in the skeleton's normalisation, item (6)). **This is not evidence about Γ_core**: model profile, K_c = 1, a₂ = 0, uncalibrated blocks, and G_core is dominated by the k = 0 row (−1/(2x) decay, which needs the τ-window norm, item 7).
POD:
```
cd /root/cyl/prod/final_proof/scripts/a271
export OMP_NUM_THREADS=16 OMEGA=0.45660 D=1.4557 R0=200 BETA=0.125 SIGMA=1e-3
python3 ../a242/trace242.py <R200.npz> 1.4557 11            # -> trace242_<orbit>.json (A_k, gamma_k)
for KC in 1 3 4 6; do
  KC=$KC N=161 SMAX=4000 DS=5 MODE=lognorm   TRACE=trace242_<orbit>.json OUT=uprime_K${KC}_ln.json  python3 enclose_u_prime.py
  KC=$KC N=161 SMAX=4000 DS=5 MODE=propagate T_STRIDE=20 TRACE=trace242_<orbit>.json OUT=uprime_K${KC}_pr.json python3 enclose_u_prime.py
done
```
Cost: propagate at K_c = 6: N = 13·161 = 2093, 800 steps of expm (≈ 3 s each on 16 threads) + 40 starts × 800 products (2093³ ≈ 9e9 flops) ≈ 3e14 flops — **≈ 30–60 min per K_c on 128 cores**; lognorm mode ≈ 5 min. Run R0=300 likewise.

## 6. Edits applied to 271 (backup `271_UNIFIED_STREET.md.bak_v60`)
1. Header note pointing to 274 as the corrected majorant.
2. Verdict row 3 and §3.2: Theorem U needs no causality; majorant must be complete (274 §1).
3. Verdict row 4/5 and §4.1 table: labelled **model**; c_N = 7.47 rows added; corrected A₁* (274 §1.3) added next to the old values.
4. Verdict row 6 and §1.3(i), §3.3: "invertible for any A₁" scoped to the **model operator** (frozen-x BS, one-way); the true nonlocal BS is not Volterra (274 §3).
5. §3.1 table: missing blocks listed (1←3 via x̄₋₂, 0←l for l ≥ 3, conjugate blocks for all k); 3⁺ lump flagged as superseded.
6. §3.2 Z2: k = 0 row flagged infinite at σ = 0; "Y_v ≲ 1.1e-2" replaced by 274 §1.4 (~1e-4 at A₁ 0.3 twist).
7. §3.4 (σ = 0): reversed — σ > 0 needed for Z2.
8. §4.2 K_c table: modulus A₁ 1.63 entry "not found ≤ 199" (Referee R6).
9. Verdict row 2: "1/γ₂ = 39" clarified (gain used 26.65; 39 is the bound) (Referee R2).
10. §7 item 1: "U′ core enclosure (script `enclose_u_prime.py`, 274 §5)".

## 7. What remains (for CLOSED)
1. A₁, c_J, c_N from the R = 200 orbit (POD), and a **direct w_R enclosure** (c_N; 254 §4.4). With c_N = 7.47 Theorem U needs A₁ < 0.085.
2. U′: run §5.4, then clear RIG-TODO (1)–(9). Γ_core is the decisive number.
3. Lemma NL: ϵ_k on the ball, C_η (needs the η-tail, OPEN), core field into Y.
4. Y_v at the level of Y_max (1e-4 … 9e-3): unchanged list 271 §7.2, and it is now **tighter** than 271 claimed.
5. Every majorant constant is IND (model); no entry of M is enclosed.
No doc other than 274 and 271 (authorised) was edited; new scripts `perron274.py`, `enclose_u_prime.py`.

## Referee (v60, hostile)
Reruns: `perron274.py 0.45660 1.4557` (K = 40, 19 s) and K = 120: all §1.3 c_N = 7.47 rows (0.103/0.094/**0.085**/0.071; 0.083; modulus 0.052), BS diagonal 0.221/0.0145/0.0042, Z2 table (unfloored row-40 2.46e3, Y 2.4e-6; floor 0.02 σ 1e-3: q′ 0.960, Z2 5.19, Y 7.6e-5; cancel 3.4e-3; A₁ 0.2: 9.1e-3) **reproduced to all printed digits**; floored values identical at K = 120.
| # | point | verdict |
|---|---|---|
| R1 | Z2 k = 0 row infinite at σ = 0 | **Correct.** Unit τ-window = x ∈ [X, eX]; ∫S²dτ = ∫x·dx/x = (e−1)X → ∞ for S ~ x^{½}. 271's r_w-based "≈ 1.0" was not a bound. Caveat: the q ~ x^{−3/2}A² scaling is asserted, not derived from a named lemma; state its source. |
| R2 | Floored weights q′ ≈ 0.96, Y room 1e-4 | Arithmetic correct. Floored v is not the Perron vector, but Collatz–Wielandt with any v > 0 is valid, so q′ is legitimate. "Z2 uniform in k" is **numerical only** (K = 40/120); no proof the floored row sums stay bounded as K → ∞ — add the ℓ¹-tail argument (a_k super-geometric) or label IND. Floor 0.1 gives larger q′ than 0.05 — the floor is not optimised; fine but say so. Conclusion "U with pure majorant does not close at A₁ 0.3, R₀ 200" stands (1e-4 ≪ 5.5e-3 one-way defect). |
| R3 | A₁* = 0.085 at c_N 7.47 | Reproduced. Agrees with 277 §1.3 (c_N 7.47 passes nothing evidenced). |
| R4 | **Lemma NL — δ_k = 2ϵ_k/\|λ_k\| is suspect.** The Neumann ratio is ‖(∂_y²+λ_k²)^{−1}‖·\|2λ_k\|ϵ_k (+ϵ² term). On L²(ℝ_y), ‖(∂_y²+λ²)^{−1}‖ = 1/dist(−λ², [0,∞)); with λ_k ≈ −κ_k + ikΩ, −λ² is near the positive axis (Im ≈ 2κ_kkΩ), so the norm is ~1/(2κ_kkΩ), not ~1/\|λ\|². The ratio could then be larger by \|λ\|/(2κ) (~10¹–10² at k = 1). The sketch's "relative norm ≤ 2ϵ/\|λ\|" needs either the H_β weight/Gaussian structure to supply the missing gap, or the relative (u vs u^loc, not u vs f) comparison written out. **Downgrade Lemma NL from REDUCED to OPEN (constant unjustified)**; δ₁ = 0.051 and every "+BS" column are IND at best and may be optimistic. |
| R5 | U′ skeleton couplings ≈ 85–90× smaller than the majorant (1←0: 5.6e-4 vs ≈ 0.05); Γ_core/G_core identical to 1e-6 at A₁ 0.3 and 0.86 | **FLAG (blocking for use).** A₁-independence to 1e-6 means the couplings are effectively inert in the skeleton; a normalisation error of this size would make the POD Γ_core meaningless. RIG-TODO (6) must be done **before** the pod run, not after; add a unit test comparing each script block e_kl to perron274's at one s. |
| R6 | Theorem U′ "CLOSED as a theorem" | Bound written with "(1 + …)"; not a complete statement. Also Γ_core (trace) does not appear in condition (iii). Label: **statement incomplete** until the Schur-complement constant is written explicitly. |
| R7 | 271 edits vs .bak_v60 | Checked: 10 items as listed, bracket-tagged [274]; no other text changed. |
Overall: Θ / far-field inverse **REDUCED** (unchanged) with Lemma NL demoted to OPEN and the U′ skeleton unusable until calibrated.
