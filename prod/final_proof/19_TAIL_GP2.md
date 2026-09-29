# 19 — TAIL WINDOW, second pass: Lemma GP with the weight W, the outer collar, existence, and certified kernels

2026-09-27. This file responds to REFEREE_LOG 2026-09-27c ("14 Lemma GP: ACCEPT-WITH-NOTES as a REDUCTION"). It is x̄-free: C₀, G₀, C_osc^W are symbols for orbit sups. Only this file and three new scripts were written; 14 is unchanged and is superseded where they differ.

New scripts:
- `scripts/tail_gp2_float.py`: float radial majorants and the W-table (§5). About 27 s. INDICATIVE.
- `scripts/tail_gp2_arb.py`: arb upper bounds of P₀, P₁, P₂ uniformly over a c-interval (§4). About 4–10 s per interval.
- `scripts/tail_gp2_cert.py`: certifies q̂(K) for every k ≥ K (§4.3). Short runs were done here; the full runs go on the pod.

## 0. Verdict

| referee gap / task | result | label |
|---|---|---|
| (1) tables without W | Redone with W(z)² = (1+\|z\|)(1+s), c_w = 1, via W(z) ≤ 1 + 1.5\|z\| (§1). K_GP rises by about 5–15% | majorant PROVED; table INDICATIVE |
| (2) outer cut-off at r ≈ 100 | Treated with an **exterior-side** collar in **divergence form**. No ∇ω appears, so the ϖ²/b conflict is gone. The collar coefficient c_Γ is ≈ 4e-3 at δ = 50 (§2). What remains is the collar datum Ξ (exterior vorticity on R₁ < r < R₁+δ, plus the curl of the exterior data there). That is an IFACE-REG input, not a new item | REDUCED (formula PROVED; Ξ OPEN, belongs to List I #4) |
| (3) existence | Written in full (§3): method of continuity on the graph space of L₀, τ ↦ τU. L₁ is invertible, with ‖L₁⁻¹‖ ≤ D(1−q̂)⁻¹. Also: NK needs A = L₁⁻¹ as a bounded operator, not a solution of the true walled problem. The wall and collar commutators go into Z₀ | PROVED |
| (4) float kernels / monotonicity | Monotonicity is **no longer needed**. q̂(K) uses the sup over γ ∈ [0, γ_K], and q̂ is then non-increasing in K by construction (§4.1). The M_i are replaced by the proved majorants P₀ = M₀^W and P₁, P₂ ≥ M₁^W, M₂^W (exact θ-integral, Cauchy–Schwarz), enclosed in arb uniformly on c-intervals | reduction PROVED; enclosures COMPUTED-RIGOROUS at the points run (§4.4); full table on the pod |
| sample certified points (Ω = 0.45, C₀ = 1.5, G₀ = 2.5, C_osc^W = 0.25, W) | q̂(2000) ≤ 0.1544 and q̂(20000) ≤ 0.0437, for all k ≥ K | COMPUTED-RIGOROUS, conditional on the sup values |
| (5) lower K_GP cheaply | (a) Capping the mean remainder at 2C₀ gains < 1%. (b) Treating j = ±1 exactly is **worse** in the ℓ¹_ρ harmonic norm by a factor of about 30–100, because of Bessel spreading (§6). (c) A joint local sup over x₀ is a PROVED formula whose gain needs x̄ fields | INDICATIVE / PROVED formula |
| threshold | K_GP = min{K : q̂(K) ≤ q_t}, with q̂ explicit in (C₀, G₀, C_osc^W, Ω) (§4.3, (GP2-q)). INDICATIVE closed form in §5 | formula PROVED, numbers INDICATIVE |

**Bottom line.**
- Items (1), (3) and (4) are closed. Item (4) is closed as a method; the rigorous table awaits the pod run.
- Item (2) is REDUCED to an IFACE-REG datum with a negligible coefficient.
- The W-thresholds at the INDICATIVE sups are K_GP(q ≤ ½) ≈ 130–270 for C_osc^W ≤ 0.25 and ≈ 490–600 for C_osc^W = 0.5.
- The cheap lowering attempts do not move the threshold. It remains C_osc-Péclet-bound.

---

## 1. Weight W [PROVED]
- W(z)² = (1+|z|)(1+s(z)), with s = |z| − z₁ ∈ [0, 2|z|]. Submultiplicativity with c_w = 1 holds (12 W1; referee-confirmed).
- **Radial majorant:** (1+a)(1+2a) = 1 + 3a + 2a² ≤ (1 + 1.5a)². So W(z) ≤ 1 + 1.5|z| for every direction.
- The frozen drift V = Ū(x₀) points in an arbitrary direction, so the direction-free majorant is exactly what is needed. The kernel quantities are taken with w(ℓ_kζ) := 1 + 1.5ℓ_k|ζ|.
- The data and solution slots of 15: d½ uses sup_D W|ω_k|. Y1's pointwise and flux slots carry W² ≥ W, so feeding them into a W-output bound is free. The Ω-class slot ik·curl m_k (with |k|·sup W|m_k|) is handled via ik∇^⊥K * m, with coefficient P₁*/√(νΩ). This is k-uniform and matches Y1's |k| weight.

## 2. The outer cut-off (referee gap 2) [REDUCED; coefficient PROVED]

**Setup.**
- Use 15's transmission rows [u] = 0, [ω] = 0, [ν∂_nω] = 0 (linear, §2.3 of 15).
- The glued vorticity ω^g (ω on D, curl v on E) satisfies the harmonic-k vorticity row weakly across Γ = {r = R₁}. The exterior row is the curl of the momentum row, so pressure drops out. [ω] = 0 and [ν∂_nω] = 0 remove the single and double layers.
- Take χ(r) = ψ((r − R₁)/δ), with ψ = 1 − (3t² − 2t³) on [0,1]. Then χ = 1 on D, χ = 0 for r ≥ R₁ + δ, |∇χ| ≤ 1.5/δ and |Δχ| ≤ 6/δ² + 1.5/(δR₁).
- Also take the wall cut-off of 14 R3; that part stays with G3.

**Commutator in divergence form.** For ω̃ := χω^g,

  L(ω̃)_k = χ g^g_k + C_k,  C_k = −∇·(2ν ω^g_k ∇χ) + νΔχ ω^g_k + Σ_j (U_j·∇χ) ω^g_{k−j}.

This uses −2ν∇χ·∇ω = −2ν∇·(ω∇χ) + 2νΔχ ω. **No ∇ω appears**, so the b-row, which ϖ² kills near Γ, is never used. C_k is supported in the exterior collar Γ_δ = {R₁ < r < R₁+δ}. Apply GP (§3–4) to ω̃. With Ξ := Σ_k ρ^{|k|}|k|^{1/2} sup_{Γ_δ} W|ω^g_k|, the collar enters as

  d½(ω̃) ≤ (data terms) + q̂(K) d½(ω̃) + c_Γ(K)·Ξ,
  **c_Γ(K) = 2√ν(1.5/δ)P₁*/√(KΩ) + P₀*(ν‖Δχ‖ + 1.5 C_U^{W,Γ}/δ)/(KΩ)**,

where C_U^{W,Γ} := Σ_j ρ^{|j|}(1+√(|j|/K)) sup_{Γ_δ}|U_j|.

- **Numbers (INDICATIVE):** δ = 50, K = 250, Ω = 0.45, P₀* ≈ 2.9, P₁* ≈ 3.3, C_U^{W,Γ} ≈ 1.3 give c_Γ ≈ 3e-3 + 1e-3 ≈ 4e-3.
- **Output:** d½ on D ≤ d½(ω̃), because χ = 1 on D. So all of D is delivered, with no inner-collar circularity. A collar inside D would need a separate bound on D ∩ {χ < 1}, which is circular.
- **Lipschitz domain:** G₀, C₀ and C_osc^W are now sups over B_{R₁+δ} (zero extension in the unit disc). B_{R₁+δ} is convex, so 14 R2 applies verbatim.

**What is OPEN.**
- (i) Ξ, the exterior-side vorticity on Γ_δ. X_ext carries only sup W|v_k|.
- (ii) χ·curl(exterior data) on Γ_δ. This is two derivatives of G_ext; it is finite in sup only if G_ext is Hölder on the collar.
- (iii) The single layer (G·n)δ_Γ from 15 §5.1. GP turns it into a line integral of |K|, which is finite and ∝ ℓ_k/ν; the constant has not been computed.

All three are the collar regularity that IFACE-REG (List I #4) and ARCH-RECON (#2) must supply. They are listed there, not as a new item. In the NK form of §3.3 they are Z₀ entries, not a-priori demands.

## 3. Existence (referee gap 3) [PROVED]

**Spaces.**
- X_K = {(ω_k)_{|k|≥K} : ω_k ∈ L^∞(R²), ‖ω‖_X := Σρ^{|k|}|k|^{1/2} sup W|ω_k| < ∞}.
- Y_K = distributions g_k = f_k + ∇·G_k + ik·curl m_k, with ‖g‖_Y := Σρ^{|k|} inf(sup W|f_k| + sup W|G_k| + |k| sup W|m_k|).
- Both are Banach: X_K is a weighted ℓ¹ of L^∞, and Y_K is a quotient of a Banach space.
- L_τω := ikΩω − νΔω + τ Q_K Σ_j ∇·(U_jω_{k−j}), where Q_K keeps |k|, |k−j| ≥ K, as in 14 R8.

**Step 1 (τ = 0).** L₀ is diagonal with symbol ikΩ + ν|ξ|², and |symbol| ≥ |k|Ω > 0.
- Uniqueness in X_K: 1/symbol is a multiplier on S′, and bounded functions are tempered.
- Existence: ω = K₀-kernel * g, with sup W|ω_k| ≤ P₀*|k|⁻¹Ω⁻¹ sup W|f| + P₁*(ν|k|Ω)^{−1/2} sup W|G| + P₁*|k|^{1/2}(νΩ)^{−1/2} sup W|m|.
- So L₀ : 𝒟 → Y_K is bijective, where 𝒟 := {ω ∈ X_K : L₀ω ∈ Y_K} with the graph norm ‖ω‖_𝒟 := ‖ω‖_X + ‖L₀ω‖_Y. 𝒟 is Banach because L₀ is closed (distributional).

**Step 2 (boundedness).** Put Pω := Q_KΣ∇·(U_jω_{k−j}). Then ‖Pω‖_Y ≤ C_U^W‖ω‖_X with C_U^W := Σρ^{|j|}(1+√(|j|/K)) sup|U_j|, using flux slot and Wiener. So L_τ = L₀ + τP : 𝒟 → Y_K is bounded, uniformly in τ.

**Step 3 (uniform a-priori bound).**
- For ω ∈ 𝒟, the frozen identity (14 §3.1) holds at every x₀. Its hypotheses are ω bounded (W ≥ 1) and ∇K_V ∈ L¹ with exponential decay.
- §4 then gives ‖ω‖_X ≤ D‖L_τω‖_Y + q̂_τ(K)‖ω‖_X, where D := max(P₀*/(ΩK^{1/2}), P₁*/√(νΩ)).
- For τ ≤ 1 the orbit symbols scale to τC₀, τG₀ and τC_osc. γ stays in [0, γ_K], so the same P* apply and q̂_τ ≤ q̂.
- If q̂ < 1: ‖ω‖_X ≤ D(1−q̂)⁻¹‖L_τω‖, and ‖L₀ω‖ ≤ ‖L_τω‖ + C_U^W‖ω‖_X. Hence ‖ω‖_𝒟 ≤ (1 + (1+C_U^W)D/(1−q̂))‖L_τω‖_Y, uniformly in τ.

**Step 4 (method of continuity**, Gilbarg–Trudinger Thm 5.2). L₀ is onto, and the bound in Step 3 is τ-uniform. So L₁ : 𝒟 → Y_K is onto, and it is injective by Step 3. Its inverse satisfies ‖L₁⁻¹‖_{Y→X} ≤ D/(1−q̂). ∎

### 3.3 Role in NK
The tail block of A is taken to be A_tail := L₁⁻¹, applied to the cut-off data. The true walled/collared tail operator differs from L₁ only by the wall commutator (G3, 14 R3) and the collar commutator C_k (§2). Both are finite-rank-in-support, lower-order operators. They enter **Z₀ = ‖I − A DF(x̄)‖** with the coefficients c_Γ (§2) and the G3 ratio ≈ 0.19 (13 §7), times the corresponding interface/wall norms. NK therefore does not need existence for the true tail problem. That existence follows from T-surj together with this Z₀ < 1.

## 4. Kernels without monotonicity (referee gap 4)

### 4.1 Reduction [PROVED]
- Define P_i*(K) as upper bounds of sup_{γ∈[0,γ_K]} of the W-moments at weight parameter ℓ_K, where γ_K = C₀²/(νKΩ) and ℓ_K = √(ν/(KΩ)).
- For k ≥ K: γ_k ≤ γ_K and ℓ_k ≤ ℓ_K, and w is increasing in ℓ. The prefactors 1/(kΩ) and 1/√(νkΩ) are decreasing.
- Hence **q(k) ≤ q̂(K) for every k ≥ K**. Monotonicity of M_i in γ is not used anywhere. The whole infinite tail is certified by a single evaluation at K.

### 4.2 Majorants [PROVED]
Write F = e^{cζ₁}K₀(κ|ζ|), with c = √γ/2 and κ = √(i + c²).
- **θ-integrals in closed form.** (2π)⁻¹∫e^{cr cos θ}dθ = I₀(cr), so M₀^w = P₀ := ∫₀^∞ r I₀(cr)|K₀(κr)|w dr exactly.
- **Gradient.** |∇F|² = e^{2cr cos θ}(A − B cos θ), with A = c²|K₀|² + |κK₁|² and B = 2c Re(K₀·conj(κK₁)).
- **Cauchy–Schwarz in θ** gives (2π)⁻¹∫|∇F|dθ ≤ √(I₀(A I₀ − B I₁)). This defines P₁ ≥ M₁^w and P₂ ≥ M₂^w (with an extra factor r).
- **Loss (float):** 0 at γ = 0, 1.8% at γ = 1, 3.8% at γ = 2.78, 5.5% at γ = 6.25.
- **Cancellation-free form.** A − B = |cK₀ − κK₁|² exactly, so the integrand is written as I₀[|D|² I₀ + B(I₀ − I₁)] with D = cK₀ − κK₁. This avoids the A − B cancellation at large cr.

### 4.3 Certified threshold [formula PROVED]

  **(GP2-q)**  q̂(K) = G₀P₂*(K)/(KΩ) + C_osc^W P₁*(K)/√(νKΩ),   K_GP(q_t) := min{K : q̂(K) ≤ q_t}.

The data constants are D_pt = P₀*/(Ω√K) and D_fl = P₁*/√(νΩ), and ‖L₁⁻¹‖ ≤ max(D_pt, D_fl)/(1 − q̂).

### 4.4 The arb enclosure [COMPUTED-RIGOROUS where run]
`tail_gp2_arb.py` computes upper bounds uniform over c ∈ [c_lo, c_hi]:
- **[0, ε]:** use |K_n(κr)| ≤ K_n(Re κ·r), from K_n(z) = ∫e^{−z cosh t}cosh(nt)dt with Re z > 0. Also rK₁(ar) ≤ 1/a.
- **[ε, R]:** upper Riemann sum over rectangles (r-panel × c-interval).
  - Each factor is bounded by its value at the centre plus the half-widths times derivative majorants.
  - The derivative majorants use scaled real Bessel values K̃_n(a_lo p), which dominate |K̃_n(κr)| on the rectangle because K̃_n is decreasing.
  - Ĩ₀ is decreasing. For Ĩ₁ a Lipschitz bound is used (|Ĩ₁′| ≤ 1.5Ĩ₀, since I₁/I₀ ≤ x/2); no unimodality is claimed.
  - The common factor e^{−(a−c)r} ≤ e^{−d_lo·p} holds because a − c is decreasing in c (d/dc Re κ = c·Re κ/|κ|² < 1).
- **[R, ∞):** I_n ≤ e^{cr}, and K_n(x) ≤ C_R e^{−x}/√x. Here √x·e^x·K₁ is decreasing, and K₀ ≤ √(π/2x)e^{−x}.
- **Arb library defect found and handled.** python-flint 0.9 sometimes returns a finite but useless ball, e.g. real scaled K₀ at x ≈ 53.6 at 128 bits, and complex K₀ at |z| ≈ 61. `_bes` retries at 96–1024 bits and takes the first tight ball. Every ball arb returns is an enclosure, so this is rigorous.

**Runs (this sandbox).** Grid habs = 0.05, dc = 0.02 (coarse); Ω = 0.45, C₀ = 1.5, G₀ = 2.5, C_osc^W = 0.25.

| K | γ_K | P₀* | P₁* | P₂* | q̂_mean | q̂_osc | **q̂(K)** | time |
|---|---|---|---|---|---|---|---|---|
| 2000 | 0.0813 | 2.0735 | 2.9050 | 5.8886 | 0.0164 | 0.1380 | **≤ 0.1544** | 18 s |
| 20000 | 0.0081 | 2.0047 | 2.8050 | 5.4779 | 0.0015 | 0.0421 | **≤ 0.0437** | 5 s |

- Consequence (conditional on the sups): 13's far block closes rigorously from K = 2000, whereas 13 had K* ≈ 3.7e3.
- **Accuracy of the enclosure against float (point checks):**

| quantity | enclosure loss at c = 0.6325 (γ = 1.6), point | at c-width 0.001 | at c-width 0.01 |
|---|---|---|---|
| P₀ | +4% | — | — |
| P₁ | +7% | +8% | — |
| P₂ | +9% | +13% | +60% |

  So the pod run must use dc ≤ 0.001 near c_K.

**POD command** (about 10 s per c-interval; c_K ≈ 0.52 at K = 150):
```
cd final_proof/scripts && for K in 150 200 250 300 400 600; do python3 tail_gp2_cert.py $K 0.45 1.5 2.5 0.25 0.001 0.02; done | tee ../cert/tail_gp2_cert.log
```
Repeat with the actual x̄ sups once List II #8 delivers them. The rows are independent, so they can be run in parallel.

## 5. The W-table [INDICATIVE]
Source: `tail_gp2_float.py` (float, CS-majorant, sup over a 12-point γ-grid in [0, γ_K], w = 1 + 1.5ℓr, G₀ = 2.5).

| Ω | C₀ | C_osc^W | K_GP(q≤½), W | 14 (m=0) | K_GP(q≤1), W |
|---|---|---|---|---|---|
| 0.45 | 1.0 | 0.10 | 131 | 115 | 74 |
| 0.45 | 1.0 | 0.25 | 236 | 214 | 105 |
| 0.45 | 1.0 | 0.50 | 564 | 528 | 192 |
| 0.45 | 1.5 | 0.10 | 163 | 144 | 102 |
| 0.45 | 1.5 | 0.25 | 268 | 242 | 134 |
| 0.45 | 1.5 | 0.50 | 594 | 554 | 220 |
| 0.52 | 1.0 | 0.25 | 205 | 185 | 91 |
| 0.52 | 1.5 | 0.25 | 232 | 209 | 116 |
| 0.52 | 1.5 | 0.50 | 514 | 480 | 191 |

- Relative to 14's m = 0 column, K_GP rises by about 10%: part comes from W, part from the Cauchy–Schwarz majorant.
- Expect a further +10–25% from the arb Riemann/Lipschitz slack at pod resolution.

**Explicit INDICATIVE closed form.** A least-squares fit of the CS majorants on γ ∈ [0, 6.25], within about 8%:
- P₁ ≈ 2.39 + 0.37γ
- P₂ ≈ 4.44 + 2.2γ + 0.85γ²

With γ_K = C₀²/(νKΩ):

  q̂(K) ≈ G₀(4.44 + 2.2γ_K + 0.85γ_K²)/(KΩ) + C_osc^W(2.39 + 0.37γ_K)/√(νKΩ).

Asymptotically, K_GP ≈ (2.39·C_osc^W/(q_osc√(νΩ)))² + O(G₀/(q_tΩ)), where q_osc is the part of the budget q_t left for the oscillating term. At q_osc = ½ this gives ≈ 103·(C_osc^W/0.25)². The G₀ term adds about 100–150 at G₀ = 2.5.

## 6. Trying to lower K_GP [INDICATIVE unless marked]
- **(a) Cap the mean remainder:** |Ū(y) − Ū(x₀)| ≤ min(G₀|z|, 2C₀). This is PROVED, but it only acts for |ζ| > 2C₀/(G₀ℓ_k) ≈ 40–60, where the kernel is e^{−30}-small. Gain < 1% (verified with the float script). Dropped.
- **(b) Treat the j = ±1 oscillating harmonic exactly.**
  - Freeze V(t) = Ū(x₀) + 2Re(U₁(x₀)e^{is}). The frozen solution operator is exact in (x, t). In harmonic space it is conjugation by e^{iξ·p(s)} with |p| = 2|U₁|/Ω, i.e. a Bessel matrix J_n(z), z = 2|U₁||ξ|/Ω, applied twice.
  - At |ξ| ≈ ℓ_k⁻¹, even at ρ = 1, the ℓ¹ harmonic norm (Σ_n|J_n(z)|)² − 1 far exceeds the perturbative 2|U₁|M₁/√(νkΩ):

    | k | \|U₁\| | z | exact cost | perturbative |
    |---|---|---|---|---|
    | 100 | 0.1 | 17 | 32 | 0.44 |
    | 200 | 0.1 | 24 | 43 | 0.31 |
    | 500 | 0.2 | 76 | 126 | 0.40 |

  - So in the ℓ¹_ρ-Wiener X the exact treatment is **worse by about two orders of magnitude**. This confirms 14 R6. It is a heuristic on the multiplier norm at the dominant frequency, not a lower bound for every scheme. A norm that is sup in t (Lagrangian, 13 W3) would be needed, and that changes X.
- **(c) Joint local sup** [formula PROVED; gain needs x̄].
  - Localise the remainder to |z| < ρ_loc. Then
    q(k) ≤ sup_{x₀} (ν|k|Ω)^{−1/2}[ G_loc(x₀)ℓ_k ∫_{|ζ|<ρ_loc/ℓ_k}|∇F_{γ(x₀)}||ζ|w + (2C₀ + 2C_osc(x₀))∫_{|ζ|>ρ_loc/ℓ_k}|∇F|w + C_osc^{loc}(x₀)P₁(γ(x₀)) ],
    with γ(x₀) = |Ū(x₀)|²/(ν|k|Ω), and G_loc and C_osc^{loc} sups over B(x₀, ρ_loc).
  - At ρ_loc = 1 and k ≳ 100 the far integral is below e^{−20}.
  - This gains only if large G, large |Ū| and large U_j do not coincide. That is plausible (G peaks at the wall, U_j in the wake, |Ū| on the shoulders), but it is **not asserted**. It needs x̄ fields (List II #8, as fields rather than scalars).

**Result:** no cheap route below ≈ 130 (C_osc^W ≈ 0.1) or ≈ 240–270 (C_osc^W ≈ 0.25) was found. The threshold is set by C_osc-Péclet: K_GP ∝ (C_osc^W)²/(νΩ).

## 7. Self-referee (adversarial)
- **S1. Is W(z) ≤ 1 + 1.5|z| sufficient?** SM is used as W(x₀) ≤ W(x₀−y)W(y), and only W(x₀−y) enters the kernel. It is majorised radially, so the V-direction is irrelevant. ✓
- **S2. Collar circularity.** An inner collar is circular, so the collar is placed outside D, and Ξ is exterior-side. Ξ is **not** bounded by any seminorm of 15's X. That is stated as OPEN (§2) and routed to IFACE-REG. The coefficient is ≈ 4e-3, so the requirement is weak: any finite Ξ-estimate suffices. **Weakness stands.**
- **S3. Existence proof, domain issue.** L_τ is not bounded from X to Y, because Δ of a bounded function is not in Y. This is fixed by the graph space 𝒟, and P is bounded X → Y through the flux slot. The method of continuity needs a τ-uniform bound on 𝒟, which is supplied in Step 3. ✓
- **S4. Does q̂_τ ≤ q̂ really hold?** For τ < 1, γ ranges over [0, τ²γ_K] ⊂ [0, γ_K], and the P* are sups over [0, γ_K]. ✓ No monotonicity is used.
- **S5. Rigor of the enclosures.** Every inequality in `tail_gp2_arb.py` is listed in §4.4 with its reason. The points I checked by hand:
  - K̃_n decreasing (integral representation);
  - Ĩ₀ decreasing (Ĩ₀′ = Ĩ₁ − Ĩ₀ < 0);
  - I₁ ≤ (x/2)I₀ (termwise series);
  - x^{1/2}e^xK₁ decreasing (ν ≥ ½ integral representation) and K₀ ≤ √(π/2x)e^{−x};
  - d/dc(Re κ − c) < 0 (shown in §4.4);
  - ∫_R^∞ r^p e^{−dr} ≤ R^p e^{−dR}/(d − p/R).

  Two residual risks: (i) python-flint 0.9 correctness, given one observed useless-ball defect, which was handled; (ii) script bugs. The float cross-checks catch gross errors: the arb upper bounds exceed the float values by 4–13% at habs = 0.02 (and by up to about 20% at the coarse habs = 0.05 used in the §4.4 runs), never fall below them, and γ = 0 matches N₀/N₁ from above. An independent re-implementation is advised before final certification.
- **S6. Cauchy–Schwarz loss.** 2–6% on M₁ and M₂. It could be removed by a θ-quadrature with arb, at a cost of about 2D; not worth it at this stage.
- **S7. Head and tail cut-offs.** ε = 1e-6: the head contribution is about 1e-6 (P₁) and about 1e-12 (P₀, P₂). R = 30/(a−c): the tail is about 1e-11. Both are included as upper bounds. ✓
- **S8. Are the numbers overclaimed?** The COMPUTED-RIGOROUS points are rigorous only at the **assumed** sups (C₀ = 1.5, G₀ = 2.5, C_osc^W = 0.25). They become facts about x̄ only after List II #8. The thresholds in §5 are float. ✓ labelled.
- **S9. G₀ and C₀ domain grows to B_{R₁+δ}.** Ū at r ≈ 100–150 is close to e₁ with small gradient, so G₀ and C₀ are not increased in practice. Still, the sup is now over the larger set; List II #8 must be taken over B_{R₁+δ}. Noted.
- **S10. The e-row / G4 (14 §3.3) and the wall G3** are untouched and remain OPEN, exactly as in 14. ✓ not claimed.

**What survived:** §1, §3 and §4.1–4.3 are PROVED. §4.4 is COMPUTED-RIGOROUS at two points. §2 is REDUCED, with a small coefficient and an OPEN collar datum. §6(b) is a negative result (INDICATIVE).

## 8. Ledger lines proposed (for 02; not edited here)
| leaf | status |
|---|---|
| TAIL WINDOW: W-tables | CLOSED (19 §1, §5): K_GP(½) ≈ 130–270 (C_osc^W ≤ 0.25), ≈ 490–600 (0.5), INDICATIVE |
| TAIL WINDOW: monotonicity / float M_i | CLOSED as a method (19 §4.1–4.2, PROVED). arb enclosure script done. Certified q̂(2000) ≤ 0.154 at the assumed sups. POD: `tail_gp2_cert.py` table for K ∈ {150, …, 600} with dc = 0.001 |
| TAIL WINDOW: existence | CLOSED (19 §3, method of continuity; A_tail = L₁⁻¹; ‖L₁⁻¹‖ ≤ D/(1−q̂)) |
| TAIL WINDOW: outer cut-off | REDUCED (19 §2): exterior collar, divergence form, c_Γ ≈ 4e-3. Needs Ξ (exterior collar vorticity), collar data regularity and the single-layer constant → IFACE-REG / ARCH-RECON |
| List II #8 | sups C₀, G₀, C_osc^W over B_{R₁+δ}. Optional: the local fields for 19 §6(c) |
