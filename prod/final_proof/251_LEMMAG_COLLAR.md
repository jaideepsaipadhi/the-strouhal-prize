# 251 — Lemma G as a function of (n0·data rows, σ); σ from the street; the collar and the region {r ≥ R₀, x < R₀}

Inputs: 243 (§§1–3 and its Referee R2–R4), 232 (Lemma G, c_ρ, Lemma H, Lemma V), 242 (Lemma E, Lemma S, M′ and Referee R3/R5), 229 (interior a₀^W row, C_u^W = 63).
ν = 2/65, b = 1/(2ν) = 16.25, R₀ = 200, A = 2.19276, D = 1.3635, β = ⅛ (C_{1/8} = 1.5832). W² = (1 + r)(1 + s), s := r − x ≥ 0 (uncapped).
Script: `scripts/a251/collar251.py` (numpy float, **IND**; < 1 min, one thread; run with `OMP_NUM_THREADS=1 python3 collar251.py`).
Units (243 R2 fix): every "N0, N1, M2" below is the **bound** n0·data, n1·data, m2·data from agrp_r8c (λ₀ = 0.98). They are not the true rows.
N1 = 1.63N0 and M2 = 3.97N0 are the gain ratios. σ is **absolute** here. It is not in units of N0.

## 0. Verdict
| item | status | value |
|---|---|---|
| 1a Lemma G and e_α restated as explicit functions of (N0, N1, M2, a, σ), with w_A·∇ω_A included | **CLOSED as formulas** (constants from 243, IND sup over η₀) | e_α = 5.766√(G(3G + H2(σ))); Lemma G = 8.01a + 4.71e + 2.83e_α; large σ: **≈ 93.95√(G·σ)** |
| 1b σ bounded by the street traces A_k(R₀) (Reynolds-stress curl) | **REDUCED**: formula explicit; it inherits Lemma S (IND), Lemma E (IND μ_k, R = 200 POD), the H_β tail (242 §4), and A_k (POD) | **σ_R ≤ 2Σ_{k≥1}1.355·A_k(R₀)²** (x₀ ≥ R₀ + 3), plus the source/NL terms ς_k |
| 1c Consequence: size of Lemma G | **finding** | with σ_R ≈ 2–7 (A₁ ≈ 0.86–1.63) and N0 ≈ 2e-5, sup_{r≥200}\|∇w_A\| ≈ **0.04–0.08 > 1e-2** (232's target). σ dominates. Consistency issue with N0: §1.5 |
| 2a Collar R₀ − ½ ≤ r, x ≤ R₀ + 2.5 (Lemma G balls that straddle r = R₀) | **CLOSED as a lemma** (Hölder splicing); inputs **REDUCED** (one-sided rows) | a, e := max(in, out); e_α ≤ 1.7364(e_α^in + e_α^out) |
| 2b Vorticity on U := {r > R₀, x < R₀}: a 2-D polynomial barrier F = (1+r)^{−p}(1+s)^{−½} | **CLOSED as a lemma**, with conditions on δ = Ū − e₁; the margin constant is **IND** (grid) | p = 0: L F ≥ 1.362e-2·F/(r(1+s)). **\|ω_A\| ≤ (e_∂/√201 + 73.4·Σ_U)(1+s)^{−½}** on U |
| 2c Velocity on U: harmonic part h | **CLOSED as a lemma**, constant **IND** | W\|h\| ≤ **2.77**·max_{r=R₀}W\|h\| |
| 2d Velocity on U: the Biot–Savart part K∗(ω_A1_D) | **OPEN** | ω_A ≲ (1+s)^{−½} is not in L¹, and the wake's ∫\|ω_A\| diverges like √L. It needs the odd-φ (dipole) cancellation that 243 §1.1 used on x ≥ R₀ |
| 2e ∇w_A on U | **REDUCED** to a_U (2d) and Ω_U (2b) | \|∇w_A\| ≤ 5.657a_U + **2095·Ω_U** (+ source terms). There are no similarity rows, so ν⁻¹ acts twice |
| R3 of 242 (M′ upstream) | **side result**: the barrier of 2b applies verbatim to \|ω_k\| (Kato; ikΩ drops) | it replaces the 1-D barrier. The margin is small (×73 amplification) |

## 1. Lemma G and e_α as functions of the rows and σ

### 1.1 The complete source
w_A is the k = 0 remainder. Let Ω̄ = ω_D + ω_A and Ū = e₁ − u_D + w_A. The mean vorticity equation is
  Ū·∇Ω̄ − νΔΩ̄ = g_R,  g_R := −⟨u′·∇ω′⟩_t = −Σ_{k≠0}u_k·∇ω_{−k}.
Written in 243's Oseen form around e₁ − u_D (with ω = ω_A):
  ∂ₓω − νΔω = s,
  s = g_R + g_D + u_D·∇ω_A − w_A·∇ω_D − **w_A·∇ω_A**,  g_D := −(e₁ − u_D)·∇ω_D + νΔω_D (the residual of the deficit profile in the mean operator).
Compared with 243 §2.2, "g_A" = g_R + g_D. The quadratic term −w_A·∇ω_A (243 Referee R4) is now listed.
- Bound: W‖w_A·∇ω_A‖_{B₂} ≤ sup|w_A|·W‖∇ω_A‖_{B₂} ≤ (a/14.18)·G, using W ≥ √201 on x ≥ R₀.
- At N0 = 1e-3 it changes Lemma G by 4e-5 relative. It is **negligible**, but it is now in the formula.

### 1.2 Formulas (x₀ ≥ R₀ + 2.5; coefficients from 243 §2.3; all rows are bounds per unit n0·data)
| symbol | definition |
|---|---|
| a | 0.9438N0 + 0.0124√(N0N1) (+ S_f row) |
| e | 0.4041√(N0N1) |
| G | 0.5308N1 + 0.04701M2 + 0.00811N1 + 0.00658N0 |
| X | 0.04701M2 + 0.00811N1 + 0.00658N0 |
| Lap | 32.5·[X + 0.1549G + 0.0445a + aG/14.18 + **σ**] |
| H2 | Lap + 3G + 9.887N0 |
| **e_α** | **5.766·√(G(3G + H2))** |
| **Lemma G** | **sup W\|∇w_A\|_F ≤ 8.01a + 4.71e + 2.83e_α**; unweighted on r ≥ 200: ÷14.18 |
The σ-dependence is ∂H2/∂σ = 32.5 (the ν⁻¹ of Δω = ν⁻¹(∂ₓω − s)).
For σ ≫ N0: **e_α ≈ 5.766√(32.5Gσ) = 32.87√(Gσ)**, and Lemma G ≈ **93.95√(Gσ)** (the a and e terms are ≈ 10N0).

### 1.3 Table (σ in units of N0 here, only to connect with 243; N1/N0, M2/N0 as stated)
| N1, M2 (per N0) | σ/N0 | G | e_α | **Lemma G (·N0)** |
|---|---|---|---|---|
| 1.63, 3.97 | 0 | 1.072 | 32.6 | 102.3 |
| | 1 | | 47.1 | 143.5 |
| | 10 | | 112.4 | 328.3 |
| | 100 | | 341.8 | 977.5 |
| | 1000 | | 1076.6 | 3057 |
| 3.0, 8.0 | 0 / 1 / 10 / 100 / 1000 | 1.999 | 55.6 / 72.5 / 157.2 / 468.1 / 1470.9 | 168 / 216 / 456 / 1336 / 4174 |

### 1.4 σ_R from the street (k ≠ 0 on x ≥ R₀)
Definition: σ := sup_m W(m)‖g_R + g_D‖_{L²(B₂(m))} ≤ σ_R + σ_D.

**Step 1 (Caccioppoli for ω_k; PROVED).** The equation is ikΩω + Ū·∇ω − νΔω = s_k, with s_k = −u_k·∇Ω̄ − N_k and div Ū = 0.
- Take χ = 1 on B₂, supp χ ⊂ B₃, |∇χ| ≤ 1. Test with χ²ω̄ and take the real part. The ikΩ term drops, and Ū·∇ gives −∫|ω|²χŪ·∇χ.
- Result: ‖∇ω_k‖_{B₂} ≤ C_cac‖ω_k‖_{B₃} + (ν⁻¹‖s_k‖_{B₃}‖ω_k‖_{B₃})^{½}, with **C_cac = 1 + √(1 + U∞/ν) = 7.234** (U∞ = 1 + A/√R₀ + 0.01 = 1.165).

**Step 2 (local L² from the trace; exact change of variables).**
- Setup: A_k(x) = x√ν‖ω_k(x, √(νx)·)‖_{H_β} and H_β = L²(e^{βη²}dη).
- Bound: ‖ω_k‖²_{B₃(m)} ≤ 6√(νx₊)(νx₋²)⁻¹e^{−β(|η₀|−δ₃)₊²}A_k(x)², with x± = x₀ ± 3 and δ₃ = 3/√(νx₋).
- Decay: A_k(x) ≤ A_k(R₀)e^{−γ_k(x−R₀)} (Lemma E, x ≥ R₀; IND μ_k).

**Step 3 (Lemma S; IND).** sup_{B₂}|U_k| ≤ C_βx₋^{−½}A_k.

**Result.** The ± pair gives the factor 2:
  **σ_R ≤ 2Σ_{k≥1}K_σ(x₀)A_k(R₀)²e^{−2γ_k(x₀−3−R₀)} + 2Σ_k ς_k,**
where K_σ := sup_{η₀}W·C_βx₋^{−½}C_cac·(6√(νx₊)/(νx₋²))^{½}e^{−β(|η₀|−δ₃)₊²/2}. The ς_k are the (ν⁻¹‖s_k‖‖ω_k‖)^{½} terms; they are NL/source (242 §5).
| x₀ | R₀ + 3 | 400 | 2000 |
|---|---|---|---|
| K_σ | **1.355** | 0.782 | 0.226 |
Scaling: x^{−¾}. The η-sup is finite because e^{−βη²/2} beats the polynomial W.
Instances (A_k: POD):
- A₁(200) ≈ 0.86 (242 R5's naive transfer of the R = 100 stand-in): σ_R ≈ **2.0**.
- A₁ = 1.63 (the R = 100 value itself): σ_R ≈ **7.2**.
- k ≥ 2 adds less than 1 % (stand-in ratios).
The x₀ ∈ [R₀ + 2.5, R₀ + 3) sliver and the balls that reach U use the street on U. That is 242's common gap (REDUCED/OPEN).
σ_D (g_D local L²) is the same deficit-profile residual that Theorem A's data consumes. Its local-L² form is **not computed (REDUCED)**.

### 1.5 What the numbers say (finding, not a proof)
- Lemma G ≈ 93.95√(1.07·N0·σ_R) (weighted).
  - N0 = 2e-5 (243's residual-size guess), σ_R = 2.0 → 0.62, i.e. **0.044 unweighted** on r ≥ 200.
  - σ_R = 7.2 → 1.17, i.e. **0.083**.
  - Both exceed the ≲ 1e-2 that 232 needs.
  - For 1e-2 one needs N0·σ_R ≲ 2.1e-6.
- **Consistency (major):**
  - g_R is O(A₁²) = O(1) physics. If Theorem A's data includes the exterior Reynolds forcing, then N0 ≥ Γ·(its weighted similarity norm) and N0 is **not** of residual size.
  - If the data excludes it, then w_A as bounded by Theorem A does not solve the true mean equation, and the difference must be carried by another term.
  - Either way, "N0 ~ residual" (243 §3, R6) and "σ free" cannot both hold. Which of the two holds must be decided from agrp_r8c's data definition. **OPEN (bookkeeping).**

## 2. The collar and the region U = {r > R₀, x < R₀}

### 2.1 Collar (Lemma G balls that straddle r = R₀); CLOSED as a lemma
Let z, z′ lie on a ball of radius ≤ ½ that crosses r = R₀. Let p be the crossing point on the segment. Then |z − p|, |p − z′| ≤ |z − z′| ≤ 1, and ω is
continuous across r = R₀ (true solution). Hence
  min(W(z), W(z′))|ω(z) − ω(z′)| ≤ c₁[e_α^in|z − p|^α + e_α^out|p − z′|^α] ≤ **1.7364(e_α^in + e_α^out)|z − z′|^α**,
using min(W(z), W(z′)) ≤ c₁min(W(z), W(p)), with c₁ = c_{ρ=1} = 1.7364 (232). a and e on the ball are ≤ max of the two sides.
Then Lemma G holds on the collar with (a, e, e_α) = (max, max, 1.7364·sum).
Inputs:
- in: a from 229 (truncated C_u^W row), e and e_α (= |ω₀|_{C^α_W}) from ASM §12, both on r ≤ R₀;
- out: the rows on x ≥ R₀ (243, only for x₀ ≥ R₀ + 2.5 for e_α) **and on U**.
So the collar reduces to U plus the strip x ∈ [R₀, R₀ + 2.5], whose B₂ balls reach into U. **REDUCED → U.**

### 2.2 Vorticity on U: 2-D polynomial barrier (Lemma V″); CLOSED as a lemma, margin IND
Let L := Ū·∇ − νΔ, Ū = e₁ + δ, and F := (1 + r)^{−p}(1 + s)^{−½}.
Exact geometry (s = r − x): ∇r·∇s = s/r, |∇s|² = 2s/r, Δr = Δs = 1/r, e₁·∇r = 1 − s/r, e₁·∇s = −s/r, |∂₁s| = s/r, |∂₂s| ≤ √(2s/r).
Therefore
  LF/F ≥ −p(1−s/r)/(1+r) + s/(2r(1+s)) − ν[p(p+1)/(1+r)² + ps/(r(1+r)(1+s)) + (3/2)s/(r(1+s)²) − p/(r(1+r)) − ½/(r(1+s))]
       − |δ₁|[p/(1+r) + s/(2r(1+s))] − |δ₂|[p/(1+r) + √(2s/r)/(2(1+s))].
Conditions: **(C1) sup_U|δ₁| ≤ 0.2; (C2) sup_U r|δ₂| ≤ 1.** Grid min over r ∈ [200, 1e6], s ∈ [0, 2r] (IND):
| p | min r(1+s)·LF/F | amplification 1/m |
|---|---|---|
| **0** | **1.362e-2** (at r = 200, s = 0.005) | **73.4** |
| 0.005 | 7.59e-3 | 131.7 |
| 0.010 | 1.57e-3 | 637 |
| 0.012 | < 0 (**fails**) | — |
- p ≤ ν/2 is forced by the s = 0 line: there only ν/(2r) is positive.
- Exponential profiles e^{−κs} would need an exponentially weighted interface trace (e^{3250} at θ = π). The interior NK ball cannot supply that, so they are **not usable**.
- The (1+s)^{−½} profile matches 1/W, so the trace dominance is automatic.

**Lemma V″.** Assume (C1)–(C2), ω_A → 0 at ∞, and continuity up to ∂U = arc ∪ {x = R₀}. Put e_∂ := max(e_in, e_out), where e_out = 0.4041√(N0N1) is 243's e-row on x ≥ R₀. Then, on U,
  **|ω_A| ≤ [e_∂(1+R₀)^{−½} + 73.4·Σ_U](1 + s)^{−½},  Σ_U := sup_U r(1+s)^{3/2}|s_A|,**  with s_A := L_Ūω_A = g_R + g_D.
Proof:
- On ∂U, |ω_A| ≤ e_∂/W ≤ e_∂(1+R₀)^{−½}(1+s)^{−½}.
- L(K F) ≥ K·1.362e-2F/(r(1+s)) ≥ |s_A| for K ≥ 73.4Σ_U.
- Comparison: ±ω_A − KF ≤ 0 on ∂U and → ≤ 0 at ∞. ∎

Checks:
- (C2) holds for the Oseenlet part: transverse wake ≤ 0.165/x, potential ≤ D/(2πr) = 0.217/r, total ≤ 0.38/r.
- It needs r|w_{A,2}| ≤ 0.6 on U, which is an a priori row (bootstrap inside the NK ball). **REDUCED.**
- (C1): A/√R₀ = 0.155 + |w_A|.

Σ_U:
- g_R on U is the street on U. The vorticity part is by M′ with this barrier; the velocity part is by 242's common gap (OPEN).
- g_D on U is the Oseenlet residual. It is explicit, but not computed here (REDUCED).
- Worst region: the corner (x ≈ R₀, s ≲ 1), where the wake crosses x = R₀.

Consequence: **Ω_U := sup_U|ω_A| ≤ e_∂/14.18 + 73.4Σ_U.** This is unweighted and non-decaying in r. It suffices for local rows, but not for Biot–Savart.

### 2.3 Velocity on U
- **Harmonic part (CLOSED as a lemma; constant IND).**
  - Decomposition: w_A = h + K∗(ω_A1_D), with h curl- and div-free in D = {r > R₀} and decaying.
  - h̄ = f(z) = Σ_{n≥1}a_nz^{−n}, so zf is bounded and analytic in D. The exterior Poisson majorant gives |h(z)| ≤ (R₀/r)∫P(z,θ)|h(R₀,θ)|dθ.
  - With |h|_∂ ≤ h_∂/W(R₀,θ): **sup_U W|h| ≤ K_P·h_∂, K_P = 2.766** (grid over U; the sup is the upstream limit r → ∞, φ = π).
  - h_∂ ≤ sup_{r=R₀}W|w_A| + sup_{r=R₀}W|K∗(ω_A1_D)|, where the first term is the interior a₀^W row (229) on the circle.
- **Biot–Savart part: OPEN.**
  - U-vorticity (1+s)^{−½} is not integrable.
  - On x ≥ R₀, ∫|ω_A|dy ~ x^{−½} gives ∫∫ = ∞ (√L). So the rearrangement bound √(‖ω‖₁‖ω‖∞/π) (Lemma V) is infinite.
  - What is needed is 243 §1.1's cancellation (φ odd ⇒ f = ∫_η^∞φ bounded) extended to the far field of the x ≥ R₀ column as seen from U (dipole-order ~ r^{−1}, conditional on A1 flux bordering), plus the near-field of U's own vorticity.
  - Not written.
- **a_U := sup_U|w_A| is OPEN.**

### 2.4 ∇w_A on U (REDUCED to a_U, Ω_U)
Lemma G, unweighted, ρ = ½: |∇w|_F ≤ 5.657a_U + 3.536Ω_U + 2.0e_α^U.
e_α^U is built from local rows. Similarity rows do not exist on U.
- ‖ω‖_{B₃} ≤ 3√πΩ_U.
- Step 1: ‖∇ω‖_{B₂} ≤ 7.234‖ω‖_{B₃} + (‖s_A‖‖ω‖/ν)^{½}.
- Δω = ν⁻¹(Ū·∇ω − s_A) with |Ū| ≤ 1.165.
- H² with ζ, then Ladyzhenskaya, then Morrey (243 §2.1–2.2, unweighted: 4.8428·2^{−¼} = 4.072).
| per unit Ω_U (s_A = 0) | G_U 38.47 | Lap_U 1456.5 | H2_U 1598.5 | **e_α^U 1046** |
**|∇w_A| ≤ 5.657a_U + 2095·Ω_U** (+ source terms: 2117 and 2166 at ‖s_A‖_{B₃} = 1e-3 and 1e-2 absolute).
Reading:
- With Ω_U ≈ e_∂/14.18, the U-gradient is ≈ 148·e_∂.
- The gain is poor because U has no ∂ₓ-similarity structure, so ν⁻¹ enters once in Caccioppoli (√(U∞/ν)) and once in Δω.
- A sharper route would be a direct Oseen Schauder estimate on U, where the upstream vorticity is physically e^{−b s}-small. But that smallness is not certifiable from a uniform NK ball (§2.2).

## 3. Status summary
| item | status | key numbers |
|---|---|---|
| Lemma G(σ), e_α(σ), with w_A·∇ω_A | **CLOSED (formula)**; inputs REDUCED (N1, M2 second level, Γ₁) | 102.3 + … ≈ 93.95√(Gσ) for large σ |
| σ_R from the street | **REDUCED** (Lemma S/E IND, A_k POD, H_β tail) | σ_R ≤ 2Σ1.355A_k² (≈ 2–7) |
| Size check | **finding** | ∇w_A ≈ 0.04–0.08 unweighted (target 1e-2); N0-vs-σ bookkeeping **OPEN** |
| Collar | **CLOSED (lemma)**, inputs REDUCED to U | e_α ≤ 1.7364(e_α^in + e_α^out) |
| ω_A on U | **CLOSED (lemma)** under (C1)–(C2); margin IND; Σ_U REDUCED | Ω_U ≤ e_∂/14.18 + 73.4Σ_U |
| h on U | **CLOSED (lemma)**, K_P IND | W\|h\| ≤ 2.77h_∂ |
| K∗(ω_A1_D) on U, hence a_U | **OPEN** | needs the dipole cancellation |
| ∇w_A on U | **REDUCED** (to a_U, Ω_U) | ≤ 5.657a_U + 2095Ω_U |
POD items:
- A_k(200) and γ_k from trace242.py on the R = 200 orbit (242 §7 command). With these, σ_R is a number.
- g_D local-L² and Σ_U: an Oseenlet quadrature script. It is light, but not written.
No doc other than this one was edited. Script: scripts/a251/collar251.py.

## Referee 250/251/252
Hostile pass, Sept 30. Checks are by hand and with one-line floats (IND). This section is appended identically to 250, 251 and 252.

**250**
| item | verdict |
|---|---|
| R1 Kato, complex case | **Agree, CLOSED.** Re(ω̄·iΩkω) = 0. The identity Re(ω̄Lω)/\|ω\| = L\|ω\| + ν\|∇ω\|²_⊥/\|ω\| has the correct sign. |
| R2 Lemma M″ | **Agree as a lemma.** g − κ⁻¹g′ = σ, ∫g = ∫σ, and LB ≥ σ each check. B depends on x only, so Ū·∇B = Ū_xB′. No sign on Ū_y is needed. **The hypothesis inf_D Ū_x ≥ 0.834 is not "IND via the w_A row".** It needs sup_D\|w_A\| ≤ ~0.011 on ALL of D, including U = {r>R₀, x<R₀}. 251 §2.3 marks a_U = sup_U\|w_A\| **OPEN**. So M″'s hypothesis is REDUCED to an OPEN item. Downgrade row 2 to "CLOSED as a lemma; hypothesis OPEN on U". |
| R3 Prop U | Agree, conditional as stated. |
| R4 Negative finding §5 | **The reason given is wrong.** It bounds w·∇d by \|w\|·\|∇d\| and so loses the sign of w₁. Exactly: −w·∇d = w₁t − w₂y/r with t = d/r and \|y/r\| ≤ √(2t). The bracket is therefore ≥ (a − \|w₁\|)t − \|w₂\|√(2t) + ν/r. The condition becomes **r·w₂² ≤ 2ν(a − sup\|w₁\|)**, not \|w\|²r ≤ 2aν. In the wake, w₁ ≈ −ε (0.155) and r\|w₂\| ≲ 0.38 (Oseen; 251 C2). At β′ = 8, a = 0.508 and the right side is 2.1e-2. The left side is 7.2e-4 (Oseen) and 4.8e-3 (with 251's bootstrap r\|w_{A,2}\| ≤ 0.6). **The drift does NOT obstruct the global e^{−β′(r−x)} barrier.** That barrier would give \|ω\|² ≲ e^{−β′νη²} with β′ν = 0.246 > β_H = ⅛, which is the Gaussian η-decay that §6 calls unreachable. The **real** obstruction is the one in 251 §2.2: the data on r = R must satisfy \|ω\| ≤ Ce^{−β′(R−x)}, i.e. e^{−β′·2R} at θ = π, and the NK ball cannot certify that. Rewrite §5 and §6 accordingly. Row 5 becomes "NEGATIVE for the stated reason: retracted. Obstruction = boundary trace (OPEN)." A trace-localised variant (exponential barrier on a wake sector, with the polynomial barrier of 251 outside) is worth one line. It is not done. |
| R5 k=1 factor | Numbers reproduce: 2.832/0.834 = 3.396, +0.085 gives **3.48**, and 1.112/0.834 + 0.085 gives **1.42**. The finding that "0.27" in 242 is inconsistent stands. |

**251**
| item | verdict |
|---|---|
| R6 Constant | 2.83·5.766·√32.5 = **93.03**, not 93.95 (a 1% slip). Both instances still reproduce: **0.043 / 0.082**. |
| R7 C_cac = 7.234 | Reproduces. Agree (PROVED modulo the standard absorption). |
| R8 BOOKKEEPING (§1.5): **ANSWERED.** | Group A's k=0 data include the Reynolds forcing. A_ROUND4 l.1093 has (Y_A) with g = Σω_{−j}u_j^⊥ and q = Σu_j·∇ω_{−j}, and "row G_k must be added". ROUTE_B_MATH l.7 (Lemma A) and B_ROUTE l.20 say "k=0 block fed only by the Reynolds stress". ASM_T2REG l.81 confirms reading G (F_ext = Reynolds stress in ‖F‖_Y). **So the first alternative holds: N0 ≥ Γ·‖q‖, which is O(A₁²), NOT residual-sized.** Consequences: (i) 243 §3 / R6 "N0 ~ 2e-5" is **withdrawn**. (ii) σ_R is not double-counted: it enters H2 as the local source, while N0 enters through the similarity rows. **But both are now O(A₁²).** Lemma G ≈ 93√(G·σ) then scales like A₁², not √(residual·A₁²). (iii) The 232 target ∇w_A ≲ 1e-2 on r ≥ 200 is **not reachable by this route**, unless it is split as w_A = w_R (explicit Reynolds response, computed/quadrature) + w_res (residual-sized). **Recommendation:** subtract an explicit Oseen response to −curl⟨u′·∇u′⟩ built from x̄ and put only the remainder in Theorem A. This is the same structure as the Oseenlet split. **Status: OPEN → REDUCED to the split.** |
| R9 Collar splice | Agree, CLOSED as a lemma. It needs the one-sided rows on U, which are OPEN. |
| R10 Barrier on U (p ≤ ν/2) | The s = 0 line check holds: only ν/(2r)·(something) survives, and p = 0.012 fails in the table, consistent with ν/2 = 0.0154 minus the drift terms. The grid is IND; the minimum at s = 0.005 needs an s ∈ [0, 5e-3] refinement. The script's s-grid starts at 0, so this is covered. Agree, CLOSED (lemma), margin IND. |
| R11 K∗(ω_A1_D) on U | Agree, OPEN. |

**252**
| item | verdict |
|---|---|
| R12 Inventory | Verified: 00_THEOREM l.26 is indicative only; FF_ST/FF_DRAG at gal_checks l.38/533; run_gal.sh l.71 = 0.1375–0.1403 / 1.34–1.40. The ledger l.869 misattribution stands. |
| R13 Prize | Agree: no St range is required, and (e) is a branch check only. |
| R14 Domain direction (§2c point 2) | **Contradicted by the repo's own FreeFEM data.** The finite-domain FreeFEM gives St 0.1394–0.1397 / C_d 1.362–1.367 (gal_checks). The large-domain FreeFEM gives 0.1442 / 1.4645. The larger domain gives larger St and C_d there too, the same direction as R=100→200. Point 2 is therefore not evidence for resolution over domain. Remove it or reverse it. The pair is still confounded (point 3 stands). |
| R15 Confounding | Agree. The degree-14 run shows that degree moves St by only 4e-4. It fixes the element count at 19 on [1,200], so wake element length stays ~2× that of R=100. **It does not address element density.** POD test (i) is the right one. |
| R16 Window | Agree: [0.135, 0.150] / [1.30, 1.50], tol 0, plus an INFO row. |
| R17 Side flag D | **CONFIRMED, and sharper.** agrp_r8c l.41 uses `arb(_D)`, a point value, not an interval. 1.3635 is the **small-domain FreeFEM drag** (window 1.362–1.367). All orbits give 1.391–1.456 (+2–7%). A = D/√(4πν) scales linearly. Every group-A constant is at the wrong D and is not enclosure-valid. **Required:** set PPL_D to the certified interval [D̄ ± r_D], run as an arb ball, and re-run agrp_*. **OPEN (blocking for group-A numbers).** |
