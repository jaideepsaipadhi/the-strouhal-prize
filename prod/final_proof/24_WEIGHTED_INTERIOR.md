# 24 — ϖ-weighted interior/tail estimates (List I #1) and the interior table under b = ϖ²W|∇ω|, α = ¾ (List I #2)

2026-09-27. x̄-free. Pen-and-paper plus three float scripts, each under 30 s (Appendix A reproduces the collar script). No other file was edited.
Inputs: 02 v5 (binding decisions), REFEREE_LOG 2026-09-27d, 15, 18, 19, 20.
Parameters: ν = 2/65, Ω = 0.45, α = ¾, R₁ = 100, ϖ = min(1, 100 − r), κ_R = 142.4816, W_min(r ≥ 98) ≥ √99.
Constants at α = ¾: C_R,α = 61.10, E_α = 5.657, c_α = 1.237.
Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN. No number in this file is COMPUTED-RIGOROUS.

## 0. Verdict

| item | result | label |
|---|---|---|
| **#1 mechanism.** Data with ϖ² weight (f) are not integrable against any whole-plane or odd-reflected kernel at ω level. Example: −ω″ = t⁻² has no solution with ω(0) = 0, because ω ~ ln t. | The parametrix must be posed at **velocity level**. The velocity datum F (curl F = g) is odd-reflected across r = 100. Collar f is first converted to a flux, G_f = e_r r⁻¹∫_{98.5}^r χf ρdρ, with sup ϖW²\|G_f\| ≤ **1.05** s_f. After that, every collar quantity is a finite **half-plane functional** (§1.3). | PROVED |
| #1 d½, b, e-sup constants in the collar (t = 100 − r ≤ 1) | These use the in-collar weight gain W(x)/W(y)² ≤ W(z)/√99. The **collar is not the binding region.** Collar/interior ratios of the same functional: d½ ≤ 0.21, b ≤ 0.21, e-sup ≤ 0.45. Without the gain the d½ ratio is ≤ 1.62 (§1.4). | formulas PROVED; numbers INDICATIVE |
| #1 e-Hölder in the collar | Given as a formula (a Lipschitz functional of ∇𝔾). Its numeric value is **not evaluated**. | OPEN (numeric) |
| #1 19's L₁⁻¹ | ‖L₁⁻¹‖^ϖ ≤ max(D_pt, D_fl, 1.05·Γ_col)/(1 − q̂^ϖ). At K = 150 and 600 we get Γ_col ≤ 0.14 × the interior D_fl-functional, so q̂^ϖ = q̂ and **K_GP is unchanged** (§1.5). The tail thresholds of 19 stand. | PROVED form; INDICATIVE |
| **#1 R2** (E_α for m) | **Resolved.** Div-free is not needed for the ω rows, since only curl m_ext = curl m on D enters. For the e row, the Leray correction is an explicit gradient. The C¹ extension is the Kelvin–Hestenes Piola form 3P₁m − 2P₂m. Its Hölder constant is **E^m_α = 19.5 ≈ 3.4E_α, not 2E_α** (§1.6). | PROVED form; constant INDICATIVE (elementary) |
| **#2 table** (b weight W, α = ¾) | The main changes: **G→b drops from 1.8e4 to 6.1e3** by the W-sup route, **or to 7.4e2 (s) and 100 ([·])** by the direct-majorant route. **m→b (line by line) is 6.1e3 by W-sup, or ≈ 7.4e2 / 100 by direct majorant**, compared with 20's guess of ≈ 1e4. The **e block at α = ¾ is 4.07e3** (θ* = 0.089). 20's value of 2.6e3 is corrected here, because 20's "Höl←s" entry does not match its own formula (§2.2). | formulas PROVED; numbers INDICATIVE |
| **#2 σ_b** | Lip(σ) = L₀ + L₁/σ with **L₀ = 2κ_R + 16.70 = 301.66** and L₁ = 2(κ_R + 1) = 286.96. The ledger's "18.7" double-counts row 5. min_σ Lip·max(E, σB)² is attained at **σ* = E/B**, with value **L₀E² + L₁BE** (§3). | PROVED |
| **Best ‖A‖ (INDICATIVE)** | **‖A‖ ≈ 4.07e3.** The interior e block at k = 26 is binding: it exceeds the core figure 3.88e3. This excludes the wall layer and the core/List II blocks. | INDICATIVE |
| **Residual target** | **σ* = 3.63, Lip = 380.7, Y-target 1/(2·Lip·‖A‖²) = 7.9e-11** with B = 1.12e3 (b away from the wall). If the near-wall E_α factor on b is realised (B = 6.34e3): σ* = 0.64, Lip = 749, target 4.0e-11. With σ = 1 the target is 5.1e-11. **Keep the working target at 1e-12**: the wall layer and the core are still unknown. | arithmetic PROVED; inputs INDICATIVE |

---

## 1. Item #1: the ϖ-weighted estimate

### 1.1 Why 20 §2.1's sketch ("shrink the balls") is not enough [PROVED]
18's Y1 allows the following blow-up at r = 100, with t := 100 − r:
- f ~ t⁻² (weight ϖ²);
- G ~ t⁻¹ (weight ϖ) and [G] ~ t^{−(1+α)};
- m bounded.

At ω level no bounded kernel can absorb f ~ t⁻²:
- ∫ G_D(x,y) t(y)⁻² dy diverges even for the Dirichlet Green function, since G_D ~ t(y). In 1-D, ∫₀ min(x,y) y⁻² dy = ∞.
- The true solution has ω ~ ln t, so the ω-level Dirichlet problem is ill-posed.

At **velocity** level the problem is fine. Take −u″ = t⁻¹ with u(0) = 0: then u ~ t ln t.

So the ϖ-weighted "local Schauder" of 18(a)/20 §2.1 has to be stated at velocity level. This agrees with design H, whose transmission is velocity-only. Shrinking the balls handles the near field. It does not handle the **thin layer** between x and the wall, where the data are singular but the kernel is not. That layer needs the odd-reflection cancellation below.

### 1.2 Construction [PROVED]
1. **Collar f → flux.** Let χ = 1 on r ≥ 99 and 0 on r ≤ 98.5. Define G_f := e_r r⁻¹∫_{98.5}^r (χf)(ρ, θ)ρ dρ.
   - Then ∇·G_f = χf exactly.
   - ∫_{98.5}^r ϖ⁻² dρ ≤ 1/ϖ(r).
   - W increases along rays, and W(r)²/W(ρ)² ≤ (101/99.5)².
   - Hence **sup ϖW²|G_f| ≤ 1.05 s_f**.
   - G_f has no Hölder control. It is therefore used only in sup-type functionals (d½, e-sup, and the far part of b). The near part of b uses f itself, through ∇𝒢 ∈ L¹.
2. **Velocity datum.** Write the flux data as F := (−G₂, G₁), so that curl F = ∇·G. The Ω-class datum is ik·m.
3. **Parametrix.** A_col: u = 𝔾_k ∗ F_odd and ω = ∇^⊥𝒢_k ∗ F_odd, where F_odd is the odd reflection across r = 100 (Kelvin; in the half-plane model it is exact).
   - What this gets wrong at r = 100, namely u|_{r=100} ≠ 0 and the Kelvin curvature, goes into **Z₀^Γ** under the binding decision (iv).
   - For the drift-free model, the velocity Green function is 𝔾_k = 𝒢_k I − λ⁻¹∇²h with h = (K₀(κr) + ln r)/2π. This is PROVED from ΔS = 𝒢 with S = (ν𝒢 + Φ_L)/λ.
4. **Cancellation lemma.** Let x = (0, t) and y = (τ, t′) in the half-plane model. Then
   - |K(x−y) − K(x−y*)| ≤ min(μ_j(|x−y|) + μ_j(|x−y*|), 2t′·μ_{j+1}(d_y)), with d_y := dist(x, [y, y*]) = √(τ² + (t − t′)₊²);
   - for even kernels (𝔾, and ∇²𝒢 in the drift-free case), additionally ≤ 2t·μ_{j+1}(√(τ² + (t′ − t)₊²)).
   
   Here μ_j(r) := sup_{|z|=r}|∇^j𝒢(z)|. This is direction-free, so it covers every orientation of the collar relative to the drift.
   
   The 2t′ factor cancels the t′⁻¹ data blow-up. Every functional below is therefore finite. That finiteness is PROVED; it is the content of #1.

### 1.3 The functionals [formulas PROVED]
Let gain(y) := 1/√99 if t′ ≤ 2, and 1 otherwise. This comes from W(x)/W(y)² ≤ W(z)/W(y) and W ≥ √99 on r ≥ 98.

- **d½ row** (ϖW|k|^{1/2}|ω|), data G with s = sup ϖW²|G|:
  - Γ_d(t) = |k|^{1/2} min(1,t) ∫_{t′>0} Kdiff₁ · W_b(|z|)·gain / min(1,t′) dy;
  - d½ ≤ sup_t Γ_d · s.
- **b row** (ϖ²W|∇ω|). Let R = min(t,1)/2 and H := [ϖ^{1+α}W²G]_α.
  - The near-ball CZ term uses [G]_{α,B} ≤ (2/t)^{1+α}W_loc⁻²(H + c_ϖ s), with c_ϖ = (3/2)^α(2(1+α) + 0.344) = 5.21.
  - The principal-value term uses |p.v.∫_{B_R}∇²𝒢| ≤ 1/(2ν) + 2πRμ₁(R).
  - The far part is ∫_{|z|>R} Kdiff₂.
  - b ≤ c_H(t)·H + c_s(t)·s, with c_H = gW·t²(2/t)^{1+α}·I_α(R), I_α(R) := 2π∫₀^R μ₂ r^{1+α} dr, and gW = 1.09/√99.
- **e-sup row** (W|k||u|), drift-free model:
  - the same functional as d½ with the kernel |k|𝔾 (majorant |k||𝒢| + Ω⁻¹max(|h″|, |h′/r|)) and output weight ϖ⁰;
  - **it needs sup data only**, with no [G].
- **e-Hölder in the collar.** A Lipschitz functional of the same shape with ∇𝔾 and ∇²𝔾. It needs h⁗, which was not coded. **OPEN numeric.**

### 1.4 Numbers [INDICATIVE: float, polar quadrature about x, 64-direction sup majorant]
Model S is drift-free; model O is the e₁-Oseen model; model V is Oseen with |V| = 1.5 (19's frozen drift).

| model, k | d½: collar max_{t≤1} (gain) | d½: interior (t = 3) | d½: collar, no gain | b: collar c_H / c_s (t≤1) | b: interior c_H / c_s (full plane, §2) | e-sup: collar (t≤1) / interior (t = 3) |
|---|---|---|---|---|---|---|
| S 26 | 2.97 | 23.2 (= 20's N₁^W/√(νΩ), check) | 29.5 | 7.3 / 39 | 35 / 203 | 68.6 / 154 |
| O 26 | 32.9 | 158 (direction-free majorant; 20's exact angular mass gives 32.0) | 269 | 21 / 157 | 100 / 739 | — (OPEN) |
| S 100 | 2.77 | 21.8 | 27.6 | 4.4 / 24.5 | 21 / 134 | 68.7 / 155 |
| O 100 | 6.17 | 45.9 | 61.4 | 9.3 / 49.5 | 44 / 251 | — |
| V 150 (tail) | 7.55 | 55.4 | 75.2 | 10 / 53 | — | — |
| V 600 (tail) | 3.90 | 31.1 | 38.8 | 3.4 / 19 | — | — |

**Reading.**
- With the PROVED in-collar gain, every collar constant is ≤ 0.45 × the interior constant of the same functional. **The ϖ collar costs nothing in ‖A‖.**
- Without the gain, the worst ratio is 1.62 (O26, d½).
- The collar value falls off as t → 0 (for example, Γ_d for S26 is 0.16 at t = 0.003). This is the ϖ weight working.

### 1.5 19's L₁⁻¹ under ϖ [PROVED form; INDICATIVE numbers]
- **Pointwise data in the collar** go through G_f (factor 1.05) into the flux functional.
- **Perturbation terms.**
  - The flux term (U − V)ω lands in ϖW² ≤ (W|U − V|)(ϖW|ω|), exactly as in the interior.
  - The pointwise term u·∇Ω̄ has ϖ² ≤ 1.
  - So q̂^ϖ ≤ max(1, κ_col)·q̂, where κ_col = collar/interior ≤ 0.14 (V150) and ≤ 0.13 (V600).
- **Result:** ‖L₁⁻¹‖^ϖ ≤ max(D_pt, D_fl, 1.05Γ_col)/(1 − q̂), and **K_GP is unchanged.** This replaces the withdrawn 19 §2.
- Without the gain, κ_col ≤ 1.36, and the thresholds move to q̂(K) ≤ q_t/1.36.

### 1.6 R2: extension of the Ω-class datum [PROVED form]
- **(a) Div-free is not needed for d½ and b.** The parametrix uses ω = ik𝒢 ∗ curl(E m), and curl(E m) = curl m on D. Only the e row needs u, and u = K_BS ∗ ω = ik𝒢 ∗ ℙ(E m), where ℙ is the Leray projection. The defect ik𝒢 ∗ ∇Δ⁻¹(∇ζ·m_ext) is a gradient field with |q| ≤ 5·7 sup|m| on 0.8 ≤ ρ ≤ 1. It enlarges m→e (9.5 → ≲ 2e2), which is far below the e-block (INDICATIVE).
- **(b) The C¹ extension.** Let φ₁(y) = y/|y|² and φ₂(y) = y/|y|³, with Piola maps P_i m := det(Dφ_i)Dφ_i⁻¹ m∘φ_i. Define m_ext := ζ(3P₁m − 2P₂m) on ρ ∈ [0.8, 1], with ζ linear from 0 to 1.
  - This equals ∇^⊥ of the Hestenes combination 3ψ∘φ₁ − 2ψ∘φ₂, which is C¹ across ρ = 1. So there is no vortex sheet at the wall. The naive single Kelvin reflection **does** create one: the tangential component of m flips.
  - The Piola factors are |P₁| = ρ⁻² and |P₂| ≤ 2ρ⁻³.
  - The Hölder coefficient is 2·max_ρ ζ(3ρ^{−2(1+α)} + 2(2ρ^{−3})^{1+α}) = **19.5 at α = ¾**, which is 3.4E_α. The s-part is ≈ 190.
  - Computed with ρ₀ = 0.7: 21.4, so 0.8 is near optimal.
- **Effect.** This hits only the m→e Hölder entry and the near-wall [Wm] coefficient of m→b. Neither is binding (see §2.2).

---
## 2. Item #2: the interior table under b = ϖ²W|∇ω| at α = ¾

Interior means r ≤ 99, where ϖ ≡ 1. By §1.4, the collar only lowers these numbers.

The data norms are:
- s_f = sup W²|f|;
- G: s + θ[W²G]_α;
- m: |k|(s_W + θ[Wm]_α).

Row norm = max over data slots. This is because Y1 is a sum over slots and each X slot is read separately.

### 2.1 m → b, line by line [PROVED; numbers INDICATIVE]
1. **Identity.** ∇ω = (ik/ν)·T′[H], where H := m − λ𝒢∗m − ∂₁𝒢∗m (Oseen; drop ∂₁ for 𝓜⁰) and T′ = ∇∇^⊥Δ⁻¹. This comes from νΔ𝒢 = λ𝒢 + ∂₁𝒢 − δ. The factor |k| cancels against the |k| weight of the Y1 m-slot.
2. **Sup of H.** sup W|H| ≤ S₁·s_W, with S₁ := 1 + M₀^W + M₁^W/√(ν|k|Ω). The value is 11.54 at k = 26 and 5.83 at k = 100.
3. **Hölder of H.** [WH]_α ≤ S₁[Wm]_α + 3.42(S₁ − 1)s_W. The weight transfer uses φ_z = W(x)/W(x−z) and |∇φ_z| ≤ 3.42W(z).
4. **W-sup with data weight W** (not W²). The commutator uses J₁′ := sup_x∫_D W(y)⁻¹/(2π|x−y|) dy = **6.26** (new D-integral, float, attained at r = 3 downstream). The bound is
   sup W|T′H| ≤ (½ + J₂ + 1.71J₁′)·sup W|H| + α⁻¹[WH]_α,  with ½ + J₂ + 1.71J₁′ = 12.06.
5. **Result.**
   m→b ≤ ν⁻¹·max{ 12.06S₁ + (3.42/α)(S₁ − 1),  S₁/(αθ) }.
   - k = 26 (𝓜¹): **6.09e3 / (500/θ)**.
   - k = 100: 2.88e3 / (243/θ).
   - k → ∞: 1.33e3 / (119/θ).
   
   With b weight W there is **no κ_R**: data weight W against output weight W. This is F1 settled.
6. **Direct-majorant route** (same kernel ∇²𝒢 as G→b, so the §2.2 numbers apply): **≈ 739 (s) and 100 ([Wm])** at k = 26 (𝓜¹). This is 8× better than W-sup. The W-sup route loses through the upstream D-integrals, which the direct route never uses.

### 2.2 Full table (α = ¾, b weight W). Entries are "s-coefficient / [·]-coefficient" where both appear.

| data → row | formula | k = 26, 𝓜¹ | k = 100, 𝓜¹ | k → ∞ |
|---|---|---|---|---|
| f → d½ | M₀^W/(Ω√\|k\|) | 1.9 | 0.5 | 0 |
| G → d½ = m → d½ | M₁^W/√(νΩ) (sup only; no Hölder is needed) | 32.0 | 23.4 | 20.3 |
| f → e | C_BS·M₀^{W²}/Ω | 149 | 69.9 | 51.1 |
| m → e | M₀^W(1 + 1.71θ)/Ω; Hölder part × E^m-local near the wall (§1.6) | 9.5 + 16θ | 5.0 + 8.6θ | 3.9 + 6.6θ |
| G → e, sup ← s (a) | [(½+J₂+1.71J₁)M₀^{W²} + (8.38M₀^W + 1.71M₀^{W²})/α]/Ω | 171 | 86.5 | 65.4 |
| G → e, sup ← [·] (b′) | M₀^{W²}/(αΩ) | 15.1 | 7.1 | 5.2 |
| G → e, Höl ← s (c) | [C_R,αE_α(2.71 + 8.38) + 1.71(5 + 12c_α + 12J₂″)]M₀^{W²}/Ω | **4.37e4** | 2.05e4 | 1.50e4 |
| G → e, Höl ← [·] (h) | C_R,αE_α·M₀^{W²}/Ω | **3.90e3** | 1.83e3 | 1.34e3 |
| **e block** | max(a + θc, b′/θ + h) at θ* (root of cθ² + (a−h)θ − b′ = 0) | **4.07e3 (θ* = 0.089)** | 1.91e3 (θ* = 0.089) | ≈ 1.4e3 |
| f → b | M₁^W/√(ν\|k\|Ω) | 6.3 | 2.3 | 0 |
| G → b, W-sup route | ν⁻¹[(½+J₂+1.71J₁+1.71/α)S₂ + (6.84/α)(S₂−1)] / ν⁻¹S₂/α, with S₂ = 1 + M₀^{W²} + M₁^{W²}/√(ν\|k\|Ω) | 6.13e3 / 577 | 2.52e3 / 253 | 1.03e3 / 119 |
| **G → b, direct majorant** | 1.75·I_α(½) for [·]; 1.75(3.42·1.75·2^{−¼}I_α(½) + pv) + ∫_{\|z\|>½}μ₂W_b for s | **739 / 100** | 251 / 44 | (→ 𝓜⁰ values, 134 / 21 at k = 100) |
| m → b | §2.1 (W-sup / direct) | 6.09e3 / 500; direct 739 / 100 | 2.88e3 / 243 | 1.33e3 / 119 |

Notes on the table:
- **Check against 20.** At α = ½, 20's printed formula for "G→e Höl←s" gives 1.58e4, not the printed 7.1e3. So 20's e-block (1.52e3; "≈ 2.6e3 at ¾") is **too low**. At α = ¾ the floor is h = 3.9e3, because the e-norm is ≥ h whatever θ is.
- **F2 revisited.** The b row is O(1/ν), as 20 said. The direct-majorant constant, however, is ≈ 23ν⁻¹ (O26), not 20's 550ν⁻¹. 20's crude part was I^{W²} = 18.3 together with W² output. With b weight W, output weight W removes that part.
- **The b row at θ*.** b = max(c_s, c_H/θ*):
  - **1.12e3** (direct, G and m, away from the wall);
  - 6.48e3 (W-sup route).
  - Near the wall (x within ½ of r = 1), the local Hölder term for the reflected data carries up to E_α on c_H. 20's W-sup has the same omission (flag). That gives **up to 6.34e3**. This belongs to the wall item (List I #3) and is **OPEN**.

### 2.3 Interior ‖A‖ blocks [INDICATIVE]
- ‖A_int‖ at k = 26 = max(e = **4.07e3**, d½ = 32, σ_b·b = σ_b·1.12e3 [wall: up to σ_b·6.34e3]).
- For large k it decreases to max(1.4e3, 20.3, σ_b·1.3e2–1.2e3).
- **As a formula in x̄ sups.** The Neumann core q_k(x̄) of 20 §3.5 multiplies the free blocks by (1 − q_k)⁻¹ where q_k < 1, that is, in the tail |k| ≥ K_GP. Below K_GP, the certified core of List II #4 is needed. None of this is changed here.

## 3. The σ_b trade-off [PROVED arithmetic]
- Lip(σ) = L₀ + L₁/σ, with L₀ = 2κ_R + 16.70 = 301.66 and L₁ = 2(κ_R + 1) = 286.96.
  - The b-dependent rows are 4 (2κ_R) and 5 (2).
  - Check: Lip(1) = 588.6 − 2 = 586.6, as in the ledger.
  - The ledger's printed form "2κ_R + 18.7 + 2(κ_R+1)/σ_b" gives 590.6 at σ = 1: it counts row 5 twice. **Correct it to 16.7.**
- ‖A‖(σ) = max(E, σB), where E is the max non-b block and B is the max b block.
- **Minimisation.** For σ ≤ E/B the product Lip·‖A‖² = (L₀ + L₁/σ)E² decreases in σ. For σ ≥ E/B it equals (L₀σ² + L₁σ)B², which increases. So
  **σ* = E/B,  min Lip·‖A‖² = L₀E² + L₁BE,  residual target = 1/(2(L₀E² + L₁BE)).**
- **Current indicative inputs:** E = 4.07e3 (interior e, k = 26, α = ¾).

| B | σ* | Lip | Lip·‖A‖² | target 1/(2Lip‖A‖²) |
|---|---|---|---|---|
| 1.12e3 (direct, away from wall) | **3.63** | **380.7** | 6.31e9 | **7.9e-11** |
| 6.34e3 (near-wall E_α realised) | 0.64 | 748.9 | 1.24e10 | 4.0e-11 |
| σ = 1 (reference) | — | 586.6 | 9.7e9 | 5.1e-11 |

**Best current estimate: ‖A‖ ≈ 4.07e3 and target ≈ 7.9e-11** (range 4.0e-11 to 7.9e-11), both INDICATIVE.

This is **not a certificate.** The wall layer (≈ 8e2 × a Hölder input, 20 §3.2), the core blocks, and the e₀-Hölder θ₀ trade-off (20 §4.3) are all excluded. Any of them can raise E. **Keep the working target at 1e-12.**

## 4. Adversarial self-referee

| # | attack | outcome |
|---|---|---|
| A1 | "The half-plane model is not the circle r = 100." | Curvature is 1/100. The Kelvin Jacobian and W ratio are ≤ 1.02 each (20 §1), so the expected correction is ≤ ×1.04. **Not proved:** a comparison lemma is needed. **OPEN (small).** |
| A2 | "The gain 1/√99 is illegitimate." | It is legitimate: output weight W against data weight W², and W ≥ √99 on r ≥ 98, which covers t′ ≤ 2. Without the gain the collar ratios are ≤ 1.62, and that version is reported too. **Survives.** |
| A3 | "The direction-free Oseen majorant is lossy." | Yes, ×5 against 20's angular mass (158 vs 32). So the O-numbers here are **upper** estimates, and the collar-vs-interior *ratios* are fair. **Survives.** |
| A4 | "Direct b route: the near-ball transfer 1.75·3.42·1.75 is ad hoc." | It is W(x)/W(y)² ≤ W(½) = 1.75 on the ball, Lip(W⁻²) ≤ 3.42/W³, and d^{1−α} ≤ 2^{−¼}. These are crude but upper bounds. **Survives (INDICATIVE).** |
| A5 | "The odd reflection at velocity level makes u ≠ 0 on r = 100." | Yes. This is Z₀^Γ under binding decision (iv), not ‖A‖. **Survives.** |
| A6 | "Is G_f without Hölder enough for b?" | Only the far/thin parts of b use G_f (sup). The near ball uses f itself through ∇𝒢 ∈ L¹, with local mass ≤ the full mass. **Survives.** |
| A7 | "A single θ across rows." | 15 has a single θ_H. θ* = 0.089 is set by the e row, and the b-row c_H/θ at that θ is included. The trade-off with θ₀ (20 §4.3) is unchanged, and with θ₁ = 0.089 it is milder than 20 assumed (0.19). **Survives.** |
| A8 | "The e-block used the 𝓜¹ masses M₀^{W²} in the h-entry." | This matches 20's convention. The 𝓜⁰ value would be 1.84e3. Which model applies at k = 26 is an x̄/architecture choice. **Flag.** |
| A9 | "R2: the Hestenes constants." | Elementary Piola norms; the max over ρ was evaluated on a grid (INDICATIVE, but monotone and easy to make rigorous). **Survives.** |

## 5. What an arb version needs
1. **Kernel majorants μ_j(r)** as monotone enclosures on r-boxes, via acb K₀ and K₁. For Oseen, include e^{ar cosφ − κ′r} with φ in boxes. The sup over φ comes from interval evaluation.
2. **Half-plane functionals Γ_d, c_H, c_s, e-sup** on polar (r, φ) boxes with t′-box lower bounds, a tail bound for r > 60 by exponential decay, and a sup over t ∈ (0, 3] by t-boxes. The functionals are Lipschitz in t away from 0, and as t → 0 they are O(t ln).
3. **D-integrals J₁′, J₁, J₂, J₂″, C_BS, I^W** by box enclosures (List I #6), plus the kernel masses M, N.
4. **The comparison lemma** half-plane ↔ circle (A1).
5. The collar **e-Hölder** functional (needs h⁗).

## 6. Proposed ledger lines (for 02; not edited here)

| leaf | status |
|---|---|
| List I #1 | **REDUCED/CLOSED in form.** Posed at velocity level with odd reflection, collar f → G_f (1.05). Collar ≤ 0.45 × interior (gain). 19's L₁⁻¹ K_GP unchanged. R2 resolved: E^m = 19.5. OPEN: collar e-Hölder numeric, half-plane↔circle lemma, arb (List I #6) |
| List I #2 | **DONE (INDICATIVE).** Table §2.2. e-block 4.07e3 (θ* = 0.089). b row 1.12e3 by the direct route (up to 6.34e3 near the wall). σ* = E/B. Target 7.9e-11 (4.0e-11 worst). 20's e-block corrected upward |
| Ledger fix | the σ-form of Lip is 2κ_R + **16.7** + 2(κ_R+1)/σ_b |

---

## Appendix A — collar script (float; INDICATIVE; ≈ 21 s)
The listing below is the one used for §1.4, kept here because the rules allow only this file. The interior full-plane b numbers come from the same μ_j with far = 2π∫_{½}^{80} rμ₂W_b dr.

```python
import numpy as np
from scipy.special import kve
nu=2/65; Om=0.45; al=0.75
Wb=lambda r: np.sqrt((1+r)*(1+2*r))
def mus(k,drift,rg,nth=64):
    lam=1j*k*Om; a=drift/(2*nu); kap=np.sqrt(lam/nu+a*a+0j); c=1/(2*np.pi*nu)
    th=np.linspace(0,2*np.pi,nth,endpoint=False); I=np.eye(2); e=np.array([1.,0.])
    out=np.zeros((4,len(rg)))
    for i,r in enumerate(rg):
        z=kap*r; K0=kve(0,z); K1=kve(1,z)   # scaled: true = kve*exp(-z)
        H=c*K0; H1=-c*kap*K1; H2=c*kap**2*(K0+K1/z); H3=c*(-kap**3*K1-kap**2*K0/r-2*kap*K1/r**2)
        best=np.zeros(4)
        for t in th:
            n=np.array([np.cos(t),np.sin(t)]); E=abs(np.exp(a*r*n[0]-z))
            dH=H1*n; P=I-np.outer(n,n); d2H=H2*np.outer(n,n)+H1/r*P
            A=H3-3*H2/r+3*H1/r**2; B=H2/r-H1/r**2
            d3H=A*np.einsum('i,j,k',n,n,n)+B*(np.einsum('ij,k',I,n)+np.einsum('ik,j',I,n)+np.einsum('jk,i',I,n))
            g1=a*e*H+dH
            g2=a*a*np.outer(e,e)*H+a*(np.outer(e,dH)+np.outer(dH,e))+d2H
            s2=np.einsum('i,j,k',e,e,dH)+np.einsum('i,j,k',e,dH,e)+np.einsum('i,j,k',dH,e,e)
            s1=np.einsum('i,jk',e,d2H)+np.einsum('j,ik',e,d2H)+np.einsum('k,ij',e,d2H)
            g3=a**3*np.einsum('i,j,k',e,e,e)*H+a*a*s2+a*s1+d3H
            best=np.maximum(best,[E*abs(H),E*np.linalg.norm(g1),E*np.linalg.norm(g2),E*np.linalg.norm(g3)])
        out[:,i]=best
    return out
def velmus(k,r):
    lam=1j*k*Om; kap=np.sqrt(lam/nu); z=kap*r; ez=np.exp(-z)
    K0=kve(0,z)*ez; K1=kve(1,z)*ez; c=1/(2*np.pi*nu)
    H=c*K0; H1=-c*kap*K1
    h1=(-kap*K1+1/r)/(2*np.pi); h2=(kap**2*(K0+K1/z)-1/r**2)/(2*np.pi)
    h3=(-kap**3*K1-kap**2*K0/r-2*kap*K1/r**2+2/r**3)/(2*np.pi)
    return k*abs(H)+np.maximum(abs(h2),abs(h1/r))/Om, k*abs(H1)+(abs(h3)+3*abs(h2/r-h1/r**2))/Om
rg=np.geomspace(1e-7,80,500)
def itp(mu): L=np.log(mu+1e-300); return lambda r: np.exp(np.interp(np.log(np.clip(r,1e-7,80)),np.log(rg),L))*(r<=80)
rr=np.geomspace(1e-7,60,500); ph=np.linspace(0,2*np.pi,721)[:-1]+1e-3
RR,PH=np.meshgrid(rr,ph,indexing='ij'); dA=(np.gradient(rr)*rr)[:,None]*(ph[1]-ph[0])
def F(t,mA,mB,even_x=None,gain=True,exclR=0.0,outw=1):
    tau=RR*np.cos(PH); tp=t+RR*np.sin(PH); ok=tp>0; tp=np.where(ok,tp,1)
    zs=np.hypot(tau,tp+t); ds=np.hypot(tau,np.maximum(t-tp,0))
    K=np.minimum(mA(RR)+mA(zs),2*tp*mB(ds))
    if even_x is not None: K=np.minimum(K,2*t*even_x(np.hypot(tau,np.maximum(tp-t,0))))
    g=np.where(tp<=2,1/np.sqrt(99),1.0) if gain else 1.0
    w=Wb(RR)*g/np.minimum(1,tp)
    return min(1,t)**outw*np.sum(ok*(RR>exclR)*K*w*dA)
tl=[0.003,0.01,0.03,0.1,0.2,0.4,0.7,0.95,1.3,2.0,3.0]
cvar=(1.5**al)*((1+al)*2+0.344)
for (k,dr,lab) in [(26,0,'S26'),(26,1,'O26'),(100,0,'S100'),(100,1,'O100'),(150,1.5,'V150'),(600,1.5,'V600')]:
    M=mus(k,dr,rg); m1,m2,m3=itp(M[1]),itp(M[2]),itp(M[3])
    sk=np.sqrt(k)
    Gd=[sk*F(t,m1,m2) for t in tl]; Gd0=[sk*F(t,m1,m2,gain=False) for t in tl]
    Ia=lambda R: np.trapezoid(2*np.pi*M[2]*rg**(1+al)*(rg<=R),rg)
    bH=[];bS=[]
    for t in tl:
        tt=min(t,1); R=tt/2; gW=1.09/np.sqrt(99)
        cH=gW*tt**2*(2/tt)**(1+al)*Ia(R)
        pv=1/(2*nu)+2*np.pi*R*m1(R)
        far=F(t,m2,m3,exclR=R,outw=2)
        bH.append(cH); bS.append(cvar*cH+gW*tt*pv+far)
    print(f"{lab}: d1/2 (gain) t<=1 max {max(Gd[:8]):.2f}, interior t=3: {Gd[-1]:.2f}; nogain t<=1 max {max(Gd0[:8]):.2f}, t=3 {Gd0[-1]:.2f}")
    print(f"   b: [H] coef max {max(bH):.1f}  s coef max {max(bS):.1f}  (nu^-1={1/nu:.1f});  bS(t)={[round(x,1) for x in bS]}")
    if dr==0:
        V0,V1=velmus(k,rg); v0,v1=itp(V0),itp(V1)
        E=[F(t,v0,v1,even_x=v1,outw=0) for t in tl]; E0=[F(t,v0,v1,even_x=v1,gain=False,outw=0) for t in tl]
        print(f"   e-sup via velocity Green (sup data only): gain {[round(x,1) for x in E]} ; nogain max t<=1 {max(E0[:8]):.1f}")
```
