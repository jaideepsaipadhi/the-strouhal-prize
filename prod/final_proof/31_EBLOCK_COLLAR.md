# 31 — Which mass goes in the e-block (24 A8), and the collar e-Hölder constant with the half-plane-to-circle comparison

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-27g). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. A8: 'Z₀ ≥ 1.09 for every |k| ≤ 31' is FALSE (k = 31: 1.117 at Ω = 0.42, 1.004 at Ω = 0.52). It holds for |k| ≤ 26. The conclusion (𝓜¹ required at k = 26) stands.
> 2. Collar '≤ 1.9e3' and 'ratio ≤ 0.04' are INDICATIVE estimates, not bounds.

2026-09-27. Answers ledger v7 List I #4. x̄-free apart from one far-field fact about x̄ in §1, which is named there.
Inputs: 02 v7, 24 (§1.2–1.4, §2.2, A1, A8), REFEREE_LOG 27e/27f, 20 §1, §3, §3.5, 18 §2.
Parameters: ν = 2/65, Ω ∈ [0.42, 0.52], α = ¾, R₁ = 100, ϖ = min(1, 100 − r). Lip constants from 27: L₀ = 299.667, L₁ = 286.963.
Runs: five float scripts in the sandbox, each ≤ 10 s. The core is listed in Appendix A; the working files are in the session scratchpad, not in this folder.
Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN. **No number in this file is COMPUTED-RIGOROUS.**

## 0. Verdict

| item | result | label |
|---|---|---|
| **A8: which model** | **𝓜¹ (e₁-Oseen).** With 𝓜⁰ on D, Z₀ ≥ 1/√(2ν\|k\|Ω) − ε. That is ≥ 1.09 for every \|k\| ≤ 31 and every Ω ∈ [0.42, 0.52], so NK cannot close at k = 26. For larger k the same term is a pure loss. 24's 𝓜⁰ value (1.84e3) is **inadmissible**. The 𝓜¹ masses M₀^{W²}, M₀^W are the right ones (§1). | PROVED. It needs one x̄ far-field fact (U₀ ≈ e₁ on some ball of radius ≫ ℓ_k upstream), which holds for any x̄ with the right free stream. | **[RC-28: only |k| ≤ 26]**
| **Corrected e-block** | 24 (and 20) evaluated the masses at Ω = 0.45. 20 calls that "the worst end", but the proof range is [0.42, 0.52]. The masses decrease in Ω (5.451 / 5.077 / 4.435 at Ω = 0.42 / 0.45 / 0.52), and so does 1/Ω. So the worst case is **Ω = 0.42**, where **e-block = 4.68e3** (θ* = 0.0893), not 4.07e3 (§1.4). | formula PROVED; masses INDICATIVE (float). Ω-monotonicity INDICATIVE (3 points plus the 23-type argument). |
| **Collar e-Hölder (item 2)** | This is **no longer a CZ quantity**. At velocity level, ∇𝔾 ∈ L¹_loc, so the collar Hölder seminorm of W\|k\|u needs **only the sup datum s** and no [ϖ^{1+α}W²G]_α. A path lemma (§2.2) turns the log-singular gradient functional Γ_∇(t) into E_H = sup_δ (2∫₀^δΓ̂ + δΓ̂(δ))/δ^α. Drift-free model, k = 26, Ω = 0.42: **E_H = 819 (half-plane) / 840 (circle, via the comparison constant)**, plus 111 for the variation of W. The sure upper bound with a far tail counted twice is **≤ 1.29e3**. The 𝓜¹ value scaled by the whole-plane O/S ratio 1.36 is **≈ 1.3e3, and ≤ 1.9e3**. At k = 100 it is 1.9e3 (S). | formulas PROVED; numbers INDICATIVE; the 𝓜¹ collar number is OPEN beyond the ratio scaling |
| **Comparison lemma (A1 of 24)** | Circle functional ≤ **C_cmp · (half-plane functional restricted to \|z\| ≤ 2) + T₂·s**. Here C_cmp = D₂ · 1.0102 · 1.0204 · 1.0051 = **1.080**, where D₂ = 1.0418 is the kernel-distortion factor and the other three are the area, segment and weight factors. The far tail is T₂ = 134. On the actual functionals the ratio is **≤ 1.039** (§3). | geometry PROVED; D₂ and T₂ INDICATIVE (float, with monotonicity checked on the grid) |
| **Is the collar binding?** | Not on the route in current use. The collar E_H is ≲ 1.9e3·s, against the interior CZ entry Höl←s = c = **5.03e4** (𝓜¹, Ω = 0.42). The ratio is ≤ 0.04. | INDICATIVE |
| **Effect on ‖A‖ and the target** | **‖A‖: 4.07e3 → 4.68e3** (Ω correction only). σ* = E/B = 4.18, **Lip(σ*) = 368.3**, **target = 1/(2Lip‖A‖²) = 6.2e-11** (6.1e-11 if B also scales by the Ω factor). The previous figure was 8.0e-11 with Lip 378.7. **The working target stays at 1e-12.** | arithmetic PROVED; inputs INDICATIVE |
| **Side finding (not adopted)** | The same velocity-level route applies in the **interior**. For 𝓜⁰ the whole-plane mass is ∫\|k\|\|∇𝔾\|_F W_b = 278 (k = 26, Ω = 0.42; exact radial quadrature), compared with the CZ entry c ≈ 2.4e4 plus h. It also needs no Hölder datum (h = b′-free). If it is carried to 𝓜¹ and to the r = 1 extension, the e-block would fall to **≈ 1.5e3**, limited by the k → ∞ CZ h-entry. The target would then rise to ≈ 4e-10. | OPEN: needs the 𝓜¹ velocity tensor in rigorous form and the Kelvin extension across r = 1 at sup level |

---

## 1. A8: 𝓜¹ belongs in the e-block

### 1.1 Setting [PROVED]
On D, the linearisation at mode k is DF_k = 𝓜¹_k + B_x̄, with B_x̄ω ∋ ∇·((U₀ − e₁)ω) (20 §3.5).

Suppose A's free/interior part is instead built on 𝓜⁰_k = λ − νΔ. Then DF_k = 𝓜⁰_k + ∂₁ + B_x̄, and

  I − A⁰DF ∋ −(𝓜⁰_k)⁻¹∂₁ − (𝓜⁰_k)⁻¹∇·((U₀ − e₁)·).

### 1.2 Lower bound [PROVED, given the far-field fact]
**Symbol step.** T := (𝓜⁰_k)⁻¹∂₁ is a convolution. Its L^∞→L^∞ norm is the L¹ norm of its kernel, and that is at least the sup of its symbol:

  sup_ξ |ξ₁|/|λ + ν|ξ|²| = 1/√(2ν|λ|),

attained at ν|ξ|² = |λ| with ξ ∥ e₁.

**Localisation step.**
- Take a modulated bump ω_L = e^{iξ*·x}φ((x − x₀)/L), with L ≫ ℓ_k, x₀ upstream at r ≈ 90 (so ϖ = 1), and |ξ*| = √(|λ|/ν).
- There, |∇ ln W| ≤ 0.04, so the weights W and ϖW|k|^{1/2} are constant on the bump up to 1 + O(0.04L).
- **x̄ far-field fact:** |U₀ − e₁| ≤ ε on the bump.
- Then ‖(I − A⁰DF)ω_L‖/‖ω_L‖ ≥ 1/√(2ν|λ|) − ε·‖(𝓜⁰)⁻¹∇·‖ − o(1).

**Numbers.**
- 2ν|k|Ω < 1 ⟺ |k| < 1/(2νΩ), which is 38.7 at Ω = 0.42 and 31.25 at Ω = 0.52.
- At k = 26: 1/√(2ν·26Ω) is 1.22 at Ω = 0.42 and 1.096 at Ω = 0.52.

**Conclusion.** Z₀ > 1 at k = 26 for every Ω in range, so the 𝓜⁰ parametrix is inadmissible there. For |k| > 31 it costs Z₀ ≥ 1/√(2ν|k|Ω) (0.57 at k = 100), with nothing gained. ∎

### 1.3 Remarks
- The wall layer 𝓛_k stays drift-free (20 §3.2). U = 0 at r = 1, and its mismatch goes to Z₀. That is a layer choice, not the free model.
- F1's κ_R form of this loss (20 §3.3) is the Y-norm bookkeeping of the same term. The sharp composite loss is the symbol value above, and it already exceeds 1.
- So 24 A8 is **closed: 𝓜¹**. 24's e-block used 𝓜¹ correctly at Ω = 0.45.

### 1.4 Corrected e-block [formula PROVED; numbers INDICATIVE]
Masses from `cert/int_inv_oseen.py`, run at k = 26 (this reproduces 20's 5.08 at Ω = 0.45):

| Ω | M₀^1 | M₀^W | M₁^W | M₀^{W²} | M₁^{W²} |
|---|---|---|---|---|---|
| 0.42 | 3.785 | 4.504 | 3.881 | **5.451** | 4.524 |
| 0.45 | 3.623 | 4.257 | 3.770 | 5.077 | 4.344 |
| 0.52 | 3.325 | 3.819 | 3.567 | 4.435 | 4.026 |

The entries of 24 §2.2 (a, b′, c, h) all carry the factor 1/Ω. Only a has an M₀^W piece: back-solving 24's a = 171 gives (½ + J₂ + 1.71J₁) = 3.51.

At Ω = 0.42:
- a = [3.51·5.451 + (8.38·4.504 + 1.71·5.451)/0.75]/0.42 = **194.9**;
- b′, c, h scale by (5.451/5.077)(0.45/0.42) = 1.1503, giving **b′ = 17.37, c = 5.03e4, h = 4.49e3**;
- the root of cθ² + (a − h)θ − b′ = 0 is **θ* = 0.0893**;
- **e = b′/θ* + h = 4.68e3.**

Monotonicity in Ω: the masses and 1/Ω both decrease (table). The argument is the same as 23/27's for μ̄: Ω enters only through κ, and κ increases in Ω. That argument is not re-proved here, so it is INDICATIVE. k-monotonicity (20) keeps k = 26 as the worst free k.

---

## 2. Collar e-Hölder constant

### 2.1 Why only sup data are needed [PROVED]
- The e slot is |k|(sup W|u| + θ_H[Wu]_α) with weight ϖ⁰ (18 §2).
- The collar datum is F = (−G₂, G₁) with |F(y)| ≤ s/(ϖ(y)W(y)²), odd-reflected. Collar f enters through G_f with the factor 1.05 (24 §1.2).
- Since curl F = ∇·G, u = 𝔾_k ∗ F_odd exactly (the unsteady Stokes resolvent; 24 §1.2 item 3).
- 𝔾 ~ ln r and ∇𝔾 ~ 1/r are integrable near the origin. So ∇u = ∇𝔾 ∗ F_odd needs no Hölder norm of F.

Near the wall, the cancellation lemma (24 §1.2 item 4) with K = ∇𝔾 gives

  W(x)|k||∇u(x)| ≤ Γ_∇(t)·s,
  Γ_∇(t) = ∫_{t′>0} min(ν₁(|x−y|) + ν₁(|x−y*|), 2t′ν₂(d_y)) · W_b(|x−y|) · gain / min(1, t′) dy,

where ν_j(r) := |k|·‖∇^j𝔾‖_Frobenius on |z| = r. The Frobenius norm is at least the operator norm, so this is conservative. For the drift-free model the Frobenius norm is radial, so ν_j is exact with no direction loss.

For the drift-free model, 𝔾 = 𝒢I − λ⁻¹∇²h. So ∇²𝔾 needs h⁗, where (d/dz)⁴K₀ = K₀ + 2K₁/z + 3K₀/z² + 6K₁/z³, and (ln r)⁗ = −6/r⁴. **This was the missing piece in 24 §1.3.** The radial tensor entries were generated symbolically (Appendix A).

**Behaviour.** Γ_∇(t) ~ A + B ln(1/t) as t → 0, so ∇u is only log-bounded. For example, at k = 26, Ω = 0.42: Γ_∇ = 1186 / 575 / 268 / 84 at t = 1e-4 / 1e-2 / 0.1 / 1. At t = 3 (interior) it is 264. With the log-extrapolation below t = 1e-4, the slope is 132 per e-fold.

### 2.2 Path lemma [PROVED]
Let x, x′ lie in the closed half-plane (or disc) with |x − x′| = δ ≤ 1, and at least one of them in the collar. Let n be the inward normal.

Take the path x → x + δn → x′ + δn → x′. The middle leg lies at height ≥ δ. Each vertical leg covers a height interval of length δ.

Let Γ̂ be the nonincreasing majorant of Γ_∇ on (0, 3]. A nonincreasing function integrated over an interval of length δ is largest when the interval starts at 0. Hence

  |(Wku)(x) − (Wku)(x′)| ≤ s[2∫₀^δΓ̂ + δΓ̂(δ)] + 3δ·‖∇ln W‖_∞,collar·sup W|k||u|,

with ‖∇ ln W‖ ≤ ½(1/(1+r) + 1/√(2r)) ≤ 0.0403 on r ≥ 98. Therefore

  **E_H := [W|k|u]_α,collar / s ≤ sup_{0<δ≤1}(2∫₀^δΓ̂ + δΓ̂(δ))/δ^α + 0.121·e_sup.**

u is C¹ in the open region and continuous up to the wall, because the gradient is log-integrable. So the path integral is legitimate. ∎

### 2.3 Numbers [INDICATIVE]
Drift-free model S, gain on (as in 24; the gain is PROVED there):

| k, Ω | E_H half-plane | E_H circle (§3 factors) | attained at δ | ∫₀¹Γ̂ | Γ̂(1) |
|---|---|---|---|---|---|
| 26, 0.42 | 819 | 840 | 1 | 277 | 264 |
| 100, 0.42 | 1857 | 1900 | 0.01 | 487 | 434 |

- **W-variation term.** 0.121·e_sup. The collar e_sup of 24 (68.6) omits the far tail. The whole-plane velocity-route sup mass is 916 (a log tail from the 1/(λr²) far field of 𝔾). Taking the worse gives **≤ 111**.
- **Model S total at k = 26:** E_H ≤ 840 + 111 = **951**. The sure form, with T₂ = 134 added to Γ̂ (double-counting the tail, ×3 at δ = 1), is **≤ 1.29e3**.
- **Model 𝓜¹ (e₁-Oseen), as required by §1.** The Oseen velocity tensor has no closed form. A 2-D FFT of the Leray-projected symbol (I − ξξᵀ/|ξ|²)/(λ + iξ₁ + ν|ξ|²), with N = 2048 on [−6, 6]², gives the whole-plane ratio O/S of ∫|k||∇𝔾|_F W_b as **1.36** (355/261). On [−12, 12]² it is 1.28.
  - Check: the FFT S value at L = 6 is 261, against the exact radial 220 on r ≤ 6. So the FFT is conservative by about 19%.
  - Scaled: **E_H(𝓜¹, k = 26) ≈ 1.3e3, ≤ 1.9e3.**
  - This is a ratio heuristic, not a collar computation for 𝓜¹, which would need ∇²𝔾^O as well. **OPEN for the arb stage.**
- **k-dependence.** E_H grows about like √k (the ∫|k||∇𝔾| mass is 278 / 448 / 696 / 1173 at k = 26 / 100 / 300 / 1000). For each k, the collar bound is min(velocity route, CZ route). The CZ collar route is ≤ the interior c(k) with the in-collar gain (24 §1.4 pattern). So the collar is never worse than the interior entry c(k) ≥ 1.6e4.

### 2.4 Collar vs interior [INDICATIVE]
- Collar e-Hölder ≲ 1.9e3·s (worst, k ≤ 100, 𝓜¹-scaled).
- Interior CZ e-Hölder: c·s + h·[·] = 5.03e4·s + 4.49e3·[·].
- The ratio is ≤ 0.04, and the collar needs no [·] at all. **The collar does not bind the e-block**, so the e-block stays the interior value, 4.68e3.

---

## 3. Half-plane-to-circle comparison lemma [geometry PROVED; D_j, T₂ INDICATIVE]

**Coordinates.** Put x at radius 100 − t with t ≤ 1, and y at radius ρ = 100 − t′ and angle Δφ from x. Use half-plane coordinates τ := |x|Δφ and t′.

**Reflection.** Use the mass-preserving Kelvin reflection y* = 10⁴y/|y|², with F_odd(y*) := −F(y)/|det Dφ(y)|. Then the reflected contribution is exactly ∫_inside [K(x−y) − K(x−y*)]F(y) dy. This is a parametrix convention; its Z₀^Γ cost is as in 24 A5.

For |x − y| ≤ 2 (so |Δφ| ≤ 0.021 and sinc²(Δφ/2) ≥ 0.99996):

1. **Area.** dy = (ρ/|x|)dτ dt′, and ρ/|x| ≤ 100/99 → factor **1.0102**.
2. **Direct distance.** |x−y|²_c = (t−t′)² + (ρ/|x|)·4|x|²sin²(Δφ/2) ≥ (1 − |t−t′|/99 − 1e-4)·|x−y|²_hp. So d_c ≥ d_hp·√(1 − d_hp/99 − 1e-4).
3. **Reflected distance.** |x − y*|_c ≥ 0.99998·|x − y*|_hp. The radial gap 10⁴/ρ − |x| ≥ t + t′, and the tangential factor 10⁴/(ρ|x|) ≥ 1.
4. **Segment.** |y − y*| = t′(200 − t′)/(100 − t′) ≤ 2t′·**1.0204** for t′ ≤ 2. The distance from x to the radial segment obeys the bound in (2).
5. **Weight.** d_c ≤ 1.0051·d_hp, and W_b(cr) ≤ c·W_b(r) for c ≥ 1 → **1.0051**.
6. **Kernel distortion.** ν₁ and ν₂ are nonincreasing (checked on a 3000-point grid, drift-free), so ν_j(d_c) ≤ ν_j(d_hp√(1 − d_hp/99 − 1e-4)). Over d ≤ 2 the worst ratios are D₁ = 1.0312 and D₂ = 1.0418. On d ≤ ½, where the mass is, D₁ = 1.009.
7. **Far part |z| > 2.** Bounded directly on the circle, using |x − y*| ≥ |x − y| and W(x)/W(y)² ≤ W_b(|x−y|): T₂ = 2·2π∫₂^{200} ν₁W_b r dr = **133.8**. This is k-independent, because only the ln r part of h survives.

**Lemma.** Γ_∇^circle(t) ≤ **1.080**·Γ_∇^{hp, |z|≤2}(t) + 133.8. The same holds with ν₀, ν₁ for the e-sup functional, with D₁ in place of D₂.

**Computed ratio.** Evaluated on the full functionals (script `F(..., cmp=True)`), Γ^circle/Γ^hp ≤ **1.0387** over t ∈ [1e-4, 3] at k = 26 and 100. 24 A1 expected "≤ ×1.04"; that is now confirmed, with the explicit pointwise constant 1.080 as the provable form.

---

## 4. Effect on ‖A‖ and the residual target [arithmetic PROVED; inputs INDICATIVE]

Setup: E = 4.68e3 (e-block, 𝓜¹, Ω = 0.42). B = 1.12e3 (24's b row, direct route, at Ω = 0.45, not rescaled). L₀ = 299.667, L₁ = 286.963.

| case | E | B | σ* = E/B | Lip(σ*) | L₀E² + L₁BE | target |
|---|---|---|---|---|---|---|
| 27f reference (Ω = 0.45) | 4.07e3 | 1.12e3 | 3.63 | 378.7 | 6.27e9 | 7.97e-11 |
| **this file (Ω = 0.42)** | **4.68e3** | 1.12e3 | **4.18** | **368.3** | 8.08e9 | **6.19e-11** |
| B also ×1.07 | 4.68e3 | 1.20e3 | 3.90 | 373.2 | 8.19e9 | 6.11e-11 |
| side route, if proved for 𝓜¹ plus the wall | ≈1.5e3 | 1.12e3 | 1.34 | 514 | 1.16e9 | ≈4.3e-10 |

- **‖A‖ ≈ 4.68e3** (INDICATIVE). This still excludes the wall layer and the core blocks.
- **The working target stays at 1e-12.**

## 5. Adversarial self-referee

| # | attack | outcome |
|---|---|---|
| R1 | "§1.2 is a lower bound on one term, not on Z₀." | The test functions are localised far from the body, where every other term of B_x̄ is O(ε)·bounded and the wall layer is exponentially small. So Z₀ ≥ 1/√(2ν\|λ\|) − O(ε) − o(1). **Survives**, given the far-field fact. |
| R2 | "L^∞ norm ≥ symbol sup needs the weighted norm." | The weights are constant up to 1 + 0.04L on the bump, and L ≫ ℓ_k = 0.05 still allows 0.04L ≪ 1. **Survives.** |
| R3 | "Ω = 0.42 worst: only three points." | Monotone at all three points, and the mechanism is the same as 23/27's certified μ̄. **INDICATIVE**, as labelled. It must be part of the arb stage (List I #5). |
| R4 | "The path lemma uses Γ̂ on (0, 3], but one point may lie at t ≤ 2 and its leg reaches 3." | Γ̂ is defined as the sup over [τ, 3]. For t ≥ 2 the gain drops, which is why Γ jumps to 172–264. That is included. **Survives.** |
| R5 | "The log-extrapolation below t = 1e-4 is not a bound." | ∫₀^{1e-4}Γ̂ contributes < 0.2 to E_H at δ = 1. At the k = 100 maximiser (δ = 0.01) it is < 2%. Rigour needs t-boxes (24 §5 item 2). **INDICATIVE.** |
| R6 | "The Oseen collar is ratio-scaled." | Yes. §0 labels it OPEN beyond the heuristic. The conclusion "collar not binding" has a margin of ×25, so it is robust to that. **Survives as INDICATIVE.** |
| R7 | "Frobenius vs operator norm." | Frobenius is an upper bound. **Survives (conservative).** |
| R8 | "The side route double-counts: e-sup via velocity is 916, not 171." | The side route keeps the CZ sup entries a and b′ and replaces only the Hölder entries c and h. It is not adopted here. **Flag only.** |
| R9 | "The mass-preserving reflection differs from 24's 'odd reflection'." | Both are parametrix conventions, and the difference goes to Z₀^Γ. It must be fixed consistently when Z₀^Γ is computed. **Flag for List II.** |

## 6. Proposed ledger lines (for 02; not edited here)

| leaf | status |
|---|---|
| List I #4 | **CLOSED (form PROVED, numbers INDICATIVE).** A8 → 𝓜¹ (𝓜⁰ gives Z₀ ≥ 1.09 for \|k\| ≤ 31). e-block at the worst endpoint Ω = 0.42 is **4.68e3** (θ* = 0.0893). Collar e-Hölder via the velocity route and the path lemma is s-only: 840 (S, k = 26) and ≈1.3e3 (𝓜¹-scaled), ≤ 0.04 × the interior. Comparison constant 1.080 + T₂ = 134 (computed ratio 1.039). ‖A‖ ≈ 4.68e3, σ* = 4.18, Lip 368.3, **target 6.2e-11**. |
| NEW List I | Velocity-route interior e-Hölder for 𝓜¹ plus the r = 1 extension (potential e-block ≈ 1.5e3). arb of ν_j for 𝓜¹ (FFT → rigorous). Re-run 24's b row at Ω = 0.42. |

## Appendix A — core of the scripts (float; INDICATIVE)

```python
# rad.pkl: sympy derivative tensors of f(sqrt(x^2+y^2)) at (r,0), orders 1..4, in f1..f4, r
def K0d(z):   # d^j/dz^j K0, j = 0..4
    K0=kv(0,z); K1=kv(1,z)
    return [K0,-K1,K0+K1/z,-K1-K0/z-2*K1/z**2,K0+2*K1/z+3*K0/z**2+6*K1/z**3]
# g_j = kap^j K0^(j)/(2 pi nu);  h_j = (kap^j K0^(j) + (ln r)^(j))/(2 pi)
# |k|*|grad^m G|_F with G = g*I - lam^{-1} Hess h, m = 0, 1, 2  (velmu)
# Gamma_grad(t) = half-plane functional F(t, env(nu1), env(nu2)) of 24 App. A (outw = 0, gain on)
# cmp=True: kernels at d*sqrt(1-d/99-1e-4), segment x1.0204, area x1.0102, weight x1.0051
# E_H = max_{delta<=1} (2*int_0^delta Ghat + delta*Ghat(delta))/delta^0.75, Ghat nonincreasing majorant on (0,3]
# Oseen ratio: FFT of i xi_c (delta_ab - xi_a xi_b/|xi|^2)/(lam + i xi_1 + nu|xi|^2), N = 2048, L = 6 and 12
```
