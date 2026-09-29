# 20 — Interior inverse-side constants: weighted/walled C_R,α, k≠0 model inverse into (e, d½, b), and the Hölder bound for ω₀

2026-09-27. Answers v4 List I #3. Everything here is x̄-free except where a formula names an x̄ sup. The work is pen-and-paper. Two float quadrature scripts were run (under 30 s each):
- `cert/int_inv_consts.py`: weighted Stokes-resolvent masses and the D-integrals J₁, J₂, C_BS, I^W, I^{W,1}. A separate snippet gave I^{W²}.
- `cert/int_inv_oseen.py`: weighted Oseen-resolvent masses. As a check, it reproduces 13 §6's M₀(γ = 2.78) = 3.624.

All numbers are float and therefore **INDICATIVE** unless labelled otherwise. The formulas are **PROVED** unless labelled otherwise.

Parameters: ν = 2/65, Ω = 0.45 (the worst end of the range, because the kernels are largest there), R₁ = 100, D = {1 ≤ r ≤ 100}, W² = (1+|x|)(1+s).

Seminorms are those of 15 §2. Where a Hölder part appears, the norm is |F|_{C^α_w} = sup|wF| + θ[wF]_α, with pairs taken over |x−y| ≤ 1.

## 0. Verdict

| item | status |
|---|---|
| **Design (§1).** The interior inverse is a *parametrix*, A_int = restriction ∘ (whole-plane resolvent ∘ reflection extension) + wall layer. Whatever it does not invert exactly goes into Z₀. This removes 15 §5.1's single-layer datum. | PROVED (design) |
| **(1) Weighted C_R,α (§2).** Explicit sup and Hölder bounds for W·T and W·K_BS, including the commutator [W, T]. The wall and the outer collar are handled by Kelvin-reflection extension (constant E_α = 2·4^α). Formulas are for general α. | PROVED formulas; D-integrals INDICATIVE |
| (1′) ϖ_k collar | **NOT NEEDED** for the free part, because reflection across r = 100 has Lipschitz constant ≤ 1.02. The collar cost moves to the transmission Z₀ (x̄/architecture, OPEN). |
| **(2) k≠0 model inverse into (e, d½, b) (§3).** Full table: data slots (f, G, m) × rows, for the drift-free and the e₁-Oseen models, with explicit k-dependence. | PROVED formulas; numbers INDICATIVE |
| (2′) Wall-layer contribution | PROVED in form, through 16 §5 and §3.4. The numeric trace constant is OPEN. |
| (2″) What needs x̄ (§3.5) | Isolated as q_k(x̄) formulas in C_{U−e₁} := sup W\|U₀−e₁\| and C_U^W. |
| **FINDING F1 (§3.3).** The Ω-class slot (weight W) → b row (weight W²) costs κ_R = 142. | PROVED. **15's unified norm needs a re-weight.** Options with costs are in §3.3. |
| **FINDING F2 (§3.4).** The b row fed by flux data is O(1/ν) *intrinsically*: ≈ 4.7e3 (drift-free) to 1.8e4 (Oseen, k = 26). This is the largest interior block. | PROVED order; constants crude |
| **FINDING F3 (§3.2).** 16 §5.2 needs α > ½ (Bernstein B_α), but 15 uses α = ½. | Constants given at α = ½ and α = ¾ |
| **(3) Hölder bound for ω₀ (§4).** Localised at the Péclet-¼ scale ρ = ν/(4C_U): [Wω₀]_α ≤ 35.6·‖g₀‖_{Y0} + 168·e₀^sup (α = ½, C_U = 1.5). The naive 1/ν log-Lipschitz bound is (C_U/ν)^α-improved. | PROVED interior form; the wall strip is OPEN (form given) |
| New trade-off (§4.3) | e₀'s θ₀ against row 3's Lip coefficient θ₁/θ₀. It is not free. |

**Bottom line.**
- The x̄-free interior blocks are explicit.
- The e and d½ blocks are O(10¹–10³).
- The b-from-flux block, O(10³–10⁴), and the e₀-Hölder block (∝ C₀^sup) are large enough that the 15 target ‖A‖ = 3.82e3 is **optimistic**.
- Rescaling b by σ_b (§3.4) moves the cost into Lip. That is the cheapest repair on the table.

---

## 1. Design: A_int is a parametrix [PROVED]

NK needs only some bounded A with Z₀ = ‖I − A·DF(x̄)‖ < 1. So for each k define

  A_k^{int} g := [ 𝒢_k ∗ (E g) + 𝓛_k(slip of 𝒢_k ∗ E g) ] restricted to D.

The pieces are:
- **E** is the Kelvin-reflection extension of each data slot (f, G, m).
  - Across r = 1 it uses y ↦ y/|y|², cut off linearly to 0 at r = ½.
  - Across r = 100 it uses y ↦ 10⁴y/|y|², cut off to 0 at r = 102.
- **𝒢_k** is the whole-plane resolvent, either (λ − νΔ)⁻¹ or (λ + ∂₁ − νΔ)⁻¹ with λ = ikΩ.
- **𝓛_k** is the exact disc no-slip layer of 16 §5.1.

What this buys:
1. The sharp cut 1_D G never occurs, so 15 §5.1's single layer (G·n)δ_Γ never arises.
2. Hölder data stay Hölder across r = 1 and r = 100, which the Calderón–Zygmund bounds need.
3. The outer collar weight ϖ_k is not needed for the constants of A. What A gets wrong at r = 100 (it is not the true interior Dirichlet/transmission solution) is a term of Z₀, not of ‖A‖.

**Extension lemma [PROVED].** Let H be a function on {r ≥ 1} with local Hölder seminorm [H]_α and sup s. Then the global quotient of EH satisfies

  H_glob(EH) ≤ 2(4^α[H]_α + 2s),  so max(H_glob, 2s) ≤ E_α([H]_α + s),  E_α := 2·4^α (4 at α = ½, 5.66 at α = ¾).

*Proof.*
- The inversion has |∇(y/|y|²)| = |y|⁻² ≤ 4 on ½ ≤ |y| ≤ 1.
- The cut-off is 2-Lipschitz, and for d ≤ 1, d ≤ d^α.
- For a pair straddling r = 1, go through the boundary point, which gives the factor 2.
- At r = 100 the inversion Lipschitz constant is ≤ (100/100)² = 1 outside, and the cut-off is ½-Lipschitz, so the r = 1 constant dominates. ∎

Weights under E are harmless: W(y*)/W(y) ≤ 3.87 on ½ ≤ |y| ≤ 1, and ≤ 1.02 on 100 ≤ |y| ≤ 102. These factors are already absorbed in E_α, because E is applied to the *weighted* function WG, W²G.

**Cost, stated honestly.** The Z₀ part caused by E at r = 100 is a transmission quantity. It is x̄-dependent and belongs to ARCH-RECON and ANNULUS. It is **not** bounded here (OPEN). At r = 1 there is no Z₀ cost, because the layer 𝓛_k restores no-slip exactly for the drift-free operator (16 §5.1).

---

## 2. Item (1): weighted, walled C_R,α

Notation:
- T := ∇Δ⁻¹∇· (and T^⊥ := ∇^⊥Δ⁻¹∇·, which has the same kernel bounds);
- K_BS := ∇^⊥Φ, so |K_BS| = |∇K_BS|·|z| = 1/(2π|z|);
- c_α := 2^{−(1−α)}/(e(1−α)) = max_{d≤½} d^{1−α}ln(1/2d)·4/4 (0.520 at α = ½, 1.237 at α = ¾);
- C_R,α := (2^α+3^α)/α + 2^{3+α}/(1−α) + 2 (15 H4): 30.92 at α = ½, 61.1 at α = ¾.

Weight facts [PROVED]:
- |∇W| ≤ 1.71 on **all** of ℝ² (15 H3's proof holds for r < 1 too, since |∇s| ≤ 2 and s ≤ 2r).
- W is submultiplicative with c_w = 1 (14).
- W(t) := sup_{|z|=t} W ≤ √((1+t)(1+2t)).

D-integrals (INDICATIVE: float, with the sup over 130 sample points x ∈ D):

| symbol | definition | value | attained at |
|---|---|---|---|
| J₁ | sup_x ∫_D W(y)⁻²/(2π\|x−y\|) dy | 1.230 | r = 1.5 |
| C_BS | sup_x W(x)∫_D W(y)⁻²/(2π\|x−y\|) dy | 13.22 | r = 99, upstream |
| J₂ | sup_x ∫_{D,\|x−y\|>1} W(y)⁻¹/(2π\|x−y\|²) | 0.856 | |
| J₂″ | same with W⁻² | 0.287 | |
| I^W | sup_x W(x)∫_{D,>1} W⁻²/(2π\|x−y\|²) | 0.651 | |
| I^{W,1} | sup_x W(x)∫_{D,>1} W⁻¹/(2π\|x−y\|²) | 5.51 | |
| I^{W²} | sup_x W(x)²∫_{D,>1} W⁻²/(2π\|x−y\|²) | 18.27 | r = 95, upstream |

### Theorem W-sup [PROVED]
For G on D with s := sup W²|G| and [W²G]_α (extended by E),

  sup_D W|TG| ≤ (½ + J₂ + 1.71J₁ + 1.71/α)·s + (1/α)[W²G]_α.

At α = ½ this is **6.88 s + 2[W²G]_α**.

*Proof.* Write W·TG = T(WG) + 𝒞G, where 𝒞G(x) = ∫K(x−y)(W(x)−W(y))G(y)dy. The ½δ parts cancel exactly.
- **𝒞G:** |K||ΔW| ≤ 1.71/(2π|z|). This is absolutely integrable, and gives 1.71J₁s.
- **T(WG), local part:** on B(x,1), the kernel has mean zero, so the term is ≤ [WG]_α∫_{|z|<1}|z|^{α−2}/(2π) = [WG]_α/α.
- **T(WG), far part:** ≤ J₂s.
- **The ½-term:** ≤ ½W⁻¹s ≤ ½s.
- **Weight transfer:** [WG]_α ≤ [W²G]_α + s·sup|∇W⁻¹| ≤ [W²G]_α + 1.71s. ∎

### Theorem W-Höl [PROVED]

  [W·TG]_α ≤ C_R,α E_α([W²G]_α + 2.71s) + 1.71(5 + 12c_α + 12J₂″)s.

At α = ½ this is **123.7[W²G]_α + 360s**. At α = ¾ it is **345.8[W²G]_α + 1.06e3·s**.

*Proof.*
- The T(WG) part is 15 H4 applied to the extended function, with max(H_glob, 2sup) ≤ E_α([WG]_α + sup|WG|).
- For the commutator, the kernel k(x,y) = K(x−y)(W(x)−W(y)) satisfies |k| ≤ 1.71/(2π|z|) and |∇_x k| ≤ 1.71·3/(2π|z|²).
  - Near part (B(x,2d) and B(x′,3d)): ≤ 1.71·5d.
  - Middle part, 2d < |z| < 1, with the mean-value point at distance ≥ |z|/2 (factor 4): ≤ 1.71·12 d ln(1/2d).
  - Far part |z| > 1: ≤ 1.71·12·J₂″·d.
- For d > ½, the bound is covered by 2 sup|𝒞G|/d^α ≤ 2^{1+α}·1.71J₁, which is smaller. ∎

### Lemma LL (log-Lipschitz, any |κ| ≤ a/|z|, |∇κ| ≤ b/|z|²) [PROVED]
For data |F(y)| ≤ φ(y)M and |x−x′| = d ≤ 1:

  |κ∗F(x) − κ∗F(x′)| ≤ M d [5·2πa·φ_near + 8πb·φ_near·ln(1/2d)₊ + 4·2πb·I_φ(x)],  I_φ(x) := ∫_{|x−y|>1} φ(y)/(2π|x−y|²) dy.

For K_BS or ∇Φ (a = b = 1/2π) the Hölder form is:

  [κ∗F]_α ≤ M(5 + 4c_α + 4I_φ).

With weights, freeze W as in W-sup:
- W(x)/W(y) ≤ W(x−y) ≤ 3.16 on the near balls (|x−y| ≤ 1.5);
- W(x)/W(y) ≤ 2.45 on the log range;
- the far part uses I^W or I^{W,1}.

So for data weight W²,

  [W·K_BS∗F]_α ≤ (15.8 + 9.8c_α + 4I^W)·sup W²|F| + 1.71·sup|K_BS∗F|,

and for data weight W, replace I^W by I^{W,1}.

### 2.1 What C_R,α becomes (the answer to (1))
- **Whole plane, weight W, data weight W²:** Theorems W-sup and W-Höl above.
- **Wall r = 1:** handled by E_α. The no-slip correction is the layer (§3.2), not a change in C_R,α.
- **Collar ϖ_k:** not needed for A's constants (§1). If ARCH-RECON keeps the 16/08 overlap design, the ϖ-weighted local Schauder constant reduces, for the free part, to W-Höl on balls of radius ϖ_kℓ_k/2 with the *same* constants. Reason: every bound above is local plus an L¹ far part, and the collar only shrinks the balls. The one exception is the (1/α)·[·] term, which becomes (ϖℓ)^{−α}-weighted; this is exactly the GT |·|* bookkeeping. PROVED at the level of the argument; not re-derived line by line.

---

## 3. Item (2): k ≠ 0 interior model inverse into (e, d½, b)

**Model operators.**
- 𝓜⁰_k = λ − νΔ with no-slip (drift-free). Kernel masses: N₀^w/(|k|Ω) and N₁^w/√(ν|k|Ω).
- 𝓜¹_k = λ + ∂₁ − νΔ (Oseen about e₁). Masses: M₀^w and M₁^w, same normalisation.

**Data.** The data are g = f + ∇·G + ik·curl m (15 §2.2 Y1), with norms s_f = sup W²|f|, |G|_{C^α_{W²}}, and |k|·|m|_{C^α_W}.

Weighted kernel masses (INDICATIVE, float quadrature):

| k | ℓ_k | N₀^W | N₁^W | N₀^{W²} | N₁^{W²} | M₀^W | M₁^W | M₀^{W²} | M₁^{W²} |
|---|---|---|---|---|---|---|---|---|---|
| 1 | .262 | 3.19 | 4.08 | 6.61 | 7.94 | (wake range ≈ 160 > R₁: not usable) | | | |
| 26 | .051 | 2.03 | 2.73 | 2.40 | 3.15 | 4.26 | 3.77 | 5.08 | 4.34 |
| 100 | .026 | 1.89 | 2.56 | 2.06 | 2.76 | 2.26 | 2.75 | 2.38 | 2.88 |
| 300 | | | | | | 1.92 | 2.53 | 1.98 | 2.60 |
| ∞ | 0 | 1.739 | 2.390 | 1.739 | 2.390 | 1.739 | 2.390 | 1.739 | 2.390 |

Every entry decreases in k. The Oseen masses approach the Stokes-resolvent ones once γ = 1/(ν|k|Ω) ≪ 1.

### 3.1 Free part: the table [formulas PROVED]
The key identities are all exact and translation-invariant, so they hold for 𝓜⁰ and 𝓜¹ alike:
- **Flux data:** λu = T^⊥(λ𝒢_k∗G). Hence G → e costs only T^⊥ ∘ (an L¹ kernel of mass N₀), with no 1/ν.
- **Ω-class data** (div m = 0, and the extension kept div-free by extending the stream function instead of m, which is PROVED): u = ik𝒢_k∗m exactly.
- **Stokes-resolvent flux data:** ∇ω = ν⁻¹T[(λ𝒢_k∗) − I]G. For Oseen, add ∂₁𝒢_k∗, which has mass M₁^{W²}/√(ν|k|Ω).
- **Point data, Stokes-resolvent:** the 13 §2 identity. For Oseen, u = K_BS∗(𝒢_k∗f).

| data → row | formula (𝓜⁰; for 𝓜¹ replace N by M, and use the extra terms noted) | k = 26, 𝓜¹ | k = 100, 𝓜¹ | k→∞ |
|---|---|---|---|---|
| f → d½ | N₀^W/(Ω√\|k\|) | 1.86 | 0.50 | 0 |
| G → d½ | N₁^W/√(νΩ) | 32.0 | 23.3 | 20.3 |
| m → d½ | N₁^W/√(νΩ) | 32.0 | 23.3 | 20.3 |
| f → e (sup) | 𝓜⁰: (C_BS + ℓ_kN₁^W)/Ω; 𝓜¹: C_BS·M₀^{W²}/Ω | 149 | 69.9 | 29.4 |
| m → e (sup + θ Höl) | N₀^W(1 + 1.71θ)/Ω | 9.47(1+1.71θ) | 5.02(1+1.71θ) | 3.86(1+1.71θ) |
| G → e, sup ← s | [(½+J₂+1.71J₁)N₀^{W²} + (8.38N₀^W + 1.71N₀^{W²})/α]/Ω | 236 | 115 | 83 |
| G → e, sup ← [W²G] | N₀^{W²}/(αΩ) | 22.6 | 10.6 | 7.7 |
| G → e, Höl ← s | [C_R,αE_α(2.71 + 8.38) + 1.71(5+12c_α+12J₂″)]·N₀^{W²}/Ω | 7.1e3 | 3.3e3 | 2.4e3 |
| G → e, Höl ← [W²G] | C_R,αE_α·N₀^{W²}/Ω | 1.40e3 | 654 | 478 |
| f → b | N₁^{W²}/√(ν\|k\|Ω) | 7.2 | 2.4 | 0 |
| G → b | ν⁻¹(1 + N₀^{W²} + [𝓜¹: M₁^{W²}/√(ν\|k\|Ω)])·(½ + I^{W²} + 11.8/α) | 1.8e4 | 4.4e3 | 3.7e3 |
| m → b (b weight **W**, see F1) | \|k\|-weighted, same structure with W: ν⁻¹(1+N₀^W+…)(½+J₂+…) | ≈ 1.e4 | ≈ 3e3 | ≈ 2.5e3 |

The m → b entry was not evaluated line by line; it is an INDICATIVE upper estimate.

**Assembled e block with the Hölder weight θ.** Put a := sup←s, b′ := sup←[·], c := Höl←s, h := Höl←[·]. Then

  e ≤ max(a + θc, b′/θ + h),

which is minimised at θ* solving cθ² + (a−h)θ − b′ = 0.
- At k = 26 (𝓜¹): θ* ≈ 0.19, giving **e-block ≈ 1.52e3**.
- At k = 100: ≈ 7.3e2.
- As k → ∞: ≈ 5.3e2.

α = ¾ multiplies the Höl rows by ≈ 2.9 (C_R,α 61.1 against 30.92; E_α 5.66 against 4). The e-block becomes ≈ 2.6e3 at k = 26.

### 3.2 The wall layer (no-slip) [PROVED in form; numeric input OPEN]
𝓛_k is 16 §5.1 applied to the slip β = −(∂_r + |n|)ψ̂_f(1) of the **drift-free** free part.

Rows:
- **d½:** |k|^{1/2}·sup W|ω_L| ≤ c_L|k|^{1/2}[(|κ₀|+2)(|β̂₀| + B_α[β]_α) + 2B_α[∂_θβ]_α].
  - |κ₀| = √(|k|Ω/ν), so |k|^{1/2}|κ₀| = |k|√(Ω/ν).
  - c_L := sup_{r≥1} W(r)|K_n(κ₀r)/K_n(κ₀)| ≈ 2.45 (INDICATIVE; this needs the decay e^{−Re κ₀(r−1)} and not just the 16 bound ≤ 1).
- **Slip bounds, by the velocity identity:** |k|Ω‖β‖_{C^α} ≤ (the §3.1 "→ e" constants)·(1 + 2·1.71). Also |k|Ω[∂_θβ]_α ≤ C_R,α·E_α·(Hölder of |k|Ω·ω_f near r = 1), which is again §3.1.
- **Result.** Every layer row equals a §3.1 free constant times

  c_L·B_α·(√(Ω/ν)/Ω + 2/(Ω√|k|))·(1 + 3.42),

  which is k-uniform. At α = ¾ (B_α = 8.82), the factor is ≈ 2.45·8.82·(8.25+…)·4.42 ≈ **8e2**. That is a large multiplier on a **Hölder** input, so the wall layer is likely the binding interior constant. It is **OPEN** numerically, because it needs the C^{1,α} trace constant on r = 1, which is a certified evaluation of W-Höl restricted to the circle, plus a better Bernstein step (Σ|n||β̂_n| with weight 1/|n| instead of B_α[∂_θβ]).
- **α.** B_α needs α > ½ (F3). At α = ½ the layer has no Wiener bound, so the interior norm must use α ∈ (½, 1). **Recommend α = ¾.**
- **Why the drift-free layer.** The e₁-Oseen layer is not separable, and its conjugation factor e^{x₁/2ν} is e^{±16.25} on r = 1. Physically, U = 0 at the wall. So the drift-free layer is the correct model there. The mismatch U·∇ω_L is x̄-dependent and goes to Z₀: its size is G/(|k|Ω) ≈ 0.19 at k = 26 (13 §7), INDICATIVE.

### 3.3 FINDING F1: weight mismatch in 15's unified norm [PROVED]
In the Ω-class slot the datum is ik·curl m with weight W, while b = Σ sup W²|∇ω_k|. From ∇ω = (ik/ν)T[(λ𝒢∗ − I)m], locally |∇ω| ~ |k||m|/ν. So W²|∇ω| ≤ W·(W|k||m|)/ν, and the leftover W costs sup_D W = κ_R = 142.5. The cost is sharp: take a bump m at the upstream edge x = (−99, 0).

So the m → b block with 15's weights is ≈ 142·3e3 ≈ **4e5**, which is fatal.

Options:
- **(i) b with weight W.** Lip row 4, (a₀, b), becomes W²|u₀||∇ω| ≤ κ_R·a₀·b_W, so Lip = **4κ_R + 12 = 582**. Row 5 is unchanged, because W²|u_j||∇ω| ≤ (W|u_j|)(W|∇ω|).
- **(ii) a₀ with weight W.** The k = 0 inverse must deliver sup W|u₀|. On D this costs at most C_BS-type ≈ 13 (a Biot–Savart estimate from W-weighted ω₀ **only if** ω₀ has W² decay, which it does not). Under honest accounting it is ≤ κ_R·(k=0 sup constant). **Not recommended.**
- **(iii) Ω-class weight W² with e weight W².** e would not be deliverable: velocity decays like 1/r at best.

**Recommend (i).** Lip goes from 298.96 to 582 (×1.95), which costs a factor ≈ 2 on the residual target. The alternative is ‖A‖ × 142, which costs 2e4.

### 3.4 FINDING F2: the b-from-flux block and the σ_b rescale [PROVED]
- **The order is sharp.** In free space the symbol of G ↦ ∇ω is ξ⊗ξ/(λ + ν|ξ|²), and |ξ|²/|λ + ν|ξ|²| → 1/ν. So O(1/ν) is intrinsic.
- **The constant is crude.** The 11.8/α and I^{W²} = 18.3 terms (the upstream weight growth) dominate it.
- **Rescale.** Put b̃ := σ_b·b.
  - ‖A‖ blocks into b scale by σ_b.
  - Lip rows 4 and 5 scale by 1/σ_b.
  - Under (i), Lip = 2κ_R + 10 + 2(κ_R + 1)/σ_b.
- **Numbers.** With σ_b = 0.1, the b-block ≈ 1.8e3 at k = 26 (𝓜¹) and ≈ 3.7e2 as k → ∞, and Lip ≈ 2.9e3.
- **The real target.** The closing quantity is Lip·‖A‖², so the right σ_b depends on which block is the max. That is decided only after the x̄ core blocks are known (List II #3–4). The formula is given; the choice is **OPEN**.

### 3.5 What needs x̄ [formulas PROVED; values need x̄]
The full interior linearisation is 𝓜¹_k + B_x̄, where

  B_x̄ω = ∇·((U₀ − e₁)ω_k) + Σ_{j≠0}∇·(U_jω_{k−j}) + Σ_j u_{k−j}·∇Ω̄_j + (h_Ω column),

and the h_Ω column is ik·curl(h_Ω ū_k), which needs |k||ū_k| of x̄.

Note: without the e₁ subtraction, ∇·(U₀ω) in the W² flux slot costs κ_R, because U₀ does not decay. **That is why the model must carry e₁.**

x̄ sups:
- C₀₁ := sup_D W|U₀ − e₁|;
- C_U^W := Σ_{j≠0} ρ^{|j|}(1 + √(|j|/k))·sup W|U_j|;
- G_Ω := Σ_j ρ^{|j|}·sup W²|∇Ω̄_j| (with the u-slot through e);
- H_Ω := |h_Ω|-column norm.

Neumann factor into d½ (flux route):

  q_k(x̄) ≤ (M₁^W/√(ν|k|Ω))·(C₀₁ + C_U^W) + (M₀^{W²}/(|k|Ω))·G_Ω·(C_BS/|k|)-type + H_Ω·M₁^W/√(νΩ)·|k|^{−1/2}.

- With C₀₁ ≈ 1 near the body, the first term is **≈ 6.3 at k = 26** and < 1 only for |k| ≳ (M₁^W(C₀₁ + C_U^W))²/(νΩ) ≈ 1e3–2.6e3.
- This reproduces 13's K*: the Neumann closure is **not** available in the window. The window is covered by the certified core (List II #4) or by 14 Lemma GP. The model constants of §3.1 are what the tail (|k| ≥ K_GP) and the ‖A‖ bookkeeping of the core use.
- The wall mismatch U·∇ω_L goes to Z₀ with G/(|k|Ω).

---

## 4. Item (3): the Hölder bound for ω₀ that Y0 does not carry

Y0 = inf sup W²|G| (with μ = 0 per 15 §5.3), with no Hölder part. The k = 0 equation in D is

  −νΔω₀ + ∇·(U₀ω₀) = ∇·G (+ linear rows),

where U₀ is x̄'s mean velocity for the linearisation and e₁ in the model. Put C_U := sup_D|U₀| (x̄; 1–1.5 INDICATIVE) and S := sup_D|ω₀|.

### 4.1 The naive bound (log-Lipschitz, 1/ν) [PROVED]
Treat everything as flux: H = G − U₀ω₀, so ω₀ = −ν⁻¹∇Φ∗H + (harmonic). Lemma LL gives the free-part modulus

  ν⁻¹M·d(5 + 4ln(1/2d) + 4I^{W,1}).

This is log-Lipschitz, as the referee required. The Hölder form is

  [Wω₀]_α ≤ ν⁻¹(15.8 + 9.8c_α + 4I^{W,1})·(s + C_U e₀^sup) + 1.71e₀^sup.

At α = ½ this is **1.40e3·(s + C_U e₀^sup)**. With e₀^sup ≤ C₀s, where C₀ ≈ 3.2e3 (06, INDICATIVE), the result is ≈ 6.7e6·s, which is unusable.

### 4.2 Localised at the Péclet-1 scale [PROVED, interior of D]
Fix x at distance ≥ ρ := ν/(4C_U) from ∂D. On B(x, ρ) split ω₀ = ω_loc + w, where ω_loc := −ν⁻¹∇Φ∗(1_{B}H) and w solves −νΔw + U₀·∇w = 0 in the ball.

**Lemma P1 (advection gradient bound).** For such w, |∇w(x)| ≤ 8·sup_B|w|/ρ.

*Proof.* Put M := sup_y δ(y)|∇w(y)| with δ = ρ − |y − x|. On B(y, δ/2) write w = h + 𝒩[U₀·∇w/ν], with h harmonic and 𝒩 the Dirichlet Newtonian potential of that disc.
- |∇h(y)| ≤ 4 sup|w|/δ.
- |∇_y G_disc(y,·)| ≤ 1/(π|y − ·|), so ∫ ≤ 2·(δ/2) = δ.
- The factor |∇w| ≤ 2M/δ holds on B(y, δ/2).

Hence M ≤ 4 sup|w| + 2(C_Uρ/ν)M = 4 sup|w| + ½M, so M ≤ 8 sup|w|. ∎

The divergence form and the advective form agree because div U₀ = 0.

**Lemma P2 (local part).** |∇Φ∗1_B H| is bounded by ρ·sup|H|, and its modulus is bounded by Lemma LL with no far term.

**Assembly.** Take d ≤ ρ/2, use sup_B|w| ≤ S + (ρ/ν)sup|H|, and use d > ρ/2 through 2S/d^α. This gives

  [ω₀]_{α,int} ≤ max{ 2^{1+α}(4C_U/ν)^α S,
      ρ^{1−α}[ν⁻¹(s_loc + C_U S)(5 + 4c_α) + (8/ρ)(S + (ρ/ν)(s_loc + C_U S))] }.

With ρ = ν/(4C_U):

  [ω₀]_{α,int} ≤ (4C_U/ν)^α·[(5 + 4c_α)/4 + 8 + 2]·S + ν^{−α}(4C_U)^{α−1}·(13 + 4c_α)·s_loc.

**Numbers** (α = ½, C_U = 1.5, ν = 2/65): (4C_U/ν)^½ = 13.96 and ν^{−½}(4C_U)^{−½} = 2.33.
- S coefficient: 13.96·11.77 = **164**.
- s_loc coefficient: 2.33·15.1 = **35.2**.

**Weighted form.** Freeze W over the ball (radius ρ = 0.005, so W(x)/W(y) ≤ 1.01). Then s_loc·W(x) ≤ W(x)·W(y)⁻²·s ≤ 1.01s and W(x)·S_loc ≤ 1.01e₀^sup, so

  **[Wω₀]_{α,int} ≤ 35.6·s + (166 + 1.71)·e₀^sup ≈ 35.6·‖g₀‖_{Y0} + 168·e₀^sup**  (α = ½, C_U = 1.5).

(A draft used ρ = ν/C_U, which violates P1's condition C_Uρ/ν ≤ ¼; see R6.)

**x̄-sup-dependent formula:**

  [Wω₀]_α ≤ 1.01·ν^{−α}(4C_U)^{α−1}(13 + 4c_α)·s + [1.01·(4C_U/ν)^α((5+4c_α)/4 + 10) + 1.71]·e₀^sup.

It scales as (C_U/ν)^α, against 1/ν for the naive bound (×7 better at α = ½). With the model drift U₀ = e₁, C_U = 1.

### 4.3 Consequence and trade-off [PROVED arithmetic]
- **The e₀ block of ‖A‖** is C₀^sup(1 + θ₀·168) + θ₀·35.6. With C₀ ≈ 3.2e3, θ₀ must be ≲ 6e-3 to keep this within 2·C₀.
- **Row 3 of 15** (∇·(ω₀u_m), H1) needs e₀ and the Y1 flux Hölder weight to share θ. With θ₀ ≠ θ₁, its Lip coefficient becomes max(1, θ₁/θ₀). With θ₁ ≈ 0.19 (§3.1) and θ₀ = 6e-3, that is ≈ 32, so Lip gains 2·31 = 62.
- **The trade-off.** It is Lip + 62 against ‖A‖·(1 + 168θ₀). It is decidable only once the binding block is known. Formula given.

### 4.4 Wall strip and collar for ω₀ [OPEN, form given]
- **Wall strip (r − 1 < ρ).** Here ω₀ has no local boundary condition. The k = 0 no-slip layer is the Stokes limit of 16 §5.1: ω_L = Σ 2(|n| − 1)β_n r^{−|n|} (this checks against R_n(z) → 2(n−1) as z → 0). Its Hölder bound is ≤ c_P[2(|D| − 1)β]_α ≤ 2c_P(C_H,α[∂_θβ]_α + [β]_α). Here:
  - C_H,α (the line Hilbert transform) = 2(2^α+3^α)/(πα) + 2^{2+α}/(π(1−α)) + ln 3/π, which is 7.96 at α = ½ and 12.3 at α = ¾ (PROVED by the same 5-term proof as H4; the periodic cot correction is a bounded smooth kernel, not evaluated);
  - c_P is the Poisson-extension Hölder constant (not derived here);
  - [∂_θβ]_α ≤ C_R,α E_α·H(ω_f) by §2.
  
  This is explicit but a product of three CZ constants (~2e3·c_P), so it is **likely binding**. **OPEN.**
- **Outer collar r > 100 − ρ.** Z₀ through transmission (§1).

---

## 5. Adversarial self-referee

| # | attack | outcome |
|---|---|---|
| R1 | "The parametrix hides the boundary cost in Z₀." | Yes, deliberately, and it is legitimate: NK needs Z₀ < 1, not an exact inverse. At the wall the exact layer is included, so the r = 1 cost is only the drift mismatch (≈ 0.19 at k = 26, INDICATIVE). At r = 100 the Z₀ term is **not bounded here** (OPEN). **Survives with flag.** |
| R2 | "Kelvin extension of m destroys div m = 0." | True for naive extension. Extend the stream function of m (m = ∇^⊥χ) by reflection instead; then m is div-free, and its C^α constant picks up one derivative of the inversion, bounded by 4 and 16 for |∇²| at r ≥ ½. The m → e row then needs [∇χ-ext]_α ≤ (4^α + 16·…)[m]. **Not re-derived; flag**: E_α for m may be ≈ 2× E_α. |
| R3 | "W-sup's 1/α·[WG]_α uses mean zero of K on B(x,1), but after extension the support is not D." | The mean-zero property is of the kernel on balls, independent of the support. **Survives.** |
| R4 | "Lemma P1: the Dirichlet Green gradient bound 1/(π\|y−z\|)." | Disc Green: ∇_y[ln\|y−z\| − ln(\|z\|\|y−z*\|/r)]/(2π). The second term's gradient is 1/(2π\|y−z*\|) ≤ 1/(2π\|y−z\|), since \|y−z*\| ≥ \|y−z\| for y the centre. For y off-centre I used the centre of B(y, δ/2), which is y itself. **Survives.** |
| R5 | "§4.2 assembly: sup_B\|w\| ≤ S + sup\|ω_loc\|." | Yes, and sup\|ω_loc\| ≤ ν⁻¹·ρ·sup\|H\| (∫_{B_ρ}1/(2π\|z\|) = ρ). Included. **Survives.** |
| R6 | "A draft (43.6/81.4) used ρ = ν/C_U, which violates P1 (needs C_Uρ/ν ≤ ¼)." | **Caught and corrected: 35.6/168.** |
| R7 | "The Oseen masses at k = 26 use a polar grid out to 60/(Re κ − 1/2ν)." | Re κ − 1/2ν ≈ 0.0062k² → the wake length is 0.24/k² × 60 … fine at k ≥ 26. At k = 1 the wake exceeds R₁, which is why the Oseen model is excluded there (and k = 1 is core anyway). M₀(0) → N₀ and M₀(γ = 2.78) = 3.624 against 13's 3.624. **Survives (float).** |
| R8 | "The D-integral sups are over 130 sample points." | INDICATIVE. The sups sit at the upstream edge (C_BS, I^{W²}) and near the body (J's); they are smooth in x. An arb version needs box enclosures. **Flag.** |
| R9 | "8.38 = 3.42·√6 in the weight transfer of λ𝒢∗G." | Uses W(t+1) ≤ W(1)W(t) (submultiplicative) and \|∇W²\| ≤ 3.42W. **Survives.** |
| R10 | "F1: is the κ_R loss real or an artefact of sup norms?" | Real. A bump m of unit W-norm at x = (−99, 0) gives \|∇ω\| ~ \|k\|/ν·W⁻¹ there, while the b weight is W² ≈ 2e4 there. **Survives.** |
| R11 | "G → b constant ≈ 1.8e4: is it overcounted?" | Probably ×3–10. The 11.8/α comes from crude weight transfers, and I^{W²} = 18.3 is a worst upstream point. It is an upper bound, labelled crude. **Survives as a bound.** |

## 6. Proposed ledger lines (for 02; not edited here)

| leaf | status |
|---|---|
| List I #3 (interior A-side) | REDUCED. Parametrix design (20 §1) removes the single layer and the ϖ collar from A's constants. Weighted C_R,α: formulas PROVED (20 §2), D-integrals INDICATIVE. k≠0 model table PROVED in form (20 §3.1). ω₀ Hölder: interior PROVED, 35.6·s + 168·e₀^sup (α = ½, C_U = 1.5) (20 §4.2). OPEN: wall layer numeric (20 §3.2, §4.4), arb of the D-integrals and masses, r = 100 Z₀ |
| NEW F1 (blocking for 15's norm) | b must carry weight W, not W², or m → b costs κ_R. Lip → 4κ_R + 12 = 582 |
| NEW F2 | the b-from-flux block is O(1/ν): ≈ 4e3–2e4 (crude). Introduce σ_b; choose it once the core blocks are known |
| NEW F3 | α must be > ½ for the G3 Bernstein step; recommend α = ¾ (C_R,α = 61.1, E_α = 5.66, c_α = 1.24) |
| List II #3 ‖A‖ | the 3.82e3 target is optimistic: the interior e-block is ≈ 1.5e3 (k = 26) before the wall layer; the b-block and the wall layer are likely larger |

## 7. Certificates / pod
- Float (done, under 30 s): `python3 cert/int_inv_consts.py 0.45` and `python3 cert/int_inv_oseen.py 0.45`. I^{W²} came from an inline snippet (same grid as int_inv_consts); add it to that script.
- arb (OPEN, script-sized):
  - replace the quadratures by box enclosures (sup over x by a Lipschitz-in-x bound on the D-integrals);
  - radial kernels via acb K₀, K₁, with a tail bound e^{−s/√2};
  - Oseen masses on polar boxes with the exponent x₁/2ν − Re κ r in interval arithmetic.
  - Pod: `python3 cert/int_inv_consts.py 0.45 && python3 cert/int_inv_oseen.py 0.45` for Ω ∈ {0.45, 0.52}.
