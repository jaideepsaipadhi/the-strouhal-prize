# 18 — ARCH-RECON (one transmission architecture) and IFACE-REG under it

2026-09-27. x̄-free. Pen-and-paper; one <1 s Python arithmetic snippet (κ_R, Lip sums, targets). No other file edited.
Inputs: 02 v4 (List I #2, #4, #5), REFEREE_LOG 2026-09-27c, 15, 16, 08, 12/13 (quoted constants only).
Parameters: ν = 2/65, R₁ = 100, W² = (1+|x|)(1+s), κ_R = √(101·201) = 142.4816, W_min on {r ≥ 98} ≥ √99 = 9.950.
Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN.

## 0. Verdict

| item | status |
|---|---|
| Choice | **Design H (hybrid).** 08's overlap T-row, Option E, n_v ∈ X_int, and a uniform collar ϖ. The Bernoulli pressure is **not** reconstructed inside F. Instead the reduced pressure P̃ on A = [98, 99] is an unknown, with a pointwise gradient row. The λ̄-part of the pressure is an explicit linear Ω-class datum. |
| Why not 15 | 15's linear jump rows [ω] = 0 and [ν∂_nω] = 0 are derivative-level traces. 16 §4.1 PROVED that no velocity-level exterior X controls them, so 15 as written has no bounded A (IFACE-REG obstruction). Its Lip = 298.96 is not attainable by any design with a bounded inverse. It is kept only as the lower reference. |
| Why not 16 | Its only large monomial, the Lamb term under the path integral (≈ 2·2.6e2), is an artefact of putting the pressure reconstruction inside F. Design H moves C_P to a **linear** block of A. |
| **Lip(DF), design H** | **303.67 = 2κ_R + 18 + 5.5/√99** (PROVED, §3; X max, Y sum) |
| Residual target | **2Z₂Y₀ < 1 ⇔ ‖F(x̄)‖_Y < 1/(2·Lip·‖A‖²) = 1.13e-10**. The conservative ASM §3 form gives 5.6e-11. Both use ‖A‖ = 3.82e3, which is INDICATIVE. Under 16 the same ‖A‖ gives 4.2e-11 / 2.1e-11. |
| IFACE-REG | **CLOSED on the F side (PROVED):** every transmission row involves only velocity on [98, 100], plus P̃, ∇P̃, ω, ∇ω on A where ϖ ≡ 1; every quadratic monomial is bounded with the slot weights of §2. **A side: OPEN**, as the four named constants in §5. No interface constant is hidden in F. |

## 1. The trade-off (what goes into A)

Z₂ = ‖A‖·Lip and the closing condition is Y₀ < 1/(2Lip‖A‖²). Design H beats 16 iff ‖A_H‖ < √(819/303.7)·‖A_16‖ = 1.64‖A_16‖.

**Claim (INDICATIVE, argued):** ‖A_H‖ ≈ ‖A_16‖.
- In 16, the linear part of n_q already contains C_P·(|k|Ω̄ n_v + ν sup W|∇ω| + …). That part lies inside DF, so A_16 inverts an operator carrying the same C_P-sized coupling.
- In H the same C_P appears as the (Y_P → p̂) block of A, feeding T through the f-slot with 19.5 at k = 0. The chain is 132·19.5 ≈ 2.6e3 < 3.82e3, so the max block is unchanged.
- Caveat (15 S8 repeated): chained blocks can multiply, since ‖A‖ ≥ max block. This is the same caveat under both designs.

Nothing moves from Lip into A that is not already in A_16. The 2·2.6e2 simply leaves Lip. **So H is chosen.**

Why 15 is excluded rather than compared: its rows are unbounded X → Y_T, and the Stokes example in 16 §4.1 gives ω(R) ~ 2(m+1)/R. Repairing it needs either C^{1,α} exterior norms or a collar. The collar variant of 15 still needs velocity-level transmission, which is 08's T. That is H.

## 2. X and Y, complete (design H)

Collar: ϖ(r) := min(1, 100 − r), with the **same** ϖ for every k (ℓ = 1).
- 16's k-dependent ℓ_k is **rejected**. Since ℓ₀ = 1 > ℓ_k, we get ϖ_k ≥ ϖ₀, and row 3, (ω₀u_m → G_m), would need ϖ_m ≤ ϖ₀, which fails on 99 < r < 99.74. A uniform ϖ makes every weight match exact.
- ϖ is 1-Lipschitz, [ϖ]_α ≤ 1 on |x−y| ≤ 1, and ϖ ≡ 1 on r ≤ 99. In particular ϖ ≡ 1 on A.

Scaling rule (local, velocity u as the level-0 quantity), PROVED as bookkeeping:

| quantity | weight |
|---|---|
| u | ϖ⁰ |
| ω, and flux data G (sup) | ϖ¹ |
| [Wω]_α, [G]_α | ϖ^{1+α} |
| ∇ω, and pointwise data f | ϖ² |
| Ω-class m | ϖ⁰ |

All Hölder seminorms are taken over pairs with |x−y| ≤ 1, with the weight inside the difference as in 15.

**X (norm = max of the following):**

| slot | definition | ϖ |
|---|---|---|
| a₀ | sup_D \|u₀\| + θ_H[u₀]_α | 1 |
| e₀ | sup_D ϖW\|ω₀\| + θ_H[ϖ^{1+α}Wω₀]_α | ϖ, ϖ^{1+α} |
| e | Σ_{k≠0} ρ^{\|k\|}\|k\|(sup_D W\|u_k\| + θ_H[Wu_k]_α) | 1 (velocity, up to r = 100) |
| d½ | Σ_{k≠0} ρ^{\|k\|}\|k\|^{1/2} sup_D ϖW\|ω_k\| | ϖ |
| b | Σ_{k≠0} ρ^{\|k\|} sup_D ϖ²W²\|∇ω_k\| | ϖ² |
| **n_v** | Σ_k ρ^{\|k\|}(1+\|k\|) sup_{98≤r≤100} W\|u_k\| (interior field) | 1 |
| **p̂** (new) | Σ_k ρ^{\|k\|}(sup_A W\|P̃_k\| + sup_A W\|∇P̃_k\|) (graph norm, single-valued P̃_k) | — (ϖ = 1 on A) |
| v | Σ_k ρ^{\|k\|}(1+\|k\|) sup_{r>100} W\|v_k\| (12 X_ext; the k = 0 slot is 07's N) | — |
| c, D, ψ graph, wall, phase | as 15 §2.1 / ASM §8.2 | — |

**Y (norm = sum of the following):**

| row | norm | ϖ per slot |
|---|---|---|
| Y0 (interior, k = 0) | inf{sup_D ϖW²\|G\| + \|μ\| : g₀ = ∇·G + μm₀} | G: ϖ |
| Y1 (interior, k ≠ 0) | Σρ^{\|k\|} inf{sup ϖ²W²\|f\| + (sup ϖW²\|G\| + θ_H[ϖ^{1+α}W²G]_α) + \|k\|(sup W\|m\| + θ_H[Wm]_α)} | f: ϖ²; G: ϖ, ϖ^{1+α}; m: 1 |
| Y_ext (r > 100) | 12 §2.2 unchanged | none |
| **Y_T** (T-row, every k) | representation norm: inf over (G, f, f₉₈, f₉₉, h, m, τ) with datum = T_lin-image + trace τ, of Σρ^{\|k\|}[(1+\|k\|)sup_{r≥98}W²\|G\| + sup_A W\|f\| + Σ_{ρ∈{98,99}} sup_{\|y\|=ρ} W\|f_ρ\| + sup_A W\|h\| + (1+\|k\|)sup_A W\|m\| + sup_{r=100} W\|τ\|] | none (G on the collar is velocity-quadratic, see row T1) |
| **Y_P** (pressure row on A) | Σρ^{\|k\|} sup_A W\|G_{P,k}\| | none (ϖ = 1) |
| c₀, ψ, wall, phase, D | affine, as ASM | — |

The T-row is v_int|_{r=100} − T[·]|_{r=100} = 0, with the pressure written as

  p = P̃ − Ω̄Φ − v₁ − ½|v|²,  Φ_k := linear path integral of −ik v_k from y₀ (16 §3.2 path).

The λ̄-part therefore enters f as the Ω-class datum ik·(−Ω̄Φ∇χ), which is **linear**.

The P-row is

  G_P := ∇P̃ + ik h_Ω v + ωe₂ + Σ_{j+l=k} ω_j v_l^⊥ − ν∇^⊥ω  (+ x̄ couplings, linear).

## 3. Lip(DF), monomial by monomial [PROVED]

F is exactly quadratic, D²F[h,k] = B(h,k) + B(k,h). Under the X-max convention an off-diagonal pair contributes 2C and a diagonal pair contributes 2C.

| # | row / slot | monomial | bound (weights of §2) | pair | C | Lip share |
|---|---|---|---|---|---|---|
| 1 | Y0 G | ω₀u₀ | ϖW²\|ω₀u₀\| ≤ (ϖW\|ω₀\|)·W\|u₀\| ≤ κ_R e₀a₀ | (e₀, a₀) | κ_R | 2κ_R |
| 2 | Y0 G | Σω_{−j}u_j | (ϖW\|ω_j\|)(W\|u_j\|), \|j\|^{3/2} ≥ 1, the same ϖ for all j | (d½, e) | 1 | 2 |
| 3 | Y1 G_m | ω₀u_m | sup: (ϖWω₀)(Wu_m). Hölder: [AB] with A = ϖ^{1+α}Wω₀ (sup A ≤ sup ϖWω₀ since ϖ ≤ 1), B = Wu_m. H1 applies, constant 1 | (e₀, e) | 1 | 2 |
| 4 | Y1 f | u₀·∇ω_m | ϖ²W²\|u₀\|\|∇ω\| ≤ a₀·b | (a₀, b) | 1 | 2 |
| 5 | Y1 f | u_j·∇ω_l | (W\|u_j\|)(ϖ²W²\|∇ω_l\|), W ≥ 1 | (e, b) | 1 | 2 |
| 6 | Y1 m | h_Ωu_k | \|k\|\|h_Ωu_k\|_{C^α_W} | (c, e) | 1 | 2 |
| 7 | Y_ext G | v⊗v | 12 Q′ | (v, v) | 1 | 2 |
| 8 | Y_ext m | h_Ωv_k | 12 §3 | (c, v) | 1 | 2 |
| T1 | Y_T G | χF on r ≥ 98 | pointwise: n_v² on [98, 100], v² on r > 100 (07 Q, 12 Q′); one sup of a max | (n_v, n_v) / (v, v) | 1 | 2 |
| T2 | Y_T f | (½\|v\|²I + v⊗v)∇χ on A | W·1.5\|v\|² ≤ 1.5n_v²/√99, and (1+\|k\|) is not needed in this slot | (n_v, n_v) | 0.151 | 0.302 |
| P1 | Y_P | Lamb Σω_jv_l^⊥ | W\|ω_j\|\|v_l\| ≤ (sup_A ϖW\|ω_j\|)·n_v/√99. j = 0 → e₀; j ≠ 0 → d½ (\|j\|^{1/2} ≥ 1) | (e₀, n_v), (d½, n_v) | 0.1005 each | 0.402 |
| P2 | Y_P | ik h_Ωv_k | \|k\|W\|h_Ωv_k\| ≤ \|c\|·(1+\|k\|)W\|v_k\| | (c, n_v) | 1 | 2 |
| – | Y_T linear parts (trace τ, 2νv⊗∇χ, v∂₁χ, νvΔχ, h, P̃∇χ, the Ω̄Φ Ω-class), c₀, ψ, wall | — | linear | — | 0 | 0 |

**Lip_H = 2κ_R + 14 (15) + 2 (T1) + 0.302 (T2) + 0.402 (P1) + 2 (P2) = 303.67.**

Checks:
- The 20301 of N4-k0a does not occur, because T1 uses n_v.
- No C_P and no C_q appears in Lip. They sit in A: C_P in (Y_P, Ω̄Φ) → p̂/T, C_q in T.
- Reconciliation with 16's 8.2e2: 16 = 298.96 + 2·2.6e2. It omitted T1 and P2 (+4, which is negligible) and routed P1 through C_P·C_q.

## 4. Residual target [arithmetic PROVED; inputs INDICATIVE]

The exact-quadratic form (REFEREE 27c: ACCEPT) needs 2Z₂Y₀ < 1 with Z₂ = ‖A‖Lip and Y₀ ≤ ‖A‖‖F(x̄)‖.

| design | Lip | ‖A‖ (INDICATIVE, 12 max block) | ‖F(x̄)‖_Y < (exact ½) | conservative |
|---|---|---|---|---|
| **H (adopted)** | 303.67 | 3.82e3 | **1.13e-10** | 5.6e-11 |
| 16 | 819 | 3.82e3 | 4.2e-11 | 2.1e-11 |
| 15 (not viable, reference only) | 298.96 | — | 1.15e-10 | 5.7e-11 |

**Working target: ‖F(x̄)‖_Y ≤ 1e-10** (exact form), with a 5e-11 margin for the conservative form.

Caveat: ‖A‖ is not certified. The interior k ≠ 0 blocks are unknown, and so are the four §5 constants. The true target scales as 1/‖A‖².

## 5. IFACE-REG under design H

**PROVED (F side).**
1. Nothing above velocity level crosses the collar [99, 100]:
   - the T-row uses n_v, the trace τ, and F (velocity-quadratic) there;
   - every derivative quantity (ω, ∇ω, P̃, ∇P̃, f, h, the circle densities) lives on A = [98, 99], where ϖ ≡ 1, so d½, e₀ and b control them with W ≥ √99.
2. Every quadratic monomial has the coefficient in §3, with the per-slot ϖ weights of §2 (this answers REFEREE 27c "per-slot ϖ must be specified").
3. Zero-set equivalence is 08 Thm 2 verbatim:
   - Y = T − χv_int solves the **linear** homogeneous Oseen system on B₁₀₀, because both use the same F. No nonlinear overlap uniqueness is needed.
   - A zero of Y_P gives ∇p exactly, with P̃ single-valued, so the circulation of the right-hand side is 0 and c₀ = 0 holds at zeros.
   - The k ≠ 0 multivalued pressure is removed by construction: P̃ ∈ X is single-valued, and a mismatch shows up as a Y_P residual, which is A's job.
4. The linear principal parts (ν∇ω etc.) do not need to be bounded X → Y. Only A·DF must be bounded, and the interior viscous flux is inverted inside A.

**OPEN (A side), exactly:**
- (a) **ϖ-weighted local Schauder / CZ constant** on the collar, with ℓ = 1. This is item #3's C_R,α localised. The Péclet number ½|U−e₁|/ν could be about 3.6 if the wake deficit at r ≈ 99 is about 0.22 (my Oseen-wake estimate). That contradicts 16 §4.3's "< 1", so treat the Péclet number as **INDICATIVE**. The constants grow but stay finite.
- (b) **n_v at k = 0:** A must deliver sup_{98≤r≤100} W|u₀|. The crude route via a₀ costs κ_R in that block, which is likely fatal. A direct estimate is needed. This constant was already required by 16, so it is not new.
- (c) **k-gain in T_k:** the f- and h-slots carry weight 1, but v carries (1+|k|). So sup W|E_λ ∗ f| ≲ sup W|f|/(1+|k|) is required.
  - Plausible: the symbol satisfies |iλ + iξ₁ + ν|ξ|²| ≥ c·min(|k|, νk²Ω²) (my estimate), and μ̄₄₄ ≤ 7.76 vs μ̄₁ = 1843.
  - OPEN. Shared by any overlap design, and hidden in 16's "k-uniform".
- (d) Certification: C_P ≈ 132 (fallback W_max·arc = 1.55e4 is PROVED), c_M0, and 08 in arb. These are item #5, unchanged.

**Still to check:** the ψ₀ wall-constant row. c₀ is automatic at zeros under H, but the row count needs one scalar row. Check spec_core (item #5).

## 6. Adversarial self-referee

- **S1.** "Is P̃ as an unknown just relabelling?" No. The Lamb term becomes pointwise with 1/W_min, and C_P moves to a linear A-block that already exists in A_16 (§1). The price is one new seminorm p̂ and one new row.
- **S2.** "Y_P has no |k| weight, but ∇P̃_k ~ |k|n_v." The λ̄-part was removed into Ω̄Φ, which is linear and Ω-class in Y_T. The remaining linear terms (ωe₂, ν∇^⊥ω) are d½- and b-sized with no |k|, and the h_Ω part is P2. **Survives.**
- **S3.** "Y_T f-slot weight 1 < the (1+|k|) of v." DF is bounded (the weight is weaker). The cost is A-side (c). **Survives as OPEN (c).**
- **S4.** "The Δχ circle measures in f." These are separate circle-density slots, matching 08's I₀^{98}, I₀^{99}. **Survives.**
- **S5.** "Is a uniform ℓ = 1 worse than ℓ_k?" At the scaling level it is not: ϖ|k|^{1/2}|ω_k| ≲ |k|^{-1/2}·|k||u_k|. It is needed for exact weight matching (row 3). The Péclet issue is already present at k = 0 in 16. **Survives, INDICATIVE.**
- **S6.** "T1 double counts with Y_ext row 7." They are separate rows, so each is counted, +2. That is conservative, not an error.
- **S7.** "Does ‖A_H‖ ≤ 1.64‖A_16‖ hold?" This is argued, not proved (§1). If it fails, 16 wins. This is the decisive weak point.
- **Withdrawn:**
  - Schwarz double-Dirichlet overlap. Nonlinear overlap uniqueness needs sup|v| < ν√λ₁ ≈ 0.048 on 98–100, but the wake gives ~0.2, so it fails.
  - G-slot weight ϖ² (scaling error).
