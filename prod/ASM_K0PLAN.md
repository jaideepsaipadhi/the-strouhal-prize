# ASM_K0PLAN — re-plan of ASM_SCHUR §6 / ASM_SCHURE §5 and the ASM_THEOREM parameter choice at k₀ ≥ 48 (item asm-kzero-replan, prefix asm_k0plan_)
Pure math. The only thing run was a closed-form evaluation (asm_k0plan_eval.py, <1 s). No MORNING_RUNS entry.

## 1. What changes (PROVED, algebra)
The old master formula used d = 1/min(k₀Ω−Y₀, μ_sp). That is invalid (ERROR 2) and it also drops the U√(FN/ν) term. Replace it by
  **d := min(d_Q, d_S)**, where d_Q is from ASM_TAILJOINT (accepted with caveats) and d_S is from ASM_SCHURD (awaiting referee).
Both are L²(τ;L²) bounds on 𝒟⁻¹ that keep the U√(FN/ν) term. The minimum of two valid bounds is valid. Everything else is unchanged from ASM_SCHURE §4: θ = E_ts E_st g_B b c d, B_P, B_Q, β₀, B₀ᵉ, the lift B, CLOSE B²‖F‖ ≤ 1/2, and r ≤ 2B‖F‖. The threshold is still g_B* = 1/(b c d E_ts E_st).

## 2. New d values (INDICATIVE inputs: ν=.04, U=1.18, G=2.624, C=3.24, Ω=.38249, Y₀=12.797, G_h=3, c_osc=0.5)
"best" means d_S at a=0.05; "worst" means the smaller of d_Q and d_S at a=0.2 (d_Q usually wins there).
| k_min (M) | k₀=36 | 44 | 48 | 56 | 64 | 72 | 100 |
|---|---|---|---|---|---|---|---|
| 15 (M=30) best/worst | 703 / FAIL | 4.7 / 23 | 2.36 / 7.29 | 1.02 / 2.52 | 0.62 / 1.45 | 0.44 / 1.02 | 0.25 / 0.42 |
| 22 (M=44) | 138 / 1.3e6 | 3.6 / 5.6 | 1.87 / 2.77 | 0.83 / 1.23 | 0.49 / 0.75 | 0.34 / 0.53 | 0.15 / 0.23 |
| 30 (M=60) | 96 / 170 | 3.3 / 3.8 | 1.74 / 2.04 | 0.78 / 0.94 | 0.46 / 0.57 | 0.31 / 0.40 | 0.13 / 0.19 |
The old §6 used d(48) = 0.18 and d(72) = 0.068. The coupled d is **10–40× larger at k₀=48** and **6–15× larger at k₀=72**.

## 3. Consequence for the Schur closure (θ < 1 ⇔ g_B < g_B* = 1/(5.76 d), E=1)
| k_min (M) | k₀=48 | 56 | 64 | 72 | 100 |
|---|---|---|---|---|---|
| 15 (M=30) best/worst | 0.074 / 0.024 | 0.17 / 0.069 | 0.28 / 0.12 | 0.40 / 0.17 | 0.70 / 0.41 |
| 22 (M=44) | 0.093 / 0.063 | 0.21 / 0.14 | 0.36 / 0.23 | 0.52 / 0.33 | 1.13 / 0.75 |
| 30 (M=60) | 0.10 / 0.085 | 0.22 / 0.19 | 0.38 / 0.30 | 0.56 / 0.43 | 1.29 / 0.92 |

**Key finding (PROVED given the formulas; numbers INDICATIVE): k₀ = 48 is NOT enough for the full NK closure.** It makes the tail 𝒟 invertible (μ_Q, μ_S > 0), but θ<1 then needs g_B ≲ 0.02–0.1. The heuristic g_B ~ 0.1 (≈ 1/(kΩ)) fails at k₀=48 for every M ≤ 60. The recommendation of TAILJOINT and SCHURD ("k₀ ≥ 48") is therefore corrected to:
- **k₀ ≥ 64** if g_B ≈ 0.1 (θ = 0.26–0.84).
- **k₀ ≥ 72 at M ≥ 44** if g_B ≈ 0.3 (θ = 0.54–0.92).
- **k₀ ≈ 100 at M ≥ 44 (best case)** if g_B ≈ 1. It is not robust even there (worst-case θ = 1.1–1.3).
Raising M from 30 to 44 or 60 helps only by a factor of 1.2–2 in g_B*. **k₀ is the effective lever; M is secondary.**

## 4. NK radius budget (ASM_SCHURE §4 formula; a = 75, a⁽⁰⁾ = a worst case, b = c = 2.4, E = 1)
‖F‖-cap = 1/(2B²) is given for (C_ω, ‖x̄‖_X) = (2.22, 6.35) / (7.5, 13). The radius r = 2B‖F‖ is evaluated at the expected ‖F‖ = 1e-10 (not measured).
| case | θ | B | ‖F‖ cap | r at 1e-10 |
|---|---|---|---|---|
| M=30, k₀=64, g_B=0.1, best | 0.36 | 6.9e3 | 1.1e-8 / 4.2e-10 | 1.4e-6 / 6.9e-6 |
| M=30, k₀=72, g_B=0.1, worst | 0.59 | 1.5e4 | 2.2e-9 / 8.9e-11 | 3e-6 / 1.5e-5 |
| M=44, k₀=72, g_B=0.1, worst | 0.31 | 5.9e3 | 1.4e-8 / 5.7e-10 | 1.2e-6 / 5.9e-6 |
| M=44, k₀=72, g_B=0.3, best | 0.58 | 7.6e3 | 8.6e-9 / 3.4e-10 | 1.5e-6 / 7.7e-6 |
| M=44, k₀=100, g_B=0.3, worst | 0.40 | 4.6e3 | 2.3e-8 / 9.2e-10 | 9.3e-7 / 4.7e-6 |
| M=60, k₀=100, g_B=1, best | 0.78 | 1.1e4 | 4.5e-9 / 1.8e-10 | 2.1e-6 / 1.1e-5 |
(Full grid: asm_k0plan_eval.py output.)
- B grows from the old 5.8e2–9e2 to **4e3–1.5e4**. The ‖F‖ cap falls to **~1e-9 to 2e-8** in the optimistic C_ω column and to **~1e-10 to 1e-9** in the pessimistic one. That is **at or below the ASM_THEOREM §11 working target of 1e-9** and close to the expected residual of 1e-10. The margin is at most 1–2 decades, and zero in the pessimistic column.
- The radius is harmless: r ≲ 5e-5 ≪ ‖v̄₁‖ ≈ 0.185, so non-triviality (I5) holds. The St half-width is r/π ≲ 2e-5.
- The dominant factor in B is a = 75, through B_Q = d(1 + cB_P) and β₀. Reducing a (or a⁽⁰⁾) moves the cap quadratically. ccert_ must supply a⁽⁰⁾ and g_B.

## 5. ASM_THEOREM parameter choice (replaces "k₀ = 36, M = 30" in N5.1/N5.3 and §11)
- **Plan: k₀ = 72, M ≥ 44 (primary); fallback k₀ = 100.** Working target ‖F(x̄)‖_Y ≤ 1e-10 (was 1e-9) unless a⁽⁰⁾ ≪ a is shown.
- Cost: the finite block grows linearly in k₀ (×2 over 36). M 30→44 is ×1.5 in the angular modes. This is a forward-team (spec_/ccert_) sizing matter and is not evaluated here.
- g_B must be reported at the chosen k₀; the decision tree is §3.

## 6. Caveats that dominate these numbers (honest)
1. **H4 on the actual domain.** ASM_H4EXT PROVED that the unweighted k_min on 1<r<100 is (M+1)/(2R) = 0.155, not 15. So every d above (k_min = 15/22/30) is conditional on a WEIGHTED H4 replacing κ by κ_w, which is not yet transferred into TAILJOINT/SCHURD. With A≈5000, κ_w<1 needs M≥78. **If A≈5000 is right, M ≥ 78 is forced, independent of k₀.** This is the biggest open item.
2. E_ts, E_st (L² → P-norm conversion) are MISSING; the tables take E=1. Any E>1 multiplies θ.
3. a, c_osc, G_h, U, G, C, g_B and a⁽⁰⁾ are all INDICATIVE or MISSING. d_S is still awaiting its referee.
4. The R-b path (ASM_SCHURE §6) additionally needs the e-row of 𝒟⁻¹. This is not covered here.

## Status
PROVED: the substitution d = min(d_Q, d_S) into the SCHURE master formula, and the monotone consequences (g_B* ∝ 1/d; k₀=48 insufficient at g_B ≥ 0.1). INDICATIVE: every number. MISSING: see §6.
MORNING_RUNS: no entry. No small computation is certain to close a gap here, because the binding unknowns (weighted H4, g_B, a⁽⁰⁾, E) are mathematical or come from forward-team outputs.
