# 335: replacing 334's assumed Λ = 1.071 in route (C). Route (C) still closes at x₁ = 330, but only just. 345 is marginal and 360 FAILS

Scripts (`a330/`):
- `lambda335.py` runs Part A in arb and Part B as a float adversarial check, in under 1 s. Env `LI` sets the interval loop gain L_I (default 1.071).
- Logs: `lambda335.log` (L_I = 1.071 and 1.019) and `C345_335.log` (route C chain at x₁ = 345, via item4_334 with SHIFT334).
- Output: `lambda335.json`.

## 0. Two corrections to 334's Λ
1. **The linearised k-equation does not grow on I = [τ₀, τ₁].**
   - At level 3, d‖w‖²/dτ = 2⟨Lw, w⟩_w + 2⟨L(Pk + S), w⟩_w = −2Q(w) + …, and this is exact.
   - Level 3 uses the L²_w energy of w = Lk. That is why 299's commutator (the level-2 Q′ ≠ 2⟨k_τ, −Lk⟩) does not arise.
   - With (P) and the gap: dX²/dτ ≤ −gρ₀X² + N₃(S)²/ρ₀, where ρ₀ = 1 − sup_I a₃ = 0.225. The bound sup_I a₃ = a₃(τ₀) = 0.775 holds because the rows are nonincreasing.
   - So the homogeneous rate is **Λ_lin = −gρ₀/2 = −0.1092 < 0** (arb). Nothing inflates through the linear part.
2. **The loop on I is not Volterra.** The Biot–Savart Schur row κ_j is two-sided (j ∈ [−J, J], elliptic in x). Interval and chain are therefore coupled in both directions, and "Picard factor e^{Λδ} with Λ = loop gain" has no derivation. A loop gain is not a rate.

The quantity that is actually needed is the inflation of the chain readouts caused by the energy that builds up on I. It is derived next.

## 1. The derivation (Part A, arb arithmetic)
**Interval energy.** Start from X(τ₀) = 0 (304 §2.5). Then
  X(τ₁)² ≤ (1 − e^{−gρ₀δ})/(gρ₀²) · sup_I N₃(S)².

**Coupling into the chain at τ₁.** The chain uses rows(s + δ).
- The readouts n₀, n₁, LkJ and m₂ are each ∝ √Gw² (plus constants).
- The interval enters only as the initial energy X(τ₁)²e^{−g∫ρ}, together with the part of each unit window that lies in I. Both are bounded by the same ∫_I N²/ρ₀.
- The chain's own floor is Gw²(t) ≥ 1/ρ_lo(t), with ρ_lo(t) = 1 − d₃ − (a₃(τ₁) − d₃)e^{−t/2}. This holds because AG ∝ ε(s) and M ∝ e(s), and both are ≤ e^{−t/2}.
- Hence the relative extra energy is
  γ = X(τ₁)²/supN² · sup_t ρ_lo(t)e^{−g∫₀^tρ_lo},
  where the sup is taken by an arb cell scan over t ∈ [0, 40] with h = 1/200.

**Interval source.** N_I ≤ data + L_I·(inflated readouts). The fixed point gives W² = 1 + γL_I²W², so W = (1 − γL_I²)^{−½}.

**Effect on the chain:**
- The loop becomes L_C·W.
- The data Y is multiplied by W.
- Z2_00 and Z2_def are multiplied by W². This is conservative, since they are at most quadratic in the readouts.
- **Λ_eff := ln W/δ.**

## 2. Route (C) rerun with the derived factor
| x₁ | δ | a₃(τ₁) | L_C | γ | W | **Λ_eff** | **loop L_C·W** | Z2 | threshold ·K_tr | Z1_max |
|---|---|---|---|---|---|---|---|---|---|---|
| 330 | 0.0953 | 0.717 | 0.8915 | 0.157 | 1.104 | 1.041 | **0.984 ok** | 1990 | 0.853 | **0.077** |
| 345 | 0.1398 | 0.696 | 0.8556 | 0.233 | 1.168 | 1.113 | **0.9996 (marginal)** | 1987 | 0.901 | 0.051 |
| 360 | 0.1823 | 0.676 | 0.8258 | 0.308 | 1.244 | 1.197 | **1.027 FAIL** | 1998 | 0.964 | 0.018 |

Notes on the table:
- **L_I = 1.071** is the static loop gain and is used throughout the table. With the time-resolved L_I = 1.019 (334-A argmax window), the loops become 0.974 / 0.983 / 1.0015 and Z1_max becomes 0.083 / 0.062 / 0.035.
- **b0_A** is the route-C chain value times W: 54.6·1.104 = 60.3 at 330, 52.6·1.168 = 61.4 at 345, 51.0·1.244 = 63.4 at 360.

**Reading.**
- 334's "the gain is in the threshold only" was wrong. The interval feeds the **loop** by the factor W.
- The optimum moves to the low end of 334's range. **x₁ = 330 closes with a loop margin of 1.6%**, and 360 fails.
- Λ_eff ≈ 1.04–1.20 happens to be close to 334's assumed 1.071. 334 got roughly the right size of number for the wrong reason, and applied it only to the threshold.

## 3. Adversarial check (Part B, float, h = 0.004, |η| ≤ 150, r8c weight)
The base coefficients are c, c′ and b from the closed form: Gaussian, x_v 29.9, and the five measured modes, at s = 0, ln 1.1 and ln 1.2. The test functions k are:
- the 299 tail bumps 12/24, 20/40 and 40/80;
- the straddlers 6.5/13 and 7.2/10.2;
- core sin(kη)e^{−η²/16} for k = 2, 6, 15, made flux-free;
- G‴, G⁽⁵⁾, G‴ + 3G⁽⁷⁾;
- η³e^{−η²/8}.

| s | Δa₃ (bound) | max Σ\|⟨L(e c_i k_i), w⟩\|/Q(w) | min Q(w)/‖w‖² (vs g 0.9709) |
|---|---|---|---|
| 0 | 0.340 | 0.0021 | 1.000 |
| δ(330) | 0.282 | 0.0016 | 1.000 |
| δ(360) | 0.241 | 0.0017 | 1.000 |

- No violations. The N₃ row bound is about 150× loose on these witnesses, and the gap holds.
- The κ-fold piece and c_dat are not in the test. That makes the test weaker, not the bound.
- This is not an optimiser search; 304's Galerkin maximiser was not rerun with the M terms.

## 4. Status (honest)
| item | status |
|---|---|
| Λ_lin < 0 on I (level 3, given a₃ < 1) | **PROVED** (structure plus arb), conditional on the a₃(τ₀) = 0.775 planning value (POD x_v/modes, IND c_dat) |
| Interval energy bound and γ, W | arb arithmetic on planning inputs (a₃(τ₁), L_C, L_I). The Gw-floor/√-scaling coupling is a **derivation at planning level**: the window bookkeeping is not re-derived cell by cell in agrp_unified |
| Level 1 (Γ) | not inflated. 270's Γ is already exact Duhamel in s from τ₀, and route C keeps ε(s) at τ₀ |
| Route (C) | **closes at planning level only at x₁ ≈ 330** (loop 0.984, Z1_max 0.077). 345 is marginal, 360 FAILS. **This is fragile**: a 1.6% loop margin with inputs that are themselves POD/IND |
| Next | implement the interval coupling inside the chain (window() returning interval readouts instead of None, plus an initial-energy term in Gw²). This would replace the crude fixed-point W, which double-counts the window overlap and the initial energy as one channel at the worst t |
