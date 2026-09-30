# 234. Group A: the f₀ sups in D-units (explicit Oseenlet part + remainder); D_L quad row, ε_ell and the Neumann defect redone

Parameters as 227: Re 65, ν = 2/65, R₀ = 200, a = 1/(2ν) = 16.25, z₀ = aR₀ = 3250. D = 1.3635 (chain) and D = 1.4557 (R = 200 orbit Cd), A = D/√(4πν) = **2.19276 / 2.34104**.
Trigger: Referee 227. The f₀ sups are per unit ‖q‖_e, and the chain forces ‖q‖_e ≥ D/0.37656 = 3.62. So sup f₀ ≥ 7, while the physical value is ≈ A.
Scripts (scratchpad `a234/`, OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077 PPL_D=1.3635):
- `fD234.py`: arb k-sups plus IND τ-sups, 14 s.
- `rem234.py ORBIT.npz D radii…`: float, IND.
- `eell234.py`: 227's assembly with the sups supplied in absolute units.

## 0. Finding before any numbers: 227's F-rows omit the drag part
- 212 l.80 says the mass is carried by f₀ = A G[τ] (exact Oseen). But 198/227's F₀…F₃ are f0off/r8a bounds on the **data-driven** field only: the Oseen field of q, plus the Poisson correction at zero interior trace.
- The drag-carrying part of the trace was never in the rows.
- So the correct absolute row is F_k ≤ (explicit drag part) + (data part). 227's table used the data part alone, per ‖q‖_e = 1.
- This is a second defect of 227, on top of the referee's unit issue. The two partly offset each other: the true data part is much smaller than 1.931‖q‖_e (§2).

## 1. Explicit part f_D. Status: definition and exactness **CLOSED**; k-sups **CLOSED (arb)**; τ-sups **CLOSED (IND)**, and negligible

**Definition.** f_D := D√x Φ(x, y) with Φ = (2πν)^{−1}e^{ax}K₀(ar), the whole-plane Oseenlet with its source at the origin (outside x ≥ R₀).
- Slice flux is exactly D for every x > 0 (227 §1.1: m(t) = 1 for t > 0).
- It is an exact Oseen solution on x ≥ R₀ and decays, so the half-plane problem reproduces it: P[f_D|_{R₀}] = f_D.
- As τ → ∞, f_D → A·G(η).

**Split.** f₀ = f_D + f_r, where f_r solves the same half-plane problem with:
- the same data q;
- trace τ_r := f₀(R₀) − f_D(R₀). Its mass is 0 whenever the trace mass is D; the mass defect goes to the border Q as in 218.

**k-sups (arb).** These use the subordination bound of 227 §2.1 at t = X (not X/2). With ρ_p(z) := √(2z/π)e^zK_p(z):
  sup_η|∂_η^k f_D| ≤ A·c_k2^{−k}·ρ_{k/2}(aX) = A·sup|G^{(k)}|·ρ_{k/2}(aX).
- ρ₀ increases to 1, so the sup over X is exactly A.
- ρ_{1/2} ≡ 1.
- ρ₁ and ρ_{3/2} decrease in X, so they are worst at X = R₀.

| k | sup\|G^{(k)}\| | ρ(aR₀) | sup\|∂^k f_D\|, D = 1.3635 | D = 1.4557 |
|---|---|---|---|---|
| 0 | 1 | → 1 (0.99996 at R₀) | **2.19276** | 2.34104 |
| 1 | 0.428882 | 1 | **0.94044** | 1.00403 |
| 2 | 0.5 | 1.000115 | **1.09651** | 1.17065 |
| 3 | 0.487946 | 1.000308 | **1.07028** | 1.14265 |
| E₁ = sup\|η∂f_D\| | 2/e (sup\|2w²e^{−w²}\| inside the subordination integral) | ρ₀ ≤ 1 | **1.61335** | 1.72244 |

**τ-sups (IND).** From the exact closed form f_D = D√x(2πν)^{−1}e^{z}K₀(zρ), with ρ = √(1 + νη²/x) and ∂_τ = x∂ₓ|_η:
  ∂_τ f_D = f_D[½ + z − z(1+ρ²)/(2ρ)·K₁/K₀(zρ)] = O(νη⁴/x)·f_D.
mpmath (dps 30), η ∈ [0, 20]:

| X | sup\|∂_τ f_D\| | sup\|∂_η∂_τ f_D\| | sup\|∂²∂_τ\| | sup\|η∂_τ\| | sup\|η∂∂_τ\| | sup\|∫∂_τ f_D\| |
|---|---|---|---|---|---|---|
| 200 | 5.2e-5 A | 7.2e-5 A | 9.5e-5 A | 1.5e-4 A | 1.6e-4 A | 8.6e-5 A |
| 400 / 800 | halves per doubling (∝ 1/X) | | | | | |

The assembly uses 1e-3 A for every τ-row of f_D (6× margin). **The τ-sups, which dominate 227's α₁ (Â_τ, C_τ, F₁τ), have no drag part at all. They come entirely from f_r.**

## 2. The remainder f_r. Status: rigorous route **REDUCED** (it exists but is lossy: the same per-‖q‖_e constants); size **IND**; R = 200 value **POD**

**Rigorous route.** Apply 227 §2.2 verbatim to f_r:
  sup|∂^k f_r| ≤ M_k′‖q‖_e + max(2^{(k+1)/2}(S_r^{(k)} + M_k′‖q‖_e), c_k^P(L_f(τ_r) + 1.82795‖q‖_e)),
with S_r^{(k)} := sup|∂_η^k τ_r|.
- The split removes the drag from the trace. It does **not** shrink the ‖q‖_e term. q is the Reynolds-stress curl, not the drag, and none of it is "drag-carrying".
- So in D-units F_k ≤ A·g_k + (1.931, 2.007, 5.216, 9.512)_k·‖q‖_e + trace-remainder terms.
- Absolute ‖q‖_e: IND 3.6–4.4 on single rings r 20–60 (N192); 2.0–6.4 (N384); 8.9 on the 218 band sup [10,20]. It is not converged near the cut, and the r = 80–95 values of 10–59 are cut-off artefacts.

**IND size of what is actually there** (`rem234.py`, sector |θ| ≤ 0.6, mean flow of `db_orbit_R100_*`). Here f = √x(1 − U).

| r | sup\|f\| / \|f′\| / \|f″\| / \|f‴\| | sup\|f − f_D\| (k = 0..3) | sup\|f_τ\| / \|f_τ′\| | ‖q‖_e (ring) |
|---|---|---|---|---|
| 40 (N192/N384) | 1.33 / 0.35 / 0.27 / 0.17 | 0.86 / 0.64 / 0.83 / 0.90 | 0.74 / 0.38 | 3.56 / 2.01 |
| 60 | 1.64 / 0.51 / 0.37 / 0.22 | 0.55 / 0.51 / 0.73 / 0.82 | 0.64 / 0.34 | 4.36 / 6.36 |
| 80 | 1.78 / 0.56 / 0.37 / 0.21 | 0.42 / 0.48 / 0.73 / 0.89 | 0.45 / 0.35 | (cut-off) |
| 95 | 1.78 / 0.56 / 0.35 / 0.19 | 0.42 / 0.51 / 0.75 / 0.93 | 0.43 / 0.30 | (cut-off) |

Extra rows on the full f (r 60–95, max over both grids):
- E₁ = sup|ηf′| = 1.68
- B₀ = sup|∫₀^η f_τ| = 1.33
- F₂τ = 0.30
- E₁τ = sup|ηf_τ′| = 6.85 (grows with r: sector-edge tail, not trusted)

Readings:
- (a) **The physical f is below the Oseenlet**: sup f ≈ 1.79 < A = 2.19. The slice flux ∫(1 − U) is 1.22–1.26 on this R = 100 orbit, below D, and there is a virtual-origin widening. So f_r is not small in the sup norm: sup|f_r| ≈ 0.42 (19% of A) and sup|f_r‴| ≈ 0.93 (87% of sup|f_D‴|). It decays slowly (0.86 → 0.42 from r = 40 to 95).
- (b) **Loss of the rigorous route.** The data part bound is 1.931‖q‖_e ≈ 7–8 at ‖q‖_e ≈ 4, against a measured total remainder of 0.4–0.55. That is a **factor 15–20 loss**. For the τ-sups the loss is 6.80‖q‖_e ≈ 27 vs 0.74, a factor 35. The loss sits in the per-‖q‖_e constants: the wp-far piece uses ∫|q|, while q = curl g cancels. It does **not** sit in the unit choice.
- (c) Lever, **not executed**: integrate by parts once on the far piece, u_far = ∫_{E_far}(g₂Φ_t − g₁Φ_y) + ∮_{arc r=R₀, s<X/2}(g×n)Φ + (line s = X/2 term). The kernels are one derivative higher, and 227's subordination constants give them. Order estimate: the gain is only the cancellation, since ‖g‖ ≈ √(νR₀)‖q‖ and sup|∇Φ| ≈ sup|Φ|/√(νX). It is therefore not a certain win. It needs a g-envelope row (IND) and the arc-flux row.

**POD (R = 200 orbit, Cd 1.4557):**
```
cd final_proof/scripts; OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 \
  python3 <scratch>/a234/rem234.py db_orbit_R200_<grid>.npz 1.4557 100 120 150 180 190
```
Run it on two grids. The rows needed are sup|f_r^{(k)}|, the τ-rows, and ‖q‖_e at r ∈ [100, 190]. These are proxies for x ≥ R₀ = 200. The true x ≥ R₀ values also need the interior-certificate trace (S_r^{(k)} rows, POD as in 227).

## 3. Redone D_L quadratic row, ε_ell, Neumann (`eell234.py`)
Setup:
- Same formulas and coefficients as 227: C_LT 1.44877, D_L^data 2.5 D̂, m3, c_h, Γ_win 1.8364.
- The F-rows are now in **absolute units**. f₀ is absolute and the k₁ rows are per D̂, so λ = D_L/D̂ is consistent.
- Missing rows use the same planning fill as 227: E₀τ = 1.72 F₀τ.

| scenario | F₀ / F₁ / F₂ / F₃ | F₀τ, B₀ | α₁, α₂ | Neumann at t = 1 | t = 8.5 | t = 31.1 | **Neumann < 1 iff t <** |
|---|---|---|---|---|---|---|---|
| 227 as printed (per ‖q‖_e = 1, no f_D) | 1.93 / 2.01 / 5.22 / 9.51 | 6.80, 6.42 | 119.4, 13.8 | 0.295 | 0.725 | 2.00 | 13.3 |
| **R**: f_D + per-q rows × 3.62 (rigorous structure, floor) | 9.18 / 8.21 / 19.98 / 35.50 | 24.6, 23.2 | 445, 56 | **0.999** | 2.23 | 5.81 | **1.01** |
| R: f_D + per-q rows × 9 (218 band ‖q‖_e) | 19.6 / 19.0 / 48.0 / 86.7 | 61.2, 57.8 | 1088, 131 | **2.56** | 5.27 | 13.1 | **0 (fails)** |
| f_D alone, D 1.3635 (remainder 0) | 2.19 / 0.94 / 1.10 / 1.07 | ~0 | 12.8, 6.4 | 0.127 | 0.415 | 1.28 | 23.8 |
| f_D alone, D 1.4557 | 2.34 / 1.00 / 1.17 / 1.14 | ~0 | 13.7, 6.8 | 0.131 | 0.426 | 1.31 | 23.1 |
| **E**: f_D(1.3635) + f_r IND (r ≥ 60) | 2.74 / 1.45 / 1.85 / 2.00 | 0.74, 1.34 | 29.6, 9.8 | **0.168** | 0.517 | 1.56 | **18.9** |
| E: f_D(1.4557) + f_r IND | 2.89 / 1.52 / 1.92 / 2.07 | 0.74, 1.34 | 30.5, 10.2 | 0.172 | 0.528 | 1.60 | 18.5 |
| P: physical f, IND orbit sups | 1.79 / 0.57 / 0.37 / 0.22 | 0.74, 1.33 | 18.8, 4.4 | 0.124 | 0.381 | 1.15 | 26.7 |

Readings:
- In D-units with the IND remainder (row E), D_L^quad = 35.4 D̂ at t = 1, against 84 (227) and 355–955 (rigorous route). The quad row is now **2.4× below 227 as printed**, and 10–27× below the rigorous per-q route.
- Neumann closes for **t = D_τ/D̂ < 18.9** (D 1.3635) or **< 18.5** (Cd 1.4557). The physical-f scenario gives t < 26.7.
- At the only IND t available (t ≈ 31–35, R = 100, unconverged per 218) **it still fails** in every scenario: E 1.56–1.75, P 1.15–1.29. At t = 31.1 the failure comes from λ_ε (91.4) + quad (295) through a_L·λ, and from a_T·t (0.283 of ε/D̂ = 0.85).
- The t-dependence now dominates. Even f_D alone (no remainder) fails at t > 23.8. **So the Neumann step is decided by D_τ/D̂ (the δ_τ^q row), no longer by the f₀ unit.**

## Summary
| item | status | key numbers |
|---|---|---|
| 0 227 F-rows omit the drag part | **finding** (structure) | F-rows were data-part only; the A G[τ] part of 212 l.80 was never in D_L^quad |
| 1 explicit f_D = D√xΦ, k-sups | **CLOSED (arb)** | A·(1, 0.42888, 0.50006, 0.48810): 2.19276 / 0.94044 / 1.09651 / 1.07028 (D 1.3635); 2.34104 / 1.00403 / 1.17065 / 1.14265 (D 1.4557). E₁ ≤ 2A/e = 1.613 / 1.722 |
| 1 f_D τ-sups | **CLOSED (IND)** | ≤ 1.6e-4 A at R₀, ∝ 1/X. The τ-rows carry no drag part |
| 2 remainder, rigorous | **REDUCED** (formula exists; lossy) | the per-‖q‖_e constants are unchanged. The data part is 1.931‖q‖_e, ≈ 15–20× the measured remainder (τ-rows ≈ 35×). The IBP/curl lever is formula-level only, not executed |
| 2 remainder, size | **CLOSED (IND)** R = 100 stand-in; **POD** R = 200 | sup\|f − f_D\| (k 0..3) ≤ 0.55 / 0.51 / 0.75 / 0.93 (r ≥ 60); τ 0.74 / 0.38; physical sup f 1.79 < A |
| 3 D_L^quad, ε_ell, Neumann | **REDUCED** (IND remainder, planning E₀τ) | E: quad 35.4 D̂, Neumann 0.168 at t = 1; closes iff t < 18.9 (Cd 1.4557: 18.5). Rigorous per-q route: t < 1.01 at ‖q‖_e = 3.62, fails at 9 |
| Does Neumann close? | **NO (not proved); conditionally yes for t < ~19** | D-units remove 227's ‖q‖_e blow-up at the IND level. A rigorous D-unit remainder bound (lever 2(c), or a direct certificate of f_r on the R = 200 orbit) and t = D_τ/D̂ < 18.5 are both still needed. At the IND t ≈ 31 it fails (1.56). The binding row is now δ_τ^q, not the f₀ unit |

## Referee 234/235/236/237 (on 234)
Reruns: `eell234.py` reproduces every Neumann row (E: t < 18.49 at Cd 1.4557; P: t < 26.66). f_D k-sups checked by hand: sup|G′| = e^{−1/2}/√2 = 0.428882, G″(0) = ½, ρ_{1/2} ≡ 1 (K_{1/2} closed form). Accepted.
- **§0 drag omission: ACCEPTED as a real defect.** 227's F-rows are f0off/r8a bounds on the q-driven field with zero interior trace, so the trace mass D (the part carrying A·G) is absent. The split f₀ = f_D + f_r is correct: f_D is an exact decaying Oseen solution on x ≥ R₀, so P reproduces it.
- **Caveat on the IND remainder (§2).** The R = 100 stand-in has slice flux 1.22–1.26 ≠ D. So "f − f_D" includes a mass mismatch ≈ (D − 1.24)·G/√(4πν) ≈ 0.2 in sup. That is a cut-off artefact, not remainder physics. Row E therefore mixes model error into f_r. It is probably conservative in F₀ and not controlled in F₃.
- **The Neumann verdict hinges on the unproved rows.** Rigorous row R closes only for t < 1.01. The decision is D_τ/D̂: 237 §4.2 gives the IND model value δ_τ^q = 1.40, and the extension gives 1.4–2.8. Against E's threshold 18.5 that is a factor 7–13. But the claim is only IND/REDUCED. Status **REDUCED**, as stated.
- **IBP lever (§2c): plausible, but no gain is shown.** The doc's own scaling (‖g‖ ≈ √(νR₀)‖q‖ against a √(νX) loss in sup|∇Φ|) cancels to O(1). The real loss is the ∫|q| absolute-value step. A signed/oscillation bound (q = curl g with g oscillation-averaged) is what is needed, not one IBP. I rate it an unlikely win.
- **Propagation (new):** the per-q values 1.931 / 2.007 are also the inputs of c in 228/236/237 (c = 0.0707(1.931 + 2.007 + C_τ)). They are D̂-unit-inconsistent in the same way (see Referee on 237).
