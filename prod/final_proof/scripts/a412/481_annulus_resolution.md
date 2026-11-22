# 481 — The glue annulus: why A2 as designed does not close, and the repaired design

## 1. The tension inside A2 (457/459)

The inner velocity energy χ²|v|² lives on D ∪ [b, b+L]. Three terms fight over the width L:

| term | size (per unit time, relative to energy) | wants |
|---|---|---|
| wall pressure J_w (478/479) | 37 P_{b,L} ≈ 0.037 at b = 7, L = 40; ∝ 1/(Lb) | **large L** |
| interior pressure J_int, from Δp = −2∇·(v·∇U) | ≲ 2 C_CZ \|∇U\|/L on the annulus (≈ 0.3 in the wake, ≈ 0.04 off it at r = 7) | **large L** |
| strain anti-damping of χ²\|v\|² on the annulus (479 §3) | s ≈ 0.1–0.3 in the wake, plus *no diffusion gap* for low modes anywhere on the annulus | **small L**, or a count over r < b + L |

The third row is decisive. Off-wake, the velocity energy has no damping at low modes, because nothing like ηU_x acts on it. So the annulus must sit inside the Dirichlet count domain: the counts must be done on D′ = {r < b + L}.

With L = 40 that gives |D′| ≈ 6900 and a Weyl δ-part alone of about 1400 modes at δ = 0.1. **A2 with L ≈ 40 is not affordable. With small L it fails on J_w and J_int. As designed, it does not close.**

## 2. Repair (i): move the wall-pressure functionals into P (kills the 1/(Lb) constraint)

Per Fourier mode, J_w(v) = Σ_m c_m(v) ℓ_m(v), where:
- c_m(v) ∝ νω_m(1) is the wall vorticity, which is unbounded on L² but bounded on X (478);
- ℓ_m(v) = ⟨2χχ′ r^{−|m|} e^{imθ}, v_r⟩ = ⟨g_m, v⟩, with g_m smooth and compactly supported in the annulus, Leray-projected.

Add g_m for |m| ≤ M_g to P. M_g ≈ 4–6 suffices, because the remaining modes carry the factor b^{−|m|}. Then ℓ_m(q) = 0 for q ∈ Q, and:
- J_w(q) = 0 exactly on Q;
- the cross term c_m(q)ℓ_m(p) is a P–Q coupling. In 469's per-step lemma it enters only through κ and c, at order τ², because |p| = O(cτ) for Q-started data.

**So the wall-pressure term no longer constrains L.** The cost is 2M_g + 1 ≈ 10 extra slow functionals.

## 3. Repair (ii): a moderate L, with the count on D′ = {r < b + L}

Now only J_int, which is ∝ |∇U|/L, and the count on D′ remain.

| b + L | count at δ = 0.1 (Galerkin; Weyl scaling of the b = 14 data) | J_int in the wake ≈ 0.6/L |
|---|---|---|
| 12 (L = 5) | ≈ 110 | 0.12 ✗ |
| **17 (L = 10)** | **≈ 215** | **0.06**, marginal against δ/2 = 0.05 |
| 22 (L = 15) | ≈ 360 | 0.04 ✓ |

J_int need not be bounded crudely. It is a *quadratic form* in v supported on the annulus: the pressure solve is linear, ⟨χχ′ p_int[v], v_r⟩. **Put it into the comparison form as a matrix.** Galerkin-assemble it alongside ν|Δψ|² − ⟨s∇ψ,∇ψ⟩ on D′. Then it shifts the count, typically by a fraction of the annulus-sector modes, instead of the margin.

## 4. Revised architecture and cost (estimate)

- **Z1′** = Dirichlet velocity count on r < 17, with the interior-pressure form included.
- **P** = slow modes (≈ 215 × 1.3 rigorous ≈ 280) + g_m (≈ 10) + mid slow (≈ 21).
- **Glue annulus** [7, 17]: only J_int, which is in the form, and the traction pairing (A1, exact).
- **Mid field** from x ≈ 7 as before, and Z3 as before.
- **Margin** δ = 0.1. K ≈ 7.6 (decay) + 5.5 (transit) ≈ 13 periods per column.
- **Cost** ≈ 2 · 310 · 13 ≈ **8·10³ validated period-integrations** (forward + adjoint). That is about 3.5× the 474 figure. The 474 figure was built on the unclosed A2.

## Status

| item | status |
|---|---|
| A2 as in 457/459 | **does not close** (this doc) |
| repair (i) | [P], short argument above |
| repair (ii) | [C]: needs the D′ count with J_int inside the form (cheap Galerkin run, then the 464 machinery) |
| overall | **feasible but more expensive: ≈ 8·10³ period-integrations** |
| further savings | angular grading of L, with a thin annulus off-wake where \|∇U\| ≈ 2/r² is small. That could cut \|D′\| a lot. [idea] |
