# 113 — k ≠ 0 wake reference WITH pressure: elliptic, signed, operator norms

2026-09-28, round v22. Answers REFEREE "108–112" on 111: (i) the u₁→u₂ return path must include the pressure (−∂₂Φ coupling), (ii) no one-way marching, (iii) report ‖K‖, ‖K^m‖ or a renormed norm, not ρ. Owned: this doc, `scripts/wknp_*.py`, `scripts/wknp_*.jsonl/log`. Nothing else edited. All numbers are **float, IND**. The base flow is the drag-1.36 Oseen far wake, as in 111 (**ASSUMED**).

## 0. Verdict

- **Pressure matters.** With Leray, ρ(K) rises about ×10 over 111's one-way model: 0.011 → 0.11 at k = 1, R₁ = 100. This confirms the referee's reading that the model's nilpotency was an artefact. It still stays well below 1.
- **k ≥ 2: ‖K‖_{L²} < 1 directly** at R₁ = 30 and R₁ = 100, with no renorming.
- **k = 1, R₁ = 100: ‖K‖ = 0.80.** Refinement moves it to 0.82, and the extrapolated value is ≲ 0.89. This is < 1 in plain L².
- **k = 1, R₁ = 30: ‖K‖ = 1.50 > 1.** Diagonal renorming reaches only 1.25, and the powers are ‖K²‖ = 1.42, ‖K³‖ = 1.14, **‖K⁴‖ = 0.82, ‖K⁵‖ = 0.54, ‖K⁶‖ = 0.33**. It closes with an order-4 to order-6 parametrix, not with a plain Neumann series.
- **Not CLOSED.** The grounds: float numbers only; a finite window with u = 0 at inflow; L² rather than the 12/83 norm; an Oseen-wake plug-in.

## 1. Setup (`wknp_ops.py`)

Per harmonic k, the problem is on the window Ω_w = [R₁, R₁+L] × [−Y, Y], with u = 0 on ∂Ω_w:

  L_ref u = ikΩ̄u + ū₁∂₁u − νΔu + ∇p,  div u = 0   (ref **B** = 111's; ref **C** adds ū₂∂₂; ref **A** = transport ∂₁),
  B u = ū₂∂₂u + (u·∇)ū  (for A, also +(ū₁−1)∂₁u),  K = S B restricted to discretely div-free fields, with S = velocity part of L_ref⁻¹.

- **Discretisation.** MAC grid (staggered, exactly discrete-div-free output: |div Su| ≤ 4e-12), centred differences, a sinh-stretched y grid and a uniform x grid. The full saddle system is solved by banded LU (LAPACK zgbtrf) in column-interleaved ordering. This is the whole 2-D elliptic problem: ν∂₁² is kept, and there is no marching and no WKB.
- **Signed operator.** The kernels are signed; no absolute values are taken.
- **Norms.** Area-weighted L² on div-free fields. P_M is the M-orthogonal discrete Leray projector. ‖M^{1/2}K^mP_MM^{−1/2}‖₂ is computed by Lanczos on A^HA; the adjoint was checked to 1e-13.
- **Renormings.** w₁ = (x/R₁)^α on u₁ and w₂ = θ(x/R₁)^β on u₂. The search grid is α, β ∈ {−½, 0, ½}, θ ∈ {1, 3, 9}, refined in θ.
- **Window per k.** Let ℓ_k be the Oseen decay length and λ_k = 2π/(kΩ̄). Then L = min(300, max(3ℓ_k, 25λ_k)), hx ≈ λ_k/14 (capped at 1.0 at k = 1, i.e. λ/14), ny = 44, hy_min = 0.1–0.25, Y = max(15, 4√(4ν(R₁+L))). The spectral radius ρ comes from Arnoldi for k ≤ 4 at R₁ = 100 and from a power estimate elsewhere (±20 %; it is an estimate, not a bound).

## 2. Results (`wknp_summary.log`, `wknp_main/chk/largek/pow.jsonl`)

| k | R₁=100: ρ | ‖K‖ | ‖K²‖^{½} | ‖K³‖^{⅓} | best ‖DKD⁻¹‖ | R₁=30: ρ | ‖K‖ | ‖K²‖^{½} | ‖K³‖^{⅓} | best ‖DKD⁻¹‖ |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.11 | **0.797** | 0.653 | 0.579 | 0.716 (θ=1.5, β=−½) | 0.22 | **1.497** | 1.193 | 1.043 | 1.253 (θ=3, β=−½) |
| 2 | 0.083 | 0.255 | 0.235 | — | — | 0.20 | 0.546 | 0.478 | 0.443 | 0.507 |
| 4 | 0.042 | 0.082 | 0.080 | — | — | 0.11 | 0.194 | 0.180 | — | — |
| 8 | 0.019 | 0.023 | 0.023 | — | — | 0.047 | 0.063 | 0.062 | — | — |
| 16 | 0.0055 | 0.0059 | 0.0059 | — | — | 0.017 | 0.019 | 0.019 | — | — |
| 32 | 0.0016 | 0.0017 | 0.0017 | — | — | 0.0061 | 0.0065 | 0.0065 | — | — |
| 64 | 0.0007 | 0.0008 | 0.0008 | — | — | 0.0025 | 0.0027 | 0.0026 | — | — |
| 100 | 0.0004 | 0.0005 | 0.0005 | — | — | 0.0015 | 0.0016 | 0.0016 | — | — |

**R₁ = 30, k = 1, powers of K:**

| m | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| ‖K^m‖ | 1.50 | 1.42 | 1.14 | **0.82** | **0.54** | **0.33** |

The parametrix A_m = S Σ_{j<m}(−K)^j gives ‖(I+K)⁻¹‖ ≤ Σ_{j<m}‖K^j‖/(1−‖K^m‖), which is **28 (m = 4), 12.8 (m = 5), 9.6 (m = 6)**. The k = 32/64/100 rows use the resolved windows (L = 10/5/3.6, hx = λ/14). The earlier under-resolved L = 20 runs gave the same values to two digits.

**Controls and sensitivities (k = 1 unless noted):**
- **Old reference A with pressure** gives ‖K_A‖ = 4.78 at k = 1 and 2.72 at k = 4 (R₁ = 100), with ρ_A ≈ 0.8 at k = 1 and 1.43 at k = 4. This reproduces the 111/105 obstruction. The obstruction is **not** a marching artefact.
- **Ref C** (the full transport ū·∇ in the reference) gives 0.793 at R₁ = 100 and 1.471 at R₁ = 30. It is marginally better than B, so moving ū₂∂₂ into the reference does not help.
- **Window length L = 300 → 600** leaves ‖K‖ at 0.797 → 0.796 (R₁ = 100) and 1.497 → 1.496 (R₁ = 30). The worst window is the inflow window, and the norm does not grow with L. The log growth in 111 was an artefact of L¹_x.
- **Refinement ×1.4 in both x and y** gives 0.797 → 0.822 (R₁ = 100) and 1.497 → 1.541 (R₁ = 30); at k = 4, R₁ = 100 it gives 0.082 → 0.089. **This is not converged at 3 %.** Richardson extrapolation gives ‖K‖ ≈ 0.85–0.89 (R₁ = 100) and ≈ 1.58–1.65 (R₁ = 30). If ‖K⁴‖ carries the same relative drift, it ends up near 0.9–0.95, so m = 5 or 6 is the safe order.
- **Top singular vector at R₁ = 30** (`wknp_loc.py`): the input is 79 % u₂, with its x-median at R₁ + 14 and 90 % mass by R₁ + 38. The output is 36 % u₁. This is the pressure-mediated u₂ ↔ u₁ exchange against ∂₂ū₁ ≈ 5.35/x near inflow. It is interior and not a wall layer: the medians sit well away from x = R₁.

## 3. Reading

1. **The referee's point (R2 of 111) is correct.** The return path through the pressure exists and is O(1): ρ goes from 0.01 to 0.1–0.2 at k = 1–2. But it is **signed**, and it is nowhere near 110's absolute majorant (ρ ≈ 5 at k = 0, R₁ = 100). Cancellation in the pressure kernel is the difference.
2. **Diagonal (u₁, u₂) renorming buys only 10–16 %** (1.50 → 1.25, 0.80 → 0.72). This is consistent with 110 §5: a diagonal weight is nearly a similarity, and the excess is a genuine non-normal transient, not an artefact of the norm. The certified-able route at R₁ = 30 is ‖K^m‖, m = 5–6. At R₁ = 100 it is a plain Neumann series (margin ≈ 0.1–0.2 after the resolution drift).
3. **The k-uniform picture holds with pressure.** ‖K‖ ≈ 0.8·(1/k)^{1.6} at R₁ = 100 for k ≥ 2, and ‖K‖ ≈ 0.55·(2/k)^{1.5} at R₁ = 30. For k ≳ 30, K is essentially the multiplier (u·∇ū)/(ikΩ̄), of order |∇ū|/(kΩ̄), which can be bounded analytically.
4. **The Z₂ price** (REFEREE on 112) for R₁ = 30 is ×10–13 (m = 5–6) and must be booked. At R₁ = 100 the price is 1/(1−0.89) ≈ 9 in the worst extrapolation.

## 4. Status

| item | status | evidence |
|---|---|---|
| Elliptic ū₁-transport reference with pressure, signed, no marching, k ∈ {1,…,100} | DONE (float, IND) | wknp_ops.py; div, adjoint checks |
| Pressure return path quantified | ρ ×10 over 111, still ≤ 0.27 | §2 |
| ‖K‖ < 1, R₁ = 100, all k | YES (IND): 0.80 (≲ 0.89 extrapolated) at k = 1; ≤ 0.26 for k ≥ 2 | wknp_main/chk |
| ‖K‖ < 1, R₁ = 30, k ≥ 2 | YES (IND): 0.55 at k = 2 | wknp_main |
| R₁ = 30, k = 1 | REDUCED: ‖K‖ = 1.50, best diagonal renorm 1.25; ‖K⁵‖ = 0.54, ‖K⁶‖ = 0.33 → order-5/6 parametrix | wknp_pow.jsonl |
| Old reference A with pressure | FAILS (4.78 / 2.72 at k = 1 / 4) — 111's mechanism confirmed in the elliptic setting | wknp_chk |
| Certification | **OPEN.** Minimal missing input: (a) a converged (or a-posteriori bounded) discretisation, then an arb enclosure of ‖K^m‖ via verified LU/SVD; (b) the whole-exterior version (window localisation + core overlap in place of u(R₁) = 0); (c) transfer from L² to the 12/83 norm; (d) x̄ in place of the Oseen wake | — |

## 5. Self-referee

1. **Resolution.** There is a 3 % drift under ×1.4 refinement, and it is upward. Pe_cell = ū hx/ν ≈ 32 at k = 1 with centred convection. The grid is too coarse for a converged number, and the extrapolated values (0.85–0.89 and 1.6) are the honest ones. The R₁ = 100 margin survives the extrapolation; the R₁ = 30 plain-Neumann failure only gets worse.
2. **Window, not exterior.** u = 0 on the whole window boundary. The inflow condition replaces the E_ce/E_ec core coupling (112), and the lateral/outflow walls cut the 1/r pressure far field at Y = 15–35. L-doubling shows no change, but Y was not varied independently; at k = 1, Y moves together with L (28 → 35). A localisation lemma is needed: the exterior norm ≤ the max window norm + commutator terms. It is not written.
3. **L², not the proof norm.** NK (Thm 105-NK) uses the weighted sup/12-83 norm. The L² numbers show that the operator is small; they do not give that norm. Converting pays constants.
4. **ρ estimates.** Power iteration gives ±20 % for complex spectra (0.110 by Arnoldi vs 0.137 by power at k = 1, R₁ = 100). ρ is used only for orientation. Everything claimed rests on ‖K^m‖, which comes from Lanczos to tol 1e-3–1e-4 (relative).
5. **The renorming family is small** (α, β ∈ {−½, 0, ½}, θ ∈ [0.3, 18]). Non-diagonal (stream-function) norms were not tried. At R₁ = 30 the powers work anyway.
6. **Base flow ASSUMED** (Oseen wake, F = 1.36, source term). Near R₁ = 30 this plug-in is least faithful, and that is exactly where k = 1 binds.
7. **The claim "old A fails, B succeeds"** is robust. The claim "R₁ = 30 k = 1 closes at m = 5" rests on a 2-digit float that is 3 % under-resolved.
