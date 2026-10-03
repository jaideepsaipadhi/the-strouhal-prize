# 319 — The 312 street fold: η-resolved couplings, the inner Biot–Savart source, and the Theorem 305 B̂ erratum

Inputs: 312 (+Referee v67), 305 (Theorem 305), 289, 271 §1–3.
Scripts are in `scripts/a319/`. They use numpy float, so **every number is IND**, and every coupling is **MODEL**.
- `street319.py`: the 312 solver reduced to the continuation, with three additions.
  - **η modes.** It adds `NETA` Hermite modes per harmonic, in the parity class of k.
  - **Inner source.** `INNER=1` adds the inner BS source.
  - **Fold detection.** It runs a tangent-predictor continuation and records smin(J) and the null vector at the last converged λ.
- `run319.sh`: the batch.
- `summary319.py` → `summary319.log`: the table in §2.

Regression check: with `NETA=1 INNER=0` the script reproduces street312 exactly (K_c 8, n 64: λ* = 0.5223, κ₀ = 0.01511).

The 312 doc and `street312.py` are unchanged. 305 was edited only for the erratum in §3.

## 0. Verdict
| item | result |
|---|---|
| Fold vs n_η | **The fold moves DOWN, not up.** A₁* = 0.26 / 0.23 / 0.22 / 0.20 / 0.17 for n_η = 1 / 2 / 3 / 4 / 6 (K_c 4). It has not converged in n_η. In every run with n_η ≥ 2 the null vector at the fold sits on the **highest retained η-mode** of k = 1, 2 |
| Fold vs n (owed by the 312 referee) | **Stable.** n_η = 1, K_c 8: λ* = 0.5223 (n 64) and 0.5205 (n 96). n_η = 3: 0.4437 (n 64) and 0.4417 (n 48) |
| Fold with the inner source | **Unchanged.** λ* = 0.516 / 0.531 (n 64 / 96, n_η 1), 0.439 (n_η 3), 0.350 (n_η 6) |
| Is the fold genuine? | **Yes, a turning point of the model.** smin(J) → 1e-5…1e-6 and ‖J⁻¹‖ goes 450 → 1e5–1e6 along every path. It is not a Newton artefact (the Jacobian was finite-difference checked to 1e-11). It is insensitive to: k = 0 (NO0 gives 0.2176 vs 0.2207), the amplitude model (dns gives 0.230), K_c (4 vs 8 gives 0.221 vs 0.222) |
| A₁ = 0.50 reachable? | **No, in every variant.** The best case is 0.264 (n_η 1, n 96, inner). At c_N 7.47: 0.105 |
| Indicative radii verdict at A₁ = 0.50 | **FAILS: no solution exists, so there is nothing to enclose.** With the corrected threshold (§3), even a solvable point would need Y_w ≲ 1/(4B̂²Z₂) ≈ 6e-9 (305 constants) |
| s = 0 singularity, item (2) | **The inner source does NOT cure the Y plateau.** See §1.2. The 312 §3 diagnosis (that cutting the sources at R₀ causes the log singularity) is **not confirmed**: with rows on the mesh, the BS term S_k y − ℓ_k y is smooth at s = 0 both with and without the inner sources. The plateau has another, **unidentified** cause |
| Theorem 305 B̂ factor | **CORRECTED** in the 305 doc and in `summary305.py`. The threshold is 4B̂²Z₂Y_w < 1. K_c 8: Y_w ≲ **5.78e-9** (trace) / 8.49e-9 (dns), not 4.2e-6 |
| Overall | **A1 stays BLOCKED, and the blocker is sharper.** Resolving η makes the model fold *earlier*, carried by the top Hermite mode. So the fold is not an n_η = 1 artefact that disappears with resolution. But the η-closure of this envelope model is itself not converged. **No statement about the true street at A₁ = 0.50 follows from the model in either direction.** What is needed is the true η-resolved operator (283 §2.4 item 11): the Hermite–FD 242 march coupled to the BS block per mode. The profile-projected couplings are not enough |

## 1. What was changed
### 1.1 η-resolved couplings (`NETA`)
- **Unknowns.** For each k ≠ 0, the unknowns are y_{k,m}(s) with m in the parity class of k: odd k uses even Hermite modes 0, 2, 4, …; even k uses odd modes 1, 3, …. 271 §1.1 gives this class assignment. k = 0 stays the 312 scalar (Theorem A unit, class "odd", m = 1).
- **Quadratic form.** The transport is in divergence form, and its signed Hermite triple products are
  T_{m;ab} = −∫ψ_m′ ψ_a ψ_b dη.
  Parity is automatically right with this form. The coupling coefficient is
  β^{m;ab}_{jl} = β_{jl} · T_{m;ab} / T_{m₀;a₀b₀},
  where β_{jl} is the street312 coefficient and (m₀, a₀, b₀) are the lowest modes of the classes. So n_η = 1 is **exactly** 312.
  - **Odd × odd → odd classes.** Here T_{1;11} = 0 (−∫ψ₁′ψ₁² = 0). The lowest triple keeps 312's value, and the rest of the block is normalised by the largest entry of its first-two-modes block. (A first version with an absolute threshold produced ratios of order 1e5. That was found and fixed: `abs(ref) < 1e-3·max|T|`.)
- **κ₀ calibration.** κ₀ is calibrated exactly as in 312, on the lowest-mode street columns only (like-for-like with 305's L₀S).
- **Diagonal.** Mode m gets the OU level decay (m − m₀)/(2x) on top of γ_k.
- **BS block.** The BS block N_k is applied mode-blind: the same N_k acts on every η-mode. **MODEL.**

### 1.2 Inner source (`INNER=1`)
- **Construction.** The sources on x′ ∈ [R₀ − 280, R₀) are added to the same P1 product integration, with the element at R₀ shared. Their contribution W·C_k·S_k^{in} y^{in} is added to F as a **known forcing**, scaled by λ with the traces. The upstream model profile is y_k^{in}(s′) = a_k e^{−kγ₁s′}, the slaved 312 street continued to s′ < 0, in the lowest mode only.
  - A first attempt that continued with e^{−γ_k s′} gave e^{γ_k·280} ~ 1e48 for k ≥ 2 and was discarded.
- **Continuity.** y(0) is the trace λa_k, so the source is continuous across R₀.
- **Linear diagnostic** (312 §3 setting: K_c 1, Q off). Raw 2n-grid residual of the n-solution:

| n | INNER | s < 5 | 5–50 | 50–400 | > 400 |
|---|---|---|---|---|---|
| 32 | 0 | 8.3e-3 | 1.4e-3 | 4.1e-4 | 1.1e-4 |
| 64 | 0 | 2.7e-3 | 3.0e-4 | 4.9e-4 | 1.4e-4 |
| 128 | 0 | 7.9e-3 | 3.7e-4 | 2.0e-4 | 7.7e-5 |
| 32 | 1 | 8.0e-2 | 1.1e-2 | 3.4e-3 | 1.2e-3 |
| 64 | 1 | 5.2e-2 | 4.6e-3 | 2.2e-3 | 1.3e-3 |
| 128 | 1 | 8.9e-2 | 4.2e-3 | 1.3e-3 | 8.3e-4 |

(The diagonal-propagated version is in `diag319_n{64,128}_in{0,1}.json`.)

Reading:
- The s < 5 residual does not converge in n with or without the inner source. Adding the source makes it about 10× larger, because the forcing is larger.
- A direct probe of g(s) = (S₁y − ℓ₁y)(R₀ + s) for y = e^{−γ₁s}, with the row points inserted into the P1 mesh, is smooth at s = 0 in both cases. It is linear to 1e-3 over s ∈ [1e-3, 0.3], and no log is visible.
- So the 312 §3 attribution to the R₀ source cut is **not confirmed**. The plateau's source is still OPEN.
- Candidates (untested here):
  - the interaction of Chebyshev collocation with the union P1 mesh;
  - the ℓ_k subtraction against the nonlocal kernel at small q;
  - the k = 0 x·D_s rows.
- Side finding: a row point that lies strictly inside a P1 element drops that element in `nl_rows` (masks `right`/`left`). This is harmless in 312/319 because every row is a mesh node. Any reuse of `nl_rows` at off-mesh rows must insert the rows into the mesh first.

## 2. Fold table (`summary319.log`; trace amplitudes A₁ target 0.4975, c_N 0.146 unless noted; NXI 80, H0 2, S1 600, S_max 2e4)
| run | K_c | n | n_η | inner | λ* | **A₁*** | smin(J*) | ‖J⁻¹‖ path | null vector (k ≥ 0, weight > 0.2) |
|---|---|---|---|---|---|---|---|---|---|
| K8 n64 | 8 | 64 | 1 | – | 0.5223 | **0.260** | 6.6e-5 | 448 → 5.0e4 | (1,0) (2,1) |
| K8 n96 | 8 | 96 | 1 | – | 0.5205 | **0.259** | 5.9e-6 | 472 → 6.2e5 | (1,0) (2,1) |
| K8 n64 in | 8 | 64 | 1 | ✓ | 0.5164 | 0.257 | 6.4e-5 | 450 → 7.1e4 | (1,0) |
| K8 n96 in | 8 | 96 | 1 | ✓ | 0.5311 | 0.264 | 3.6e-5 | 471 → 9.4e4 | (1,0) (2,1) |
| K4 n48 | 4 | 48 | 1 | – | 0.5930 | 0.295 | 1.9e-4 | 454 → 1.4e4 | (1,0) (2,1) |
| K4 n48 | 4 | 48 | 2 | – | 0.4648 | 0.231 | 1.5e-5 | 463 → 2.6e5 | (1,2) (2,3) |
| K4 n48 | 4 | 48 | 3 | – | 0.4417 | 0.220 | 1.1e-5 | 468 → 3.4e5 | (1,4) (2,5) |
| K4 n48 | 4 | 48 | 4 | – | 0.4016 | 0.200 | 4.0e-5 | 470 → 8.8e4 | (1,2) (1,4) (1,6) |
| K4 n48 | 4 | 48 | 6 | – | 0.3463 | 0.172 | 7.3e-5 | 473 → 7.3e4 | (1,2)…(1,10) |
| K4 n64 | 4 | 64 | 1 | – | 0.5223 | 0.260 | 7.6e-5 | 448 → 4.3e4 | (1,0) (2,1) |
| K4 n64 | 4 | 64 | 3 | – | 0.4437 | 0.221 | 1.5e-5 | 455 → 2.6e5 | (1,4) (2,5) |
| K4 n64 | 4 | 64 | 6 | – | 0.3437 | 0.171 | 1.7e-5 | 459 → 3.1e5 | (1,2)…(1,10) |
| K4 n64 in | 4 | 64 | 3 | ✓ | 0.4391 | 0.218 | 1.8e-5 | 456 → 2.1e5 | (1,4) (2,5) |
| K4 n64 in | 4 | 64 | 6 | ✓ | 0.3502 | 0.174 | 4.4e-5 | 459 → 1.3e5 | (1,4)…(1,10) |
| K8 n64 in | 8 | 64 | 3 | ✓ | 0.4463 | 0.222 | 1.1e-5 | 457 → 3.5e5 | (1,4) (2,5) |
| K4 n64 NO0 | 4 | 64 | 3 | – | 0.4373 | 0.218 | 3.9e-6 | 454 → 1.2e6 | (1,4) (2,5) |
| K4 n64 dns, in | 4 | 64 | 3 | ✓ | 0.4625 | 0.230 | 2.2e-5 | 456 → 1.8e5 | (1,4) (2,5) |
| K4 n64 c_N 7.47, in | 4 | 64 | 3 | ✓ | 0.2104 | **0.105** | 1.1e-4 | 978 → 3.1e4 | (0,1) (1,0) (1,4) |

Readings:
1. **n-stability holds** at n_η = 1 (n 64 → 96: 0.2598 → 0.2590), as 312 claimed. K_c 4 at n = 48 is under-resolved (0.295), and n = 64 agrees with K_c 8.
2. **η-resolution lowers the fold** monotonically: 0.26 → 0.17 from n_η = 1 to 6, with no plateau yet. The critical direction migrates to the top retained mode of k = 1. So the model's η-closure feeds the instability: the T_{m;ab} ratios grow roughly like √m, while the OU damping m/(2x) ≈ 1.7e-3·m at x ≈ 300 is weak against γ₁ = 4.75e-3. The mode-blind BS block is the weakest assumption here. A true per-mode BS would damp the high modes, because higher Hermite modes induce less velocity, and that could raise the fold again. **This is the decisive open modelling item.**
3. **The inner source moves the fold by ≤ 2 %**, within the n-scatter (0.257–0.264). The source cut is not the cause of the fold.
4. The k = 0 channel is irrelevant at c_N 0.146 and dominant at 7.47 (the null vector gains a (0,1) component). That is as in 312.
5. **A₁ = 0.50 is not reached in any variant.** Hence no indicative NK/radii evaluation was possible there; the NK block of `street319.py` runs only if λ = 1 is reached.

## 3. Erratum to Theorem 305 (applied)
- **Corrected statement.** With Y_w := ‖𝔇⁻¹(trace defect, Y)‖_w (diagonal-propagated), the fixed-point map satisfies ‖h‖_w ≤ B̂(Y_w + Z₂ρ²). The radii polynomial is therefore p(ρ) = B̂Z₂ρ² − ρ + B̂Y_w, with discriminant 1 − 4B̂²Z₂Y_w. The condition is **4B̂²Z₂Y_w < 1**, and ρ₋ = (1 − √(1 − 4B̂²Z₂Y_w))/(2B̂Z₂).
- **The full-inverse case.** If the correction ‖𝕃⁻¹(…)‖ is used as Y, the old form 4B̂Z₂Y < 1 is the right one. This is 312's form (B).
- **Where it was applied.**
  - The 305 doc, Theorem 305 statement: §0 rows b″ and Overall, the §3.3 table, the §5 table, §5 reading 5, §6 and the Referee rerun line. Each change is marked "[319 erratum]".
  - `summary305.py`: `1/(4*B*B*Z2_S)`; `summary305.log` was regenerated.
- **New values.** K_c 8: **5.78e-9** (trace), 8.49e-9 (dns). The old value was 4.16e-6, a factor B̂ ≈ 600–700 too lenient. street305.py's own line already had B².

## 4. Status / next
| item | status |
|---|---|
| Fold vs n (owed) | **DONE**: stable at n 64/96 (IND) |
| Fold vs n_η | **DONE (model)**: decreases to 0.17 at n_η 6 and is not converged. Driven by the top η-mode under the mode-blind BS closure |
| Inner BS source | **DONE as code; no effect on the fold; does not cure the Y plateau**. 312 §3 attribution not confirmed, cause OPEN |
| Theorem 305 threshold | **CORRECTED** (1/(4B̂²Z₂)) |
| A₁ = 0.50 | **Unreachable in every model variant.** Radii verdict there: FAILS (no solution) |
| Next | Per-mode BS (the η-structure of u[ψ_m], i.e. Hermite-projected velocity kernels) or the true Hermite–FD 242 march as the diagonal; recheck the fold with it. Locate the Y plateau cause (mesh-union / ℓ_k subtraction tests) |
