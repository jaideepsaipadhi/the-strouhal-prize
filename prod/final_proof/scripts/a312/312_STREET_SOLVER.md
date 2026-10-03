# 312 — Production global-in-x street Newton solver (305 §2.2 design, k = 0 inside the solve) and the Theorem 305 constants

Inputs: 305 (Theorem 305, formulation, prototype), 289 (non-causal core, c_nl), 294 (O16/O17 rows), 296 (A1 REQUIRED, A2 merged into A1).
Scripts (`scripts/a312/`, numpy float, so **every number is IND** unless marked otherwise):
- `street312.py`: the solver plus the constants. It is env-driven and writes a JSON and a log per run.
- `summary312.py`: the table below.
- `run312.sh`: the local batch (2 cores, 7 GB, reduced resolution).

No other doc or script was edited. perron283/289 are imported unchanged, and trace242 is called unchanged when `ORBIT_NPZ` is given.

## 0. Verdict (honest)
| item | status |
|---|---|
| Production solver: mapped Chebyshev, \|k\| ≤ K_c, **k = 0 in the same global solve**, BS non-causal core, Newton + continuation, all Theorem 305 constants, radii polynomial | **BUILT and tested end-to-end** (model inputs, K_c = 8, n = 64/96) |
| Newton solve at the model trace A₁(300) = 0.4975 (trace or DNS-ratio amplitudes) | **FAILS: there is no decaying-street branch in this envelope model.** Continuation in the trace scale λ loses the branch at λ* = 0.522 (trace), 0.546 (dns), 0.587 (k = 0 decoupled), 0.147 (c_N 7.47). ‖J⁻¹‖ blows up as λ → λ*, which is fold-like. λ* is stable under resolution (K_c 2: n 32/64/96 gives 0.557/0.550/0.548). So the model A₁* ≈ 0.26–0.29 (c_N 0.146) and ≈ 0.07 (c_N 7.47) |
| O16/O17 loop | **The loop is now inverted rather than small-gained.** This removes O17 as a smallness condition, as 305 proposed. But the k = 0 coupling moves the fold down (0.587 → 0.522 at c_N 0.146; → 0.147 at 7.47). The loop shows up as a loss of solvability instead of r > 1 |
| Linear Theorem 305 at a solvable point (A₁ = 0.20, K_c 8) | r = **0.25 without Z₁**, **2.7–3.2 with Z₁^proj**. Z₁^proj does not shrink from n 64 to 96 (2.71 → 3.15). **FAILS (IND)** |
| Quadratic NK | **FAILS (IND)**. Y_K ≈ 2e-3 (n-independent), against a threshold of ≈ 4e-6 |
| Root cause of the Z₁/Y plateau | **finding (§3):** the truncated BS kernel (sources only on x′ ≥ R₀) gives the solution a log-type singularity at s = 0. The residual is 1e-3 in s < 5 and does not drop with n (n 64 → 128). In the mid range it drops only algebraically (~n^{-1.3}). With BS off, everything converges spectrally (Y 2e-8 → 5e-13, n 32 → 64) |
| Overall | **A1 still BLOCKED.** The obstruction is now precise: (i) the profile-projected envelope model has no solution at A₁ = 0.50 (a model defect or a real fold; **not decidable at n_η = 1**); (ii) the inner-domain BS data term must enter the operator, or Chebyshev cannot converge spectrally |

## 1. What was built (`street312.py`)
- **Unknowns.** ỹ_k = W y_k, W = (x/R₀)^{¼}, for k = −K_c..K_c, **including k = 0**. y₀ is the mean-wake deviation h₀ in Theorem A units and is unweighted.
- **Discretisation.** CGL nodes in t, mapped by s = L(1+t)/(1−t) with L = 300. ỹ(t = 1) = 0 is the decay at ∞, and row 0 is the trace. The method is collocation, which is the 305 §2.2 recommendation.
- **Equations.**
  - k ≠ 0: y_k′ = −γ_k y_k − C_k(S_k − ℓ_k)y_k + Q_k(y).
  - k = 0, in τ-form: x y₀′ + μ₀ y₀ = (R₀x)^{½}Q₀(y), with μ₀ = 1. That is the first even non-momentum OU mode. The (R₀x)^{½} is the x^{½}/W² structure of 305's D_w, which keeps Z₂ finite.
- **Quadratic form.** Q_k = Σ_{j+l=k} β_{jl} y_j y_l e^{i(θ_j+θ_l−θ_k)s}, with **MODEL** coefficients:
  - for j, l ≠ 0: the symmetrised 305 e_kl, so ∂Q/∂y reproduces 271/289 C_{j,l} with the N1 fix;
  - for (0, k): the O17 row −σ_k/2 (284 F2, s_w 0.10, 1.25);
  - for (l, −l) → 0: the O16 row. κ₀ is calibrated so that the linearisation at the 305 street reproduces perron L_{0S} (0.193 at c_N 0.146).
- **BS block.** This is 305's exact product integration on an auxiliary P1 mesh (H0, S1, GROW, up to S_max = 2e4), fed by the Chebyshev barycentric interpolant. The rows sit at the Chebyshev nodes.
- **Inputs.** `TRACE_JSON` (trace242 at R = R₀; the solver asserts this). Or `ORBIT_NPZ`, in which case it runs trace242 with GAL_R = R₀ and β = ⅛. Or the model amplitudes `AMPS=trace|dns`, with `A1`. If the trace gives γ₁ ≤ 0 (μ > κ, as the existing `trace242_pol_k16.json` does), the solver warns and uses |γ₁|. **That case must be resolved before any pod result means anything.**
- **Solve.** Damped Newton (backtracking on ‖F‖_∞) with continuation λ: 0 → 1 on the traces. The solver reports λ reached, the iteration counts and ‖J⁻¹‖ along the path.
- **Constants (Theorem 305 §3.2).**
  - Z₀ = ‖I − A_N J_N‖. This is **rigorous for the assembled float matrix** via the Higham bound γ_N\|A\|\|J\|. There is an optional python-flint `acb_mat` check (`ARB=1`, N ≤ 2500). The matrix J itself is IND.
  - Ĝ, Γ (same status as Z₀).
  - Z₁^proj in the **iterated form**, ‖(I−P)T²‖ + ‖PT(I−P)T‖, measured on the 2n grid. The first-order form is also printed.
  - Z₁^∞ (305 bound, beyond S_max).
  - z₁₂, direct, using the **solved** street amplitudes.
  - The tail (perron289 at R₀).
  - Z₂ = max(core β-rows × diagonal gains, tail perron283 rows).
  - Y = Y_K, the 2n-grid residual of the interpolated Newton solution, propagated by the diagonal. Y_T is the forcing of the tail harmonics (K_c, 2K_c] by the solved core, scaled by the tail Perron weights.
- **Radii polynomial.** (A) p(ρ) = B̂Z₂ρ² − ρ + B̂Y_w, threshold 1/(4B̂²Z₂). (B) Y = the full-inverse correction ‖J⁻¹F‖, threshold 1/(4B̂Z₂).
  - **Note on 305:** summary305's threshold 1/(4B̂Z₂) together with the *diagonal-propagated* Y_w is off by one factor of B̂. With Y_w := ‖𝔇⁻¹Y‖, the condition is 4B̂²Z₂Y_w < 1 (street305.py's own line had B²). Form (B) is the consistent use of 1/(4B̂Z₂). 305 §0 b″ "4e-6" should be read with this in mind.

## 2. Results (`run312.sh`; K_c 8, NXI 80, H0 2, S1 600, GROW 1.03, S_max 2e4; float ⇒ IND)
| run | n | λ reached | Z₀ | Ĝ | Z₁^proj | Z₁^∞ | z₁₂ | r | r without Z₁ | Z₂ | Y_K | Y_T | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| trace A₁ .4975, c_N .146 | 64 | **0.522** | 1.5e-8 | 1.0e3 (at fold) | 2.3e3 | 0.40 | 0.24 | ≫1 | 0.57 | 530 | 3.0e-3 | 1.3e-6 | FAILS (no solution) |
| dns A₁ .4975, c_N .146 | 64 | **0.546** | 8.8e-8 | 5.8e3 (at fold) | 2.0e4 | 2.3 | 1.48 | ≫1 | 0.99 | 530 | 3.2e-3 | 3.5e-6 | FAILS (no solution) |
| trace .4975, k = 0 decoupled (NO0) | 64 | **0.587** | 1.2e-8 | 1.3e3 | 2.7e3 | 0.51 | 1.2 | ≫1 | 0.89 | 468 | 3.4e-3 | 5.7e-6 | FAILS (no solution) |
| trace .4975, c_N 7.47 | 64 | **0.147** | 2.1e-9 | 111 | 137 | 0.04 | 0.04 | ≫1 | 0.46 | 1190 | 8.6e-4 | 7e-12 | FAILS (no solution) |
| trace **A₁ 0.20**, c_N .146 | 64 | 1 | 2.4e-10 | 8.19 | 2.71 | 3.2e-3 | 0.11 | 2.74 | **0.25** | 530 | 2.35e-3 | 4.3e-8 | FAILS (Z₁^proj, Y) |
| trace A₁ 0.20, c_N .146 | 96 | 1 | 1.0e-9 | 8.24 | 3.14 | 3.2e-3 | 0.11 | 3.17 | 0.25 | 530 | 2.05e-3 | 4.4e-8 | FAILS (Z₁^proj, Y) |
| trace A₁ 0.20, c_N 7.47 | 64 | **0.367** (A₁* ≈ 0.073) | 4.3e-9 | 245 | 384 | — | — | ≫1 | — | 1192 | 8.6e-4 | — | FAILS (no solution) |
| K_c 2, n 24, A₁ 0.20, `ARB=1` | 24 | 1 | **1.48e-11 (Higham) / 1.05e-11 (acb_mat)** | 6.24 | 1.61 | — | — | 2.48 | — | 108 | 4.7e-3 | 3.9e-3 | FAILS |

Readings:
1. **No street at the measured trace inside this model.** The fold sits at A₁ ≈ 0.26 (trace), 0.27 (dns) and 0.29 (k = 0 off) at c_N 0.146, and at 0.07 at c_N 7.47. 305 linearised around a *prescribed* street (a_j e^{−jγ₁s}). Its "Newton-refined global street" design (305 §5 reading 5) presupposes that the nonlinear envelope problem has that solution. With 305's own couplings made quadratic, it does not. Either the symmetrised quadratic model is wrong (likely: e_kl were fitted as linearisations, and the self-interaction sign matters), or the n_η = 1 projection is too crude. **This is the first item to settle, with true Hermite-resolved nonlinear rows (n_η 8–16, 283 §2.4 item 11) before any pod hours.**
2. **k = 0 inside the solve works structurally.** Ĝ includes the k = 0 block with Gdiag₀ = 1.7. O17 is no longer a smallness condition. But c_N controls the fold: at 7.47 the street is lost at λ 0.15. **c_N from the orbit stays decisive (×50 range).**
3. **Linear part at a solvable amplitude.** At A₁ = 0.2, Ĝ = 8.2, z₁₂ = 0.11 and r = 0.25 *without* Z₁. This would close comfortably, but Z₁^proj = 2.7–3.1 does not converge in n.
4. **Z₂ = 530 comes from the k = 0 row**: R₀ × β_{l,−l}, the O16 coefficient in the x^{½}/W² normalisation. Even with Z₁ = 0, B̂ ≈ 11 and Y_K 2.4e-3 give 4B̂²Z₂Y ≈ 600 ≫ 1.

## 3. Finding: the log singularity at s = 0 (why Y and Z₁^proj plateau)
Diagnostics: K_c 1, Q off, residual of the n-solution on the 2n grid.

| n | max over s < 5 | max over 20 < s < 400 | max over s > 400 |
|---|---|---|---|
| 64 | 1.08e-3 | 2.0e-4 | 5.8e-5 |
| 128 | 3.15e-3 | 8.1e-5 | 3.1e-5 |

- The error is insensitive to H0 (0.5 vs 2) and to NXI (60 vs 200), so neither the auxiliary BS mesh nor the ξ-quadrature is the cause.
- With BS off (NLOFF), Y = 4e-8 → 2e-12 for n 32 → 64, which is spectral.
- Cause: the y-Fourier kernel ∫dξ QP e^{−ξ\|x−x′\|} ~ 1/\|x − x′\| at small ξ. Truncating the sources at x′ = R₀ produces a log\|s\| term in S_k y, and hence in y′.
- 305 §1.3 already makes the inner-domain BS a DATA term. For the *operator*, the fix is one of:
  - (a) add the inner-domain source (from the orbit) so the kernel is not truncated;
  - (b) a singular-enriched basis (s log s) / graded mesh at s = 0;
  - (c) subtract the explicit log term and carry it analytically.

  Without one of these, Z₁^proj in the sup norm decays only algebraically and Y_K sits near 1e-3.

## 4. Pod command
On the pod, run trace242 at r = 300 on the GAL_R = 300 orbit first. Check that γ₁ > 0 in the JSON; the solver warns if it is not.
```
cd /root/cyl/prod/final_proof/scripts/a312
ORBIT_NPZ=<orbit_R300.npz> GAL_R=300 R0=300 KC=8 NC=320 L=300 SMAX=20000 H0=1.0 S1=900 GROW=1.02 NXI=160 CN=0.146 \
  OMP_NUM_THREADS=14 OUT=street312_K8_pod.json python3 street312.py > street312_K8_pod.log 2>&1
# or with an existing trace: TRACE_JSON=../a242/trace242_<orbit>.json (asserts R = R0)
TRACE_JSON=../a242/trace242_<orbit>.json R0=300 KC=10 NC=320 H0=1.0 S1=900 GROW=1.02 NXI=160 CN=7.47 \
  OMP_NUM_THREADS=14 OUT=street312_K10_pod_cN747.json python3 street312.py > street312_K10_pod_cN747.log 2>&1
python3 summary312.py street312_K*_pod*.json
```
- **Memory.** N = (2K_c+1)·n. At K_c 8 and n 320, N = 5440 and the 2n grid has N₂ = 10 880. That is ≈ 1.9 GB per complex matrix, with ≤ 8 alive (T₂, T₂², the projector, J₂, …), so ≈ 16 GB. K_c 10 at n 320 needs ≈ 24 GB. Both fit in the 66 GB cgroup; run one job at a time.
- **Locally (7 GB):** n ≤ 96 at K_c 8.
- **Time.** About 4 dense N₂³ products at ~1.3e12 flop each (n 320), plus continuation steps of N³ each. Roughly 10–30 min on 14 cores.
- **Expectation, honest.** Given §2 reading 1 and §3, the pod run will reproduce the fold, and Y/Z₁ will plateau. **Fix the model (Hermite rows) and the s = 0 singularity first.** The pod run is worth doing only for (i) the measured A₁(300) and γ₁, which decide where the fold sits relative to the trace, and (ii) the c_N value.

## 5. Status
| item | status |
|---|---|
| production solver + constants + radii verdict + pod template | **DONE** (IND) |
| k = 0 in the global solve (O16/O17 inverted) | **DONE as structure**; the model κ₀, μ₀ and σ_k are **MODEL** constants |
| Z₀, Ĝ, Γ as matrix statements | **rigorous for the assembled float matrix** (Higham; acb optional); the entries are IND |
| Z₁^proj, Z₁^∞, z₁₂, tail, Z₂, Y | **IND**; Z₁^proj and Y **do not converge** (§3) |
| Newton at A₁(300) = 0.50 | **FAILS: fold at λ* ≈ 0.52–0.59** (model) |
| A1 (street U′ enclosure) | **BLOCKED.** It needs (i) Hermite-resolved nonlinear rows so that existence at A₁ = 0.5 can be decided at all, (ii) the s = 0 singularity treated, (iii) c_N and the measured γ₁ (> 0) from the orbit |

## Referee (v67, 2026-10-01): ACCEPTED_WITH_NOTES (the negative finding is a fact about the MODEL)
- `summary312.py` rerun on all 8 JSONs reproduces the table.
- **The fold is genuine for the model equations, not a Newton failure.** Ĝ goes 8.2 → 1.0e3 → 5.8e3 as λ approaches λ* (trace and dns runs). An inverse-norm blow-up is the signature of a singular Jacobian, i.e. a turning point.
- **The fold is not caused by the k = 0 coupling.** With k = 0 off (NO0) it is still there, at λ* 0.587 (A₁* ≈ 0.29).
- **The fold is not caused by B̂.** B̂ = ∞ only because r ≥ 1. It enters the radii verdict, not the solve.
- **The source cut is unlikely to cause it.** The log singularity drives the Y/Z₁ plateau (§3), but it is a resolution effect: the fold λ* is stable at the n = 64 level. Caveat: the fold location was never rerun at n = 96, nor with the inner source added. That is owed.
- **The real suspect is the model** (symmetrised quadratic e_kl, n_η = 1, κ₀/μ₀/σ_k MODEL), which the doc itself flags. The c_N dependence (fold at A₁ 0.07 for c_N 7.47) shows the fold is driven by the k = 0 / c_N channel when c_N is large.
- **Verdict.** No conclusion about the true street can be drawn yet. The finding blocks A1 only through the model.
