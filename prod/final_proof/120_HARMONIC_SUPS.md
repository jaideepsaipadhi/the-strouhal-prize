# 120 — Harmonic sups C̃, G̃ from orbit data, K_E with them, and the certified-sup script

2026-09-28 (round v22). Follows 108 §3 (K_E ≈ 126 on a SCALED C̃ ∈ [0.3, 0.6]) and the REFEREE "108–112" flag (C̃ is a scaling, not a sup).

Files: `scripts/hs_fd_sups.py` → `scripts/hs_fd_sups.log` (float, ~20 s); `scripts/hs_cert.py` (arb certificate, pod).

## 1. Data search (/root/cyl)
- **No Re ≈ 65 orbit exists.** `prod/orbit65_N24_Np25_K2.npy` is Re = 50 (per ledger). `orbit65_N40_Np49_K3_phiref.npy` is a smoke output of the same pipeline. MORNING_REPORT_ORBIT65: the Re = 65 run never finished. There are no FreeFEM field files in the sandbox; the only Re = 65 FreeFEM data are the wall |ω_j| numbers (v11).
- Best available: **`prod/orbit_Re50_64x48_R100_K3.npy`**, the FD Re = 50 orbit (64×48, ξ = log r ∈ [0, log 100], φ-map a = 0.75, K = 3; D = 1.448, Ω = 0.3813). It is under-resolved at the wall and dissipative far out (whc_COUPLING, dre_DR).

## 2. Grid sups at Re = 50 (float, FD derivatives, INDICATIVE)
| j | sup\|U_j\| (Hermitian) | at r | sup‖∇U_j‖_op | wall row |
|---|---|---|---|---|
| 1 | 1.523e-1 | 23.2 | 1.062e-1 | 7.4e-2 |
| 2 | 2.054e-2 | 15.0 | 2.209e-2 | 5.7e-4 |
| 3 | 2.993e-3 | 13.9 | 4.382e-3 | 7.0e-6 |

With the factor 2 for ±j: **Re = 50: C̃ = 0.352, G̃ = 0.265.**

## 3. Scaling to Re = 65 (LABEL: LANDAU-SCALED, not a sup)
The ledger has only Landau *conditioning*, no fitted amplitude constant. So I use U_j ∝ A^j with A ∝ √(Re − Re_c) and Re_c = 46.7:
- s = √(18.3/3.3) = 2.355.
- **C̃₆₅ = 1.02, G̃₆₅ = 0.86.**
- Re_c ∈ [45.5, 47.5] gives C̃ 0.87–1.20 and G̃ 0.71–1.03.
- j = 1 only: C̃ = 0.72.

**Why this overestimates.** Re = 50 sits 3.3 above Re_c, so the √ law extrapolated ×2.4 ignores saturation. Also, the FD grid's own Re_c is unknown, which makes the denominator (Re − Re_c) uncertain. As a cross-check, the same law gives 2 sup|U₁| ≈ 1.2 at Re = 100. That is about 2× the recalled 0.5–0.7 (still unsourced).

**G̃ floor.** G̃ has a floor from FreeFEM's Re = 65 wall |ω_j|: 2Σ|ω_j| = 0.685 (taking the 108 convention). This is above the FD wall row (under-resolved). Adopted: **G̃ ∈ [0.9, 1.5]**.

**Honest range: C̃ ∈ [0.5, 1.2], central ≈ 0.75.** This moves the 108 range [0.3, 0.6] **up**.

## 4. K_E (85 Thm 1 + Lemma 3L, Ω = 0.438, same code as ke2_KE)
| C̃ | G̃ | K_E(½) | K_E(¾) |
|---|---|---|---|
| 0.352 (raw Re 50) | 0.265 | 89 | 59 |
| 0.5 | 0.9–1.5 | 134–139 | 88–92 |
| 0.6 | 0.9–1.5 | 163–169 | 104–108 |
| **0.75 (central)** | 0.9–1.5 | **213–219** | **131–135** |
| 0.85 | 0.9–1.5 | 251–257 | 150–154 |
| 1.02 (Landau) | 0.86 | 325 | 187 |
| 1.2 | 0.9–2.0 | **> 400** | 229–236 |

The ℓ²((1+|k|)) slot of 101 (C̃_w = 2C̃) has **no K ≤ 400** at C̃ ≥ 0.72 (log). Note that K_E is almost insensitive to G̃ (≤ 3%) and roughly linear in C̃.

**Design value moves from 126 → ≈ 215 (q = ½), with range 134 to > 400.** The q = ¾ route (131, range 88–236) is the robust choice until the certificate is in.

## 5. Certified sups from the eventual Galerkin x̄ — `scripts/hs_cert.py`
**Method.**
- The script evaluates U_j and ∇U_j with python-flint arb balls on boxes in (s, θ), using Clenshaw on ball s, exact arb chebder, and e^{ilθ} on ball θ.
- It uses adaptive 4-way bisection until the box-upper exceeds the midpoint-lower by at most (1 + tol).
- σ_max is computed from F = ‖A‖_F² and |det| as √((F + √(F² − 4|det|²))/2), evaluated at the rigorous upper endpoints.
- The float coefficients are taken as exact data.

**Smoke test** (random 8×7 coeffs, LX = log 5): the float fine-grid max of 1.2255 lies inside the certified [1.2064, 1.3208].

**Input adapter** (`load_xbar`): the npz holds `psi_hat[J+1, M, 2L+1]` (perturbation ψ coefficients, T_m(s)e^{ilθ}, with ξ = LX(s+1)/2) and `LX = log R₂`. If x̄ uses the spec_core φ-map (θ = φ − a sin φ), resample ψ_j to straight θ, or add the map in `ev`. The map derivative is 1/(1 − a cos φ) in arb. Harmonics |j| > J need a separate ℓ¹-coefficient tail bound, which the script flags.

**Pod command** (128 cores; one process per j keeps each under 1 h):
```
cd <prod>/final_proof/scripts
for j in 1 2 3; do python3 -c "import numpy as np; z=np.load('xbar_galerkin.npz'); P=z['psi_hat'].copy(); P[[i for i in range(P.shape[0]) if i not in (0,$j)]]=0; np.savez('xb_j$j.npz',psi_hat=P,LX=z['LX'])"; done
for j in 1 2 3; do nohup python3 -u hs_cert.py xb_j$j.npz --J $j --boxes 256x256 --tol 0.02 --prec 106 > hs_cert_j$j.log 2>&1 & done; wait
grep -h "^j=" hs_cert_j*.log      # C~ = 2*sum(upper sup|U_j|), G~ = 2*sum(upper sup||grad U_j||)
```
(Each run reports only its own j; the other harmonics are zeroed and give 0.) Then rerun `ke2_KE.KE` with the certified upper values.

## Status
| item | status | evidence |
|---|---|---|
| Re ≈ 65 orbit data in /root/cyl | **ABSENT** (no FreeFEM fields; orbit65 run never finished; orbit65_N24 file is Re 50) | §1 |
| C̃, G̃ at Re 50 (FD grid sup) | **MEASURED (float, under-resolved)**: 0.352 / 0.265 | hs_fd_sups.log |
| C̃, G̃ at Re 65 | **INDICATIVE (Landau-scaled)**: C̃ 1.02 (0.87–1.20), band [0.5, 1.2]; G̃ [0.9, 1.5] | §3 |
| K_E | **REDUCED/INDICATIVE**: ≈ 215 (½), 133 (¾); > 400 at C̃ = 1.2 for q = ½ | §4 |
| Certified sup tool | **READY** (smoke-tested); needs x̄ | hs_cert.py |
| Certified C̃, G̃ | **OPEN** — minimal missing input: the Re = 65 Galerkin x̄ coefficients | §5 |

## Self-referee
- **S1.** The Landau extrapolation is ×2.4 from a near-onset state. It is unreliable in both directions: saturation pushes it down, and the FD's unknown Re_c can push it either way. It is only a band. The raw Re = 50 value C̃ = 0.35 is a hard-ish *lower* comparator, since the amplitude grows with Re.
- **S2.** FD sups are grid maxima, not sups. The 48-point θ grid and the wall row are under-resolved, and G̃_FD is certainly low near the wall, hence the FreeFEM floor.
- **S3.** The Hermitian |U_j| convention matches 108 (C̃ = Σ_{j≠0} sup|U_j|). The factor 2 for ±j was applied, as 108 did.
- **S4.** hs_cert's lower bounds are midpoint values and are used only for the stopping rule. Only the uppers enter C̃ and G̃. Performance: pure-Python arb takes about 0.5 ms per box-term; at M ≈ 60, L ≈ 40 expect minutes to hours per j. Vectorize over l if too slow.
- **S5.** The 108 conclusion "the lever is C̃" is reinforced. K_E is now likely 1.3–2.5× above the 126 design, which feeds 109/112 cost (the core must cover |k| < K_E).
