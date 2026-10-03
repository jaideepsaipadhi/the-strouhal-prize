# 329 — One street pipeline: 323 interior + 322 marched exterior + Lemma 322.1 interface, nonlinear, with an independent TRUE-residual check; the measured 324 block constant

Inputs: 321 (+Referee), 322 (+Referee), 323 (+Referee), 324 (+Referee), street312 (unchanged), ledger v69/v70.
Scripts are in `scripts/a329/`. Everything is numpy float, so **every number is IND**. The couplings are **MODEL** (street312 rows, n_η = 1; see 325's caveat).
Model inputs are the ledger scalars from `a322/trace322_R300_ledger.json`: A₁ 0.2228, A₂ 1.445e-3, A₃ 3.05e-5, A₄ 3.8e-7, γ₁ 3.962e-3, Ω 0.4392314457. Also KAP0 = 0.01511 (321/324), c_N 0.146, NXI 120, R₀ 300, X = 1500 (S = 1200).

| file | what it does |
|---|---|
| `street329.py` | the pipeline (interior, exterior, Schwarz, independent evaluator, 321 constants, channel block norms) |
| `core329.py` | block norms of (I−T)⁻¹ on the core [0,S] in a **resolved single-channel** lab representation, linearised at the pipeline solution |
| `blocks329.py` | runs street312 **unchanged** (runpy), dumps its block norms and Gdiag for all k, splices in the core329 blocks, and recomputes 324's target with z2w324's own row formulas |
| `compare329.py` | solution-level comparison between two pipeline runs, or against 322's independent single-channel solutions |
| `run329_K3_N64_H0.25.log`, `street329_K3_N64_H0.25_Q0.json`, `sol329_K3_N64_H0.25_Q0.npz` | production run: nonlinear, K_c 3 |
| `run329_K3_N96_H0.125.log`, `street329_K3_N96_H0.125_Q0.json`, `sol329_K3_N96_H0.125_Q0.npz` | finer run used as the reference |
| `run329_K1_QOFF_N64_H0.25.log`, `street329_K1_N64_H0.25_Q1.json`, `sol329_K1_N64_H0.25_Q1_vs322.json` | linear k = 1 run, compared with 322 |
| `core329_K3_n{240,320}.json`, `blocks329_K8.log`, `blocks329_K8_n64.json`, `street312_K{3,8}_n64_true_for329.json` | block-norm outputs |

No file outside `a329/` was edited.

## 0. Verdict
| item | result |
|---|---|
| One pipeline | **BUILT AND RUN.** One code: 323's two-channel interior (generalised and made nonlinear), 322's marched exterior, and the Lemma 322.1 interface (n_q, m_q moments, Schwarz). It carries 321's (𝒜_k, 𝔅_k), with the cross-channels wired into Newton/Picard. Nonlinear K_c = 3 ran locally; the pod command for K_c = 8 is in §6 |
| TRUE residual (independent evaluator), nonlinear K_c 3, N 64, H 0.25 | Raw residual ≤ 4.5e-11 everywhere on [0, 2e4]. Diagonal-propagated **Y_k = 9.7e-10 (k=1), 3.5e-10 (k=2), 1.1e-10 (k=3), 5e-12 (k=0)** |
| Interface | Within \|s − S\| < 50: raw 2.2e-11 (k=1), 2.0e-12 (k=2), 2.7e-12 (k=3). Propagated Y_ifc 3.8e-10 / 4.5e-11 / 4.3e-12. Schwarz \|δn\|: 4.5e-4 → 7.1e-6 → 6.2e-8 → 4.8e-10 |
| Against an independent fine reference | (a) **The 322 schemes, linear k=1:** 9e-12 (s ≤ 600) and 2.7e-10 (s ≤ 1200) against 322's S1200 n320 Schwarz-1 solution. Against 322's S3600 n960 reference: 2.0e-9, which is that reference's own floor. (b) **Nonlinear, against N 96 / H 0.125:** see §3.3 |
| 321's two constants | 𝔅₁ = 0.990 → 0.984, with phase −0.003 → −0.071 over s = 50 → 1.6e4. So \|𝔅₁\| − 1 ≈ −1.2 % (321 V2: 0.987 − 0.025i ✓), plus an **extra log-phase drift ≈ −0.012/ln s beyond 321's κ_H/D̃**. 𝔅₃ ≈ 1.006 − 0.02i. **𝒜_k is not constant:** u/y^E_321 goes 1.013 → 1.33 for k = 1 (s 50 → 5200), so 321's E-sector ODE decays faster by ≈ 5e-5 in rate (≈ ρ\* size). The pipeline does not need 321's E sector; only 𝔅 enters, beyond X_f |
| Weighted block constant (replaces 324's guess B̂_ω ≈ 44.5) | **Measured.** Resolved core (K ≤ 3) spliced into street312's K_c 8 true-trace dump, with fac = 1/0.9 as in 324: **B̂_ω = 17.3** at (a₀, q) = (0.1, 0.3), Z₂_ω 25.4 → **Y-threshold 3.3e-5**. The best geometric weights give 3.4e-5. Unweighted: B̂ 49.8, threshold 1.6e-7 |
| 324's target (328 exact η-closure, §5b) | Ĝ_core 4.2 (vs 40.6), **B̂_ω = 9.8, Z₂_ω 43.1 → threshold 6.1e-5**; pipeline Y_k ≤ 6.9e-10 (k ≤ 3) under this closure |
| 324's target (312 closure) | **Loosens by ×7, from 4.7e-6 to 3.3e-5. It does not tighten.** The referee feared 1/a₀ inflation, but the k = 0 rows have off-diagonal blocks ≤ 0.9, and the binding row is k = 2 through 1/q. The pipeline Y_ω (k ≤ 3) is 1.25e-9, a margin of ×2.7e4. Still conditional: fac (Z_𝒦 + r ≤ 0.1) is **not measured**, k = 4–8 residuals are not measured locally, and everything is MODEL/IND |
| Not done | arb anything. K_c = 8 pipeline (pod). Y_far beyond s = 2e4 is not measured. Z_𝒦 and r of the split problem. n_η > 1 (325: the closure does not converge) |

## 1. The pipeline (what is joined, and how)
**Representation.** For every harmonic k:

  y_k = Σ_{m∈M_k} e^{−iω_{k,m}s} w_{k,m}(s),   M_k = {−MCH..MCH} ∪ {k},   ω_{k,k} = θ_k (the 323 "v" wave),   ω_{k,m} = mθ₁.

- m = 0 is the street (323's "u").
- The other m are the **cross-channels** that 323 §4.2 / 322 §4 asked for. u_j·v_l lands in m = l, and v_j·v_l lands in m = k. So with MCH ≥ K_c the set is closed at first order.
- Products keep their exact slow residual phase e^{i(θ_j+θ_l−θ_k−ω−ω′+ω″)s}.
- Products whose label leaves M_k are dropped from the solve (432 of them at K_c 3). The TRUE residual below uses the full untruncated Q, so the dropped terms are included in the measured residual.
- Sizes at the solution (sup, interior ∪ exterior):

| channel | sup |
|---|---|
| v₁ | 3.1e-3 |
| (2,1) | 7.6e-5 (this cross wave of v₁ in frame 2 is 9× k = 2's own wave; agrees with 321 §3.3) |
| (2,2) | 8.4e-6 |
| (0,±1) | 2.9e-6 |
| (1,−1) | 1.5e-6 |
| (3,1) | 1.5e-6 |
| (3,3) | 4.5e-8 |

**Interior on [0,S]** (`interior`, Newton with continuation λ = 0.5, 0.8, 1; \|F\| floor 1.5e-12).
- **Grid.** Common CGL exponential map s = a((1+S/a)^{(1+t)/2} − 1), with a = 30 and N = 64.
- **Wave channel.** 323's exact product integration (non-oscillatory kernel, GL16 panels).
- **Local channels (m ≠ k, including the street).** These are new compared with 323.
  - The **whole** BS term is applied by exact product integration in the channel frame (kernel c = q + iφ, φ = θ_k − ω).
  - The two endpoint transients are then moved to the wave channel: the R₀-cut transient e^{−cs}Λ_q(0) and the X-cut transient e^{−c′(S−s)}P_q(S). Both are carrier-θ_k, i.e. non-oscillating in the wave frame.
  - Their coefficients Λ(0) and P(S) are series functionals of order MSER = 4 at the endpoints only.
  - The row operator therefore has **no high derivatives**. See §2 for why that matters.
- **Trace.** Σ_m w_{k,m}(0) = a_k.
- **Data term.** Wave rows get + W C ½Σ_q w Qx e^{−q(S−s)} n_q.

**Exterior on [S, S+2e5]** (`Exterior`; 322's march, generalised; H = 0.25 to d = 1.2e4, then geometric).
- Every channel is marched from its interface value with the **plain diagonal operator** w′ + (γ_k − 1/(4x) − iω)w, using exact exponential weights.
- The **entire** BS term (S − ℓ_k) is evaluated exactly by L/R sweeps in the channel frame:
  - L starts from the interior's slow L at S;
  - R is closed at X_f by the 321 wave shape;
  - the R₀-cut emission continues analytically.
- The BS term and Q are iterated (Born/Picard). The measured ratio is ≈ 0.1 per sweep (322: 0.01–0.07).
- **Why this form.** Each channel's homogeneous mode is a lab-frame street mode. On it, S − ℓ_k = O(ρ\*), so the Born feedback is not resonant. The other choices were tried and failed (§2).

**Interface (Lemma 322.1).**
- Interior → exterior: the channel values at S, the wave-frame moments m_q = L_q(S) (wave channel, and the slow L of each local channel), and Λ(0).
- Exterior → interior: n_q = R_q^wave(S) + Σ_local e^{iφS}R_q^{ext}(S).
  - The interior subtracts its own e^{iφS}P^{int}(S) in the local rows.
  - So the local-channel moments enter only through the mismatch R^{ext} − P^{int}. That mismatch is the residual interface defect: Q-weighted 3.6e-8, inside n_q.
- Schwarz: 3–4 sweeps (§0).

**321 constants.** `fit321` evaluates 321's own y^E_k (`ode_E`) and h_k (`h_series`, including the log phase) and reports 𝒜_k(s) = u/y^E and 𝔅_k(s) = (v/W)/h along s (§4).
- The far closure beyond X_f is 𝔅_k × (321 leading wave shape W C x^{3/2}/s). 𝔅 is fixed by continuity of the wave channel at X_f.
- 𝒜_k cannot be matched at X_f, because the E sector is ~e^{−800} there. It is reported from the window fit only.

**Independent evaluator** (`true_residual`).
- Lab frame, no channels, no series, no Born.
- GL16 panels (h = 0.25 on [0, 2e4], then growing), exact exponential scans (lfilter), sources to S + 2e5.
- Full Q.
- Residual of the composite (Chebyshev interior ∪ cubic-spline exterior), then propagated by the exact 𝔇_k⁻¹ (Y_k, W units).

## 2. Problems found on the way (each affects a predecessor)
1. **The local BS series is unstable as a row operator on a resolving grid.** 323 applied it to u as an order-M ODE.
   - Order M ≥ 3 introduces spurious roots of size ~\|c\|^{(M+1)/(M−1)}(WC)^{−1/(M−1)} ~ 0.8, i.e. a length scale of ~1.
   - On a grid that resolves them (the exp map, first spacing 0.01–0.03), M = 6 blows up: \|v\| goes 3e-3 → 0.26 at n ≥ 48. M = 3 is off by 8e-8.
   - 323 (affine grid, first spacing ≈ 3 at S 4700) works with M = 8 only because it **cannot resolve** the spurious modes.
   - Yet the operator-level test shows M = 1 is wrong by 2.5e-3 relative (M = 4 is needed).
   - Fix: exact product integration plus endpoint-only series (§1).
2. **Exterior Born resonance.** Explicit derivative terms (local series), or putting C(ℓ(φ) − ℓ_k) into α, resonate with the channel's homogeneous mode. The ratio is ~\|WC·Δℓ\|/Re α ~ 3–11, so it diverges (seen as ×20 per sweep). Fix: the plain diagonal α plus exact S − ℓ_k (§1).
3. **322 `extmarch322.bwd`** uses the forward weight order (wa·f_i + wb·f_{i+1}) in the backward sweep. Correct is wb·f_i + wa·f_{i+1}. This is an O(h²q) error and may be part of 322's measured O(h²) Y_ext. 322 was not edited.
4. **323's model point.** `common323.py` hard-codes Ω = 0.45660 and NXI 80. The trace is Ω = 0.43923 with street312's NXI 120. 323's tables are for a slightly different operator; 329 uses the trace values.
5. **KAP0.** street312's own O16 calibration on the true trace gives kap0 = 0.01363 (K_c 3 and 8), whereas 321/324/329 use 0.01511 (10 %, MODEL). The core329 blocks (KAP0 0.01511) and the street312 blocks (0.01363) differ partly for this reason.
6. **Channel block norms are representation artefacts.** In the channel representation, the split u ↔ e^{−iωs}w is fixed only weakly: the channels have no BC, and the homogeneous carrier modes become representable as N grows. J⁻¹Ld therefore has near-null "split" directions:
   - the G_slow[1][1] block is 27 at N 32 and 254 at N 64;
   - Ĝ_lab is 7e4.
   These numbers are **not** operator norms of the lab problem. Block norms must come from a single-channel resolved representation (`core329.py`). The lab solution itself is unaffected: TRUE residual 1e-10–1e-12.

## 3. Results
### 3.1 Linear k = 1 (QOFF): pipeline against 322 (`run329_K1_QOFF_N64_H0.25.log`, `compare329.py --322`)
**Schwarz.** \|δn\| = 4.2e-4, 5.0e-7, 6.3e-9, 5.1e-11, 2.8e-13.

**TRUE residual.**
- Raw: 1.5e-12 (interior), 2.3e-12 (interface), 1.6e-12 (exterior).
- Propagated: Y_int 4.6e-12, Y_ifc 7.3e-11, Y_ext 1.6e-10.
- At N 48 / H 0.5 the same total is 9.2e-10, driven by the O(H²) march.

**Against 322's independent single-channel solutions** (y units, evaluated at their nodes):

| 322 solution | s ≤ 600 | s ≤ 1200 | whole range |
|---|---|---|---|
| S1200 n320 Schwarz-1 (same X, marched exterior) | **9.0e-12** | 2.7e-10 | — |
| S3600 n960 'match' (322's reference) | 2.0e-9 | — | 6.8e-9 (to 3600) |
| S2400 n640 | 1.1e-9 | — | 6.5e-9 |

So the pipeline reproduces 322's own best solution to 1e-11 where both are converged. The 2e-9 difference against 322's reference is that reference's documented floor (322 §5).

### 3.2 Nonlinear K_c = 3, N 64, H 0.25 (`run329_K3_N64_H0.25.log`)
| k | raw r: int / ifc / ext | Y_int | Y_ifc | Y_ext | Y_k (max, at s) |
|---|---|---|---|---|---|
| 0 | 2.2e-12 / 2.4e-11 / 1.5e-10 | 5e-15 | 5e-13 | 5e-12 | 5.2e-12 (18000) |
| 1 | 2.2e-11 / 2.2e-11 / 8.9e-12 | 1.3e-10 | 3.8e-10 | 9.7e-10 | **9.7e-10** (1469) |
| 2 | 4.5e-11 / 2.0e-12 / 1.3e-12 | 3.5e-10 | 4.5e-11 | 4.8e-11 | **3.5e-10** (77) |
| 3 | 2.4e-11 / 2.7e-12 / 4.5e-13 | 1.1e-10 | 4.3e-12 | 2.5e-12 | **1.1e-10** (42) |

(The ±k rows agree to 1e-14.)

Resolution:
- At N 32 / H 0.5 the k = 1 total is 8.7e-9 (test run, not kept), and at N 64 it is 9.7e-10.
- 323's honest k = 1 figure was ~5e-9 (leading-order closure). Its k = 3 closure error was 1e-4 relative; here it is 1.1e-10 absolute against A₃ = 3e-5, i.e. ~4e-6 relative, and that includes the nonlinear terms.

### 3.3 Nonlinear, against the finer run N 96 / H 0.125 (`compare329.py` → `compare329_N64_vs_N96.log`)
Finer run (`run329_K3_N96_H0.125.log`): Schwarz |δn| 4.9e-10 after 3 sweeps; TRUE Y_k = 2.3e-10 (k=1), 1.1e-10 (k=2), 5.5e-11 (k=3), 4e-12 (k=0).
Solution-level difference N 64/H 0.25 vs N 96/H 0.125 (sup |ΔY_k|, W units):

| k | interior [0,S] | exterior [S, 2e4] | argmax s |
|---|---|---|---|
| 0 | 5.1e-11 | 7.1e-11 | 19991 |
| 1 | 5.3e-10 | **1.45e-9** | 1202 (interface) |
| 2 | 3.7e-10 | 1.6e-10 | 77 |
| 3 | 1.3e-10 | 8.8e-12 | 42 |

So the N 64 solution is accurate to ≤ 1.5e-9 (k=1, at the interface — the O(H²) march start), consistent with its TRUE Y₁ = 9.7e-10. The honest k = 1 accuracy is therefore **~1e-9**, ×5 better than 323's honest ~5e-9 and with the interface now included.

## 4. 321's matching constants (k = 1, 3; `fit321`, nonlinear K_c 3)
| s | 𝒜₁ | 𝔅₁ | 𝒜₃ | 𝔅₃ |
|---|---|---|---|---|
| 50 | 1.013 − 0.008i | 0.9905 − 0.0032i | 1.036 − 0.026i | 1.0054 − 0.0157i |
| 300 | 1.045 − 0.007i | 0.9885 − 0.0187i | 1.121 − 0.025i | 1.0061 − 0.0190i |
| 1150 | 1.181 − 0.004i | 0.9882 − 0.0312i | 1.640 − 0.018i | 1.0063 − 0.0215i |
| 2000 | 1.230 − 0.004i | 0.9877 − 0.0372i | 1.858 − 0.020i | 1.0063 − 0.0231i |
| 5200 | 1.326 − 0.005i | 0.9865 − 0.0502i | — | 1.0063 − 0.0271i |
| 16200 | — (y^E < 1e-11) | 0.9841 − 0.0709i | — | 1.0062 − 0.0340i |

**𝔅.** 321's wave shape is right to ≈ 1 % in modulus. 321 V2 (linear) found 0.987 − 0.025i, the same within the drift. The phase drifts by an extra ≈ −0.012/ln s (k = 1) and −0.003/ln s (k = 3) beyond 321's κ_H/D̃. That is consistent with 321's own "−0.026 measured vs −0.022 predicted", now over 5.8 e-folds of s.

**𝒜.** It is not a constant. 321's E-sector ODE (`ode_E`: ρ(μ) interpolation, k = 0 loop) decays faster than the model's street channel:
- by ≈ 5e-5 in rate at k = 1 (~ρ\* size);
- by roughly 2–3× that at k = 3, which is Reynolds-slaved.

The pipeline solution is the one validated by the independent residual (2e-11), so the discrepancy sits in 321's E-sector closed form. **Consequence.** A matching at s_m with 321's E sector (321 route (i)) would carry a ≥ 1e-2 relative error in 𝒜. The pipeline does not use it: the E sector is resolved numerically and is dead (< 1e-14) by s ≈ 1e4.

## 5. The weighted block constant and 324's target (`core329.py`, `blocks329.py`)
### 5.1 Resolved core [0, S], K ≤ 3
Single channel, affine CGL n = 240/320 per harmonic, 322's ξ-ODE BS, R(S) = 0 (moments as data), linearised at the pipeline solution.

- **Ĝ_core = 40.61 / 40.63** (n 240/320); the blocks agree to 1e-3.
- Gdiag_core (finite interval): 0.80, 265, 48, 24.
- G[k][l] blocks (l folded ±):

| k \\ l | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| 0 | 2.19 | 0.76 | 0.89 | 0.48 |
| 1 | 15.0 | 8.86 | 10.9 | 5.89 |
| 2 | 4.55 | 2.67 | 4.36 | 2.22 |
| 3 | 0.89 | 0.53 | 0.81 | 1.47 |

### 5.2 street312 (unchanged) on the true trace, K_c 8, n 64
- Ĝ = 40.95 (pod: 40.05).
- **Gdiag for every k, with no extrapolation:** 1.69, 534.5, 89.0, 40.6, 23.4, 15.2, 10.6, 7.84, 6.02. 324 extrapolated k ≥ 3 from 103·γ₂/γ_k.
- Unweighted Z₂ = 615 (324: 650).
- The street312 K_c 3 blocks are ≤ 20 % below the resolved core. The causes are KAP0 0.01363 vs 0.01511, the finite interval, and the carrier resolution. So the spliced table scales the k or l > 3 blocks by ×1.199, the worst ratio.

### 5.3 324's quantities (z2w324's rows, measured Gdiag, fac = 1/0.9 as 324 assumed)
| weights (a₀, q) | B̂_ω | Z₂_ω | Y-threshold 1/(4B̂²Z₂) |
|---|---|---|---|
| unweighted | 49.8 | 615 | 1.6e-7 |
| 324 recommended (0.1, 0.3) | **17.3** | 25.4 | **3.3e-5** |
| best geometric (0.1, 0.316) | 16.7 | 26.5 | 3.4e-5 |
| *street312 blocks alone (0.1, 0.3)* | *16.8* | *25.4* | *3.5e-5* |

- **Reading.** The weighted B̂_ω is **17, not 44.5**. The k = 0 rows have small off-diagonal blocks (≤ 0.9, so ×1/a₀ costs ≤ 10.7). The binding row is k = 2, through 1/q: 2.67/0.3 + 4.36 + … So 324's 4.7e-6 target becomes **3.3e-5 (×7 looser)**.
- The pipeline's Y_ω (k ≤ 3) is 1.25e-9, a margin of ×2.7e4.
- **Conditional on:**
  - fac = (1 + Z_𝒦)/(1 − r) ≤ 1/0.9. The split problem's Z_𝒦 and r are not measured. street312's own r = 32 comes from its mapped-grid Z₁^proj, which the split removes but nobody has measured yet.
  - Y_k for k = 4–8, from the pod run.
  - MODEL β (Z₂) and n_η = 1.
- The channel-representation block norms in `street329_*.json` (`blocks`) are **not** to be used (§2.6).

## 5b. Rerun with 328's exact η-closure (`ETA=global`, now the default)
The runs above (§3, §5) used street312's β verbatim, i.e. the **rescaled** n_η = 1 closure (even-k ← odd×odd sign +1). 328 showed the exact Galerkin ratio is T_{1;00}/T_{0;01} = **−2**, and that this one sign decides the fold. `street329.py` now multiplies β_{jl} (j, l, k ≠ 0) by T_{cls k; cls j, cls l}/T_{0;01} from 328's exact Hermite triples (factors: (1,1)→2 and (3,−1)→2: −2; odd k: 1; even×even→even: 0; k = 0 rows keep 312's rule as in 328). `ETA=312` reproduces §3. core329/blocks329 follow the same switch (blocks329 multiplies z2w324's |β| rows accordingly; outputs tagged `_eta`). Old outputs kept as `*_312closure.*`.

**Run** (`run329_K3_N64_H0.25_eta.log`, `street329_K3_N64_H0.25_Q0_eta.json`, `sol329_K3_N64_H0.25_Q0_eta.npz`; 14 min): Newton converges at every λ (|F| 1.6e-12), Schwarz |δn| 4.3e-4 → 3.5e-7 → 4.7e-9 → 3.9e-11. Street sups change: |y₂| 4.9e-2 → 6.1e-2, |y₀| 1.4e-2 → 5.9e-3; cross wave (2,1) 7.6e-5 → 1.5e-4.

| k | raw r: int / ifc / ext | Y_int | Y_ifc | Y_ext | Y_k |
|---|---|---|---|---|---|
| 0 | 3.5e-12 / 9.8e-12 / 1.1e-11 | 3e-14 | 3e-13 | 2.0e-12 | 2.0e-12 |
| 1 | 3.6e-11 / 4.1e-12 / 1.2e-12 | 1.6e-10 | 7.8e-11 | 1.4e-10 | **1.6e-10** |
| 2 | 8.9e-11 / 6.5e-13 / 4e-14 | 6.9e-10 | 1.7e-12 | 1.7e-12 | **6.9e-10** |
| 3 | 3.9e-11 / 4.7e-12 / 5e-13 | 1.9e-10 | 7.2e-12 | 2.0e-12 | **1.9e-10** |

321 constants under this closure: 𝔅₁ = 0.993 → 0.985 (phase −0.003 → −0.071), unchanged in substance. 𝔅₃ ≈ 2.0 − 0.58i (321's k = 3 wave formula is built on the 312 closure E-sector, so it is off ×2 here); 𝒜₁(s) is far from constant (0.86 → 0.06) because 321's `ode_E` E-sector still uses the 312 sign. **321's E-sector/k = 3 closed forms must be redone with the exact closure**; the pipeline does not depend on them.

**Block constant under the exact closure** (`core329_K3_n{240,320}_eta.log/json`, `blocks329_K8_eta.log`, `blocks329_K8_n64_eta.json`):
- Resolved core K ≤ 3: **Ĝ_core = 4.21** (n 240: 4.204, n 320: 4.209), ‖J⁻¹‖ 293, against 40.6 / 1590 with the 312 sign. Cross-check: the 312-closure core on the old solution reproduces 40.61; the η-closure Jacobian at the old solution gives 6.2. So the ×10 drop is the closure (consistent with 328: no fold, the 312 sign sits near a fold), not the solution.
- Blocks G[k][l] (k,l ≤ 3): diag 1.05, 1.68, 1.46, 1.10; off-diagonals ≤ 0.89.
- Z₂_ω rises (k = 2 row doubles): 25.4 → **43.1** at (0.1, 0.3); unweighted 615 (k = 1 row, unchanged).
- Spliced into street312's K_c 8 dump (k or l > 3 blocks **unscaled** street312, i.e. still the 312 sign, mapped grid; `RATMIN=1`, the core/312 ratio 0.71 is not used to shrink them):

| weights (a₀, q) | B̂_ω | Z₂_ω | Y-threshold |
|---|---|---|---|
| unweighted | 8.5 | 615 | 5.6e-6 |
| 324 recommended (0.1, 0.3) | **9.8** | 43.1 | **6.1e-5** |
| best geometric (0.074, 0.50) | 4.0 | 41.5 | 3.8e-4 (leans on the unresolved k ≥ 4 blocks; not to be used) |

- Pipeline Y_ω (k ≤ 3) at (0.1, 0.3): 2.3e-9 → margin ×2.7e4 against 6.1e-5.

**Reading for 324.** 324's 4.7e-6 rested on B̂_ω ≈ 44.5. Measured: B̂_ω = 17.3 (312 closure) or 9.8 (328 exact closure, k ≤ 3 resolved). The referee's ×11 tightening (1/a₀ inflation) **does not occur** under either closure: the k = 0 off-diagonal blocks are ≤ 0.9 (312) / ≤ 0.06 (exact). The target **loosens**, to 3.3e-5 (312) or 6.1e-5 (exact; the larger Z₂_ω partly offsets the smaller B̂). Still conditional on fac (Z_𝒦, r unmeasured), k = 4–8 blocks and residuals (pod), MODEL β, n_η = 1, and on which closure sign is physical (328 open item).

## 6. Pod command (full K_c = 8, TRACE_JSON)
```
cd /root/cyl/prod/final_proof/scripts/a329
export OMP_NUM_THREADS=8 ETA=global TRACE_JSON=/root/cyl/prod/final_proof/scripts/a242/trace242_R300_orbit_23_14_128_8.json
KC=8 MCH=3 N=64 H=0.25 D1=1.2e4 DMAX=2e5 DREF=2e4 NSW=3 JB=12 BLOCKS=0 python3 street329.py > run329_K8_N64_eta.log 2>&1
NCORE=480 python3 core329.py sol329_K8_N64_H0.25_Q0_eta.npz > core329_K8_n480_eta.log 2>&1
KC=8 NC=64 PIPE=street329_K8_N64_H0.25_Q0_eta.json CORE=core329_K8_n480_eta.json python3 blocks329.py > blocks329_K8_pod_eta.log 2>&1
# fine reference + comparison:
KC=8 MCH=3 N=96 H=0.125 BLOCKS=0 FIT321=0 python3 street329.py > run329_K8_N96_eta.log 2>&1 && python3 compare329.py sol329_K8_N64_H0.25_Q0_eta.npz sol329_K8_N96_H0.125_Q0_eta.npz
# 312-closure comparison: repeat with ETA=312 (outputs untagged)
```
Sizing (K_c 8, MCH 3):
- 129 channel blocks, N = 8385 unknowns: the dense complex Jacobian is 1.1 GB, so ≈ 3 GB peak with BLOCKS=0.
- core329: 5457² complex, ≈ 2.5 GB.
- Estimated ≈ 1.5–2 h at about 90 s per Born sweep. The local K_c 3 run took 27 min on 2 cores.
- Note: core329 at K 8 with n 320 does not resolve the k ≥ 4 carriers (n ≳ 1.2\|θ_k\|S/2). At K 3 the block norms were insensitive to n (240 vs 320: 1e-3). Re-check with NCORE=480 on the pod.

## 7. Honest status
- **Done (IND):**
  - One pipeline joining 323's interior to 322's exterior through Lemma 322.1, nonlinear, with closed cross-channels.
  - Measured against an evaluator that shares none of its discretisation choices. TRUE residual Y_k ≤ 1e-9 (k ≤ 3, K_c 3), interface included.
  - It reproduces 322's own solution to 1e-11 (linear).
  - The 324 block constant is measured (resolved core + street312 dump) and the target recomputed: 3.3e-5.
- **Not done:**
  - K_c 8 (pod).
  - Y_far beyond s = 2e4: only the closure is in place, and 321's R_SI budget is heuristic.
  - Z_𝒦, r of the split theorem (fac is assumed).
  - The arb versions of everything.
  - 321's 𝒜 discrepancy (≈ 5e-5 rate) is unexplained on the 321 side.
- **Caveats:**
  - Model inputs only (ledger scalars, KAP0 0.01511). The trace's own kap0 calibration differs by 10 %.
  - n_η = 1 (325: not convergent in n_η).
  - **Closure sign.** Results are given for both the 312 sign (+1) and 328's exact −2 (default). Residual quality is the same (Y_k ≤ 1e-9 either way); the block constant moves ×4 in Ĝ_core (40.6 → 4.2) and the target 3.3e-5 → 6.1e-5. Which sign is physical is still 328's open item (DNS / 242 march). k ≥ 4 blocks in the splice are still 312-sign, mapped-grid.
  - 321's E-sector and k = 3 wave forms assume the 312 sign; under the exact closure 𝔅₃ ≈ 2.0 − 0.58i and 𝒜₁ is not constant. They need redoing on the 321 side, not here.
