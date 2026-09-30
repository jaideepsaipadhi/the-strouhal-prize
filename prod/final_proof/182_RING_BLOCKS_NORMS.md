# 182 — Items 4–8: k=1 border, wider S₁, the norm question, direct x_b, items 9/11

Script: scripts/y_direct2.py (blocks y = E_{c→e}, x = E_{e→c}; data classes L2 (compact stream fn), Q (quotient, general), Hm1;
output L² or H⁻¹ quotient), scripts/cchi.py (+ 1-D partition scans inline, reproduced in §3). All FLOAT, IND.
Core = pol_k16 mean flow (db_orbit_R100_*), Dirichlet at r=1, R_D=100. Exterior (x) = 112's L_w: e₁ + χ_w(Ū−e₁), χ_w on [28.9,34.7];
data on r ≥ ρ_a, cut χ₂ on [20,24]. Layout: ρ₀=20, ρ₀′=24, ρ_a=28.9, ρ_b=34.7, S₁=[37,50] unless stated. Grids N96 (h .0598) and N192 (h .0299).

## 1. Cross-check with 179
Q-data/L²-out, N96: y₀ = 10.3, y₁(phase) = 13.6, k≥2 plateau 1.40. N192: 10.2, 14.4, 1.42. 179's 0.69 plateau used ‖y‖ (full edge
vector, ≥ quotient norm) as denominator — biased low by ≈2×, as 179 flagged. **Under the current (field-level) partition the correct y plateau is 1.42.**

## 2. Item 6 — the norm question (answer)
| data / out (N96, k = 0, 1ph, 2) | y |
|---|---|
| L² compact-stream / L² | 8.57, 14.9, 0.48 |
| Q (quotient) / L² | 10.3, 13.6, 1.50 |
| L² / H⁻¹ | 44.6, 39.9, 6.7 |
| H⁻¹ / H⁻¹ | 67.2, 62.7, 11.7 |
- L²-solenoidal output is the right (and best) choice; H⁻¹ anywhere costs 5–10×. Keep Y = L² mod gradients.
- The k≥2 plateau is entirely the Leray tail of truncated data: data χ̃₁f has Pχ̃₁f **not** supported in r ≤ ρ_b; its stream function is harmonic
  outside and reaches S₁. Compact-stream data: y(k=16,64,90) = 0.083, 0.053, 0.047 (N192) vs Q 1.42.
- **Design fix (stream-function partition):** apply the cut-offs to the stream function, A f = χ₁C G(χ̃₁ψ_f) + χ₂X G(χ̃₂ψ_f), ψ_f = G⁻¹f.
  Since G(χ̃₁ψ)+G(χ̃₂ψ) = f exactly, L A = I + E with the same E-structure (no new term); the pieces fed to C and X have compact stream functions.
  ψ normalised ψ|_{r=1}=0 (the core's Dirichlet condition); the outer piece is taken modulo the m=0 log/constant mode, which must be treated explicitly. Cost: partition constant c_χ = sup‖∇(χ̃ψ)‖/‖∇ψ‖. Whole-plane, per angular mode (1-D exact problem, wall ψ=const, radial mode normalised at the ramp):
  m≥1 (1-D, exact separation): m=1 1.95, m=2 1.48, m≥3 ≤1.30. **m=0 is the worst mode** (referee): with ψ(1)=0 forced, c_χ = 2.40 (R_D=100), 3.06 (R_D=400), ≈4.3 whole plane (√(log ρ_a/log(ρ_b/ρ_a))). A wider ramp [24,42] gives 1.55/1.91 (R_D 100/400). The earlier 1.05 used a ramp normalisation that is illegal for the Dirichlet core.
  Needs: rigorous 1-D bound (easy, interval) and 105/154 text change. Not yet adopted.

## 3. Item 7 — direct x_b = ‖P E_{e→c}‖
| k | 0 | 1 | 2 | 16 | 40 | 64 | 90 |
|---|---|---|---|---|---|---|---|
| x compact (N96/N192) | 28.1 / 31.9 | 9.0 / 13.1 | 0.071 | 0.0034 / 0.0049 | 0.0014 | 0.0012 | 0.00086 |
| x quotient Q (N192) | 37.2 | 12.8 | 2.66 | 2.20 | – | 2.20 | 2.20 |

## 4. Items 8/9/11 — ζ(k≥120) majorant ρ_R·x·y (ρ_R = 0.2, need ≤ 0.5)
- Current field partition (Q): 0.2·2.20·1.42 = **0.62 > 0.5 — fails** (was 0.69 with proxy x).
- Stream partition: 0.2·4.3²·0.0012·0.053 ≈ **2e-4 — closes by a wide margin**, and G_b in 179's band bound improves correspondingly.
- Caveats: k ≤ 90 resolved on N192; k ≥ 120 by monotone trend (x, y decreasing k=16→90). IND float. Conditional on: adopting §2's partition, explicit m=0 log-mode treatment, k≥120 extrapolation. Compact x assumes data truncated at R_D; the whole-plane log tail is not covered.

## 5. Item 4 — k=1 border
N96: none 8.2, phase 14.9, eigenpair-deflation 15.8, 2-D (phase+eig) 13.7 with border Gram cond 2e17 (the Ω column ≈ the eigenvector: degenerate, not a lever).
N192: none 54.6 (unbordered value is resonance-sensitive: 8.2→54.6 with grid), phase 14.6. **No border lowers y₁ below ≈14; 137's 2-D border is not a lever.** y₁ ≈ 14.5 (×c_χ ≈ 35–62 under stream partition) stands; the fix must come from 161's budget (item 29).

## 6. Item 5 — wider S₁ (k=0, compact data, N96)
S₁ = [37,50]: 8.57; [37,60]: 4.88; [37,70]: 3.86; [45,70]: 5.23. k=1 phased: 15.2, 15.5, 16.4 (no gain).
[37,60] satisfies 127's ρ_c ≤ R₂/√2 = 70.7. **Open:** DtN reflection ρ_R at ρ_c = 60 (170 re-run) — not done here. 2.4–2.8 (178 proxy) not reproduced; direct gives ≈3.9 at best.

## Status
| item | status |
|---|---|
| 4 | CLOSED NEGATIVE: border no lever; y₁ ≈ 14.5 IND |
| 5 | PARTIAL: y₀ 8.6 → 4.9 ([37,60]) / 3.9 ([37,70]); reflection check open |
| 6 | ANSWERED: L²-sol out; quotient data plateau 1.42; stream-partition design gives compact class at cost c_χ = 2.4 (R_D=100) … 4.3 (whole plane); m=0 needs explicit treatment |
| 7 | MEASURED IND (both partitions) |
| 9/11 | Close under stream partition (majorant ~1e-4); FAIL (0.62) under field partition. Conditional on design adoption + rigor |

Referee (v30): §1, Q-code, 5, 7 ACCEPT; §2/3 c_χ 1.95 REJECTED → m=0 worst, 2.4–4.3; items 4, 6, 9/11 AMENDED as above.

## 7. v30 — adoption + direct measurement on the partitioned data (dcl = SP)
Stream partition adopted in 105 (amendment) and 154 §1.1. m=0 handled explicitly: ψ_y(1)=0 (wall), whole-grid ψ (no ψ-pinning at ρ_b).
Direct y/x on data Π_i y, normalised by ‖Py‖ (N192, R_D=100, S₁=[37,50]; so c_χ is *inside* these numbers):
| k | 0 | 1 | 1 phase | 2 | 16 | 64 | 90 |
|---|---|---|---|---|---|---|---|
| y | 7.49 | 53.7 | 14.3 | 0.467 | 0.083 | 0.053 | 0.047 |
| x | 31.1 | 12.8 | – | 1.94 | 0.0015 | 0.00038 | 0.00027 |
Also measured: m=0-only, ψ(1)=0 (S0): y = 7.86, 7.73 (k1 ph), 0.19, 0.079, 0.047 — no plateau. m=0 FIELD cut (R0): plateau 0.69 = 179's plateau → field cut of the m=0 mode is what 179 saw; rejected.
Values are Lanczos estimates (tol 1e-3, ≤60 it): lower bounds on the norms, not majorants. Commands: `python3 y_direct2.py {y|x} 100 0.0299 192 SP L2 20 24 28.9 34.7 37 50 0 <k…>`. m=0 values use ψ(R_D)=0; the O(1/log R_D) truncation bias is not bounded. **Grid sensitivity:** x(k=2,3) = 1.94, 0.15 on N192 vs 0.020, 0.0070 on N96 (referee rerun) — unresolved, likely a near-resonance of L_w at 2iΩ on the finer grid; k≥4 agree to ×1.5.
**Items 9/11:** ζ(k≥120) majorant ρ_R·x·y ≤ 0.2·0.0015·0.083 ≈ 2.5e-5 using the k=16 values as majorants of the decreasing sequence (≈3e-6 at k=90). Items 9/11 close **conditionally** on (i) rigorous upper bounds for x, y at k=16, (ii) a proof of monotone decay for k≥120, (iii) a bound on the R_D=100 truncation. Currently an IND float estimate.
Referee (v30b): SP code/adjoint ACCEPT; 105 body lines, X-on-m=0 lemma, kernel wording, 9/11 wording AMENDED as above; δΩ/ζ and border rows to re-measure on Π-data.
