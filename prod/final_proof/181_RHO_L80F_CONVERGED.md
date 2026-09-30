# 181 — ρ̂ on L80f: tail ratio vs Lt, composites at matching k (item 28 follow-up; referee-amended)

Scripts (logs in scripts/; float, IND; real mean flow of pol_k16):
- qsr_ratio.py → qsr_ratio_L80f_M2.log, qsr_ratio_L80f_M3.log, qsr_ratio_L80f_k265.log
- px13_L80f_k.py → px13_L80f_k.log
- px13_L80f_K.py → px13_L80f_K.log

## 1. T*_L / T_B tail ratio on L80f vs Lt (Mq = 2; Mq = 3 at Lt 4 in brackets)
| k | Lt = 2 | 4 | 8 | 12 | 16 |
|---|---|---|---|---|---|
| 25 | 0.999 | 1.168 (1.253) | 1.184 (1.242) | 1.185 | **1.185** |
| 50 | 0.999 | 1.096 | 1.220 | 1.192 | **1.189** |
| 100 | 0.999 | 0.999 (0.999) | 1.146 (1.181) | 1.169 | **1.152** |
| 200 | 1.000 | 1.000 | 1.000 | 1.107 | **1.125** |
| 265 | — | — | 1.000 | 1.055 | **1.106** (still rising) |

- The ratio jumps away from 1 at a k-dependent threshold Lt (the signature of under-resolution). It sits at ≈ 1.15–1.19 for k ≤ 100 at Lt 12–16 (k = 100 moves 1.146 → 1.169 → 1.152, non-monotone) and is still rising at k ≥ 200. **Not converged.**
- Mq = 3 adds +3–5 % at Lt = 8 (1.242 vs 1.184 at k = 25). Mq is also unconverged.
- 139's "ratio 1.00 for all k" was a low-Lt artefact (Lt ≤ 6 on coarser layouts).
- Mq = 3 raises the k = 25 value (1.17 → 1.25 at Lt 4), so the Mq-convergence is also open.

## 2. Composites at matching k, and ρ̂ vs the time-tail threshold K
The joint T⊕Ê block of 91/109 starts at k = K − 25, and r1 ~ k^{−½} is worst at the band's bottom. So the composites are taken at k = K − 25, with a13b's K set to K.

**Referee correction:** a13b_rho_v3 imports K at load time, so setting fk.K reached only cnn/loop, not the band recursion. With the recursion patched too, K = 240 gives ρ̂(X = 86) = 1.21 (not 0.97). For K ≤ 200 the recursion (nb = 8 bands of width 25) is undefined (kn ≤ 0). Other inputs are tied to K = 290 and stale: a4b_ttail resp, g_T = 73.1/0.85, Λ = 6.025. **Only the K = 290 row is internally consistent:**

| K (band from k) | λ_tcB | κ_c | r1 | ρ̂(X = 86) | ρ̂(X = 98) |
|---|---|---|---|---|---|
| 290 (265) | 0.889 | 0.045 | 0.373 | **0.813** | **0.925** |
| 240 (215), recursion patched (referee) | 1.003 | 0.051 | 0.415 | 1.21 | — |

- At K = 290 with the measured (unconverged) k = 265 ratio 1.106: X = 95.1 → ρ̂ ≈ 0.90. If the ratio rises to ~1.14–1.19: ρ̂ ≈ 0.93–0.96+ (the upper end extrapolates past X = 98).

## 3. Verdict (item 28) [IND]
- **At the recursion's native K = 290, ρ̂ on L80f ≈ 0.81–0.96: below 1 but marginal**, and conditional on (a) the Lt/Mq convergence of the tail ratio at k ≈ 265 and (b) the stale pre-154 inputs (resp, g_T, Λ, fk.MAIN).
- At K = 240 (the patched recursion) ρ̂ ≈ 1.2. For smaller K the recursion as built is undefined.
- **Whether 154 even keeps 78's joint T⊕Ê block is itself OPEN.** 154 §1.7–1.8 states the tails as T*_L plus the 83 SPLIT with K ≈ 25–28, and I1 voids the K_E = 290 constants. So ρ̂ must first be re-posed in 154's frame, not reran with old constants. → item 29.
- The recursion's constants (a13b fk.MAIN: G = 12, C_U = 1.75, Λ = 6.025, 78's sups) are pre-154. Every number here is relative to them.

## Status
| item | status |
|---|---|
| 28: ρ̂ on L80f | **REDUCED (IND)**: at K = 290, ρ̂ ≈ 0.81–0.96 (marginal; the ratio is unconverged; the inputs are pre-154). Whether ρ̂ (the joint T⊕Ê block) exists in 154's architecture is OPEN |
| Tail ratio convergence | NOT converged in Lt or Mq (≈ 1.15–1.19 at k ≤ 100; rising at k ≥ 200) |
| 27 | unchanged from 180 (27a closed; C3 open) |
| NEW → item 29 | re-pose ρ̂ in 154's frame (does the joint T⊕Ê block survive?) before any rerun |

## Referee (2026-09-29)
- (1) AMEND: the Mq = 3 Lt = 8 values are added.
- (2) REJECT the K-scan: K was frozen in bandY3; only K = 290 is valid.
- (3) AMEND: not converged.
- (4) AMEND.
- (5) REJECT the architecture wording: whether 154 keeps the joint block is open.
- (6) REJECT "converged" and "DONE".
- All applied.
