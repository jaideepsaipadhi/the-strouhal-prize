# 46 — K_tail vs wall shear, and what it costs on the pod

2026-09-27. Inputs: 19 (Lemma GP, (GP2-q)), 26, 40 (second-order drift δq), 47 (D1: energy tail, GP-E), 38 (certinv), 02 v11 P10-3 (dense cost). 02 is NOT edited; ledger entries proposed in §6.
Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN as in 15/19/40. **Everything numeric here is INDICATIVE (float)**, and every sup (G₀, G_A, C₀, C_osc^W) is still an assumed value pending List II #8 on the re-solved orbit.

Scripts (all in `scripts/`):
- `ktail_gp.py [Ω] [C0] [Cosc]`: K_GP(q̂ ≤ ½, 1) of 19 (GP2-q) for G₀ ∈ {2.5, 5, 8, 11.22, 15}. ~50 s.
- `ktail_drift.py [Ω]`: K₂ = min K with q̂(K;G₀) ≤ ½ and q(K;G_A) + δq(K;G₀,G_A) ≤ ½ (40's chain, 19's q̂ at G₀). `FAST=1` = η = 0 only + 6-step geometric bisection on [250, 8000] (reported value is the upper end, ≤ 6% above the true crossing). `PART/NPART` split. ~25 min on 2 cores with FAST. Log: `cert/ktail_drift_fast.log`.
- `ktail_cost.py`: dense model with resolution growth (earlier draft; kept).
- `ktail_struct.py [K...]`: dense vs structured (static-condensation) pod hours, and K_E(G_tot). Log: `cert/ktail_struct.log`.
- `tail_window_KGP.py` (14, no-W): cross-check started, not finished in the sandbox budget (too slow at nt = 128). 19 already showed W raises K_GP by 5–15% over it, so it is not needed for the verdict.

## Status table

| # | item | result | label |
|---|---|---|---|
| 1 | K_GP(½) at Ω = 0.42, C₀ = 1.5, C_osc^W = 0.25 | G₀ = 2.5 / 5 / 8 / 11.22 / 15 → **287 / 377 / 473 / 571 / 680** (q ≤ 1: 143 / 189 / 237 / 285 / 338). Ω = 0.45: 268 / 351 / 442 / 533 / 635 | INDICATIVE |
| 2 | K_GP is not the binding threshold | 40's δq dominates at every G₀ (row 3). At K₂ the q̂ part is only 0.11–0.28 | INDICATIVE |
| 3 | Sup time tail K_tail = K₂(½) | (G₀, G_A) = (2.5, 2.5) **628**; (5, 5) **1202**; (8, 8) **1854**; (11.22, 11.22) **2566**; (15, 15) **3364**; (2.5–8, 11.22) 2566; (11.22, 20) 4410; (15, 20) 4655 | INDICATIVE (η = 0; 40's η-optimised log-interp gave 2080 at G_A = 11.22, so FAST is ≈ 20% conservative there) |
| 4 | Scaling | K₂ ≈ 250·G_A (≈ G_A-linear over 2.5–15, consistent with δq ∝ G_A²K^{−7/4} plus q̂ falling); G₀ moves K₂ < 6% at fixed G_A = 11.22 | INDICATIVE |
| 5 | Energy time tail K_E = (2G_tot + C₀√(2G_tot/ν))/Ω (47 §6(ii), C₀ = 1.6) | G_tot = 2.5 / 5.5 / 8 / 11.22 / 15 / 20 → **60 / 98 / 125 / 156 / 190 / 233**. Grows ~√G, not linearly | formula from 47, INDICATIVE; coupling terms OPEN (47 R7) |
| 6 | Dense certinv | Energy-sector block n = 1.2e6: 3.2e4 h/harm, 2.8e4 GB. x̄ floor 3.5e5: 781 h/harm, 2.4 TB. Pod cap 503 GB ⇒ n ≤ 1.6e5. **Infeasible for every realistic block, at every K_tail** | INDICATIVE model, measured rate |
| 7 | Structured certinv | 47 fine-element model: 2.6 (floor) / 5.5 (sectors) / 18 (ring Fourier) h/harm; ×10 referee bracket | INDICATIVE, optimistic |

## Main table: K_tail vs G₀/G_A vs pod hours (serial, 128 cores, 0.13 TF, 503 GB)

Block = energy-sector per-harmonic block (47 §4, n = 1.2e6), which is what the D1 decision certifies whichever time tail is used. Structured = 5.5 h/harm nominal (bracket ×10). Dense = infeasible (memory) at this n; the "dense N96" column is the unrealistic n = 3.8e4 orbit block, shown only as a floor.

| G₀ = G_A (= G_tot) | K_tail sup (K₂) | struct h | K_tail energy (K_E) | struct h | ×10 bracket (energy) | dense |
|---|---|---|---|---|---|---|
| 2.5 | 628 | 3.5e3 | 60 | 330 | 3.3e3 | ✗ (floor alone 4.7e4 h, 2.4 TB) |
| 5 (≈ 47's 5.5) | 1202 | 6.6e3 | 98 | 540 | 5.4e3 | ✗ |
| 8 | 1854 | 1.0e4 | 125 | 690 | 6.9e3 | ✗ |
| 11.22 (provisional) | 2566 | 1.4e4 | 156 | 860 | 8.6e3 | ✗ |
| 15 | 3364 | 1.9e4 | 190 | 1.0e3 | 1.0e4 | ✗ |
| (G_A = 20) | 4410–4655 | 2.4e4–2.6e4 | 233 | 1.3e3 | 1.3e4 | ✗ |

Ring-Fourier variant (18 h/harm): multiply the struct columns by 3.3 (energy, G = 11.22: 2.8e3 h).
Reference: the old plan's K_GP = 287 with G₀ = 2.5 would be 1.6e3 h structured; it was never valid (40: δq(287) ≥ 1.18).

## Verdict

1. **Dense certinv: infeasible, full stop.** Independent of K_tail and G₀: even one x̄-floor harmonic needs 2.4 TB > 503 GB and ~780 h. The structured (static-condensation) certinv (D1-c) is a hard prerequisite.
2. **Sup time tail (K₂): infeasible in practice.** At any realistic wall shear (G_A ≥ 5) it needs 1.2e3–3.4e3 certified harmonics → 7e3–2e4 pod hours nominal (0.8–2.2 pod-years), 7e4–2e5 with the ×10 bracket. The q̂ threshold K_GP (287–680) is irrelevant; 40's δq binds, and K₂ ≈ 250·G_A.
3. **Energy time tail (GP-E): feasible, conditionally.** K_E grows only like √G: 100–190 harmonics for G ∈ [5, 15], i.e. **≈ 5e2–1e3 pod hours nominal (3–6 weeks)**, 5e3–1e4 h at the pessimistic bracket. Only this row fits a realistic pod campaign, and only if (a) the structured certinv is built and hits ≲ 10 h/harm at n ~ 1e6, and (b) GP-E's core–tail coupling (47 R7, OPEN) does not push K_E up by more than ~2×.
4. **Recommendation:** GP-E + structured certinv is the only viable plan; the sup time tail should be retired as a design option (keep 19/40 as the exterior/collar tool pending D1-e). Next inputs that move the table: measured G_A/G_tot on the re-solved orbit, and a measured structured h/harm on a real n ≈ 1e6 block.

## Self-referee

- **R1. G₀ vs G_A in the diagonal rows.** I set G₀ = G_A. G₀ = sup|τ₀| ≤ G_A (Wiener sum ≥ mean), so the diagonal is the pessimistic end for q̂ but correct for δq. The off-diagonal rows show G₀ moves K₂ by < 6% at fixed G_A, so this does not matter. ✓
- **R2. FAST vs 40.** η = 0 only; 40 found best η = 0 at K = 287 but at K ~ 2e3 the η-optimum gives 2080 vs my 2566 (≈ 20%). All sup-route numbers could drop ≈ 20%. It does not change the verdict (need ×10+). Flagged.
- **R3. Bisection resolution.** Upper endpoint of a 6-step geometric bisection: ≤ 6% conservative. ✓ stated.
- **R4. K_E formula.** It is 47's back-of-envelope with global sups and half-margin, without coupling terms. I identify G_tot with G_A for the table; G_tot (sum of gradient sups) could be larger than G_A. K_E ∝ √G, so a 2× larger G_tot costs ×1.4. OPEN, carried from 47 R7.
- **R5. Structured rate is optimistic.** 47's fine-element model is flagged optimistic; the referee found 33's S3 ~10× optimistic, and 38 measured 2.1 h at n = 9e4 (BLAS-3 target 50 min). Hence the ×10 bracket column. Even at ×10 the energy row stays ≤ 1.3e4 h, versus the sup row's ≥ 6.6e4 h (G = 5). The ordering is robust; the absolute feasibility of GP-E at ×10 is marginal (≈ 1 pod-year at G = 11). Honest.
- **R6. Block size k-independent.** Energy route has no k-reduction (47 §4), so cost = K·h. Fix(S) (half-size per harmonic, cost /8) is not used; if S-symmetry is admissible for the orbit, all structured figures drop up to ~×4–8. Not claimed.
- **R7. Parallelism.** Hours are serial pod hours; harmonics are independent jobs but the pod is one machine, so wall-clock = serial. ✓
- **R8. G₀ realism.** G₀ ≥ sup|wall shear| is still unmeasured; the rows cover 2.5–15 and G_A = 20. The 11.22 row is provisional (N96 wall-mode contamination, 40 note 1). ✓
- **R9. Ω.** Worst end Ω = 0.42 used throughout; Ω = 0.45 lowers K_GP by ≈ 7%, similarly K_E. ✓

## §6 Proposed ledger lines (for 02, not applied)

- 46 KTAIL: K_GP(½) = 287/377/473/571/680 at G₀ = 2.5/5/8/11.22/15; binding sup K₂ ≈ 250·G_A (628…3364); energy K_E = 60…190 (∝√G). Dense certinv infeasible at every K; sup tail 7e3–2e4 h structured (infeasible in practice); **GP-E + structured certinv ≈ 5e2–1e3 h (×10: 5e3–1e4 h) — the only viable plan**. INDICATIVE; OPEN: GP-E coupling, structured rate at n ~ 1e6, measured G_A.
