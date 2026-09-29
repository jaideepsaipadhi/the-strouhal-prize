# 55 — Master cost / feasibility table under the 71 GB cap

2026-09-28. Scope: every remaining pod item. Replaces the cost sections of 32 §3, 33 §3, 38 §3, 46 (all written for 503 GB) and applies REFEREE_LOG "referee of 45–46".
**02_LEAF_LEDGER.md was not edited.** No other proof file was edited. Everything is INDICATIVE: models plus measured rates, not runs.

**Pod.** 128 cores; BLAS about 0.13 TF, measured. Hard cgroup cap 71 GB (memory.max = 70 999 998 464); the working budget is **≤ 60 GB** per job, one heavy job at a time.

**Rates used.**
- Dense: `certinv.py model` gives 2n²·8 B plus 5·n·chunk·8 B per worker, and 2n³/3 + 6n³ flop at 0.13 TF.
- Structured (static condensation): the measured 2.5e-9 core-s per nnz per column (38 §3), with 12 B·nnzLU + 48 B·nnzL resident. nnz scales as in 33(c): nnzLU ≈ 1.22e4·n and nnzL ≈ 6.1e3·n, at element size n_e = 6000.
- **Key point missed in 46:** under 60 GB the *number of workers* is memory-limited. So wall time is core-h divided by the workers that fit, not by 128.

Docs 56 (new structured certinv) and 57 (D2 route) did not exist when this was written, so §7 states only the targets they must meet.

## Status table

| # | item | fits 60 GB? | pod-h | label |
|---|---|---|---|---|
| 1 | Orbit Newton N72 (rdeal, homotopy) | 'harm' 4 GB ✓. 'harm2' Fix(S) K8 dense 66 GB **✗**. 'harm2' ψ-eliminated 16 GB ✓ | 5–15 | INDICATIVE |
| 2 | Orbit Newton N96/Np97 | 'harm2' 206 GB ✗. **'harm2' ψ-eliminated 51 GB ✓ (tight)**. 'harm2' Kc=4 ψ-eliminated 27 GB ✓. 'harmse'+DEF-m about 1 GB/k ✓ | 10–30 | INDICATIVE |
| 3 | Orbit Newton N128/Np129 | 'harm2' ψ-eliminated 161 GB ✗. **'harm2' Kc=4 ψ-eliminated 45 GB ✓**. 'harmse'+DEF-m ✓ | 20–50 | INDICATIVE |
| 4 | Resolution checks (resprobe, FreeFEM wall harmonics, decay/tails, SE 15×12/Np145 and 15×16/Np193) | all ≤ 10 GB ✓ | 10–25 | INDICATIVE |
| 5 | Dense certinv, per harmonic | n ≤ **5e4** (56 GB at 32 workers; 1.8 h). n = 5.5e4 needs ≤ 8 workers. Every realistic block is larger (x̄ floor 3.5e5; energy 0.75–2.0e6) | ✗ for the proof | model |
| 6 | Current structured certinv, per harmonic | n = 1e5: 44 GB resident + 1 GB/worker, so about 15 workers and **≈ 11 h**. n = 3e5: 132 GB ✗. n = 1e6: 439 GB ✗ (and ≈ 1.7e4 core-h, i.e. 130 h even with 128 workers) | ✗ at n ≥ 1.5e5 | model, measured rate |
| 7 | Harmonics to certify | energy time tail K_E = **60 / 98 / 125 / 156 / 190 / 233** at G = 2.5 / 5.5 / 8 / 11.22 / 15 / 20. The sup/GP route needs max(K_GP, K₃) = **287–760** (up to 1050 at G = 15–20) | — | INDICATIVE (46 plus referee notes) |
| 8 | D2 (Z₀ of the low-k coupled operator) | at n_k = 9e4 each E-apply fits (≈ 40 GB). Cost is 3.6e4–9.3e5 core-h, i.e. **280–7300 pod-h**, and only the cheapest line lacks a q > 3 bound | 280–7300 | INDICATIVE (48 §5) |
| 9 | arb constant runs (p29 near/mid/far 181 jobs; P2 c_M, P3 c0_M, P4 extbd, P5 WHC ladder, P6 interior constants; 50/51 wall- and collar-arb when written) | all < 1–5 GB ✓ | **15–40** | INDICATIVE |
| 10 | **Total, current tools** | the certification blocks do not fit at all | **∞ (infeasible)**. Out-of-core at the referee rate: 1.6e4–4.4e4 | — |
| 11 | **Total, structured certinv meeting the §7 target** | ✓ | **≈ 0.9e3–1.6e3** (best D2 line), **≈ 8e3** (all-column D2) | — |
| 12 | **Single most important lever** | per-harmonic certification cost at n ~ 1e6. It is multiplied by 100–190 harmonics and also sets the D2 per-apply cost | ×15–40 | — |

## 1. Orbit Newton

Sizes are scaled from 32 §3: n ∝ N·Np at fixed K, and memory ∝ n².

| grid | pc | n | memory | LU at 0.13 TF | verdict |
|---|---|---|---|---|---|
| N72/Np73 K8 | harm2 | 90 520 | 66 GB (+14 overhead) | 6 min | ✗ killed by the cap (02 v13) |
| N72 | harm2, ψ-eliminated | 45k | 16 GB | 1 min | ✓ |
| N72 | harm | — | 4 GB | — | ✓ but stalls (v15: GMRES 4.3e-2 at 367 its); homotopy running |
| N96/Np97 K8 | harm2 | 160k | 206 GB | 36 min | ✗ |
| N96 | harm2, ψ-eliminated | 80k | 51 GB | 7 min | ✓ tight: use 1 job, no co-scheduling |
| N96 | harm2, Kc = 4, ψ-eliminated | ≈ 42k | 14 GB | 1 min | ✓ recommended; add DEF-m for k > 4 |
| N128/Np129 K8 | harm2, ψ-eliminated | 142k | 161 GB | 30 min | ✗ |
| N128 | harm2, Kc = 4, ψ-eliminated | ≈ 75k | 45 GB | 5 min | ✓ |
| SE 15×12/Np145 | harmse + DEF-m | — | ≈ 0.9 GB per k (8 GB at K8) | minutes | ✓ (34), untested on the real orbit |

- **ψ-elimination** is not implemented in 'harm2'. It halves n (÷4 memory) and is the cheapest code change that makes N96 feasible.
- **Kc < K** is already a parameter of spec_pc2. The time decay ρ ≈ 0.24–0.38 per harmonic suggests Kc = 4 keeps GMRES short. Unmeasured.
- About 6–10 Newton steps with one factorisation each, plus GMRES applies that stream the factor (5–30 s): **5–15 h at N72/N96, 20–50 h at N128** including homotopy.

## 2. Resolution checks (D3)

resprobe re-evaluation, ff_wall_harm, decay, where_tail and tau_wiener run at ≤ 10 GB each, about 1 h per grid. The SE re-solves P10-2 are 8–10 GB and several hours each. The ladder is N72 → N96 → N128 plus two SE grids: **10–25 pod-h**, on top of the §1 solves. Memory is not binding.

## 3. Per-harmonic certification

### 3.1 Dense certinv (the 38 `dense` path)

| n | 8 workers | 32 workers | h/harm |
|---|---|---|---|
| 2e4 | 8 GB | 13 GB | 0.11 |
| 4e4 | 29 GB | 39 GB | 0.91 |
| 5e4 | 44 GB | 56 GB | 1.8 |
| 5.5e4 | 53 GB | 66 ✗ | 2.4 |
| 6e4 | 62 ✗ | 77 ✗ | 3.1 |

- **Limit n ≈ 5–5.5e4.**
- Only the old N96/Np97 orbit block (3.8e4) fits, and it does not satisfy the energy-tail design (the x̄ floor alone is 3.5e5).
- Dense is useful only for regression and self-tests.

### 3.2 Current structured certinv (`cond`, n·nnz scaling), requirement vs the 60 GB cap

| n | resident (factor + 4 L copies) | workers that fit | core-h | wall h/harm |
|---|---|---|---|---|
| 1e5 | 44 GB | ≈ 15 | 170 | **≈ 11** |
| 1e5, lean (factor only, 12 B/nnz) | 15 GB | ≈ 45 | 170 | ≈ 3.8 |
| 3e5 | 132 GB ✗ (lean 44 GB, 5 workers) | — / 5 | 1.5e3 | ✗ / ≈ 300 |
| 1e6 | 439 GB ✗ (lean 146 GB ✗) | 0 | 1.7e4 | ✗ (≥ 130 even with unlimited memory) |

The n² floor (a tight weighted norm needs all n² entries of A) is the whole problem. Memory is secondary: out-of-core factor streaming would fix memory, but not the 1.7e4 core-h.

### 3.3 Structured-certinv TARGET (the requirement doc 56 must meet)

The target certifies ‖L⁻¹‖_w without forming all n² entries. Two ingredients:
- element-local dense inverses plus bounds, costing Σ_e O(n_e³);
- a certified interface Schur complement of size n_Γ, with a Neumann/Schur norm composition.

Budget: element n_e ≤ 6000, n_Γ ≤ 4·Np·(#interfaces) ≈ 3–5e4.

| n | memory target | flop target | h/harm target (0.13 TF) | vs current |
|---|---|---|---|---|
| 1e5 | ≤ 20 GB | ≤ 1e14 | **≤ 0.3** | ×35 |
| 3e5 | ≤ 35 GB | ≤ 3e14 | **≤ 1** | ×300 (and fits) |
| 1e6 | ≤ 55 GB (n_Γ² dense 20 GB + 1 element set) | ≤ 1.5e15 | **≤ 3–5** | ×30–40 over 130–190 h (and fits) |

- Fix(S) parity, if admissible for the certified blocks, halves n: roughly ÷2 memory and ÷4–8 time in the dense parts. It is not assumed in the target.
- **Hard requirement:** the interface Schur complement must stay ≤ ~5e4 (20 GB). Ring-Fourier layouts (47 §4, Np up to 3249) break this. Use angular sectors.

## 4. Number of harmonics

| G (= G_tot / G_W) | K_E (energy time tail) | sup/GP tail max(K_GP, K₃) |
|---|---|---|
| 2.5 | 60 | 287 |
| 5.5 | 98 | ≈ 377–400 |
| 8 | 125 | ≈ 473–550 |
| 11.22 | 156 | **≈ 760** |
| 15 | 190 | ≈ 900–1050 |
| 20 | 233 | > 1050 (rerun) |

- The energy tail is ×4–5 cheaper in harmonics at an equal block, and the certification is linear in K.
- Caveats: K_E's coupling terms and the b-row gap (47 C9) are OPEN. A ×2 in K_E doubles the §6 certification line.
- **Decision datum:** measured G_W and G_tot on the rdeal orbit.

## 5. D2 options (48 §5, n_k = 9e4, K = 25, m = 32; syn-like state)

| line | core-h | pod-h (128 cores; memory allows ~30 workers at 9e4 lean, so ×4 wall) | status |
|---|---|---|---|
| E⁸ all columns | 9.3e5 | 7.3e3 (wall ≈ 3e4) | ✗ |
| E⁸, q ≤ 3 columns | 1.4e5 | 1.1e3 | needs the k-split tail bound |
| ‖R‖, ‖R²‖ all columns | 2.3e5 | 1.8e3 | ✗ budget |
| R², q ≤ 3 | 3.6e4 | **280** (wall ≈ 1.1e3) | needs a q > 3 bound that does not exist |
| + LSQ coarse correction (48 §2) | ÷(1.3–2) via smaller p | — | free; adopt |

- **D2 must stay on the low-k core at n_k ≲ 1e5.** At n_k = 1e6 every line is ×100 (n² columns × apply cost) and infeasible.
- The real orbit (r₁ ≈ 0.34) needs m > 128, which is worse.
- Doc 57 must deliver a certificate with ≤ ~1e5 core-h at the real m.

## 6. Totals

**(i) Current tools.**
- Newton 35–95, resolution 10–25, arb 15–40: about **60–160 pod-h**. Feasible.
- Certification:
  - in-core under 60 GB: **infeasible** for any block ≥ 1.5e5 (the x̄ floor 3.5e5 already fails);
  - out-of-core at the referee rate (150–190 h/harm): K_E = 98–190 gives **1.5e4–3.6e4**.
- D2: 280–7300.
- **Total ≈ 1.6e4–4.4e4 pod-h (2–5 pod-years), and in-core impossible.** The sup/GP tail (760 harmonics) gives ≈ 1.2e5–1.5e5.

**(ii) Structured certinv at the §3.3 target (3–5 h/harm at 1e6, ≤ 55 GB).**
- Certification: 98–190 harmonics × 3–5 h = **300–950 h**.
- D2, best line: 280 h (a structured apply may lower it). All-column line: 7.3e3 h.
- Newton, resolution and arb: 60–160 h.
- **Total ≈ 0.65e3–1.4e3 pod-h (4–8 weeks) with the best D2 line; ≈ 8e3 with the all-column D2.**
- With the sup/GP tail instead: 760 × 3–5 h ≈ 2.3e3–3.8e3 for certification alone.

**Single most important lever: sub-n² per-harmonic certification (the doc 56 target).**
- It removes a ×30–40 factor that multiplies 100–190 harmonics, the dominant ~90% of the budget.
- It also caps the per-column cost inside D2.
- Everything else is second order: K_E vs K_GP (×4–5), Fix(S) (×4), D2 route choice (×25, but on a smaller base).
- Second lever: a D2 certificate that avoids all-column E^p, i.e. the 280 vs 7300 h line.

## 7. Self-referee

- **R1. nnz scaling.** nnz ∝ n at fixed n_e = 6000 comes from 33(c). With 47's n_e = 2e4 everything in §3.2 grows ×3.3 (referee: 625 h/harm). This strengthens the verdict. ✓
- **R2. Worker-limited wall time.** New relative to 46 and the referee table, which divided by 128. At n = 1e5 this is the difference between 1.3 h and 11 h. The lean-storage variant (drop |L| and the transposes) is a small code change and recovers ×3. Flagged as a quick win, not assumed in (i).
- **R3. Target flops are a model, not a construction.** §3.3 assumes a composition bound (element inverses + certified Schur) whose tightness is unknown. If the Schur/Neumann composition loses more than ×2 in ‖L⁻¹‖_w, the Z-budget (43: ‖A‖ ~1.6e3) may force finer n. Doc 56 must show tightness on a real block. OPEN.
- **R4. Newton sizes.** ψ-elimination and Kc < K 'harm2' are not implemented or measured. The 51 GB N96 line has little headroom (the N72 run peaked at 66 + 14 GB). Prefer Kc = 4. INDICATIVE.
- **R5. D2 at the real orbit.** The 48 numbers use the synthetic m = 32 state. The rdeal orbit's r₁ is unmeasured, and D2 could exceed the 7.3e3 line. This is the largest unbounded item after certification.
- **R6. K_E.** Coupling terms and the b-row (47 C9) are open. c_E (O(5–30)) may raise Λ and hence n, and n enters as n² in (i) and ~n^(1–1.5) in (ii). A ×2 in n: ×4 in (i), ×2–3 in (ii).
- **R7. arb runs.** 50/51 are not written; the 15–40 h is an extrapolation from p29 (181 jobs, 4–5 h) and the P2–P6 timings. Negligible either way.
- **R8. Serial pod.** The totals are serial pod-hours on one machine. Wall-clock equals the total (no parallel pods assumed). ✓
- **R9.** Doc 57 may change §5 entirely. The target stated there (≤ 1e5 core-h at the real m) is the requirement, not an estimate.
