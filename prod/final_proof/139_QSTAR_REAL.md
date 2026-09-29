# 139 — q* on the real transport core (round v27, item 5)

2026-09-28. Inputs: ROUND_V27_CONTEXT, 118 (route B, q* definition), 109 §1.3–1.4, 97, `tsb_*.py`, REFEREE "118 — ACCEPT as REDUCED", the real orbit `/root/cyl/dnsval/pol_k16.npz` (16,10,48,16; Ω = 0.44144). **No other file edited** (02 and scripts/gal untouched).

## 0. Result

1. **q\* > 0.267 on the real mean flow at every sampled k, layout and resolution.** Route B of 118 FAILS.
2. **Route B has a second failure, independent of q\*.** On T\*, the tail block is not coercive: γ_tt/ν = −0.9 to −2.9 (T_B: +1.00). So 118's premise γ_T(T\*) ≥ γ_T(T_B) is false once transport acts.
3. **The lever is to change the tail and the bound, not to shrink q\*.** Use the *transport-adjoint* tail T\*_L, with the norm (not coercivity) bound. There L_tc = 0 identically, the Schur loss vanishes, and g_T(T\*_L) = 1.000/ν (k = 25) and 0.994/ν (k = 289). That equals T_B's own model value (ratio 1.00), so **ρ̂ = 0.860** (IND). The remaining input moves into certinv; see §3.

## 1. Model (`qsr_core.py`, validated in `qsr_check.log`)

**Operator.** L(k) = ikΩM + νA + B̄, per harmonic k. B̄ is the linearisation about the time mean c₀ + base of pol_k16, with all mean modes |d| ≤ 48. It couples every m in [−M_q, M_q].
- The pairing is gal_core's ⟨F, Ay⟩ (with pressure π).
- The formula is gal_jac.block's. It matches gal_jac to 3e-17 (transport) and 2e-16 (Stokes).

**Spaces.**
- Core J = the layout's own space.
- Tail T_B = the next Lt Jacobi bubbles per element.
- ψ(100) and ψ′(100) are removed (as in 118/sigct_proxy); there are no closure rows.

**The two tails.**
- T\* is 118's tail, built per m from the Stokes adjoint condition. The Stokes-cross residual is ≤ 6e-18.
- T\*_L is built from the full-L adjoint condition. It is m-coupled.

**Measured quantities.**
- P\* = B_tc L_cc⁻¹ L_ct.
- q\* = λ_max(herm P\*, Gt)·73.1, where Gt is the a-Gram of the tail.
- γ_tt = λ_min herm(L_tt).
- γ_S = λ_min herm Σ.
- g_T = ‖Σ⁻¹‖ in the a-norm.

All values are float and IND.

## 2. Numbers

`qsr_16,10_Lt6_M6.log`, `qsr_doc80_small_Lt4_M3.log`, `qsr_16,14_Lt4_M4.log`, `qsr_lever_*.log`:

| layout (Lt, M_q) | k | q\* (T\*) | q\* (T_B) | γ_tt/ν T\* / T_B | ν·g_T: T\* / T_B / **T\*_L** | sin²(J,T\*_L) |
|---|---|---|---|---|---|---|
| 16,10 (6, 6) | 25 | **0.897** | 24.6 | −2.89 / 1.00 | 1.212 / 1.002 / **1.000** | 0.247 |
| | 100 | 0.575 | 24.6 | −2.90 / 1.00 | 1.037 / 0.999 / — | — |
| | 200 | 0.425 | 24.6 | −2.90 / 1.00 | 0.999 / 0.993 / — | — |
| | 289 | 0.354 | 24.6 | −2.90 / 1.00 | 0.994 / 0.985 / **0.994** | 0.333 |
| doc80_small (4, 3) | 25 | 0.857 | 17.2 | −2.36 / 1.00 | 1.277 / 1.000 / **1.000** | 0.307 |
| | 289 | 0.324 | 17.1 | −2.36 / 1.00 | 0.993 / 0.985 / **0.993** | 0.408 |
| 16,14 (4, 4) | 25 | 0.928 | — | −0.94 / — | 1.096 / — / — | — |
| | 289 | 0.394 | — | −0.94 / — | 0.993 / — / — | — |

**Reading.**
- **q\* does not fall with resolution.** At k = 289 it is 0.35 → 0.32 → 0.39 across the three rows, and at k = 25 it is 0.90 → 0.86 → 0.93.
- **q\* grows slightly with M_q.** At k = 200 it is 0.38 at M_q = 2 and 0.42 at M_q = 6.
- **q\* falls with k.** It goes roughly as 0.9 → 0.35 over k = 25 → 289, so the worst case is at the bottom of the band.
- **T\* does do its job.** It cuts the transport Schur loss ×27–55 relative to T_B, whose q\* is 17–25.
- **The negative γ_tt on T\* does not depend on k** (the ikΩ term is skew). It comes from the J-component of T\* fields: sin² ≈ 0.25–0.4, so ‖AJc‖ ≈ 1.5‖At′‖. That J-component inherits the core's non-coercive Hermitian transport. T_B (pure bubbles) does not see it.
- **The norm stays well-behaved even so.** ‖Σ⁻¹‖ ≈ 1/ν for every tail: the transport is non-normal, not destabilising.

**ρ̂** (`qsr_rho.log`; 109 recursion, λ = 0.921, κ_c = 0.046, g_T = 86·ratio):

| route | ratio | ρ̂ |
|---|---|---|
| B, q\* = 0.354 (k = 289) | 1.31 | 1.127 |
| B, q\* = 0.897 (k = 25) | 8.2 | 7.01 |
| norm, T\*/T_B, k = 25 | 1.21 | 1.038 |
| norm, T\*/T_B, k = 100 | 1.04 | 0.892 |
| **norm, T\*_L/T_B, all k** | **1.00** | **0.860** |

## 3. The lever and the rigorous route

**Lemma 139-L [PROVED, algebra].** Let C := L_cc⁻ᴴL_tcᴴ and E = [−C; I], so that T\*_L = E·T_B. Then:
- E^H L[:, J] = 0, so L_tc = 0 on T\*_L.
- The T\*_L Schur complement **equals the matrix** S_B = L_tt − L_tc L_cc⁻¹ L_ct. That is T_B's Schur complement, i.e. the (t,t) block of L_V⁻¹. Only the norm changes: Gt = E^H G_a E replaces G_B.

*Proof.* E^H L E = L_tt − C^H L_ct − L_tc C + C^H L_cc C, and C^H L_cc C = L_tc C. ∎

So g_T(T\*_L) = ‖Gt^{1/2} S_B⁻¹ Gt^{1/2}‖. There is no q\*, no coercivity and no 1/sin in this quantity. The obliqueness stays where 109 §1.4 put it: in ‖C‖ (the Z₂ budget; ‖C‖ ≤ 1.66e4).

**Is q\* certifiable per (k, m)? No.** P\* and Σ are m-coupled by the mean flow (bandwidth = the mean modes, up to 48; the free stream alone gives m ± 1). Only the Stokes objects (E_m, Gt_m) are per (k, m). The certifiable unit is **per k, m-banded**:
- (C1) **certinv supplies**, per k in the band [k_lo, K_E):
  - an approximate inverse R_k of L_cc(k) with ‖I − R_k L_cc‖ ≤ δ_k in the a-norm, **and the adjoint solve**, for C = R_kᴴ L_tcᴴ (the same factor);
  - interval enclosures of L_tc, L_ct and L_tt on the Lt-tail. These are the same integrals as the core rows, extended to Lt more bubbles.
- (C2) **arb:**
  - S̃ = L_tt − L_tc R_k L_ct, with the error ≤ ‖L_tc‖‖L_ct‖δ_k/(1 − δ_k)‖R_k‖;
  - Gt by ball Cholesky;
  - certify g² Gt⁻¹-weighted: g²I − (Gt^{½}S̃⁻¹Gt^{½})^H(·) ≻ 0 by ball LDLᵀ of S̃^H Gt⁻¹ S̃ − g⁻² Gt.
  
  Size: (2M+1)·Lt·n_el per k.
- (C3) **Outer tail (OPEN, the minimal missing input).** The truncation beyond Lt bubbles and beyond M_q is not covered by (C1)–(C2). It needs a 71-T1 Level-2 coercivity bound on W = V^⊥ (pure high bubbles, where γ/ν ≈ 1 as T_B shows), plus a V–W transport-coupling bound ε_W. A two-level Schur then gives g_T ≤ g_V/(1 − g_V g_W ε_W²).
- (C4) **k-coverage.** Either every integer k in the band (~265 solves), or a Lipschitz-in-k bound: ∂_k L = iΩM, so ‖∂_k S_B⁻¹‖ ≤ g²Ω‖M‖.

## 4. Status

| item | status | evidence |
|---|---|---|
| q\* on real transport core | **CLOSED (negative, IND):** 0.32–0.39 at k = 289; 0.86–0.93 at k = 25; > 0.267 everywhere | §2, qsr_run logs |
| 118 route B | **CLOSED (negative):** fails on q\* AND on γ_tt(T\*) < 0 | §2 |
| Lever: T\*_L plus the norm bound | **REDUCED:** Lemma 139-L PROVED; g_T(T\*_L) = 1.00/ν = T_B's, ρ̂ = 0.860 (IND) | §3, qsr_lever logs |
| Rigorous route | REDUCED to (C1)–(C4). Per-(k,m) is impossible; per-k m-banded works. **Minimal missing input: (C3), the outer-tail Level-2 + ε_W** | §3 |

## 5. Self-referee
- **R1. The model is the time mean only.** The harmonic couplings of x̄ are dropped (the k = 1 fluctuation is ~70 % of the free stream, per the gal_pc note). The real C couples k as well. The T\*_L algebra holds verbatim with L the full k-coupled operator; the numbers do not.
- **R2. Truncations.**
  - M_q ≤ 6 of 48, and q\* rises mildly with M_q.
  - Lt ≤ 6. The Lt = 8 run hit the time limit.
  - There are no closure rows at r = 100.
  - The doc80_small Lt = 6, M_q = 4 run was OOM-killed.
  
  So the model g_T ≈ 1/ν says nothing about the continuous tail's 86. Only the in-model *ratios* T\*/T_B and T\*_L/T_B are meaningful.
- **R3. Scope of the negative q\* verdict.** It is robust across three layouts and all k. The γ_tt < 0 finding is exact algebra plus a float value and could vanish only if T\* were made nearly a-orthogonal (sin² → 1), which 109 showed costs the cross.
- **R4. The sign convention of P\*** is 118's: the loss enters as −P\*, and λ_max(herm P\*)₊ is the harmful part. λ_min(herm P\*) is also O(q\*) (see the logs), so no favourable sign exists either.
