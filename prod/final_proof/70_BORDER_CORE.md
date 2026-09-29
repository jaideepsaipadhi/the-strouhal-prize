# 70 — Blocker A5: the border inverse (A0) and the core blocks (A1)

2026-09-28. Responds to v16 BLOCKER 5 and to 63 §2 rows A0/A1 (and R8). **02_LEAF_LEDGER.md and /root/cyl/prod/* were not edited.**
Inputs: 02 (v14–v16, B3), 63, 36, 56, 57, PHASE_BORDER.md, B_REDUCTION.md, PHI_RESOLUTION.md, `scripts/lowk_lib.py`, `spec_core.resid` ('fixRe').
New files: `scripts/a5/` holds `a5_border.py`, `phi_study2.py`, `a1_study.py`, `k0_study.py`, `sD.py` and their logs.
- **Setup.** Put the scripts next to the w32/pod copies of `spec_core.py`, `spec_pc.py`, `spec_pc2.py`, `spec_newton.py` and `omann.py`, plus `lowk_lib.py`. Then run `python3 rdeal_patch.py spec_core.py`; the script asserts `RDEALIAS`.
- **Run.** `python3 a5_border.py N K r1`. Each run takes 1–10 min on 2 cores.

**Test states.** These are the 36 sandbox states: the old K2 orbit prolonged to N16–N26, K3. With r₁ = 0.044 the harmonic content is rescaled; with r₁ = 0 it is raw. They are **not zeros**: |F|∞ = 6e2 (N24) to 9e4.
- **"Orbit emulation."** Replace the core Jacobian A by A′ = A − (At)tᵀ/|t|², where t = ∂_τx̄ in the core layout. Then A′t = 0 exactly, which is what happens at a true orbit. The change is rank one, of relative size |At|/(|A||t|) ≈ 0.04.
- **Labels.** Every number below is float and INDICATIVE. Only the lemmas are PROVED.

## 0. Status table

| # | item | result | status |
|---|---|---|---|
| 1 | Origin of "σ_min 1.84e-7" | It is **not a border number**. PHASE_BORDER §4 (old FD orbit, raw variables, K = 3 ladder): the *unbordered* σ were 1.15e-9 (the time-translation mode) and **1.84e-7 (the next value)**. The bordered σ_min was 5.07e-8. Neither was rescaled. B3 quotes the second value of the unbordered operator | fact (from the sources) |
| 2 | Is it a scaling artifact of the border rows (phase normalisation, D/Ω/Re units)? | **No.** Changing the phase row from Im⟨w₁/\|w₁\|², w₁⟩ (cos(φ, t) = 0.18) to the Riesz dual t/\|t\|² (cos = 1) changes ‖J_b⁻¹‖ by ≤ 12% (§2.3). Two-sided equilibration changes σ_min by ≤ 1.6× while σ_max drops 1e4 → 8. The Re row is e_Re (trivial). The drag row has C-pivot 1 | INDICATIVE |
| 3 | Is it the phase row nearly parallel to a symmetry direction? | **No.** At the emulated orbit, A′ has the exact kernel t (σ = 1e-14; the right singular vector has cos = 1.000000 with t). Bordering lifts it completely, to σ_min(J_b′) = 8.8e-6 / 3.1e-6 (N16/N20). That equals the next field singular value (1.2e-5 / 9.5e-6). φ·t = 1 exactly, so the transversality is exact | INDICATIVE |
| 4 | **What the small singular values actually are** | (a) The **generic raw-ℓ² conditioning of the coupled field operator**. It scales like N^{-4.7} (8.8e-6 → 3.1e-6 from N16 to N20), which extrapolates to ~1e-7 at N ≈ 40 and ~7e-9 at N72. It is irrelevant in the weighted proof norm, where it becomes certinv's ‖L_k⁻¹‖_w. (b) **A genuine, resolution-erratic near-degeneracy of the k = 0 block closed by the D column and drag row, found here** (§3). L₀ has an isolated singular value 8e-7…6e-5, and the drag-loop gain V_D L₀⁻¹U_D takes the values −0.15, 0.48, **1.02**, −28.8, −13.0, −0.63 at N = 16…26. At N20 the loop gain ≈ 1 gives s_D = −0.020 and a bordered σ_min of **3.2e-7**, which is the B3 magnitude | (a) INDICATIVE; (b) INDICATIVE, **new risk** |
| 5 | 63's A0 formula S_b = C − V A_c⁻¹U with A_c = the exact (coupled) core inverse | **Ill-posed at an orbit.** A_c is singular on t. At the emulated orbit: ‖A′⁻¹U‖ = 4e13–3e14 and σ_max(S_b) = 7e11–2e12, while ‖M⁻¹‖ = 1e5–3e5. Any blockwise bound through ‖A_c⁻¹‖·‖S_b⁻¹‖ is meaningless | PROVED (kernel) + INDICATIVE (numbers) |
| 6 | **Fix: Lemma B (kernel-filling bordering)** | Replace A by Â = A + uφᵀ, where u = the Ω column and φ = the phase row. The 3×3 Schur complement Ŝ = C − V Â⁻¹U is then regular, with svals 0.64–5.6 in all tests; at an exact orbit, the (Ω, phase) entry is exactly 1. The resulting closed form **𝒜 = [[P + WŜ⁻¹VP, −WŜ⁻¹], [−Ŝ⁻¹VP, Ŝ⁻¹ + e_Ωe_φᵀ]]**, with P ≈ Â⁻¹ and W = PU, is exactly M⁻¹ when P = Â⁻¹ (§2) | **PROVED** |
| 7 | The Lemma B bound vs the true ‖M⁻¹‖₂ (sandbox) | ×1.56 (N16), ×2.7 (N16 r₀), ×11.9 (N20). The ×11.9 comes from the rank-3 correction when the drag loop is near-singular (item 4b) | INDICATIVE |
| 8 | A0 conditioning, after the fix | The border adds **no** new small singular value except through the drag loop. ‖Ŝ⁻¹‖ ≤ 1.6 (N16) and 5.6/0.64-type values (N20). ‖M⁻¹‖ = ‖P‖·(1 + O(1)) whenever s_D is away from 0 | INDICATIVE |
| 9 | A1 specification (§4) | An exact block list, the certinv2 outputs per harmonic (componentwise T-vectors, not scalars), the slot maps Φ, the ℓ²_k → ℓ¹_w composition (sharper than 63's √(2K_c − 1)·sup) and the border-column images. Defined for the pod | definitions PROVED; values OPEN |
| 10 | A1 sandbox values (float, per-harmonic, N16–N24) | ‖L_k⁻¹‖_{∞,w=1} = 1.6e4–1.0e5 for k = 1..3; **k = 0: 1.8e4 (N16), 3.6e4 (N20), 3.9e6 (N24)**. The N24 jump is the k = 0 isolated mode of item 4b, and it is the same phenomenon as 56's "k = 0 ill-conditioned, ×1.53" | INDICATIVE |
| 11 | The certified ‖A‖ | still not available; it needs the rdeal orbit and certinv2 at pod scale | **OPEN** |

**Bottom line.** B3's 1.84e-7 is **not** a border pathology. The phase border removes the translation kernel exactly, and rescaling the border rows gains ≤ 12%. What remains is (a) raw-variable field conditioning, which the weighted norms absorb, and (b) a **real near-degeneracy in the k = 0 drag/far-field closure**, which moves erratically with N. 63's A0 formula must be replaced by Lemma B, since the exact-core Schur complement does not exist at an orbit. The drag closure must be certified **inside** a bordered k = 0 block, with its loop gain s_D reported. The top A0 risk is now item 4b, not the phase.

---

## 1. Structure of the border in `spec_core.resid('fixRe')` [read from the code; PROVED by inspection]
The unknowns are (D, Ω, Re) and the rows are (drag rd, Re − Re*, Im⟨φ_ref, ŵ₁⟩). In the core layout:
- **V (rows).** The drag row lives on **k = 0** only (a time-mean wall functional). The Re row is identically 0 on the fields. The phase row lives on **k = 1** only. Sandbox check: the off-support entries are ≤ 1e-16.
- **U (columns).** The D column enters **k = 0 ring rows only** (fs ∝ ss·D). The Ω column is u = −∂_τω̄ on the F rows; it is zero at k = 0 (7e-7 is rounding). The Re column is dense, since ν enters every row.
- **C** = [[1, 0, −∂rd/∂Re], [0, 0, 1], [0, 0, 0]].

Consequences:
- **Re decouples trivially.** Its row is e_Re, so δRe equals the Re datum.
- **D is a k = 0 rank-one bordering.** The pair (L₀, U_D, V_D, 1) is one bordered k = 0 block.
- **The only genuinely coupled border is (Ω, phase).** The Ω column is dense in k, and the phase row sits on k = 1.
- **At an exact orbit, A t = 0 with t = ∂_τx̄.** F is autonomous in τ at fixed (D, Ω, Re). So the coupled field Jacobian is singular. Its left null vector ℓ satisfies ℓ·u ≠ 0 iff the Floquet multiplier 1 is algebraically simple. Sandbox: |ℓ·u|/|u| = 1.3e-4 to 4.0e-4. That gives the raw Ω ← field block ‖e_Ωᵀ M⁻¹‖ = 8–20, which is modest.

## 2. Lemma B: the bordered inverse without inverting the singular core [PROVED]

**Setting.** X = X_f × ℝ³ and Y = Y_f × ℝ³, with the 63 norms (border weight 1). Let M = [[A, U], [V, C]] with U = [u_D, u, u_Re] and V = [v_D; v_Re; φ]ᵀ. Assume the structure of §1: **C e_Ω = 0** and **e_φᵀC = 0**. Put Â := A + uφᵀ and E := [[I, u e_φᵀ], [0, I]].

**Lemma B.**
1. **Row operation.** E·M = M̂ := [[Â, U], [V, C]] exactly. Indeed E adds u·(phase row) to the field rows, which gives A + uφᵀ in the field block and U + u·(e_φᵀC) = U in the border block.
2. **Invertibility.** Let P be any bounded operator with P = Â⁻¹, and put W := PU and Ŝ := C − VW (3×3). If Ŝ is invertible, then M is invertible and M⁻¹ = M̂⁻¹E equals

   **𝒜(P) := [[P + WŜ⁻¹VP, −WŜ⁻¹], [−Ŝ⁻¹VP, Ŝ⁻¹ + e_Ωe_φᵀ]].**
3. **Approximate P.** For any P (an approximate inverse), 𝒜(P) is a well-defined approximate inverse of M. Its A-blocks are exactly the entries above. Z₀ = ‖I − 𝒜(P)M‖ is then governed by ‖I − PÂ‖ together with the border terms, as in 57.
4. **Exact orbit.** If At = 0 and φ·t = 1, then Â t = u, so Â⁻¹u = t. The (φ, Ω) entry of Ŝ is then −φ·Â⁻¹u = −1, with no division by a small number.
5. **Nondegeneracy.** Â is invertible iff M is invertible and Ŝ is. With ker A = span t, φ·t ≠ 0 and ℓ·u ≠ 0, Â is invertible (standard ABCD-lemma argument).

*Proof.*
1. Item 1 is a direct multiplication.
2. For item 2, block-eliminate M̂ with the regular pivot Â. This gives M̂⁻¹ = [[P + WŜ⁻¹VP, −WŜ⁻¹], [−Ŝ⁻¹VP, Ŝ⁻¹]]. Then M⁻¹ = M̂⁻¹E. The field ← border block is (P + WŜ⁻¹VP)ue_φᵀ − WŜ⁻¹.
   - Pu = We_Ω, because Ue_Ω = u.
   - VWe_Ω = Ce_Ω − Ŝe_Ω = −Ŝe_Ω, because Ce_Ω = 0.
   - Hence (P + WŜ⁻¹VP)u = We_Ω − WŜ⁻¹Ŝe_Ω = 0.
   So the field ← border block is −WŜ⁻¹. Likewise, the border ← border block is Ŝ⁻¹ − Ŝ⁻¹VPue_φᵀ = Ŝ⁻¹ + e_Ωe_φᵀ.
3. Item 4: Ât = At + u(φ·t) = u.
4. Item 5: if Âx = 0, then Ax = −u(φ·x). Pairing with ℓ gives φ·x = 0, so Ax = 0. Then x ∈ span t, and φ·x = 0 forces x = 0. The Fredholm index is 0. ∎

**Blockwise bounds (Lemma M of 63).** Let a_{ij} := ‖P_{ij}‖, w_{c,i} := ‖W_c‖_{X_i}, λ_{c,j} := ‖V_cP‖_{Y_j→ℝ} and σ := |Ŝ⁻¹| (3×3, from an interval inverse). Then:
- ‖𝒜_ff‖_{j→i} ≤ a_{ij} + Σ_{c,c′} w_{c,i}σ_{cc′}λ_{c′,j};
- ‖𝒜_fb‖_{→i} ≤ max_{c′} Σ_c w_{c,i}σ_{cc′};
- ‖𝒜_bf‖_{j→} ≤ max_c Σ_{c′} σ_{cc′}λ_{c′,j};
- ‖𝒜_bb‖ ≤ max_c Σ_{c′} |Ŝ⁻¹ + e_Ωe_φᵀ|_{cc′}.

**Certification inputs.** Everything reduces to certinv2 outputs:
- P: the per-harmonic blocks and the coupled low core, §4.
- W: 3 extra certified columns. The third bullet of Lemma R in 56 encloses |W − W̃|.
- λ: V is supported on k ∈ {0, 1}, so λ needs **two** transposed solves (L̂₀ᵀ and L̂₁ᵀ), or the cruder bound λ_c ≤ ‖V_c‖·a.
- Ŝ: the 3×3 enclosure C − VW̃ ± |V|ΔW, inverted in Arb.

This replaces 63 A0's "S_b⁻¹, A_cUS_b⁻¹, S_b⁻¹VA_c".

**Where the fill lives.** φ is supported on k = 1, while u is dense in k.
- With the 57/A2 architecture (P = the coupled low core ⊕ per-harmonic L_k⁻¹ above), put **u_low φᵀ into the coupled low core**: Â_low = A_low + u_lowφᵀ. The rank-one remainder u_hiφᵀ (k ≥ k_c rows ← k = 1 columns) goes to Z₀, where it costs ‖P_hi u_hi‖·‖φ‖. That is small, since |u_k| ~ k|ω̂_k| decays like 0.45^k.
- For a purely block-diagonal P (block Jacobi), no fill is needed, because each L_k is regular. S_BJ has svals 0.88–29.5 (N16) but **8.9e-3** (N20): the drag loop again, §3.

### 2.3 Sandbox check of Lemma B (emulated orbit, ℓ², raw; `phi_study2.py`, `sharp.log`)

| state | phase row | cos(φ, t) | ‖M⁻¹‖ true | svals Ŝ | a = ‖Â⁻¹‖ | Lemma B bound | ratio | exact blocks ff / fb / bf / bb |
|---|---|---|---|---|---|---|---|---|
| N16 r₁ .044 | current | 0.18 | 1.14e5 | 1.32 / 1.00 / 0.88 | 1.14e5 | 1.77e5 | 1.56 | 1.1e5 / 97 / 98 / 1.14 |
| N16 r₁ .044 | t/\|t\|² | 1.00 | 9.96e4 | same | 9.97e4 | 1.58e5 | 1.58 | 1.0e5 / 97 / 98 / 1.14 |
| N20 r₁ .044 | current | 0.18 | 3.26e5 | 5.65 / 1.00 / 0.64 | 2.74e5 | 3.86e6 | 11.9 | 3.3e5 / 232 / 1.2e3 / 1.57 |
| N20 r₁ .044 | t/\|t\|² | 1.00 | 3.11e5 | same | 2.53e5 | 3.30e6 | 10.6 | 3.1e5 / 202 / 1.2e3 / 1.57 |
| N16 r₀ (old content) | current | 0.31 | 1.25e5 | 1.01 / 1.00 / 0.99 | 1.13e5 | 3.42e5 | 2.73 | 1.2e5 / 228 / 559 / 1.01 |

- **Check of item 4.** φᵀÂ⁻¹u = 1.000000000000 (N16), and Â⁻¹u = t/(φ·t) to 2e-10.
- **Without the fill.** The exact-core Schur has σ_max 2e12 (N16) and 6.7e11 (N20); ‖A′⁻¹U‖ = 8e13 to 3e14.
- **Recommendation on the phase row.** Adopt φ := the Riesz dual of t in X (cos = 1). It gains 10–12%, and in the certified norms it makes ‖φ‖_{X*}‖t‖_X = 1. That is the only border rescaling that matters.

## 3. The genuine near-degeneracy: the k = 0 drag/far-field loop [INDICATIVE; `sD.py`, `k0_study.py`]

The scalar Schur of the D bordering is s_D := 1 − V_D L₀⁻¹U_D, where L₀ is the steady k = 0 block and U_D = ∂(ring rows)/∂D.

| N | σ_min(L₀) (next) | V_D L₀⁻¹U_D | s_D | σ_min(L₀ bordered by D) | \|L₀⁻¹U_D\|∞ |
|---|---|---|---|---|---|
| 16 | 6.2e-5 (2.9e-4) | −0.149 | 1.149 | 6.0e-5 | 8.9 |
| 18 | 8.5e-5 (1.7e-4) | 0.476 | 0.524 | 5.9e-5 | 7.0 |
| **20** | 5.6e-5 (9.4e-5) | **1.020** | **−0.020** | **3.2e-7** | 40 |
| 22 | **4.9e-6** (2.0e-4) | −28.8 | 29.8 | 8.7e-5 | 332 |
| 24 | **8.3e-7** (1.7e-4) | −13.0 | 14.0 | 1.2e-5 | 1.2e3 |
| 26 | 1.1e-5 (1.5e-4) | −0.63 | 1.63 | 1.7e-5 | 87 |

**Reading.**
1. **L₀ has one isolated small singular value**, separated from the next by 20–200×, and it wanders with N. Its right singular vector is 75% ψ, located at mid and outer radii (the ring side), and concentrated at φ ≈ π, the wake axis. Its ω part sits at the wall. Equilibration does not remove it (6.8e-7 equilibrated at N24).
2. **The D closure either cures it or creates it.** At N22/24 the isolated L₀ mode is lifted by the D bordering, because |s_D| is large. At N20 the loop gain is 1.02, and the bordered block gets σ_min 3.2e-7. That is the B3 magnitude, and the same mechanism as the old 1.84e-7 (FD orbit, raw variables) or 5.07e-8 (bordered) is plausible. It is not proved, since that orbit is gone.
3. **It is erratic in N and sits at the ring/far-field closure (fs ∝ ss·D, Λ-DtN).** So it is a **discretisation/closure near-degeneracy, not physics**. A physical degeneracy would converge in N. It is also the likely cause of 56's "k = 0: ‖B₀⁻¹‖ = 4.5e6, certinv2 ×1.53", and of 36's "L₀ isolated σ_min ≈ 7e-7 (odd-φ wall mode)".

**Consequences for A0.**
- Certify the k = 0 block **bordered by (U_D, V_D, 1)** as one certinv2 block. D and the drag row are k = 0-only, so the structure (S1)–(S3) is kept by treating the border as one more interface index.
- Report s_D in the certificate. The 3×3 Ŝ of Lemma B contains s_D, so ‖Ŝ⁻¹‖ exposes it automatically; nothing is hidden. On the production (rdeal, SE/energy) discretisation, the orbit is acceptable only if |s_D| ≳ 0.1 **and** the isolated σ_min(L₀^D) is not below the cluster.
- If the mode persists, the fix belongs to the k = 0 ring closure (07/12 exterior coupling), not to the border rows. Examples: replace the modelled fs(D) source by the exact Oseen far-field (A8/A9 class), or impose the D-closure through the exterior k = 0 block (07) instead of through ring rows.

## 4. A1: the core blocks as certinv2 outputs [definitions PROVED; values OPEN]

### 4.1 Blocks

| id | block | certinv2 run (56 §5.2 `cert`) | output used |
|---|---|---|---|
| A1.k, k_c ≤ \|k\| < K_c (one per \|k\|, by conjugation) | L_k⁻¹: Y_T,k → X_S,k, Fix(S), realified | `cert blk_k --w q^(k)`, where q^(k)_j := ‖test row j‖_{Y_T*}. For the energy Galerkin rows this is ‖−Δv_j‖_{L²(D)}; for collocation rows it is the row's data scale | the **componentwise vector T^(k) ≥ \|L_k⁻¹\|q^(k)** (Theorem 1). Then \|x_r\| ≤ T^(k)_r·‖f_k‖ for every f_k (since \|y_j\| ≤ q_j‖f‖) |
| A1.k.U | W_k = L_k⁻¹U_k, for c ∈ {Ω, Re} (and D at k = 0) | the same run with extra rhs columns U_k (the Lemma R third bullet; the `--rhs` option is NOT yet in certinv2.py and must be added) | enclosure \|W_k − W̃_k\| ≤ ΔW_k |
| A1.0^D | the k = 0 block bordered by (U_D, V_D, 1) | one run; the D index is an interface index | T^(0), and **s_D reported** |
| A1.1^φ | the transposed k = 1 solve for the phase row (λ_φ), and the k = 0 solve for the drag row (λ_D) | `cert` on L̂ᵀ with the unit rhs V_c | λ_c, or the fallback ‖V_c‖·a |
| A2 (\|k\| < k_c) | the coupled low core **with the fill**: Â_low = A_low + u_lowφᵀ (+ the D bordering at k = 0) | coupled certinv (D2/57 cost) | T^low, with weighted column sums (63 §1.3) |

### 4.2 From T to slot norms
For each output slot i ∈ {a₀, e₀, e, d½, b, n_v, p̂}, let Φ_i be the monotone slot majorant

  Φ_i(c) := Σ_r c_r·‖v_r‖_{X_i},

or a sharper Lebesgue-type evaluation for sup slots. It satisfies ‖Σ_r x_rv_r‖_{X_i} ≤ Φ_i(|x|). Define

  **κ^(i)_k := s_i·Φ_i(T^(k)|_{slot i}).**

This replaces 63's "Φ_k·α_k/(1 − δ_k)·Q_k". It is never looser, because Theorem 1 already carries δ, and the componentwise T keeps the slot structure instead of a max-norm.

### 4.3 Composition into ‖A‖ (Lemma M; P is block-diagonal, and all couplings are in Z₀)
- **A_{S_i ← Y_T}, ℓ¹_w slots** (a₀, e, b, …; k-weights ϖ_k):

  ‖·‖ ≤ θ_Y⁻¹·( κ_low,i² + Σ_{k_c≤|k|<K_c} ϖ_k²κ^(i)_k² )^{1/2}

  by Cauchy–Schwarz over the ℓ²_k data. This is ≤ 63's √(2K_c − 1)·sup_k κ, and strictly smaller when κ_k decays.
- **ℓ^∞ slots** (d½): θ_Y⁻¹·max(κ_low,i, sup_k κ^(i)_k).
- **Border pieces:** ‖𝒜_ff‖, ‖𝒜_fb‖, ‖𝒜_bf‖ and ‖𝒜_bb‖ from §2, with a_{ij} := the two bullets above, w_{c,i} := s_iΦ_i(|W̃_c| + ΔW_c), and λ_c as in §4.1.
- **‖A‖ = max over (i, j)** of these, together with the A3–A13 blocks of 63.

### 4.4 Sandbox A1 values (float ‖L_k⁻¹‖_∞, `a1_study.py`)

| N | k = 0 | k = 1 | k = 2 | k = 3 | \|L_k⁻¹U_Ω\|∞ (k = 1..3) |
|---|---|---|---|---|---|
| 16 | 1.81e4 | 5.32e4 | 2.90e4 | 1.59e4 | 369 / 130 / 183 |
| 20 | 3.64e4 | 6.48e4 | 3.25e4 | 3.12e4 | 277 / 288 / 206 |
| 24 | **3.93e6** | 1.03e5 | 1.95e4 | 8.15e4 | 287 / 279 / 663 |

With the w = row-scale proxy q, the values are ×2–3 larger (1.7e5 at k = 1). The k ≥ 1 blocks are stable in N within ×2–5. **k = 0 at N24 is the §3 mode.**

These are raw collocation-coefficient norms of the sandbox operator, **not** the X_S/Y_T slot norms: that needs the energy discretisation and Φ_i. They show that the per-harmonic A1 numbers are O(1e4–1e5) in raw units, with no k ≥ 1 pathology, and that k = 0 carries the risk.

## 5. Self-referee (adversarial)

- **R1. The test states are not orbits** (|F| = 6e2–9e4). The "orbit emulation" A′ is a rank-one surgery that makes t an exact kernel vector. It reproduces the *structure* (kernel, transversality) but not the true spectrum near x̄. The §3 table is on non-zero states, so the drag loop could behave differently on the rdeal orbit. **Must be re-run on the rdeal orbit** (w = 0.1, |R| 9.6e-9, v16 amendment) at pod resolution. The scripts take any (x, φ_ref).
- **R2. The norms are ℓ² and ℓ^∞ in raw coefficients**, not the weighted X_E/Y_E. Claim 2 ("not a scaling artifact") is therefore proved only for the diagonal scalings tried: equilibration and phase-row choice. A non-diagonal change of variables (e.g. ψ-rows measured in H⁻¹) could change the raw N^{-4.7} cluster. That cluster is exactly what certinv's weighted norm handles, so this does not affect the conclusion about the border.
- **R3. Lemma B assumes Ce_Ω = 0 and e_φᵀC = 0.** Both are verified on `resid('fixRe')` (the printed C). In mode 'eps' the phase/amplitude rows are two rows and Re is free. The same proof works with G = u e_φᵀ, provided e_φᵀC = 0 and Ce_Ω = 0 still hold, which is true there as well; it is not rechecked numerically.
- **R4. The bound ratio ×11.9 at N20** comes from the rank-3 term through the drag loop. Evaluating WŜ⁻¹VP as Σ_c‖W_c‖·‖(Ŝ⁻¹VP)_c‖ with the componentwise T would tighten it. Until then, the bordered-k = 0 block of §3 is the clean route.
- **R5. The attribution of 1.84e-7 to §3's mechanism is plausible, not proved.** The old FD orbit is not reproducible. What is proved from the source is that 1.84e-7 was an *unbordered* singular value, so it was never a measurement of A0.
- **R6. Fill remainder.** The u_hiφᵀ remainder in Z₀ was not measured here. Its size is ~‖P_hi u_hi‖·‖φ‖, and |u_k| decays like k|ω̂_k|. At K3 there is no "hi" part to test.
- **R7. Nothing here is certified.** Lemma B, the item-4 identity and the §4 definitions are PROVED. Every number is float and INDICATIVE.

## 6. Proposed ledger line (for 02; not applied)
> **A5 (70):** B3's 1.84e-7 was the second *unbordered* singular value (PHASE_BORDER §4), not the border. The phase border removes the translation kernel exactly, and row rescaling gains ≤ 12%. 63's A0 Schur via the exact core is ill-posed at an orbit and is replaced by **Lemma B** (kernel fill Â = A + uφᵀ; closed-form 𝒜, PROVED). **New risk:** an isolated k = 0 mode with an erratic drag-loop gain (s_D = −0.02 at N20, giving σ_min 3.2e-7). Certify k = 0 bordered by D, and report s_D on the rdeal orbit. A1 is specified as certinv2 T-vectors → Φ_i → the ℓ²_k Cauchy–Schwarz composition. Values OPEN.
