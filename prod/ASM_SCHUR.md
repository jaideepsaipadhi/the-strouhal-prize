# ASM_SCHUR: one bound on ‖DF(x̄)⁻¹‖ (assembly item asm-schur, prefix asm_schur_)

Pure mathematics. The only thing run was a few-second evaluation of the closed-form formulas in §6 with the indicative numbers. No MORNING_RUNS entry is proposed, because no small computation is certain to close any gap below.
Builds on ASM_THEOREM §8–9 (X = graph norm; Lip(DF) ≤ 1 in the §9.1 sum norm; k = 0 data in div form) and NK_ASSEMBLY §2 (the forward team's Schur split). This file does not redo either. It **corrects** NK_ASSEMBLY §2 (see §2) and adds the pieces that document leaves out: the exterior block, the bordering, the graph-norm lift, and a closure formula in named inputs.
NIGHT_LOG.md does not exist, so no forward result is marked accepted. Tags used: PROVED / GIVEN(inputs) / INDICATIVE / MISSING.

---

## 0. Operator and splitting

DF(x̄) acts on x = (ω_k, ψ_k)_k ⊕ (Ω, D) in Fix(S). It has:
- the phase row, paired with the Ω column;
- the D row, paired with the D column (the k = 0 mass direction, ASM §9.2);
- the no-slip rows;
- the exterior closure at r = R.

The space splits into three pieces:
1. **P (finite):** harmonics |k| < k₀, radial/angular modes ≤ (N_r, M), plus the two border scalars Ω and D. This is the coupled certificate domain, on 1 < r < R, with the exact DtN rows at r = R.
2. **Q (tail):** Q = Q_t ∪ Q_sp. Q_t is the harmonics |k| ≥ k₀. Q_sp is the spatial modes above (N_r, M) with |k| < k₀.
3. **E (exterior):** the part of the operator for r > R. It is removed by the DtN reformulation: L = T_R + Δ_R (D3_EXTERIOR).

Both border scalars go in P. The Ω column is ∂_s x̄ and the D column is the Oseenlet profile. Their Q-components are x̄-tail sized, and they enter ℬ and 𝒞 below as part of b and c (this settles NK_ASSEMBLY G5). [PROVED]

Block form: DF = [[𝒜, ℬ], [𝒞, 𝒟]], with 𝒜 = PDFP, ℬ = PDFQ, 𝒞 = QDFP, 𝒟 = QDFQ.

## 1. The exact block-inverse bound [PROVED, algebra]

Solve DF(p, q) = (f, g):
- q = 𝒟⁻¹(g − 𝒞p);
- (I − 𝒜⁻¹ℬ𝒟⁻¹𝒞) p = 𝒜⁻¹f − 𝒜⁻¹ℬ𝒟⁻¹g.

Named inputs:
- a := ‖𝒜⁻¹‖ (Y_P → X_P);
- G := ‖𝒜⁻¹ℬ‖ (X_Q → X_P);
- c := ‖𝒞‖ (X_P → Y_Q);
- d := ‖𝒟⁻¹‖ (Y_Q → X_Q).

Set **θ := G·d·c**. If θ < 1, then

  ‖p‖ ≤ (a‖f‖ + G d‖g‖)/(1 − θ),  ‖q‖ ≤ d‖g‖ + d c‖p‖.

So, in the max-norm on X₀ = X_P ⊕ X_Q:

  **B₀ := ‖DF⁻¹‖_{Y→X₀} ≤ max(B_P, B_Q)**, where B_P = (a + G d)/(1 − θ) and B_Q = d(1 + c·B_P).

The factor κ between the P and Q norms rescales G ↦ G/κ and c ↦ κc. It leaves θ unchanged and moves weight between B_P and B_Q, so it can be optimised afterwards.

The key point is that **G is used, not a·b.** ℬ has range only in the band P_b: the last K harmonics below k₀ and the last N_x̄ spatial modes below the cut. So G = ‖𝒜⁻¹P_b ℬ‖ ≤ g_B·b, where

  g_B := ‖𝒜⁻¹P_b‖,

the norm of the band columns of the finite inverse. g_B comes out of the same LU as a (O(|P_b|) extra solves). It is **not** bounded by the O(a) ≈ 75 that the near-critical k = 0 and k = 1 harmonics produce.

## 2. Correction to NK_ASSEMBLY §2 and ROUTE_B_RESIDUAL R7: c is NOT tail-small

NK_ASSEMBLY bounds c by "x̄ coefficients beyond M − N_x̄ and k₀ − K", which is super-geometrically small. **That is false.** Counterexample: take p the pure harmonic k₀ − 1 = 35 in P. Then DF p contains J(ψ̄₁, ω_p) + J(ψ_p, ω̄₁) at harmonic 36 ∈ Q, with coefficient v̄₁ = O(1) (|ω̄₁| ≈ 1.25). The spatial cut behaves the same way: mode M times x̄'s mode 1 lands at M + 1.

The couplings across the cut are carried by the **large, low** coefficients of x̄, not by its tail. So

  c ≈ b ≈ Y_x := (the cross-cut part of the Lemma-1 coupling) = O(‖v̄_{j≥1}‖·‖∇·‖ + ‖∇ω̄_j‖·BS).

Indicatively, the oscillating velocity is |w| ≲ 0.3 of ‖U‖ = 1.18, and the Lemma-1 energy factor is √(G_s/ν) ≈ 8.1. That gives **c ≈ b ≈ 0.3·8.1 ≈ 2.4 in the time cut**. [INDICATIVE]

Consequence: NK_ASSEMBLY's "θ = abcd, needs b·c < 0.013, holds comfortably" does not hold. With a = 75, the product form gives θ ≈ 75·2.4·1.03·2.4 ≈ 445. **The closure is decided by g_B and by k₀, not by the x̄ tail.** This must reach nk_ and ccert_: ccert_ has to output g_B as well as a.

## 3. The tail inverse d (time-harmonic tail + spatial high modes)

- **Time tail Q_t [PROVED as math; constants INDICATIVE].** Pair with ∂_s q. Since ∂_s maps Q_t onto Q_t, only Q(DF q) enters, and Lemma 1 applies unchanged to 𝒟 restricted to Q_t, including the tail-internal coupling:

  d_t ≤ 1/μ_t,  μ_t = k₀Ω − Y₀^{L1},  Y₀^{L1} = sup_t‖U(t)‖_∞·√(G_s/ν) + …

- **Spatial tail Q_sp [INDICATIVE].** Round-6 coercivity gives

  μ_sp = min over the cut of [ν(m/rΘ_φ)² − |∇Ω̄|/(m/rΘ_φ)].

  At M = 30, Θ_φ ≤ 2 and |∇Ω̄| ≈ 45, this is ≈ 9 − 3 = 6, so d_sp ≈ 0.17.
- **Combined:** d ≤ 1/min(μ_t, μ_sp). The time cut is binding: μ_t = 0.97 at k₀ = 36 (Ω = 0.38249, Y₀ = 12.8), so d ≈ 1.03.
- **Norm types [MISSING, NK_ASSEMBLY G1/G2].** d is an H¹/L²-type bound, while a and g_B are sup-W³/Wiener. The formulas hold as written only if Q carries the weighted-H¹ norm with weight W³, with Lemma 1 re-proved under that weight (commutator ≲ 3ν|∇W/W|‖∇q‖ with |∇W/W| ≲ 1/(1+r)). Otherwise, embedding constants E_ts and E_st multiply G and c. These are named inputs:

  θ = (E_ts g_B b)·d·(E_st c).

## 4. The exterior block E, including the k = 0 block (Lemma A/C, Prop. D)

The certified 𝒜 is the operator T_R on 1 < r < R with DtN. The true P-operator is 𝒜 = 𝒜_R + Δ_R, where Δ_R is the x̄-perturbation for r > R that the DtN (which is built on the Oseen operator about e₁) omits. By Neumann,

  **a ≤ a_R / (1 − a_R η_ext)**, and likewise **g_B ≤ g_{B,R} / (1 − a_R η_ext)**,

provided a_R η_ext < 1. The pieces of η_ext:
- **k ≥ 1 diagonal:** η₁(R) comes from Lemma 2 (exponential kernel off the wake). [PROVED qualitatively; constant INDICATIVE, small]
- **k = 0 diagonal:** the plain Neumann step FAILS here (D3-q). It is replaced by Prop. D, which is inserted as the k = 0 diagonal block inverse rather than as a perturbation:

  a₀ ≤ b_in/(1 − η_in) + K_ext·A₁²·b_in ≈ 52 + 70A₁² = 54 (A₁ = 0.185) or 62 (A₁ = 0.37). [INDICATIVE; R2 geometry doubt on Lemma A still open]

  To use it, order P as (k = 0 | k ≠ 0 | Ω, D). Apply the same §1 algebra one level down, with 𝒜_{00}⁻¹ bounded by a₀ and the (k ≠ 0)-block by the certificate. The k = 0 ↔ k ≠ 0 coupling inside r < R is **inside the certificate**, so it is computed, not estimated. Only the r > R part is estimated.
- **Coupled exterior entries [MISSING].**
  - k = 0 ← ±1 (Reynolds stress) is the K_ext·A₁² term already.
  - k ≥ 1 ← k = 0 (mean-flow defect w̄₀ ~ r^{−1/2} in the wake) and k ← k ± 2 are not written anywhere. Named input η_coup ≤ C·(A₀(R) + A₂(R)), where A_j(R) = sup_{r ≥ R}|v̄_j|.
  - A₂(R) is exponentially small along the wake (ASM §8.4). The A₀ term is the Oseen-wake defect and is O(R^{−1/2}). It is the same pre-asymptotic danger as D3-q, but it acts on the k ≥ 1 rows, which have the exponential kernel. **Plausible, not proved.**

  η_ext = η₁(R) + η_coup.

## 5. From X₀ to the graph norm X, and the NK closure

X = X₀ + ‖𝓛₀ω‖_Y (ASM §8.2), and DF(x̄) = 𝓛₀ + 𝓑(x̄), where 𝓑(x̄)h = B(x̄, h) + B(h, x̄).

By the §9.1 bilinear bound, ‖𝓑(x̄)‖_{X₀→Y} ≤ ‖x̄‖_{X₀} (no C_BS). [PROVED]

For v = DF⁻¹f we have 𝓛₀v = f − 𝓑(x̄)v. Hence

  **B := ‖DF(x̄)⁻¹‖_{Y→X} ≤ 1 + (1 + ‖x̄‖_{X₀})·B₀.** [PROVED given B₀]

With Lip(DF) ≤ 1 (ASM §9.1; F is quadratic, so this holds globally), classical Kantorovich gives existence and local uniqueness if

  **(CLOSE)  B²·‖F(x̄)‖_Y ≤ 1/2,  with r = (1 − √(1 − 2B²‖F‖))/B ≤ 2B‖F(x̄)‖_Y.**

Here ‖F(x̄)‖_Y is the continuum residual. At k = 0 it is in div(W⁻²) ⊕ ℝ form, and it includes the phase and D rows. This is equivalent to the (1 − Z₀)² form with B = ‖A‖/(1 − Z₀). **A block-diagonal A = diag(Ã, 𝒟⁻¹) cannot be used**: its Z₀ ≥ ‖𝒟⁻¹𝒞‖ = d·c ≈ 2.5 > 1 at k₀ = 36. Either take A as the full §1 block-triangular formula, or (simpler, as here) bound DF⁻¹ directly, with a ≤ ‖Ã‖/(1 − δ_fin) from the LU defect.

### 5.1 Norm consistency of Lip and CLOSE [PROVED, asm-schur-fix-table]

Let N(h) := a_h + b_h + c_h + d_h be the §9.1 sum of seminorms (ASM_THEOREM §9.1).

**Claim.** N(h) ≤ ‖h‖_{X₀} ≤ ‖h‖_X.

**Proof.** ‖·‖_X = ‖·‖_{X₀} + ‖𝓛₀ω‖_Y (§8.2) adds a nonnegative term. ‖·‖_{X₀} is defined (§9.1) as N plus nonnegative graph terms for the ψ-rows. ∎

**Consequences.**
- DF(x) − DF(y) = 𝓑(x − y), with 𝓑(h)k = B(h,k) + B(k,h), and ‖𝓑(h)k‖_Y ≤ N(h)N(k) ≤ ‖h‖_X‖k‖_X. So **Lip(DF) ≤ 1 in X → Y**, which is the norm that CLOSE uses.
- The same bound gives ‖𝓑(x̄)‖_{X₀→Y} ≤ ‖x̄‖_{X₀}, as used in the lift above.

**If an implementation uses a different X₀.** Suppose X₀ is not the §9.1 norm, for example a max-norm or a κ-rescaled P/Q split as in §1. Let κ_N be the constant with N ≤ κ_N‖·‖_X. Then:
- Lip ≤ κ_N²;
- the lift becomes B ≤ 1 + (1 + κ_N²‖x̄‖_{X₀})B₀;
- **CLOSE becomes κ_N² B² ‖F(x̄)‖_Y ≤ 1/2**, with r ≤ 2B‖F‖.

The §1 max-norm over P ⊕ Q satisfies N ≤ ‖p‖ + ‖q‖ ≤ 2 max, so κ_N ≤ 2 if B₀ is taken in the max-norm. That costs a factor 4 in CLOSE and 2 in the lift. To avoid it, take the X₀ in §1 to be the sum norm ‖p‖ + ‖q‖, for which the same algebra gives B₀ ≤ B_P + B_Q.

> **[asm-schur-e-norm] SUPERSEDED:** §5.1 must use N_e = a+b+c+d+e (ASM_THEOREM §10.3), and the master formula and §6 are replaced by ASM_SCHURE.md §2–§5 (additive e-bound B₀ᵉ = B_P + B_Q + C_ω β₀; θ, g_B unchanged).

### Master formula (all inputs named)

- a = [‖Ã_R‖/(1 − δ_fin)] / (1 − a_R η_ext)   (k = 0 block via Prop. D, §4)
- g_B = [‖Ã_R P_b‖/(1 − δ_fin)] / (1 − a_R η_ext)
- d = 1 / min(k₀Ω − Y₀^{L1}, μ_sp)
- θ = E_ts E_st · g_B · b · c · d < 1
- B₀ = max((a + E_ts g_B b d)/(1 − θ), d(1 + E_st c·(a + E_ts g_B b d)/(1 − θ)))
- B = 1 + (1 + ‖x̄‖_{X₀}) B₀
- **CLOSE: B²‖F(x̄)‖_Y ≤ 1/2**, then St ∈ (Ω̄ ± r)/π.

## 6. Evaluation with the indicative numbers (formula evaluation only, seconds) [CORRECTED by asm-schur-fix-table]

The first version of this table evaluated θ = g_B·c·d and dropped the factor b. The table below uses the master formula θ = g_B·b·c·d (E = 1). The referee's re-evaluation (ASSEMBLY_LOG, asm-schur ERRORS 1) is reproduced exactly.

Inputs (all INDICATIVE):
- a = 75 (from the FD range 54–100);
- b = c = 2.4;
- Ω = 0.38249;
- Y₀ = 12.8;
- E_ts = E_st = 1 (the optimistic case: weighted-H¹ tail);
- ‖x̄‖_{X₀} ≈ 6.35;
- g_B scanned, because it is unknown.

The threshold is g_B < g_B* := 1/(b·c·d) = 1/(5.76·d). The entries give θ, B and the largest allowed ‖F‖_Y = 1/(2B²).

| k₀ | d | g_B* | g_B = 0.1 | g_B = 1 | g_B = 2.5 | g_B = 10 |
|---|---|---|---|---|---|---|
| 36 | 1.03 | 0.169 | θ=0.59, B=3.4e3, ‖F‖≤4.4e-8 | θ=5.9 FAIL | FAIL | FAIL |
| 48 | 0.18 | 0.96 | θ=0.10, B=6.2e2, ‖F‖≤1.3e-6 | θ=1.04 FAIL | FAIL | FAIL |
| 72 | 0.068 | 2.55 | θ=0.04, B=5.8e2, ‖F‖≤1.5e-6 | θ=0.39, B=9.1e2, ‖F‖≤6.0e-7 | θ=0.98, B=2.7e4, ‖F‖≤7e-10 | θ=3.9 FAIL |
| 100 | 0.039 | 4.45 | θ=0.02, B=5.7e2, ‖F‖≤1.6e-6 | θ=0.23, B=7.1e2, ‖F‖≤9.8e-7 | θ=0.56, B=1.3e3, ‖F‖≤3.1e-7 | θ=2.2 FAIL |

At g_B = 75 (= a), every row fails: θ ranges from 17 to 445.

What the table says:
- **At k₀ = 36, the closure needs g_B ≲ 0.17** (strictly < 0.169). At g_B = 0.1 the tolerance is only ‖F‖_Y ≤ 4.4e-8.
  - Heuristically, the high-harmonic response is ≈ 1/(kΩ) ≈ 0.07, so g_B ~ 0.1 is plausible but leaves almost no margin.
  - The old FD per-k resolvents (18 → 100) would put g_B ≫ 1. **g_B is the single decisive unknown.**
- **k₀ = 48 fails at g_B = 1** (θ = 1.04). It needs g_B < 0.96.
- **k₀ = 72 tolerates g_B ≲ 2.5.** Its tolerance is ‖F‖_Y ≲ 6e-7 at g_B = 1, and it collapses to ~1e-9 as g_B → 2.55.
- k₀ = 100 tolerates g_B ≲ 4.4.
- So the robust regime is **k₀ ≳ 72**, paid for by a linear cost in the finite block. It is not k₀ ≈ 48.
- The graph-norm lift (1 + ‖x̄‖) ≈ 7.35 multiplies B. Where the closure holds with θ ≤ 0.4, the tolerance is ‖F‖_Y ≈ 6e-7 to 1.6e-6. That is still about 3.5–4 decades above the expected spectral residual (~1e-10, not measured).
- At k₀ = 36, B_Q = d(1 + c·B_P) dominates B_P. The time-tail margin μ_t = 0.97 is the weak joint in d and in θ. Choosing κ does not change θ.
- Caveat (referee ERROR 2, still open): d ≤ 1/min(μ_t, μ_sp) assumes that 𝒟 decouples Q_t from Q_sp. It does not. All d values above are therefore INDICATIVE lower-level inputs, not bounds.

## 7. Status

| piece | status |
|---|---|
| Block-inverse bound §1, G-form (band) closure θ = G d c | PROVED |
| Correction: c and b are O(v̄₁), not tail-small (§2) | PROVED (counterexample) |
| Block-diagonal A fails (Z₀ ≥ dc > 1 at k₀ = 36) | PROVED (indicative dc) |
| Graph-norm lift B = 1 + (1 + ‖x̄‖)B₀ | PROVED |
| CLOSE: B²‖F‖ ≤ 1/2 with Lip = 1 | PROVED (given ASM §9.1) |
| Q_t tail via Lemma 1 restricted to Q_t | PROVED as math; Y₀ at ν = 0.04 with time-dependent U: MISSING |
| μ_sp ≈ 6 | INDICATIVE |
| k = 0 exterior via Prop. D, nested Schur | PROVED form; b_in, η_in, K_ext INDICATIVE; R2 open |
| η_coup (k ≥ 1 ← k = 0, ±2 for r > R) | MISSING (plausible) |
| E_ts, E_st (weighted-H¹ Lemma 1) | MISSING (math) |
| a, g_B, δ_fin, ‖x̄‖_{X₀}, ‖F(x̄)‖_Y | MISSING (need the spectral orbit + LU) |

Requests to the forward team, made here and not duplicated as runs:
- ccert_: report g_B = ‖Ã P_b‖ (the band columns) together with ‖Ã‖.
- nk_: drop "c tail-small" and the block-diagonal A.
- tail_: Y₀^{L1} at ν = 0.04 decides whether k₀ = 36 even has μ_t > 0.
