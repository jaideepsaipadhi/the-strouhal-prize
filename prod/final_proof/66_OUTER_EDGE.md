# 66 — Outer edge r = 100: blocker A1 (N1 trace gap + 64 §2.4 tail-trace gap)

2026-09-28. Answers v16 BLOCKER 1 ("level-3 bridge / tail traces on [98, 100]", 64 §2.4, 54 N1) and REFEREE_LOG 2026-09-28 (referee of 55/60/63–65, item 64 C2; referee of 44/50/52/54/62, item 54 E3).

**02_LEAF_LEDGER.md was not edited, and neither was any other proof file.** 64's `z0z2_assemble.py` and `z0z2_inputs.json` are used unmodified: `a1_z0z2.py` imports the first and deep-copies the second.

Labels: PROVED, COMPUTED-RIGOROUS (C-R), INDICATIVE (IND), OPEN.

**Scripts** (all float; every run is under 10 min):

| script | log | content | time |
|---|---|---|---|
| `scripts/a1_weak.py` | `a1_weak.log` | Λ_R (Lemma 3′) and Λ_G, true k = 0 kernel. `full` mode also gives Λ_f, Λ_h, Λ_c, Λ_p (superseded route, in `a1_weak_full.log`) | 40–90 s (`full`: +10 min) |
| `scripts/a1_flat.py` | `a1_flat.log` | orbit high-m content at r = 100; the ψ″ Péclet test; flat per-mode inverse bounds (transparent vs Dirichlet lift) | ~2 min |
| `scripts/a1_z0z2.py` | `a1_z0z2.log` | C_TA and the Lip rows for each option; 64 assembler reruns; Perron-root Z₀; a θ_e-extended scan; sensitivity | ~4 min |

## 0. Verdict

**A1 is three separate items, and 64/54 conflated them:**
- **A1-N (54 N1).** Completeness. The |m| > M_far trace at r = 100 lies in neither the core nor the tail.
- **A1-P (64 §2.4).** The T-row and P-row read ω, ∇ω and P̃ of the tail pointwise on A = [98, 99]. Level 2 gives none of these.
- **A1-Z.** A cost, not a gap. The Agmon/κ_R² "bridge row" 2κ_R²·0.564c_E/(Λθ_T) is 64's binding Z₂ term.

| # | item | result | label |
|---|---|---|---|
| 1 | Option (c): keep [98, 100] tail-free | **Not an option.** X then does not contain the orbit, so F has no zero in X. The NK hypotheses together with an injective A would produce one, so they cannot all hold (Lemma 1). 64's "2.6e-14" and the referee's "7.5e-13" are targets for a truncated problem, and a PASS there would indicate a bookkeeping error. The referee's C2 point, that the angular tail still needs a bridge, is the special case M_e < ∞ | PROVED |
| 2 | Option (a): level-3 bridge | **Insufficient as stated.** Level 3 (ω ∈ H²) gives sup ω but not sup ∇ω, because H¹ ⊄ L^∞ in 2-D (Lemma 2). The P-row needs sup ∇ω, i.e. a *local level-4* tail. The X-norm of the tail must then carry it, since arbitrary directions h ∈ X do not satisfy the PDE. Bootstrap cost: C_TA^(a) ~ 4e4 (k = 0) to 1.5e5 (k = 100), giving ρ(Z₀) = 1.72. **FAIL.** It also leaves A1-N open | Lemma 2 PROVED; cost IND |
| 3 | **NEW Lemma 3′ (residual transmission identity)** | For every tail direction u_t (u_t = ∇u_t = 0 at r = 100) and every pressure extension p̃ with p̃(100) = 0, the T-row image is **T[u_t, p̃] = −𝔈_k ∗ (χR_t) on \|x\| ≥ 100**, where R_t is the tail's own linearised momentum residual. The T-row therefore needs only ‖R_t‖_{L²(98≤r≤100)} ≤ ‖L_k u_t‖, which is level 2. It needs no ω, ∇ω or P̃ pointwise, no Agmon step and no κ_R² | PROVED (k = 0 kernel; the k ≠ 0 proof is verbatim with 𝔈_k) |
| 4 | Weak P-slot | The tail enters the P-row only through an L²(A) slot. The A-block is a Dirichlet-at-r = 99 Helmholtz projection Q_D, with ‖Q_D‖ = 1 and Q_D(I − Q_D) = 0. n_v is redefined as a core-only slot | PROVED |
| 5 | Λ_R := sup_{\|x\|≥100} W(x)·‖𝔈(x−·)‖_{L²(98≤\|y\|≤100)} | **292.5**, attained at R = 100, θ = 1.41 (the ring's own wake grazes x, as for 08's Q_v). Stable to 0.1% under ×2.25 refinement. The far wake tends to ≤ 57 | float (k = 0); C-R path §3.4 |
| 6 | C_TA (64 entry e←t) under Lemma 3′ | C_TA^R = Λ_R(\|k\|Ω/Λ² + 1/Λ + ν + 2v̄/Λ + G_A/Λ²). This is **121 (k = 0) and 889 (k = 100)** at Λ_P = 4, and 83 / 421 at Λ_P = 6.03. The k = 100 value uses the k = 0 kernel and is an overestimate (§3.5). The superseded pressure-slot route gives 925 / 7225 | IND (plug-ins) |
| 7 | A1-Z: bridge row | Agmon row **1.72e5/θ_T → 70/θ_T** for (J, t). The residual identity adds a (c, t) Ω-class row 3.66e3/θ_T and a (t, t) row 484/θ_T² | IND |
| 8 | Option (b): lift for A1-N | Three DOF per (k, m), \|m\| > M_far: quintic-Hermite (ψ, ψ′, ψ″) profiles on [100 − δ, 100], with δ < 1 so they are disjoint from A. Equations: the velocity T-row (2) plus the PDE tested with −PΔℓ₂ (1). **Equivalence (Theorem 2) carries over** | PROVED |
| 9 | Lift inverse (flat per-mode model) | Transparent (exact) high-m sector: **‖∇ζ‖ ≤ ‖f‖/ν = 32.5**, uniformly in κ, U and k (vorticity energy identity, and the multiplier; the code reproduces it to 0.3%). A block-triangular Dirichlet lift costs **111.6** at κ = 6.03 with pure outflow (×3.4), 152 at κ = 4, ≤ 47 at k = 100 | model: PROVED; real geometry: IND (defect ≈ 0.06–0.1) |
| 10 | Physical size of the lifted content | e^{−m²/(2ar)} at r = 100: **7.8e-49 at m = 600**. Y₀ is unaffected. The lift is needed for completeness only | IND |
| 11 | Dropping ψ″ = 0 instead of lifting | Outflow/viscous ratio 1/(√2νκ) = 3.8 at m = 603. It is < 0.2 only for m ≥ 11500. **Rejected** | PROVED (trace bound) |
| 12 | Z₀ (Perron root of the 4×4 block matrix, plug-ins, E^p = 0) | 0.636 (C_TA = 0) → **0.708 (C_TA^R, k = 0)** / 0.870 (k = 100, overestimate) / 1.21 (pressure slot, k = 100) / **1.72 (option a)**. C_TA lies on a single cycle t→e→c→g→t, whose other three edges (z_ce, z_gc, c_tg) are **undriven placeholders** (64 R8) | IND |
| 13 | NK target (θ_e-extended scan, consistent GP-E baseline, plug-ins) | (b) + Lemma 3′: **2.5e-15**, or 2.0e-13 if the placeholder cycle is cut (C_TA → 0). 64 as-is with the gap ignored: 6.0e-15. Invalid (c): 7.5e-13 | IND |

**Recommendation: option (b), the high-m trace lift, with the T-row and P-row rewritten through Lemma 3′.** (b) is the only option that restores completeness (A1-N). Lemma 3′ closes A1-P at level 2, with no level-3 or level-4 tail. The same device removes 64's binding κ_R² bridge row by a factor of about 2.5e3. The price of the *valid* space against the invalid (c) is at most ×300 in the residual target. It enters only through C_TA on a placeholder cycle and the Ω-class row, so the next items are C_TA(k) with the true k-kernel, and the time-tail coupling entries (64 R8).

## 1. The three items, stated precisely

The transmission rows of design H (18 §2) are:

- T-row: v_int|_{r=100} − T[v_int, p_int, F]|_{r=100} = 0, with T = ∇𝔈∗G + 𝔈∗f + ∇N∗h and
  - G = χF − 2νv⊗∇χ on r ≥ 98,
  - f = v∂₁χ + νvΔχ + (pI − F)∇χ on A,
  - h = ∇χ·v on A.
- P-row on A: G_P = ∇P̃ + ikh_Ωv + ωe₂ + Σω_jv_l^⊥ − ν∇^⊥ω, in sup_A W|·|.
- n_v: sup_{98≤r≤100} W|v_int| as an X-slot.

After 54 C1(b), the tail T has ψ = ψ′ = ψ″ = 0 at r = 100.

- **A1-N.** For |m| > M_far the unknown's trace at r = 100 is identically 0. The orbit's is not (§4.1: tiny, but nonzero).
- **A1-P.** The tail enters G_P through ν∇^⊥ω_t, ω_t and the Lamb terms, pointwise. It enters n_v through sup|u_t|, which is 47's Agmon route with c_E.
- **A1-Z.** Every (J, t) quadratic term of the T-row goes through n_v and sup|u_t|: 2κ_R²·0.564c_E/(Λθ_T) = 1.72e5/θ_T at c_E = 30, Λ = 4.

## 2. Options (c) and (a)

### Lemma 1 (no tail-free element) [PROVED]
Let X_c be X with the last element [r_a, 100] ∋ A carrying only the core (|m| ≤ M_e, radial degree ≤ N_e) and no tail. Suppose the conditions Z₀ < 1 and 2Z₂Y₀ < (1 − Z₀)² hold for some A on X_c.

- Then NK gives x* ∈ X_c with A F(x*) = 0.
- If A is injective, F(x*) = 0. By 08 Theorem 2 (the equivalence uses only the PDE on D and the T-row), x* is a true time-periodic solution.
- On [r_a, 100], x* would then be a polynomial in r of degree ≤ N_e, with no |m| > M_e content.
- The orbit is real-analytic in D. A real-analytic ω that is polynomial in r on an interval is polynomial on all of (1, 100) (identity theorem, per angular mode). That is incompatible with the wall layer and with the decay into the far field. So F has no zero in X_c.
- Hence the NK hypotheses with an injective A cannot all hold for X_c, and a certified PASS on X_c would be a bookkeeping error.

The same argument with M_e < ∞ is the referee's C2 ("tail-free still needs the angular bridge"). **(c) is not a design choice.** Its cost cannot be "quantified", because the object it proves something about is a Galerkin truncation. The rows "last element tail-free" of 64 §4 (2.6e-14) and "bridge off" of the referee rerun (7.45e-13, reproduced by `a1_z0z2.py` as S1) should be read as *lower-cost references for an invalid space*.

### Lemma 2 (level 3 does not bound ∇ω) [PROVED]
Level 3 means u_t ∈ H³, i.e. ω_t ∈ H². In 2-D, H² ⊂ C^{0,α}, so sup ω_t is bounded. But ∇ω_t ∈ H¹ ⊄ L^∞. Counterexample: ω = η(x)·x₁·log log(e/|x|) with η a cutoff. It lies in H² near 0, yet ∂₁ω ~ log log(1/|x|) is unbounded.

So the G_P slot sup_A W|ν∇^⊥ω| is not controlled at level 3. Option (a) needs ω_t ∈ H^{2+ε} (velocity H^{3+ε}) locally on A, in practice a **local level-4 tail**.

Two costs follow:
- **(i) The X-norm must contain it.** DF must be bounded on arbitrary directions, and these do not satisfy the PDE, so local elliptic regularity cannot be invoked for them. The tail inverse must deliver it, via a bootstrap on the PG residual, which lies in the finite-dimensional core-test complement.
- **(ii) The constant.** Each derivative costs c_d = 2/δ + U_max/ν + √(|k|Ω/ν), which is 42.6 at k = 0 and 160 at k = 100. So sup|∇ω_t| ≲ 3c_d²‖Δu_t‖. Through ν, C_P = 132 and C_q = 19.5/√99, this gives **C_TA^(a) ≈ 4.3e4 (k = 0) to 1.5e5 (k = 100)** (`a1_z0z2.py`, IND, order of magnitude). That puts ρ(Z₀) at 1.72 even with the plug-ins, and the θ_e scan gives Z₀ = 4.3. **FAIL.**

(a) also leaves A1-N untouched and keeps the Agmon bridge row.

## 3. Lemma 3′ and the weak P-slot (closes A1-P and A1-Z)

### 3.1 Lemma 3′ (residual transmission identity) [PROVED]
Let u_t ∈ H²(D) be divergence-free with u_t = ∇u_t = 0 on r = 100. This holds for every tail direction by 54 C1(b). Let p̃ ∈ H¹(98 < r < 100) with p̃ = 0 on r = 100. Extend both by 0 for r > 100. At harmonic k, let F_t = −(v̄⊗u_t + u_t⊗v̄), with v̄ = Ū − e₁, and define

  R_t := (iΩk + ∂₁ − νΔ)u_t + ∇p̃ − ∇·F_t  on 98 < r < 100.

Build G, f, h from (u_t, p̃, F_t) exactly as in 08 Theorem 1. Then for |x| ≥ 100:

  **T[u_t, p̃, F_t](x) = −(𝔈_k ∗ χR_t)(x).**

*Proof.*
1. Step 1 of 08 Theorem 1 uses no PDE. For any (v, p), w := χv and π := χp satisfy, distributionally on ℝ²:
   (iΩk + ∂₁ − νΔ)w + ∇π = ∇·G + f + χR,  div w = h.
   No surface terms arise at r = 100, because v ∈ H² with v = ∇v = 0 there (no single or double layer from Δ) and p̃(100) = 0 (no layer from ∇π).
2. w has compact support and so decays. The whole-plane solution operator 𝔈_k∗(·) + ∇N∗(·) applied to the right-hand side is therefore w itself (Liouville, as in Theorem 1 step 3; for k ≠ 0 the symbol has no real zero at all).
3. Hence w = T + 𝔈_k∗(χR), and w = 0 on |x| ≥ 100. ∎

**Consequences:**
- Take p̃ := δP̃ on A, the A-block's pressure response, and p̃ := 0 on [99, 100]. This is continuous because the A-block uses Q_D with q(99) = 0 (§3.2).
- Then |T-row image of u_t|(x)·W(x) ≤ Λ_R·‖R_t‖_{L²(98,100)} with ‖R_t‖ ≤ ‖L_ku_t‖. Level 2 plus Poincaré (61 P4, global, PROVED) gives

  ‖L_ku_t‖ ≤ (|k|Ω/Λ² + 1/Λ + ν + 2v̄/Λ + G_A/Λ²)·‖Δu_t‖.

- Nothing pointwise is needed: the χ-derivatives, the circle measures of Δχ and the pressure are all absorbed into R_t.

### 3.2 The P-row and n_v
- Y_P becomes a representation norm: sup_A W|G^s| for the core, plus θ_P‖G^w‖_{L²(A)} for the tail.
- The tail's P-row image is the primitive momentum L_ku_t on A. The Bernoulli and Ω̄Φ parts of the reduced pressure are explicit linear functions of u_t, and A adds them back.
- A_{P,t} := −Q_D(L_ku_t) + [Ω̄Φ + u_{t,1} + v̄·u_t], where Q_D is the L²(A) projection onto {∇q : q ∈ H¹(A), q(99) = 0}.
  - ‖Q_D‖ = 1, since it is an orthogonal projection.
  - The P←t entry of I − A·DF is Q_D(I − Q_D)L_ku_t = 0.
  - The T-row sees R_t = (I − Q_D)L_ku_t on A and L_ku_t on [99, 100].
- **n_v := core-only.** The tail keeps its own norm, so no sup|u_t| is ever formed: no Agmon step, no c_E, no κ_R².

### 3.3 Why the obvious "weak slots" route is worse (kept for the record)
Putting the tail into separate weak L², L³ and Ḣ¹(A) slots for f, h, the circles, G and P̃ (`a1_weak.py full`, `a1_weak_full.log`) gives:

| constant | value |
|---|---|
| Λ_f | 165 |
| Λ_h | 33 |
| Λ_c | 189 |
| Λ_G (L^{3/2} of ∇𝔈, collar) | 1190 |
| **Λ_p** (Neumann duality for the Ḣ¹(A) pressure) | **693 on the ring, ≈ 2.4e3 far downstream** |

The pressure constant is the Oseenlet/drag functional q ↦ ∫_A q e_r. For mean-free q with ‖∇q‖_{L²(A)} = 1 it reaches π(99³ − 98³)/(3√619) ≈ 1.2e3: an m = 1 Poincaré loss of order r̄ = 98.5, which is structural. This gives C_TA^w = 925 / 7225. Lemma 3′ avoids the loss because it never separates p from the momentum it balances.

### 3.4 Constants and what arb needs

| constant | float | what a C-R value needs |
|---|---|---|
| Λ_R (k = 0) | 292.5 (R = 100, θ = 1.41). Ring 150–293, R = 110: 66, far wake → ≤ 57 | (i) A near-field majorant of \|𝔈\|_F for \|z\| < 1: log-type, from the DLMF 10.31 series for K₀ and K₁ with remainder. 08's Φ₀ is only for \|z\| ≥ 1. (ii) 08's branch and bound (`extbd_cert.py`) with Φ₀² integrated over collar cells (the same cell geometry, one more ring 99–100). (iii) The \|x\| ≥ 1e6 tail as in `extbd_tail.py`, with W\|𝔈\|√\|collar\| → √(a/2π)·√(π(100²−98²)) ≈ 57 |
| Λ_R(k), k ≠ 0 | not computed | 16 §4's k-uniform majorant M0 ≥ \|𝔈_λ\| (λ ∈ iℝ) gives a k-uniform Λ_R; or the true 𝔈_k (screening length √(ν/(\|k\|Ω)) = 0.027 at k = 100) |
| Ladyzhenskaya ‖f‖₄⁴ ≤ ½‖f‖²‖∇f‖²; ‖f‖₆ ≤ 0.75^{1/3}‖f‖^{1/3}‖∇f‖^{2/3}; ‖f‖₃ ≤ 2^{−1/6}‖f‖^{2/3}‖∇f‖^{1/3} (H¹₀, 2-D) | — | PROVED (Gagliardo 1-D argument, exact rationals). Used only in the (t, t) row and in §3.3 |
| U_max, v̄, G_A on 98 ≤ r ≤ 100 | plug-ins 1.25, 0.25, 0.15 | P10-2 measurement on x̄ (interval sup of Ū − e₁ and ∇Ū on the collar) |
| Λ_P | 61 P4 (global, PROVED); plug-in 4 or 6.03 | 61 / D1-b |

### 3.5 Resulting rows (IND; `a1_z0z2.log`)
**Entry C_TA (64 e←t)** = Λ_R(|k|Ω/Λ² + 1/Λ + ν + 2v̄/Λ + G_A/Λ²):

| Λ_P | k = 0 | k = 100 |
|---|---|---|
| 4 | 121 | 889 |
| 6.03 | 83 | 421 |

The k = 100 values multiply the k = 0 kernel by |k|Ω. With 𝔈_k, the far part of Λ_R(k) is screened on 0.027, and the near-diagonal L² mass scales like ρ_k·log(1/ρ_k). So the product is expected to be far smaller. The (1 + |k|) output weight of 12's v-slot must, however, be included when Λ_R(k) is computed. **OPEN**, and the largest single number in this doc.

**Lip rows into Y_S** (replacing 2κ_R²·0.564c_E/(Λθ_T) = 1.72e5/θ_T, the S "tail → interface sup" row):
- (J, t): 2Λ_R[(1/Λ + C_∇/Λ²) + (1/Λ + 1/Λ²)]/√99 = **70/θ_T** (Λ = 4, C_∇ = 10). This covers ∇·(u_t⊗v_J + v_J⊗u_t) in R_t and the Lamb terms of the weak P-row.
- (c, t) Ω-class: ik·h_Ω·u_t in R_t, 2Λ_R·K_T/Λ² = **3.66e3/θ_T**. It was hidden inside the gap before.
- (t, t): (u_t·∇)u_t in L⁴ × L⁴ with 59's ‖D²u‖ ≤ ‖Δu‖ + 2‖∇u‖, giving 2√(2K_T)Λ_R·2^{−½}Λ^{−2}(1 + 3/Λ)^{½} = **484/θ_T²**.
- **The 64 row "tail → T-row derivs (GAP)" is deleted:** its content is now in C_TA and these rows.

## 4. Option (b): the high-m trace lift (closes A1-N)

### 4.1 Size of what is lifted [IND]
The Oseen wake at r = 100 is Gaussian in angle, e^{−ar(1−cosθ)} with a = 1/(2ν) = 16.25. The vortex-street cores diffuse to the same width. So |ω_m| ≲ e^{−m²/(2ar)}:

| m | 200 | 300 | 400 | 600 | 800 |
|---|---|---|---|---|---|
| e^{−m²/(2ar)} | 4.5e-6 | 9.4e-13 | 4.2e-22 | 7.8e-49 | 3.0e-86 |

The potential-flow part is ~r^{−m}. **The lift carries no numerically relevant content.** It is needed because of Lemma 1's logic (completeness and injectivity), not because of Y₀.

### 4.2 Construction [PROVED]
- ℒ := ⊕_{k, |m|>M_far} span{ℓ₀, ℓ₁, ℓ₂}e^{imθ}.
- ℓ_j is the quintic-Hermite ψ-profile on [100 − δ, 100] with ℓ_j^{(i)}(100) = δ_ij (i, j ≤ 2). It vanishes to second order at 100 − δ, with **δ < 1 so that supp ℒ ∩ A = ∅**. The lift never enters f, h or the P-row. It enters only the trace, χF on [99, 100], and the tail rows.
- T̃ := T ⊕ ℒ is C² and H³, and carries the tail norm ‖Δ·‖.
- **Equations:**
  - the tail rows (test −PΔv, v ∈ T);
  - one **c-row** per (k, m): test −PΔℓ₂;
  - the velocity T-row for |m| > M_far (2 per mode), in a Y_T slot weighted ~κ^{3/2} (H^{3/2}-compatible). Sup alone cannot be lifted into H², but DF maps X into this slot: the T-image of level-2 data gains one derivative.
- **Equivalence.** The test set T ⊕ span(ℓ₂) contains every div-free C_c^∞(D) field of mode |m| > M_far: on the last element, T at those m is all of H³ with ψ = ψ′ = ψ″ = 0 at 100, and C_c^∞ has that. So the PDE holds in 𝒟′(D). 08 Theorem 2 then applies verbatim with the velocity T-row. ∎
- Why ψ″ must be lifted rather than freed: freeing it brings back −½∮U_n|∂_nu|². The 1-D trace bound gives the ratio 1/(√2νκ) to the viscous term, which is 3.8 at m = 603 and < 0.2 only for m ≥ 11 500 (`a1_flat.log` [2]).
- Why ℓ₂ is narrow: the c-row self-term has outflow/viscous ratio ≈ δ|U_n|/(2ν) = 16.25δ, so **δ ≤ 0.018** for 0.3 (the scale ν/U).

### 4.3 Inverse bound for the high-m sector
**Flat model** (`a1_flat.py`): y = 100 − r, constant U, mode κ = m/100, frequency kΩ. It gives C := sup‖∇ζ‖/‖g‖_{H^{−1}(ℝ)}, with g = curl f, so C ≥ ‖f‖ → ‖Δu‖.

- **Transparent (exact DtN at y = 0).** C = 1/ν = 32.5 for every κ, U and k. The proof is the vorticity energy identity: Re⟨(iω + U·∇ − νΔ)ζ, ζ⟩ = ν‖∇ζ‖², because U·∇ is skew for div-free U and there is no boundary. Equivalently, sup_ξ(ξ² + κ²)/|ν(ξ² + κ²) + i(·)| = 1/ν. The code reproduces it (32.1–32.6 across the table, and 32.10/32.48/32.55 at N = 70/110/150). This is below the tail's 1/(νκ_coer) = 69.8 (54).
- **Block-triangular Dirichlet lift** (A solves the tail with ψ = ψ′ = 0 given by the T-row trace):

| κ | U_n = 1 (outflow), k = 0 | U_n = 1, k = 100 | U_n ≤ 0 |
|---|---|---|---|
| 4 | 152 | 45 | 32.4–34.7 |
| 6.03 | **112** | 45 | 32.5–35.3 |
| 10 | 80 | 47 | 32.5–36.2 |
| 60 | 45 | 45 | 32.5–39.0 |

  This is the ν/U_n outflow layer.
- **Real geometry.** The frozen-coefficient defects relative to the model are:
  - curvature 1/(κr) ≤ 1.7e-3;
  - base-flow vorticity gradient |∇Ω̄|/(νκ²) ≈ 0.06 (wake at r = 100, IND);
  - the angular variation of Ū over the mode's wavelength, G_A/(νκ²) ≈ 0.13.

  The skew part |Ū − e₁|·∇ **does not enter** (the identity holds for any div-free Ū).

**Carried into the assembler:** A_TT's first term max(1/(ν(1−q₂)), C_hm) with C_hm = 111.6 (Dirichlet lift, worst case), plus a t←t lift-defect entry of 0.1. The transparent block (32.5, defect 0.06–0.13) is better, but its real-geometry proof is **OPEN**.

### 4.4 What (b) costs, and what arb needs
- **Per mode:** 3 unknowns and 3 rows. The rows are explicit and x̄-free up to U|_{r=100}. There are no new sup slots.
- **‖A‖:** A_TT goes 46.4 → 111.6 on the high-m sector (Dirichlet variant) or stays ≤ 46.4 (transparent variant).
- **Rigor needs:**
  - (i) the Dirichlet-lift inverse bound for the real annulus, as a 1-D-per-mode Lax–Milgram/inf-sup computation over |m| > M_far, with the U(θ) mode coupling bounded as in 54 §2 (a variant of `etail_gamma.py`);
  - (ii) the κ^{3/2}-weighted T-row slot constant: the trace of 𝔈∗(χR) in H^{3/2}(r = 100) per mode, which follows from Λ_R-type integrals of ∇²𝔈 at |x| = 100;
  - (iii) the lift-defect entry.

  All three are **OPEN** and x̄-free except U on the collar.

## 5. Status table

| item | statement | status |
|---|---|---|
| L1 | (c) invalid: no zero of F in a tail-free X; NK cannot legitimately pass | PROVED |
| L2 | level 3 ⊄ sup ∇ω; (a) needs a local level-4 tail in the X-norm | PROVED |
| L3′ | T-row image of a tail direction = −𝔈_k∗(χR_t), with R_t ∈ L²(98, 100) | PROVED |
| P-slot | Q_D block, ‖Q_D‖ = 1, P←t Z₀ entry = 0; n_v core-only | PROVED |
| Λ_R | 292.5 (k = 0) | float, 0.1% resolution; C-R path in §3.4 |
| Λ_R(k), k ≠ 0, and the (1 + \|k\|) weight | — | **OPEN** (largest open number) |
| C_TA^R | 121 / 889 (Λ = 4), 83 / 421 (Λ = 6.03) | IND |
| Lip rows | (J, t) 70/θ_T, (c, t) 3.66e3/θ_T, (t, t) 484/θ_T², replacing 1.72e5/θ_T | IND |
| lift construction + equivalence | §4.2 | PROVED |
| lift inverse | transparent 1/ν (flat model); Dirichlet 112 (κ = 6.03, outflow) | model PROVED / IND; real geometry OPEN |
| ψ″-freeing rejected | ratio 3.8 at m = 603 | PROVED |
| lifted content | ≤ 7.8e-49 at m = 600 | IND |
| (a) cost | C_TA^(a) ≈ 4e4–1.5e5, ρ(Z₀) = 1.72 | IND, FAIL |
| Z₀ | ρ 0.636 → 0.708 (k = 0) / 0.870 (k = 100, overestimate) | IND (placeholder cycle) |
| NK target | 2.5e-15 (b + L3′); 2.0e-13 with C_TA → 0; 64 as-is 6.0e-15; invalid (c) 7.5e-13 | IND |

## 6. Effect on Z₀ / Z₂ (`a1_z0z2.log`)

**Baseline.** The referee's "consistent GP-E" run is Ep = ε_round = 0, A_ext = 3880, and b_wall = W_blk = E_nw = 0. `a1_z0z2.py` reproduces its 7.45e-13 (bridge off) exactly.

**64's assembler has no weight θ_e on the exterior/interface block e**, so it forces θ_T ≥ C_TA through the e-row entry C_TA/θ_T. That is why S2 "FAILS" there (Z₀ = 2.1). Two corrected reads follow.

**(i) Perron root** of the 4×4 block-norm matrix (c, t, g, e), which is the infimum over diagonal scalings of the max row sum:

| case | ρ(Z₀) |
|---|---|
| C_TA = 0 | 0.636 |
| C_TA^R = 121 | **0.708** |
| C_TA^R = 889 | 0.870 |
| pressure-slot route, 7225 | 1.21 |
| option (a) | 1.72 |

The e←t edge lies on exactly one cycle, t→e→c→g→t, with weight C_TA·z_ce·z_gc·c_tg. All three of the other edges are 64 R8 placeholders (0.05, 0.1, 0.02). **Once the time-tail couplings are derived, this cost may disappear, or become the binding item.**

**(ii) θ_e-extended scan** (a1_z0z2.py §"theta_e"). The e-row gains ×θ_e, the e-column ÷θ_e, A_ext gains ×θ_e, and the exterior (v, v) and (c, v) monomials of L₀ are rescaled.

| scenario | θ_e*, θ_T* | Z₀ | Z₂ | target |
|---|---|---|---|---|
| S0 64 as-is, gap ignored (bridge on, C_TA = 0) | 1, 4.2 | 0.72 | 5.2e8 | 6.0e-15 |
| S1 (c) tail-free — **INVALID** | 1, 3.2 | 0.78 | 3.3e6 | 7.5e-13 |
| **S2 (b) + L3′, C_TA^R(k=0)** | 0.1, 13.3 | 0.92 | 3.3e7 | **2.5e-15** |
| S2, (c, t) Ω-row → 0 | 0.1, 13.3 | 0.92 | 2.2e7 | 3.7e-15 |
| S2, no lift penalty | 0.1, 17.8 | 0.86 | 4.0e7 | 4.9e-15 |
| S2, C_TA → 0 (cycle cut) | 1, 4.2 | 0.72 | 1.6e7 | **2.0e-13** |
| S2, C_TA^R(k=100) (k = 0 kernel) | 0.056, 42 | 1.44 | — | FAIL |
| S3 (a) level-4 | 0.018, 178 | 4.3 | 4.3e10 | FAIL |

**Reading:**
1. Against the valid-but-gapped S0, the recommended route is equal in target (2.5e-15 vs 6.0e-15) and closes the gap.
2. Against the invalid S1, the valid space costs ×300. Of that, ×80 is C_TA (θ_e → 0.1 inflates the exterior monomials and θ_T → 13 inflates A_TS) and ×3.7 is the (J, t) + (c, t) rows (S2 with C_TA → 0 gives 2.0e-13).
3. **The binding items are now C_TA(k) and the placeholder cycle, not the bridge row.** Z₂ drops from 5.2e8 (S0) to 1.6e7 (S2, C_TA → 0) because the κ_R² bridge row is gone.
4. 64's "last element tail-free gives 2.6e-14" is replaced by: **"(b) + L3′ gives 2.5e-15 at plug-ins, or 2.0e-13 once C_TA's placeholder cycle is resolved."**
5. The 1e-12 working target is still not met in any valid scenario. The gap to it is now C_TA(k), z_ce, z_gc and c_tg, together with the A_TS/A_core plug-ins.

## 7. Self-referee (adversarial)

- **R1. Does Lemma 3′ apply to design H's reduced pressure?** Yes. The identity holds for *any* pressure field paired with u_t in f. A's P-block chooses the tail's δP̃ so that the reduced-to-primitive terms (Ω̄Φ, u₁ + v̄·u) cancel explicitly, which is linear algebra on explicit functions. The only requirement is p̃(100) = 0 with continuity at 99; Q_D's Dirichlet condition at r = 99 plus the zero extension provides exactly that. If A used a Neumann Helmholtz on A instead, a trace term ∮_{99} p̃ would appear, and with it the m = 1 Poincaré loss of §3.3. **Survives, but the Dirichlet choice is load-bearing.**
- **R2. Is the identity valid for the lift?** No: ℒ has a nonzero trace, so layers appear at r = 100. The lift's T-row is treated separately (§4.2–4.3). The harmonic combination (r/100)^{|m|} is an exact e₁-Oseen interior solution with p = −(iΩk + ∂₁)φ, so T[ℒ_harm] = 0 on |x| ≥ 99 and its T-row block is the identity. This could reduce the Dirichlet-lift cost further, but it is not used in the numbers.
- **R3. k-dependence.** Every number is at the k = 0 kernel. C_TA^R(k) grows like |k| with the k = 0 kernel, while the true 𝔈_k screens. The (1 + |k|) weight of 12's v-slot was not applied. **Either effect could dominate. This is the first item to compute** (§3.4 row 2).
- **R4. Λ_R's sup** comes from a 9 + 5 + 16-angle grid with a dense window at the grazing peak θ ∈ [1.25, 1.55]. A 23-point refinement confirms 292.5 at θ = 1.41 (R = 100); R = 100.3 gives 268.6 and R = 101 gives 242.0. There is no branch and bound yet, and 08's Q_v peak lay at a similar angle (1.32).
- **R5. The flat model** is constant-U and single-mode. The transparent 1/ν bound is exact *for the model* only. The Dirichlet values include the outflow layer, which is resolved (111.48/111.61/111.65 at N = 70/110/150). The real-annulus inverse is OPEN (§4.4 i).
- **R6. The θ_e extension** is my addition to 64's bookkeeping. The L₀ rescaling 2(1/θ_e² − 1) + 2(1/θ_e − 1) treats only 18's rows 7 and 8 as exterior monomials. If 12's exterior Lip is larger, θ_e < 1 costs more. The Perron root is independent of this.
- **R7. Placeholders dominate the verdict.** z_ce, z_gc, c_tg, κ_ct, S, β_tc and A_core are 64 plug-ins. The structural statements (Lemmas 1, 2, 3′, the lift equivalence, and 1/ν) do not depend on them; the targets do.
- **R8. The Ω-class (c, t) row, 3.66e3/θ_T,** is new. It is not an artefact: the Ω-derivative of iΩku_t is genuinely in the T-row once the tail's time derivative is visible, and the old design hid it inside the gap. Its K_T/Λ² scaling is crude, since it uses max_k|k| on the whole tail; a per-k split would reduce it.
- **R9. Interaction with other blockers.**
  - The 65 R1 obliqueness (w-frame vs physical tail) affects Λ_P and hence every row here, as ∝ 1/Λ to 1/Λ².
  - 61 P5 (element-local level 2 is false) is not used: only the global Λ of 61 P4 appears.
  - The 62/54 −Δ vs −PΔ pairing conflict is untouched. The lift's c-row uses −PΔ, consistent with 54.

## 8. For the ledger (not edited; the owner applies)
- **BLOCKER 1 → REDUCED.**
  - (c) is invalid (L1). (a) is insufficient and costly (L2; ρ(Z₀) = 1.72).
  - **Adopt (b) + Lemma 3′:** a high-m Hermite lift (3 per mode, δ ≤ 0.018, c-row −PΔℓ₂); the T-row and P-row read the tail only through R_t (Q_D pressure block, Dirichlet at r = 99); n_v is core-only.
  - Remaining OPEN: Λ_R(k) with the (1 + |k|) weight; the C-R value of Λ_R (a near-field K₀ majorant plus 08's branch and bound); the real-annulus lift inverse; the κ^{3/2} trace-slot constant.
- **64 updates:**
  - Delete the Lip row "tail → T-row derivs (GAP)".
  - Replace the "tail → interface sup" row by 70/θ_T + 3.66e3/θ_T (c, t) + 484/θ_T² (t, t).
  - Set C_TA = Λ_R·‖L_k‖ (121 at k = 0, Λ = 4).
  - The assembler needs a θ_e weight (§6).
  - The "tail-free 2.6e-14" row is withdrawn as invalid.
- **P10-2:** add sup|Ū − e₁|, sup|∇Ū| and sup|∇Ω̄| on 98 ≤ r ≤ 100.
- **64 R8 (time-tail couplings):** now also sets the only cycle through which C_TA enters Z₀.
