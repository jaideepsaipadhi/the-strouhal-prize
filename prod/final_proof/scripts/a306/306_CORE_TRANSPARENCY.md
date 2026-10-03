# 306 — Core transparency: 117-T's (T1)–(T3) for the certified core C_h, and REQUIREMENT K0

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

2026-10-01. Ledger item 2 of 296 §3 ("[A3] the certified C satisfies 117-T up to a Z₁·‖YX‖ defect, and REQUIREMENT K0").
Inputs: 117 (Thm 117-T, Lemma 117-R, S3), 116 (Lemma 116-F), 112 §6, 105 v66 (§1, §5.4, v54 Y_c, v64 flux constant), 294 + Referee, 296 + Referee, `scripts/gal/BASIS_SPEC.md`, `gal_bc.py`, `defect_dd.py`, `certinv2.py`.
Script: `scripts/a306/core_transp306.py` → `core_transp306.log` (python-flint arb, < 1 s, no orbit input).
**No other file edited; 02 not edited.** Labels: PROVED / CLOSED (arb) / EXACT (by construction) / REDUCED / IND / OPEN.

## 0. Verdict

1. **Lemma 306-1 [PROVED].** 117-T holds *as an identity* for any core solver: XY = E_{e→c}X̂·ρ_h, where ρ_h y is the total equation residual of the continued core solution on R². 117-T is the case ρ_h = 0 and 117-R is the Dirichlet case. Only (T1) on r ≤ ρ_b and (T3) are used. (T2) becomes "ρ_h small", so it is a Z₁ quantity and not a hypothesis.
2. **ρ_h splits into seven pieces, and each comes from a named piece of code** (§3). In the test-space convention the **LIFT rows of C_h are the transparency conditions**. So every row that is a true DtN row puts its transparency defect *inside the certified residual*. Status per piece:
   - EXACT/certified: interior Galerkin (Z₁^c), m ≠ 0 LIFT rows, |m| > M_far sector.
   - **OPEN with a formula:** the declared-exact DtN tables (rcond 1e-15, never arb-enclosed); the m = 0 swirl edge in the production 0F mode, which is **not transparent**; the Ê time tail with a Dirichlet edge, which is **not transparent for its potential part**.
   - **Relocated, not Z₁:** the wake beyond R (110's K).
3. **(T1) EXACT** on r ≤ R, given one pipeline condition (B_w uses x̄_G). **(T2) REDUCED** to the pieces above. **(T3) REDUCED** to the existing group-A / 112-W invertibility (no new item).
4. **REQUIREMENT K0: SETTLED as a norm question [PROVED].** The k = 0 loop ~1e4 is an L² artefact twice over:
   - (a) the true operator is ≡ 0 under transparency (117);
   - (b) the residual ρ_h lives in the **Neumann-dual flux ⊕ FORCE class**. There the Oseen k = 0 inverse is bounded by **1/ν = 32.5 (arb, exact, uniform in k and in R)** (Lemma 306-2). So there is no wake-length amplification.

   Bound: Π_c(k=0) ≤ c_{S₂}·N_A·(‖G_h‖_{L²} + Φ_F|F_h|), and it is **linear in the defect**. c_{S₂} has a closed form (arb P₂ given). N_A is the group-A inverse norm in this class (orbit, OPEN, same object as w_ee). F_h is the net force of ρ_h; it is a computable 2-vector.
5. **Honest overall:** item 2 is **REDUCED**, not closed. Three defects are OPEN and must be computed or removed: r_DtN, r_0F, r_Ê. Two are removable by a BC switch (§5).

## 1. The object actually certified

- **C_h** = the bordered inverse of the gal_core system on D₂ = {1 < r < R}, built as CORE (certinv/certinv2, J) ⊕ LIFT (in the certified finite system, BASIS_SPEC §3 last line) ⊕ TAIL T (71/72, exact Schur 62/75) ⊕ time tail Ê for |k| ≥ K_E (v = 0 on ∂D₂, 105 §1). It is bordered by Ω/phase and drag (81 B′, 90 Thm B; `gal_bc.bordered_k0`).
- **Test space:** V_h ⊂ V(D₂) has ψ = ψ_r = 0 at r = 1 and ψ₀(R) free (0F). Rows are the Stokes pairing ⟨F, A y⟩ with A = −PΔ (BASIS_SPEC §3). Y_c = V(D₂)′ (105 v54).
- **Edge rows at r = R** (BASIS_SPEC §3, `gal_bc.boundary_rows`, `defect_dd.closure_rows`):
  - m ≠ 0, q = 0: row A, the Laplace DtN for ψ. It is exact for any decaying harmonic exterior.
  - m ≠ 0, q = 1: row B, the Oseen ω-DtN. In production (M = 603 ≥ 350) this is `exact` mode, X_k = Φ′Φ⁺ (Jacobi–Anger, pseudo-inverse with **rcond = 1e-15**). defect_dd passes it as **DECLARED exact float tables** (UrT, L; rel = abs = 0, defect_dd l.19, l.756).
  - q = 2: the c-row (Stokes pairing with ℓ₂).
  - m = 0, q = 1 (0F, default since v62): **V(R) = −ψ₀′(R) = 0, Dirichlet swirl**.
  - m = 0, q = 0: the flux dof, its own Stokes row.
  - |m| > M_far: analytic lift sector (79 §2, C_hm).
- **certinv2** certifies ‖L*⁻¹‖ for the matrix *as declared* (with entrywise radius Lrad). C_h is therefore the exact inverse of the declared system. Every deviation of a declared row from the true transparent row is a defect that the certificate does not see.

## 2. Lemma 306-1 (defect form of 117-T) [PROVED]

**Setting.** Notation and cuts as in 117 §1. Take any core solver C_h. Put u_h = C_h y and p_h. Let ũ, p̃ be **any** extension of (u_h, p_h) from D₂ to r > 1 with ũ ∈ dom X̂ (the T3 class), ψ single-valued. Define the residual distribution on R² (wall excluded):

  ρ_h y := L_w ũ + ∇p̃ − χ̃₁ y    (interior, edge jump at r = R and exterior parts all included).

**Claim.** If (T1) L = L_w on r ≥ ρ_b and (T3) X̂ is injective on its class, then **XY y = E_{e→c} X̂ (ρ_h y)**.

*Proof.* As in 117 §1 step 2, but without dropping terms: E_{c→e}y = L𝒞_{χ₁}ũ + ∇(χ₁(p̃ − c_p)) − χ̃₁y = ρ_h y − (L_w𝒟ũ + ∇𝒫). (Use T1 on supp 𝒟ũ ⊂ {r ≥ ρ_c′}; χ₁χ̃₁ = χ̃₁.) By (T3), X̂(L_w𝒟ũ + ∇𝒫) = 𝒟ũ, which vanishes on r < ρ_c′. So E_{e→c} kills it, exactly as in 117 step 4 (gauge and support argument unchanged). By linearity, XYy = E_{e→c}X̂ρ_h y. ∎

**Consequences.**
- 117-T is the case ρ_h ≡ 0.
- 117-R is the case where ũ is the transparent continuation and ρ_h = the edge reflection.
- The freedom in ũ is real. The best choice is the **explicit exterior Oseen-e₁ field with the traces of u_h at R**. Its interior residual vanishes on r > R except for the wake term, so ρ_h is concentrated on D₂ and on the circle r = R.
- **Z₁ booking (replaces 117 S3's "Z₁·‖YX‖", which was a product majorant):** Π_c ≤ ‖E_{e→c}X̂‖_{N→Y_c}·‖ρ_h‖_N. The norm N is fixed in §4.

## 3. (T1)–(T3) for C_h, piece by piece

Put ρ_h = r_int + r_lift + r_DtN + r_Mfar + r_0F + r_Ê + r_w.

| # | piece | definition | source in code | status | formula / bound |
|---|---|---|---|---|---|
| T1-a | operator on [ρ_b, R] | core uses L[x̄_G]; X̂ uses L_ext + χ_wB_w[Ū] | gal_core Jacobian; 112-W | **EXACT by construction** iff B_w on [ρ_a, R] uses **x̄_G itself** (same K_gal, M truncation) | else the defect is ‖χ_w(B[x̄_G] − B[x̄_ext])‖_N, a Y₀^blend-type orbit quantity (105 §5.1). **Pipeline condition, orbit-exact** |
| T1-b / r_int | Galerkin interior residual | ⟨L u_h + ∇p_h − χ̃₁y, φ⟩ for φ ∈ V(D₂) ⊖ V_h | certinv/75 ε(1+κ_ctgβ), 78 t/g rows | **certified up to defect** = Z₁^c (105 §5.4; OPEN only as a *run* at the R₀ = 300 layout) | ‖r_int‖_{V′} ≤ Z₁^c‖y‖ |
| T2-a / r_lift | m ≠ 0, \|m\| ≤ M_far, q = 0, 1, 2 edge rows | row A (Laplace DtN), row B (Oseen ω-DtN), c-row | gal_bc rows A/B | **EXACT by construction** (transparency = these rows) **up to their residual**, which is part of the certified system (BASIS_SPEC §3) | the LIFT-row residual must be **reported separately** in the Neumann-dual norm (§4); certinv2 `--rhs` gives it |
| T2-b / r_DtN | declared DtN ≠ true DtN | (X_k^decl − X_k)ω\|_R, rows B | gal_bc.exact_dtn, rcond 1e-15; defect_dd "DECLARED exact" | **OPEN (uncertified)** | ‖r_DtN‖ ≤ R·‖X_k^decl − X_k‖·‖ω_h\|_R‖. The dropped singular directions carry weight ≤ e^{−2λR} upstream (λ = 1/(2ν) = 16.25), so they are tiny but **not enclosed**. Fix: an arb enclosure of Φ, or certinv2 `--rad` with Lrad ⊇ the rcond tail |
| T2-c / r_Mfar | \|m\| > M_far lift sector | analytic T-row (18/66) | 79 §2, §5 | **EXACT** (velocity DtN row); its defect is already booked as the lift-defect (79 §5) | C_hm = 108.7/127.8 (79) |
| **T2-d / r_0F** | m = 0 swirl edge | production imposes V(R) = 0; the transparent swirl is V^T(R) = Γ_h/(2πR) + (m = 0 trace of the wake vorticity) | gal_bc.m0_edge() = "0F" | **NOT transparent. OPEN** | reflection d₀ = the homogeneous core solve with edge swirl −V^T(R). It is ≈ rank-one in y through the lift moment (Γ_h = −F₂,h, Oseen far field). Stokes size (IND, exact for the rigid mode u_θ = a(r − 1/r)): **(ρ_c² − 1)/(R² − 1) = 0.160 / 0.111 / 0.0178** at (ρ_c, R) = (40,100) / (100,300) / (40,300) (arb, log) |
| **T2-e / r_Ê** | \|k\| ≥ K_E time tail | Ê has v = 0 on ∂D₂ (Dirichlet) | 85/59/72, 105 §1 | vortical part **≤ e^{−g_k(R−ρ_c)}**. Potential part **NOT small: OPEN** | g_k = Re√(λ² + ikΩ/ν) − λ: g_130 = 16.33, g_287 = 30.31 (arb), so ≤ 3e-426 at R − ρ_c ≥ 60. The potential m-mode reflects at (ρ_c/R)^{2m} at **every** k (116-Q/F: the pressure/potential part is k-independent): 0.16 / 0.11 / 0.018 |
| T1-c / r_w | wake beyond R | B_w ũ on r > R, since the DtN continuation solves L_ext, not L_w | 117 §3 | **relocated**: take χ_w ≡ 0 on r > R_T = R. Then (T1) is exact and the cost is 110's K in the exterior diagonal (**not Z₁**; 110 OPEN, unchanged) | — |
| T3 | uniqueness of X̂ | k ≠ 0: L² class for L_ext (12 Thm N). k = 0: decaying Oseen class (Finn/Smith); Γ/r is in the class and fixed by the force | — | **REDUCED**: for L_w = L_ext + χ_wB_w with χ_w compact, injectivity ⇔ I + Xχ_wB_w invertible ⇔ 112-W's (1 − w)⁻¹ / the group-A inverse. **Same object as w_ee; no new item** | — |

**Remark on the drag border.** Row B carries the Oseen wake source s_m ∝ D (drag functional eliminated, defect_dd l.11–14). At the linear level this is the **FORCE column for F₁**: the drag-driven far field is transparent. There is no analogous lift column. The F₂-driven circulation is exactly what 0F's V(R) = 0 suppresses, which is why T2-d is a *lift* defect.

## 4. REQUIREMENT K0: the norm in which the k = 0 loop is finite and small

**Diagnosis.**
- 112 §6 measured the loop in L² data → L² solution. There the k = 0 Oseen inverse is unbounded: the wake carries a unit L² datum along ∝ ρ.
- 117 showed that the loop operator is ≡ 0 under transparency. 117 §2's warning (a mismatch δ amplified ~1/λ at k = 0) is also an L² statement: an operator mismatch δ·u_h is charged through ‖u_h‖_{L²}.
- Neither applies to ρ_h measured in its natural class.

**The norm N (k = 0).** ρ ∈ N iff ρ = div G + F·δ_* with G ∈ L²(R²), F ∈ R² (δ_* = a fixed unit-force profile on r ≤ 2). Its norm is ‖ρ‖_N := inf‖G‖_{L²} + |F|.
- This is the **Neumann dual** (test functions need not vanish at R). It is the 12-type "flux ⊕ FORCE" structure, but in energy form rather than weighted sup.
- It embeds in Y_e's flux class (105 v64: ‖G‖_{L²(r≥20)} ≤ √(2π)41^{−¼} sup W²|G|), so it is compatible with the exterior.
- Why Neumann and not V(D₂)′: the transparency defects r_lift, r_0F, r_DtN are edge distributions on r = R, which V(D₂)′ cannot see (its test functions vanish at R). This is exactly the gap between Y_c and N.

**Lemma 306-2 [PROVED; CLOSED arb].** For L_ext,k = ikΩ + ∂₁ − νΔ (+∇p) on R², at any k including k = 0:
- ‖∇X(div G)‖_{L²} ≤ ν⁻¹‖G‖_{L²};
- ‖p‖_{L²} ≤ ‖G‖_{L²}.

**ν⁻¹ = 32.5** (arb, `core_transp306.log`). It is uniform in k, in Ω and in R.

*Proof.* Plancherel. |ξ|²/|ikΩ + iξ₁ + ν|ξ|²| ≤ |ξ|²/(ν|ξ|²) = 1/ν, and |P| ≤ 1. The pressure symbol is ξ⊗ξ/|ξ|², with norm ≤ 1. ∎

The FORCE column is the explicit Oseen fundamental field u_F = F·Φ_O. ∇u_F ∈ L²(r ≥ ρ₀) (Oseen has no Stokes paradox), so Φ_F := ‖∇Φ_O‖_{L²(S₂)}-type constants are explicit (07). **Not evaluated here (OPEN, script-sized, no orbit).**

**The commutator side.** E_{e→c} maps Ḣ¹(S₂) ⊕ p ∈ L²(S₂) → Y_c. For φ ∈ V(D₂) (φ = 0 at r = 1), radial Cauchy–Schwarz gives ‖φ‖_{L²(S₂)} ≤ P₂‖∇φ‖ with P₂² = ∫_{ρ₀}^{ρ₀′} r log r dr. Arb values: **P₂ = 18.72 / 28.40 / 45.30** for S₂ = [20,25] / [20,30] / [20,40]. Then

  c_{S₂} ≤ 2ν‖∇χ₂‖_∞ + P₂(ν‖Δχ₂‖_∞ + sup_{S₂}|Ū|‖∇χ₂‖_∞) + (ψ-terms: ‖ψ − c₂‖_{L²(S₂)} ≤ P_ℓ‖u‖, Lemma 112-Ψ) + P₂‖∇χ₂‖_∞ (pressure).

The only orbit input is **sup_{S₂}|Ū|**. The ψ-term at k = 0 has no λψ piece. With ℓ = |S₂| and ‖∇χ₂‖ ~ 1/ℓ, every term is O(1)·(P₂/ℓ), with **no R-dependence**.

**Result [PROVED form].**

  **Π_c(k = 0) ≤ c_{S₂} · N_A · ‖ρ_h‖_N,   ‖ρ_h‖_N ≤ ‖r_int‖_{N} + ‖r_lift‖_N + ‖r_DtN‖_N + ‖r_0F‖_N (+ r_Mfar),**

- N_A := ‖∇X̂‖_{N→Ḣ¹} is the k = 0 inverse of L_w in this class. For L_ext it is max(ν⁻¹, Φ_F). For L_w it is the group-A / w_ee inverse (**orbit, OPEN**, 294 O6/O8 "same object").
- **K0 is SETTLED in the sense asked.** The loop is finite in N, and it is linear in certified defects, with an R-independent amplification c_{S₂}N_A in place of the wake length.
- **It is NOT closed numerically.** N_A is OPEN, and r_0F is O(10⁻¹–10⁻²) relative in production (row T2-d). That is not small after multiplication by c_{S₂}N_A ≳ 32.5·O(1).
- So K0's real content is now: **remove r_0F** (§5) **and certify N_A**.
- 112 REQUIREMENT K0 ("certify C in the 12 weighted sup norm") is **not needed**. C_h stays certified in V(D₂)′ (Z₁^c). Only the *edge rows' residual* has to be reported in N.

## 5. What would close item 2 (concrete, ordered by cost)

1. **r_0F → 0:** set `GAL_BC_M0=DTN`. Row B goes in the m = 0, q = 1 slot (free swirl/circulation, flux free; row A is still never imposed at m = 0, BASIS_SPEC §3).
   - Cost: c₁ = 1.3424 → **1.4090** (+5.0%, 240 arb), plus 240's "DtN row OPEN for m ≥ 1" check.
   - Then T2-d is EXACT by construction. *Check owed:* that row B at m = 0 admits Γ/(2πr) exactly (Laplace part with ω = 0 is unconstrained by an ω-row, so it should). This check has not been run.
   - Alternative: keep 0F and certify d₀ by one certinv2 `--rhs` solve per relevant k (117 REQUIREMENT R); it is rank ≈ 1.
2. **r_DtN:** enclose Φ⁺ in arb, or pass Lrad ⊇ |X_k^decl − X_k| to certinv2 (`--rad`). Script-sized; no orbit input beyond Ω_lo.
3. **r_Ê potential part:** give Ê the Laplace DtN (row A) at R instead of v = 0, which makes it EXACT. Otherwise book (ρ_c/R)²·‖potential trace‖ with a proved one-mode-per-m bound (IND now).
4. **r_lift, r_int:** a certinv2 run at the R₀ = 300 layout, reporting the LIFT-row residual separately (in N, with the trace constant). This is already owed as Z₁^c (294 §4 item 3).
5. **N_A, Φ_F:** N_A is the group-A inverse in N (orbit; merges with A1/w_ee). Φ_F is explicit Oseen (07), with no orbit input.

## 6. Status table

| item | status | evidence |
|---|---|---|
| Lemma 306-1: XY = E_{e→c}X̂ρ_h for any C_h | **CLOSED (PROVED)** | §2 |
| T1 on [ρ_b, R] | **EXACT by construction**, on the condition that B_w uses x̄_G (pipeline check, orbit-exact) | §3 T1-a |
| T1 beyond R | **relocated** to 110 K (χ_w ≡ 0 on r > R) | §3 T1-c |
| T2: interior Galerkin | **certified up to Z₁^c** (run at R₀ = 300 OPEN) | §3 r_int |
| T2: m ≠ 0 edge rows | **EXACT up to the certified LIFT residual** (must be reported in N) | §3 r_lift |
| T2: declared DtN tables | **OPEN** (uncertified; formula given; fix script-sized) | §3 r_DtN |
| T2: \|m\| > M_far | **EXACT**, defect in 79 §5 | §3 |
| T2: m = 0 swirl, 0F | **NOT transparent, OPEN**; Stokes size 0.16–0.018 (arb factor, IND model); removable by GAL_BC_M0=DTN | §3 T2-d, §5.1 |
| T2: Ê tail, Dirichlet | vortical ≤ e^{−g_k Δ} (arb, ≤ 3e-426); **potential part OPEN**, (ρ_c/R)² | §3 T2-e |
| T3 | **REDUCED** to 112-W / group-A invertibility (existing item) | §3 |
| REQUIREMENT K0 | **SETTLED (norm N = Neumann-dual flux ⊕ FORCE; Oseen bound 1/ν = 32.5 arb, R-uniform); loop = c_{S₂}N_A‖ρ_h‖_N, linear in defects.** Numerical closure OPEN (N_A, r_0F) | §4 |
| 112 REQUIREMENT K0 (C certified in 12-weighted sup) | **WITHDRAWN** (not needed) | §4 |
| 294 O8 | relabel: **OPEN (306: r_0F, N_A)** | — |

## 7. Self-referee

- **S1.** Lemma 306-1 needs ũ ∈ dom X̂, i.e. ρ_h ∈ N. For the Oseen-trace continuation this holds when F_h is finite, which is automatic since ρ_h is compactly supported apart from the wake piece, and that piece is relocated. The jump at r = R is a traction layer on a circle, which lies in N (div of an L² field G = jump·1_{R−ε<r<R} up to O(ε) — take the limit in the inf).
- **S2.** c_{S₂} is given as a formula and not evaluated: it needs the cut profile and sup_{S₂}|Ū|. The P₂ bound is crude (radial Cauchy–Schwarz from r = 1). It could be replaced by a mean-zero Poincaré on S₂ after the ring gauge, which is ~ℓ/π, but the gauge must then be checked against V(D₂)'s φ(1) = 0.
- **S3.** The T2-d and T2-e sizes are one-mode Stokes/potential models (IND), not certified reflections. The rank-one claim for d₀ (via F₂) ignores the m = 0 trace of the wake vorticity. That trace is zero for drag-only data by symmetry, but not in general.
- **S4.** Lemma 306-2 is for L_ext. The whole difficulty at k = 0 is then N_A (L_w). I do not claim N_A is small. The claim is only that the loop is linear in transparency defects, with no extra R- or wake-length factor beyond N_A.
- **S5.** No certinv2 run and no code change were made. GAL_BC_M0=DTN is a recommendation, and it changes c₁ (240) and every 0F-dependent number.
- **Reproduce:** `python3 scripts/a306/core_transp306.py`.
