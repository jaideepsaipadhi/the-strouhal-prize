# ASM_LEDGER — consolidated open-items ledger for Route B (NK proof, periodic orbit, cylinder, Re = 50)

Written 2026-09-25 by the assembly team (item asm-ledger; v3 = asm-ledger-fix: vocabulary normalised, §M/§N/§O added, counts recounted). Pure bookkeeping: nothing was run.

**What this replaces.** MACHINERY.md:2930 ("ITEMS (a)-(d) ARE THE WHOLE REMAINING LEDGER") is stale.
MACHINERY §50 closed or withdrew (a)-(d). §§74-85 then retracted the operator those items rested on.
This file is now the single ledger. No earlier "golden ledger" file exists (ASSEMBLY_LOG asm-epsk-perturb,
asm-t2-regularity and asm-r1-adopt each confirmed this with a grep). When you answer "what is the ledger",
point here.

**Sources.** M§n = MACHINERY.md section n. A:item = ASSEMBLY_LOG.md entry (referee verdict unless marked
"awaiting"). N:item = NIGHT_LOG.md entry. Status is taken from the REFEREE line where one exists, not from
the worker's claim.

**Status key (v2 adds the user's three-way leaf marking: CLOSED -> PROVED, [NEG] -> NEGATIVE, REDUCED and OPEN -> OPEN; REDUCED only says the remaining leaf is smaller).**
- CLOSED: proved and refereed, or definitively settled. It may still carry a minor wording fix.
- REDUCED: the logic is done, and what remains is named, smaller inputs or constants.
- OPEN: no valid route yet, or a route with a proved obstruction.
- DEAD (formerly [NEG]): a proved or accepted negative result that kills a route. It is kept in the ledger so that nobody reopens the route.

No MORNING_RUNS entry is APPROVED. The only two entries (ccert k1/k2, spec_orbit 60-min) are REJECTED.

---

## 0. Headline: what blocks the theorem, in order

0. (v2, 12:10) Changes since v1 are listed in §L at the end; headline order unchanged.
1. **No certified center x̄ exists.** The old FD orbit has |F| = 52 under the exact-Λ operator (§B1). It was seeded from the retracted Re_c = 26.9 operator (M§80). A spectral orbit at Re = 50 was never produced (§B2).
2. **‖A‖ is not finite in any adopted norm pair.** The k = 0 inverse (N5.7) is unbounded in both the Ŵ/Ŵ² norms and the b₀ norms (§E). The R1 norm plus V-a norm is the only candidate. There, the j = 0 flux monomial ω₀∇⊥ψ₀ has no finite Lip (§D3, §E4).
3. **The k ∈ {0, ±1} wake coupling η_coup** fails at every feasible R in every subexponential weighted sup norm (§F). The adopted remedy (ū₀ in the exterior operator, ASM_OSEENDTN) has a mis-specified ε_k (§F3).
4. **Tail/Schur closure** holds only conditionally, needs k₀ ≥ 64–72 with M ≥ 44–78, and has no certified inputs (§G).
5. Everything else is REDUCED to named constants (§C, §D, §H, §I) or is downstream (§J, §K).

---

## A. Operator, base flow, bifurcation (MACHINERY §74–§85)

| # | Item | Status | Pointer / residual content |
|---|---|---|---|
| A1 | Sign of the Hopf bifurcation | CLOSED | Supercritical, from the continuation-free Landau formula (M§76, landau2.py). CAVEAT: it was computed on the contaminated R_n = 8 operator (M§80). Supercriticality agrees with the literature, but the number c = 2.14e-2 is RETRACTED (M§80). |
| A2 | "μ resolved" in §§71–72 | DEAD | [retracted] M§74: the noise estimator underestimated the floor by 649×. Rule: validate every error bar against an exact computation once. |
| A3 | Amplitude target a_req (21×, 85.7×, 12.4) | CLOSED | [(withdrawn)] M§75→§77. 12.4 was an invalid extrapolation. The prize allows any R in [50, 1000] (M§77 correction 2). |
| A4 | Re_c = 26.90181490 and everything keyed to it (c, σ′, ‖q_u‖_X, item-8 constants, the old orbit branch) | DEAD | [retracted] M§80: spurious far-field mode. Re_c < 30 is not physical. |
| A5 | Steady base flow and nondimensionalisation (ν = 2/Re, D = 2, St = Ω/π) | CLOSED | M§80: C_D agrees with the benchmark to 0.1–0.3%. It survives the D2 fixes (M§83). A:asm-norm-convention. |
| A6 | Far-field symbol at λ_e ≠ 0 (the t-correction and the 1/(1−q2) row scaling) | CLOSED | M§81 derivation, M§83 j2 fix (residual 1e-9 to 4e-5 ∝ m⁴R⁻³). The row scaling is in the code: omann.py l.79, 171–176 (A:asm_r7_gauge_rows). |
| A7 | Domain threshold | CLOSED | [(as a measurement)] M§81: contamination-free for R_n ≥ 100. R_n ≤ 64 is contaminated. |
| A8 | D1/D2: the interior block with the cylinder, validated by MMS | CLOSED | M§83. The wall row was 1st order until the e^{2h} fix, now 2nd order. |
| A9 | D17: outer-row residual certified | CLOSED | M§84, Riccati bound, no Bessel evaluation. sup|res_m| ≤ 7.79e-4 (R_n = 48), 8.59e-5 (R_n = 100), for Re in [46, 51], k ≤ 4, |m| ≤ 32. |
| A10 | D18 corners | CLOSED | [(moot)] M§84 (annulus, no corners). |
| A11 | A4/A5: analytic Jacobian = derivative of resid (K = 2) | CLOSED | M§84 (a45.py). FD agreement 1e-12 to 5e-10. The Re column is itself an FD column. |
| A12 | D14: C_* bookkeeping (1.206 factor) | CLOSED | M§85. Only live effect: R_* × 1.455, which costs 0.38 in T. |
| A13 | **Re_c on the validated operator (A2/A3)** | REDUCED | M§85, hopfpt.py: 47.858 (64×32) and 46.558 (95×48) at R_n = 100. The two grids differ by 1.3, so the value is NOT converged. Richardson extrapolation is planned. It matters only for choosing where in [50, 1000] to certify, and for seeding. |
| A14 | D3: ‖A⁻¹‖_∞ of the discrete interior block | REDUCED | M§85: 668 → 591 → 579 (λ = 0) converging; λ = 0.4i still decreasing. Run at Re = 40, R_n = 8 only. |
| A15 | D5: arb ball certificate of the real block | REDUCED | M§85: works up to N = 961 (rho ≤ 1e-10). Production N ~ 1e4 needs sparse or block certification. That is engineering, and it is unbuilt. |
| A16 | D4: discrete truncation defect | REDUCED | M§85: every stencil constant is symbolic. The derivative bounds must come from inside the NK ball (E1-type fixed-point posing). Closes inside the NK, not before it. |
| A17 | G2: function-space match with Galdi | REDUCED | M§84: the periodic part is L²-based, so it matches. The 2D steady exponents are in 1506.02945, whose full text was not retrieved. (H1) transfer route: Smith 1965 asymptotics. |
| A18 | Gap S: Re = 1000 | OPEN | [(scoped)] M§82: the barrier is certified sparse linear algebra at 1e7 DOF. The range [50, 1000] costs about 2–5× the endpoint. Scott must say whether Re = 1000 is required. |

## B. The center x̄ (forward-team items)

| # | Item | Status | Pointer |
|---|---|---|---|
| B1 | The old FD orbit is not a zero of the current operator | OPEN | N:orbit-resid-audit. max\|F\| = 52.2, all in the k = 0 outer ψ row. The cause is the Λ swap, and the relative size is about 0.5, not 3%. It is also on the retracted operator (A4). N:ccert-eps-fix: use eps* = ⟨φ,ω₁⟩, drop the Re(amp) row, and use an analytic Ω column. |
| B2 | Spectral orbit at Re = 50 | OPEN | N:spectral-orbit (the run was withdrawn and REJECTED in MORNING_RUNS). N:spec-hopf-path: use rescaled Hopf unknowns. The LU at K = 7 does not fit in 5 GB (N:lu-ordering-bound). |
| B3 | Target residual ‖F‖_Y | REDUCED | Working target 1e-9 (A:asm_r7_amp_budget; the necessity claim is only for the crude Y). The cap is 1e-10 to 1e-9 (A:asm-kzero-replan) and 4e-10 to 1.3e-9 after reweighting (A:asm-lip-dtn-reweight). Under the Ŵ cap the unweighted residual needed is ≥ 2.4e-10 (A:asm-wres-A-rebound). No residual has been measured. |
| B4 | Outer ψ row: Spec.Lam inaccurate at a = 0.975 | OPEN | N:spec-boundary-crosscheck. The error is larger than ‖Λ‖ itself. It must be replaced before any outer-row bound. |
| B5 | φ-resolution / metric tail / φ-bandwidth | REDUCED | N:metric-tail-bound, N:orbit-phi-bandwidth-bound (the logical gap is dissolved; the tail is an NK output). N:theta3-residual-scaling (never split non-covariantly). Quantitative: Np ≥ 220–348. Y ≤ 5e-6 at M = 48 is only marginally estimated. |
| B6 | DtN high-m symbol truncation | REDUCED | N:dtn-symbol-order (p = 3; no rigorous bound for m ≳ 40). A9 certifies \|m\| ≤ 32. \|m\| > Nt/2 belongs to D4. |
| B7 | s_src enclosure | REDUCED | N:ff3-ssrc-enclosure (corrected radii). The I₀ lower-bound justification needs the stated fix. |
| B8 | Orbit field sups (G, G_s, U, A = sup r³\|∇Ω̄\|, a₁, N₁, e(x̄), ω̄₀ continued outside R) | OPEN | Only FD grid values exist, and some are really lower bounds (N:tail-numbers, N:ff-constants). Every Schur, H4 and coupling number depends on them. |
| B9 | H3: p(v*) ≠ 0 | REDUCED | A:asm-norm-h3-fix. It is read off x̄ with one vdot. C_φ is MISSING. |

## C. Norms X/Y (the adopted path)

| # | Item | Status | Pointer |
|---|---|---|---|
| C1 | Carry ∇ψ and ∇ω in X; C_BS is not needed | CLOSED | A:asm-theorem r3, A:asm-lipschitz, N:weighted-biot-savart. |
| C2 | Capped weight Ŵ_h, with one shared h in X, Y, D_X, D_Y; smoothed cap h·tanh | CLOSED | A:asm-wres-norm-consistency (use C = 6 for \|D² log Ŵ\|), A:asm-wres-A-rebound (cone lemma, E4). |
| C3 | R-b adopted (e = sup W\|ω₀\| primary, b₀ dropped, k≠0 coupling in flux form, a₁ with V = (1+r)^σ, σ > 0) | CLOSED | [as design] A:asm_norm_rb. Lemma P is FALSE under Ŵ, so it is off the path. |
| C4 | R1: the k = 0 flux row Y0 = sup W²\|G\| uncapped, and e uncapped | REDUCED | [(recorded, awaiting referee)] A:asm-r1-adopt, A:asm_n57_ci. The mass direction is again a direct summand. Open: data admissibility of the R1 residual (about 100× stricter upstream). |
| C5 | V-a: moment seminorms on m₂ and ∫g | OPEN | A:asm_n57_vel. This is only a design proposal. Invariance of the symmetric subspace under the NK map is unproved. |
| C6 | Y4: weight of the k = 0 ω-DtN row | CLOSED | [(Ŵ)] A:asm-ynorm-k0-dtn-weight. Under R1 the rescaling goes the other way (a factor of about 14.2 on the crude Y₀ block); that is open, conditional on R1. |
| C7 | Ω convention (w_Ω = 1, St = Ω/π, St_scale = 2) | CLOSED | A:asm-norm-convention, A:asm-inputs-real-skeleton. |
| C8 | Single Ω interval for the ball | OPEN | [(bookkeeping)] A:asm-norm-dtn-omcol, error 1. [0.35, 0.40] and ≥ 0.44 are both in use. Re_c ≈ 47 gives Ω ≈ 0.36–0.37. Fix one interval from x̄ and r₀. |
| C9 | ρ_w = 1 (harmonic weight) | CLOSED | [(conditional)] A:asm_thm_rho_check. It is conditional on the Schur closure through ‖𝒟⁻¹‖ (§G). A rigorous q̄ is a forward item. |
| C10 | Fix(S) parity convention | CLOSED | A:asm_r7_parity. Wording fix pending: PHASE_BORDER §3 l.33–37 must use the plain R. |
| C11 | Residual for a flux-type Y (how F is built from the FD defect; ψ-row norm) | REDUCED | N:weight-consistency (a), N:flux-residual (a quotient norm; F comes from inverting div; the R^{-1/2} tail term is a structural gap for an Oseen-about-e₁ far field), N:psi-row-norm [NEG] (residual-type k = 0 exterior is dead; the exterior must be an unknown). |

## D. Lipschitz constant / Z₂

| # | Item | Status | Pointer |
|---|---|---|---|
| D1 | Interior Lip in R-b | CLOSED | A:asm_norm_rb: 1 + θ_H L_q, L_q ≤ 1.527 (σ = 1/4). |
| D2 | Structure Lip = max(1+ℓ₁+m₁, 1+θ_H L_q, ℓ₂+m₂) + L_ext + L_mix | CLOSED | [(structure)] A:asm-lip-reconcile-Y, A:asm_norm_rb. |
| D3 | **j = 0, k = 0 flux monomial ω₀∇⊥ψ₀ under R1** | OPEN | [(blocking), gap narrowed r^{1/2} → ln r (awaiting)] A:asm-k0n-whatcap, A:asm-k0n-gradients, A:asm-r1-adopt. v2: option (a) W on e,a₀ NEGATIVE (A:asm-rbw-optA, awaiting: a₀ undeliverable); option (b) Ŵ/(1+ℓ) NEGATIVE (A:asm-rbw-optB, awaiting: full r^{1/2} short); Lamb re-gauge split (A:asm-u0-split2, awaiting) gives Lip coeff ≤ 4 but D₁ is short by exactly ln r, A₂ constant only half proved. |
| D4 | ℓ₁ = Λ′ (DtN ω-row Ω-derivative) | CLOSED | [(poor)] A:asm-dtn-lambda-prime-kernel: Ĉ′ = 1.39e4\|k\| (R = 100), 2.78e4\|k\| (R = 200) in Ŵ³. Sharper dispersive ℓ₁: OPEN. |
| D5 | m₁, m₂ (M′, M″) | REDUCED | A:asm-dtnom-Mprime-dispersive: m₁ ≤ 873 (k = 1) to 2.3e3 (k = 16); m₂ ≤ 3.4e5 to 1.1e7. Float evaluation of proved formulas; the k = 16 row is not referee-verified. Inherits Lemma D (D7) and the Kato near-field sup S_j. |
| D6 | ℓ₂ = Λ″ term | OPEN | A:asm-lip-dtn-reweight caveat 3: βΣΛ″t_k/w_Ω² could be about 1e7. t_k(ω̄) and β_k are MISSING. |
| D7 | Lemma D (decay/temperedness, χw ∈ L¹) | REDUCED | A:asm-dtnom-decay-lemma closes the MP use for k≠0, Ω≠0. The weighted-energy version in ASM_OMCOL is circular as written. |
| D8 | L_ext | REDUCED | K0F: 24.57 (R = 200) with uncapped k≠0 weights. Under R-b k≠0 weights it is 130.8 (R=200) / 366.9 (R=50) (A:asm-r1-adopt), which gives K0CYL e₀‖E₀ₙ‖ ≈ 5.25e5/7.34e5·a₁ (A:asm-r1-patch). That mismatch is flagged and unresolved. Whole-plane kernel only. |
| D9 | L_ext Ω-direction (C_sec secular term) | OPEN | A:asm-lip-omega-ball: about 3.1·C_sec. C_sec is unproved. The w_Ω ≥ 10 remedy is unchecked against ‖A‖. |
| D10 | L_mix (C_H, β_N) | OPEN | A:asm-lipschitz, A:asm-lip-omega-ball. |
| D11 | DtN row reweighting | CLOSED | A:asm-lip-dtn-reweight, Theorem R: keep μ = 1 and feed Z2_direct. At R = 200 it fails for α ≳ 1.3e3. β_k is decisive and unbounded. |

## E. k = 0 inverse (N5.7) and the e-row

| # | Item | Status | Pointer |
|---|---|---|---|
| E1 | b₀ = sup W²\|∇ω₀\| target | DEAD | A:asm_n57_lemma (log L; CZ). |
| E2 | sup W\|∇ψ₀\| ≤ C sup W²\|g\| | DEAD | A:asm_n57_vel (√L in the wake). |
| E3 | all-Ŵ e-bound | DEAD | A:asm_n57_ci §1, A:asm-k0n-whatcap (Ĉ_I = Ĉ_N = ∞ for the majorant). |
| E4 | e-bound in W (R1) | CLOSED | [(whole plane)] C_I ≤ 176, so sup W\|ω₀\| ≤ 3.2e3·G (A:asm_n57_ci). Outward 2320·G (A:asm-k0n-outward). Far-sum C_ΦC_tot = 1234.4 (A:asm-k0n-farsum). sup\|∇ψ₀\| ≤ C_u·G, C_u = 26.7–29.2 (A:asm-k0n-gradients). |
| E5 | Cylinder / Γ correction | REDUCED | [(ACCEPTED_WITH_CAVEATS; θ₀ₙ≫1 means only 'Schur fails with current constants'; C_D~√R proved, ln R heuristic)] A:asm-k0-cylinder; compatibility caveat 2 answered by A:asm-k0-compat (awaiting): in the DtN architecture the cylinder is interior. Lemma C gives C_D = 2.0e3–4.0e3 (floating), so e₀ ≈ 4.95e6 at R = 200. The ASM_BOUT full-domain cylinder term is still MISSING. |
| E6 | Mean-flow loop (E_full) | OPEN | A:asm_thm_A_eblock: μ ≈ 1.97 (wake deficit), so E_gμ ≫ 1 and Neumann fails. It needs the variable-speed parametrix F1 or the anisotropic ∂₁ treatment F2 (A:asm-bout). The reduction formula needs the B_T^div fix. |
| E7 | B_out | OPEN | A:asm-bout. |
| E8 | B_in (single R) | REDUCED | A:asm-cc: B_in ≤ b̃/(1 − b̃ε(R)). Drop the ladder. b̃_in in the matching norm is MISSING (29.3 is in the wrong norm and at the wrong ν). It depends on FFP_EPSPSI Lemmas P and E, which no referee has accepted. Modes m > 24 are not accounted for. |
| E9 | ω₀ → 0 for the fixed point | CLOSED | A:asm_thm_omega_limit (X⁰ = X in the adopted norm). Open inside it: e(x̄) < ∞ needs ω̄₀ continued outside R (B8). |
| E10 | ASM_K0 structural fixes M1–M6 | CLOSED | [(structure)] A:asm-k0. Numbers indicative. DE goes in A. Include u_E in x̄. |

## F. k ≠ 0 exterior and the wake coupling

| # | Item | Status | Pointer |
|---|---|---|---|
| F1 | η_coup Neumann in sup weights | DEAD | A:asm-etacoup (about 900 at R = 200), A:asm-oscnorm (infeasible at R ≤ 200 in any subexponential weighted norm; Doppler resonance), A:asm-etacoup-transfer (the transfer only adds terms; uniformity in k is CLOSED). |
| F2 | Size of the obstruction | REDUCED | A:asm-g0-lowerbound: advective, about 2–9 at R = 200 (frozen model; box-length tension). An artifact of the speed-1 kernel. |
| F3 | **ū₀ in the exterior operator (L♯, Λ♯)** | OPEN | [(asm-epsk-perturb2 REJECTED a second time, 0 deliverable)] A:asm-oseendtn. The algebra is accepted. E1: ε_k as defined is k-independent (it needs a resolvent-based perturbative definition). E2: c♯₀ = 0, so k = 0 must come from the steady Oseen block. δΛ and the L²→sup transfer are MISSING. The re-queued asm-epsk-perturb2 has not been delivered. |
| F4 | k ∈ {0, ±1} joint exterior coupling | OPEN | [(REDUCED, awaiting)] A:asm-k0-cylinder. v2, A:asm-k0pm1-joint (awaiting): Thm V sup\|u₀\| ≤ 48.35·sup W²\|g\|; E_n0 finite on X₀⊕a₀^∞; enlarging R NEGATIVE (C_D~√R); DECIDED route: k=0 DtN rows, coupling inside the certified inverse. MISSING: trace-correction velocity, C^α part, inhomogeneous k=0 DtN row constant, η₀ₙ (needs a₁, b̄₁ from x̄). |
| F5 | Near-boundary ω and ∂_rω rows | REDUCED | A:asm-near-omega-rows: Fourier flux rows (95.7·G at k = 0, m = 0). k≠0 values are indicative. The forward DtN must adopt flux rows including (u_rω)^_m. |
| F6 | DtN accretivity (H1 of the tail) | REDUCED | N:dtn-accretivity-H1 (exact DtN). Open: whether the omann rows equal the exact DtN, and the d_R enclosure (about 0.6 shifts k₀ by 1.5–2). |
| F7 | Exterior kernels, k ≥ 1 decay | REDUCED | N:exterior-kernels, N:ext-weighted-green (double precision; needs interval arithmetic). C_U and C_ω are not computed. The FD wall-row check (ψ = ∂_nψ = 0) is UNCHECKED. |
| F8 | Oseen-wake perturbation route (H_ext) | DEAD | N:oseen-CO, N:ext-budget. |
| F9 | M1 steady Oseen Fredholm in isotropic X | OPEN | N:m1-steady-oseen-fredholm (E1: K is not compact into flux-Y; an anisotropic Y is needed; E2: a log is lost). Not needed for truncated-model existence. |
| F10 | Lemma O0 (k = 0, W²-flux → W¹) | DEAD | N:k0-oseen-flux (a full power of W is lost). Superseded by E4. |

## G. Tail and Schur closure

| # | Item | Status | Pointer |
|---|---|---|---|
| G1 | Product-of-norms Schur (θ = abcd, global α₁) | DEAD | N:coupled-beta, N:schur-timecut, N:ff5-bcoupling, N:alpha1-theory, A:asm-schur §2. |
| G2 | Block-inverse bound with the band g_B | CLOSED | [(algebra)] A:asm-schur, A:asm-schur-fix-table (g_B* = 0.169/0.96/2.55/4.45 at k₀ = 36/48/72/100), A:asm-schur-e-norm (§10.2 path, superseded on R-b). |
| G3 | Joint 𝒟 bound (Q_t–Q_sp coupling) | CLOSED | [(logic)] A:asm-tail-joint (d_Q), A:asm-schur-d-coupled (d_S). d = min. Unsplit G = G_s (A:asm-G-reconcile). |
| G4 | H4 on the exterior domain (k_min) | OPEN | A:asm-h4-exterior. The unweighted version fails (κ ≈ 2540). The weighted κ_w needs M ≥ 78–151 at A ≈ 5000. Open: transfer to the mapped φ-projection, the Ω̄ θ-coupling line, and the ψ boundary sign. |
| G5 | Plan k₀ = 72, M ≥ max(44, M_H4) | REDUCED | A:asm-kzero-replan. Robust only if g_B ≲ 0.2. Near θ → 1 the cap collapses like 1/(1−θ)². |
| G6 | E_ts (H¹ tail → sup-W³ P) | DEAD | [as posed] A:asm-tailjoint-L2toP: θ = E_ts·E_st·… is ill-posed. The remedy is a loop in L²_V/H¹_V with a mixed NK norm. That mixed norm is not shown (caveat 1). |
| G7 | Tail lemma (Lemma 1) with wall term | REDUCED | N:wall-term-energy (velocity form, Y_v = 13.53), N:wall-term-vorticity (hybrid; outer terms deferred to (B)), N:tail-sharp-t1 (Lemma 3 is a sketch). The ν = 0.02 vs 0.04 convention is unresolved in the ROUTE docs. |
| G8 | Numbers g_B, a⁽⁰⁾, b, c, G_h, k_min, C_∞, t_B, the core inverses (about 130 harmonics) | OPEN | All indicative or missing (A:asm-kzero-replan, N:g9-band-schur, N:cut-coupling-norms). Use ONE δ₀ definition, ccn (1.4). |
| G9 | LU corner identity under pivoting | REDUCED | N:schur-timecut (1), N:corner-extension (pivoted formula; α_k > 0 for all k ≥ 1). |

## H. Invertibility, border, Fredholm

| # | Item | Status | Pointer |
|---|---|---|---|
| H1 | Phase row necessary; square border (Ω, D) × (phase, F_D); fixRe square | CLOSED | A:asm-norm-convention (Prop 3, fixRe flag resolved), A:asm-fredholm-h1. |
| H2 | A injective | REDUCED | A:asm-injectivity (Lemma 1: exact left inverse; Lemma 2 in the "⇐" direction only). Q1: report the finite-block Z₀ separately. Q2: tail onto via Lax–Milgram in the tail's own H¹ norm (OPEN). Q3: block-triangular structure of the nk_/ccert_ A (UNCHECKED). |
| H3 | H1 (index 0) | REDUCED | A:asm-fredholm-h1: a-posteriori, from an isomorphism L_ref: X → Y. That equals N5.7 in R1 plus V-a (§E) together with Q2. Every Ŵ/Ŵ² number is inadmissible for it. |
| H4 | Near-kernel 5.07e-8 (R7) | REDUCED | A:asm_r7_gauge_rows: not a weakly fixed gauge (σ ≥ 0.0188 on G_k). The vector is unidentified. Equilibrate first. Raw σ are not NK quantities. |
| H5 | 1/\|λ_amp\| conditioning | REDUCED | A:asm_r7_amp_budget: ‖A‖ ≥ (1−Z₀)/\|λ_amp\|. λ_amp is estimated, and ‖P_amp‖ (non-normality) is unknown. |
| H6 | Near-orbit bordered inverse | CLOSED | [(lemma)] N:near-orbit-border (N0/(1 − N0·ε)). Its R′ is about as hard as a verified bordered inverse. |
| H7 | Floquet ↔ Fourier multiplicity equivalence (simple multiplier) | OPEN | [(not needed for existence)] N:phase-border, N:phase-border-fix. |

## I. Final assembly (NK lemma and harness)

| # | Item | Status | Pointer |
|---|---|---|---|
| I1 | NK lemma (centred Lip, injectivity hypothesis) | CLOSED | A:asm-nk-lemma (ACCEPTED). |
| I2 | Harness | REDUCED | asm_nk_check3.py (A:asm-harness-v3-z2direct). OPEN defect: no sign/range validation (Z₀ < 0 or Z2_direct < 0 print VERIFIED), and Z₂ = 0 is not handled. It needs a new asm_ file. MISSING-field rejection is untested (A:asm-inputs-real-skeleton). |
| I3 | asm_nk_inputs_real.json | REDUCED | A skeleton only. Every numeric field is MISSING. The indicative JSON Ω̄ = 0.9016 is D = 1-based and wrong. |
| I4 | Interval re-evaluation of every float constant (K0F quadrature, MPRIME, DTNM1 (b), EWG, FFA2) | OPEN | [(final pass)] Flagged by several referees. Guard the overflow in asm_dtnm1_consts.barriers. |

## J. Regularity and what the theorem says

| # | Item | Status | Pointer |
|---|---|---|---|
| J1 | T2: NK zero → classical smooth periodic NS solution (no-slip, u → e₁, S-symmetry, Wiener-ℓ¹ time continuity, interior bootstrap, DtN uniqueness in the weighted periodic Oseen class, St = Ω/π) | OPEN | A:asm-t2-regularity (REJECTED, no deliverable). Nobody has started it. |
| J2 | Truncated (exact-DtN) vs full exterior problem | REDUCED | M§84 G2, N:m1-steady-oseen-fredholm §6 (exact DtN makes M1 unnecessary). The statement about the full problem still needs J1 and D3_EXTERIOR/GALDI_B. |

---

## Counts (by ledger row; v3, recounted by grep on the normalised status column)
Status vocabulary is now exactly CLOSED / REDUCED / OPEN / DEAD (DEAD = old [NEG]/NEGATIVE). Old qualifiers ("as design", "awaiting", "retracted", "PROVED (…)") moved verbatim into the pointer column in [brackets]. v2 "PROVED (awaiting)" rows and PROVED rows with a named OPEN residue (L1.1, L1.2, L1.5, L2.11, L2.13, L2.14, L2.20, L2.27) are REDUCED, not CLOSED.
Command (per status t): grep -c -E "^\| [A-O][0-9.]+ \| .* \| t \| " ASM_LEDGER.md

| Section | CLOSED | REDUCED | OPEN | DEAD | rows |
|---|---|---|---|---|---|
| A–J (original ledger) | 29 | 31 | 21 | 10 | 91 |
| L1–L2 (v2) | 14 | 8 | 11 | 7 | 40 |
| M (user caveats, v3) | 0 | 0 | 8 | 0 | 8 |
| N (MIDDLE_LOG, v3) | 3 | 9 | 3 | 1 | 16 |
| O (OVERNIGHT_REPORT, v3) | 0 | 1 | 2 | 0 | 3 |
| **Total** | **46** | **49** | **45** | **18** | **158** |

Note on the round-2 referee ERROR 1: for §A–J the v1 figures 29/31/21/10 DO reproduce once rows are split on unescaped "|" only (escaped "\|" inside cells broke the earlier column cut). What was wrong was the non-uniform vocabulary, now fixed.
Blocking OPEN clusters: B1/B2 (no center), D3 (j = 0 flux monomial), E6/F3/F4 (wake coupling), G4 (H4), and now M1–M7 (the wake-group proof A1–A3 has no rigorous constant; threshold R₀ > 75 only under the provisional C_T ≤ 2.1).
(Counts are bookkeeping, not a measure of distance to a proof.)

## K. The user's program for the exterior (labelled UA1–UA3 to avoid a clash with rows A1–A3 above and with the "A2/A3" of M§85)

This section adds no new rows. It regroups existing rows under the user's three-step plan, and adds one arithmetic consequence (K3).

**The unifying [NEG] fact.** Rows E1, E2, E3, F9, F10, D3 and C11 (psi-row-norm), together with the circular Lemma D energy form (D7), are one obstruction seen from seven angles: every isotropic or capped RADIAL weight fails on the k = 0 wake. Each redesign so far (W³→W, E1, Ŵ-cap, R1, R-b, flux-Y) produced a new [NEG]. UA2 is the first redesign that is different in kind (anisotropic), so none of those rows refutes it. None of them supports it quantitatively either.

**K1 = UA1: exterior as an unknown, with operator L♯₀ (ū₀·∇ inside), bordered by Q − D − Φ_nl(R) = 0.**
- Existing: F3 (algebra of P_ee, Λ♯ and the Schur update, accepted as algebra only), with ‖(L♯_k)⁻¹‖_{L²} ≤ 1/(c♯_k − ε_k) and 1/c♯₁ = 176. psi-row-norm [NEG] already says "the exterior must be an unknown", so UA1 is the forced direction.
- Blocking: F3-E2 gives c♯₀ = 0, so the k = 0 block has no L² coercivity at all. The k = 0 invertibility must come from UA2, not from energy. ε_k is mis-specified (F3-E1). E5 (C_D, e₀) was derived for the free operator, and K0CYL states "L♯₀ not covered", so both must be redone.
- Index bookkeeping: one scalar unknown (D) plus one scalar row (momentum). The border stays square (H1). Theorem F (I1/H3) applies unchanged once L♯₀ is Fredholm of index 0 in the UA2 pair.
- Status: OPEN. The algebra is ready; the analysis is MISSING.

**K2 = UA2: an anisotropic Farwig pair, so that O0 (F10) and M1 compactness (F9) hold.**
- Target shape (not proved anywhere in /root/cyl): η^α_β(x) = (1+|x|)^α (1+s(x))^β with s = |x| − x₁, and velocity in sup η^{1/2}_{1/2}|u| to match the 2D Oseen tensor, |E₀| ~ (|x|(1+s))^{−1/2}. Needed: one convolution lemma, η^{−1/2}_{−1/2} * η^{−a}_{−b} ≲ η^{−1/2}_{−1/2}, and a gradient analogue. The referee's repair triple (b + g ≥ d, d > 1/2; N:k0-oseen-flux) is UNCHECKED.
- Compactness (F9-E1): the failure there is that W|w₁| does not decay along the axis s = 0. So in UA2 the Y→X slack must be taken in the |x| exponent, not in s. ARGUED, not proved.
- Cost: the accepted k = 0 constants (E4: 2320, 1234.4, C_u) are isotropic-W constants. They survive only away from the wake sector. The wake-sector constants are new work.
- Status: OPEN. This is the first thing to prove, because it decides whether E6, F4, F9, F10 and D3 are solvable at all.

**K3 = UA3: δ_P ≈ R^{−1/2} for the mean-flow wake.**
- Existing: only heuristic wake scaling (C11 flux-residual "(0,0) tail O(R^{−1/2}) ≈ 0.1C at R = 100"; corner-extension "δ_P against 1e4 constants"; D3_EXTERIOR). There is no proof and no constant.
- NEW arithmetic (verified by hand): suppose δ_P ~ R^{−1/2} multiplies the current k = 0 exterior constants. With C_ΦC_tot ≈ 1.23e3 (E4, PROVED), δ_P·C < 1 needs R > 1.5e6. With e₀ (E5) the threshold is **never satisfied**: e₀ is not a fixed constant but grows like √R (C_D ~ √R is proved in E5/F4, e₀ ≈ 4.95e6 at R = 200), so δ_P·e₀ ~ R^{−1/2}·√R = O(1) with a constant ≫ 1 for every R. (v3 correction: the earlier "R > 2.5e13" treated e₀ as R-independent and is withdrawn.) The C_ΦC_tot threshold R > 1.5e6 is also infeasible, since the far field is certified only at R ~ 1e2.
- Consequence: UA3 is useful only INSIDE UA1. The wake flux must be an unknown bordered by the momentum row, so that δ_P multiplies an O(1) border entry and not e₀. The order of attack is **UA2 → UA1 → UA3**. UA3 alone, even proved, closes nothing.

**Risk (the user's point, confirmed by the record).** UA2 is unrefuted and also entirely unverified. If UA2's convolution lemma fails in 2D (the Stokes paradox makes 2D exponents borderline, d > 1/2 at the edge), then the k = 0 exterior has no known route left, and J2 (the exact-DtN truncated problem) becomes the theorem's ceiling.

## What is NOT in this ledger
- (v3) MIDDLE_LOG.md and OVERNIGHT_REPORT.md are now folded in as §N and §O (grouped rows, not one row per item). scomm_/k0x_/cuom_ files outside MIDDLE_LOG are still not read.
- Worker items still awaiting a referee (asm-k0-cylinder, asm-r1-adopt) are marked "awaiting" and must not be cited as accepted.

---

## L. v2 update (2026-09-25 ~12:10, asm-ledger round 2). Pure bookkeeping; nothing run.

(v3: status column below normalised to CLOSED/REDUCED/OPEN/DEAD; the original mark is kept in [brackets] in the pointer column; the "Counts v2" line at the end of §L3 is superseded by the Counts table.) Marking here originally used the user's three states: PROVED / OPEN / NEGATIVE. "(awaiting)" = worker claim, no referee line yet; do not cite as accepted.

### L1. New assembly rows (ASSEMBLY_LOG after v1)
| # | Leaf | Mark | Pointer / content |
|---|---|---|---|
| L1.1 | k=0 velocity compatibility: in Fix(S) circulation, θ-mean ψ₀, wall constant vanish; conditions = moments β_n (n≥1); ω\|Γ=0 in P_ee = operator Λ₀ assumes | REDUCED | [PROVED (awaiting)] A:asm-k0-compat. Fix: use v_E=∇⊥G_E^Dω in P_ee, not whole-plane BS (ASM_OSEENDTN). |
| L1.2 | k=0 moment row n≥2 bounded on sup W\|ω₀\| (6.35·e, n=2, R=200) | REDUCED | [PROVED (awaiting)] A:asm-k0-compat |
| L1.3 | k=0 moment row n=1 bounded on X₀ | DEAD | [(unbounded, log) (awaiting)] A:asm-k0-compat. Remedy OPEN: adjoint duality (C_ζ MISSING) or bordered scalar unknown. |
| L1.4 | Capped-data counterexample: \|u₀(0)\| ≥ 0.0233·ln((1+N)/(1+R)) − 0.4524 with sup Ŵ_h²\|g\| = 1 | DEAD | [for capped data (awaiting)] A:asm-k0-capped-cex-redo; closes rigor gaps (a)-(c) of the rejected asm-k0-capped-cex. |
| L1.5 | Thm V: sup\|u₀\| ≤ 48.35 sup W²\|g\| (uncapped, whole plane) | REDUCED | [PROVED (awaiting)] A:asm-k0pm1-joint; consistent with L1.4. CAVEATS (referee asm-k0pm1-joint): E_n0 finiteness NOT proved (velocity of the Lemma-C trace correction h missing; read "PROVED modulo h-velocity and b̄₁"); possible Y₁-weight mismatch (Ŵ³V vs X₀ weight W), addressed by the later weight-split claim (awaiting referee). |
| L1.6 | R-b option (a) (W on e, a₀) | DEAD | [(awaiting)] A:asm-rbw-optA. Lip side finite (C_I[W,W²] ≤ 140), but a₀ undeliverable ⇒ ‖A‖=∞. |
| L1.7 | R-b option (b) (Ŵ/(1+ln)) | DEAD | [(awaiting)] A:asm-rbw-optB. Ĉ_I ≤ 6.955/6.981, j≠0 L_ext 0.090/1.40 PROVED; j=0 fails by r^{1/2}. |
| L1.8 | u₀ slice-mean / Lamb re-gauge split | OPEN | [(awaiting; gap now ln r on D₁)] A:asm-u0-split2. CAVEATS (referee): Lip ≤ 4 covers ONLY the sup part of Y₀ = C^α_W; the Hölder part is unbounded by A₁,A₂,D₁,D₂ (needs second derivatives); worker's own estimate is D₁ = ∞, so the row risks being vacuous; "gap ln r" is ESTIMATED. Later: full C^α Lip ≤ 4.63 claimed with H₁,H₂ rows (awaiting), D₁ ln r still open; only live fix is the Y0R wake-scale Hölder row. |
| L1.9 | e Hölder constant [ω₀]_{C^α} | OPEN | A:asm-om0-holder REJECTED (no deliverable); referee recipe recorded there. |
| L1.10 | ε_k (resolvent-based), R(k) table k=1..4, L²→sup transfer | OPEN | A:asm-epsk-perturb, -perturb2 both REJECTED. |
| L1.11 | K0CAP §2 as operator bound (explicit G in \|y\|≥R) | OPEN | [→ largely answered by L1.4 (awaiting)] A:asm-k0cap-opbound REJECTED; L1.4 builds g_N. |
| L1.12 | A_GROUP_PROOF (similarity/Hermite wake group A1-A3) | OPEN | [(REJECTED, repairable)] Verified: A3 flux table, L=∂²+(η/2)∂+½, C_B=4.686. Blocking: exact M has nonlocal ∂_τ term; exp-Gronwall invalid for κ=1.70>1; Theorem A inconsistent with A1. |
| L1.13 | L_ext mismatch 24.57 vs 130.8/366.9 (D8) | OPEN | A:asm-r1-adopt. A:asm-r1-patch propagated it into K0CYL: e₀‖E₀ₙ‖ = 130.8(1+C_D)a₁ ≈ 5.25e5 a₁ (R=200), 7.34e5 a₁ (R=50) under R-b, vs 9.9e4 a₁ uncapped. The j≠0 Y0 factor was corrected to 2(1+r)^{-1} ≤ 1, tight at r=1. Weight choice still open. SUPERSEDED in substance by A:asm-kneq0-weight-decision: 24.57 is inadmissible (Lip = ∞ uncapped); consistent-norm bound L_ext ≤ 49.13ā₁ (R=200) / 194.2ā₁ (R=50) (awaiting referee); θ₀ₙ ≫ 1 unchanged. |

### L2. NIGHT_LOG entries missing from v1 (folded in)
| # | Leaf | Mark | Pointer |
|---|---|---|---|
| L2.1 | Coupled certificate ccert k0=4 | DEAD | [as delivered (no certificate); J consistent 6e-8] N:coupled-cert (REJECTED) |
| L2.2 | Radii-polynomial arithmetic, residual target ≲5.6e-7 (old norms) | CLOSED | [PROVED (arithmetic)] N:nk-assembly; numeric inputs OPEN (= B1/B2) |
| L2.3 | FD gradient norm factor 1+21.3 | OPEN | [(FD-only, heuristic)] N:grad-norm |
| L2.4 | spec_ vs spec2_ discrepancy = φ-underresolution, no formula bug | CLOSED | [PROVED (numerical, interior rows)] N:spec-crosscheck; wall/outer/drag rows unchecked |
| L2.5 | Laptop bundle | OPEN | [not built] N:laptop-bundle |
| L2.6 | First-order block recursion about the mean flow | DEAD | [(k1~90-100, worse than Lemma 1)] N:block-recursion-bound; wall-term gap (a) |
| L2.7 | spec_core rows MMS | CLOSED | [PROVED (numerical, round-off); N=16 floor 8e-6 unexplained] N:spec-rows-mms |
| L2.8 | Weighted tail lemma (capped V) | OPEN | [(indicative numbers; unsigned wall term)] N:weighted-tail-lemma |
| L2.9 | Lemma P (ε_ψ), C_ψ=3.093 | CLOSED | [PROVED] N:ff2-epspsi; row-scaling caveat |
| L2.10 | Theorem T (tail norm, r₊) | CLOSED | [PROVED ; G_s=2.84 inconsistent (use C2/C3)] N:ff4-tailnorm |
| L2.11 | Lemma A (FFA) + fix | REDUCED | [PROVED except outer layer at \|y\|=R (needs D-ext, OPEN); a1,b1,d1 at Re=50 MISSING] N:ff3-lemmaA, N:ff3-lemmaA-fix |
| L2.12 | Numerical-range block bound c_k | CLOSED | [PROVED conditional on H1 (DtN accretivity = F6)] N:blockrec-bound |
| L2.13 | Far-wake threshold M≈11-13 | REDUCED | [PROVED modulo wall-flux term (OPEN); numbers [I]] N:farwake-threshold |
| L2.14 | γ_k in code = exact Oseen symbol | REDUCED | [PROVED (doc typo only); M1 expansion error needs Olver bound (OPEN)] N:gammak-bc-check |
| L2.15 | k=0 Λ mismatch removable by linear ψ solve | CLOSED | [PROVED (structural); correction sizes estimated; worker's 53.19 not reproduced (referee 122.11)] N:k0-dtn-mismatch-analysis |
| L2.16 | Hopf-rescaled NK: exact identity, transversality = invertibility | CLOSED | [PROVED] N:hopf-rescaled-nk |
| L2.17 | Ring map φ tails | OPEN | [(strip bound not rigorous; a=0.975 misses budget)] N:ring-map-phi |
| L2.18 | τ_R not needed on §9.1 route; τ_R ≤ 0.628N₃ / 26.9N₁ | CLOSED | [PROVED conditional on WBS constants] N:dtn-trace-tauR |
| L2.19 | ∫ω₀ ≡ 0 on Fix(S) (mass split trivial) | CLOSED | [PROVED] N:k0-mass-split |
| L2.20 | Y-norm convention (i) for ff3; η_in | REDUCED | [PROVED bookkeeping; b_in in this norm OPEN (sketch says ≳1e5 ⇒ likely NEGATIVE)] N:ff3-ynorm-fix (links E8) |
| L2.21 | Stokes pressure ‖∇p_S‖ ≤ 1.29‖Av‖+2.19‖∇v‖; \|m\|=1,2 nonexistence | CLOSED | [PROVED (floats, need outward rounding)] N:ff6-stokes-pressure |
| L2.22 | Linearising far field about e1 (D3 tail) | DEAD | [(η_k≫1; needs R~4e5)] N:wake-decay-constants |
| L2.23 | Anisotropic weight P=(1+r)^{1/2}(1+s): W≤P≤W², submultiplicative, \|∇log P\|≤3/2 | CLOSED | [PROVED (weight facts)] N:k0-exterior-structural-fix — first concrete piece of UA2 (K2) |
| L2.24 | Smooth-cut commutator Lemma C, δ0 closed form | CLOSED | [PROVED] N:smooth-cut-commutator |
| L2.25 | Lip with sup W²\|∇ω\| in X (variant a) | CLOSED | [PROVED (monomials)] N:lipschitz-X-with-gradomega |
| L2.26 | Far field linearised about e1+wake: k≥1 R~400-1200 | OPEN | [[E]; k=0 needs R~100(0.39b₀)² (worse)] N:wake-linearized-farfield |
| L2.27 | FD wall/ψ rows vs exact: ψ-flux condition (R∂_r+\|m\|)ψ = R^{\|m\|}∫ρ^{1-\|m\|}ω^ext; omann uses Laplace DtN for k≥1 | REDUCED | [PROVED ; MODEL defect in omann (OPEN fix)] N:fd-rows-vs-exact; same moment structure as L1.1 |

### L3. Headline after v2
1. No certified center (B1, B2) — unchanged.
2. ‖A‖ finite: every radial-weight option on R-b is now NEGATIVE (L1.6, L1.7, plus E1-E3). Lamb re-gauge split (L1.8) is NOT a clean live candidate: its Lip ≤ 4 is sup-part only (Hölder part unbounded) and D₁ = ∞ is expected; it survives only if the Y0R wake-scale Hölder row delivers D₁. Remaining candidates: that conditional Lamb+Y0R route and anisotropic weights (UA2; L2.23 gives the weight facts only). Plus the n=1 moment row (L1.3) must be bordered.
3. Wake coupling: k∈{0,±1} must be solved jointly inside the certified inverse (F4 route decided, awaiting); ε_k still undelivered (L1.10).
4. Tail/Schur, T2 regularity (J1), e-Hölder (L1.9): unchanged OPEN.
MORNING_RUNS: still no APPROVED entry (checked 12:05). This revision adds none.
Counts v2 (§L, 40 leaves): 22 PROVED (many conditional or awaiting referee), 10 OPEN, 7 NEGATIVE, 1 not-built (L2.5). §A-J counts unchanged from v1 except D3, E5, F3, F4 status text.

---

## M. v3 (asm-ledger-fix): the user's live caveats, as OPEN rows (2026-09-25). Pure bookkeeping; nothing run.

Source for all M rows: A_GROUP_PROOF.md "Still open" (l.148–152), referee 2 (A:"A2 energy repair — ACCEPTED_WITH_CAVEATS", ASSEMBLY_LOG ~l.1368), and A:A_GROUP_PROOF REJECTED (ASSEMBLY_LOG l.1359). Constants refer to the Hermite/OU wake-group proof (A1–A3), with ε(τ) = A e^{−τ/2} and T g = G g − G′∫_{−∞}^η g.

| # | Item | Status | Pointer / residual content |
|---|---|---|---|
| M1 | ‖T‖_H and C_T = ‖(−L̃)^{1/2}T(−L̃)^{−1/2}‖ rigorous | OPEN | A_GROUP_PROOF l.122–125, l.149. Galerkin (Hermite N = 20/30/40) gives 2.0004 / 2.0359; referee recompute 1.99987 / 2.0353. These are LOWER bounds only (a Galerkin section of the operator norm), and the coupling into neglected high Hermite modes is not shown small. Provisional margin C_T ≤ 2.1 ⇒ threshold R₀ > (2A·2.1)² ≈ 75 (hand check: A = √70.7/(2·2.0359) ≈ 2.065, A² ≈ 4.26 matches A_GROUP_PROOF l.91; (2·2.065·2.1)² = 75.2). Γ(R₀) must be re-evaluated with ‖T‖, C_T upper bounds. Fix: analytic ‖T‖ = 2 (conjectured exact) and an analytic C_T, or interval Galerkin plus a rigorous tail bound for the off-diagonal Hermite coupling. |
| M2 | V′ boundary condition: ∫_{−∞}^η versus symmetry at η = 0 | OPEN | A_GROUP_PROOF l.33, l.40, l.150. V′ and M are written with ∫_{−∞}^η (V → 0 as y → −∞); the Fix(S) reflection instead pins the odd/even part at η = 0. The two choices differ by a constant-in-η term that changes T, the flux mode ∫(1−2εG)f and hence the A1 border. Must be fixed ONE way, consistently with the border scalar s (M5) and with Π₀h ≡ 0. |
| M3 | Forcing-term constant in Gronwall ("+ the analogous forcing term") | OPEN | A_GROUP_PROOF l.136, l.151. Only the homogeneous factor Γ(R₀) is stated. The wake forcing is Gaussian-localised (l.75), but no constant is given, and the algebraic off-wake part is deferred to step 6. |
| M4 | ε_ell (elliptic correction norm, A2 step 5) | OPEN | A_GROUP_PROOF l.9, l.69, l.79; A:A_GROUP_PROOF (l.1359). ε_ell ≤ Γ(R₀)(C₁ν/R₀ + C₂A/√R₀), "< 0.3 at R₀ = 200" is an estimate; C₂ (pressure moment) is not rigorous. |
| M5 | Border scalar s (A1 Schur scalar s = 1 − ℓ(L_int⁻¹ b)) | OPEN | A_GROUP_PROOF l.10, l.14, l.80. Needs an interval enclosure, which needs x̄ (so it inherits B1/B2). \|s\| enters ‖L₀⁻¹‖ as 1/\|s\|. |
| M6 | Ring trace constant C_tr ≤ 1 | OPEN | A_GROUP_PROOF l.11, l.72. Asserted in the X norm, not proved. |
| M7 | Rigorous Φ_nl(R) (momentum-border flux Q − D − Φ_nl(R) = 0) | OPEN | A_GROUP_PROOF l.20–25, l.80; N:(NIGHT_LOG l.308); §K1; OVERNIGHT_REPORT §4A. Only Φ_nl ≲ A₁²√(νR) with an indicative exponential decay (length ≈ 91, referee item 7 "indicative only"). An interval enclosure needs x̄. |
| M8 | Name clash: "C_T" | OPEN | [bookkeeping] MIDDLE_LOG l.1387 (mid-asm7-R2-patch) uses C_T for a Lamb/velocity-flux ψ-row constant (MISSING); MIDDLE_LOG l.829 uses C_T as an existence-only constant. Neither is the M1 C_T. Rename before citing. |

## N. MIDDLE_LOG.md folded in (third stream, mid_ prefix). Status from the referee header where one exists.

| # | Item | Status | Pointer |
|---|---|---|---|
| N1 | Lemma 1 (tail) chain: time-derivative, Hilbert, fix, inputs, C3 propagation, H-tail | REDUCED | [ACCEPTED_WITH_CAVEATS] mid-lemma1-t (l.40), -hilbert (l.237), -fix (l.277), -inputs (l.801), -c3-propagate (l.807), mid-htail-proof (l.1166; float checks). Numeric inputs (G_s, μ0, κ_W) are guesses. |
| N2 | Coercivity / Schur (Theorem J, HW, band threshold) | REDUCED | [ACCEPTED_WITH_CAVEATS] mid-coercive (l.88), mid-coer-schur (l.449), mid-hw-full (l.1075: all numeric inputs are guesses; adjoint B* open), mid-tb-mweight/-theta/-scalar (l.1031–1061). |
| N3 | Coercivity in the ASM norm: annulus | REDUCED | [annulus ACCEPTED; exterior and mixed-W NOT] mid-coer-asm-norm (l.413–425), mid-coern-crossterms (l.993), mid-coern-exterior-far (l.1006), mid-coern-EtsEst (l.1023). |
| N4 | mid-coerx-norm-glue Lemma G (‖𝒟_k⁻¹‖_{H⁻¹→H¹}) | DEAD | [REJECTED; §1(a)-(c), §2 salvageable] l.915. Invalidates the c_k input of mid-coerx-cross-k-schur (l.950, ERROR 3). |
| N5 | Norm transfer (P norm, Hilbert-P, exterior c) | REDUCED | [ACCEPTED_WITH_CAVEATS] mid-normtransfer (l.547), mid-nt-pnorm-ratify, -hilbertP, -exterior-c (l.1156–1232). Gram-dual P norm realises V′_P with Bessel constant 1 (l.755). |
| N6 | DtN transfer / bound / converse | REDUCED | [ACCEPTED_WITH_CAVEATS] mid-dtn-transfer (l.325, l.772), mid-dtn-bound (l.855: α_k, K_k table, C_η = 24916/3465 exact), mid-t3-converse-infinite (l.819). |
| N7 | Uniform-flow steady Oseen T0: ‖T0⁻¹‖_{D0′→D0} = 1/ν exactly; exterior log-Hardy constant 4 | CLOSED | [ACCEPTED_WITH_CAVEATS; uniqueness cited to Galdi Ch. VII, theorem number unchecked] mid-k0-oseen-exterior (l.926). Budget 25 at ν = 0.04. |
| N8 | Full-U0 steady inverse (k = 0 wake) | OPEN | [conjecture: log-unbounded D0′→D0] mid-k0-oseen-exterior (l.474–477, "item NOT closed"). Same obstruction family as §K / D3. |
| N9 | k = 0 counterexample (sup W\|ω\| ≤ 1, b₀ < ∞; carry a₀ in X) | CLOSED | [ACCEPTED] mid-cbs-k0 (l.900). |
| N10 | Lemma A two-layer form sup\|u\| ≤ 2a₁d₁K(2,R0) + a₁²(K_Γ(R0)+K_Γ(R)); Z0 factor 2 | REDUCED | [ACCEPTED_WITH_CAVEATS; double precision, not interval] mid-lemmaA-geom (l.1325–1336), l.1377–1378; mid-lemA-interval (l.1391, awaiting). K(2,25) = 0.9067, K_Γ(25) = 2.683. |
| N11 | Cylinder correction at the adopted R = 25 | REDUCED | [ACCEPTED_WITH_CAVEATS] mid-k0-cylcorr (l.1358): C_B = 18.10, C_H = 5.10 at R = 25; C_ΦC_tot(25) = 1242.15 (mid-cylcorr-R25 l.1413, awaiting), NOT 1234.4 (that is R = 200; affects E4 citations). |
| N12 | k = 0 gradient bound C2 = 126.75 / 110.65 / 81.57 (r0 = 0.5/1/100) | CLOSED | [ACCEPTED_WITH_CAVEATS] mid-k0-gradout (l.1297), mid-k0grad-fix (l.1471; float grid 23.3/21.8/20.2 is a sanity check only). |
| N13 | Vorticity trace (Lemmas D, E) and k = 0 F-norm | REDUCED | [ACCEPTED_WITH_CAVEATS] mid-vort-trace (l.1396), mid-k0-Fnorm (l.1441). |
| N14 | Exterior Debye norm (N1, N2) | REDUCED | [ACCEPTED_WITH_CAVEATS; ρ_θ formula ERROR found; 9.0e-7 conditional] mid-ext-debye-norm (l.1232), mid-ext-debye-fix (ACCEPTED). |
| N15 | d_ξ at the operating point (Chebyshev tail) | OPEN | [partial: D0/D1/D2 accepted] mid-dxi-tail (l.1095). |
| N16 | MIDDLE_LOG items with no referee line yet | OPEN | [awaiting] mid-T2-regularity (l.1349), mid-asm7-R2-patch (l.1375), mid-k0-budget (l.1383), mid-cylcorr-R25/-cap/-grad/-kne0 (l.1412–1432), mid-vtrace-mono (l.1436), mid-etacoup-m1 (l.1458), mid-vtrace-Pnorm (l.1465), mid-vtrace-Bmirror (l.1475), mid-k0F-harmonics (l.1484). Do not cite. |

## O. OVERNIGHT_REPORT.md folded in

Most of OVERNIGHT_REPORT §1–§4 maps to existing rows (B1, B2, B3, B4, B6, B7, F6, F7, F8, F9, F10, G1, G7, H6, I4, J1, K1, L2.9, L2.21). New rows only:

| # | Item | Status | Pointer |
|---|---|---|---|
| O1 | One ν convention (0.02 vs 0.04) across ROUTE docs and constants | OPEN | [bookkeeping] OVERNIGHT_REPORT §4D; G7. |
| O2 | Ω̄ reconciliation: FD 0.382 (St 0.1217) vs ASSEMBLY 0.451 | OPEN | [bookkeeping] OVERNIGHT_REPORT §3 table; joins C8 and I3 (0.9016 is D = 1-based). |
| O3 | Residual target 5.6e-7 (‖A‖ ~ 150, old norms) vs working 1e-9 | REDUCED | OVERNIGHT_REPORT §2; supersedes nothing: B3's 1e-9 governs under Ŵ/R1. |
