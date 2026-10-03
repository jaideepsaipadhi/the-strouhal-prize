# 02 — Leaf ledger (master table, 2026-09-26)

Legend. "x̄?" = yes means the leaf needs x̄ (or its sups) before it can close.
Source abbreviations: ASM = ASM_THEOREM, AGP = A_GROUP_PROOF, AR4 = A_ROUND4, LIP = LIP_K0_RESOLUTION, BR = B_REDUCTION, A1 = A1A2A4B3.

| leaf | content | status | x̄? | source | Re = 65 impact |
|---|---|---|---|---|---|
| N0 | NK theorem | PROVED | – | ASM §3 | none |
| N4 | Lip(DF) ≤ 1 in X/Y | PROVED | – | ASM §10.3 | none (ν-free) |
| N4-k0x | ω₀∇⊥ψ₀ in the EXTERIOR (x > R₀) | DISSOLVED: finite Lip with factor R₀^{-1/2} in the group-A norm (LIP, 14:35, supersedes ASM §12, 12:42; referee 9 ACCEPTED_WITH_NOTES) | – | LIP | C_M is ν-free |
| N4-k0i | j=0,k=0 monomial, INTERIOR (r ≤ 100) | PROVED finite: coefficient κ₁₀₀ = 142.48 (06). No longer blocking; costs a 6× tighter residual (≈1.7e-10) | – | 06 | none (geometric) |
| N4-k0a | k=0 quadratic term for r>100 outside the far wake (also T2 §3.4(c)) | ROUTE ACCEPTED (07): velocity form with momentum-flux data; quadratic Lip ≤ 2 PROVED; c_E ≤ 8.40 COMPUTED-RIGOROUS (07 §7); Lemma C PROVED on paper, C_c ≤ 266.5 (07 §8; 24× loose, float ≈ 11); c₀ ≤ 0.20 COMPUTED-RIGOROUS (§9); whole-plane convolution ≤ 2.49e3 RIGOROUS; exterior Dirichlet/interface correction MISSING (x̄-free) | C1,C2 no; C3 yes | 07 | DtN-k0 leaf must be posed in velocity form |
| T3 | decay given x ∈ X | PROVED | – | ASM §9.4 | none |
| T4 | Fix(S) | PROVED | – | ASM §9.4 | none |
| T2 | regularity: time continuity, C^∞ bootstrap, exterior uniqueness, St normalisation | PROVED and refereed (ASM_T2REG §1–4), EXCEPT §3.4(c) → N4-k0a | – | ASM_T2REG | none |
| B4 | L²→weighted-sup conversion | closed modulo the orbit sups ‖U‖∞, ‖∇Ω̄‖∞ (explicit chain; data constants 0.2851, 1.718) | sups | BR | explicit in ν; no rerun needed |
| A-far | far-wake inverse beyond R₀ | PROVED in structure; constants COMPUTED-RIGOROUS per D | D | 03, AGP, AR4 | re-certified 2026-09-26; R₀ ≥ 200 required |
| A1 | Schur scalar s | CONDITIONAL | yes | AGP | – |
| A3 | flux formula, Φ_nl | PROVED form; value CONDITIONAL | yes | AR4 | – |
| A4 | ψ-ring circulation + tail | CLOSED | – | A1 | re-check ν |
| DtN-k≠0 | exterior DtN coupling, k ≠ 0 | η ≈ 0.05 INDICATIVE | yes | A1 | recompute at ν = 2/65 |
| DtN-k0 | k = 0 wake-corrected DtN (η₀), annulus 100 < r < 200 | MISSING (the analytic model fails, η₀ ≈ 1e2; the route is a computed true DtN) | yes | A1 | highest risk |
| DtN-odd | odd-k deficit-coupled flux, k = 1, 3 first-moment rows | MISSING | yes | A1 | high risk |
| E_int | Lip_int·‖L_int⁻¹‖ < 1/23.6 | MISSING (flagged binding) | yes | AR4 r16 | – |
| B1 | tail / core split | tail lemma PROVED in L² (04); k₀ ≈ 25–30 INDICATIVE | sups | 04, BR | new |
| B2 | certified blocks, k ≤ k₀ | MISSING (feasible: ~1e5 unknowns) | yes | BR | core ≈ 30 harmonics |
| B3 | small singular value 1.84e-7 / kernel triviality | OPEN | yes | BR, A1 | phase row is now conj(ω₁) of x̄ |
| N2 | rigorous ‖F(x̄)‖_Y ≲ 8.5e-11 (06, with the factor 2) | MISSING | yes | ASM §11 | – |
| N5.0 | transversality (phase row) | INDICATIVE | yes | ASM | redo with x̄ |
| N5.1 | certified ‖A‖, Z₀ | MISSING | yes | ASM | – |
| C | spectral x̄ at Re = 65 | pipeline built (05); x̄ pending | – | 05 | – |

## Critical path (in order)

1. x̄: FreeFEM D → transfer → Newton.
2. DtN-k0 and DtN-odd. These are the most likely to break the proof; they are elliptic solves around x̄'s mean flow.
3. B2 core blocks plus the tail lemma → ‖A‖, Z₀.
4. E_int.
5. N2 (the interval residual).
6. NK closing inequality.

## Added 2026-09-26 (full-corpus referee pass: 3 referees, 75 documents)
| leaf | content | status | x̄? | source |
|---|---|---|---|---|
| EXT-BDRY | exterior k=0 Dirichlet/interface boundary potential at r=R₁ | MISSING | no | 07 §9 correction |
| N4-Ω | Lipschitz of the DtN rows in Ω (∂_Ω Λ_k grows like 1e4–1e5·|k|; no bound exists for the computed D_true) | MISSING, NEW | yes | ASM_DTNL1/DTNM1/REWT |
| WHC | far-wake harmonic ladder k↔k±1 for x>R₀ (model 2-cycle gain ≈ 2 at R₀=200) | UNCOVERED GAP; suggests R₀ ≈ 300–400 or explicit treatment | partly | whc_COUPLING |
| ANNULUS | rigorous inverse on 100<r<200 including C3 coupling (no Neumann series: the ASM_BOUT no-go) | MISSING | yes | A1A2A4B3, ASM_BOUT |
| IFACE-ROWS | the implemented DtN rows are strong collocation rows, not weak conormal rows: a missed flux term C_{k,m} and aliasing | GAP | partly | mid_bmirrow_ROWS |
| B4-wall | the Agmon/energy chain drops the wall term ν∮∂ₙω·ω̄ | GAP; restate in velocity form via 04 | no | B_REDUCTION |
| T-surj | Lemma T gives injectivity only; surjectivity of QLQ is needed | GAP (standard; Galerkin) | no | 04 |
| T2-readG | T2 needs "reading G" (F posed on the whole exterior); the architecture must confirm it | TO CONFIRM | no | ASM_T2REG |
| GALDI | Galdi 2016 props (numbers unchecked, steady base only); Lemma V hypotheses V1/V2 unverified | OPEN | yes | GALDI_B |
| RERUN-65 | ν-only reruns: DTNL1, DTNM1 (+ Ω range), DTNOM Λ″, OMCOL, REWT, WD3, xquad, bmirrow, and C_Φ/C_I/C_u/C_tot/C_D/e₀ (these feed 06's ‖A‖) | TO DO (script patches) | no | 2nd referee |

Superseded by the current route: 35 documents (the whole vorticity-flux k=0 chain, the Middle P/Q route, the Neumann E_int route, and others), listed in REFEREE_LOG. Optional: mid_lamb_CONST gives C_Lamb(200) ≤ 890.8 at Re = 65 (by hand, float closed forms) for r ≥ 200.

## Update 2026-09-27 (attack round on the x̄-free items; files 08–11)
| leaf | new status | file |
|---|---|---|
| EXT-BDRY | CLOSED in overlap form. v on r≥100 is represented by cutoff data on 98≤r≤99: sup W\|v\| ≤ 25·sup_ann W\|v\| + 19.5·sup_ann W\|pI−F\| + 2.49e3·sup W²\|F\|. Float-interval B&B; rerun ~200 near-critical boxes in arb. Trace-only form is a GAP (e^{±1625} coupling). | 08 |
| P-REC | NEW (small): reconstruct the pressure on the annulus from the interior's vorticity | 08 |
| T-surj | PROVED (method of continuity from the Friedrichs Stokes operator; needs β>0, prefer k₀≈30) | 09 |
| B4 | GAP, larger than recorded: 4 defects in B_REDUCTION; "closed modulo sups" WITHDRAWN. Lemma CT (localised energy) proved as a tool; the \|k\|-uniform L∞ step is open | 09 |
| NORM-a₁ | NEW, BLOCKING, x̄-free: under R-b norms the linearisation is not onto at odd k (circulation pile-up, Y1 data r^{-7/4} vs a₁ r^{-1-σ}); fix = stronger Y1 weight + flux form + a \|k\|-weighted velocity row (open) | 09 |
| T2-readG | DECIDED: spec_core implements reading D (DtN rows are equations of F), so its zero is not a cylinder solution. The theorem needs reading G | 09 |
| EXT-XBAR | NEW: under reading G, x̄'s exterior part must itself be a certified nonlinear solution (a naive Oseen extension leaves residual ≈ 5) | 09 |
| ARCH-E | RECOMMENDED (09 and 10 independently): F on the whole exterior (interior rows + exterior NS rows + weak transmission rows); DtN only inside A. Makes F exactly quadratic again, so N4-Ω DISSOLVES and IFACE-ROWS becomes a Z₀ accuracy question. **Needs the user's decision.** | 09, 10 |
| IFACE-ROWS | exact relation derived; C_{k,m} bounded by X norms (≤1.2e-4); aliasing CONFIRMED and worse (collocated D_θ² off by 1.6e-3..0.33); fix R1 = Fourier-projected rows on a fine grid (code change specified, not written) | 10 |
| N4-Ω | under the current F: Ω enters non-polynomially (q2, wake kernel ‖∂²C‖ up to 1.2e4); dissolved under ARCH-E | 10 |
| WHC | REDUCED: no contraction is needed. A Volterra/Gronwall march in τ=ln x gives a finite factor e^G = 31 / 4.8 / 2.1 at R₀ = 200/300/400. Recommend R₀ = 300 (factor ≈ 5, or ≈17 with Γ = 1.8 assumed). Needs H1 (block propagator, float ≈1.01) + x̄'s street amplitude ϑ₁(R₀) | 11 |

## ARCHITECTURE DECISION 2026-09-27: Option E ADOPTED (user confirmed)
F is posed on the whole exterior: interior rows + exterior NS rows + exact weak transmission rows at r = 100. The DtN and the wake closure are used only inside the approximate inverse A. The solver (spec_core, newton_ff) is unchanged; it produces x̄_int.

Consequences:
- N4-Ω: DISSOLVED.
- IFACE-ROWS: now only a Z₀ accuracy item.
- T2-readG: SATISFIED.
- EXT-XBAR: becomes a critical-path leaf (certified exterior part of x̄, glued to x̄_int; source is run D's field).

## CONSOLIDATED OPEN LIST (post-referee, Option E)
**x̄-free (can proceed now):**
1. NORM-a₁: BLOCKING. The odd-k surjectivity fails under the R-b norms. Fix: stronger Y1 weight + flux form + a |k|-weighted velocity row.
2. B4: the |k|-uniform L∞ step and near-wall Schauder regularity (Lemma CT is available).
3. RERUN-65: ν-only script patches (DTNL1/DTNM1/…, and C_Φ, C_I, C_u, C_tot, C_D, e₀, which feed ‖A‖).
4. 06 fixes: Y0 localisation, and the mass and Hölder components.
5. Cleanup: re-run 08's ~200 boxes in arb; P-REC (the annulus pressure).
6. Cross-referee 08–11 (not yet done).

**Need x̄ (after run D → transfer → Newton):**
7. EXT-XBAR: the glued exterior approximation and its rigorous residual.
8. ANNULUS + DtN-k0 / DtN-odd: the rigorous inverse on 100 < r < 300, including the C3 wake coupling.
9. WHC: H1 plus the street amplitude ϑ₁ at R₀ = 300. Move the far-wake cut to R₀ = 300 and re-run group A at R₀ = 300.
10. B2 core blocks, k ≤ ~30 (+ B3 conditioning) → ‖A‖, Z₀.
11. E_int back-reaction.
12. A1/A3: the scalars s and Φ_nl.
13. N2: the rigorous residual ≲ 8.5e-11.
14. GALDI: Lemma V hypotheses (or drop the dependence).
15. NK closing inequality.

## Update 2026-09-27b: NORM-a₁ + B4 (files 12, 13, cross-refereed)
- **NORM-a₁: RESOLVED (design).** New exterior k≠0 norms: X = Σρ^|k|(1+|k|)sup W|v_k|; Y = flux ⊕ Ω-class. The following are ACCEPTED:
  - circulation mode admissible (1.4248);
  - exterior Lip ≤ 3;
  - Lemma SV, with the weak-form repair;
  - Theorem N;
  - Obstruction B dissolved.

  The Ω-class and flux inverse constants (μ̄₁ ≈ 1.85e3; ≈ 3.82e3 rigorous-structure, float constants) are INDICATIVE, still to certify in arb.
- **B4:**
  - The interior d-row |k|·sup|ω_k| is PROVED unaffordable (flux √k loss and the wall Stokes layer). Interior rows change to e (|k|-weighted velocity) + d½ (|k|^{1/2} vorticity), with the Ω-term in flux form.
  - Far field for |k| ≥ K* ≈ 1.4e3–3.7e3: PROVED (Neumann).
  - Kernel constants N₀ = 1.7386/(|k|Ω), N₁ = 2.3901/√(ν|k|Ω): accepted.
- **Rejected or overstated in the referee pass:**
  - 12 §8 "G2 exterior closed". The x̄ coupling ≈ 4.5·C_flux means a Neumann series only closes at k ≳ 1.5e3.
  - 12 §7 "trace constants". This is really regularity transfer; new leaf IFACE-REG.
  - 12 "EXT-BDRY-k verbatim". The k≠0 pressure −λφ must be routed through the Ω-class.
  - 13 "Lip ≤ 1 PROVED". Needs Hölder product rules and C_R,α.
- **Unified norm proposal:** see REFEREE_LOG 2026-09-27b.

### CONSOLIDATED OPEN LIST v2 (x̄-free part), by severity
1. **TAIL WINDOW** k₀ ≤ |k| ≲ 1.5e3–3.7e3, interior (13 §6) and exterior (TAIL-EXT). DOMINANT. Routes:
   - W2 (Lemma CT plus a local sup bound at Péclet ≈ 2.5);
   - a Galilean parametrix (may close near k ≈ 100–150);
   - or enlarge the certified core (x̄-dependent compute).
2. **Interior row change** to e + d½ and a Hölder flux Y: redo 06's Lip and ASM_NORM_RB §4, the Hölder product rules, and C_R,α.
3. **IFACE-REG:** exterior→interior regularity with explicit k-dependence.
4. **EXT-BDRY-k** plus P-REC at k≠0.
5. **Wall G3:** the Hölder remainder and the curvature commutator.
6. **arb certification:** c_M, c₀_M, μ̄_k, N₀, N₁; the 08 boxes.
7. **RERUN-65** script patches; the 06 localisation and mass/Hölder components.
8. **Re-checks:** 10 A.2 and 11 WHC under the new norms; the ASM §2.1 parity typo.

---
## REMAINING ITEMS TO THE PRIZE — v3 (2026-09-27), split by x̄-dependence

### List I — x̄-FREE (workable now)
1. **TAIL WINDOW** k₀≈26 ≤ |k| ≲ 1.5e3–3.7e3, interior (13 §6) and exterior (TAIL-EXT). DOMINANT. Routes: Galilean parametrix (target: close near k≈100–150); W2 (Lemma CT + local sup at Péclet≈2.5).
2. **Interior row change** to e + d½ with a Hölder flux Y: redo 06 Lip and ASM_NORM_RB §4, the Hölder product rules, C_R,α. Also 13's "Lip ≤ 1" needs these product rules.
3. **Unified X/Y norm** (REFEREE_LOG 09-27b): write it down once and re-derive Lip(DF) under it.
4. **IFACE-REG:** exterior→interior regularity transfer with explicit k-dependence.
5. **EXT-BDRY-k + P-REC** at k≠0 (pressure through the Ω-class, not verbatim from 08).
6. **Wall G3:** Hölder remainder and curvature commutator.
7. **N4-k0a** (06 flag): k=0 quadratic term on 100<r<200 and r>100, x₁<R₀; Farwig-type velocity weights. Also closes T2 §3.4(c).
8. **06 repairs:** localisation term ∇χ·G, gluing at R₁=100, mass/Hölder components.
9. **arb certification:** c_M, c₀_M, μ̄_k, N₀, N₁; the 08 boxes (float-interval → arb); 11 WHC convergence in N.
10. **Re-checks:** 10 A.2 flux sign vs Theorem M; 11 WHC under new norms; ASM §2.1 parity typo; RERUN-65 script patches.

### List II — NEEDS x̄ (blocked until the orbit is in hand)
1. **Orbit pipeline (pod):** finish runs B/D → `export.edp` → `ff2seed.py` → `newton_ff.py` → x̄ in the spectral model.
2. **EXT-XBAR / C3:** linear coupling to x̄'s own Oseenlet (v̄⊗v + v⊗v̄) inside the exterior inverse.
3. **Certified inverse constants** (12's ≈1.85e3 Ω-class / ≈3.82e3 flux class are INDICATIVE), and ‖A‖ at k=0 (≈3.2e3 INDICATIVE).
4. **Certified core** of inverse blocks up to the tail cutoff (size set by List I #1: ~150 harmonics if the parametrix closes, ~1e3+ if not).
5. **Residual Y₀:** interval evaluation of ‖F(x̄)‖_Y; target ≈ 8.5e-11 (will move once List I #2–3 fix the Lip constant).
6. **Z₀ / Z₂** evaluation and the radii-polynomial check (1−Z₀)² > 4Z₂Y₀.
7. **Group A final re-run** at the certified D (upper end of the enclosure); hand-offs s (A1), Φ_nl (A3), data rows G_k / ‖D_p g‖.
8. **B4 orbit sups** (explicit function of ν and orbit sups — plug in).
9. **Measured Landau conditioning** (ffgaps.py) → N5.1.
10. **Drag-row formula vs C_d** check (ff2seed on run D).
11. **Final St/Cd enclosure** from the certified orbit — the prize statement.

---
## REMAINING ITEMS v4 (after 14–17 referee, 2026-09-27c)
Closed and removed from v3 List I:
- #2 interior row change (15 §2–3);
- #7 N4-k0a (16 §2; the n_v condition moves to ARCH-RECON);
- #8 06 repairs, the F/Lip part (15 §5; the A-side part moves to #3 and #5 below);
- parity typo and RERUN-65 confirmations (17).

v3 #3 is replaced by ARCH-RECON.

### List I — x̄-FREE
1. **TAIL WINDOW.** REDUCED by 14 Lemma GP to |k| < K_GP (≈1.2e2–6e2, INDICATIVE). Still open:
   - arb M₀, M₁, M₂ with sup over γ;
   - recompute with w = W;
   - outer cut-off at r ≈ 100 (commutator vs ϖ);
   - wall G3 inside the window;
   - e-row (C_R,α);
   - existence (§3.4);
   - TAIL-EXT Leray-tail split and vector moments.
2. **ARCH-RECON (NEW).** Choose ONE transmission architecture and re-derive Lip once. The two candidates:
   - (15) sharp split, linear rows, no n_v, no ϖ: Lip 298.96;
   - (16/08) overlap T with smooth χ, n_v ∈ X_int, Bernoulli P-REC monomial ≈2.6e2, ϖ_k collar: Lip ≈ 8.2e2.

   Per-slot ϖ weights of Y must be specified.
3. **Interior A-side constants.** C_R,α weighted/walled/ϖ-collar version; interior k≠0 inverse constants into (e, d½, b); the Y0 log-Lipschitz constant; the single-layer datum.
4. **IFACE-REG.** REDUCED to #2 + #3.
5. **EXT-BDRY-k / P-REC constants.** Certify c_M0, C_P, C_ζ, J, J₂, J_N. Check that spec_core carries the k=0 wall-flux row c₀ = 0.
6. **Wall G3.** Certify |R_n−κ₀| ≤ 2(|n|+1) and |K_n(κ₀r)/K_n(κ₀)| ≤ 1 (Debye tail); drift-in-layer.
7. **arb.**
   - c_M and c₀_M: needs the small-u series script.
   - 08 boxes: full arb run (25.01/19.51).
   - WHC N-convergence: parts B/C, N = 40–80.
   - Regenerate the stale N01_mu_cert.log.
8. **Re-checks.**
   - WHC-NT norm transfer (NEW, 17 §5).
   - 10 A.2 ψ sign convention in spec_core.
   - Patch the float block in agrp_f0off.py.
   - Apply the ASM §2.1 typo fix.

### List II — NEEDS x̄ (unchanged except as noted)
1. Orbit pipeline (pod).
2. EXT-XBAR / C3.
3. Certified inverse constants and ‖A‖. μ̄_k ≤ 1842.88 is now arb.
4. Certified core up to K_GP(C₀, G₀, C_osc^w, Ω): ~150–600 harmonics.
5. Residual Y₀ target: 5.7e-11 under (15), ≈2.1e-11 under (16/08). Both use the conservative form with ‖A‖ = 3.82e3; the exact-quadratic form gives ×2. Final value set by ARCH-RECON.
6. Z₀/Z₂ radii check.
7. Group A final re-run.
8. B4 orbit sups, plus C₀, G₀, C_osc^w (14) and N(v̄) at r≈100 (16 §4.3).
9. Landau conditioning.
10. Drag row vs C_d.
11. Final St/Cd enclosure.

---

## REMAINING ITEMS v5 (after 18–22 referee, 2026-09-27d)

**Binding decisions:**
- Design H (18), with b re-weighted to ϖ²W|∇ω|, following 20 F1.
- α = ¾ (20 F3).
- NK is posed on Fix(S), where S = reflection + half-period shift (21 §1.2).
- Interior and tail inverses are parametrices; the r ≈ 100 mismatch is one Z₀^Γ entry.

**Lip and residual:**
- Lip_H = 586.6 (2κ_R + 301.7), or 2κ_R + 18.7 + 2(κ_R+1)/σ_b with the σ_b rescale.
- Residual target = 1/(2·Lip·‖A‖²): 5.7e-11 at ‖A‖ = 3.88e3, 2.6e-12 at 1.8e4.
- **Working target ‖F(x̄)‖_Y ≤ 1e-12** until ‖A‖ is known.

### List I — x̄-free
1. **ϖ-weighted interior and tail estimates.**
   - This is the local Schauder / C_R,α constant with the collar ϖ = min(1, 100−r), for 20's interior blocks and for 19's L₁⁻¹, from 18's ϖ-weighted Y1 slots.
   - It replaces 20's "collar not needed" and 19 §2 (withdrawn).
   - Also resolve 20 R2 (E_α for the div-free extension of m).
2. **Re-derive the interior table (20 §3.1) under the new b weight** (ϖ²W) and at α = ¾. Evaluate m→b line by line and choose σ_b once List II #3 is known.
3. **Wall layer numerics.**
   - C^{1,α} trace constant on r = 1: Γ_slip, 20 §3.2.
   - ω₀ wall strip: c_P, 20 §4.4.
   - Drift-in-layer: q_k = 2.451G/(|k|Ω)(1+Γ_slip) < 1 (21 §3.5). Use 0.46, not 0.19.
4. **A-side of IFACE-REG under H** (18 §5): (b) n_v at k = 0 without κ_R; (c) the k-gain in T_k.
5. **Sharp J-family** (J, J₂, J_98, J_99, J_N, C_ζ) certificate script; c_M0 and c_M small-u series. The crude bounds are unusable.
6. **arb of 20's D-integrals and weighted Oseen/Stokes masses** (box enclosures; 20 §7).
7. **WHC.**
   - Re-pose 11 in a polynomial weight (WHC-NT input direction, 22 §5.1).
   - Recompute G(R₀) and the rowmax terms with μ^∞ (`--mu=nys`).
8. **Fix(S) obligations.**
   - The certificate uses `indep_modes`.
   - F, A, the phase row and the drag row are S-equivariant; check that the phase functional is S-invariant.
   - T maps Fix(S) into itself.
   - 00_THEOREM states uniqueness only within Fix(S).
9. **Fixes to 18's printed closed form (7/√99, not 5.5/√99) and to 21 §3.2 (|p| for n = 0).** Cosmetic; do not edit 18–22, record here only.

### List II — needs x̄
1. Orbit pipeline (pod), posed on Fix(S).
2. EXT-XBAR / C3.
3. Certified ‖A‖, all blocks: core, interior b-from-flux (O(1/ν)), wall layer, e₀-Hölder θ₀ trade-off (20 §4.3), and the σ_b choice. **This decides the residual target.**
4. Certified core |k| < K_GP.
5. Residual Y₀ ≤ 1/(2·Lip·‖A‖²), with Lip = 586.6 (or the σ_b form).
6. Z₀/Z₂ radii, including **Z₀^Γ** (the r ≈ 100 parametrix mismatch, interior and tail) and the wall drift mismatch.
7. Group A final re-run.
8. Orbit sups: C₀, G₀ and C_osc^W over B_{R₁} (the extension to B_{R₁+δ} is no longer needed once 19 §2 is withdrawn); G (wall shear); C_U; C₀₁; C_U^W; N(v̄) at r ≈ 100.
9. Landau conditioning.
10. Drag row against C_d.
11. Final St/Cd enclosure.

### List P — pending pod runs (exact commands)
```
# P1  tail threshold table (19 §4.4); rerun with the x̄ sups after List II #8
cd /root/cyl/prod/final_proof/scripts && for K in 150 200 250 300 400 600; do python3 tail_gp2_cert.py $K 0.45 1.5 2.5 0.25 0.001 0.02; done | tee ../cert/tail_gp2_cert.log
# P2  c_M compact part (22 §1.2); cert = max(chunks, 7.625)
cd /root/cyl/prod/final_proof/cert && printf '%s\n' "1 1.3" "1.3 3" "3 10" "10 100" "100 1000" "1000 5000" "5000 10000" "10000 20000" | xargs -P 4 -I{} sh -c 'python3 -u cM2_arb.py cM 2e4 13.6 {} > "cM_arb_$(echo {} | tr " " _).log"'
# P3  c0_M full rerun (sandbox-certified; 7 chunks, ~100 s)
cd /root/cyl/prod/final_proof/cert && for c in "0 1" "1 3" "3 5.5" "5.5 10" "10 15" "15 22" "22 40"; do python3 -u cM2_arb.py c0 0.21 $c; done > c0M_arb.log
# P4  08 boxes, remaining wake pieces (22 §2)
cd /root/cyl/prod/final_proof/cert && python3 -u extbd_arb.py full 25.01 19.51 20 21 0 1 > extbd_arb_s20b0.log & python3 -u extbd_arb.py full 25.01 19.51 21 22 > extbd_arb_s21.log & python3 -u extbd_arb.py full 25.01 19.51 22 23 > extbd_arb_s22.log; wait
# P5  WHC N-convergence and N=inf ladder (22 §3)
cd /root/cyl/prod/final_proof && for N in 40 60 80; do python3 -u scripts/whc65.py $N > cert/whc_full_N$N.log; done; python3 -u scripts/whc65.py 40 --mu=nys --parts=A1,A2,B,B2 > cert/whc_nys.log
# P6  interior float constants at both ends of the Omega range (20 §7; arb version still to be written, List I #6)
cd /root/cyl/prod/final_proof && for O in 0.45 0.52; do python3 cert/int_inv_consts.py $O && python3 cert/int_inv_oseen.py $O; done
```


## REMAINING ITEMS v6 (after 23–26 referee, 2026-09-27e)

**Changes from v5:** μ̄ sup = 2264.6 (certified, Ω ∈ [0.42,0.52]); K_GP ≈ 287 (INDICATIVE); ‖A‖ ≈ 4.07e3, σ* = 3.63, target 7.9e-11 (INDICATIVE, excludes wall/core); working target stays 1e-12. Wall-drift route of 21 §3.5 is dead as posed; the ℓ^{−α} loss of 25 is a route artefact (REFEREE_LOG 27e). Lip label: L₀ + L₁ = 588.6 vs Lip_H = 586.6 — reconcile.

### List I — x̄-free
1. **Wall drift, Wiener route (replaces 21 §3.5):** prove S_L′ ≤ c·‖τ‖_{A(θ,t)}/(|k|Ω)·(1+O(ℓ_k))·S_L mode-by-mode (explicit radial resolvent, space–time Wiener norm, curvature remainder). Set k_w = ⌈2c‖τ‖_A/Ω⌉.
2. Re-derive 25 §2 trace constant / wall block in the tangential (Wiener) class; drop the isotropic-Hölder 3.7e6.
3. c₁(r) arb 1-D sweep (c_P = 3.27).
4. Reconcile Lip: L₀ = 2κ_R + 16.7 vs Lip_H = 586.6 (off by 2).
5. 23 §1: cite the lines of N01_mu_cert.py showing all Ω-dependence is via α, κ monotonically.
6. spec_core wake flux: time-dealiased product (26 §2); carry the truncated |k| > K product in Y.
7. 24 A8 (𝓜⁰ vs 𝓜¹ in the e-block); collar e-Hölder numeric (OPEN).
8. 20 §7 arb interior constants at Ω = 0.42 (was #6).
9. Carry-overs from v5 #9 (cosmetic fixes to 18, 21).

### List II — needs x̄
1. Orbit pipeline on Fix(S) (after I#6); symmetrise.py on the orbit.
2. EXT-XBAR / C3.
3. Certified ‖A‖, all blocks, with the wall block from I#1–2 and σ_b = E/B.
4. **Certified core |k| < K_GP, with the wall resolved (covers k < k_w).**
5. Residual Y₀ ≤ 1/(2·Lip·‖A‖²).
6. Z₀/Z₂ radii incl. Z₀^Γ and the wall-drift Wiener entry for k ≥ k_w.
7. Group A final re-run (D-range done in 23).
8. Orbit sups: C₀, G₀, C_osc^W, **‖τ‖_{A(θ,t)} (replaces G)**, C_U, C₀₁, C_U^W, N(v̄).
9. Landau conditioning. 10. Drag row vs C_d. 11. Final St/Cd enclosure.

### List P — pending pod runs
```
# P1  tail thresholds at Omega = 0.42 (23 §3)
cd /root/cyl/prod/final_proof/scripts && for K in 250 287 300 400 600; do python3 tail_gp2_cert.py $K 0.42 1.5 2.5 0.25 0.001 0.02; done | tee ../cert/tail_gp2_cert_om042.log
# P2–P5 as in v5 (cM2 compact, c0_M, extbd boxes, WHC ladder)
# P6  interior float constants at Omega = 0.42 and 0.52
cd /root/cyl/prod/final_proof && for O in 0.42 0.52; do python3 cert/int_inv_consts.py $O && python3 cert/int_inv_oseen.py $O; done
# P7  Fix(S) projection of the orbit (26 §6)
cd /workspace/orbit65v5 && cp /root/cyl/prod/final_proof/scripts/symmetrise.py . && python3 -u symmetrise.py orbit65v5_FF2_N72_K8.npy 72 8 65
```

## REMAINING ITEMS v7 (2026-09-27f; after 27, 28 and the Newton run)
**State:** Lip = 586.63; in σ_b form 2κ_R + 14.70 + 2(κ_R+1)/σ_b; at σ* = 3.63, Lip = 378.7. Target ≈ 8.0e-11 (INDICATIVE, excludes the wall and core blocks); working target 1e-12.
**Orbit:** Newton in the full proof model at N72/K8 reached |R| 116 → 0.47 → 1.3e-2 → 4.6e-6. St 0.13946, drag 1.3622. GMRES stagnates at |R| ~ 5e-6 with the time-mean preconditioner.
**Closed this round:** I#4 (Lip), I#5 (μ̄ Ω-dependence), I#6 (dealias patch, equivariance 9e-15; not yet applied on the pod), I#9 (errata E1–E17). 27 and 28 are NOT yet refereed.

### List I — x̄-free
1. Wall drift, Wiener route: mode-by-mode proof and k_w. HEAVY.
2. Wall trace constant and wall block in the tangential class. Follows from #1.
3. arb c₁(r) sweep (c_P = 3.27). Cheap; interrupted, not run.
4. 24 A8 (𝓜⁰ vs 𝓜¹ in the e-block); collar e-Hölder number. Medium.
5. 20 §7 interior constants in arb at Ω = 0.42. Cheap; interrupted, not run.
6. Referee 27 and 28.

### List II — needs x̄ / pod
1. Finish the orbit: let newton_ff2 exit (|R| ≤ 4.6e-6 saved) → apply the dealias patch → symmetrise.py → re-polish.
2. **Harmonic-coupled preconditioner (NEW, blocking).** The time-mean PC stalls at |R| ~ 5e-6 at K = 8; needed both for the 1e-12 polish and for the certified core at K up to ~287.
3. **Harmonic decay of the converged orbit (NEW):** sets K.
4. Certified core sizing (unknowns, memory, arb cost at K = 100 / 200 / 287).
5. EXT-XBAR / C3.
6. Certified ‖A‖ over all blocks.
7. Certified core |k| < K_GP, with the wall resolved.
8. Residual ≤ 1/(2·Lip·‖A‖²).
9. Z₀/Z₂, including Z₀^Γ and the wall Wiener term.
10. Group A re-run at the final drag. Current drag is 1.362; if it falls below 1.35, extend the D bracket.
11. Orbit sups, including ‖τ‖_{A(θ,t)}.
12. Landau conditioning.
13. Drag row vs C_d.
14. Final St/Cd enclosure.

### List P — pod runs queued
P1 (tail thresholds at Ω = 0.42), P2–P5 (cM2, c0_M, extbd boxes, WHC), P6 (interior float constants at Ω = 0.42 / 0.52), P7 (symmetrise).
All need porting: the bundle is ready in /tmp/pk.

### v7 amendment (2026-09-27f, after the 27–28 referee)
- I#6 (referee of 27 and 28): DONE. Both ACCEPT-WITH-NOTES.
- II#8 (residual): Y must also carry two truncation tails. The first is the dealiased products' |k| > K part; the second is the φ-truncation |m| tail.

## REMAINING ITEMS v8 (2026-09-27g; after 29–32, NOT yet refereed)
**State:** ‖A‖ ≈ 4.68e3 (31, 𝓜¹ e-block); σ* = 4.18; Lip(σ*) = 368.3; target ≈ 6.2e-11 (INDICATIVE; excludes the wall block and the core blocks); working target 1e-12.
**Orbit:** at |R| 4.6e-6, St 0.13946, drag 1.3622. The harm2 preconditioner (exact coupled Jacobian on Fix(S)) takes 4 GMRES iterations in the sandbox, against hundreds for harm.
**Closed this round (pending referee):**
- I#3: c₁ ≤ 2.212, so c_P ≤ 3.266 (COMPUTED-RIGOROUS).
- I#4 A8: 𝓜¹ is the right mass (PROVED).
- I#4 collar: not binding.
- I#1: the wall layer loop closes via the Wiener norm (PROVED formulas; float constants).

### List I — x̄-free
1. Wall-drift second-order constant (the L₁ vs drift-free solve in the loop): OPEN (30).
2. **Wall block ≈ 1.8e4–3.9e4, which is 4–10× over the ‖A‖ budget.** The largest piece is the far dipole (n = ±1). The b-row and m-slot wall constants are OPEN.
3. Interior 𝓜¹ collar: a direct computation (currently a ratio estimate).
4. Optional: the velocity-level interior route could bring the e-block to ~1.5e3.
5. Referee 29–32.

### List II — needs x̄ / pod
1. Push the scripts to the pod. Let newton_ff2 exit, then run finish_orbit.sh with harm2 (patch → symmetrise → polish).
2. decay.py: harmonic and angular decay, which set K and Np.
3. tau_wiener.py: ‖τ‖_A (θ-physical), ‖∂_θτ‖_A, C₂^A. **k_w ≤ 287 needs ‖τ‖_A ≲ 14.**
4. **Core restructure.** A coupled core is feasible only up to K ≈ 16–32. The plan is a coupled core for small k, per-harmonic certified blocks up to K_GP ≈ 287, then Lemma GP. **Measure the inter-block contraction per k (NEW, deciding).**
5. Certified-core float-BLAS certification with a rigorous error bound (arb is impossible at scale).
6. EXT-XBAR / C3.
7. Certified ‖A‖, all blocks, including the wall-class numbers 𝔄_w and 𝔅_w (30 §6.2).
8. Residual ≤ 1/(2·Lip·‖A‖²), plus the truncation tails.
9. Z₀/Z₂: Z₀^Γ, the wall Wiener term, the core–tail couplings.
10. Group A re-run at the final drag.
11. Orbit sups.
12. Landau conditioning.
13. Drag row vs C_d.
14. Final St/Cd enclosure.

### List P — pod runs
- P1–P7 as in v7.
- 29 §3: the Oseen runs and the D-integrals.
- tau_wiener.py, decay.py, test_pc2.py smoke test, BLAS check (32 §5).

### v8 amendment (2026-09-27g, after the 29–31 referee; REFEREE_LOG 27g)
- 29: ACCEPT-WITH-NOTES. c₁ ≤ 2.21195 ⇒ c_P ≤ 3.2659 is C-R (partial rerun reproduced). The h ≥ 10 tail constant is mis-derived; the correct bound is 2^{11/4}(h²+2h+2)h^{−15/4} = 0.292, which is harmless. N-table and k = 26 Oseen sums verified. Ω = 0.42 worst: PROVED for N, INDICATIVE for Oseen.
- 30: ACCEPT-WITH-NOTES. W2/W3, the shifted index, τ = wall vorticity in θ, ‖∂_θτ‖_A and k_w = 41/100/198/392 are verified (script rerun). §6.1 "no sup-weighted class" is downgraded from PROVED to a structural argument. The §7.3 budget should read 4.68e3.
- 31: ACCEPT-WITH-NOTES. A8 → 𝓜¹ is PROVED at k = 26. Correction: the Z₀ ≥ 1.09 claim holds only for |k| ≤ 26, not |k| ≤ 31. e = 4.68e3, C_cmp = 1.080, Lip 368.3 and target 6.2e-11 are verified. The 𝓜¹ collar ≤ 1.9e3 and the ratio ≤ 0.04 are INDICATIVE, not bounds.
- Working target unchanged (1e-12). No rejections.

## REMAINING ITEMS v9 (2026-09-27h; first orbit measurements)
**Orbit (N72/Np73/K8):** |R| = 2.0e-8 (unpatched model). After the dealias patch |R| = 2.6e-6, concentrated in the odd-k ring ψ rows; the harm2 polish is running. Fix(S) holds to 2e-16. St 0.139474, drag 1.36235.
**Measured:**
- Time decay: ρ ≈ 0.24–0.38 per harmonic, so K ≈ 22–29 for a 1e-12 tail.
- ‖τ‖_A = 12.46 (< 14 ✓).
- ‖∂_θτ‖_A = 65.7, so k_w ≈ 290–310 (≈ K_GP; marginal).
- **SPATIAL RESOLUTION FAILS.** Angular tails are 1e-2–1e-1 for k ≥ 2, at the wall (r < 1.05) and in the near wake (θ ≈ ±0.1, r ≈ 30). Radial Chebyshev tails are 7e-2 (k = 2) to 4e-1 (k = 8). The k ≥ 2 content is not spectrally resolved at N72/Np73, so the orbit's continuum residual is likely ~1e-3–1e-2, not 2e-8.

### NEW TOP RISK — R0: spatial resolution
1. **Confirm (pod):** prolong to N96/Np97 (and N120/Np121), re-solve at K = 8, and compare fields and St/drag. If the k ≥ 2 content moves at the 1e-2 level, the orbit is unresolved.
2. If confirmed, the required N and Np (fit: N ~ 400–700, Np ~ 300–900) make every dense-core plan infeasible: at K ≈ 25 there are ~1e7 unknowns, and each per-harmonic block is ~2.4e5², i.e. ~0.5 TB dense.
3. **Options:**
   - (a) better bases: radial multi-domain spectral elements, a stronger wall map, and wake-adapted angular clustering beyond the current sine map;
   - (b) a smaller interior disc, which pushes the vortex street into the exterior theory, where it is NOT small; bad;
   - (c) certified inverses that exploit structure (Kronecker/FFT, matrix-free with an a-posteriori bound) instead of dense LU.

   Each is a major redesign of the computational side.

### Lists I/II otherwise as v8 (+29–31 referee amendments).

## REMAINING ITEMS v10 (2026-09-28; after the overnight referee of 33–38, REFEREE_LOG 2026-09-28)

**Verdicts:**

| file | verdict |
|---|---|
| 33 | A-W-N (sign of S, (b′) threshold and the S3 cost are superseded by 35/37/38) |
| 34 | A-W-N |
| 35 | ACCEPT |
| 36 | A-W-N (ρ = 1.97 RETIRED) |
| 37 | A-W-N |
| 38 | A-W-N |

**Adopted:**
- x̄ in SE r-elements × a mild constant map, stored demodulated with S = −(Ω_S/c_s)g(x₁) (35 sign).
- X/Y/Lip physical, with Galerkin tables on the modulated basis e^{ikS}φ_n.
- Newton preconditioner: BJ('harmse') + DEF-m.
- certinv for per-harmonic blocks.

### Decisive open items
- **D1 (decision, blocks everything downstream): the tail norm.**
  - Sup/Wiener X: Lemma ST needs Λ ≈ 290·C_osc, i.e. 10–25× modes per direction, which makes the certified blocks infeasible.
  - Energy tail component (37 §6): 33's resolution becomes reachable, but X, Lip, the H²→C^α bridge, the div-free tail and the mixed gluing κ must be redone.
  - Decide before S1 is scaled up.
- **D2: Z₀ for the low-k coupling.** DEF-m contracts (ρ 0.2–0.3 at m = 32), but E is non-normal: ‖E‖ ~1e5–1e6 while ‖E¹⁶‖ ≪ 1. Brute-force ‖E^p‖_X needs n·p full solves and is infeasible.
  - Candidate: a k-split with a blockwise bound for k ≥ 4 (principal ρ < 0.5), plus E^p certified on rows of the k ≤ 3 subsystem only, plus both-sided deflation to cut p.
  - First test (sandbox): whether the K×K block-norm majorant of E^p has column sum < 1.
- **D3: resolution oracle (33 S0).** Is N_tot ≲ 300 and Np ≲ 400 on a trusted field? The N72 orbit is unresolved.
- **D4:** measure ρ_BJ, #|λ| > 1 and DEF-m on the real orbit. So far it is synthetic states only, and ρ_BJ grows with N.
- **D5:** turn the 37 constants rigorous (arb f₀, f₁, f₂ on the (p, s) box) and compute x̄ local sups (G, C_osc); only then can κ and κ_S be computed. Also the b/e/Hölder rows of Lemma ST. The time tail (19/26) is unchanged.

### List P v10 — pod runs
Run each job ALONE: the 32 OOM came from co-scheduled jobs. Use `ulimit -v 250000000` in the job shell, and `OMP_NUM_THREADS` = the worker count.

**P10-1 (D4, ~9 GB, hours):**
```
cd /workspace/fp/pcore && python3 -u rho_k_measure.py /workspace/orbit65v5/orbit65v5_FF2_N72_K8_POL.npy 72 8 --m 32,64,128 --nev 128 --k0 1,2,3,4,6 --phiref /workspace/orbit65v5/orbit65v5_FF2_N72_K8_POL_phiref.npy | tee rho_k_N72.log
```
Then repeat at N96 if that orbit exists (~26 GB).

**P10-2 (D3/S0 + 34, ~8–10 GB):**
```
cd /workspace/orbit65v5 && nohup python3 -u /workspace/fp/se_newton.py orbit65v5_FF2_N72_K8_POL.npy 72 8 15 12 145 const 0.3 8 > se15x12_Np145.log 2>&1 &
```
Before starting, change se_newton to use DEF-m with harmse, or cap GMRES. After it finishes, run the 15×16/Np193 re-solve. Also project the FreeFEM run-D harmonics k ≤ 25 onto the SE basis and record the tails.

**P10-3 (38 on a real block, ≤ 100 GB):**
- `certinv.py selftest spec`, then `certinv.py model`.
- Then `cert` on a real k = 1 'harmse' block at 15×12/Np145 with `--fac cond --workers 32 --chunk 256`.
- Measure the core-h per harmonic.

**P10-4 (D5, CPU-light):**
- arb enclosure of f₀, f₁, f₂ over p ≤ 64, s ∈ [0, 50]. The script is not written yet; model it on tail_gp2_arb.py.
- Compute the local sups G and C_osc from the P10-2 field.

**Sandbox (no pod):** the D2 majorant test at N16–24/K3–5 with `lowk_test` (POW-like). Also add SPEC_CORE_DIR handling to the lowk_* imports.

### v10 amendment (2026-09-28, G1 in progress)
**N96:** St 0.13970533, drag 1.36746872, |R| 3.7e-8 (shift from N72: +2.3e-4 in St, +5.1e-3 in drag).
- k = 0 and k = 1 are resolved: they agree with N72 to 0.3% and 4%.
- k ≥ 2 differs by 40–390%, concentrated AT THE WALL. N72 has a spurious-looking thin k = 2 wall layer (e-fold length 0.08, against the physical Stokes thickness 0.27); at N96 the anomaly moves to k = 3–4 (k = 3 wall peak exceeds k = 2).
- Street bands at N96: angular tails 5e-4 to 1e-2 (near-resolved).
- **‖τ‖_A = 11.22 and ‖∂_θτ‖_A = 44.0 at N96** (the N72 values 12.46 and 65.7 were contaminated).

**Working hypothesis:** a spurious discrete wall mode (ψ–ω no-slip treatment and/or seed noise), not street physics.
- Arbiter: FreeFEM wall harmonics (scripts/ff_wall_harm.py).
- N120 still running.
- If the hypothesis is confirmed, fix the wall rows before any SE build.

## v11 (2026-09-28, wall-bug hunt in progress)
**G1 verdict: the spurious wall mode is CONFIRMED against FreeFEM (the arbiter).**

Wall |ω_k|:

| k | FreeFEM | N72 | N96 |
|---|---|---|---|
| 1 | 0.330 | 0.305 | 0.305 |
| 2 | 1.2e-2 | 0.288 | 0.027 |
| 3 | 5.9e-4 | 0.174 | 0.117 |
| 4 | 2e-5 | 0.083 | 0.073 |

- The interior agrees to about 2% at N96.
- wall_diag:
  - The dropped wall Poisson is violated by 100–190×|ω_k| for k ≥ 2.
  - The k ≥ 2 Chebyshev coefficients plateau at 1e-3.
  - The N96−N72 difference is near-null (27–35× below the other parts).
- So it is a discrete near-null mode of the wall closure, and R0 ("need N ~ 400–700") is largely RETRACTED: the street is near-resolved at N96.

**BUG (blocks G2, D3, D4, P10-x):** find and fix the root cause. Candidates are tested on the pod:
- wallfix_test (W1/W2 wall rows);
- warp_test (a = 0 vs std);
- nullvec_test (σ_min and localisation vs N, k = 1…4).

After the fix: patch, re-solve N72/N96, rerun ff_wall_harm/where_tail/decay/tau_wiener.
**Then:** G2 = P10-1 on the fixed orbit; D1 (energy tail, recommended); D2/G3 sandbox majorant; D5; P10-3 certinv on a real block.

### D2 sandbox result (2026-09-28, d2_majorant.py, N10/K3, m=16; the wall-bug operator)
- A naive K×K block-norm majorant is DEAD: ρ(M) = 545 (BJ) and 1e5 (DEF), and colsum(M^p) explodes, although ρ(E_DEF) = 0.13.
- The block norms of E^p itself track ‖E^p‖₂ within 1.5×: ‖E^6‖ = 0.62, and the colsum of the blocks of E^6 is 0.88.
- So a Z₀ route has to bound E^p directly (p ≈ 6–8), not a majorant of E. That needs cheap certified E^p block norms, or a rescaling that makes E near-normal. Open.

### P10-3 first half (pod, 2026-09-28): certinv selftest rand PASS
- The splu and dense self-tests are rigorous (arb-confirmed), with inverse-bound tightness 1.000000.
- Dense cost model at 0.13 TF:

  | n | hours per harmonic | memory |
  |---|---|---|
  | 2e4 | 0.11 | 13 GB |
  | 5e4 | 1.8 | 56 GB |
  | 1e5 | 14 | 193 GB |
  | 2.4e5 | 197 | 1 TB (INFEASIBLE) |

- Budget: per-harmonic n = 4·Nx·Np ≲ 5e4–1e5. At N96/Np97, n = 3.8e4, about 1 h per harmonic, about 25 h for K ≈ 25.
- The sandbox 'spec' selftest passed earlier; on the pod, the real-block cert waits for the wall-fixed orbit.

## v12 (2026-09-28; docs 39–43 + referee, REFEREE_LOG 2026-09-28)

**Verdicts:**

| file | verdict | result |
|---|---|---|
| 39 wall block | A-W-N | Split: low modes use exact Bessel kernels, high modes a Bernstein bound. The d½ wall block goes 3.9e4 → ≤2.1e3 (m slot), and the dipole now costs 24. **The NEW binding piece is the b row:** G 1.7e4–1.8e4, m 7.1e4–7.6e4, against B = 1.12e3. Valid target **4.5e-12** (m slot binds), a ×4.3 margin over 1e-12. E1 "erratum" WITHDRAWN (30's sign is right). OPEN: b-row k-uniformity, the m-slot extension constant (worth up to ×3), B_int rescaled to Ω = 0.42, the n = 1 weight in L5, arb. |
| 40 drift 2nd order | A-W-N (obstruction) | δq(287) = 1.18 even at G_A = 2 (29 at G_A = 11.22, which is provisional because of the wall mode). Closing needs K_tail ≈ 400–2000+ or a Wiener-in-angle Lemma GP. The loss comes mainly from the Dirichlet part (ω₁ not y-localised). K_GP = 287 assumed G₀ = 2.5, which is below the wall shear, so it is optimistic. **OPEN; now a top risk.** |
| 41 𝓜¹ collar | A-W-N | Direct value 1.36e3 at k = 26 and ≤2.28e3 at k = 100 (INDICATIVE); the ratio estimate is confirmed to 5%. C_cmp is 1.078, not 1.116. arb OPEN. |
| 42 D5 arb | A-W-N | **COMPUTED-RIGOROUS, uniform in (p,s):** f₀ ≤ 2.070, f₁ ≤ 2.865, f₂ ≤ 7.85 + 3.98p, f_S ≤ 1.517 (cite 1.517, not 1.52). Rows are proved as formulas taking the orbit sups. Like for like, Λ moves 117 → ~152. OPEN: the outer b-row (fallback q_b ~ 1e2), the k = 0 Hölder row, the e-row, the x̄ sups. |
| 43 velocity e-block | A-W-N | e-block 4.68e3 → **1.56e3**, provided collar growth stays ≤ k^0.75 beyond k = 100 (otherwise ≤2.1e3). Non-wall ‖A‖ ~1.56e3, Lip 506, non-wall target 4.1e-10. The gain appears only once the wall block (incl. the b row) is ≲1.6e3. |

**Net:**
- The far-dipole problem is solved.
- The wall cost has moved to the b row: G ~1.8e4 and m ~7.6e4, far over its budget.
- The drift second-order term does NOT close at K_GP = 287.
- The D5 kernel constants are rigorous.
- The two wall-side items (the b row and the drift) are now the top mathematical risks, alongside D1 and D2.

### v12 amendment (2026-09-28): wall-bug hunt, linear stage done
- The forced k=3 response about the time-mean is N-CONVERGED: 12.4 / 12.65 (W0, N32/48); 11.9 / 11.8 / 11.85 (warp std, N32/48/64).
- So there is no spurious mode in the linear harmonic block.
- Warp cleared. W1 is worse (σ_min 4.75e-7 at N48). nullvec_test is non-diagnostic (row-scaling gives ~N⁻⁴).
- Remaining suspects: time aliasing at K=8, an unconverged orbit in the small wall harmonics, or a measurement mismatch in ff_wall_harm.
- Test: resprobe.py (residual of the N96 orbit re-evaluated at N96/128 × K 8/12/16); pending, the N96 file path still has to be located.
- D2 at N24/K5: BJ ρ(E) = 7.3, ‖E^10‖ = 4e11; the DEF m=32 result is pending.

### v13 (2026-09-28): wall bug LOCALISED — radial aliasing
- **resprobe (N96 orbit, residual re-evaluated elsewhere):**
  - K 8→12/16 leaves the k≤8 residuals unchanged, so time is clean.
  - Radial refinement N 96→128 gives a k=3 Poisson residual at the wall of 11.6 (100×|ω₃|), with the interior also contaminated.
  - Angular refinement Np 97→129 gives only 5e-4.
- **Diagnosis:** spec_core.prod dealiases in t and φ but multiplies POINTWISE in r (Chebyshev), so the radial aliasing of the advection products feeds grid-scale k≥2 content.
- **Fix:** scripts/rdeal_patch.py (Chebyshev 3/2-rule, M = 3N/2+2; exact vs the truncated product to 3e-13).
- **Pod:** /workspace/rdeal N72 harm2 re-solve (finish_orbit.py), then resprobe N72→N96.
- **Pass criteria:** k=3 wall Poisson residual ≲1e-2; wall |ω_k| for k≥2 toward FreeFEM; St/drag shift small.
- Other diagnostic runs killed. d2_majorant is to be rerun on the fixed operator.

### POD CONSTRAINT (2026-09-28): the container cgroup memory cap is 71 GB (memory.max = 70999998464), NOT 503 GB.
- `free` shows the host. harm2 at N72 (~66 GB + overhead) is killed by the cap; this explains every earlier "Killed" and Exit 137.
- Every heavy job must fit under ~65 GB. Re-plan: certinv (n ≤ ~2.5e4 dense), harm2 (N ≤ ~64), d2 dense, and the doc 46/47 cost models (which assumed 503 GB).
- The rdeal N72 re-solve is now running with pc=harm (~4 GB).

## v14 (2026-09-28; agent round 2: docs 45–49, plus the 47 referee)

| doc | result | status |
|---|---|---|
| 45 GP-Wiener | The Wiener-in-angle Lemma GP is NOT obtained (the frozen-drift/ℓ¹ clash). Route 2 pushed to order N removes the √s and Dirichlet losses. δq(287) = 0.012 / 1.13 / 19.8 at G = 2 / 5 / 11.22, so K for q+δq ≤ ½ is ≤287 / 356 / 728. Closes at K_GP = 287 only if G_W ≲ 3.95. **Deciding datum: G_W on the rdeal orbit.** | formula PROVED, numbers INDICATIVE, unrefereed |
| 46 K_tail cost | K_GP(G₀ = 2.5…15) = 287…680. The sup-route tail start is ~250·G_A (628…3364), which is INFEASIBLE (7e3–2e5 pod-h). The energy time tail needs 60–190 harmonics, about 540–1000 pod-h with a structured certinv at ≤10 h per harmonic at n ~ 1e6. Dense certinv is infeasible everywhere. **The cost models assumed 503 GB; redo them for the 71 GB cap.** | INDICATIVE, unrefereed |
| 47 D1 | **The energy tail is recommended.** The referee ACCEPTS WITH NOTES and the recommendation survives (≥1e2 fewer unknowns). Corrections: C1 needs (1−ξ²)³ bubbles plus ψ = ψ′ = ψ″ = 0 at r = 100 (otherwise the far element is not coercive); C2 G_tot = sup\|∇U\| (q₂ ×1.5); C3 c_E is NOT √2, plausibly 5–30, OPEN; C4 Level-1 Poincaré is INDICATIVE; C5 the gluing gain is 1.5–4×; also the time-tail b-row gap (H² is not enough). | A-W-N |
| 48 D2 E^p | **D2 still OPEN.** Rescaling is impossible (‖E‖ ≥ 1.7e3 under any diagonal). The Galerkin coarse projector is the source of the non-normality, so ADOPT a least-squares coarse correction (60× smaller ‖E‖, 5–10× smaller ‖E^p‖). Certified products and the low-rank split each need all columns: 1.4e5–9.3e5 core-h, unaffordable. | INDICATIVE, unrefereed |
| 49 ST rows | q_b closes only at Λ ≈ 1000–1500. The e-row never closes on the sup route (√k·q_sup → 24). **Under the energy tail, none of the Lemma ST rows is needed.** | INDICATIVE, unrefereed |

**Net:** the sup spatial and time tails are dead on cost and on the e-row, so the architecture is energy tail (space and time) + structured certinv.
- The top risks are now D2 (no affordable Z₀), c_E, the time-tail b-row, G_W vs 3.95, and a structured certinv under 71 GB.
- Not run (interrupted): 44 b-row, 50 wall-block arb, 51 collar/e-block arb, 52 collar at large k, 53 housekeeping.

## v15 (2026-09-28)
- **rdeal N72 (pc = harm):** |R| 2.36 → 0.134 after one step, then stalled. GMRES reached only 4.3e-2 in 367 iterations because the preconditioner is inconsistent. **Homotopy** RDEAL_W 0.1→1.0 (homotopy.sh) is running on the pod.
- **53 housekeeping DONE:**
  - Referee corrections folded into docs 29–47.
  - remeasure_pod.sh and gw_cw.py (G_W, C_W) are ready.
  - The p29 pod script is re-split into near/mid/far D parts (181 jobs, ~4–5 h, <1 GB each). The old script would have certified CBS ~5e2 against the float 13.
- **Referee of 45: A-W-N.**
  - N1: use the uncapped envelope G_W·y. K(287) is unchanged; at G = 11.22, K goes 728 → ~760.
  - N2: 11.22 is a LOWER bound on G_W, and C_W ≥ √2, so the threshold is ~3.8.
  - N3: if G₀ = G_W, the threshold is ~3.85.
- **Referee of 46: feasibility verdict REJECTED.**
  - The 5.5 h per harmonic was factorisation only.
  - At the measured certification rate, a block with n ≈ 1.2e6 needs ~530 GB and 150–190 h.
  - Under the 71 GB cap the energy route costs 1.5e4–3.6e4 pod-h.
  - **A new certinv is required:** out-of-core or lean storage, certification cheaper than all n² entries, Fix(S) halving.
- Not run (interrupted): 54 energy-tail fixes, 55 costs under 71 GB, referee of 48–49.

## v16 (2026-09-28; 16 work agents + 5 referees; docs 44, 50, 52, 54–65; REFEREE_LOG 2026-09-28)

**Closed or advanced (refereed):**
- **58 c_E = 1** for the sup bridge, via Dirichlet heat-kernel domination (A-W-N). Λ_P must be the global min Λ.
- **59 energy time tail** (A-W-N, option A). L² inverse PROVED; ‖D²v‖ ≤ ‖Δv‖ + 2‖∇v‖ PROVED.
  - K_E = 130 / 193 / 287 / 340 for G = 2.5 / 5.5 / 11.2 / 15 at q ≤ ½.
  - OPEN: the annulus pressure identity (m ≠ 0 boundary factor; fails at m = 0) and the E→interface cutoff constant.
- **61 Poincaré** (ACCEPT). The 1-D constants are rigorous (C_P ≤ 1.40 / 1.07 / 0.99 for p ≥ 8 / 16 / 32).
  - Per-element level 2 FAILS for the angular tail, so 47's element-local q₂ is unproved.
  - The global fallback needs Λ ≈ 49, which is infeasible. **The weighted identity (D1-b) is on the critical path.**
- **56 certinv2** (A-W-N). Structured and rigorous: tight ×1.000 on k ≥ 1, ×1.53 at k = 0, 24 GB, 2.7–4.5 h per harmonic at n = 3.75e5. The cost is still ∝ n²·b.
- **44 b row:** 7.6e4 → ≤ 8.1e2 (INDICATIVE). The MP proof must be redone for complex U; the tail extrapolation and radius sup are not bounds. The consistent target is 3.1e-11 (B_int includes 24's near-wall 6.34e3, OPEN).
- **50 arb:** d½ slots C-R per (k, Ω); large k OPEN. G_W = 3.95 is not certifiable; the certified threshold is ~3.5–3.8.
- **52 collar:** E_H ∝ k^{7/8}, so 43's ≤ k^0.75 condition is FALSE. The energy-route e-block is 3.94e2 (conditional on GP-E); carry 1.57e3 until D1 is final.
- **54 energy-tail fixes:** §1–3 accepted. New hole N1 (high-m traces at r = 100). §6 needs recomputing for 62's gluing.
- **62 gluing:** Schur-coercivity accepted; sectors retracted. **CONFLICT:** its Lemma (a) uses the −Δ pairing, while 54 uses −PΔ.

**Rejected or negative:**
- **57 D2** (REJECT as written). The coupled-core A makes Z₀(c←c) = 0, but certifying the inverse still needs all row sums.
  - Real cost 0.7–1.4e3 pod-h (up to 1.3e4), one row block 73 GB, and coupling above K_c = 25 is unaddressed (‖E‖ ~ 1e3).
- **60 G_W ≈ 10–12** (friction drag ~0.40–0.45 at Re 65, from memory, INDICATIVE). **K_GP = 287 is dead** and the sup-route tail needs K ≈ 700–800, which reinforces the energy time tail.
- **63 ‖A‖:** no certified value. Largest known block: exterior 3.88e3 (43 omitted it). The crude 𝔅_w is ~1e3, not 19.8.
- **64 Z₀/Z₂:** corrected rerun target 7.5e-13 to 1.3e-12, limited by placeholder time-tail coupling entries.
- **55 cost:** corrected total 0.8e3–1.4e4 pod-h; D2 is the largest line. The 0.13 TF rate needs re-measuring.
- **65 defect:** method accepted. The target is up to 400× tighter; the double-precision claim is unproven for the tail; the script has 3 rigor bugs.

**BLOCKERS (per the referees):**
1. The level-3 bridge / tail traces on [98, 100] (64 gap, 54 N1).
2. The demodulated core vs the physical tail (65 R1: tail coercivity fails).
3. D2 above k = 25, plus an affordable certified coupled-core inverse.
4. Time-tail coupling entries (not derived).
5. A0/A1: the border inverse (σ_min 1.84e-7) and the core blocks.
6. The weighted level-2 identity for the angular tail (D1-b).
7. The −Δ vs −PΔ pairing conflict (62 vs 54), and the annulus pressure identity (59).

### v16 amendment: homotopy w = 0.1 reached |R| = 9.6e-9 (St 0.13943502, drag 1.36216308), about 52 min per step. It is at the double-precision/GMRES floor, so "NOT CONVERGED" is only the tight tolerance. w = 0.2 is running.

## v17 (2026-09-28; docs 66–76, 11 work + 4 referees; REFEREE_LOG 66–67, 68–70, 71–73, 74–76)

**Blockers closed or reduced:**
- **A6 CLOSED (71, A-W-N).** The global weighted Level-2 is PROVED, so M = 603 suffices (not 4900). Notes:
  - Radial p ≈ 69 is needed on the h = 4 elements, beyond 61's p ≤ 64 certificate: extend it or split those elements.
  - The variable-M wall element (M_w = 263) needs the r = 1.5 nodal dofs of modes 264–603 to be core.
  - ‖T‖ ≤ 73.1.
- **A7 CLOSED (72, A-W-N).** The Stokes pairing ⟨Lx, −PΔy⟩ is used everywhere. The pressure identity holds for all m, and 59's m = 0 "failure" was bookkeeping (drop ψ₀(100) = 0). The cutoff constant is done.
  - Requires: core r = 100 traces move to the lift; wall-vorticity mode bookkeeping |m| ≤ M_w; certinv must run on the new core matrix.
- **A2 RESOLVED by design (67, A-W-N).** Core and tail are physical; demodulation is only for storing x̄ and evaluating F.
  - MAJOR: the cost of QF ≠ 0 (size ~‖f̃_top‖·C) is not booked.
  - The oblique split puts sin² into γ_Σ: element [4,12] must be split or its p raised ×4.
- **A1 REDUCED (66, structure accepted).** Trace lift plus Lemma 3′ (the tail's contribution to the r = 100 row is the Oseen potential of its own residual, so level 2 suffices).
  - Option (c) (tail-free edge) has no zero. Level 3 fails.
  - OPEN: the k ≠ 0 kernel constant, the lift inverse on the real annulus, and the unscaled exterior Lip rows.
- **A5 (70, A-W-N).** 1.84e-7 was never A0: it came from the unbordered operator.
  - Lemma B (kernel fill Â = A + uφᵀ) is PROVED. 63's A0 Schur formula is ill-posed at an orbit.
  - k = 0 drag-closure loop gain is unstable (1.02 at N20): certify k = 0 bordered by D.
  - Fixes: the Ŝ entry is −1; use Sherman–Morrison for the fill.
- **Wall block (73, A-W-N).** No wall-layer entries survive under the energy time tail. The target line is 63's E(ii), ≤ 1.1e-10, with the exterior block 3.88e3 binding.
  - The E(ii) replacement terms for A13 (47 §6) are still open. **52's e-block of 3.94e2 is RETRACTED** (63 wins: the slots come from certinv).
- **certinv2 v2 (74, ACCEPT).** k = 0 is ×1.0009 (Lemmas S and N). pod_bench.sh is ready; set LIMIT = 50. Parallel runs are deterministic only at an equal BLAS thread count.

**Still blocking:**
- **A3 D2 / coupled core (68).** Banded route needs B ≈ 30–33 at pod conditioning, ~3–10e5 pod-h, INFEASIBLE.
  - 75 needs ε ≲ 3e-3, i.e. the exact coupled core on ALL core harmonics (+×1.7–2.4). **Lowering K_E is now the key lever.**
- **A4 (69).** Coupling entries derived but written in the superseded −Δ / parametrix conventions. The NK rerun fails (Z₀ 12–74, Z₂ off by ~1e9). g←e is not derived. Redo in the 72 + 75 conventions.
- **θ_T window (75, ACCEPT algebra).** Non-empty only if ε ≲ 3e-3; optimal target 7e-12 to 2.1e-11 (bridge ×1.5 at Λ = 4).
- **Defect (76, ACCEPT).** Double precision is DISPROVED: double-double plus Galerkin refinement is required. Target 7.2e-9 (design); redo in 75's gluing.
  - **NEW BLOCKER:** collocation rows differ from continuum rows by O(1). The certified core / certinv L must be the Galerkin/continuum operator, or the gap must be shown ≪ 3e-3.

**Top priorities now:**
1. Lower K_E / an affordable coupled core (D2).
2. Galerkin vs collocation core.
3. Redo A4 in the unified conventions.
4. A1 at k ≠ 0.
5. The QF cost in 67.

## v18 (2026-09-28): x̄ strategy change
- The homotopy on collocation spec_core stalled at w = 0.35 because the harm preconditioner is built from pointwise-in-r products and goes stale. w = 0.1 and 0.2 converged to 1e-8; w ≥ 0.35 is garbage. homotopy2 (small steps, auto-stop) is left running as a lottery only.
- **DECISION:** x̄ is produced in the GALERKIN model the proof certifies (76: collocation ≠ continuum at O(1)):
  1. FreeFEM seed;
  2. project onto the SE Galerkin basis;
  3. Newton with the preconditioner from the same code path;
  4. go/no-go checks.
  Pipeline being built as doc 77 (scripts/gal/).

## v19 (2026-09-28): Galerkin modules built (scripts/gal/), plus docs 78–82
- **Galerkin modules** (each tested alone): gal_basis (C² SE, ψ = ψ_r = 0 at r = 1, r = 100 traces), gal_fourier (alias-free products, Fix(S) pack), gal_core (Stokes-pairing residual; manufactured-solution test 1.5e-12, spectral conv), gal_jac (FD 2.5e-14, Lemma B), gal_pc, gal_newton, gal_seed_ff, gal_seed_spec, gal_checks, gal_bc, run_gal.sh.
  - **INTEGRATION BUGS:**
    - newton/core vector-layout mismatch; pc lacks make_pc; core omits base vorticity and ignores Ω in boundary_rows;
    - test_pc diverges with the real Jacobian; gal_bc overwrites the m = 0 flux row; no thin lift element;
    - gal_bc row B (Oseen ring symbol) has error 3.8e-4 at k = 0.
  - Base flow ψ_base = (r − 2 + 1/r) sinθ.
- **78 time-tail unified:** c←g, t←g, g←t, g←g are exactly 0 in the joint Schur block. Needs collar constants ≲ 10, ε ≲ 3e-4, ℓ←g < 0.97. The time-tail space has no exact inverse unless ψ″(100) is free. First to fix: the (1+|k|) v-slot weight in 12.
- **79 outer edge:** Λ_R(k) ~ k^(-1/2). The ℓ²_k tail feeds the ℓ¹(1+|k|) exterior slot, so Z₀ = 2.78 (FAIL). Decision needed: switch the exterior to weighted ℓ² in k (s ∈ [¾, 1]; Perron 0.76–0.88). Lift inverse 108.7.
- **80 QF/oblique:**
  - QF 13× over budget, fixed by solving x̄ as a physical Galerkin element (77).
  - Wherever M jumps between elements, sin² collapses, so **global M = 603 is REQUIRED**.
  - Fix: 28 geometric elements with p = 64. n per harmonic = 1.82e6 (×2.5), which raises the certinv cost.
- **81 border/L2:** Lemma B′ PROVED; certinv2 API change specified. The drag-loop instability was a coarse-state artifact; the real risk is an isolated small σ of L₀ (6.9e-8), which varies with N. P1 certified to p = 96; keep the layout at p = 72.
- **82:** the A13 E(ii) replacement Z₀ algebra is PROVED. Needs f_c ≲ 1e-3 and a per-band tail loop bound. Defect targets redone under Schur gluing: Y 2.9e-8 to 8.6e-8, exterior slot 2.6e-12. Double-double prototype agrees with arb to 4.7e-32.

### v19 referee amendment (REFEREE_LOG 78–79, 80–81, 82)
- **78:** structure accepted; §8 numbers superseded. The four zeros are re-derived and hold.
  - g←P̃ = 0 is WRONG as written: Q_D pins P̃ only at r = 99, leaving a ∮₉₈ P̃(Av)_r term. Fix: Dirichlet at 98 too, or book it as a trace constant.
  - Under 12's (1+|k|) weight, E_x is infinite at α = ½ (needs α > 3/2), so the closure condition is unreachable as stated.
- **79:** accepted (indicative). The Perron value at the real K = 287 is 0.971 (not 0.76–0.88 at K = 100).
  - The weighted-ℓ² exterior switch is legitimate for 12's inverse bound, but it costs a reverse mismatch ~14 on exterior→core/T edges and needs α ≥ s ≥ ¾ (kills 78's α = ½).
  - BASIS_SPEC must add: ψ″(100), ψ₀(100) ∈ Ê at |k| ≥ K_E.
- **80:** A-W-N. The M-jump collapse is REAL, so global M = 603 is forced (while T_B is the bubble/nodal complement). The ×13 QF overshoot uses stale budgets (maybe ×1–4). Route P moves the cost to ‖(I−Q)F(x̄_G)‖ ≤ 9.9e-12 (unmeasured).
- **81:** §1 accepted (Lemma B′ proved; γ not yet computed). The §2 layout (M_w = 263, p = 72) is SUPERSEDED by 80. Rerun P1 on 80's 28 elements.
- **82:** the dd plan is accepted with corrections.
  - §1 premise false (L_EE is not exactly invertible, per 78 F1), so point A13 to 78 §4. §2 targets are stale.
  - defect_dd.py does not match production gal_core: gal_core now includes the base vorticity and the dd/arb copies do not, so the 4.7e-32 agreement is self-consistency only.
  - Unbounded dd pieces: twiddles, dd_recip/dd_const, Ozaki exactness, rounded Gauss nodes.
- The code review of scripts/gal was interrupted (not run).

## v20 (2026-09-28): p29 results
- **D-integrals CERTIFIED** (155/155 boxes, arb, 1 ≤ |x₀| ≤ 100): J1 ≤ 1.673, CBS ≤ 39.20, J2 ≤ 1.000, J2b ≤ 0.395, IW ≤ 1.585, IW1 ≤ 6.419.
  - CBS is loose (float ~13; it peaks at r ≈ 47–100 in coarse cells). Refine only if it binds.
- **Oseen masses:** the first run lost precision at prec 80 in the ρ ∈ [3,8] chunks and the full-range k = 100 runs (1e6–1e33, nan). Rerun at prec 256 with finer chunks (44 jobs, p29_logs2/) is in progress; 15/44 are clean so far.
- homotopy2 killed.

## v21 (2026-09-28) — partial round (interrupted), refereed
DONE+REFEREED
- 91 A13_V2: AMEND. Repoint to 78 joint block correct; f_c≤0.114 suffices (×ε); 63 patch lines correct. Must-fix: Lemma 91-T norm mismatch (λ_tc^B on L² vs σ_ct on Y_S). ρ̂=0.58 main row, 1.15 at Stokes-scale λ_tc^B≈1.11 → NOT closed; needs σ_ct on doc-80 layout + certinv r₁,r₀,λ_tc^B.
- 92 DD_BOUNDS: AMEND. Arithmetic rounding closed (twiddles, recip, consts, Ozaki sufficient cond; "iff" wording). NEW BLOCKER: numpy leggauss weights err ~1e-13 → arb nodes/weights/tables mandatory. T_R must be run-time. defect_dd.py:327 kΩ drops Ω_lo.
- gal_core/gal_jac: ACCEPT (base vorticity correct, Ω to rows, diagnostics, FD 4e-12). Must-fix gal_jac.py:316-317 silent Ω=0.44.
- gal_bc: AMEND. m=0 flux row fixed; Ω required. Row B still 3.9e-4 — "infeasible" claim overstated: exact DtN via Jacobi–Anger I_n(λR) is computable dense (2M+1)²; do M/R convergence study.
- gal_basis: ACCEPT (lift element, doc80 29 elems n=1452, BASIS_SPEC corrected).
- gal_newton: done (packed layout, quadratic on shifted problem); UNREFEREED; from-zero fails, needs seed.
- gal_checks/run_gal.sh/bundle.sh: done, UNREFEREED; s3 mem est 52.9 GB excludes pc → likely over cap.
NOT RUN (interrupted): A0 ext norm(83), A1 K_E(85), A2 M603(86), A3 collar(87), A4/A5 lift/g←P̃(88), B7 P1(89), B8 border(90), B9 k0σ(94), B13 QF(93), gal_pc fix, seeds, defect_dd sync, code review, E2E.
p29 rerun @256: 44/44 done, 21 BAD → precision not the cause (likely interval dependency / unstable Oseen kernel form); needs diagnosis (doc 95 pending).

## v22 (2026-09-28) — 15 work items + 7 referees (REFEREE_LOG "round v22")
CLOSED
- B7a P1 (89): arb-certified on 28-elem and doc80 (29) layouts; Q=0.1877027≤0.188 (margin 0.16%, depends on ASSUMED G_sym zone values of 54). Invalidated if L80f (97) adopted.
- 92 v2 dd tables/sync/kΩ/runtime T_R: ACCEPT (21/21 tests, dd vs arb 8e-31). Gap: gal_bc ssrc (scipy ~1e-9) treated exact — must book. Pod: dd_bounds.py runtime-prod once x̄ exists.
- gal_bc exact Jacobi–Anger DtN: ACCEPT (math verified; ≤2e-11 at M=384; needs M≳350). Row-B 3.9e-4 was the asymptotic ring symbol. gal_jac Ω default now raises.
- 98 g←P̃: trace-constant route ACCEPT (C_tr=0.664861 arb, ‖P‖=1 valid). But G_P=0.039 is at α=½; at α=1 → 0.665 ⇒ E_x<1.8 needed. F-2 (T rows ~119θ_T/θ_P) OPEN MAJOR.
REDUCED / AMEND
- A0 83: SPLIT norm (ℓ¹(1+|k|) below K_E, ℓ²(1+|k|) above) — proofs accepted (inverse carries over, algebra ≤3/2). Perron 0.966 with C_TA=2.35e4; needs z_ce≲0.07; K_E 160/200 values void. α=s forced.
- 84: NK FAILS everywhere at current constants; Z₀<1 needs ε<7.6e-7 at K_E=290; target ≤1.8e-18. Thresholds: C_TA≲15, E_x≲1.3(→<1.8 w/ G_P), L_ℓg<0.084, Lip rows ÷100.
- A1 85: Thm1 (mean-flow-relative) + Lemma 3L proved (model op, no interface rows). K_E≈105–150 plausible, but ρ₁ (80% of θ) unmeasured; C̃ needs certified |U_j| sups from real x̄.
- A1b 96: gluing lemmas accepted; band split DEAD in this architecture (no decay onset; 1e4–2e6 pod-h, TB RAM). Escalate.
- A2b 97: energy-orthogonal tail T⊥ → n 3.64e5 (×0.2), sin²=1 in energy pairing only; computable (layout/m only). Needs certified per-mode tail Poincaré + Q redo on L80f. Incompatible with 91's T*.
- A3 87: e←g 254→40.2 valid (5.29 needs own-slot replumb, OPEN); exact cancellation accepted. e←t 97.6→23.5 per-harmonic, 1.07e4 under SPLIT (conflicts with 99's 2.35e4; reconcile).
- A4 88: product form impossible (ℓ←g≳660); joint (g,ℓ) inversion Lemma 88-S (flat model). D=0.056 INVALID (used uncut source) — rerun. Oseen-lift E≈59 unjustified.
- 99 k≠0: C_TA 2.35e4; Λ_R depends on float far bound → REDUCED (needs arb). Lift inverse 108.5 only with M_L=3000 (604–2300 uncovered). Lip rows (J,t)+(c,t)=1.96e5, (t,t)=1.67e5.
- 91 v3: norm fix accepted (Lemmas 91-N/T′/E). ρ̂=3.38 on doc80; 0.84 variant invalid (ρ₁/ρ₀ not recomputed). σ_ct≥0.990 is lower bound only — strike from 63 patch. ρ̂<1 OPEN.
- 93 QF: route W ×0.66–2.4; route P needs K≥28–33 (K=28 fails at 1.9e-12). Targets redone; depend on C_TA/E_x.
- 95 p29: cause = arb bessel_k useless at |z|60–230; Hankel+DLMF remainder fix accepted. Must-fix: print .upper() not midpoints; float(.upper()) ulp. Then pod rerun of bad chunks.
- gal_newton: test_newton fails at roundoff (test bug). run_gal s3 BLOCKER: pc needs ≥1350 GB ⇒ silently identity pc.
NOT RUN: A2 memory plan (86), B7b γ_Σ (100), B8 border (90), B9 k0σ (94), gal_pc fix, seeds, code review, unshifted E2E, pod_bench.
VERDICT: architecture does not close at current constants — exterior (C_TA, E_x) and the coupled core (K_E/ρ₁) are the decisive failures; 84's thresholds are ×100–1000 away.

## v23 (item-by-item)
- 101: tail slot → ℓ²((1+|k|)). Removes ℓ²→ℓ¹(w) aggregation (proved, sharp). C_TA 2.35e4→681; Lip S_R ×38, T_L ×79; no reverse mismatch. Tail inverse transfers via 85 Thm1 with C̃_w=Σ(1+|j|)sup|U_j| (K_E ~×1.8). Still OPEN: C_TA≲100 (low-k Λ_R(1)=1931 dominates); rerun 83/84 Perron+Z₂; redo 93 targets in ℓ²(w).
- 101 REFEREED: L101-1/2 ACCEPT; L101-3 REJECTED (fatal): t is 47's spatial tail at |k|<K_E incl. k=0, not kΩ-dominated; weight commutator costs g_T·(…)≈5.9 ⇒ no tail inverse. Salvage w=1+|k|/M (M≳40): C_TA 9608/6628/4422/2573 at M=100/50/25/10 (×2.5–9 only); 71's g_T must be redone in that norm. (c,t) row improves ×100 under any weight.
- 102 NK rerun (even granting 101): FAILS. New loop t←P̃·e←t = 53 ⇒ Perron ≥8.7; G_P=0.665 must drop ×95. With P̃ own slot (not derived): ε*=1.07e-4, C_TA binds ×6.3 (need <108); best target 2.2e-15 (≤1.4e-14), ×70–450 short of 1e-12, now limited by core Lip/θ_e² × lift term. K_E=160 unavailable (ρ̂=4.97).
- C_TA item: NOT CLOSED.
- 103 P̃ slot: Thm 103-1 ACCEPTED — c,t,g←P̃ = 0 structurally (72's H has f·n=0 on ∂D; pressure drops out of D rows). F-2 absent. P̃ own row, A lower-triangular. BUT continuation of P̃ to 0 at r=100 costs ×99 at m=1 on e←g AND ℓ←g (MAJOR, referee) ⇒ Perron 3.44–3.53 at every ε. Lever: extend to 0 at r₂>100 (κ_ext(1)=31 at r₂=110, →10).
- 104 C_TA: time-weight route DEAD. Referee: plug-ins C′=0.25,G′=1 unjustified (sandbox suggests G′≳17 ⇒ κ≈44, Φ≈9e3). Laplace floor Φ≥476. Best case (float kernel, optimistic) 708 vs 108 needed.
- EXTERIOR COUPLING: OPEN; Z₀ fails at every ε in current architecture.
- 107 DELETIONS (refereed "107 deletions"):
  - B9 DELETED → absorbed into B8: B8 must report σ_min(L₀) with GAL_DTN=exact as a named check (81's ~4.4e-8 looks converged, traced to DtN closure rows).
  - B13 QF DELETED → B12: certify the QF/(I−Q)F split in arb (defect_cert.py is float64) or use full ‖F‖.
  - 98 F-2 + G_P DELETED (Thm 103-1; valid under Q_N). r=98 pin moot. ×99 on e←g, ℓ←g stays under exterior coupling.
  - Row-B symbol DELETED → pipeline: GAL_DTN=exact default + sync defect_dd.closure_rows; true-DtN gap needs a Z term (not only Y); high-m error and rank-58 pseudo-inverse unbounded; B12 to state whether r=100 closure rows survive in final F.
- 105 PARAMETRIX (refereed "105/106"): NK right-parametrix theorem PROVED, condition (1−Z₀−Z₁)²>2Z₂Y₀. Deletes collar, lift slot (+99 modes 604–2300), P̃×99, Ê interface rows, DtN rows — costs move into ring couplings z_ec,z_ce (OPEN). Commutators small (≤0.09) with wide log cutoff.
- 106: WAKE TERM is the blocker: 94/17/3.4/1.1/0.49 at k=0/1/4/16/64 (float). Referee: k=0 mostly weight artefact (transverse term; anisotropic wake weight → ~0.2, unproven); k≠0 GENUINE (wake deficit phase shift ~14.8/k at R₁=100).
- CRITICAL FINDING: all previous exterior Z₀ runs set eps_ext=0 (79 and all Perron values 0.62–0.92 are void). Every architecture so far used Oseen-about-e₁ in the exterior ⇒ blocked at low k≠0.
- NEW decisive item: exterior inverse of the linearization about the steady wake ū (ū₁ transport), in a wake-adapted anisotropic norm, per harmonic for |k| ≲ 50–100.
- 108–112 (refereed "108–112"): only algebraic/bookkeeping lemmas closed.
  - 111 k≠0 wake: ū₁-transport reference (WKB conjugation) removes the obstruction in a pressure-free one-way parabolic model (ρ≤0.013 all k≤100; C_ref 1.47). NOT closure: pressure (Leray −∂₂Φ) restores u₁→u₂ return path; need norms not ρ. Must-fix: signed kernels + pressure, report norms.
  - 110 k=0: anisotropic reweighting moves the problem (u₂←u₁ rises to ~20); block ρ 5.4/3.0/1.6 at R₁=1e2/1e3/1e4. Needs div-free/stream-function norm or ū-linearized reference.
  - 112 ring: z_ec,z_ce explicit (need ∇u only; pressure 0.35–0.5, not 1+2π); 105 §6.2 wrong (k-independent floor 0.7–0.9). 3rd-order parametrix legitimate (Z₂ cost ×50–100 uncounted). Π_c 0.08–0.15 at R₁=20,R₂=1e4 k≥1 but with stand-in core inverse (no base flow) — not evidence. k=0 fails in L² core norm (~1e4) → weighted k=0 core norm needed.
  - 108: Thm1 holds with Dirichlet at R₂ (ACCEPT); ρ₁ FD 1.50/1.09/0.84 at k=60/87/120; K_E≈126 (84–173) indicative; high-k core-side smallness (P4) open.
  - 109: ρ̂ survives parametrix; T* oblique tail ρ̂=0.86 conditional on g_T(T*)≤1.16g_T (unproved; else 1.89). Target ≈3e-11 with placeholder ‖C‖=3000 (clears 1e-12 iff ‖C‖≤1.66e4).
  - Unify R₂ across 108/109/112.

## v24 (docs 113–122, 10 agents + referee "113–122")
CLOSED (proved/accepted): 117-T/T′ (transparent-edge core ⇒ loop XY≡0, E³=0; 112/115 Π_c and 121's R₂ rationale are bounds on zero), 117-R form (real quantity = Dirichlet-edge reflection + defects), 116-1 (odd-order parametrix: Z₂×σ_m², m=3 suffices given 117), 116-F (floor = multipole pressure; reroute low moments to exterior: 0.74→0.15/0.043/0.013), 114-R + §4 no-go (no positive-weight abs-value vorticity norm works at k=0 — norm class only), 122-N structure, 119-N/S (P4 as posed FALSE: k-independent floor, wall-vorticity pressure term untouched by 116), 118-A.
INDICATIVE: 113 pressure-inclusive ū₁-transport reference ‖K‖<1 all k at R₁=100 (L²), R₁=30 k=1 via ‖K⁶‖. 122: plain Oseen only for k≳1.1e3 in the proof's weighted norm (106's 64 refuted). ⇒ nothing covers k<1.1e3 in the proof norm yet.
115: k=1 near-resonant; phase border kills translation mode but not Landau amplitude direction (×5–20 conditioning); forces coupled k∈{0,±1,±2} core.
120 RED FLAG: no Re=65 orbit exists; C̃≈1.02 extrapolated ×2.4 from Re=50 ⇒ K_E central ≈215 (134–>400).
121: (R₁,R₂)=(20,1e4) chosen but rationale void; target ≈1.7e-11 (worst 2.7e-12) needs weighted k=0.
REMAINING (priority): 1 Re=65 orbit (x̄); 2 bordered k≤2 core inverse incl. amplitude-mode conditioning; 3 k=0 exterior norm keeping sign cancellation (divergence-form/stream-function) + uniqueness; 4 k<1.1e3 exterior in proof norm with pressure; 5 reflection certificate + defect terms, then fix R₂; 6 reduce σ₃; 7 q*≤0.15 (118).

## v25 (overnight 2026-09-28/29): Galerkin pipeline — POD READY (referee GO, "2026-09-29 — Galerkin pod readiness")
- NEW gal_dns.py: time-stepper on the SAME Galerkin discretization (rows match gal_core to 1e-12), 3rd order, forked workers, --rowb-dt closure fix, --init prolong, robust abort/resume.
- FIRST Re=65 ORBIT (sandbox, 16 elems p=10, M=48): DNS → Newton polish |R|≈5e-11 at K=8 and K=16. St=0.14051327, Cd=1.390854. (/root/cyl/dnsval/pol_k8.*, pol_k16.*)
- gal_pc 'oseen' mode (per-k, m±1 coupling, exact low-rank closure); gal_newton GMRES restart 300 + deflation (stall cause), Re as real parameter, frozen DtN Ω-anchor recorded, memory guards.
- Canonical SIZE SPEC (doc80 label bug fixed); exact DtN default at M≥350; seeders packed + 28× wall-ω explained (spec_core's ψ=0 wall row).
- run_gal.sh: S0 DNS small → S1 Newton K=8→16 → S2 16,14,160,16 (DNS re-equil + Newton, ~30 GB) → S3 optional doc80 M=603 DNS only (no Newton: pc would need TB). Tests 84/84 + all script tests; smoke PASS from decoded bundle; resume after SIGTERM OK.
- Bundle cert/gal_bundle.b64 (sha prefix 9913df9fab5210b0). Runbook: scripts/gal/POD_RUNBOOK.md (copy at 77_GALERKIN_PIPELINE_RUNBOOK.md).
- LIMITS: production (doc80, M≥270) cannot be Newton-polished (pc memory TB) → S3 x̄ is DNS-accurate only (~1e-4 residual class). Proof-grade x̄ at doc80 still needs a matrix-free multilevel pc per k (OPEN). S3 memory/time modelled not measured; no pre-DNS memory check.

## v26 (docs 124/126/127, refereed "2026-09-29 — 124/126/127") — all AMEND
- 124 k=0 exterior: L²u=Ḣ⁻¹ω identity, L³ criticality (2.78/dyadic block), energy no-go CLOSED. But window ‖K‖ (0.69/0.42/0.25) says nothing about full exterior: reference inverse unbounded in this norm pair on unbounded domains; log growth fatal. Velocity-L² incompatible with 12/83 (Oseenlet not L²) → needs drag/lift border + lift to W norm. Rerun on real pol_k16 mean flow.
- 126 edge: Dirichlet reflection laws + relative-ε bookkeeping + 1e-3→4.3 explanation CLOSED. Exact-DtN edge is exact only for Oseen-about-e₁, not the wake operator (deficit ~0.2 at r=100, mismatch O(1)) ⇒ ρ_R≲1e-2 unsupported; R₂=100 provisional.
- 127: σ₃ uniqueness, A₃ identity, Lemmas 127-P/127-T CLOSED (Neumann model). Numbers used R₂=1e4; at R₂=100 Π_S≈0.2 at k=120, 127-Y gain not automatic; DtN edge changes pressure edge condition.
- POD: S0 DNS done (St 0.1405132, matches sandbox); S1 Newton running.

## v27 (docs 130–148, 19 agents; refereed "2026-09-29 — 130–133 / 134–137 / 138–141 / 142–145 / 147/148/patch")
CLOSED/CERT: 130 Lemmas R,Z (bordered k=0 space; negative result ‖K_rr‖≈2); 131 energy uniqueness k≥k* (H¹₀; needs decay lemma for W-sup class); 137-F algebra (fix circular step); 138-P Robin pressure edge (γ=0.673) + 127-Y correction; 139-L algebra; 142 Lemma F + far-region arb (not end-to-end arb); 144 G_sym for pol_k16 (Q=0.10175, margin 85%) — must rerun on production x̄; 145 sin²_min≥0.7387 all 604 modes (T_B fallback); 147 ssrc arb, velocity form, chunked Ozaki, p29 outward rounding; tests 37/37, 5/5, 18/18.
KEY FINDINGS:
- k=1 near-resonance = one phenomenon: time-mean image of trivial Floquet mode + genuine amplitude mode λ₂≈−0.013 (1/|λ₂|≈65–140) ⇒ core needs a 2-D border (phase + amplitude).
- k=0 exterior: ‖K_rr‖≈2 on whole exterior (production term u₂∂_yū₁); <1 only R₁≳3e3 (Gaussian-wake extrapolation). k≥1 proof norm: total row <1 only k≳10–16 at R₁=100; k±1 vortex-street coupling unmodelled before.
- Edge: Oseen-DtN edge at R₂=100 reflects ~2e-3/4e-4 on two tested forcings (no all-data bound; edge-ring 1.4e-2).
- q*>0.267 ⇒ route B dead; T*_L gives ρ̂=0.86 only by shifting cost into ‖C‖.
- Resolution: S2 fails (angular 1e-4 in Y, radial 1e-1 pairing); doc80 M=270 K=28 ≈3e-7–2e-6 (unrefined radial) — far from budget 1.6e-14–2.2e-11 (σ₃≈60.5). Min polishable size needs TB pc; gal_pcmf per-k ring blocks marginal at M=270, infeasible at 603.
- Must pick: one k=0 space, one Ω, one edge type (Dirichlet vs DtN) across 130–140.
SIDE BUNDLE NOT READY (147 referee): 15 GB cap unenforced, watchdog kill fails under nohup, CPU collision with S3 workers, stamps after failure. Patch v27: runbook <SUM> placeholder.
- v28 item: gal_checks St/drag window fixed (Williamson ±1%, st-tol 0; drag sanity-only). Refereed CLOSED. Pod: don't edit run_gal.sh mid-run; rerun checks manually with the new args.
- v28 item: side bundle fixed (watchdog/pgid kill, stamps on success, no pinning, S3 pause, SIDE_GB=8 because gal_newton guard is cgroup-wide). Sandbox-tested; refereed CLOSED.
- v28 item 36: DNS saturation = amplitude (1e-4) AND period stability (1e-5); tests 18/18; refereed CLOSED. Ships in next gal bundle (don't patch run_gal.sh mid-run).
- v28 item 37: 154 AMEND (2-D border = deflation only CONFIRMED; r≈29 consistent; "forces all-Hilbert" downgraded to DECISION unless k=0→k≥1 reverse coupling ũ⊗v_k in weighted-sup is shown impossible; reconcile R₁=20 vs ≈32; Ω interval → [0.4355,0.4375]). 161 AMEND (formula = 105 NK in AF form, reproduces; not booked: A₃ (1+‖E‖)² price, Z=0.5 assumed, ℓ² band sum vs ℓ¹(1+|k|); inputs void under 154's H⁻¹ core norm; M 257–299 < 350 needed for exact DtN; K 19–22 < 141's 28). Must-fix: rerun 161 in 154's norms.
- v28 p29 CLOSED: all full Oseen-mass families certified (outward-rounded), table in doc 29 addendum. Side C (S2 certified defect) FAILED — diagnose.
- v28: Ozaki dynamic-range fix (exact big/tiny split + power-of-2 rescale) refereed CLOSED; pol_k16 certified defect: sup ≤6.57e-11, l2 ≤1.97e-10 (float said 8.6e-12 — float underestimates ×8). S2 certified defect: rerun side stage C with new bundle.
- v28 item 9 (doc 170): Thm 1 with exact Oseen-DtN edge CLOSED in continuum (exterior enstrophy identity cancels the interior inflow flux; numerics: Herm(−νX+½C) ≥ 0.276 on visible subspace, k=0,1,16). Booked: U≠e₁ at R adds ≈+0.67 (w_R=0.2 plug-in); discrete DtN invisible (upstream) subspace non-dissipative → #7/#15. k=0: 3 quadratic profiles P_dd,P_dl,P_ll defined (E⊗E flux ∈L² but ∉L¹); closure lemma stated, cross-term L¹ bounds OPEN. Must check 108 Thm1 is vorticity-form. Self-refereed (no agent).
- v29 item 9 (doc 170, refereed, AMENDs applied). A: Thm 1 CLOSED for |k|≥K_E with the velocity traction DtN (E′) (same constants; edge mismatch booked +0.67, ε=1 plug-in); the pipeline's Cauchy-data coupling (E) leaves a [p] edge term; NEW item: (E′) rows for |k|≥K_E; gal row A lacks M₀ω (→#7/#15); c_A under DtN OPEN. B: Lemma R⁺ + Bernoulli removal PROVE Q_ij ∈ H_σ, so 154 I7's profile span is unnecessary (rel. S_A). IND constants at R₁=30: Q_dd 1.26, Q_dℓ 0.51, Q_ℓℓ 0.007, ring 0.043; cross ‖K_Ed‖ 1.74, ‖K_Eℓ‖ 0.12 (K_rr-class, qualitative).
- v29 housekeeping: GitHub backup CLOSED — packets 001 and 002 pushed by the user from a separate chat. Future pushes handled there.
- v29 item 40 CLOSED (refereed, AMENDs applied): 154 paper fixes. I_Ω = [0.4355, 0.4375], Ω_lo = 0.4355, wide fallback [0.4355, 0.442] until an M≥350 root exists, 2 DtN anchors. R₁ = ρ₀ = 20 is the parametrix radius; exterior R₁^eff ≈ 32. I1 downgraded to DECISION (hybrid unrefuted; reverse coupling unchecked). I4: binding M = max(350, defect M). I8 → 170. I7 profile span withdrawn; cross term conditional on Stein–Weiss. Still to do: 161 needs the matching M sentence (goes with item 27).
- v29 item 10 (doc 171, refereed): c_A under H-DtN/Ω_e: |m|≥3 PROVED c_A^e ≤ 1.581 (exact; → 1.225); |m|=1,2 PROVED NEGATIVE (γ=1, exterior Stokes paradox), so 138 S2's DtN-edge Π_S is unsupported at |m|=1,2. DECISION: Dirichlet at R₂ for |k|≥K_E (c_A=5.26), DtN for |k|<K_E (108 §2.2); 170's (E′) route SUSPENDED. OPEN: c_A for (E′) on D₂; Oseen-restricted-class lemma (1-D Bessel). NEW: 138 Π_S at |m|=1,2 needs redoing.
- v29 pod check: M=270 at s2_k8 Newton (work dir /workspace/gal_run270). Side C failed again: RangeError (product of two table components 2^-494×2^-500 < 2^-900, S2 M=160). FIX: FLUSH 2^-448 (refereed ACCEPT), bundle 90f0c6d8ad19890b; relaunch C only.
- v29 items 9+18 (doc 172, refereed). Edge split: Dirichlet at R₂ for |k| ≥ min(K_E, 120), so Π_S is Dirichlet-edged: 0.217 (k=120) → 0.021 (1e4), a_k +0.84 at k=120 (OPEN: 119-U/Π_c recheck at k=120–200). NEW: full-D(A) Dirichlet c_A = 5.693 (121's 5.257 was class-restricted); DIRECTIVE to rerun 108(v)/85/127/72. κ₁ fine grids: bordered ≥ 6.84, ≈ 7 IND (coarse 2.6 was ×2.7 low); DtN ε₁ ≤ 4.5e-3; Dirichlet R_e(k=1) = 300 dead, R_e = 1000 ε₁ ≤ 1.0e-2. ε₀: REDUCED to the absolute form δ‖C^T‖_{→S₁}; blocked on the certified k=0 core inverse (items 20/36).
- v29 item 9 CLOSED (doc 173, refereed, IND): the Dirichlet-edge Π_S changes 119-U's a_k by ≤ 1.8 % at k ≥ 120; item 11 NOT needed. NEW GAP (significant, IND): at the R₂=100 layout (S₁=[37,50], ℓ=0.30) 119-U gives y = sup a_k = 9.7 (k→∞) … 48.9 (k=120), not 138's floor 1.03; R3 Z₂ loss 0.029–0.0015 vs 0.42 (conditional on sup-y and the ρ_R′ carry-over). Routes: (a) ring-decay bound for q_f∇χ₁ plus a separate ψ-piece bound; (b) wider S₁; (c) a larger core.
- v29 route (a) (doc 174, refereed): Lemma 174-A PROVED — potential part of the high-k ring commutator ≤ 2.34‖f‖ at S₁=[37,50] (119-U crude 9.65), 1.08 at [37,90]; Dirichlet-edged harmonics. Remaining OPEN: Lemma V (vortical smallness on S₁; wake-streamline form, since advection gives a phase not decay) and V′ (potential-field transport). Given V and V′: y ≈ 3.5 (k=120, incl. Π_S), R3 loss ≈ 0.14 (vs 0.0015 crude, 0.42 assumed).
- v29 Lemmas V/V′ (doc 175, two referee rounds, v3). Exact identity λu = ∇Φ + E on S₁ PROVED; V′ PROVED form; V (weighted ω decay) PROVED modulo ρ^ω = ρ. Corrected 174: core-Nu pressure A′(1+C̄ρ₁+Ḡρ₀) dominates. Route (a) FAILS at k ≲ 150 (y stays 48.9); with route (c) k₁ = 200/300/10³: y = 11.4/7.5/4.5, R3 loss 0.022/0.043/0.093 vs 138's assumed 0.42. Levers: localized transport (Lemma 3L), far-edge term, wider gap/S₁.
- v29 transport lever (doc 176, refereed; AMENDs applied in v2): Nu = ∇·(Ū⊗u+u⊗Ū), so the core transport's ring effect is A_div·2C̄ρ₀ with A_div = 0.067 (PROVED, m-sup scanned) instead of A(C̄ρ₁+Ḡρ₀) ≈ 9.3. Sharp split REJECTED and replaced by a smooth cut (s=36.6, w=0.6). PROVISIONAL (IND): k₁ = 200/250/300/10³ → y = 7.8/5.2/4.3/2.9, R3 loss 0.041/0.076/0.097/0.164 (138 assumed 0.42). Binding: data term A′ ≈ 2.36 (layout) for k ≥ 300; outer region + ρ₂ for k ≤ 200.
- v29 items 9–11 (doc 177, refereed). Item 10 CLOSED: c_A = 5.693 for every full-D(A)/E use (Agmon ×1.0406 → into L at item 28); only split-imposed ω(R)=0 classes keep 5.257; Π_S rerun; K_E unchanged. Items 9 and 11 REDUCED (not closed): Y_b = 0 for |k| > 2K (hypothesis: x̄ is a degree-K trig polynomial), so the k ≥ 120 band enters only via G_max and ζ. OPEN: ζ(k≥120) keeping Z ≤ 0.5 (Dirichlet ρ_R≈0.2–0.25 × y≈49 breaks nilpotency), lower bound G_core ≳ 300, A₃ off-diagonal bound, ‖C_k‖ at k≥120, θ. Route (c) unneeded only if these hold. NEW, SERIOUS: 138/161 σ₃ for bands |k| ≤ 56 used y = 1.03 (a floor), so 161's budgets are not upper bounds; reopens item 28, with a_k from the certified core inverse (item 24).
- v29 doc 178 (refereed): NEW GAP CONFIRMED. At R₂=100, y_b = ‖E_{c→e}‖ has only proxy Schur upper bounds of 151/134/130/80/29/12/11.5 at k = 0/1/2/4/8/16/≥32 (112 already had a ≈ 100 at (20,100)). 138/161 used 0.736 (R₂=10⁴) and 1.03 (a floor), so 161 is UNSUPPORTED at R₂=100 (proxy estimate ×~10³). Items 9/11 subsumed (G_core condition fine; ζ(k≥120) ≤ 0.5 not provable with a Dirichlet edge). DECISION NEEDED; recommended (A): direct measurement of y_b (k ≤ 16) with the real mean-flow core at R_D=100, including the ψ/pressure commutator. Alternatives: (B) R₂ ~ 1e3–1e4, (E) no ring split at k ≤ 2–4 (whole-domain certified inverse), (F) wake-mode bordering, (D) wake-aligned ring.
- v29 doc 179 (option A, refereed): DIRECT y_b (real mean-flow core, R_D=100, S₁=[37,50], solenoidal norm, L² core data): 0.69–0.83 for k≥2 (plateau = the iΩk commutator); 8.0 at k=0; ≥14.4 at k=1 (phase-bordered; resonance with the mean-flow eigenvalue −0.0054+0.4395i). The gap is real but ≥×28 on 161's Y_core (not ×10³), conditional on the norm question: y^sol vs full (Y_e gradient quotient? X₀ border) and L² vs H⁻¹ data (y biased low). Items 9/11 remain OPEN: ζ(k≥120) majorant 0.2·x·0.69 = 0.69 > 0.5 with proxy x ≈ 5, so a direct x_b measurement is needed. Levers: the 137 two-dimensional border at k=1; a wider S₁ for k=0 (y₀ → 2.4–2.8).
- v29 items 27/28 (doc 180, refereed). 27a CLOSED (IND): T*_L obliqueness cost ‖E‖_a = 1.9–2.4 (≥ 1/sin, one-sided), ‖C‖_a = 1.6–2.2 on L80f. 27b/C3 OPEN: the two-level Schur (sufficient) fails at k ≤ 100 (q = 1.4–2.5, no Lt decay) and passes at k = 289/Lt 8 (q = 0.905) only with a ×10 loss; nested full-L T*_L is block-triangular but moves the problem to an infinite tail; the analytic fallback loses ×57. 28: ρ̂ on L80f = 0.879 at ratio 1 (composites λ_tcB 0.941, κ_c 0.048); L80f threshold ratio ≈ 1.14; measured T*_L ratios 1.00–1.18 (Lt-unconverged, k mismatch), so MARGINAL. The 91/109 recursion constants (fk.MAIN, K=290, Λ=6.025) are pre-154 and must be re-derived.
- v29 item 28 follow-up (doc 181, refereed): the L80f T*_L ratio vs Lt jumps from 1 at a k-dependent Lt (under-resolution); it is ≈ 1.15–1.19 at k ≤ 100 (Lt 12–16) and still rising at k ≥ 200, with Mq +3–5 %. NOT converged. At the recursion's native K = 290: ρ̂ ≈ 0.81 (ratio 1) to ~0.96 (ratio 1.19), marginal, on stale pre-154 inputs (resp, g_T, Λ, fk.MAIN). The K-scan was invalid (K frozen in bandY3; K = 240 patched gives 1.21). Item 28 → REDUCED. The open question is whether 154 keeps the joint T⊕Ê block at all (moved to item 29: re-pose ρ̂ in 154's frame before any rerun).
- v29 pod: M=270 (16,14,270,8) Newton it 3 |R| = 4.4e-8, St = 0.13895600, Cd = 1.363501, Ω = 0.4365431628. St and Cd are identical to M=160 (0.138956 / 1.3635) to 6 digits, so St is converged in M (IND). ~85 min per iteration, 30.6 GB. Side C relaunched with bundle 90f0c6d8ad19890b (status pending).
- v30 doc 182 (refereed): item 4 CLOSED NEGATIVE (no k=1 border lowers y₁ ≈ 14.5; 2-D border degenerate, cond 2e17) → goes to item 29. Item 5 PARTIAL: y₀ 8.6 → 4.9 [37,60] / 3.9 [37,70]; DtN reflection at ρ_c=60 open. Item 6 ANSWERED: L²-sol output; correct quotient-data y plateau 1.42 (179's 0.69 was biased); plateau = Leray tail of truncated data. Item 7 MEASURED: x(k≥16) 2.20 (quotient) / ≤0.005 (compact stream). Items 9/11: FAIL (0.62) under current field partition; CLOSE (≈2e-4) under the stream-function partition — conditional on adopting it in 105/154, explicit m=0 log-mode treatment (c_χ 2.4–4.3), and k≥120 extrapolation.
- v30b: STREAM PARTITION ADOPTED (105 amendment, 154 §1.1; backups .bak_v30). Direct y/x on Π-data (N192): y = 7.5 / 14.3 (k1 ph) / 0.47 / 0.083 (k16) / 0.047 (k90); x = 31 / 13 / 1.9 (k2, grid-sensitive: 0.02 on N96) / 0.0015 / 0.00027. 179's 0.69 plateau was the m=0 field cut. Items 9/11: majorant ≈ 2.5e-5, CONDITIONAL on rigorous k=16 bounds, monotone k≥120, R_D truncation bound. New opens: X on m=0 non-decaying data lemma; δΩ/ζ + bordered rows on Π-data; c_χ(m=0) rigorous; x(k=2,3) grid resolution.
- v31 (in progress, unrefereed): c_χ RIGOROUS closed form (interval): m=0 ≤ 5.824, m≥1 ≤ 1+2.5615/√m. X-on-m=0 lemma CLOSED structurally (Π₂y−χ̃₂Py = ψ∇^⊥χ̃₂ compact in overlap → Y_e local-L² slot). R_D truncation: x saturated for k≥1 (<2%, XRMAX 45/60/75); y m=0 exact via S0, m≥1 factor ≤1.13. x(k=2,3) RESOLVED: grid-increasing (2.67/0.90 at N384), wake eigenmodes r≈33–39 near 2iΩ,3iΩ → item 29, not 9/11. Discrete-exact norms (ring-reduced dense): y(16,N96)=0.07941, x(16,N192)=0.001560, x(90,N192)=0.000274. Π-data k=1 phase border: y=14.8, |δΩ| functional norm 0.125 (N192). OPEN: k≥120 decay lemma (analytic); y exact k=16/90/240/960 and x 240/960 running.
- v31 doc 183 (refereed, AMENDs applied): c_χ ≤ 5.8239 PROVED (closed form, interval). X on Π₂y (incl. m=0 non-decaying ψ) PROVED (ψ∇^⊥χ̃₂ into Y_e local-L² slot). δΩ on Π₁-data = 0.125 (FLOAT, N192; N96 check pending). Item 4 CLOSED NEGATIVE (tested borders). Item 6 CLOSED (design + IND). Item 7 CLOSED (IND) for k≥16; k=0/2/3 → I2/29.
- v32 doc 184 (2 referee rounds): RING GLUING MEASURED DIRECTLY (loop2.py, pair space, stream partition, IND). k≥2: m=3, σ₃ ≤ 2.2, ζ₃ ≤ 5e-3. k=1: with 105's ζ column (was omitted in v1 model) m=7, ζ₇ ≈ 2–4e-3, σ₇ ≈ 9–19 (ρ(E₁)≈0.25). k=0: m=7, ζ₇ ≈ 0.02, σ₇ ≈ 21–24 (ρ≈0.32). 138's σ₃(k=1)=61 superseded. 161 rerun at σ_core=24: packed-|R| allowance 7.1e-9 / 1.8e-10 / 5.3e-12 (C 470 / 3000 / 1.72e4), M 245–289, K 18–21 (×6–8 better). Residual gap NOT yet executable: needs Thm 116-1 restated for odd m=7, a size-comparable defect norm (ydefect.py packed |R| not comparable), K≈20 Newton reach, radial defect at 16,14, C_core (pod trr_core coupled 16), certified defect. I2 (X̂₀ existence/bound) unchanged OPEN. Joint T⊕Ê not addressed.
- v33 doc 185 (refereed): BASIS-INDEPENDENT RESIDUAL built (strongres3.py: full untruncated F, weak ‖PF‖ in L² mod gradients, converging from below). pol_k16: in-space 0.12, angular tail |m|>48 0.27, time tail 7e-8 → continuum ‖PF‖ ≈ 0.30 (unrescaled √2π; no r^a) vs Galerkin |R| 4.8e-11. 140/161's Y is a test-space seminorm → 161 must be re-posed on ‖PF‖. Spatial (angular+radial) is the bottleneck; M-decay slow at M ≤ 48 (pre-asymptotic). DECISIVE POD RUN queued (strongres3 on M=160/270 orbits, POD_PENDING). K binding at budget level untested. I2: H⁻¹ (flux) data test INCONCLUSIVE (grid ×2.4 unconverged; mean flow only to r=100).
- v34 doc 186 (refereed): strongres3 v2 gives a two-sided residual bracket on [1,100] (lower: weak sup; upper: LS distance from gradients), factor ÷√2π fixed. pol_k16 ‖PF‖ ∈ [0.117, 0.142]; budget Y₀^max ≈ 1e-13…2e-10 → 9–12 orders gap on pol_k16; pod M=160/270 decisive (v2 script). Open: Gap A (m=0 harmonic), Gap B (r>100 extension), r^a weight at k=0, certification. I2: N384 grid-converging; x(k=0) with H⁻¹ data grows ≈+4 per unit log r (3.6/5.9/7.0 at XRMAX 45/75/100) — possible GENUINE log divergence (Stokes paradox) → evidence against X̂₀ bounded in (H⁻¹ data, L²-mod-grad output); route: weighted/hybrid k=0 norm (group A, 154-I1) or open-boundary k=0 solver.
- v35 doc 187 (refereed): 154-I1 DECIDED → hybrid k=0 norm (weighted H⁻¹ ‖rψ_f‖ on r≤R₀=200 + group-A far-wake inverse beyond; 154 amended). I2 RE-POSED, NOT CLOSED. Referee: the α-saturation test is trivial (not evidence); the r¹ weight costs ~1e4–1e5 on physical Reynolds stress, and the drag momentum flux means the physical k=0 data are likely NOT in the class without an explicit drag/flux border (H9). Open: H1 annulus weighted inverse, H3 R₀ matching, H4 Reynolds-stress map (expected to fail without H9), H5, H6 gluing in weighted norms, H8 output norm/C¹, H9 drag mode, H10 α choice, H11 certificate.
- v36 doc 188 (refereed): I2 under hybrid α=½: H10 α=½ (decided); H4 structural PROVED-form: ‖Δ⁻¹curl div‖ on L²(|x|) = 1.6963 exact Mellin formula (float Γ) → H4 reduced to H4′ (|x|^{1/4}-weighted row or W-sup row in k≠0 X-norm); H9 REDUCED: data need a 3-mode border (m=0 constant, m=±1 dipole tails from ψ(1)=0) — quadrupole fine for α<1; H6 gluing at k=0 in weighted norm contracts: ζ₇≈0.05–0.07, σ₇≈80 (IND). BLOCKER: H1 needs the mean flow on r∈[100,200] (group A needs R₀≥200 at Re=65) → EXT-XBAR first. Open: H1, H3, H4′, H5, H8, H9 border, H11.
- v37 doc 189 (refereed): EXT-XBAR UNBLOCKED (float path): new env GAL_R in gal_core/gal_dns (default 100 unchanged); R=200 smoke DNS→Newton PASS (10,6: |R| 4.1e-10). defect_dd m=±1 source bug (hard-coded R=100) FIXED. Pod run queued: GAL_R=200 S0 19,10 / S2 19,14 M=160. I2 reduced to the transmission problem H1+H3 on [1,200] ↔ group A; H4′/H5/H8 bounded-domain with R₀^α…R₀^{2α} losses (×14–200) + trace terms (OPEN to evaluate); H9 OPEN: 1-mode border (sinθ/r doublet; m=0 const & cosθ killed by Fix(S)). Production at R=200 would need M≈380.
- v38 doc 190 (refereed): H9 REDUCED: doublet tail coefficient c(f) = −(1/2π)∫s·y(1−1/r²) (BVP-verified), |c| ≤ 0.50463‖r^{1/2}G‖ (exact); rank-1 border f = f̃ + c f_b; |m|≥2 exterior boundary-harmonic correction ⇒ ‖r^{1/2}ψ_ext‖ ≤ 4.48‖r^{1/2}G‖ (|m|≥2). Open: m=1 weighted 1-D bound, decay citation (G=o(r^-1), ∇G=o(r^-2)), certified X̂₀f_b; k=0 data must use lab-frame flux (G=0 on wall).
- v39 doc 191 (refereed): H9 weighted bounds complete: m=1 tail-free map ≤ 1.8 (circle 1 + Hardy volume 0.8), all modes √(4.48²+1.8²)=4.83 on G̃=G−cG_b (+ border factor); open: decay citation, X̂₀f_b. 'α=0 inside R₀ removes losses' REJECTED — losses moved (inner inverse grows ~log R₀, ≈10 at 200 extrapolated; edge feeds m=0,1 back). Weighted route stays live; inner-inverse R₀-dependence to be measured on the R=200 orbit.
- v41 doc 192 (refereed): 116-1 holds for all m (uniform m=7 chosen; ‖E⁷‖≤‖E³‖²‖E‖, σ₇≤σ₃+‖E³‖σ₄; border-row commutation S7 unverified). Ω-column sign CLOSED (given OM1 = e^{+iτ} coefficient). k=0 σ in budget tabulated (σ 24 vs 80: ×11). Π_S |m|=1,2 already decided (172). 119-U k=120–200 replaced by direct ‖E‖≈0.01–0.015, σ₃≈1.007 (N96/192/384 converging; Stokes layer unresolved → IND). Stein–Weiss cross terms REDUCED: needs a wake-admissible norm on k=0 v (v∉L²) + Oseenlet near-field sup.
- v42 doc 193 (refereed): S7 CLOSED (E(K)⊂K on the Ŷ kernel incl. border rows; add: E maps Y→Y). Stein–Weiss cross term IND: exact Oseenlet u=D[e₁g−∇ln r/2π−ν∇g], sup_{r≥1} r^{1/2}|u| ≤ A=D/√(4πν)=2.4927 (grid, rising to A), constant 2·1.6963·2.4927=8.46 on r≤R₀; deferred items listed. 119-U high-k resolution MERGED into 9/11 (Stokes layer unresolved; needs the localized decay lemma). k=0 σ route PENDING (R=200 orbit).
- v43 doc 194 (refereed): high-k decay lemma attempted — energy Steps 1–3 sound (split u = f/iΩk + u₁ removes the plateau; ‖u₁‖₋₁ = O(k^{-3/2})); Step 4 REJECTED (‖ψ‖ not controlled by the solenoidal H⁻¹ norm: harmonic kernel ⇒ c_eq=∞). Items 9/11 remain OPEN; repair via a local vorticity estimate between ρ_b and ρ_c′ (moments of ω₁) or full H⁻¹ + Bogovskii constant. Also: wall trace term (f∉H¹₀), exterior Stokes paradox, certified g.
- v44 pod: side stage C DONE (v41 Ozaki fix held): CERTIFIED Galerkin defect of s2_k16 (16,14,160,16, Ω 0.4365431528): sup ≤ 5.4962e-10, l2 ≤ 2.0535e-9 (rigorous rounding bound 2.7e-19; float said 2.0e-11 → float underestimates ×28). Row A 1.67e-11 = arb-vs-float wake source (orbit solved with float ssrc). Note: this certifies the test-space (Galerkin) residual only; the continuum ‖PF‖ is the radial-limited 7.4e-3…3.8e-2 (185/186). Also: Re=65 group-A Γ values rerun in arb with D = C_d = 1.3635 (λ₀=0.98, transferred): Γ 1.7019, Γ_g 4.0086, Γ₁ 2.4103, b0_A 18.37, Z2_00 2.447 (formula evaluation; group-A referee disputes on Γ₁ stand).
- v45 doc 195 (refereed): decay citation — NO 2-D exterior large-data theorem exists (Eiter 2020: n=3 exterior/small data; arXiv 2312.10878: 2-D ill-posed in critical class; Galdi 1506.02945: near-critical only) → REPLACED by Lemma 195-I (r^{1/2}G, r∇G ∈ L² ⇒ IBP boundary terms vanish), reduced to H4′. Trace/extension Ladyzhenskaya on [1,R₀] with live trace: ‖g‖²_{L⁴} ≤ 2.828‖g‖‖∇g‖ + (7.348/R₀)‖g‖² — CLOSED. Group A consolidated as Theorem A (conditional on A-i…A-vi); arb rerun at D=1.3635: Γ 1.7019, Γ_g 4.0086, Γ₁ 2.4103 (disputed), b0_A 18.37, Z2_00 2.447.
- v46 doc 196 (refereed): H4′ row = r^{1/2}-weighted H² on k≠0 harmonics; product/decay estimates with per-pair constant ≈3.0 — REDUCED (gaps: ∇v wall extension, ū⊗v terms). Price: weighted k≠0 inverse ×≈6–12 at k=1,2 (order of magnitude; R=200 orbit can pin k=2, not k=1). H1/H3, border solve, H11 and Theorem-A (A-iii, A-vi) remain blocked on the R=200 orbit; A-i, A-ii, A-iv, A-v are multi-round analysis items.
- v47 doc 197 (refereed): H4′ Gap 1 CLOSED (inversion reflection; ‖g‖²_{L⁴(r>1)} ≤ √2‖g‖‖∇g‖; C_L ≤ 3.89/pair). Gap 2 structure OK but OPEN (needs sup r^{1/2}|∇u₁|, measured r^{1/2}|u₁| ≤ 0.84 on r≤100; 100–200 from R=200 orbit). (A-i) tail lemma written at Re=65 but NOT closed: margin must pay the similarity cost (net m ≈ 0.21 for φ ⇒ M-factor ≈ 4.8; still positive), and the Re=50 constants (f₀ sups, C_τ, C_mv, η_b, skew-weight params) must be recomputed at Re=65; BS loop to redo.
- v48 doc 198 (refereed): Re=65 group-A inputs recomputed at ν=2/65: sup f0 1.931, sup φ0 2.007, C_τ 2.04, C_mv 10.0 (drift 0.94 carried from Re=50). (A-i) with p=1: m=0.163, M-factor 6.13 at η_b=5.48 (kept; larger η_b worsens b0). Margin positive; constants OPEN (drift, off-wake rate 5.6, traces). BS loop 0.734<1 (inflation 3.76), conditional on LkJ@Re65. H4′ Gap 2: sup r^{1/2}|∇u₁| ≈ 0.66 on r≤100 (IND, near-wake max converged, far wake not); r>100 OPEN.
- v49 docs 199–204 (6 work agents + 2 referees). 199: C_mv = 8.465 CLOSED arb (the "1.71" is the heat Duhamel kernel sum; 198's 10.0 withdrawn); LkJ@Re65 4.669, BS loop ≤ 0.71 (inflation ≈3.4; kernel consts mpmath); 1.25777 factor CLOSED; off-wake rate 6.369 CLOSED; η_b = 5.58 (m 0.213, Mf 4.71, b0 factor 2.03e4) — REDUCED (c=0.423 uses heuristic C_τ). 200: uncapped W CLOSED for chain constants (trace conversion ×6.47/×14.16; ASM rows OPEN); E_int odd-class cancellation C_BS 0.2706→0.176 (needs Fix(S) ball); 7.9e-4 claim REJECTED for b0 (trace part non-zero at τ₀) → interim ≈2.9e2·Lip_int, still binding; A-ii Z2_par 2.69e3 OPEN (Y ≤ 1.34e-6); A-iv REDUCED (~0.04D indicative); A-v slice lemma t·N₁ ≤ 0.484 CLOSED IND. 201: Hardy-with-trace CLOSED; exterior map constant C_Y ≈ 11.1 IND replaces 1.6963 in cross terms; orbit sup r^½|ū−e₁| = 2.2485 > A; Stein–Weiss 2√I_W = 13.9 REDUCED/IND; H9 via f_b := L₀v_b ACCEPTED (border cost ≈110.6/unit G, needs H1 injectivity); H5/H8 REDUCED to formulas. 202: Mellin constant ≤ 1.69950 CLOSED (arb; conditional on 188's Plancherel reduction). 203: 194 Step 1 corrected (k ≥ 64); wall trace CLOSED; Lemma P repairs Step 4 (REDUCED, float); decay ~k^{-1/4}, bound ×3900 over measured → items 9/11 OPEN (need local estimate for 120 ≤ k < ~5e5); Stokes paradox k=0 only. 204: budget algebra CLOSED; removable conservatism ≈3–6 orders; real residual gap ≈3.7–8.7 orders → angular M ~150–250 needed regardless; inv_norm_probe.py ready (POD); analytic outer row alone cannot fix truncation (exterior nonlinearity ~0.1 at R=100) → glue to Theorem A at R₀=200. Oseenlet sup cert relaunched (target 1.65), running.
- v50 docs 205–210 (6 work + 2 referees). 205: Z2_par 2.69e3→1.31e3 via exact Grönwall (arb; REDUCED, needs C_T̃ in poly weight) ⇒ Y ≤ 7.19e-7(1−Z1)²(1−η) DtN; no closed-form far-wake ansatz works (defect 7.8e-4) ⇒ Y_A = K_tr·Y_int (POD); ε_ell ≤ 0.0253 D (coef fix 2→1; needs dipole projection, 1.0365@Re65); δ_p row REJECTED (used r∂_r; must be D_p = x∂ₓ+(y/2)∂_y) → C_τ/η_b/b0 pending remeasure; uncapped-W rows specified (C_u^W missing). 206: BS loop ≤ 0.6943 CLOSED arb (conservative g 0.7040; Re65 entrainment coefs fixed); slice lemma t·N₁ ≤ 2φ(1)=0.4839415 CLOSED analytic. 207: Fix(S) CLOSED (ω_k(x,y)=(−1)^{k+1}ω_k(x,−y)); trace part C_free 0.0327 IND → E_int 3.05·Lip_int, still binding on Neumann routes (DtN stands); cancellation covers k=0/even k only — odd-k (k=1) back-reaction constant OPEN. 208: annular Ladyzhenskaya 198.1X² CLOSED (was 866.9); H8 W-sup route rejected (stay L⁴); m=1 constant 1.8 for general G CLOSED; C_Y 11.1–11.7 IND (rigorous fallback 74; arb needs x̄ evaluator); w_c design weight, |c| ≤ 6.20‖v‖_W; Y is L²-type ⇒ tail gain 66 CLOSED. 209: G3 PROVED (structure); certified pol_k16 constants U∞ 1.3895, g_f 8.2634 (wall element only; else ≤3.91), C_χ 1.1936/4.130 (203's values were not bounds); Lemma P |m|≥13 REDUCED; gauge: core ψ(1)=0 matches, y_direct2 zero-flux ⇒ E(120)≈0.014 for wrong m=0 problem; s2_k16 constants POD. 210: Lemma 210 (frozen Stokes split) PROVED frozen; with certified g_f/U∞ x·y ≤ 2.0 only from k≈156 (free-flux gauge, the correct one) ⇒ [120,156] OPEN (fix: per-element g); free-flux N₀/N₁ uncomputed; N₁~k^0.2 needs |D|^{1/4} pairing; ×3.4 unexplained; pod210.sh bug fixed (shift 2, +0F mode).
- v51 docs 212–215 (refereed; 211 mid-k bottom agent STOPPED by user — not done). 212: δ_p (correct D_p) OPEN — R=100 data don't converge beyond r≈40 (POD redo on R=200, spectral velocity); downstream reduced to δ_p (δ_p=2.51 ⇒ C_τ 6.80, c 0.759, η_b 6.25, B 1.04e5; B out of X while δ_p ≲ 60); ε_ell = 0.0255 D (projection onto G⊥, c_h 1.2346@Re65) REDUCED; C_T̃(poly weight) 4.10 ⇒ λ₀ ≥ 0.37 ⇒ Z2_par 2.66e3 (205's 1.31e3 WITHDRAWN) ⇒ Y ≤ 3.59e-7(1−Z1)²(1−η) — binding/marginal. 213: k=1 E_int REDUCED (binding with uniform-Oseen odd-k DtN, marginal with deficit-coupled; b₁ unmeasured); C_free 0.0327 IND; 205's m₂≡0 parity slip ⇒ V-a not adopted; C_u^W ≈ 61 on r≤R₀ (IND); 7 assembly files edited (.bak_v51); w_c = κ_b/N_in DECIDED. 214: Lemma P all m on δ∈(0,0.1] CLOSED; α 26.05, β̂ 14.50, γ 13.56 CLOSED (26.0/13.5 were not bounds); whole-plane trace lemma CLOSED; exterior Lemma P REDUCED (test space; fallback C_χ 9.062, Λ_S 24); 105 gauge text FIXED. 215: Oseenlet sup r^½|u|/D ≤ 1.608232 for ALL r≥1 CLOSED (arb, 3.9 s); old slow cert killed.
- v52 overnight docs 211, 216–224 (10 work + 3 referees). MID-K: 211 Lemma 211 (radially weighted pairings g(r)z_S, U(r)∇z_S, U ≤ ∫g) ⇒ x·y ≤ 0.99 at K=120 in 0F ⇒ band [120,156] CLOSED (IND) (referee: 216's 4.88 is a valid-but-loose bound; 211 right). 216: |D|^{1/4} pairing Lemma PROVED; Lemma M (large m) PROVED for N₁ only (N_U m-cutoff ~215/430, spot-checked flat, not proved); arb y_S(0F,m=0) = 0.25288 at 838 grid pts (use Ω_lo → 0.25303). 217: ×3.4 RESOLVED = loop2 pair-space θ=0.3 (0.014 = θ·y); E(120) in 0F = 0.254 ≈ frozen 0.253 (sharp); 203's ×3900 → ×215. Items 9/11: core band 120 ≤ k closed IND; exterior threshold K ≥ 4.1e5–9.8e5 (222) still OPEN below that. 222: E_{e→c} test space = core V(D₂) DECIDED; exterior C_χ 4.130, Λ_S 16.497 rigorous; Π₂-leakage flag OPEN. 223: Oseenlet gradient sup r|∇u_D|/D ≤ 3.96662 CLOSED arb; mean-flow far sups CLOSED; k≠0 street beyond r=200 OPEN; orbit sups on [100,200] POD. THEOREM A: 218: ∫S̃ routing CLOSED (structure; f_σ column OPEN); D_τ measured 8–35·D̂ (IND, unconverged) ⇒ ε_ell ≈ (0.0326+0.0127 D_τ/D̂)D̂, Neumann defect up to ~0.8 ⇒ b0_A ×~4.7 (PLAUSIBLE) — 212's 0.0255 withdrawn. 219: trace lemma PROVED ⇒ C_T̃ 2.735 ⇒ Z2_par 1417 (arb) ⇒ Y ≤ 6.68e-7(1−Z1)²(1−η) (margin lost if ×4.7 holds); larger R₀ not worth it. 220: C_free ∈ [0.032336, 0.032565] CLOSED arb (closed-form b_n, Lemma 1, Wendel tail); C_u^W cyl ≈ 56–61 IND. 221: c_r = 21–27 (not 1) ⇒ C_res 4.67e-2 ⇒ k=1 E_int BINDING (confirmed by 224 cross-check); Lemma BX PROVED under H1–H6 (conditional on δ_p); (T-a) needs interior Gaussian trace output. β FLAG: 221/referee use Lemma T β=10 ⇒ Gaussian rate 0.154η²; 197 set β=13 ⇒ 0.2η² — reconcile which β the Re65 Lemma T uses. 224: production row A has NO exterior-vorticity source for k≠0 (confirmed); deficit-coupled k=1 DtN module gal_dtn_k1.py + gal_bc_k1patch.py (selftest PASS IND; domain-length non-convergence of S noted); C_res ≈ 0.26δ_prof + 3.2e-3 ⇒ needs orbit's own mean wake (δ ≲ 1%) to reach marginal; pod cmds fixed (export GAL_R=200).
- v52a pod (2026-09-30): R=200 orbit s1_k16 (19,10,48,16) converged |R| 4.9e-11, St 0.145337, Cd 1.455707 — FAILS the gal_checks (e) window from 00_THEOREM (St [0.1395,0.1415], Cd [1.37,1.41]); R=100 orbits (St 0.14054, Cd 1.391) pass. strongres3 on R=200 (r≤100 only): in-space lower 0.104, dominated by k1 (R=100 24,14: 2.4e-3) ⇒ R=200 run radially under-resolved (19 elements on [1,200]). The earlier reading "R=100 orbits 3–5% off from the cut-off" is WITHDRAWN as unestablished: the gap may be R=200's resolution. Decisive test: R=200 with ≥32–38 radial elements. Probe γ(16,14) = 14.355. usup209/strongres3 stopped at r=100 (need range flags).
- v52b pod (R=200 orbit s1_k16, 19,10,48,16; IND orbit, p=10): certified base-flow sups — g_f (Gfull) 8.5798 (wall cell [1,1.004]; pol_k16 8.2634), ≤2.5508 for r ≥ 1.323 (pol_k16 ≤3.91), ≤0.0890 on r ≥ 100; Gsym 4.2924 / 1.2248 / 0.0461. usup [100,200]: U∞_G ≤ 1.138, Λ0/Λ1 ≤ 0.174/0.175, Λ0′/Λ1′ ≤ 0.115/0.116, G_ω ≤ 0.143. strongres3 on [1,200]: in-space lower 0.140 (k1 0.14 dominant), angular tail 0.154, total ≤ 0.218 (r≤100 only: 0.104/0.105/0.156) ⇒ k1 wake field under-resolved (degree and/or angle). p=14 rerun 19,14,48,16 in progress (decides St 0.1453 vs 0.1405).
- v53 docs 225–232 (8 work + 3 referees) + errata (203/209/210: ×3900 → ×215, 0.014 = θ·y). MID-K: 225 Lemma 225 (|D|^{1/2} pairing) PROVED ⇒ m-sup finite (m0 212/434); m≥1 sweep IND (unconverged +23–49%); T/K monotone PROVED; Lemma K covering PROVED (needs IND N0,N1). 226 Lemma 226 (m=0, 0F) PROVED; arb N0/N_g/N1/N_U at 11 k-points CLOSED (core N0 3.8675, N_g 5.730, N1 10.663, N_U 3.479; ext 4.514/7.527/14.95/7.829 — ext N_U loose ×2). BAND [120,156] verdict (referee): pol_k16 weights x·y ≈ 1.43 (passes); R200 certified 3-zone weights (g_f 8.58 on all of [1,1.323]) x·y ≈ 4.0, passes 2.0 only from K ≈ 143 ⇒ band bottom REOPENED pending the R200 per-cell g file (needs core N_g ≲ 6.5, i.e. g < ~4 by r≈1.15) and a tighter ext N_U; m≥1 still FD. THEOREM A: 227 f_σ column CLOSED (def + arb consts); C_LT ≤ 1.44877 CLOSED arb; D_L quadratic ≈ 84·‖q‖_e·D̂ ⇒ Neumann defect ≈ 0.87 at t=1 even at ‖q‖_e min 3.62, ≈2 at ‖q‖_e≈9 ⇒ Neumann step FAILS/marginal at all t (loss from per-‖q‖_e f0 sups ≥7 vs physical ≈2.2; need f0 sups certified in D-units) — OPEN, serious. 228 β=13 single tail lemma CLOSED (221's β=10 was a copied label; flag withdrawn); exact margin replaces 0.04η²+0.4 (B 1.08e5 @δ_p 2.51, 2.48e14 @33.4); skew threshold ln B < 57.76 (√2 cell factor), BX δ_skew ≤ P e^{−115.5+2lnB} (≤e^{−49}P) — mpmath, conditional on δ_p ≲ 64. 229 C_u^W points CLOSED arb (61.50 at (200,0)); full sup POD (cuw_pod.py needs 4 fixes: strip separation, NaN guard, 1e-12 margin, cache/OOM); cylinder terms CLOSED except strip (A IND). LINEAR INVERSE: 230 Π₂-leakage rank-one per mode PROVED; c1 = 1.342 only if exterior test space is 0F (stream-variable run gives 5.52) — rigorous c_χ 5.824 ⇒ exterior K* 1.24e7/1.98e7; 231 true operator X_A (U extended by 0 in cylinder) PROVED, B_w≡0, Lemma W′ PROVED; thresholds 4.12e5/6.38e5 before leakage, ~7.2e5/1.12e6 with c1=1.342. EXTERIOR: 232 Lemmas H/M/O CLOSED for the production centre (not the true street); k≠0 exterior sups ≤ trace values at r=R (POD trace232); deficit-perturbation route fails k≤32; w_A gradient row sup W|∇w_A| ≤ 8.01a+4.71e+2.83e_α PROVED (inputs REDUCED).
- v53a doc 233 (unrefereed): R200 per-zone g profile (8.58/8.22/6.46/4.89/3.85/3.27/2.55 on [1,1.004,1.05,1.1,1.15,1.2,1.323,2]) ⇒ band x·y at K=120: 2.37 (FD) / 3.12 (arb-scaled); target 2.0 CLOSED IND for K ≥ 125 (FD) / ≥ 134 (arb-scaled); 2.5 met for all K ≥ 120 (FD). Band bottom [120,124]–[120,133] still OPEN; levers: per-cell profile inside [1.004,1.1], exterior N_U local solve, arb226 with R200 weights (POD).
- v53b pod: probe γ on R200 orbit (19,10,48,16, N=244801) = 28.19 (R=100 16,14: 14.36); GMRES stopped at true_rel 5.8e-4 (vs 6e-8 on R100) ⇒ γ IND to ~cond·6e-4; 22 psd_chol clips (one null direction per Gram, as before).
- v54 docs 234–243 (10 work + 3 referees) + housekeeping (232 q₁ relabel, usup range 100–200). THEOREM A: 234 drag part A·G was missing from 227's D_L^quad (confirmed); f_D sups in D-units CLOSED arb (2.193/0.940/1.097/1.070 at D 1.3635); remainder IND (sup ≈0.55–0.93, includes ~0.2 flux-mismatch artefact), rigorous remainder still per ‖q‖_e (lossy) ⇒ Neumann step REDUCED: closes iff t = D_τ/D̂ < 18.5 given a signed remainder bound; IND t ≈ 1.4–2.8 (237) passes. 235 f_σ quadratic: use reading (C) ⇒ Y ≤ 6.21e-7 at t=1; v_σ non-decaying ⇒ potential completion required (constant O(√ν|μ′|)) — REDUCED; pressure-transport piece OPEN. 236 β=13 audit in arb CLOSED (E_max −135.52; B certified; ln B < 58.57 / 57.76); labels relative to per-‖q‖_e c. 237 linear/Lipschitz split: B_lin = 3.47e3 δ_p-free (REDUCED; Z1/Z2 labels to fix); Grönwall tail lemma PROVED ⇒ BX holds to δ_p ≈ 166 (static); DRIFT-TERM ERROR confirmed in 205/212/228 (drift acts ∝0.4|η|, was subtracted flat) — static range shrinks to δ_p ≲ 10, T_G route required; δ_p planning ≲ 5 (IND 2.46–3.47). MID-K: 238 Lemma 238 (m≥1 split) PROVED; arb m≥1 at 17 k-pts CLOSED (regular part); FINDING: with C¹ smoothstep cut every frozen-ring constant is +∞ in the chain's norm (H⁻¹ vorticity vs H¹₀ tests; δ′/surface term) — mid-k chain 216/225/226/233/238/239 OPEN until C² cut (smootherstep) + redo m=0, or pairing restated in Y_c; core outer-wall BL at r=100 for m≥1 ⇒ FD sweeps not upper bounds. 239 k-cover via Olver/DLMF 10.40 PROVED: N0 ≤ 3.876/4.526, N_g ≤ 6.133/8.058, N_U ≤ 3.670/7.986 for all k ≥ 120 (m=0, CUT=3 inputs); band (pol_k16) x·y 1.434 at K=120. LINEAR INVERSE: 240 0F convention SETTLED (core test space; BASIS_SPEC; gal_bc must be fixed at m=0 else free-edge 1.40899); c₁ = 1.34235915305 CLOSED arb; 105 edited to adopt X_A (bak_v54) — INCOMPLETE: must add the K-split leakage z_K (241). 241 Π₂ m-tail Lemma 241-T PROVED, m≤20 arb CLOSED; B_w replaced by z_K (split factor 249.5, rigorous but lossy; c_χ is L²→L², 230 misused) ⇒ exterior K* = 2.13e6 (W2) / 3.11e6 (W0) REDUCED (supersedes 240's 1.12e6); lever: per-mode L²→Y_c Π₁ constant on [20,34.7]. EXTERIOR: 242 true street beyond r=200: energy route with deficit in operator (Lemma E, γ₁ ≈ 4.8e-3 IND; fails at R=100) REDUCED; Lemma M′ NOT CLOSED (upstream x→−∞ integral) ; nonlinear coupling Θ ≈ 0.27·(b₁/0.3)² — with b₁ ≈ 0.86 Θ ≈ 2.2 > 1 ⇒ OPEN, coupled k=1–3 enclosure (POD) needed. 243 a₀^W row for w_A: W|u₁| ≤ 0.9438 N0 uniform (CLOSED formula, IND const; 213's growth was the data class); e_α ≤ 32.6–47.1 N0 REDUCED (row ratios are gain bounds; σ≠0 — street Reynolds stress unbounded); Lemma G ≈ 102 N0 REDUCED; collar and x<R₀ region OPEN.
- v55 docs 244–252 (9 work + 3 referees). MID-K: 244 C² smootherstep cut ⇒ frozen-ring constants finite (Lemma 244.1 PROVED); certified m=0 CUT5 (core N0 4.227, N_g 6.292, N1 11.756, N_U 3.943 at k=120; k-cover ∀k≥120: N0 ≤ 4.236/4.955, N_g ≤ 6.734/8.900, N_U ≤ 4.150/9.736); band pol_k16 x·y 1.858 at K=120 (margin ×1.043; y_S still C¹ ⇒ ≈1.90 est.), model D (R200 profile) fails 2.0 for K ≤ 142 — OPEN. 245 m≥1 CUT5 arb at 17 k CLOSED + k-lifting between grid points (Lemma 245.1) + √(K/k) absorption PROVED; its m=0 scaled values superseded by 244; lever = ext m=0 S-local N_U (×2.27 over FD). THEOREM A: 246 234's loss mostly from ‖q‖_e normalisation; Lemma SR (slice rows) CLOSED, L¹ inputs POD; Kármán ⇒ data zero net flux CLOSED; flux F_tr − D → Q; Neumann threshold t < 13.9 (rigorous structure) — the relevant t at R₀=200 is UNMEASURED (31.1 was ring [20,40] on R100; 1.4–2.8 was δ_τ^q data-only) ⇒ POD. 247 f_σ potential completion (exact Oseen; C² ramp for endpoint log; flux c_r → Q) W-sup 0.16–0.35 IND; ΔZ2 tail 303 at t=1 (235's 63.9 was ×4.7 low) ⇒ Z2 ≈ 1780, Y ≤ 5.40e-7(1−Z1)²(1−η); pressure-transport identity ACCEPTED (decay lemma OPEN). 248 M[f0[x̄]]k1 moved into A†'s tail block (legit; Z1=0 only for diagonal block — off-diagonal core↔tail terms OPEN); B_tail = 3.40·B_lin; C_mv(4.855) = 9.460 (199's 8.465 covered only |η|≤3 — latent defect; 5.58 case 9.851, still inside 2.03e4) ⇒ B_lin 3.88e3; κ_d 0.094 IND; new row E0 OPEN; C_g 4.51 IND ⇒ ln B < 64.41. LINEAR INVERSE: 249 c_z = 12.8852 CLOSED arb (L²→Y_c Π1 on [20,34.7]) ⇒ split factor 249.5 → 12.885 ⇒ exterior K* 7.86e5 (W2) / 1.22e6 (W0) REDUCED (ring consts still C¹); 105 edited (K-split parametrix, z_K in tails; bak_v55; markup fix needed). EXTERIOR: 250 Kato step CLOSED; Lemma M″ (smoothed σ) CLOSED as lemma, hypothesis inf Ū_x ≥ 0.834 on U OPEN; negative finding's reason corrected (real obstruction = boundary trace at θ=π, not drift); k=1 factor 3.48 (1.42 IND). 251 Lemma G(σ) formulas CLOSED; BOOKKEEPING: group A's k=0 data INCLUDE the street's Reynolds stress ⇒ N0 ~ A₁², not residual-sized ⇒ sup|∇w_A| ≈ 0.04–0.08 on r≥200 — recommend subtracting an explicit Oseen response to the Reynolds forcing (REDUCED); collar splice + U barrier CLOSED as lemmas; Biot–Savart on U OPEN. 252 St/Cd window: not in 00_THEOREM (ledger misattribution), prize needs no St range; proposed window [0.135,0.150]/[1.30,1.50] ACCEPTED (edits listed, not applied); domain vs element-density confounded (FreeFEM small/large 0.1395→0.1442 supports domain effect); SIDE FLAG CONFIRMED: group-A chain uses point D = 1.3635 (small-domain FreeFEM) — orbits give 1.391–1.456 ⇒ PPL_D must become a certified interval and all agrp scripts rerun.

- v56 CORRECTION (to the v52a line above): the (e) window "St [0.1395,0.1415], Cd [1.37,1.41]" was a pod CHECK_ARGS command-line override, NOT from 00_THEOREM (00_THEOREM l.26 is indicative only and contains no window; string appears in no repo file — 252 §1 row 6, Referee R12). Window now [0.135,0.150]/[1.30,1.50], tol 0 (262); both R=100 and R=200 orbits pass it.
- v56 docs 253–262 (10 work + 3 referees). D INTERVAL: 253 D ∈ [1.36,1.47] adopted (true-drag enclosure OPEN; 254's δD_R may push effective amplitude to ~1.33 — show no row needs a D lower bound); Lemma M (monotone in D) sketch ACCEPTED; scripts *_Dint.py. BS LOOP FAILS at D=1.47 with core R=6: 1.125 (λ0 .98) / 1.150 (λ0 .95, direct) — rescue core R=7: loop ≤ 0.941 on the interval (after fixing hard-coded T/Zn in arb206_loop) ⇒ final weight R=7 (core factor 457, b0_A 20.5, Z2_00 2.74) — every R=6 consumer must be rerun at R=7 (OPEN); Z2_par (0.15,6.5) fails threshold → 1457 (two-phase) / 1486 (R=7); Γ1 2.85, b0_A 23.3 at D=1.47 (R=6). 255 B enters only via δ_skew (verified) ⇒ B_tail rerun changes nothing (Γ1 2.428/2.890, b0_A 18.52/23.52 at D 1.36/1.47); block-wise off-diag Z1 ≈ 6e3 REJECTED; whole-line treatment ⇒ Z1_offdiag ≡ 0 but core Z1_Mr ≈ 0.89 (D 1.3635), likely >0.95 at 1.47 — LIKELY FATAL unless residual-only f_r rows are small (OPEN, serious); 255's loop-by-scaling refuted. 254 Reynolds-response column w_R := 𝓛_A⁻¹P⊥S_R (deficit operator) ⇒ w̃ data residual-sized (bookkeeping CLOSED); block-triangular A (price 1+Lip0k, ≤3.2); w_R model sizes IND, rigorous chain ×8–300 loose ⇒ w_R must be enclosed on the pod; δD_R ≈ 0.0105 A1². 256 E0_D ≤ 1.38048 D CLOSED arb; remainder lemma PROVED (inputs POD); Lemma DL ∫p_q dy = −∫T11 dy ACCEPTED (H1 REDUCED); c0 = 0 argument needs one more line; c_r row defined. 257 C_g Oseen-kernel REDUCED (absorption assumes finite weighted grad sup; τ=2 region exceeds budget); G_V REDUCED; inf Ū_x ≥ 1 − 0.112925·D − a_U ⇒ u_* = 0.834 impossible at D=1.47 ⇒ adopt u_* = 0.80 (k=1 factor 3.63); 250 §5–6 rewritten (row 5 of §0 still to fix). MID-K: 258 y_S at C² CLOSED arb (0.27718; cover 0.2819); 259 ext N_U tightened 9.57 → 6.46 (cover 6.483) CLOSED; COMBINED BAND (referee): model B x·y 1.544 at K=120 (margin ×1.157) REDUCED; model D ≤ 2.0 only for K ≥ 138 — OPEN on [120,137]; ext m≥1 N_U now binds (6.486). LINEAR INVERSE: 260 all ring consts at C² CLOSED arb (c1 1.346474, C_χ 4.798/1.365); z_K Y_e slots e_z 3.7645, c_ee 12.04 (new term) CLOSED, flux slot on r≥50 OPEN (blocking K*); K* 1.39e6/2.17e6 REDUCED; split z_K at ρ_b (105 edit needed). EXTERIOR: 261 dipole lemma CLOSED; a_U REDUCED — needs N0 ≲ 0.018 (referee fix) — met by w̃ under 254's split, but w_R on U must be bounded (model 9e-4 passes, modulus 4e-2 fails) and ω_R oddness checked. 262 St/Cd window [0.135,0.150]/[1.30,1.50] APPLIED (00_THEOREM, gal_checks, run_gal.sh, API.md; bak_v56; py_compile/bash -n pass); ledger misattribution corrected; 105 markup fixed; ⟨FINAL⟩ deg-14 placeholders pending.
- v57 docs 263–265 (core Z1). 263: only f_r − (f_D − AG≈0) enters Z1_Mr (PROVED); w_R split does not remove the data part from the linearisation; Z1_Mr = 0.754/0.896 (D 1.36/1.47, stand-in rows F0ʳ .382, F1ʳ .425, B0ʳ 1.334, C_∂τ = m2) vs loop tolerance z < 0.051 (sequential reading, correct) ⇒ NEUMANN ROUTE FATAL at R0=200 (IND; rows are R=100 stand-in). 264: 263/264 same quantity (reconciled); T̃ = full Q(AG,·) CLOSED structurally; fallbacks: (a) alone at R0=200 rejected (Γ1 6.95, b0_A 68); (b) R0≈400 works for the base chain (Γ1 1.72, b0_A 13.1 at D 1.47; with (a): Γ1 2.27, b0_A 17.9) but loop tolerance at 400 not computed and needs an R=400 orbit; (c) row rebalancing useless (diagonal floor). 265: GRÖNWALL FOLD — ∂τ term into κ = 1+e^{−τ/2}f (valid), drift at level 1 without Γ_g (core; tail needs sup|ηb| row), level-2 Grönwall with decaying a(τ) (a(τ0) = 0.72/0.78 < 1) ⇒ Z1_Mr → 0, Γ1 1.38/1.46, removes the Neumann obstruction; Γ, Γ_g ×1.04–1.07 / ×1.28. REDUCED — R0=200 viable iff: rigorous c_d ≲ 1.8 in L²_w (crude 3.04 fails; BINDING), f_r rows at x ≥ 200 (POD), sup|ηb| tail row, loop rerun with window constants frozen at a(τ0) (0.402/0.566 used a_eff — not conservative), Z1/Z2 reassembled with Γ_g ×1.28. Fallback: R0 ≈ 400.
- v58 docs 266–268 (core Z1 closeout attempt). 266: c_d ≤ 1.451011 CLOSED arb (sharp √2; 264/265's 0.943 was the f-ladder — optimistic; assumes X = pure OU norm, else 2.03); tail row is B_w = sup e^{τ/2}|(w′/w)b| ≤ 3.5 B0 (sup|ηb| infinite). 267: loop with window constants frozen at a(τ0) FAILS; time-dependent window constants PROVED (grid sup IND, reads ~1.7% low) — R0=200 loop fails for D ≥ 1.42. 268: free Schur rate r ≤ r0 (min near 0.415) CONFIRMED; folded time-dependent loop at D=1.47, c_d 1.451, core R=7: R0 200 → 2.15, 250 → 0.68, 300 → 0.356, 400 → 0.170, 500 → 0.11 ⇒ VERDICT: core Z1 closes (Grönwall fold, Z1_Mr ≡ 0) for R0 ≥ 250; minimal SAFE R0 = 300 (passes rows ×1.5), ROBUST R0 = 400 (rows ×2 → 0.28); R0=200 only if true f_r rows at x ≥ 200 are ≲ 0.45× the R=100 stand-ins (POD). At R0=400: Γ 1.523, Γ_g 3.561, Γ1 ≈ 1.22–1.25, b0_A ≈ 11–12, folded Z2_par 1296, Y ≤ 5.80e-7(1−Z1)²(1−η). Interior consequence: new orbit on r ≤ R0 (≈23 el/M≈59 at 300, ≈26 el/M≈68 at 400; ×2.2 / ×3.9 R=200 cost), re-certify all R0-dependent items; dd_bounds.py hard-codes r ∈ [1,100] (defect already at R=200).
- v58a doc 269 (unrefereed): keep-R0=200 levers. a(τ0)=0.829 at c_d 1.451 (72% base-chain ε0 terms); single-row levers insufficient; row decay law structural only (φ(200) 0.51–1.65; ≤0.45 not derivable); L3 window-resolved Schur row cuts loop 2.27 → 1.34 at D 1.47 (REDUCED; check ρ_q reading vs r8b B1) ⇒ R0=200 survives iff true rows at x≥200 ≤ 0.72× stand-ins (0.79× at D 1.452); passes at D 1.36 already. Next lever: entrainment term (39% of loop).
- v59 docs 270–271 (unrefereed). 270 UNIFIED τ-FRAMEWORK for group A (re65/agrp_unified.py): one decaying-ε profile, one Grönwall pass; worst window is always [τ0,τ0+1] ⇒ loop set by 1−a(τ0), no time weight helps; loop (stand-in rows, c_d 1.451, R=7): R0 200 → 0.662/1.071/1.197 (D 1.36/1.452/1.47), 250 → 0.30–0.43, 300 → 0.19–0.24 ⇒ R0=200 passes for D ≤ 1.42; needs true rows ≤ 0.805× stand-ins over whole interval; ROBUST choice R0 = 300 (0.55 at rows ×2). Window constants/Γ1 CLOSED (directed float); Z-reassembly SUPERSEDED; 199 §2/206/253 b0_A superseded; 205/212 ε_ell and 199 §§1,3–5/236 R=7 reruns still OPEN. 271 UNIFIED FAR-FIELD STREET: coupled all-k similarity framework (causal/Volterra); Lemma G2 (two-exponent Duhamel, resonance gain 26.65 vs 62) PROVED; Theorem U (Perron-root contraction in graded norm) PROVED; Lemma P (ω_R odd, conditional) PROVED; contraction only for A1 ≲ 0.35–0.53 (IND; modulus 0.08) ⇒ for realistic A1 (0.86–1.63) needs Theorem U′: POD enclosure of harmonics k ≤ K_c (1/3/6 at A1 0.3/0.86/1.63) with Γ_core ~1–3 unshown; E_int k=1 cause removed (REDUCED to Lip·‖γ1‖ ≲ 2.4 + b1); Θ REDUCED to q<1/U′; w_R → k=0 block of the fixed point (POD). Decisive POD: A1(R0), c_J, c_N from the R=200 trace.
- v59a referee 269–271: 269 decomposition CONFIRMED; L3 per-window Schur row PROVED (κ_j sum = ρ_q² exactly; conditional on r8b B1 Schur test centred on output window). 270 table/thresholds CONFIRMED; label downgraded to "float with monotone enclosures" (not directed rounding); headline uses QT (REDUCED; Hilbert const 3.4 CITED) — without QT: loop R0 200 → 1.246, 250 → 0.455, 300 → 0.259 (rows ×2: 0.572) ⇒ R0 = 300 holds with or without QT; R0=200 OPEN (rows ≤ ~0.8×); Y at 250/300 carries four R0=200 summands (REDUCED). 271: causality/solvability holds only for the model operator (frozen-x local Biot–Savart); G2 CLOSED; Theorem U CLOSED (abstract; majorant misses 1←3 via x̄−2 and k≥3→0 Reynolds blocks); Lemma P CLOSED; thresholds IND on model c_J/c_N — with 254's rigorous-shaped c_N 7.47 A1* drops sharply ⇒ Theorem U fails at realistic A1; pod core enclosure (U′) is the path; E_int k=1 Lip bound 1.83.
- v60 docs 272–278 (7 work + 2 referees). 272: ε_ell chain at R=7: Neumann threshold t < 1.21 (R0 200, FAILS with planning quad row) / 12.25 (250) / 25.91 (300); 199/236 at R=7 CLOSED arb (C_mv 9.0004; skew exps negative); carried Z2 summands recomputed ⇒ Y ≤ 4.19/4.93/5.18e-7 (R0 200/250/300; b extrapolated IND); "3.4" = A_ROUND4 section ref, constants PROVED (Hilbert norm 1, rank-one commutator, 1.9267, 1.25777); X = pure OU norm CONFIRMED ⇒ c_d 1.451; new φ→k conversion ≤1.033 (IND) ⇒ loop 1.317/0.467/0.264; no D lower bound needed (Lemma M below 1.36 to state). 273: C_g truncated-weight argument CLOSED (T ≤ 334.9, ln B < 64.04; margin 0.04 depends on a_U; new objection: weight inequality assumes convex d — define/prove); G_V ≤ (315.1 C_V + 3.676 S_V)e^{−13d} CLOSED arb; c0 = 0 PROVED (∇p_h ∈ L²; glue convention open); H1 CLOSED; E0 remainder formula → POD. 274: complete Perron majorant: Z2 k=0 row infinite at σ=0 (needs decay weight); floored weights q′ 0.96, Y room ~8e-5; A1* 0.085 at c_N 7.47 ⇒ Theorem U fails at realistic A1 — U′ pod enclosure REQUIRED; Lemma NL demoted OPEN; U′ skeleton couplings ~85× too small — calibrate before pod run (BLOCKING); U′ statement incomplete. 275: ext m≥1 Q1 57.65 → 40.04 certified ⇒ ext m≥1 N_U 5.71 (D)/5.34 (B) CLOSED (stand-in weights); model D m=0 direct CLOSED; BAND: B 1.544 at K=120 (×1.158) REDUCED; D OPEN on [120,136] at 2.0 (binding m=0 N_g ~70%); bound275 D prints wrong scale factor (bug). 276: flux slot — "bounded in H¹" REFUTED, 260 routes (i)(ii) dead; route (iii) divergence-data class on 7680 ≤ |k| < K (Lemmas 276.1/.3 PROVED; 276.2(b) not proved ⇒ REDUCED); θ_𝒪 must be fixed; K* 1.39e6/2.17e6 unchanged; 105 z_K split at ρ_b DONE (bak_v60; lines 169–170, 158 still stale). 277: w_R := BS of strip vorticity; C_U 0.1008 (R0 200)/0.0801 (300) — partly a transfer to w̃ (w̃ bound must be recomputed); A1 limits 2.18/0.85/0.34/0.12 for c_N 0.023/0.15/0.97/7.47; BS vanishes at infinity on D CLOSED as lemma (rate O(|z|^{-1/18}), exponent corrected); 250 row 5 FIXED. 278: loop reads r8c inputs (no hard-coding) ⇒ loop ≤ 0.9278 (R=7, D interval) CLOSED arb; C_d INFO row fixed; 252 §2c corrected (FreeFEM small→large favours domain); 270 relabelled + QT-free table.
- v62 docs 281–287 (7 work + referee): 281 d=r−x convex ⇒ 273 R1 PROVED. 282 κ≤1.2666 (R0 300) arb PROVED, Lemma M (0,1.47] PROVED, loop 0.302; NEW OPEN: chain's ‖k′‖≤s1g‖Lk‖ applies gap to non-flux-free k (d₂ REDUCED). 283 R4 mechanism and Lemma NL (ball form) REFUTED; NL′ identity CLOSED; N1 (271 C_{j,l} |λ_l|↔∂ₓ) CONFIRMED OPEN; U′/U′-NK CLOSED abstract; c_nl/C_reg OPEN. 284 85× = double /(x√ν) (×35.08, confirmed in code) × missing u_k[x̄]·∇ω(h₀) (×2.88); c_J,eff 0.33–0.43 > 0.15 (IND). 285 θ_𝒪:=νλ_𝒪M₀=30.646; 276.2(b) PROVED w/ proviso P; flux slot 3.83e-3/3.07e-3; K* unchanged; REG-𝒪 upper bound OPEN. 286 Lemma 286.1 b(u,U,z)=−b(u,z,U) ⇒ bracket 2N_U, N_g gone; band D x·y 1.3243 (K120, rerun ✓), [120,160] REDUCED; bound275 bisection fixed. 287 defect_dd 0F sync + GAL_R ranges DONE.
- v62a pod (Oct 1): POD QUOTA = 15.3 cores (cfs 1530000/100000), cgroup 66 GB — run one heavy job at a time. 273 G_V/T at 600×2400 (arb, pod): τ=0 I1 52.26 I2 84.13 I3 2.128 T ≤ 239.28 (δ̄ .2, Ω .5; was 272.1); τ=1 I1 68.88 I2 103.96 I3 2.229 T ≤ 313.92 (was 334.9), S-coef 4.023 — CLOSED arb (ln B to recompute, decreases). trace242 PROVISIONAL on R200 16b: A1 0.80, A2 8.1e-3, A3 2.1e-3, all γ_k>0, L0p 0.80 (η6)/1.39 (η8). rem234 PROVISIONAL: f−f_D grid-converged 0.70–1.10 (k=3 col >1); ‖q‖_e NOT grid-converged (42→63, 39→82) ⇒ per-‖q‖_e route unusable, use signed D-unit form. PC bench off1: build 1834 s (×1.2 only). Ladder R0=300 (seed_domain.py fix for GAL_R-mismatch bug): K=2 rung it0 4.17 → it1 0.562 (λ=1).
- v63 doc 290 REG-𝒪: loc→θ_𝒪H²(𝒪) PROVED arb: k≥1 sup at k=1 6.278M₀=1.563e4 (→M₀ as k→∞); k=0 crude L¹–L^∞ 5.42e5. Flux class→H²(𝒪) UNBOUNDED (counterexample) ⇒ REG-𝒪 as posed FALSE; repair = 2λ_𝒪‖∇·G‖_{L²(𝒪)} cost on all k (proposed). Z₂^e ×39.4 (k≥1) / ×4.7e4 (crude k=0), BLOCKED on repair. K* 1.394e6/2.170e6 unchanged.
- v63 docs 288–295 (8 work + referee): 288 Lemma F (flux split on d₂) PROVED, loop 0.3030 — superseded by 293. 293 (G1)–(G3) gap-on-k repaired by Lemma F₂; L w-symmetric iff w=e^{η²/4}; cross term ⟨Lk_⊥,G′⟩_w=0 unconditional on Gaussian part (⟨v,G′⟩_w=−½f(v), f(Lu)=0); r8c outer-tail |η|>7 correction OWED (also for 265 R1 Q′); loop 0.3216 (B 0.331), b0_A 19.37 owed into Z2/Y. 289 Lemma C/N1′ structure CLOSED (C_OU IND); n′₁ 6.2 LOSSY (a_nd·1/γ₁ charges gaugeable deficit phase + 1/x; gauged ≈1.3, still ≮1, recompute owed); k≤1(–3) exact BS must enter core ⇒ NON-CAUSAL core (Fredholm, not march) STRUCTURAL; K_c≈10 IND; A₁* 0.090. 290 REG-𝒪 loc k≥1 6.278M₀ / k=0 217.7M₀ PROVED arb; flux class unbounded ⇒ REG-𝒪 FALSE as posed (check H¹ slot before ‖∇·G‖ repair); Z₂^e ≤×39.4 BLOCKED. 291 Z2 1650.1, ln B margin .075, NK needs (1−Z1)²(1−η)/K_tr ≥ .640 — rerun with b0_A 19.37 / a_U .0633 owed. 292 glue: no pressure glue (whole-plane X/X_A) CLOSED, 256 R4 + 273 §3 CLOSED; a_U room .0633 at R₀300 (not .033), NOT PROVED (only model c_N fits); ε_ell signed D-units t*≈25 REDUCED. 294 Z1_max .200 (K_tr 1) arb; O7/O8 (Perron ≥1.7, k=0 Π_c~6e3) STALE per 117-T (XY≡0) → OPEN (117-R reflection); A₃ σ₃² price known (116), new arb e≤.2071 vs .640; BLOCKERS: street q′≥.96 >.20, σ₃/YX (116 S3 lever). 295 c_z lever already spent (249), c_z 12.885 re-cert, K* 1.394e6/2.170e6 reproduced, orbit sups POD. Pod: jcheck Jacobian consistent at (23,14,48,2) R=300 to ≤1e-9; stall persists at eta 1e-3; leading hypothesis angular under-resolution M=48 vs R100 M=160; quota 15.3 cores.
- v64 docs 296–297 (+referee): item 3 REDUCED (no ∇²v_e; H¹ REG-𝒪 loc k≥1 2.298 M₀, k=0 5.771 M₀ [referee], flux 0.3963 M₀; Ω-class OPEN); item 4 REDUCED (ε=0.0196, Z2 1656.93, thr 0.6430, ln B<64.0754 cond. B4; 265 R1 Q′ tail OPEN); item 6 OPEN (Z1_(b′)=0.312 vs 0.1996; B5 back to variable-κ lemma).
- v66 ORBIT (Oct 1): R0=300 periodic orbit CONVERGING quadratically at 23,14,128,8 (GAL_R=300, GAL_BC_M0=DTN, oseen PC bm=1): |R| 2.29e-1 → 1.18e-2 → 7.56e-5 → 4.78e-8 (λ=1 every step), Ω 0.4392314457, St 0.13981171, Cd 1.369770. Recipe: DNS M=128 K=8 fit (orbit300.sh) → Newton. Cause of the R200/R300 M=48 stalls: angular under-resolution (prolongation 48→128 raised |R| 2e-2 → 16.6); Jacobian verified consistent (jcheck). DNS requires DTN (0F makes the DNS implicit operator singular). St/Cd inside window [0.135,0.150]/[1.30,1.50]. Docs 305–310 this round: 305 street global-x formulation + Thm 305 (linear part closes at K_c=8, quadratic needs Y_w≲4e-6, O16/O17 loop 1.9–13.6 ⇒ include k=0 in global solve); 307 AG row arb 0.40738, κ ≤1.19172, φ_τ route fails; 309 DTN removes 0F defect, c1 C² 1.41260 ⇒ K* 1.518e6/2.366e6, N_A script; 310 gal_dns --t_end resume bug fixed.
- v67 docs 311–315 (+referee 305–315): 311 DTN switch (c₁ 1.41260, K* 1.5175e6/2.3658e6; m=0 free-edge recomputes owed); 312 street solver built, Newton FAILS at A₁=0.50 (model fold A₁*≈0.26–0.29 at c_N 0.146, 0.07 at 7.47; s=0 log singularity plateaus Y/Z₁); 313 exact arb k=0 DTN row at M=128 (radius 8.8e-16, ref 1.6–3.2e-12, Jacobian consistent); 314 transfer + tails certified (A3K ≤ 2.98463), level-3 FAILS at R=100 stand-in rows (needs ≤0.257×), x≥300 rows need M≳610 or exterior route; 315 item 5 arb, 308 strip term was vorticity, κ(1)=0.336, FAIL at c_N 0.97 ρ=1 (T 0.0815>0.0633), needs ρ≲0.58 or A₁≲0.44. Orbit converged quadratically at 23,14,128,8: |R| 4.8e-8 at it 3, St 0.13981, Cd 1.36977, under the SYMBOL k=0 row; re-polish with GAL_DTN_K0=arb pending.
- v69 (Oct 1) ORBIT CONVERGED R0=300 23,14,128,8 (DTN, symbol k0 row): |R| 2.29e-1→1.18e-2→7.56e-5→4.78e-8→1.11e-10 (floor ~1e-10), Ω 0.4392314457, St 0.13981171, Cd 1.369770. trace242 at r=300 on it (BETA .125, D 1.37, η 6; PLANNING): A1 0.2228, A2 1.445e-3, A3 3.05e-5, A4 3.8e-7; all γ_k>0 (γ1 3.96e-3); L0p 0.1213. ⇒ the earlier A1≈0.80 (R200) / 0.50 (extrapolated) came from the under-resolved M=48 orbit. Item 5 scales A1²: c_N thresholds ≈ 4.0 (0.0633) / 5.8 (cap 0.0911) [scaled from 318, IND]. Street fold (319 model) at A1* 0.17–0.26 vs 0.223 — street312 run on the true trace in progress.
- v70 (Oct 1) ITEM 5 measured on R300 orbit (cn320, ETA 6; IND rows): c_N exact-phase chain 0.368 (ρ 1.41) ⇒ T ≤ 0.00705 PASS 0.0633 (×9 room); Duhamel 0.048/0.69; modulus chain 5.02 (ρ 1.05) ⇒ T 0.0858 FAIL target, PASS cap. Street312 on true trace (A1 0.2228): continuation reaches λ=1, Ĝ 40.05, Γ 16.21, Z0 3.0e-8, ‖J⁻¹‖ 2886; 2n-grid Y_K 1.50e-3 (max k=1, s=748) vs needed ~6e-9 ⇒ FAIL on discretization (algebraic convergence in far k=1 tail) — fix: analytic Oseen-wave far tail / matched finite domain.
- v73 (Oct 1) docs 321–327 (planning, unrefereed): street residual cause = BS-cut boundary wave e^{-iθs} (period ~14, 1/s envelope); split discretization 323 → k=1 err 1e-12 on [300,5000]; 322 matching ~4e-9; 324 weighted target Y_w ≤ 4.7e-6. 325 FOLD with true per-mode BS: A1* 0.295/0.231/0.221/…/0.154 for n_eta 1/2/3/…/8 — no model solution at A1=0.2228 for n_eta≥3 (suspect quadratic η-closure). 326 item 2: exact k≠0 tables, certinv2 (b8_orbit) scoped, N_A≈1.15e3, band edge ≤8.7e-7 — pod runs. 327 item 4: THD arb (1.633/2.192); measured x_v = 6.41 (pod, ETA 8; fit rel residual 0.50 — must be carried as extra Hermite modes) ⇒ LOOP 0.6247, b0_A 41.49, Z2 1764.6, threshold (1-Z1)^2(1-eta) ≥ 0.6848 K_tr, Z1_max 0.1725; item 6 C_ag/C_mv 0.00662.
- v74 referee 321–327: 321/322/323/324/326 ACCEPTED_WITH_NOTES; 325 fold = closure/truncation ARTEFACT (top-mode null vector, √m T-ratios, n_η=1 not n-converged), so A1 is BLOCKED on the model, not the flow; 323 honest err ~5e-9 (TRUE 4e-10 + tail closure), not 1e-12; 322/323 interfaces unreconciled; 324 target 4.7e-6 conditional on guessed B̂_ω (could drop to ~4e-8); 327 THD ACCEPTED but LOOP 0.6247 INVALID — ext327 drops k0.rel=0.50 (≈ x_v 430 equivalent, a₃ 1.27 FAIL proxy). Item 4 is back to OPEN.
- v80 (Oct 2): R300 planning orbit has an OUTER-BOUNDARY ARTEFACT in k=1 over r∈[275,300] (|c10| doubles 1.5e-3→3.1e-3, phase err ~1 rad at 300; symbol k≠0 DtN row, item 2) ⇒ trace at r=300 (A1 0.2228) contaminated. trace242 with TRACE_R (a232/trace232.py patch v79): A1 = 0.1184 (r 270) / 0.1113 (275) / 0.1127 (280); A2 5.3e-4/4.1e-4/2.5e-4; L0p 0.076/0.069/0.068 ⇒ clean A1 ≈ 0.11–0.12. Final orbit must use exact k≠0 DtN tables (core72) + pass resid340 boundary check. k=2 sign data test (resid340) inconclusive (window fits −0.94…+0.66); analytic −2 stands.
- v81 (Oct 2) clean-radius re-reads (TRACE_R 270/280): c_N exact chain 0.526/0.544 (ρ 1.30), modulus chain 5.41/5.43 (ρ 1.04). au315 at A1 0.1127: T 0.0026 (exact) / 0.0237 (modulus worst case) ⇒ ITEM 5 PASSES target 0.0633 on EVERY route (c_N limit 13.3/14.5). k0 core-band fit (η_c 5): x_v 49.3 / 37.2 (from read radius), family-only rel_band 0.095 / 0.108 (vs 0.12 at r=300) ⇒ mean wake not materially contaminated; route-B item-4 numbers stand (loop ~0.70, planning).
- v88 (Oct 2) RESERVE IDEA — radial wave enrichment of far core elements: basis poly(r) + e^{iκ_k r}·poly(r) per harmonic k on wide far elements (κ_k = street wavenumber, k=1 phase rate ≈0.40–0.44). Wake thin (|θ|≲0.02 at r=300) ⇒ e^{iκ r cosθ}≈e^{iκ r} (phase err ~0.03 rad) ⇒ stays m-diagonal; existing per-m solver/PC/bc/defect_dd structure intact; basis doubles only in far elements. Precedent: 323's slow+wave split took street k=1 error 1.5e-3→1e-12. Use if graded mesh (GAL_GRADE=40,11) falls short of per-region targets (351). Est. 3–5 rounds + new orbit. Also v88: O17 norm (352): direct-c_N route Z1≈0.080 PASS (needs loop-Neumann lemma + certified c_N), rigorous chain ≥0.22 FAIL; final300.sh ready (final88.tgz).
- v95 doc 364: NK closing condition sharpened to (1−Z₀)² > 2Z₂Y₀ (Z₂ is the Lipschitz constant per N0; PROVED). All Y allowances built on the 4 double (Y_int 3.3e-7 → 6.6e-7; Y ≤ 1.34e-6(1−Z1)²(1−η)). Also logged (351 §4, sidestep-B check): def350's B_sm(x̄) is a Y₀^c (Y1) quantity with per-region targets ~1e-9–1e-8 (×2 now), NOT the 1e-6–1e-5 loop targets; the M=128 orbit fails Y1 by ≳1e5. Sidestep A (glue street outside r_d) NOT FEASIBLE (street is a 1-mode envelope model on x ≥ 280). Per-m loop budget: gain flat in m (measured IND), ≤×2.8.
- v95 doc 365: band-edge defect ∝ exp(−cM²/r) (wake Gaussian in θ; c = ν theory, 0.0202 measured). Y1 targets need M ≈ 220–236 at r 62 and ≈ 485–520 at r 300; zone 192/400 reaches τ≈1e-8 only to r≈200. Polar-Fourier M ∝ √r is structural; fix = η-adapted outer angular basis (n ≈ 20–40).
- v95 doc 365 add: 1-D test (scripts/a365/herm.py, 12 s). Hermite(η)+8 Fourier: Gaussian/shifted-street profiles 1e-13 with n=20 at r 62/150/300 (Fourier M400 only 7e-9 at r=300); scale-robust (s=1.3 → 2e-10 at n=30). Weak spots: components narrower than the basis scale (fix s≈0.6, n 60 → 5e-10) and exponential tails (sech²: 7e-6 at n=60) — the latter excluded in the far wake (Oseen ⇒ heat-kernel Gaussian tails). Real-trace check owed (pod).
- v95 doc 366: rebudget with 364. Z₁_max 0.133→0.387 (K_tr 1, η 0); 0.067→0.340 (K_tr 1.1, η 0.05) — the old condition actually FAILED at realistic K_tr/η vs Z₁ 0.089; now passes. K_tr tolerance 1.10→2.2. Spare ~0.25 available for S3/S4/C1 loosening (ρ_h ×3) or Y1 (×2).
- v95 doc 367: weighted maximum principle — φ = (1+s)^{-1/2}, s = r−x, is a strict supersolution of ∂ₓ − νΔ (ν<½) ⇒ sup_ext W|ω₀| ≤ sup_ring W|ω₀|: ring→line factor for the T_W row is 1 (not 14.16). PROVED. K_tr remaining: S_f/S_φ/L_f/L_d rows and the interior residual→ring map.
- v95 367 addendum: S_f and S_φ ring→line factor 1 (unweighted max principle; ∂_yω solves the same equation). L_f/L_d: no barrier route (no algebraic barrier with r^{-1/2} decay); need L¹ Poisson-kernel line-mass lemma (OPEN, expected C≈1).
- v95 doc 368: under 366 budget — G remainder tolerates ×25 (G_max 38.2) ⇒ crude bound suffices; core half needs Ĝ_core < 138 (Schur), target ≤ 70 (proxy 2.86); k=0 border = S3 (ρ_h ≤ 1.1e-5). K_tr L¹ rows: crude barrier gives ×15–600 (too big) ⇒ Poisson-kernel lemma or direct orbit-side evaluation.
- v95 368 addendum: G continuum remainder — 𝓡 bounded (L always right of K=φ̂_D′JF); float norms grid-independent: ε₀‖G+K‖ 0.268, ‖KMⁿL‖ ≤ 0.9; crude sign-agnostic μ_R ≤ 2.6 ⇒ G ≤ 4.0 vs 38 allowed (IND). Rigorous: ~6 weighted-Schur arb integrals (HS too crude). Subsumes 359 §5.2–3.
- v95 368 add.2: L-free form of K𝓖 PROVED: S(Gψ) = (G − 2J∘G′ − S∘G″)Sψ ⇒ χ = (I+sε(𝒢̃+Sφ̂_D′))⁻¹(B+sεSN)φ, K𝓖φ = φ̂_D′χ (float 0.600/0.428). Discretisation issue of 359 §5.1 removed; rigour = arb Schur norms of 5 explicit kernels on L²_v, v = min(w,(1+η²)⁻¹).
- v95 doc 369 (real R300 orbit 23,14,128,8, herm369.log): (i) the M=128 orbit is under-resolved in θ even at r=30 (tail/peak 1e-3–3e-3, k=8 6e-2) ⇒ every Hermite fit plateaus at the orbit's own truncation level; test is limited by the orbit, not the basis. (ii) k=1 Hermite (s=1, n=30) reaches 2e-4 at r=30 (tail 7e-4) — consistent with the basis working. (iii) k=0 plateaus at 3e-2 for all n and s ≤ 1 at every radius — RED FLAG: mean wake wider than the η-scale (virtual origin) or a non-wake component; rerun with s = 1.5–3 (herm369b). (iv) c_fit: k=0 ≈ ν (0.030–0.031) at r 80–100 confirms 365's model there; near wake c ≈ 0.011–0.019 (r 30–45) ⇒ M needed in the inner zone is larger than 365 assumed (~220 at r=30 for 1e-8).
- v95 369 cont. (herm369b/c/d): k=0 plateau 3e-2 is NOT a width issue (s 1–4 flat) and NOT smooth low-m flow (F8→F32: 3e-2→1e-3 only at r=30, flat at r 62/100). Worst residual sits UPSTREAM (θ ≈ ±(π−0.03..0.14), y ≈ ±3–8), m-content 13→29→45 ∝ r (fixed physical width ~7). θ=0 = downstream confirmed (k=1 down/up 1.1e-1/2.9e-3). ψ_base vorticity is −2 sinθ/r² (m=±1) — not the cause. Coarse 12,6,24,2 orbit shows the same upstream k=0 feature at ~wake amplitude. Physical steady Oseen k=0 vorticity upstream is ~e^{−r/ν} ⇒ the feature is a truncation artifact (global angular ringing of the Galerkin advection operator; ∂ₓ couples m↔m±1). ⇒ the M=128 orbit's k=0 field is wrong at the ~3% level everywhere off-wake; real-trace Hermite test is ORBIT-LIMITED and inconclusive for k=0. k=1 (2e-4 at r=30) is the only clean evidence. Definitive test = a small self-consistent solve with the Hermite outer basis, not fitting an under-resolved orbit.
- v95 doc 370: ω = e^{x/2ν}v ⇒ modified Helmholtz with κ_k = √(1+4iνkΩ)/(2ν). Lemma 1 (confinement): |ω| ≲ e^{−s/2ν − (Reκ−1/2ν)r} ⇒ 365's c = ν DERIVED (Oseen part), upstream feature of 369 PROVED artefact (≤ e^{−r/ν}), axial decay 5.93e-3/2.37e-2/0.36 (k=1/2/8; γ₁ 3.96e-3 measured). Lemma 2: parabolic coordinates separate it; Hermite functions of √(2κ_k)σ (σ ≈ η) are the EXACT far-field eigenbasis (complex scale for k≠0).
- v96 doc 371 (B1): L-free K𝓖 + optimal Schur tests (|kernel| singular vectors as test fns) ⇒ G ≤ 14.0 continuum, sign-agnostic (float, converged n 1501–3001) vs allowance 38.2 ⇒ Z₁ ≤ 0.174 < 0.340. Generic Schur fails (56–7e3). Rigour left: interval cell evaluation of the fixed Schur sums + η>40 tail envelope + arb SN kernel. Gate-2 discretisation item: NUMERICALLY CLOSED.
- v96 doc 372: prototype on exact Oseen solutions — F8+H20 (37 unknowns) reaches the measurement floor (1e-9..1e-8) at r 60/150/300 for k=0,1; Fourier needs 513–801 and fails at r=300 (k=0: 2e-6 at M=400). Real scale z=σ/√ν works for k=1. ψ needs ONE extra column θ−π·erf(z/2) (exact: ∫ of Hermite span = span + erf): 2e-1 → 1e-13. Untested: nonlinear near wake, coupled Newton/DtN/interface. Build = new outer-zone (r,θ)-quadrature assembly in gal.
- v96 doc 372/373: nonlinear far-wake model (deficit+street, Reynolds stress) marched 60→300: Hermite converges geometrically, s=0.8: n=30 9e-6/2e-5, n=40 1e-6/2e-6 (u/w); extrapolated 1e-9 at n≈70 ⇒ ~90 outer angular unknowns vs ~500 Fourier. Plan GO for the outer zone; near wake r≲60 stays Fourier (M≈220+).
- v97 build steps (scripts/a374): (1) hres.py — representation-agnostic STRONG vorticity residual (all k, total U/Z incl. base, time products on 4K+4 grid); matches def350.curlF0 to 1.7e-14 on the 12,6,24,2 orbit (check1.py). (2) hbasis.py — hybrid outer basis (F_m0 + normalised Hermite functions g_j(z) + erf column), EXACT r-derivatives d≤4 via tridiagonal z-derivative map + Faà di Bruno; verified against Cauchy-integral derivatives to 1e-14 at n=70, r 60–300 (normalised recurrence, no overflow). Next: (3) hybrid ψ from radial coefficient functions → residual; (4) outer-annulus nonlinear solve (JFNK, per-k Oseen block PC) with ψ, ψ_r matched at r_d.
- v97 annulus.py (374 steps 3-4): hybrid outer-annulus NONLINEAR solve [60,200], k=0,1: Newton–Krylov converges (|F| 1e-14) after factoring the street phase e^{−ikΩr/U_c} out of the radial coefficients (U_c 0.88; without it k=1 cannot resolve the λ≈14 street). BUT the true strong residual BETWEEN radial nodes does not converge: Nr 10 → 18 gives node 1e-3, mid 2e-2 → 1.5e-1 (k=0). Fixed: barycentric weights bug; outflow ψ_r Dirichlet → soft ζ_r=0 (no change). Diagnosis pending: spurious radial modes of the θ-Galerkin/r-collocation scheme (basis cond printed below) — NOT yet a verdict on the basis.
- v97 doc 375: Lemma Q (Galerkin quasi-optimality, F quadratic): Y(x̄) ≤ (stability factor from the certified inverse)·‖F(v)‖ for ANY v in the trial space ⇒ the 2-D self-consistent gate is replaced by best-approximation residuals (372/373 angular) + radial smoothness: hybrid coefficient functions analytic on [60,300], Chebyshev 2e-10 at degree 24 (k=0) and 3e-10 (k=1 with street phase). Outer zone = 1–3 radial elements. Remaining risk: near-wake Fourier zone + production stability constant (orbit item).
- v97 doc 376: near-wake requirement flat M ≈ 210 for r 30–62 (c ∝ r, measured; conservative since ringing flattens the measured tail). Choose M_in = 256 (margin e^{−28}). Memory: inner zone r ≤ 62 at M 256 = 20.3 GB (vs 76.6 GB full domain) + negligible Hermite outer zone ⇒ fits pod. Memory wall removed.
- v97 C_u^W (a229): it is x̄-FREE (sup_x W(x)∫k(x−y)W(y)^{-2}dy, Oseen-kernel majorant) — NOT an orbit sup; old runs used R=200 (wrong: R0=300). Profile: W·I grows ~4.3√r along the axis, peak at (R,0), drops fast in θ (76 → 33 at θ=0.05). R=300 point values (arb, 13 s): (300,0) WI_up 77.78 (est 76.04), (250,0) 71.76. The T=63/63.5/66 stalls = T within the ~3% cell-overestimate of the true sup at the boundary corner. Fix: CUW_R=300, T=82 (≈8% above the point upper bound) → branch-and-bound terminates. Budget impact of C_u^W 61 → ≤82 to be checked in assembly.
- v97 doc 371r: cell-sup Schur (exact kernels with cancellations: X kernel σG(2−σ²/2)/2ηφ̂_D′, S∘N via H1) ⇒ G ≤ 28.6, Z₁ ≤ 0.274 < 0.340 (margin 0.066). Not yet interval-tight (FD gradient pads) and η>40 tail owed; mechanical.
- v97 annulus_ls.py: least-squares in r (Gauss–Legendre 2Nr points, Chebyshev nodal unknowns, weighted BC rows) REMOVES the collocation spurious modes: node and mid-point residuals now equal (k=0 4.5e-3..9.8e-3, k=1 3e-2..1.2e-1 at Nr=10, n=20, U_c 0.88). Remaining level = resolution (Nr, n, and U_c: 0.88 is the slow-converging phase per 375; rerun U_c=1.0, Nr=14 running). Gauss–Newton cost ~170 s/iteration (FD Jacobian) — speed-up = vectorised Jacobian before production.
- v97 annulus_fast.py + hres_b.py: batched residual (matches single to 1e-14), exact central-difference Jacobian columns (exact for quadratic F), matmul in place of einsum: Fb(64 cols) 5.3 s ⇒ ~0.08 s/column — only ~1.8× faster; the cost is memory-bound array work, not Python. GN on the LS formulation converges in ~1 step (mild nonlinearity) ⇒ one Jacobian per solve suffices (chord). Production (n≈70, Nr≈26, K=8 ⇒ ~45k real columns) is NOT feasible by column probing ⇒ production needs analytic block assembly (per element, per (k,k′), Nb×Nb blocks from θ-quadrature of basis products, as gal does for Fourier).
- v98 scripts/a377 (zsolve.py: reusable LS annulus solver, hybrid or Fourier basis, BC kinds data/soft/dtn; block Jacobian; BC Jacobian cached): (1) PERF BUG found: numpy stacked complex matmul (B,k,n)@(n,p) is ~130× slower than reshape-2D — fixed everywhere (mm()); solve now 30–50 s at n=20/Nr=10–16 (was 5–15 min). (2) MANUFACTURED test (ψ* in the hybrid space, forcing = its residual, data from ψ*): GN recovers ψ* to 3.8e-12, |F| 4e-14 ⇒ residual, block Jacobian, BC rows and solver are CORRECT. (3) gal_bc DtN rows (closure_for M=300 at R=200, row A m≠0 + row B) attached at the outer boundary: work mechanically. OPEN: synthetic-data BVP (wake ψ,ψ_r data at r=60) stalls at relative strong residual ~1e-2 (k=0) / ~6e-2 (k=1) independent of Nr (10→16), n (20→40) and outflow condition (soft vs DtN); residual is IN the test span ⇒ the BVP solution with these data is not in the trial space (suspect: data incompatibility at inflow, or k=1 phase speed ≠ U_c=1). Not resolved. Inner coupling (Schwarz with gal) NOT started.
- v98 doc/scripts a378 (galred.py): FROZEN-SCALE reduction (a377/frozen.py: per-element frozen r_e hybrid columns, 4 outer elements of ratio ~1.5 ⇒ 3e-13..1.4e-12 on exact Oseen fields; one element [62,300] 1.4e-6) implemented as a linear map on gal's Fix(S)-packed unknowns: x[:,j] = Q_j y_j per radial dof (inner: Fourier band |m|≤M_in; outer: union of frozen hybrid columns of the supporting elements; interface nodes: union of both). F_red = Qᵀ·gal residual(Q y), J_red = Qᵀ·gal jac_action·Q. Tests (GAL_R=100, 8,6,320,1, r_d 30, M_in 24, n 12): round trip exact (5e-18), column Fourier truncation 7.7e-7, J_red vs FD 6.2e-14; reduced N 2313 vs full 31747 (×14). gal internals untouched. Next: outer PC blocks + small Newton.
- v98 a378 steps 3–4: reduced per-harmonic Oseen PC (W^H B_k W, B_k = gal_jac k-diagonal block + closure rows; W = per-dof complex angular bases; dense LU per k, sizes ~1.5k) — GMRES to 1e-8 in 59 its (Qᵀ·P_full·Q fails). Reduced Newton–Krylov (R=100, 8,6,320,2, r_d 30, M_in 24, Hermite n 12, 2 outer elements) from a seed transferred from R300 12,6,24,2 (projection loss 18%): |F_red| 1.9e3 → 1.9e2 → 2.0e1 → 2.9e-1 → 3.7e-4 → 1.4e-9 (quadratic tail), Ω → 0.44150989; ~115 s/step (GMRES ~160 its). Converged small orbit with the hybrid outer zone EXISTS. Next: quality (strong residual on outer elements vs Fourier at equal count), then pod production.
- v98 a378 final: sparse reduced PC (splu of Wᴴ B_k W; same 59 GMRES its); zone-aware Q (inner-touching dofs = Fourier band only, matching gal's zone convention) ⇒ zone vs full F_red agree 1.8e-8 (rel), zone F 2.4× faster; zone Newton (8,6,320,2,Z~31.7:24) converges 1.8e3 → 1.5e2 → 9.1 → 1.1e-1 → 1.6e-3 → 1.1e-7 (Ω 0.4405186; differs from non-zone 0.4415099 because the inner band now truncates the interface node — both tiny under-resolved test orbits). Quality on this test orbit: strong residual ~1e-1 both zones (inner M_in 24 + 8 radial elements — resolution, not a verdict). Production: prod_red.py + RUNBOOK_RED.md, red378.tgz md5 6621043c00fc4da522ba17f4c4d4575e.
- v99 HARMONIC TRUNCATION (binding): real orbit |c_k| k=1..8: 3.52, .43, .31, .064, .026, .0099, .0046, .0019 (ratios ≈0.4–0.47 for k≥4). Y-norm is ℓ¹ in k with weight (1+|k|)ρ^{|k|}, ρ≥1 (ASM §8.3) — no high-k discount; tail gain (1+k)/(kΩ)≈1/Ω=2.3, ℓ¹ sum ×1.75 ⇒ out-of-band (k=K+1..2K) Y ≈ 4|F_{K+1}| ⇒ K=8 misses 1e-9 targets by ~1e5; need K≈20–22 at decay 0.43 (top harmonics of a K=8 orbit are truncation-inflated: c_9 feeds back into c_8 at ~40% ⇒ true decay unknown; K=12 measurement decides). prod_red (K=8) killed. Per-harmonic confinement (doc 370 uniform-stream rates): decay/unit r 0.21 (k6), 0.36 (k8), 0.45 (k9), 0.76 (k12), 1.26 (k16), 2.11 (k22); 1e-8 drop within 89/51/41/24/15/9 units ⇒ harmonics k≥9 need no outer zone (r ≤ r_d=62). PC is block-diagonal in k ⇒ memory linear in K: ≈2.25 GB/k (f32, bm=1, inner zone M_in 256) ⇒ K=22 ≈ 52 GB (tight in 66 GB); per-k radial truncation for k≥12 and per-k M reduction are the levers.
- v99 doc 379 (scripts/a379/g379.py): G RIGOROUS ≤ 35.19 (arb ball cell sups with subdivision, closed-form H1 = σ³G/2 + σG − √π erf(σ/2), separable nonnegative majorants, Schur with Perron vectors, cells [0,12]h.004/[12,40]h.02/[40,400]h.5; tail > 400 ≤ ~1e-7 analytic) ⇒ street↔A Z₁ ≤ 0.320 < 0.340. Gate-2 math item CLOSED (rigorous) but it eats the Z₁ room (float optimum 14.0 ⇒ 0.174). C_U^W ≤ 90 fits item 5 (×1.43 scaling: 0.0037 exact / 0.034 modulus vs 0.0633). doc 380: threshold sheet; binding: tightening rigorous G toward 20 frees ~0.12 of Z₁ for S3/S4/C1 and raises K_tr max 1.17 → ~1.5.
- v99 doc 379 v2: G RIGOROUS ≤ 5.38 (was 35.19): instead of ‖φ̂_D′‖·‖B+εSN‖/(1−ε‖X‖), bound the NONNEGATIVE Neumann sum T = MP (I − ε₀MX)⁻¹ MB of cell-majorant operators (entrywise majorant of Σ(−sε)ⁿ φ̂_D′ Xⁿ (B + sεSN); converges since ε₀‖MX‖ = 0.69 < 1), its Schur norm via Perron vectors with LU solves: ‖K𝓖‖ ≤ 1.166 (was 5.843), μ_R ≤ 3.03 ⇒ G ≤ 5.38 ⇒ street↔A Z₁ ≤ 0.115 (beats the old float optimum 14.0 / 0.174). Budget restored: other Z₁ items get ≈ 0.22 at the 0.340 limit; K_tr max ≈ 1.6–1.8. Gate-2 G item CLOSED rigorously with margin.
- v99 cuw_pod BUGS (explain all three stalls): (1) initial radial edges hard-capped at r=200 — with CUW_R=300 the region 200<r≤300 (containing the corner peak 76–78) was NEVER covered; earlier T=82/90 runs were incomplete. (2) split rule chose the side by Taylor-remainder size and kept halving θ while r-width stayed 4–8 (T=90 frontier: r 12–20, θ 0.15–0.30, all bounds > 90 while point values ≈ 20) ⇒ no progress. Fixed: edges extended to R; split the physically longer side. SIGTERM-safe. cuw99.tgz md5 in chat.
- v100 radial lever: with the street phase factored per harmonic (radial basis e^{−ikΩ(r−r₀)/U_c}·φ_j), the remaining radial oscillation is only the local phase-speed mismatch; requirement (p=14, τ 1e-10) h_max r=5..62: plain 2.1/2.1/2.9/3.6/4.1/5.0 → 20% mismatch 10.7/10.7/14.5/17.9/20.6/25.1 → 10%: 21–50. ⇒ NO radial refinement needed (current mesh h 4.5/11 is ample; could even coarsen) ⇒ K=18 at the CURRENT mesh = 40.9 GB (inner zone PC) FITS the 66 GB pod. Implementation = k-dependent radial basis (phase REPLACEMENT, not added enrichment columns) through gal's existing per-k basis path (eval_all(r,d,k), ENRICH code); earlier enrichment Newton stall plausibly from poly/enriched near-dependence, which replacement avoids.
- v100 C_U^W(R₀=300) CERTIFIED (cuw_pod v99, T=85, whole domain 1.01 ≤ r ≤ 300, 3067 boxes, frontier 0, 2983 s): max_total_outer 84.9988 ≤ 85 (arb boxes + wall term, margin 1e-12). Wall strip 1 ≤ r < 1.01: max_strip_wp 5.11, strip total 11.59 (IND, A_IND 2.72 not certified) — far below 85. Fits item 5 (≤ ×1.35 vs 63: T 0.0035 exact / 0.032 modulus vs 0.0633). Last orbit-free item closed except the strip wall constant A_IND.
- v101 STRIP CONSTANT CLOSED (doc 381, a381/strip_a.py, arb, <1 s): wall-correction constant A ≤ 10.48 (rigorous; IND value 2.72), via a Dini bound for the conjugate function plus an explicit log-Lipschitz modulus of f = −u_wp·n (Bessel K_{1/2}, K_{3/2}, xK₁ ≤ 1 bounds; Fb = 2.1223 from cuw_arb.wallF). Strip total ≤ 5.11 + 2.464·10.48 = 30.9 ≤ 85. C_U^W(300) ≤ 85 CERTIFIED on all of 1 ≤ r ≤ 300; no IND constants remain in item 5.
