# 262 — 252's St/C_d window APPLIED; ledger misattribution corrected; 105 markup fixed

Inputs: 252 §3 "Exact edits" + Referee R12/R16; 249 Referee (105 §4 bold run-on). Backups: `<file>.bak_v56` for all six edited files.

## 0. Verdict
| item | status |
|---|---|
| 00_THEOREM l.26 → 252 text verbatim (⟨FINAL⟩ placeholder kept, deg-14 not converged) | **DONE** |
| gal_checks.py l.17 docstring, l.38–39 FF_ST/FF_DRAG = (0.135,0.150)/(1.30,1.50), l.533–534 tols 0.0, INFO row in check_st_drag | **DONE**; names kept (no rename) so l.533–534 uses unchanged |
| run_gal.sh l.71 CHECK_ARGS + comment | **DONE** |
| API.md l.295 | **DONE** (+ INFO row documented). l.301 `OMEGA = π·0.1395` (MMS) untouched per 252 row 5 |
| 02_LEAF_LEDGER: correction line appended (l.869 left as history) | **DONE** |
| 105 §4: v55 insert no longer splices into the bold [v54] sentence | **DONE** (markup only; text unchanged) |
| `python -m py_compile gal_checks.py`; `bash -n run_gal.sh` | **PASS** |
| check_st_drag functional test (stub backend, IND) | R=200 deg-10 (0.14534/1.4557) PASS/PASS; R=100 (0.1405/1.391) PASS/PASS; St 0.07 (period-doubling) FAIL; D=None → SKIP + INFO "n/a" |

Choices made (user asleep): INFO row prints literal `<deg14 St>` / `<deg14 Cd>` placeholders as 252 wrote them — to be replaced once deg-14 converges (not a separate CLI arg; 252 marked `--st-ref` optional). INFO row guards D=None (252's one-liner would crash with `{D:.4f}` when no drag hook). NOT done: 252 §2c point 2 (domain direction) is contradicted by Referee R14 — it lives in 252, which I was not asked to edit; flag stands.

## 1. Diffs (unified, vs .bak_v56)
```diff
--- 00_THEOREM.md.bak_v56	2026-09-26 21:18:56.677678869 +0000
+++ 00_THEOREM.md	2026-09-30 16:36:40.731195292 +0000
@@ -23,7 +23,7 @@
 4. St* = Ω*/π ∈ [(Ω̄ − r_Ω)/π, (Ω̄ + r_Ω)/π].
 5. (Corollary) The time-mean drag coefficient satisfies C_d ∈ [D̄ ± r_D].
 
-Expected values, INDICATIVE, to be replaced by FreeFEM runs A and D and then by the certificate: St ≈ 0.14 and C_d ≈ 1.3–1.5.
+Expected values, INDICATIVE, not part of the theorem (the prize imposes no St range): St ∈ [0.139, 0.146] (R=100 orbit 0.1405; R=200 degree-14 orbit ⟨FINAL⟩; FreeFEM 0.1442; Williamson fits 0.139–0.141), C_d ∈ [1.38, 1.47]. The domain/resolution split of the R=100/200 gap is open (252). Items 4 and 5 are whatever the certificate encloses.
 
 ## Referee note (2026-09-26)
 The Re = 50 → 65 change touches the statement only through ν. None of the structural lemmas (the NK theorem, F exactly quadratic, Lip(DF) ≤ 1, Fix(S) invariance, decay) used Re = 50, and I checked them for ν-dependence.
--- 105_PARAMETRIX.md.bak_v56	2026-09-30 15:51:36.587431288 +0000
+++ 105_PARAMETRIX.md	2026-09-30 16:36:40.735241101 +0000
@@ -143,7 +143,9 @@
 
 **Notation.** Write u₁ := C(Π₁y), with Ω output δΩ; u₂ := X(Π₂y); and B_w := L − L_ext on r ≥ ρ₀. So B_w v = ((Ū − e₁)·∇)v + (v·∇)Ū (Ω̄ is the same in L and L_ext). It includes the time coupling through ū_j, j ≠ 0. **[v54] On |k| ≥ K, L_ext is replaced by L_A (§1), so there B_w := L − L_A ≡ 0 on
 r ≥ 1 ⊃ supp χ₂ (231 §2.1): the B_w terms of E_ce, E_ee and E_Ω vanish identically on the tail; the table below is then read with B_w
-restricted to |k| < K.** **[v55, 241 §2 / 249] On the tail the B_w entries are REPLACED (not deleted) by the K-split leakage
+restricted to |k| < K.**
+
+**[v55, 241 §2 / 249]** On the tail the B_w entries are REPLACED (not deleted) by the K-split leakage
   z_K := χ₂(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ],   Ũ = Σ_{j≠0}U_je^{ijτ},  output harmonics in [K−J, K) (low band),
 so, for the tail column (u₂ = X_A QΠ₂y):
   E_ce^tail = [L, χ₂]^ψu₂ + p₂∇χ₂ + z_K·1_{r<ρ_b}   (supp S₂ ∪ [ρ₀, ρ_b]),
@@ -152,7 +154,9 @@
 Size (241 §2.2, Lemma W′ Schur): ‖z_K‖_{L²([ρ₀,ρ_b])} ≤ Λ₀‖∇u₂‖ + Λ₀′‖u₂‖ ≤ Λ₀K^{−1/2}Y + Λ₀′T/K, Λ₀ = sup Σ_{j≠0}|U_j| ≤ 0.8837,
 Λ₀′ = sup Σ_{j≠0}|∇U_j| ≤ 0.9070 on [20, 34.7] (pol_k16 stand-in; POD for the production orbit). Π-split, c-row (249, arb):
   ‖Π₁(z_K·1_{r<ρ_b})‖_{Y_c} ≤ c_z‖z_K‖_{L²},  c_z = 12.8852 (C² cut; 12.8348 C¹ cut)   [replaces 241's Λ(1,ρ_b)c_χ = 249.5].
-The e-row/Y_e slots of z_K (Π₂ part of E_ce^tail, and E_ee^tail) are not yet bounded (REDUCED, 241 §2.3).** Let R_G := L_{D₂}C − I be C's certified defect on D₂ (Galerkin, rounding, Schur; 75 row c). Then, mod single-valued gradients,
+The e-row/Y_e slots of z_K (Π₂ part of E_ce^tail, and E_ee^tail) are not yet bounded (REDUCED, 241 §2.3).
+
+Let R_G := L_{D₂}C − I be C's certified defect on D₂ (Galerkin, rounding, Schur; 75 row c). Then, mod single-valued gradients,
 
   DF(x̄)Ay = y + E_cc y + E_ec y + E_ce y + E_ee y + E_Ω y,
 
--- 02_LEAF_LEDGER.md.bak_v56	2026-09-30 16:17:43.278395056 +0000
+++ 02_LEAF_LEDGER.md	2026-09-30 16:36:50.447203806 +0000
@@ -873,3 +873,5 @@
 - v53b pod: probe γ on R200 orbit (19,10,48,16, N=244801) = 28.19 (R=100 16,14: 14.36); GMRES stopped at true_rel 5.8e-4 (vs 6e-8 on R100) ⇒ γ IND to ~cond·6e-4; 22 psd_chol clips (one null direction per Gram, as before).
 - v54 docs 234–243 (10 work + 3 referees) + housekeeping (232 q₁ relabel, usup range 100–200). THEOREM A: 234 drag part A·G was missing from 227's D_L^quad (confirmed); f_D sups in D-units CLOSED arb (2.193/0.940/1.097/1.070 at D 1.3635); remainder IND (sup ≈0.55–0.93, includes ~0.2 flux-mismatch artefact), rigorous remainder still per ‖q‖_e (lossy) ⇒ Neumann step REDUCED: closes iff t = D_τ/D̂ < 18.5 given a signed remainder bound; IND t ≈ 1.4–2.8 (237) passes. 235 f_σ quadratic: use reading (C) ⇒ Y ≤ 6.21e-7 at t=1; v_σ non-decaying ⇒ potential completion required (constant O(√ν|μ′|)) — REDUCED; pressure-transport piece OPEN. 236 β=13 audit in arb CLOSED (E_max −135.52; B certified; ln B < 58.57 / 57.76); labels relative to per-‖q‖_e c. 237 linear/Lipschitz split: B_lin = 3.47e3 δ_p-free (REDUCED; Z1/Z2 labels to fix); Grönwall tail lemma PROVED ⇒ BX holds to δ_p ≈ 166 (static); DRIFT-TERM ERROR confirmed in 205/212/228 (drift acts ∝0.4|η|, was subtracted flat) — static range shrinks to δ_p ≲ 10, T_G route required; δ_p planning ≲ 5 (IND 2.46–3.47). MID-K: 238 Lemma 238 (m≥1 split) PROVED; arb m≥1 at 17 k-pts CLOSED (regular part); FINDING: with C¹ smoothstep cut every frozen-ring constant is +∞ in the chain's norm (H⁻¹ vorticity vs H¹₀ tests; δ′/surface term) — mid-k chain 216/225/226/233/238/239 OPEN until C² cut (smootherstep) + redo m=0, or pairing restated in Y_c; core outer-wall BL at r=100 for m≥1 ⇒ FD sweeps not upper bounds. 239 k-cover via Olver/DLMF 10.40 PROVED: N0 ≤ 3.876/4.526, N_g ≤ 6.133/8.058, N_U ≤ 3.670/7.986 for all k ≥ 120 (m=0, CUT=3 inputs); band (pol_k16) x·y 1.434 at K=120. LINEAR INVERSE: 240 0F convention SETTLED (core test space; BASIS_SPEC; gal_bc must be fixed at m=0 else free-edge 1.40899); c₁ = 1.34235915305 CLOSED arb; 105 edited to adopt X_A (bak_v54) — INCOMPLETE: must add the K-split leakage z_K (241). 241 Π₂ m-tail Lemma 241-T PROVED, m≤20 arb CLOSED; B_w replaced by z_K (split factor 249.5, rigorous but lossy; c_χ is L²→L², 230 misused) ⇒ exterior K* = 2.13e6 (W2) / 3.11e6 (W0) REDUCED (supersedes 240's 1.12e6); lever: per-mode L²→Y_c Π₁ constant on [20,34.7]. EXTERIOR: 242 true street beyond r=200: energy route with deficit in operator (Lemma E, γ₁ ≈ 4.8e-3 IND; fails at R=100) REDUCED; Lemma M′ NOT CLOSED (upstream x→−∞ integral) ; nonlinear coupling Θ ≈ 0.27·(b₁/0.3)² — with b₁ ≈ 0.86 Θ ≈ 2.2 > 1 ⇒ OPEN, coupled k=1–3 enclosure (POD) needed. 243 a₀^W row for w_A: W|u₁| ≤ 0.9438 N0 uniform (CLOSED formula, IND const; 213's growth was the data class); e_α ≤ 32.6–47.1 N0 REDUCED (row ratios are gain bounds; σ≠0 — street Reynolds stress unbounded); Lemma G ≈ 102 N0 REDUCED; collar and x<R₀ region OPEN.
 - v55 docs 244–252 (9 work + 3 referees). MID-K: 244 C² smootherstep cut ⇒ frozen-ring constants finite (Lemma 244.1 PROVED); certified m=0 CUT5 (core N0 4.227, N_g 6.292, N1 11.756, N_U 3.943 at k=120; k-cover ∀k≥120: N0 ≤ 4.236/4.955, N_g ≤ 6.734/8.900, N_U ≤ 4.150/9.736); band pol_k16 x·y 1.858 at K=120 (margin ×1.043; y_S still C¹ ⇒ ≈1.90 est.), model D (R200 profile) fails 2.0 for K ≤ 142 — OPEN. 245 m≥1 CUT5 arb at 17 k CLOSED + k-lifting between grid points (Lemma 245.1) + √(K/k) absorption PROVED; its m=0 scaled values superseded by 244; lever = ext m=0 S-local N_U (×2.27 over FD). THEOREM A: 246 234's loss mostly from ‖q‖_e normalisation; Lemma SR (slice rows) CLOSED, L¹ inputs POD; Kármán ⇒ data zero net flux CLOSED; flux F_tr − D → Q; Neumann threshold t < 13.9 (rigorous structure) — the relevant t at R₀=200 is UNMEASURED (31.1 was ring [20,40] on R100; 1.4–2.8 was δ_τ^q data-only) ⇒ POD. 247 f_σ potential completion (exact Oseen; C² ramp for endpoint log; flux c_r → Q) W-sup 0.16–0.35 IND; ΔZ2 tail 303 at t=1 (235's 63.9 was ×4.7 low) ⇒ Z2 ≈ 1780, Y ≤ 5.40e-7(1−Z1)²(1−η); pressure-transport identity ACCEPTED (decay lemma OPEN). 248 M[f0[x̄]]k1 moved into A†'s tail block (legit; Z1=0 only for diagonal block — off-diagonal core↔tail terms OPEN); B_tail = 3.40·B_lin; C_mv(4.855) = 9.460 (199's 8.465 covered only |η|≤3 — latent defect; 5.58 case 9.851, still inside 2.03e4) ⇒ B_lin 3.88e3; κ_d 0.094 IND; new row E0 OPEN; C_g 4.51 IND ⇒ ln B < 64.41. LINEAR INVERSE: 249 c_z = 12.8852 CLOSED arb (L²→Y_c Π1 on [20,34.7]) ⇒ split factor 249.5 → 12.885 ⇒ exterior K* 7.86e5 (W2) / 1.22e6 (W0) REDUCED (ring consts still C¹); 105 edited (K-split parametrix, z_K in tails; bak_v55; markup fix needed). EXTERIOR: 250 Kato step CLOSED; Lemma M″ (smoothed σ) CLOSED as lemma, hypothesis inf Ū_x ≥ 0.834 on U OPEN; negative finding's reason corrected (real obstruction = boundary trace at θ=π, not drift); k=1 factor 3.48 (1.42 IND). 251 Lemma G(σ) formulas CLOSED; BOOKKEEPING: group A's k=0 data INCLUDE the street's Reynolds stress ⇒ N0 ~ A₁², not residual-sized ⇒ sup|∇w_A| ≈ 0.04–0.08 on r≥200 — recommend subtracting an explicit Oseen response to the Reynolds forcing (REDUCED); collar splice + U barrier CLOSED as lemmas; Biot–Savart on U OPEN. 252 St/Cd window: not in 00_THEOREM (ledger misattribution), prize needs no St range; proposed window [0.135,0.150]/[1.30,1.50] ACCEPTED (edits listed, not applied); domain vs element-density confounded (FreeFEM small/large 0.1395→0.1442 supports domain effect); SIDE FLAG CONFIRMED: group-A chain uses point D = 1.3635 (small-domain FreeFEM) — orbits give 1.391–1.456 ⇒ PPL_D must become a certified interval and all agrp scripts rerun.
+
+- v56 CORRECTION (to the v52a line above): the (e) window "St [0.1395,0.1415], Cd [1.37,1.41]" was a pod CHECK_ARGS command-line override, NOT from 00_THEOREM (00_THEOREM l.26 is indicative only and contains no window; string appears in no repo file — 252 §1 row 6, Referee R12). Window now [0.135,0.150]/[1.30,1.50], tol 0 (262); both R=100 and R=200 orbits pass it.
--- scripts/gal/gal_checks.py.bak_v56	2026-09-29 12:47:08.285735280 +0000
+++ scripts/gal/gal_checks.py	2026-09-30 16:36:40.732937906 +0000
@@ -14,7 +14,7 @@
               rate rho on the trailing half and tail estimate a_last*rho/(1-rho), relative to the profile max
   (d) wall    |omega_k| at r=1, k=1..4 (max over theta of the one-sided complex harmonic, the ff_wall_harm.py
               convention; omega = -Lap psi_TOTAL) vs FreeFEM run D reference (02 v11-v18)
-  (e) stdrag  St = Omega/pi and C_d vs windows. DEFAULTS (St 0.1394-0.1397, drag 1.362-1.367) are FreeFEM values for ITS finite domain (domain-size specific); run_gal.sh overrides with a literature window.
+  (e) stdrag  St = Omega/pi and C_d vs windows. DEFAULTS are a branch sanity window (252): St 0.135-0.150, C_d 1.30-1.50, tol 0; a failure means wrong branch, not wrong digits.
   (g) bands   INFO: fresh residual by |k| band + trace/phase rows;  (h) mem  INFO: peak RSS, cgroup
   (f) fixS    Fix(S) (26_FIXS): state defect |x - Sx|/|x| and residual equivariance |(I-P_S) R_full(x)|
               (the Fix(S)-reduced pack silently DROPS the anti-symmetric residual part; this measures it)
@@ -35,8 +35,8 @@
 import gal_fourier as gf
 
 FF_WALL = [0.330, 1.2e-2, 5.9e-4, 2e-5]        # 02 v11-v18, FreeFEM run D, k = 1..4
-FF_ST = (0.1394, 0.1397)
-FF_DRAG = (1.362, 1.367)
+FF_ST = (0.135, 0.150)      # branch sanity window (252), not FreeFEM digits
+FF_DRAG = (1.30, 1.50)
 
 
 # =============================================================== radial dof identity / prolongation
@@ -425,6 +425,8 @@
         lo, hi = drag_win
         ok = lo - a.drag_tol <= D <= hi + a.drag_tol
         rep.add("(e) drag", "PASS" if ok else "FAIL", f"C_d = {D:.6f} vs [{lo}, {hi}] +- {a.drag_tol:g}")
+    Ds = "n/a" if D is None else f"{D:.4f}"
+    rep.add("(e) St/Cd ref", "INFO", f"St {St:.5f} vs ref [0.1390, <deg14 St>], C_d {Ds} vs [1.39, <deg14 Cd>] (domain/resolution not settled, 252 2c)")
 
 
 def check_fixS(rep, be, x, a):
@@ -530,8 +532,8 @@
     ap.add_argument("--decay-tol", type=float, default=1e-10, help="(c) tail estimate relative threshold")
     ap.add_argument("--wall-ref", type=floats, default=FF_WALL, help="(d) |omega_k| k=1..")
     ap.add_argument("--wall-rtol", type=floats, default=[0.02, 0.1, 0.3, 0.5], help="(d) per-k rel tol")
-    ap.add_argument("--st-win", type=floats, default=list(FF_ST)); ap.add_argument("--st-tol", type=float, default=5e-4)
-    ap.add_argument("--drag-win", type=floats, default=list(FF_DRAG)); ap.add_argument("--drag-tol", type=float, default=1e-2)
+    ap.add_argument("--st-win", type=floats, default=list(FF_ST)); ap.add_argument("--st-tol", type=float, default=0.0)
+    ap.add_argument("--drag-win", type=floats, default=list(FF_DRAG)); ap.add_argument("--drag-tol", type=float, default=0.0)
     ap.add_argument("--fixs-tol", type=float, default=1e-12, help="(f) state defect / operator-scale floor")
     ap.add_argument("--fixs-res-fac", type=float, default=1e-3, help="(f) anti-symmetric residual vs |R_full|")
     ap.add_argument("--selftest", action="store_true", help="MMS backend end-to-end (expected all PASS)")
--- scripts/gal/run_gal.sh.bak_v56	2026-09-29 13:26:35.397418446 +0000
+++ scripts/gal/run_gal.sh	2026-09-30 16:36:40.733180496 +0000
@@ -68,7 +68,7 @@
 S3_LAYOUT="${S3_LAYOUT:-doc80}"; S3_M="${S3_M:-603}"; S3_K="${S3_K:-25}"; S3_DT="${S3_DT:-7e-4}"
 S3_RELAX="${S3_RELAX:-400}"; S3_SAT="${S3_SAT:-1e-4}"; S3_WORKERS="${S3_WORKERS:-120}"; S3_THREADS="${S3_THREADS:-}"
 S3_VERIFY="${S3_VERIFY:-4,24}"
-CHECK_ARGS="${CHECK_ARGS:---st-win 0.1375,0.1403 --st-tol 0 --drag-win 1.34,1.40 --drag-tol 0}"   # St: Williamson (1989) fit 0.2175-5.106/Re = 0.13895 at Re=65, window = +-1% (fit scatter), single mechanism (st-tol 0). Drag window is a sanity check only; it does NOT test resolution.
+CHECK_ARGS="${CHECK_ARGS:---st-win 0.135,0.150 --st-tol 0 --drag-win 1.30,1.50 --drag-tol 0}"   # branch sanity window, see 252; Williamson fits 0.139/0.141, R=100 0.1405, R=200 <deg14>. Not a resolution test.
 STAGES="${STAGES:-0 1 2$([ "${GAL_S3:-0}" = 1 ] && echo ' 3')}"
 S2_SIZE="$S2_LAYOUT,$S2_M"
 # threads: env default 1 for the driver helpers and as the no-threadpoolctl fallback for forked DNS workers;
--- scripts/gal/API.md.bak_v56	2026-09-28 18:14:59.228060242 +0000
+++ scripts/gal/API.md	2026-09-30 16:36:40.734012968 +0000
@@ -292,7 +292,7 @@
 - (b) `probe` (Galerkin resprobe, 02 v12–v13): prolong to (p+`--dp`, M+`--dM`, K+`--dK`) (defaults 2, 8, 2; radial prolongation by dof identity — vertex dofs + Jacobi bubbles are hierarchical, same mesh), full residual there; tables by |k| (retained-m / added-m / added-radial), m-band, radial region (`--regions` 2,20: wall/near/far element midpoints; retained vs added dofs). FAIL if ‖R_f[added]‖ > `--probe-fac`(10)·max(‖R_c‖, res_tol); FAIL if ‖R_f[retained] − R_c‖ exceeds the same (coarse evaluation not exact — the v13 aliasing signature); implied correction P⁻¹R_f on added modes / ‖c‖ ≤ `--probe-tol` (1e-8) when `gal_pc.make_pc(x,size)` works (else SKIP). Selftest: implied correction matches the true fine-minus-coarse solution change to ratio 1.00.
 - (c) `decay`: ‖c‖ profiles over |k|, |m| and bubble degree per element; geometric fit on trailing half, tail = a_last·ρ/(1−ρ) relative (per element: relative to ‖c‖); ≤ `--decay-tol` (1e-10).
 - (d) `wall`: |ω_k| = max_θ|one-sided harmonic| of ω = −Δψ_total = −ψ_rr(1) (ff_wall_harm.py convention; base via gal_bc._base_trace) vs `--wall-ref` 0.330,1.2e-2,5.9e-4,2e-5, `--wall-rtol` 0.02,0.1,0.3,0.5.
-- (e) `stdrag`: St = Ω/π in `--st-win` 0.1394,0.1397 ± `--st-tol` 5e-4; C_d (gal_core.drag) in `--drag-win` 1.362,1.367 ± `--drag-tol` 1e-2.
+- (e) `stdrag`: St = Ω/π in `--st-win` 0.135,0.150 ± `--st-tol` 0; C_d (gal_core.drag) in `--drag-win` 1.30,1.50 ± `--drag-tol` 0 (branch sanity window, 252; failure = wrong branch, not wrong digits). Plus a non-failing INFO row `(e) St/Cd ref` against the reference range St [0.1390, deg-14], C_d [1.39, deg-14].
 - (f) `fixS`: ‖x−Sx‖/‖x‖ ≤ `--fixs-tol`; ‖(I−P_S)R_full‖ (anti-symmetric residual, which the Fix(S)-packed solve silently drops) ≤ max(`--fixs-res-fac`·‖R_full‖, fixs-tol·‖R_full(0)‖).
 - Layout guard (core): x must be real 1-D, len = fixS_dim(K,M)·n_radial+1 (GAL_LIFT-aware), Ω ∈ (0.05, 5). Otherwise it exits with a message naming the expected length. `--size` must match meta.size (dict or string accepted), meta.Re must match GAL_RE, and a raw seed (key c) is refused with a pointer to seed2x.
 Verified: selftest OK; core backend runs end-to-end on a random 4,7,4,2 state (0.1 s probe) and on gal_newton checkpoints (2026-09-28 dry run).
```

## 2. Pod
Changed files to copy to the pod (same relative paths under the pod's `final_proof/`):
- `scripts/gal/gal_checks.py`
- `scripts/gal/run_gal.sh`
(`API.md` is doc only; optional.) E.g. `scp scripts/gal/gal_checks.py scripts/gal/run_gal.sh <pod>:<pod_final_proof>/scripts/gal/` then on pod `python3 -m py_compile scripts/gal/gal_checks.py && bash -n scripts/gal/run_gal.sh`.
Drop the `--st-win 0.1395,0.1415 --drag-win 1.37,1.41` override from all pod command lines (the new default suffices).

## 3. Remaining
- ⟨FINAL⟩ in 00_THEOREM and `<deg14 …>` in the INFO row / run_gal.sh comment: plug in when deg-14 R=200 converges (PENDING).
- 252 §2c point 2 retraction (R14): OPEN, owner of 252.
- D-interval for group A (R17): agent 253, OPEN/blocking — unaffected by this edit.
## Referee 261/262 (262 part; full section in 261)
Diffed all six files vs .bak_v56: exactly the changes listed in 262 §1, nothing else. `py_compile` PASS, `bash -n` PASS. Stub call of check_st_drag: (0.14534, 1.4557) PASS/PASS + INFO; St 0.07, D None → FAIL/SKIP/INFO "n/a" — no crash ✓. Minor inconsistency: 00_THEOREM says C_d ∈ [1.38, 1.47], INFO row says ref [1.39, …] (cosmetic). 105 edit is markup only (text unchanged) ✓. Ledger line appended, l.869 untouched ✓. Verdict 262: ACCEPTED.
