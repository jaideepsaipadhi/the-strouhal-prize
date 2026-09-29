# 53 — Housekeeping (2026-09-28): 29 §3 runs, referee corrections folded in, old-orbit re-measure

Inputs: 02 v8–v14 (read only; **02 was NOT edited**), 29, REFEREE_LOG 2026-09-27g and every 2026-09-28 entry.
Sandbox: 2 cores, load 8–17 from other jobs throughout, so every sandbox timing below is ~3–5× slower than on an unloaded pod.

## 1. Doc 29 §3: Oseen runs and D-integrals

### 1.1 What is outstanding (exactly)

| # | item | state before today | state now |
|---|---|---|---|
| (i) | k = 26, Ω = 0.42 Oseen W/W² rows: ρ ∈ [2.8, 4] + tail from L = 4 (the current 12.77 / 18.96 are 55% crude tail) | OPEN | OPEN → pod (P29-i). Not run here: ~5 min per chunk on the pod, >10 min under this sandbox's load |
| (ii) | Oseen masses at k ∈ {26, 60, 100, 300, 600} × Ω ∈ {0.42, 0.52} (Ω = 0.42 worst is INDICATIVE only for Oseen) | OPEN | OPEN → pod (P29-ii). A sandbox try of the cheapest job (k = 600, Ω = 0.52) was killed at the time limit (cert/os_0.52_600_full.log is empty) |
| (iii) | D-integrals J1, CBS, J2, J2b, IW, IW1: sup over 1 ≤ \|x₀\| ≤ 100 by x₀-box enclosures | only box 0 of 1536 (J1 ≤ 6.84, CBS ≤ 10.36) | **script bug fixed; sandbox sample of ~550 boxes; far field needs finer cells** (below). Full run → pod (P29-iii, iv) |

### 1.2 Fix to cert/int_inv_arb.py (D mode)

- **Bug (rigour-neutral, badly loose):** W(y) = √((1+r)(1+r−x)) was evaluated with r − x computed naively in arb. On wide cells its lower end goes below 0, √ gives NaN, and `max(1.0, nan)` silently returned 1.0, so the cell fell back to W ≥ 1. The bound stayed valid but was very loose. The old box-0 figures (J1 ≤ 6.84, CBS ≤ 10.36; 29's RC box: box 1 J1 ≤ 6.941) come from this and are **superseded**.
- **Fix:** use r − x = y²/(r + x) when x > 0, clamp to ≥ 0, and add a NaN-safe W ≥ 1 fallback.
- **New options (env vars; the defaults reproduce the original grid):**
  - `D_H` refines the x₀-boxes for r > 2;
  - `D_RHO` and `D_NPHI` refine the integration cells;
  - `D_VERBOSE=1` prints every box;
  - `D_COUNT=1` prints the number of boxes.

### 1.3 Sandbox results (arb, COMPUTED-RIGOROUS per box; the sup is NOT yet over all boxes)

Default grid (1536 boxes = 64 radial bands × 24 angles on the upper half). 8 chunks of 192 boxes, each chunk capped at 590 s. Only the first ~75–80 boxes of chunks 0–3 and ~n boxes of chunks 4–7 finished. Logs: cert/p29_logs/D_sb_*.log (per-box lines).

| chunk | boxes done | r range | J1 | CBS | J2 | J2b | IW | IW1 |
|---|---|---|---|---|---|---|---|---|
| 0 | 0–76 (77/192) | 1–1.32 | 1.372 | 2.869 | 0.8657 | 0.3048 | 0.6025 | 1.995 |
| 1 | 192–267 (76) | 1.64–1.96 | 1.416 | 3.659 | 0.913 | 0.3364 | 0.7423 | 2.539 |
| 2 | 384–464 (81) | 2.57–3.5 | 1.539 | 5.877 | 0.9999 | 0.3954 | 1.239 | 3.769 |
| 3 | 576–655 (80) | 4.76–6.47 | 1.673 | 10.93 | 0.9867 | 0.3698 | 1.574 | 5.164 |
| 4 | 768–862 (95) | 8.8–12.0 | 2.015 | 27.73 | 0.9126 | 0.3023 | 2.207 | 7.048 |
| 5 | 960–1057 (98) | 16.3–23.9 | 2.996 | 81.54 | 0.8129 | 0.2405 | 3.633 | 9.431 |
| 6 | 1152–1343 (192, complete) | 30.2–55.8 | 7.403 | 530.4 | 0.7107 | 0.2009 | 9.258 | 15.96 |
| 7 | 1344–1532 (189/192) | 55.8–100 | 13.64 | 1664 | 0.6183 | 0.1969 | 16.59 | 23.01 |

- Read-off: J2, J2b are fine everywhere (≤ 1.0 / 0.40, max near r ≈ 3). J1 ≤ ~1.7 and CBS ≤ ~11 for r ≲ 6.5 on the default grid.
- **From r ≈ 8 outward the default grid is far too loose for J1, CBS, IW, IW1** (CBS grows to 1.7e3 at r ≈ 100, against float ≤ 13.2). This is grid looseness, not real growth (box tests in §1.4). The certified sup for r > 6.47 must come from P29-iv-a/b.
- Gaps: boxes 77–191, 268–383, 465–575, 656–767, 863–959, 1058–1151, 1533–1535 were not reached in the sandbox. These are all covered by P29-iii.

**Far field (r ≈ 100, upstream) is loose with the default cells.** The r = 100 edge box (θ ∈ [3.13, π]) was run with finer settings:

| x₀-boxes | cells (D_RHO / D_NPHI) | J1 | CBS | IW1 | time (loaded sandbox) |
|---|---|---|---|---|---|
| default (box 1535, 4.3 × 13 wide) | 1.03 / 256 | 12.06 | 1730 | 20.1 | 0.5 s |
| D_H = 1 | 1.03 / 256 | 0.469 | 66.9 | 4.43 | 4 s |
| D_H = 0.25 | 1.03 / 256 | 0.362 | 51.6 | 4.24 | 5 s |
| D_H = 1 | 1.03 / 1024 | 0.254 | 36.1 | — | 14 s |
| D_H = 1 | 1.01 / 256 | 0.312 | 44.5 | — | 9 s |
| D_H = 1 | 1.01 / 1024 | 0.158 | 22.5 | — | 33 s |
| D_H = 1 | **1.003 / 4096** | **0.119** | **16.95** | **3.72** | 421 s |
| float, 20 §7 (130 sample points) | — | — | 13.22 (r = 99) | 5.51 | — |

- **Diagnosis.** Refining the x₀-box beyond D_H ≈ 1 buys little. The loss is in the integration cells. Far downstream cells, at distance ~200 from x₀, have y-width ~5, so the W lower bound across the thin wake collapses to √(1+r).
- The upper Riemann sum converges at first order. So CBS ≤ ~15 at the edge needs either ~(1.003, 4096) everywhere for r ≳ 48, which is ~7 h on the pod at 16 cores, or **adaptive φ-cells concentrated on the downstream axis**, which needs a script change that has not been made.
- The pod script uses (1.01, 1024) by default (CBS ≈ 22.5). Set `FAR_RHO=1.003 FAR_NPHI=4096` for ≈ 17.
- **Consequence for 20:** C_BS enters Theorem W-sup's Biot–Savart term. The rigorous CBS will come in at ~17–23, not 13.2, unless the cells are adaptive. Whoever uses C_BS should carry 23 (pod default) as the provisional C-R value once P29-iv has run. It is INDICATIVE until then.

### 1.4 Pod script: scripts/p29_oseen_pod.sh

Run it as `cd final_proof/cert && bash ../scripts/p29_oseen_pod.sh 16`. It needs python-flint ≥ 0.9 and only `int_inv_arb.py`. Jobs go through `xargs -P NPAR`, and the logs are written to cert/p29_logs/.

| job | command pattern | count | est. pod wall time each |
|---|---|---|---|
| P29-i | `int_inv_arb.py OS 0.42 26 a b 4`, (a,b) ∈ {2.8–3.2, 3.2–3.6, 3.6–4.0, 4.0–∞} | 4 | ~5 min |
| P29-ii | `OS Ω k a b`, Ω ∈ {0.42, 0.52}. k = 26, 60 are split at ρ = 1, 3, 8; k = 100, 300, 600 run over the full range | 16 + 6 | 5 min (k = 600) to ~1 h (k = 26/60 chunks) |
| P29-iii | `D_VERBOSE=1 int_inv_arb.py D i0 i1`, default grid, boxes 0–671 (r ≤ 6.47), 8 × 84 | 8 | ~2 min |
| P29-iv-a | `D_H=0.5 int_inv_arb.py D i0 i1`, boxes 735–15103 (r ∈ [6.47, 47.97]), default cells, 48 × 300 | 48 | 5–15 min |
| P29-iv-b | `D_H=1 D_RHO=1.01 D_NPHI=1024 int_inv_arb.py D i0 i1`, boxes 4220–16870 (r ∈ [46.9, 100]), 99 × 128 | 99 | 20–40 min |

**Why the D-grid was re-split (tests run today, logs cert/p29_logs/D_r11_*.log, D_r30_fine.log):**

| x₀-box | settings | CBS | J1 | IW1 |
|---|---|---|---|---|
| r ∈ [11.09, 11.98], θ ≈ 2.68 (default box 860) | default | 22.7 | 1.34 | 6.34 |
| same box | cells 1.01 / 1024 | 20.97 | 1.15 | 6.30 |
| r ∈ [11.47, 11.97], D_H = 0.5 | default cells | 12.70 | 0.716 | 5.35 |
| same | cells 1.01 / 1024 | 10.07 | 0.567 | 5.04 |
| r ∈ [25.9, 27.9], D_H = 2 box 1180 | cells 1.01 / 1024 | 31.96 | 1.50 | 7.08 |

So in the middle range (6.5 ≲ r ≲ 48) the x₀-box width dominates (D_H = 0.5 at default cells halves CBS for ~3 s/box), while at r ≈ 100 the cells dominate (§1.3 edge table). The earlier version of the pod script refined only r ≥ 47.86 and would have certified CBS ≈ 5e2 from the default grid at r ≈ 30–48; it is superseded.

- 181 jobs in total, ~4–5 h at NPAR = 16, < 1 GB each (far below the 71 GB cap).
- The summary block prints, per D-integral, the max of the Dnear / Dmid / Dfar logs and checks that all 155 D logs completed.
- **Certified sup = the max of the three lines.** For the Oseen runs, sum the ρ-chunks of each (Ω, k) and add the 3e-4 print slack (29 §4).

## 2. Referee corrections folded in (REFEREE CORRECTION 2026-09-28)

Each affected doc now opens with a boxed **"REFEREE CORRECTION 2026-09-28"** note, which governs where it conflicts with the text. Inline `[RC-28: …]` markers sit on the lines concerned. **No original sentence was rewritten.** 02_LEAF_LEDGER.md was not touched.

| doc | corrections (source) |
|---|---|
| 29 | h ≥ 10 tail constant is 2^{11/4}(h²+2h+2)h^{−15/4} = 0.292, not 0.0861. sup c₁ ≤ 2.21195 and c_P ≤ 3.2659 are unchanged. Pointer to §1 here (27g) |
| 30 | E1 "erratum" from 39 WITHDRAWN: 30's sign is right under g = −∇·F. §6.1 relabelled a structural argument, not PROVED. §7.3 budget should read 4.68e3 (27g, 28 39–40) |
| 31 | Z₀ ≥ 1.09 holds only for \|k\| ≤ 26 (k = 31: 1.117 / 1.004). Collar ≤ 1.9e3 and ratio ≤ 0.04 are INDICATIVE (27g) |
| 33 | (d1) sign wrong under spec_core convention (35). (b′) threshold and S3 cost superseded (37, 38) (28 overnight) |
| 34 | t4 is manufactured; 'harmse' should be paired with DEF-m. Interface ∂_ξ rows are unscaled (28 overnight) |
| 36 | DEF table not reproduced digit-for-digit (rerun better). ρ_BJ grows with N. Both-sided deflation suggested (28 overnight) |
| 37 | **cite f_S ≤ 1.517** (not 1.52). Energy route needs are OPEN. Λ like-for-like 117 → ~152; binding Λ ~ 10³ (28 overnight, 28 on 42) |
| 38 | Lrad enclosure incl. unscaled interface rows still owed. 37 sup-route sizes are infeasible (28 overnight) |
| 39 | E1 WITHDRAWN. **Headline target 4.5e-12** (4.3e-12 with 24's 6.34e3; m slot binds; margin ×4.3). The 1.5e-11 / 1.2e-11 rows are not bounds. B_int at Ω = 0.45. b(G) at the N_c scan edge. n = 0, 1 weights not covered by L5. b-row k-uniformity is OPEN (28 on 39–40). Inline markers at l.232, l.239 |
| 40 | **G_A = 11.22 PROVISIONAL** (aliased N96 ‖τ‖_A); K₂ ≈ 2.1e3 and the 3.4e3/5.3e2 entries are provisional. Dominant loss is the Dirichlet non-localisation, not √s. "Route cost" → "consistent with route cost". §4 table mixes G₀ = 2.5 with G_A = 11.22 (28 on 39–40). Inline markers at l.29, 152, 180, 201 |
| 41 | **C_cmp = 1.078** (adopted; 1.116 is the conservative max form; collar_m1_aux.py now prints both). "Not binding" holds only against the CZ interior. Drop "target 6.2e-11 stands". E_H growth k^{0.33}/k^{0.20} on 2 k only. Feed 43 with circle E_H without the W-variation term (28 on 41, 43). Inline marker at l.92 |
| 42 | Λ ≈ 220 vs 117 is not like-for-like (~152; binding ~10³). G_loc inconsistency near r = 1.5. Rounding notes (28 on 42) |
| 43 | "h = 0" → **"h = 0; b′ retained"**. **V_col(26) ≈ 3.1e2** (not 3.3e2). **Wall Hölder-datum entries change ~+2%** (θ 0.089 → 0.087), not "unchanged". Wall claim conditional on no σ_b-scaling b-row part. 1.56e3 conditional on collar growth ≤ k^{0.75} (else ≤ 2.1e3). Prop 2.5 PROVED-with-sketch (28 on 41, 43) |

| 47 | Box with **C1–C9** + R4 (28 referee of 47): C1 (1−ξ²)³ bubbles and ψ = ψ′ = ψ″ = 0 at r = 100 (else the far element is not coercive; "only the wall is OPEN" is wrong); C2 G_full = sup\|∇U\| in the cross term (q₂ ×1.5); C3 **c_E = √2 is FALSE, OPEN, O(5–30)**; C4 Level-1 Poincaré INDICATIVE for T; C5 gluing gain 1.5–4×, certifiable bound not better on high-Pe rows; C6 Λ_θ ≥ ΔU/(1.6ν); C7 rule asymmetry ~×5 (claim survives); C8 ‖A‖ incl. off-diagonal, tail×tail ×2; C9 time-tail b-row gap, K_E ≈ 100 INDICATIVE. D1 = E stands. Inline markers at table rows 2–5, 7, §2.1 heading and wall paragraph, §4.1 table head, Schur rule, GP-E K_E, R8 |

- 35 (ACCEPT) needs no note. 44–46, 48, 49 have no 2026-09-28 referee entry, so nothing was folded into them (45's and 46's orbit-derived inputs are listed in §3).
- f_S citations: the only doc citing the rounded 1.52 as a bound is 37 (l.94, now marked). 42 cites 1.5166/1.517 correctly. **02 v12 already says "cite 1.517".**

## 3. Numbers measured on the old (radially aliased) N72/N96 orbits

**Every value below is PROVISIONAL until it is re-measured on the rdeal orbit.** "M#" is the section of scripts/remeasure_pod.sh that re-measures the value.

| quantity | old value(s) | where cited | re-measured by |
|---|---|---|---|
| St | 0.13946 / 0.139474 (N72), 0.13970533 (N96) | 02 v7–v10, 00/final enclosure item | M1 decay.py (header), M5 |
| drag | 1.3622 / 1.36235 (N72), 1.36746872 (N96) | 02 v7–v10 ("Group A re-run at final drag; if < 1.35 …") | M1, M5 |
| residual \|R\| | 4.6e-6, 2.0e-8, 2.6e-6 (N72); 3.7e-8 (N96) | 02 v8–v10 | (finish_orbit log; M5 native probe) |
| time decay ρ per harmonic; K for 1e-12 tail | 0.24–0.38; K ≈ 22–29 | 02 v9, K choice in 32/36/38 cost models | M1 |
| angular / radial tails; the fitted N ~ 400–700, Np ~ 300–900 | 1e-2–1e-1 (k ≥ 2, wall + near wake); Cheb 7e-2–4e-1 | 02 v9 R0 (already largely retracted in v11) | M1, M4 where_tail.py |
| 12% angular tail at r < 1.05 | N72 | 33 §1 | M4 |
| street-band angular tails | 5e-4–1e-2 (N96) | 02 v10 | M4 |
| ‖τ‖_A (ρ = 1) | 12.46 (N72), **11.22 (N96)** | 02 v9/v10, 30 §5 (k_w), 40 G_A (rows 6, 7, 9; §4.3 table; K₂ ≈ 2.1e3; 3.4e3 / 5.3e2 entries) | M2 tau_wiener.py; M3 prints k_w and the G_A proxy |
| ‖∂_θτ‖_A | 65.7 (N72), 44.0 (N96) | 02 v9/v10, k_w ≈ 290–310 | M2, M3 |
| m̄ = ‖∂_θτ‖_A/‖τ‖_A | 5.3 (N72), 3.9 (N96) | 33 §1 (angular scale argument) | M3 |
| sup\|τ\| (lower bound for G₀) | — | 40 remark 4 | M2 (printed) |
| k_w(q ≤ ½) | 290–310 | 02 v9, vs K_GP 287 | M3 |
| δq(K), K₂ at G_A = 11.22 | 29.0 at K = 287; K₂ ≈ 2.1e3 | 40 §4.3, 02 v12 | M8 drift2_thresh.py Ω G_A_new (script now takes extra G_A) |
| wall \|ω_k\|, k = 1–4 | N72 .305/.288/.174/.083; N96 .305/.027/.117/.073 (FreeFEM .330/1.2e-2/5.9e-4/2e-5) | 02 v10/v11 | M5 resprobe_lite.py (native line); M6 ff_wall_harm.py (FFDIR) |
| wall Poisson residual (dropped rows) | 100–190 × \|ω_k\| (k ≥ 2); k = 3: 11.6 at N128 | 02 v11, v13 pass criterion (≲ 1e-2) | M5 (radial / angular / time probes); M7 wall_diag.py (ORBIT_B) |
| Chebyshev plateau 1e-3; near-null ratio 27–35× | N72 / N96 | 02 v11 | M7 |
| k = 2 wall layer e-fold 0.08 vs 0.27 | N72 | 02 v10 | M4 (C) / M7 (B) (qualitative) |
| ρ_BJ, #\|λ\| > 1, DEF-m on the real orbit (D4) | never measured on the real orbit | 02 v10 D4, 36 | **not in remeasure_pod.sh**: P10-1 `rho_k_measure.py` (9–26 GB, must run alone) |
| G₀ = sup\|∇Ū\|, C₀, C_osc^W; 37's local sups G, C_osc (r ≤ 1.5); 47's G_tot/G_full | ASSUMED (G₀ = 2.5, C₀ = 1.5, C_osc^W = 0.25; 47: G_tot 5.5, C₀ 1.6) | 14, 19, 37, 40, 42, 47 | **M9 gw_cw.py** (float grid sups, INDICATIVE; per-element G_tot/ΔU_θ of 47 D1-a still need a per-element split) |
| the "true" G_A of 40 (Σ_j sup_x\|∇U_j\|) | 40 uses ‖τ‖_A = 11.22 as a proxy | 40 | **M9 gw_cw.py (new)** |
| **G_W** (45: mode-Wiener Σ_{j,m}ρ^{\|j\|}(1+√(\|j\|/K))sup_r\|∂_rÛ_{j,m}\|) | never measured; 45 used G_W = ‖τ‖_A = 11.22 as proxy → δq(287) = 19.8, K₃ ≈ 728 | 45 §5 (**deciding threshold 3.95** at K_GP = 287), 02 v14 top risk | **M9 gw_cw.py (new)** |
| **C_W** (same, with sup_r\|Û_{j,m}\|) | never measured; proxy 1.3 | 45 §5 | **M9** |
| K_GP(G₀) = 287…680, sup-route tail start ≈ 250·G_A | from G₀ ∈ [2.5, 15] and G_A = 11.22 | 46, 02 v14 | M9 gives G₀, G_A; re-read 46's table at the new values |

### 3.1 scripts/remeasure_pod.sh

**Usage.**
```
cd /workspace/rdeal && bash remeasure_pod.sh ORBIT.npy N K 2>&1 | tee remeasure_N${N}.log
```
- Optional environment variables: `NP`, `OMEGA` (default 0.42), `FFDIR`/`FFTAG` (M6), `ORBIT_B`/`NB` (M7), `SKIP_DRIFT2`.
- The script refuses to run unless `spec_core.py` in the cwd carries the RDEALIAS marker.
- It prints the old values as a header for comparison.
- Run it on both the N72 and the N96 rdeal orbits, and set ORBIT_B for the pair. That gives the N-convergence of every number above.

**Runtime at N96/K8.** About 15–30 min in total, single-core, under 4 GB:

| step | time |
|---|---|
| decay | ~10 s |
| tau_wiener | ~1 s |
| where_tail | ~5 s |
| resprobe | 2–6 min |
| ff_wall_harm | ~30 s |
| wall_diag | 5–15 min |
| drift2_thresh | 4–6 min |
| gw_cw (M9) | 1–3 min, < 2 GB |

**Sandbox smoke test.** All sections ran on the toy file orbit65_N24_Np25_K2 with the rdeal-patched spec_core: M1–M5 produced output. M4/M5 need `omann.py` beside `spec_core.py`, which is already the case on the pod. M9 (gw_cw.py) was validated on a synthetic ψ = (r−1)²e^{−(r−1)} sin θ state (N40/Np41): G_W = 2.0000, C_W = 0.4775, ‖τ‖_A = 2.0000 against the exact 2, 0.4776, 2. (On the toy orbit file it runs, but that file does not satisfy Δψ = −ω to 2000%, so its numbers mean nothing.) M6–M8 were not exercised: they need the FreeFEM data, a second orbit and the 3–5 min drift2 run.

**Files to copy to /workspace/rdeal.** spec_core.py (rdeal-patched), omann.py, spec_newton.py and spec_pc.py are already there. The files below are the ones to add. Bundle command, run from final_proof/ (~22 kB of base64):
```
tar czf - -C cert tau_wiener.py -C ../scripts decay.py where_tail.py ff_wall_harm.py wall_diag.py resprobe_lite.py \
    drift2_bound.py drift2_thresh.py rdeal_patch.py gw_cw.py remeasure_pod.sh | base64 -w0 > /tmp/remeasure_bundle.b64
# on the pod:
cd /workspace/rdeal && base64 -d > b.tgz <<'EOF'
<paste>
EOF
tar xzf b.tgz
```
drift2_thresh.py imports drift2_bound.py, and it now accepts extra G_A values: `drift2_thresh.py Ω G_A_new`.

## 4. What changed on disk

- cert/int_inv_arb.py: D-mode W fix plus the env options (§1.2).
- scripts/p29_oseen_pod.sh: new; D part re-split into near / mid (D_H = 0.5) / far (D_H = 1, fine cells) after today's box tests.
- scripts/remeasure_pod.sh: new (M1–M9).
- scripts/gw_cw.py: new (G_W, C_W of 45; 40's true G_A; G₀, C₀, C_osc^W and the r ≤ 1.5 local sups; float grid sups, INDICATIVE).
- 47_D1_DECISION.md: RC-28 box (C1–C9) and inline markers.
- scripts/drift2_thresh.py: extra-G_A argument.
- scripts/collar_m1_aux.py: prints both C_cmp forms.
- cert/p29_logs/: the sandbox D logs.
- RC-28 boxes and inline markers in 29, 30, 31, 33, 34, 36, 37, 38, 39, 40, 41, 42, 43.
- 02_LEAF_LEDGER.md: **untouched**. Suggested ledger line for the next version:
  - "29 §3: D-integral script bug (NaN → W ≥ 1) fixed; near-body arb sample J1 ≤ ~1.42, CBS ≤ ~3.7 (r ≤ 2); mid-range needs D_H = 0.5 x₀-boxes and far field refined cells (CBS ≈ 17–23 C-R expected vs float 13.2); pod P29-i…iv queued (p29_oseen_pod.sh). All orbit-derived numbers (incl. 45's G_W proxy 11.22 and 46's K_GP inputs) PROVISIONAL pending remeasure_pod.sh (M9 = G_W vs 3.95) on the rdeal orbit."
