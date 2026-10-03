# 275 — ext m ≥ 1 N_U at the C² cut: certified Riccati Q (not joint covariance); model-D m = 0 direct through arb244/k244/k259; combined band B, D

Inputs: 238 (Lemma 238, arb238), 244 (arb244, k244, the centered-enclosure Riccati-Q fix = arb238q), 245 (lift245, Lemmas 245.1/245.2), 258 (y_S CUT = 5, bound258), 259 (Lemmas 259.1–3, arb259/k259), Referee 257–260 (bound_ref258x259 = the 1.544 / 3.429 band), 233 (gs_D.json), 239 (H1–H4, Lemma 239.3).
Convention: C² smootherstep, same supports (core (1, 100), S = [37, 50]; ext walled (1, 1000), S = [20, 24]); ν = 2/65, Ω_lo = 0.4355.
Weights: pol = pol_k16 (FARG 8.2634 / FARU 1.3895); D = d233/gs_D.json + d225/us_3zone.json (FARG 0.089 / FARU 1.43). Far weights are stand-ins in both. Group-A D does not enter here.

New scripts (`scripts/`):
- `lift275.py`: lift245 importing arb238q instead of arb238. This is the only change.
- `k275.py`: k244 for a general weight file. NINF comes from env (the arb244 k = ∞ uppers for the same weights). Lemma 239.3 is also accepted when g is nonincreasing on all of [1, r₁] (see §2).
- `bound275.py`: bound_ref258x259 with three changes: the ext m ≥ 1 cells come from d275; `DDIR=1` gives direct model-D m = 0 values; and the 259 N_U cover (pol) is already in ZARB.

Data: scratchpad/d275/{cell_ext_D, cell_ext_pol, arb244_{core,ext}_D, k275_{core,ext}_D, k259_{core,ext}_D, b275_B, b275_D}.txt.

Runtimes (OMP = 1, shared CPUs):
- lift275: main parts 152 s (D) / 246 s (pol), plus about 2.5 min of cells. The pol run is over the 5 min budget in wall-clock time only because of contention.
- arb244 D: under 15 s. k275: 82 s (ext) / about 4 min (core, contended). k259 D: about 55 s each. bound275: under 5 s.
- No POD needed.

## 0. Verdict
| item | status |
|---|---|
| 259's joint covariance (Lemmas 259.1–3) applied to m ≥ 1 | **Does not transfer as is.** 259 rests on the m = 0 flux representation Φ̃ = ℓ(Ξ_in) − UΞ₁ + ∫U(Ξ₂ − Ξ₁)/s. m ≥ 1 has no flux direction, and its adjoint is 238's split M + W + V. The analogue would be a joint Gram of the M and V parts, which needs an explicit representation of the viscous remainder d_V. **Not attempted.** It is also **not needed** (row 3) |
| Where ext m = 1 N_U = 6.89 actually came from | It is **not V_U**. 245 blamed V_U = 2.155, but the dominant piece is M_U = 4.454. M_U was inflated by the analytic Q₁ = 57.65, used because the Riccati Q certificate failed at CUT = 5 for m ≤ 5 (ext). 244's centered-enclosure fix (arb238q) certifies Q for every m: **ext Q₁ = 40.039**, Q₂ 29.20, Q₃ 25.04, Q₄ 22.90, Q₅ 21.90 (all 'ric', arb) |
| Ext m ≥ 1 N_U, rigorous k-continuum (lift275 = Lemma 245.1/245.2 on arb238q), sup over all m ≥ 1 | **CLOSED (rigorous)** under the same stand-ins as 245 (far weights, json cells as given). Cell [120, 125]: **D 6.960 → 5.707, pol 6.486 → 5.341**. Ext m ≥ 1 N₁ also improves, 5.856 → 4.981. V_U = 2.155 is unchanged (not tightened) |
| Is ext m ≥ 1 still binding? | **No.** Ext N_U^ is again set by m = 0 in both models: B 6.4832 vs 5.341 (margin ×1.21); D 6.9817 vs 5.707 (×1.22). Further m ≥ 1 work, including a V_U tightening, buys **nothing** in either band |
| Model D m = 0 **direct** (arb244/k275/k259 with the gs_D per-zone profile, replacing the 233 ratio scaling) | **CLOSED (rigorous) under 239's H1–H4.** (H-mono) of Lemma 239.3 is checked on gs_D: g is nonincreasing on all of [1, r₁]. Values: core N_g 12.0674 (heuristic 12.088), N₀ 4.2361, N_U cover 4.2613 (4.328); ext N_g **14.5663** (14.674), N₀ 4.9547, N_U cover **6.9817** (7.173) |
| Band B on [120, 160] | x·y(120) = **1.5437** (was 1.5440). Margin **×1.158 (2.0) / ×1.310 (2.5)**. **Passes both targets on all of [120, ∞)**. Status **REDUCED**, with the same open inputs as 258/259 (§4) |
| Band D on [120, 160] | x·y(120) = **3.368** (was 3.429). **≤ 2.0 from K = 137** (136: 2.030); **≤ 2.5 from K = 129** (128: 2.576). **OPEN on [120, 136] at 2.0 and on [120, 128] at 2.5**. At K = 120 it needs every remainder constant ×0.751 (2.0) / ×0.850 (2.5) |
| What binds D now | **m = 0 N_g**: core 12.07, ext 14.57. N_U (6.98 / 4.26) and m ≥ 1 are secondary. Closing D at 120 through N_U alone would need N_U ×0.15 (§3) |

## 1. Ext m ≥ 1: the Q fix
Lemma 238 gives, per m, N_U ≤ M_U + W_U + V_U, with
  M_U² = [(U_S/r₁)(Q_m + √2 e_m)]² + G(σ₀,σ₀)e_m²Γ^U_in + G(σ₂,σ₂)e_m²Γ^U_out,  where Q_m = sup‖Qv‖_{L²(S)}/E^{1/2}.

At CUT = 5 the plain-ball Riccati check in arb238 failed for m ≤ 5 (ext). The analytic fallback min(max(4P∞², V₊max/m²), 4P∞² + G_s∫V₊) then gave Q₁ = 57.65.

arb238q (doc 244) evaluates the polynomial coefficients P_c = 4p², V_c = −(p_x² + 2pp_xx) by centered mean-value enclosures. The same Riccati inequality ((μm² − V_c − y_x)(μ − P_c) − y² ≥ 0 per cell ball, with boundary conditions y(σ₀) ≤ μd_in and y(σ₂) ≥ −μd_out) then passes. Nothing else in the lemma changes.

| m | 1 | 2 | 3 | 4 | 5 | ≥ 6 |
|---|---|---|---|---|---|---|
| Q_m ext (arb238q, ric) | **40.039** | 29.199 | 25.043 | 22.898 | 21.903 | as 245 (ric/an) |
| Q_m ext (245, analytic) | 57.65 | 43.63 | 37.79 | | | |
| e_m (ric, unchanged) | 3.1391 | 1.9706 | 1.5720 | 1.3542 | 1.1034 | |

Effect at m = 1 (ext D, k = 120): M_U 4.454 → ≈ 3.2 (U_S/r₁ = 0.0715). W_U = 0.283 and V_U = 2.155 are unchanged.

**lift275 cells** (rigorous k-continuum; hat = sup over cells meeting [K, ∞) of √(K/max(k_l, K))·N_cell; the tail cell [7680, ∞) uses Lemma 245.2):

| cell | 120–125 | 130–135 | 140–145 | 155–160 | 160–200 | 480–960 | 3840–7680 | 7680–∞ (√-weighted) |
|---|---|---|---|---|---|---|---|---|
| ext D N_U | **5.7066** | 5.6691 | 5.6354 | 5.5913 | 5.9202 | 6.8502 | 7.6806 | 14.94 |
| ext pol N_U | **5.3407** | 5.3048 | 5.2728 | 5.2307 | 5.5505 | 6.4614 | 7.2732 | 14.33 |
| 245 (analytic Q) D / pol | 6.9603 / 6.4859 | | | | | | | |

The argmax is m = 1 in every cell. N₀ and N_g are unchanged, because Q does not enter them. N₁ improves 5.856 → 4.981 at [120, 125].

**V_U (not tightened) — why and what it would take.** V_U = U_max·[2a + ν(2H + L + D r₂/m)/√(2νΩk)] = 1.43·(0.977 + 0.530).
- The r₂/m Poincaré factor on ψ is the loose piece. The identity λψ = Φ − νω + νH[ω] would bound ‖ψ‖_S by roughly (‖Φ‖ + 2ν‖ω‖)/Ωk, a gain of about ×100 on that term.
- That route needs the wall values ω(1), ω(R), i.e. the D₁/D_R pairings of 238(ii). **Not done.** Its ceiling is V_U ≈ 1.4, which gives ext m = 1 N_U ≈ 4.9. That is irrelevant while m = 0 binds (6.48 / 6.98).

## 2. Model D, m = 0 direct
Runs: `GSJ=$SP/d233/gs_D.json USJ=$SP/d225/us_3zone.json FARG=0.089 FARU=1.43`, CUT = 5.

**arb244 grid (rigorous point values, NG = 200):**

| k | 120 | 140 | 160 | 240 | 960 | ∞ |
|---|---|---|---|---|---|---|
| core N_g | 11.7979 | 11.8157 | 11.8302 | 11.8690 | 11.9483 | **12.0130** |
| ext N_g | 14.1826 | 14.1886 | 14.1944 | 14.2134 | 14.2628 | **14.3151** |
| core / ext N₀ (∞) | | | | | | 4.2298 / 4.9254 |
| ext N_U (244 method) | 10.3953 | 10.3263 | 10.2697 | 10.1147 | 9.7532 | |

N₁ is weight-free: it is identical to the pol values (16.8418 ext at 120).

**k-uniform (k275, all k ≥ 120):**
- **Lemma 239.1/239.2** pass unchanged, because they are weight-free: x(c₀ − σ₀) ≤ −0.4468; (a) −0.5745, (b) −0.3427.
- **Lemma 239.3 (c_g ≤ c_g(∞))**: gs_D has g nonincreasing on all of [1, r₁]. The zones are 8.580 ≥ 8.219 ≥ 6.462 ≥ 4.890 ≥ 3.853 ≥ 3.271 ≥ 2.551, and the script scan finds no increase up to r₁ = 20 / 37. Abel summation then gives ∫₁^{r₁}Gφ ≤ G_last·Ψ(r₁) ≤ 0 by Lemma 239.2 (b ∈ [1, r₁]). There is nothing beyond r₁ inside the g-integral range of 239.3, so **(H-mono) is verified for D** (239 §4 said it would be).
- With NINF = the arb244 ∞ uppers above: **core N₀ ≤ 4.23613, N_g ≤ 12.0674; ext N₀ ≤ 4.95468, N_g ≤ 14.5663** (the E-terms use g_f = 8.58).

**N_U cover (k259 joint covariance, D weights, NB = ND = 100):**
- μ = U_S/r₁ = 1.43/r₁.
- c_ref = 3.12 (ext) / 3.125 (core) ≥ max cell c_U, which is 3.1172 / 3.1208. So the Weyl step is never used.

| K′ | 120 | 125 | 130 | 135 | 140 | 145 | 150 | 160 | 200 | 10⁴ |
|---|---|---|---|---|---|---|---|---|---|---|
| ext sup_{k≥K′} N_U | **6.9817** | 6.9711 | 6.9607 | 6.9531 | 6.9431 | 6.9332 | 6.9260 | 6.9118 | 6.8613 | 6.5033 |
| core | **4.2613** | 4.2603 | 4.2593 | 4.2585 | 4.2575 | 4.2566 | 4.2558 | 4.2544 | 4.2494 | 4.2141 |

For comparison, the 244-method cover is 10.544 (ext) / 4.567 (core), and the 233-scaled heuristic was 7.173 / 4.328.

The direct values are **below** the heuristic scaling in all four slots (−0.7 % to −2.7 %). So the heuristic was conservative here, but only slightly.

## 3. Combined band (bound275; y_S 258 cover, core m ≥ 1 d245 cells, ext m ≥ 1 d275 cells, m = 0 as above)
| K | 120 | 125 | 128 | 129 | 130 | 133 | 135 | 136 | 137 | 138 | 140 | 145 | 150 | 155 | 160 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **B** x·y | **1.5437** | 1.3165 | 1.2034 | 1.1690 | 1.1360 | 1.0451 | 0.9904 | 0.9646 | 0.9399 | 0.9162 | 0.8693 | 0.7709 | 0.6884 | 0.6187 | 0.5582 |
| **D** x·y | **3.3675** | 2.8367 | 2.5762 | **2.4971** | 2.4204 | 2.2133 | 2.0886 | 2.0304 | **1.9747** | 1.9213 | 1.8202 | 1.5994 | 1.4163 | 1.2628 | 1.1331 |
| Ref 258×259 B / D | 1.544 / 3.429 | | | / 2.544 | 1.136 / 2.467 | | 0.990 / 2.129 | 0.965 / 2.070 | 0.940 / 2.013 | / 1.959 | 0.869 / 1.852 | 0.771 / 1.628 | | | |

- Reproduction check: `bound275.py D` with DDIR unset (233-scaled m = 0) gives 3.4288 at 120, which is the referee's 3.429. The change in D comes entirely from the direct m = 0 values; m ≥ 1 was not binding in D.
- B at 120: y 1.1847, x 1.3030. Ext N_U^ 6.4832 now comes from m = 0 (m ≥ 1 is 5.341), so B moves by only −3·10⁻⁴.
- D at 120: y 1.7446, x 1.9303. In the T/K·(…) part, N_g contributes 67 % (ext) / 73 % (core) and N_U 32 % / 26 %.
  - Arithmetic on the printed pieces: with N_U^ = 0 in both layers, x·y(120) = 1.367 × 1.312 = 1.79. Reaching 2.0 by N_U alone needs both N_U^ scaled by ×0.15 (ext ≈ 1.05, core ≈ 0.64), which is not credible.
  - The realistic levers are N_g (m = 0; the g-weight g_f = 8.58 near the wall enters through Γ-integrals) and y_S.
- Between table points: every hat is nonincreasing in K, and T/K is decreasing (258 §2). The one-step grid 128–138 was run at both thresholds.

**Verdict at 2.0 / 2.5 on [120, 160]:**
- **B**: passes both everywhere (margins ×1.158 / ×1.310 at the worst point, K = 120). **REDUCED** (inputs §4).
- **D**: 2.0 holds on [137, 160] and fails on [120, 136]. 2.5 holds on [129, 160] and fails on [120, 128]. **OPEN on [120, 136]**. The m = 0 D inputs are no longer heuristic.

## 4. What remains (honest)
1. **D bottom [120, 136] is OPEN.** The binding term is m = 0 N_g (12.07 / 14.57). m ≥ 1 is not binding, and N_U is secondary.
2. **Inputs still not certified (both models):**
   - far weights r > 100 (B: FARG/FARU; D: 0.089/1.43);
   - D's U file us_3zone = 1.43 flat (assumed U∞) and gs_D as model D rather than the s2_k16/R200 per-cell data (POD);
   - g_sym, Λ₁, Λ₁′ are pol_k16 values in both models;
   - x_S (float, 3·10⁻¹¹);
   - the T/K float bisection;
   - json cell sups taken as given;
   - H1–H4 of 239 for k244/k275/k259.
3. **Core m ≥ 1** still uses 245's analytic-Q cells (core N_U 3.09 at [120, 125]). arb238q would lower this (244: 3.010 → 2.658). It is not run because it is not binding: core m = 0 is 4.26 (D) / 3.91 (B).
4. **Not done:**
   - the 259 joint-covariance analogue for m ≥ 1 (§0 row 1);
   - the V_U tightening via λψ = Φ − νω + νHω (§1);
   - m ≥ 1 y_S at CUT = 5 (IND ≤ 5.5·10⁻³, non-binding).

Reproduce:
```
cd /root/cyl/prod/final_proof/scripts; SP=/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad; O=$SP/d275; export OMP_NUM_THREADS=1
KS="120 125 130 135 140 145 150 155 160 200 240 300 480 960 1920 3840 7680"
CUT=5 LAY=ext WS=D|pol python3 lift275.py $KS > $O/cell_ext_{D,pol}.txt
W="CUT=5 GSJ=$SP/d233/gs_D.json USJ=$SP/d225/us_3zone.json FARG=0.089 FARU=1.43"
env $W LAY=core|ext NG=200 python3 arb244.py 120 140 160 240 960 inf
env $W LAY=ext  NINF_N0=4.92542 NINF_NG=14.3152 python3 k275.py 120
env $W LAY=core NINF_N0=4.22980 NINF_NG=12.0131 python3 k275.py 120
env $W LAY=ext NB=100 ND=100 python3 k259.py 3.12 ; env $W LAY=core NB=100 ND=100 python3 k259.py 3.125
ARB=1 CERT=1 python3 bound275.py B 120 125 ... 160
DDIR=1 DNG_CORE=12.0674 DN0_CORE=4.23613 DNG_EXT=14.5663 DN0_EXT=4.95468 DNU_CORE=$O/k259_core_D.txt DNU_EXT=$O/k259_ext_D.txt \
  ARB=1 CERT=1 python3 bound275.py D 120 125 ... 160
```

## Referee (v60, hostile)
Reruns: `bound275.py B 120` → 1.5437 (×1.158/×1.310); `bound275.py D 120 136 137` (DDIR, k259 files) → 3.3675 / 2.0304 / **1.9747**. Reproduced. `cell_ext_D.txt`: [3840,7680] N_U 7.6806, tail 14.9445 (already √-weighted per its label).
| # | point | verdict |
|---|---|---|
| R1 | Q₁ 57.65 → 40.039 (arb238q, 'ric') | Accepted as the 244 method applied unchanged; not re-run (lift275 > 5 min). M_U 4.454 → ≈ 3.2 consistent with U_S/r₁·ΔQ = 0.0715·17.6 = 1.26. |
| R2 | lift275 k-continuum | Accepted (Lemma 245.1/245.2 unchanged, only the Q import changed). Note N_U per cell **increases** with k (5.7 → 6.85 → 7.68 → 14.9 weighted-tail); the hat relies on the √(K/k) factor — correct per 245 but make explicit that the tail cell entry is post-weight (it is, per file label). |
| R3 | Model D direct m = 0 | Arithmetic reproduced. (H-mono) check on gs_D is a check of a **model** profile — CLOSED (rigorous) is conditional on gs_D being the weight, which is a stand-in (§4). Keep "under H1–H4 and stand-in weights". |
| R4 | Band B 1.544, D ≥ 137 at 2.0 | Reproduced. **Bug:** bound275 D prints "reaches 2.0 when … scaled by 1.000" (and 1.000 for 2.5) at K = 120 — the scale-factor bisection is broken for x·y > target (doc's ×0.751/×0.850 are not what the script prints). Fix or state where 0.751/0.850 came from. |
| R5 | "every hat is nonincreasing in K" | False for a component: core max_{m≥1} N_U grows 3.087 (120) → 3.262 (136) → 3.274 (137). Harmless (core N_U^ is m = 0, 4.26), but the sentence must say "every hat that enters x·y". |
| R6 | Binding = m = 0 N_g in D | Agreed (N_U→0 still leaves 1.79; N_g 12.07/14.57 dominates). |
Status: B REDUCED, D OPEN on [120,136] — as stated. No overclaim beyond R3/R5 wording.
