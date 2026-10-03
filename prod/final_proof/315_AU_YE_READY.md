# 315 — Item 5 certified and packaged (au315.py); Item 3 folded into one full-Y₀^e script (y0e315.py)

Inputs: 308 (+ scripts/a308), 292 + Referee, 277 + Referee, 273, 302, 261 §§1–3, 243 §1.1.
Scripts are in `scripts/a315/`:
- `au315.py` → `au315_consts.json` / `au315_consts.log` (python-flint arb, 64 bit; 8 min on 2 procs, cached). The `verdict` subcommand prints the result.
- `y0e315.py` supersedes `a308/y0e308.py`. Plumbing test: `test/y0e315_test.log` and `test/y0e315_r300.json`, run on the coarse r300 checkpoint plus `test/trace242_r300.json`.

No other file is edited.

## 0. Verdict
| item | status |
|---|---|
| 5. C_U, κ(ρ), w̃ and sup\|w_A\| analytic parts | **CERTIFIED (arb), with one correction to 308.** 308's strip term "(0.019003ρ + 0.001)N0R" was a **vorticity** bound (ν^{−½}x^{−1}φ is ω_R, not u_x). The certified strip velocity sup is ≈ 0.13N0R at ρ = 1. **κ(1) = 0.336**, not 0.260. |
| 5. Verdict at c_N = 0.97, A₁ = 0.50 | ρ = 0.5: **PASS** (T ≤ 0.0577). ρ = 1: **FAIL** for 0.0633 (T ≤ 0.0815) but **PASS** for the 0.0911 cap. ρ ≥ 1.5: FAIL for 0.0633. Model c_N passes everywhere. Thm-A c_N fails. The verdict now waits only on the POD values of c_N, ρ and A₁(300). |
| 3. Y₀^e beyond R_G | **REDUCED to two named exterior inputs** (S_l, δ̄_ext). Everything else is either an exact identity on the orbit's R_G trace or an arb constant. **One script gives the full Y₀^{e,Ω}.** It fixes two defects in y0e308 (§2.1). |

## 1. Item 5

### 1.1 Correction to 308 §1.1 item 3
261/277 write ω = −∂_yΦ with Φ = x^{−½}f(η) and |Φ| ≤ x^{−½}N0·t(η). So ∂_yΦ_R = −ω_R = −ν^{−½}x^{−1}φ_R.

308's "u_x = ∂_yΦ_R = ν^{−½}x^{−1}φ_R ≤ 0.019003ρN0R" bounds the vorticity on the strip. It does not bound the velocity. The number 0.019003 = ν^{−½}/R₀ is exactly 261's K_line, the vorticity trace on x = R₀.

The velocity of w_R = K∗(ω_R1_{x≥R₀}) on the strip is now bounded directly, with the same Lemma W machinery (§1.2). Its frozen-x scale is c_f/√R₀·N0 = 0.054N0.

### 1.2 Certified Lemma W constants (arb)
**Split.** For a z-box, take S₁ = [x₁ − ℓ, x₂ + ℓ] ∩ [R₀, ∞), estimated directly with |ω| ≤ ν^{−½}x′^{−1}√(N0N1)·w^{−½}. S₂ is the remaining full y′-lines, integrated by parts with |Φ| ≤ x′^{−½}N0·t. Any S₁ is a valid split, so ℓ may be chosen per box.

**Reduction to y = 0.**
- For each fixed x′, both majorants (t(|y′|/√(νx′)) and w^{−½}) and both kernels (|z − z′|^{−2} and |z − z′|^{−1}) are symmetric-decreasing in y′.
- Hardy–Littlewood rearrangement in y′, slice by slice, therefore puts the sup over y at y = 0.
- On U the kernels also decrease as x moves away from the wake. Hence **sup_U = value at the corner (R₀, 0)**, which is exact for the majorant integrals.

**Arb ingredients.**
- **Weight tables.** lw is evaluated exactly (243: λ₀ 0.98, R_c 6, γ = 6.92) on an η grid with step 0.01 up to 60. T, t = (T/2)^{½}, ∫t and ∫w^{−½} are upper Darboux sums (1/w is decreasing because lw′ = 8c/(η + √(η² − 16c)) > 0). Tails use lw′ ≥ γ/η.
  - Results: t(0) ≤ 0.94274 (c_f = 0.941412 ✓), ∫t ≤ 3.52593, ∫w^{−½} ≤ 5.05369.
- **Kernel integrals.**
  - S₂: exact arctan in y′ per cell, with the distance taken at the near edge of geometric x′-cells (ratio 1.05). Once a > 20√(νx′), y′ is dropped. The x′ tail is analytic.
  - S₁: ∫_{S₁}dx′/|z − z′| ≤ 2 asinh(W/2|u|) (one-sided asinh(W/|u|) at the corner), integrated exactly in u over geometric cells. The tail beyond η = 40 is analytic.
- **Strip.** The sup over x is a 1-D branch-and-bound on [R₀, 10⁶] (198–2112 leaves per ℓ, 7 rounds).
  - For x ≥ 10⁶ there is an analytic bound, decreasing in x once a* > 1:
    - c₂ ≤ 2√ν∫t/(πx) + (2/x)^{½}t₀(1 + ln a*), with a* = √(2νx)∫t/(πt₀);
    - c₁ ≤ [w₀^{−½}G₁ + 2 asinh(ℓ)√(ν(x+ℓ))∫w^{−½}]/(2π√ν(x − ℓ)).
    - At 10⁶ these give c₂ 0.0089 and c₁ ≤ 0.0056.

| ℓ | c2U | c1U | strip c2S | strip c1S | strip argmax |
|---|---|---|---|---|---|
| 0.5 | 0.06399 | 0.01296 | 0.1211 | 0.0381 | x ≈ 330 |
| 1 | 0.04728 | 0.02176 | 0.0891 | 0.0524 | 339 |
| 2 | 0.03257 | 0.03530 | 0.0612 | 0.0758 | 353 |
| 4 | 0.02060 | 0.05476 | 0.0387 | 0.1109 | 347–383 |
| 8 | 0.01190 | 0.08035 | 0.0224 | 0.1633 | 311–463 |
| 16 | 0.00637 | 0.11113 | 0.0121 | 0.2276 | 321–642 |

**Taking min over ℓ.**
- C_U(ρ) = min_ℓ(c2U + ρ·c1U). At ρ = 1 it is **0.0679**, against 277's float 0.0801. 277's c1U was loose; c2U is +7% Darboux slack.
- C_S(ρ) = max over cells of the common refinement of min_ℓ(c2 + ρ·c1), together with the far bound.

**Reading.** The strip sup sits at x ≈ R₀ + 20…80, not at the corner. Interior points see the wake on both sides, and the IBP majorant grows like log((x − R₀)/ℓ) before the x^{−½} decay takes over. This is a majorant effect: it loses the y′-cancellation. It is the price of a rigorous bound and does not mean the field is larger there.

### 1.3 Assembly (w̃ and sup|w_A| analytic parts finished)
Write w_A = w_R + w̃ on D, and w̃ = h + B̃_wake + B̃_U (the Biot–Savart parts of ω̃ on the strip and on U).
- **Max principle (277 BS∞).** sup_D|h| ≤ a_in^∂ + sup_arc|w_R| + sup_arc|B̃_wake| + sup|B̃_U|. The arc lies in closure(U).
- **On U:** a_U ≤ sup_U|w_R| + sup|h| + sup_U|B̃|.
- **On the strip:** sup_strip|w_A| ≤ sup_strip|w_R| + sup|h| + sup_strip|B̃|.

  **T ≤ (3C_U + C_S)·N0R + E′,  E′ = 2a_in^∂ + 3C̃_U + C̃_S + 4·U_s·K_q.**

Here:
- C̃ are the same constants applied to (Ñ0, Ñ1). This needs ω̃ odd, which holds when ω_A and ω_R are odd (Lemma P).
- K_q = max(K_line√(Ñ0Ñ1), K_arc·e_in) + Σ_U/m(q).
- The 308 "same coefficient on the strip (IND)" assumption is **gone**: C̃_S is certified.

Constants at R₀ = 300, q = 1.15 (arb):

| constant | value | note |
|---|---|---|
| U_s (U-self, z-uniform on ℝ²) | **6.6773** | 261 §2.2 Hölder split, p = 1.85, ρ = 0.5. ‖(1+s)^{−q}‖_{L^p(U)} comes from the exact slice integral in (x, s) coordinates: Σ ∫(x+s)/√(s²+2xs)dx in closed form. Upper sums to s = 10³⁰, then an analytic tail. (261 IND, R₀ = 200: 6.913.) |
| m(q) | **0.032509** (1/m = 30.76) | inf_{s≥0} of r(1+s)LF/F at r = R₀ (the worst case), certified with geometric cells. (261 IND, R₀ = 200: 0.03108.) |
| K_line | **0.0190029** = ν^{−½}/R₀ | sup_η(1+νη²/2)^q w^{−½} = 1 at η = 0. **Proved:** η ≤ R_c because qν/2 < 1/8; η ≥ R_c because the log-derivative is ≤ (2q − γ/2)/η < 0. |
| K_arc | **3.6896** | (1+2R₀)^{q−½}/√(1+R₀). |

### 1.4 Verdict table (`au315.py verdict`, A₁ = 0.50, Ñ0 = Ñ1 = 2e-5, a_in = e_in = Σ_U = 0 ⇒ E′ = 1.7e-5)
| ρ | C_U | C_S | **κ(ρ)** (308) | T at c_N = 0.97 | max c_N for 0.0633 / 0.0911 |
|---|---|---|---|---|---|
| 0.5 | 0.0480 | 0.0937 | **0.2377** (0.1971) | **0.0577 PASS** | 1.065 / 1.533 |
| 1 | 0.0679 | 0.1324 | **0.3360** (0.2602) | **0.0815 FAIL** (cap PASS) | 0.753 / 1.085 |
| 1.5 | 0.0799 | 0.1549 | **0.3947** (0.3234) | 0.0957 FAIL | 0.641 / 0.923 |
| 2 | 0.0899 | 0.1765 | **0.4462** (0.3866) | 0.1082 FAIL | 0.567 / 0.817 |

At ρ = 1:
- c_N = 0.023 gives T = 0.0019 and c_N = 0.15 gives T = 0.0126. Both pass.
- c_N = 7.47 gives T = 0.627, which fails.
- Largest A₁ at c_N = 0.97: **0.441** for 0.0633, 0.528 for 0.0911.

**Status.**
- (★) is a theorem with arb constants, conditional on: Lemma P / Fix(S), Theorem A's Agmon rows (|Φ| ≤ x^{−½}N0t, |ω| ≤ ν^{−½}x^{−1}√(N0N1)w^{−½}), Lemma V_q under (C1)–(C2), and BS∞ (277).
- The orbit inputs are c_N, ρ and A₁(300) (POD).
- Ñ0 and Ñ1 are IND (261 R7). Σ_U is OPEN, but enters only through E′, which allows 2E′ ≲ (0.0633 − κc_NA₁²).
- **With the modulus c_N = 0.97, the item now needs ρ ≲ 0.58 at A₁ = 0.50, or A₁ ≲ 0.44 at ρ = 1.**

## 2. Item 3: full Y₀^{e,Ω} in one script

### 2.1 Two defects in y0e308, fixed
1. **Representative.**
   - y0e308's m = ∇^⊥ψ_h has ψ_h = 0 at R_G, and ∂_rψ_h ≠ 0 there. Zero-extended, it jumps tangentially at R_G, so ∇m ∉ L²(ℝ²). "y0e308 + an exterior piece" is therefore not a valid H¹ representative.
   - New representative: **h_k = K∗(g_k1_{r≥ρ_a})**, with g_k = r_{w,k}/(ik), the whole-plane Biot–Savart. Its curl on [ρ_a, R_G] is the same as y0e308's, so the 308/302 admissibility carries over.
   - Plancherel gives exactly **O1 = ‖∇h_k‖_{L²(r≥ρ_a)} ≤ (‖r_{w,k}‖²_{in} + ‖r_{w,k}‖²_{r>R_G})^{½}/k**. No FD solve is needed.
   - Ring sups (O2): the inner part uses the per-m whole-plane Green's function with stable A/B recursions and gauge ψ₀(ρ_a) = 0. The outer part is analytic (arb):
     - sup_ring|h_out| ≤ (1/2π)·(R_G/(R_G−ρ_b))·√(2π/R_G)·‖r^{½}r_w‖_{r>R_G}/k;
     - the ψ/r term is the same times ρ_b/ρ_a. With gauge ψ_out(0) = 0, the m = 0 part vanishes on the ring.
2. **Harmonic range.** The residual's quadratic term reaches (2K, 2M), but y0e308 kept only k ≤ K, |m| ≤ M. y0e315 keeps k ≤ 2K and |m| ≤ 2M. This is aliasing-free, since NT = 4K+4 and NTH = 4M+4.

### 2.2 The part beyond R_G
Take x̄_ext := the Galerkin's own exterior continuation (gal_bc: exact linear Oseen exterior about e₁, per k). Then on r > R_G:

  r_{w,k} = Σ_j u_{k−j}·∇ζ_j − e₁·∇ζ_k ⇒ **‖r^β r_{w,k}‖ ≤ Σ_{|j|,|k−j|≤K} S_{|k−j|}·E^β_{|j|}** (β = 0, ½).

Here S₀ = δ̄_ext = sup_{r>R_G}|u₀ − e₁| and S_l = sup_{r>R_G}|u_l|.

- **E⁰_j = ‖∇ζ_j‖_{L²(r>R_G)} is exact from the R_G trace** (energy identity; Re λ = 0):
  ν‖∇ζ‖² = ½∮|ζ|²cos θ R dθ − ν Re∮ζ̄ζ_r R dθ.
  The script warns if this comes out negative, which would mean the trace pair is not a decaying exterior solution.
- **E^½_j** comes from the φ = r identity, which needs ‖ζ_j‖:
  - for j ≠ 0, the imaginary part of the φ = 1 identity gives ‖ζ_j‖ ≤ (E + √(E² + 4jΩν|Im∮ζ̄ζ_r R|))/(2jΩ);
  - ‖ζ₀‖ is an input; the default is the Oseen-wake IND value D²√(2π)/(8πν^{3/2}√R_G), giving ‖ζ₀‖ ≈ 1.52.

**Plumbing test** (coarse r300, K = 2, M = 24; the numbers mean nothing):
- The pipeline part is 1.58, against y0e308's 1.44. The k = 1 O1 is 0.234 vs 0.229.
- E_j = 3.6e-2, 6.5e-5, 1.0e-6; E^½₀ = 6.15.
- The FULL value is 357. It is dominated by **S₁·E^½₀**: the street's k = 1 velocity in the mean-wake vorticity gradient, entering the ring's m = ±1 sups through the 133.05 cut coefficient. The coarse checkpoint's trace242 Usup₁ = 7.8 is garbage.
- **Expected structure on the production orbit:** Y_out ≈ λ·4·(14.011 + 133.05·ρ_b/ρ_a)·0.026·S₁E^½₀ ≈ 5.1·S₁ (at E^½₀ ≈ 6). This is O(1) unless S₁ ≲ 0.05. It is the scale-critical piece that 105/302 warned about, now as one explicit product.

**Status: REDUCED.**
- Exact or arb: O1 split; ring transfer constants; E^β_j from the trace (float evaluation of the orbit trace).
- Inputs:
  - S_l, l ≠ 0 (sup of the exterior street velocity). The trace242 Usup is Lemma S frozen-x, covers the wake region only, and is IND; the street on U is OPEN (242).
  - δ̄_ext. Default: Oseenlet 1.608232·D/√(R_G−1) + 0.0633, i.e. the item-5 budget.
  - ‖ζ₀‖.
- Conditions:
  - **Y-blend**: C¹ matching of x̄_G and x̄_ext at R_G. Row A is a Laplace DtN, inexact when ζ_k ≠ 0 outside. A velocity jump at R_G puts a single layer into curl F; it belongs to the flux class and is not booked here.
  - The DtN-row residual (the solve tolerance).
- **Next lever:** sharpen the m = ±1 ring transfer, or the 133.05 coefficient (302 flagged it as crude). Both multiply S₁E^½₀.

## 3. Pod commands
```
cd /root/cyl/prod/final_proof/scripts
# A1(300): k=1 'A' of trace242 (BETA default 0.25 = the e^{eta^2/4} of the A_k definition; the docstring's 0.125 conflicts -- check)
cd a242 && GAL_R=300 OMP_NUM_THREADS=1 python3 trace242.py $ORBIT_NPZ 1.47 && cd ..        # -> a242/trace242_<orbit>.json
# Item 5 verdict (constants cached in a315/au315_consts.json; 'python3 a315/au315.py consts' re-certifies, 8 min)
python3 a315/au315.py verdict --cN <c_N> --rho <rho> --trace a242/trace242_<orbit>.json [--Nt0 .. --Nt1 .. --a_in .. --e_in .. --SigmaU ..]
# Item 3 full Y0^e,Omega (≈2 GB at K=16, M=603 with CHUNK=50)
GAL_R=300 OMP_NUM_THREADS=1 NR=6000 CHUNK=50 python3 a315/y0e315.py $ORBIT_NPZ --trace a242/trace242_<orbit>.json [--dbar ..] [--zeta0 ..]
#   convergence: rerun with NR=12000
```

## Referee (v67, 2026-10-01): ACCEPTED
- **The correction to 308 is correct.** 308 l.29 writes u_x = ∂_yΦ_R. But ω = −∂_yΦ, so ∂_yΦ_R is the vorticity, and 0.019003 = ν^{−½}/R₀ = K_line is a vorticity trace.
- **The numbers reproduce.** `au315.py verdict` (cached arb constants) gives:

| ρ | κ | T at c_N 0.97 | vs 0.0633 | vs cap 0.0911 |
|---|---|---|---|---|
| 0.5 | 0.23766 | 0.05765 | PASS | — |
| 1 | 0.33597 | 0.08149 | FAIL | PASS |

  At ρ = 1 the largest admissible A₁ is 0.4407 and the largest admissible c_N is 0.7534.
- **Strip sup check:** C_S(1) = κ − 3C_U = 0.33597 − 0.2037 = 0.1323, which matches 0.132.
- **Caveats:**
  - The arb constants were not re-certified here (8 min). The cache was used.
  - The rearrangement step (sup at y = 0, then at the corner) relies on symmetric-decreasing majorants, which is fine.
  - Σ_U is OPEN.
  - The item 3 reduction is accepted as a reduction. S₁E^½₀ is the scale-critical product.
