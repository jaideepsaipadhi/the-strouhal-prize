# 258 — y_S at the C² cut (arb, 838 + 3540 points) with the Lemma K cover at N₀ ≤ 4.2361; the consistent CUT = 5 band (244 m = 0 + 245 m ≥ 1 cells)

Inputs: 216 §3 (arb216_m0, rank-2 reduction), 225 §3.2 (Lemma K), 244 (Lemma 244.1, arb244/k244 m = 0, bound244), 245 (d245 17-k grid, lift245 cells, Lemmas 245.1/245.2), Referee 244/245/246.
Convention: C² smootherstep s = 6τ⁵ − 15τ⁴ + 10τ³, χ = 1 − s(τ), same supports (core S = [37, 50]); ν = 2/65, Ω₀ = 0.4365431628, Ω_lo = 0.4355.
New scripts (scripts/):
- `arb258_ys.py`: arb216_m0 with a general cut (`CUT=5` default, `CUT=3` reproduces 216 to all digits: 0.2528806556 @120). Precision ladder 640 → 480 → 320 → 1000 → 1280 (see §1.2).
- `bound258.py`: bound244 ARB = 1, CERT = 1 path, with m ≥ 1 from the d245 grid + lift245 cells (both models) and ŷ_S from the §1 grids.
Data: scratchpad/d258/{ys838_cut5.json, ys3540_cut5.json, log*.txt, b258_B.txt, b258_D.txt}.
All runs local (OMP = 1): 838 grid ≈ 2 min, 3540 grid ≈ 8 min (two processes, <5 min CPU each), bound258 < 5 s. **No POD needed for this doc.**

## 0. Verdict
| item | status |
|---|---|
| arb y_S(k), m = 0, 0F, CUT = 5 at the 838 grid points (ratio 1.01, 120 → 4.97·10⁵) and the 3540 dense points (ratio 1.001, k_eff 119.5 → 4097) | **CLOSED (rigorous)** at grid points. By Lemma 244.1, [Δχ] = 0 at r₁, r₂, so F₂ = λχ′ − ν(Δχ)′ is the **whole** β-output (no δ part): this is a full H⁻¹ bound, not a regular part |
| Ratio CUT5/CUT3 | ×1.0904–1.0962 over the grid (FD 245: 1.0961). y_S k^{1/4} ∈ [0.9174, 0.9218] (CUT = 3: [0.8370, 0.8441]) |
| Lemma K cover with N₀ ≤ 4.2361 (k244), ε = 0.0283 (recomputed at CUT = 5: 0.02813) | **CLOSED (rigorous) under k244's H1–H4.** ŷ_S(120) = **0.2819** (was 0.2572 at CUT = 3/N₀ 3.8546). The between-grid IND item of 216/225 is removed |
| Band B (pol_k16) | x·y(120) = **1.897 ≤ 2.0** (margin ×1.031 on remainder constants; ×1.168 for 2.5). y_S tolerance was 0.347; used 0.2819. **REDUCED** (stand-in weights, x_S, T/K float; §3) |
| Band D (R200 8-zone) | x·y(120) = **4.041 (FAILS)**. ≤ 2.0 from **K = 144** (143: 2.009); ≤ 2.5 from **K = 136** (135: 2.509). **OPEN on K ∈ [120, 143]**; m = 0 still 233-heuristic D/pol scaling |

## 1. y_S at CUT = 5
### 1.1 Change from 216
Only χ changes. With p := −s′(τ), p′ = −s″, p″ = −s‴:
  χ′ = p/(Lt),  Δχ = p′/(L²t²),  (Δχ)′ = p″/(L³t³) − 2p′/(L²t³),  χ″ = Δχ − χ′/t.
CUT = 5: p = −30τ²(1−τ)², p′ = −60τ(1−τ)(1−2τ), p″ = −60(1 − 6τ + 6τ²). p′(0) = p′(1) = 0, so ∫F₂ dt = λ(χ(r₂) − χ(r₁)) − ν[Δχ] = −λ exactly.
The α-part crude bound uses the rigorous ball sup of |χ′|, |χ″|, |Δχ|, |(Δχ)′| (same code, new χ); ‖T_α‖ ≤ 6e-24 at k = 120, ≤ 1e-76 at 960.

### 1.2 Precision (numerical, not mathematical)
flint's acb Bessel K loses almost all digits in |z| bands that depend on the working precision (e.g. |κ| ≈ 300, k ≈ 6000–7500, at 640 bits: K₁ has 5 digits, the Lommel difference is [±4e-109]). This, not the module constants, caused 216's NaNs.
arb258_ys therefore reloads the module at the next precision in the ladder until the enclosure is finite with rad < 1e-4·mid. Every accepted value is the **upper** endpoint of a rigorous ball.
Used: 640 bits at 787 + 3540 points; 1280 at 49; 480 at 2.

### 1.3 Grid values (upper bounds)
| k | 120 | 155.4 | 199.3 | 478.5 | 960.2 | 1927 | 7683 | 30633 | 4.97e5 |
|---|---|---|---|---|---|---|---|---|---|
| y_S CUT = 5 | 0.2771845 | 0.2599796 | 0.2444274 | 0.1966366 | 0.1653301 | 0.1389784 | 0.0984107 | 0.0696635 | 0.0347223 |
| CUT = 3 (216) | 0.2528807 | | | | | | 0.0897899 | | 0.0316778 |

### 1.4 Lemma K cover (225 §3.2, verbatim with new constants)
Cell [k_i, k_{i+1}], ρ = 1 − k_i/k_{i+1} ≤ 0.001 (dense) / 0.0101 (838 grid): y_S(k′) ≤ [y_S(k_i) + ρ(ε + N₀(k_i))]/(1 − ρ).
- **N₀(k_i) ≤ 4.23613**: k244 k-uniform core bound (k ≥ 120 at Ω_lo). The two dense cells whose left endpoint has Ωk below 0.4355·120 (k_eff = 119.5, 119.62) are covered by arb244 point runs at the matching k: N₀ ≤ 4.22698 at both (k = 119.786, 119.906 at Ω_lo). Rigorous.
- **ε**: ν[(2H + L + 47.03D)/(Ωk) + (4a + 23.71L)/√(2νΩk)] at Ωk = 0.4355·119. CUT = 5: (a, H, L, D) = (0.1453, 0.0396, 0.0412, 0.0434) → ε = 0.02813. 0.0283 is kept (conservative). Elementary (sampled, 0.1 % margin, as 216/225).
- Ω_lo is built in: ŷ_S(K) = max over cells meeting [K·Ω_lo/Ω₀, ∞).

| K | 120 | 130 | 140 | 150 | 160 | 200 | 480 | 960 |
|---|---|---|---|---|---|---|---|---|
| ŷ_S (cover) | **0.2819** | 0.2765 | 0.2715 | 0.2670 | 0.2628 | 0.2489 | 0.2011 | 0.1699 |
| 225 (CUT = 3, N₀ 3.8546) | 0.2572 | | | | 0.2398 | | | 0.1550 |

Cover cost at 120: +1.7 % over the point value. Beyond 4.97·10⁵: 203 (uniform), unchanged.
Referee 244's estimate (0.282, additive) is confirmed: ŷ_S 0.2819, and the N₀ increase is absorbed in the ×1.001 dense cells.

## 2. Consistent band (bound258; Lemma 225 pairing, θ-term included)
Inputs:
- m = 0: 244 certified (NU cover, Ng/N₀ k-uniform, N₁ arb244 grid). For D, the 233 FD D/pol scaling (heuristic).
- m ≥ 1: 245's full 17-k CUT = 5 arb238 grid **and** the lift245 k-continuum cells, both models (no ratio heuristic for pol, no partial grid for D). The tail cell [7680, ∞) uses √(K/7680)·N_lift (Lemma 245.2).
- ŷ_S: §1.4.

| K | 120 | 125 | 130 | 135 | 136 | 140 | 143 | 144 | 145 | 150 | 155 | 160 | 200 | 480 | 960 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **B** x·y | **1.897** | 1.617 | 1.395 | 1.216 | | 1.062 | 0.988 | 0.964 | 0.942 | 0.841 | 0.756 | 0.679 | 0.353 | 0.049 | 0.014 |
| **D** x·y | **4.041** | 3.406 | 2.907 | 2.509 | **2.439** | 2.173 | 2.009 | **1.959** | 1.910 | 1.692 | 1.509 | 1.347 | 0.667 | 0.080 | 0.022 |
| 244 B / D | 1.858 / 3.985 | 1.582 / 3.355 | 1.363 / 2.861 | 1.187 / 2.467 | | 1.035 / 2.134 | / 1.972 | | 0.917 / 1.874 | 0.818 / 1.659 | 0.734 / 1.478 | 0.659 / 1.318 | | | |

B at 120: y ≤ 1.2048, x ≤ 1.5745. Core NU 4.150 (m = 0) vs m ≥ 1 cell 2.637; ext NU 9.736 vs 6.486. m ≥ 1 is **not binding** for K ≤ 200 in either model.
At K = 480, 960 the core m ≥ 1 cell hat binds (B 4.72, 5.31; D 5.33, 6.00: the wide cells [240, 480], [480, 960] and the tail cell). Harmless (x·y ≤ 0.08).
The whole change from 244 in B is y_S: +0.0247 in ŷ_S gives +0.039 in x·y. x is unchanged (1.5745).
D at 120: y 1.776, x 2.276. D moves +0.056 at 120; the 2.0 threshold moves 143 → 144, and 2.5 moves 135 → 136.

**Verdict at 2.0 / 2.5:**
- B: passes both on K ≥ 120. Margin on remainder constants ×1.031 (2.0) / ×1.168 (2.5).
- D: fails on [120, 143] (2.0) and [120, 135] (2.5).

Between table K: T/K is decreasing (Lemma 225 §3.1). ŷ_S and every sup-type hat (NU cover, cells, k-uniform Ng/N₀) are nonincreasing in K. The only non-monotone piece is N₁^ (the grid value at the table k ≤ K). Its weight is θL₁T/K², under 3·10⁻³ of x·y. The one-step grid was run at the thresholds.

## 3. What remains (honest)
1. **B is REDUCED, not closed.** Every m = 0 and m ≥ 1 frozen constant and ŷ_S is now a CUT = 5 rigorous bound, under H1–H4 of 239 for k244. Open inputs:
   - pol_k16 weights are a stand-in (s2_k16/R200 per-cell data is POD);
   - x_S (FLOAT, 3e-11);
   - the ext far stand-ins (FARG/FARU);
   - the T/K float bisection;
   - Λ₁, Λ₁′, g_sym are pol_k16 values.
   - The D = C_d interval of round v56 does not enter these frozen constants directly. It enters through the orbit weights, which are not redone here.
2. **m ≥ 1 y_S at CUT = 5: not done.** It is IND ≤ 5e-3 (216, CUT = 3) times ≈ 1.1, against m = 0's 0.28, so it is not binding. It is the same finite-rank structure (I_m, K_m, r^{±m}) and cheap, but it was not run.
3. **Model D: OPEN on [120, 143]** at 2.0. Its m = 0 values are 233-heuristic scaled. It needs a per-cell D file through arb244/k244 (GSJ/USJ), as 244 §4 item 3.
   - The lever is still the ext m = 0 S-local N_U: 10.77 (D) against FD ≈ 4.2–4.7. That is 226 §5.3's exact local Bessel solve on S.
4. Core m ≥ 1 N_U could use 244's Riccati-Q fix (2.658 against d245's 3.010 at 120). This is not used because it is not binding.
5. Precision note: any future arb Bessel run must use the precision ladder (§1.2). A NaN or loose ball at one precision is a flint algorithm-switch artifact and is not a failure of the bound.

Reproduce:
```
cd /root/cyl/prod/final_proof/scripts; D=$SP/d258
CUT=5 python3 arb258_ys.py --file $D/k838.txt  $D/ys838_cut5.json   # CUT=3 python3 arb258_ys.py 120 -> 0.2528806556 (216)
CUT=5 python3 arb258_ys.py --file $D/k3540.txt $D/ys3540_cut5.json
ARB=1 CERT=1 python3 bound258.py B|D 120 125 130 135 136 140 141 142 143 144 145 150 155 160 200 480 960
```

## Referee 257/258/259/260
(Hostile referee, round v56. Reruns: `ux257.py`; `c1_260_arb.py 30`, `cchi260_arb.py`, `sweep260.py 0.4355` (CUT=5); `bound258.py B|D 120`; and a combined bound (scratchpad/bound_ref258x259.py = bound258 with 259's k259 cover in ZARB NU). All reproduce the printed digits unless stated.)

**257**
- R1 (gap, C_g). §1.2 absorption assumes M = sup e^{βd}|∇k| < ∞ a priori. "True for the smooth solution with Lemma T decay" is not proved: Lemma T is a bound on k, not on ∇k. The fix is standard: run the same representation with a truncated weight min(e^{βd}, N) (or β−ε), where M_N is finite by interior regularity, and let N → ∞. Nothing in the doc does this. **C_g stays REDUCED (M < ∞ lemma missing) + IND**, not "CLOSED as a lemma". The same applies to G_V (Lemma V′).
- R2 (τ). §1.3 gives T only for τ ≤ 1. On U near θ = π, ∂ₓd = −2, so τ = 2. If C_g is used on all of r ≥ R₀ and not only on 237's backward-wake regime, the τ = 2 row is needed. That row exists in opt_13_1_2_0.09.log: T = 457 at δ̄ = 0.2 (C_g-eq 12.9, **above 237's ≤ 10 budget**), and 386.7 at δ̄ = 0.167. The doc must state that the C_g application region has τ ≤ 1.
- R3. δ̄ in the absorption includes a_U (OPEN), so T is conditional on a_U + sup|w_A| ≤ 0.033.
- R4 (inf Ū_x). Reproduced: 0.112925·D, and 1 − sup = 0.8340002 at D = 1.47. Nit: the allowed a_U at u_* = 0.834 is **+2.3e-7**, not −2e-7. The conclusion stands anyway: u_* = 0.834 is dead at D = 1.47, and u_* = 0.80 is the right choice. The Oseenlet part is CLOSED. The x ≥ R₀ claim is argued by r^{−½} monotonicity plus the r ≤ 1000 grid; acceptable.
- R5 (250 rewrite). Re-derived: L e^{−β′d} = β′e^{−β′d}[(1−2νβ′)t − w·∇d + ν/r], |∇d|² = 2t, Δd = 1/r. With the worst sign of w₁, minimising over t gives exactly r w₂² ≤ 2ν(a − |w₁|). The numbers check (8 → a = 0.5077; 7.2e-4 = 0.38²/200). The retraction is correct. The obstruction (the trace at θ = π) is correctly identified. §0 row 5 of 250 is still not edited, so there is an internal inconsistency until it is.

**258**
- Reproduced: bound258 B 120 → 1.8970 (×1.031); D → 4.0414. The precision ladder is sound in principle, because every accepted value is the upper endpoint of a finite ball. y_S point 0.27718 and cover 0.2819: accepted, **CLOSED at the grid + Lemma K under k244 H1–H4**. m ≥ 1 y_S at CUT = 5 is not run (IND, non-binding).

**Consistent band (258 y_S CUT = 5 + 245 m ≥ 1 cells + 259 N_U cover)**. This combination replaces both 258's and 259's band tables.
| K | 120 | 129 | 130 | 135 | 136 | 137 | 138 | 140 | 145 |
|---|---|---|---|---|---|---|---|---|---|
| B x·y | **1.544** | | 1.136 | 0.990 | 0.965 | 0.940 | | 0.869 | 0.771 |
| D x·y | **3.429** | 2.544 | **2.467** | 2.129 | 2.070 | 2.013 | **1.959** | 1.852 | 1.628 |
- B: margin **×1.157 (2.0) / ×1.310 (2.5)**. 259's 1.512 / ×1.170 used the CUT = 3 y_S and is superseded. **REDUCED** (pol_k16 stand-in, x_S, FARG/FARU, T/K float).
- D: ≤ 2.0 from **K = 138**, ≤ 2.5 from **K = 130**. **OPEN on [120, 137]**. The D m = 0 values are still 233-heuristic scaled.
- Binding: in B at K = 120 the ext N_U^ = 6.4859 is **set by the m ≥ 1 cell (6.486)**, not by m = 0 (6.4832). Any further m = 0 N_U work buys nothing in B until ext m ≥ 1 is tightened. This confirms 259 §4's heuristic, now on 245's cells.

**259**
- Lemma 259.1: re-derived. Cov(A(η)) = δ/L + 2L min(τ, τ′) + 1 a.e. (cross term 1_{τ<τ′} + 1_{τ′<τ}). diag(w²) ≤ μ² gives the PSD bound. The independence of the in-part and the S-part rests on the disjoint white-noise supports, which is fine. **PROVED.**
- Lemma 259.3: the "degree ≤ 5" claim for ph′ and 2ph + τph′ is taken from the code, not re-checked.
- Lemma 259.2: the dominant piece is 2μ sup|ph|/L (continuous spectrum). Correct, and honestly flagged.
- Ext 6.4567 / cover 6.4832: accepted as **CLOSED under H1–H4**. E_U = 1.85 is still added in full.
- The λψ cancellation (§3) is **IND only**. The sign bookkeeping is admitted unverified, and "drop the white part → 4.179" is not a bound. Its payoff is capped (B 1.456, D at K ≈ 135 per 259's own estimate) because ext m ≥ 1 binds. Low priority.
- The "ext m ≥ 1 N_U binding" item is now confirmed on 245's cells (see above) and is no longer merely a heuristic.

**260**
- Reproduced: c₁ = [1.34647429487 ± 3.1e-12], ‖Π₂‖ 1.502017, C_χ 4.79775 / 1.36497, and the sweep K* 1.3942e6 / 2.1702e6 (and 2.12e6 / 3.32e6 at 2.0). Rows match.
- Checked e₁: σ* = b/(c² − 1) = 0.579 gives e₁² = 14.17, e₁ = 3.764 ✓.
- c_ee = 12.04 being uncounted in 249 is a **genuine undercount** of 249's K*. It costs ×1.05.
- ρ_b split: correct. The split is exact by linearity, and 105's 1_{r<ρ_b} / 1_{r≥ρ_a} double-counts the ramp. **The 105 edit IS needed**, but it is a choice, not uniqueness: a ρ_a split is also legitimate (with no rank-one c_ee, and an e-row on the inner piece). ρ_b is fine because its constants are now certified.
- **Blocking:** the E_ee^tail flux/Ω slot on r ≥ 50 is OPEN (there is no sup-level N(u₂) in the chain). Every K* is conditional on it. Of the two routes, (ii) (an L² slot on the leakage band) is the cheaper one, but it touches Theorem N. The street beyond 200 (S1) is still an assumption.
- Minor: sweep260's Δw includes the 4.6097 loc slot in all variants, including "no c_ee". This is harmless, but the table label should say so.
- Status: the constants are **CLOSED**. K* is **REDUCED + OPEN (flux slot)**. The low band is 120 ≤ K < 2.17e6 (W0).
