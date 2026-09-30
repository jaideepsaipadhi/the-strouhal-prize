# 233: band bottom [120, ~143] with the certified R200 8-zone g-profile (model D)

Inputs:
- 225: Lemma 225, bound225, model A (3-zone), m ≥ 1 sweep protocol, y_S cover.
- 226 + Referee 226: arb m = 0 constants on pol_k16 weights, and the ratio-scaling of A/C.
- 211: midk211 machinery.

New certified data: R200 orbit s1_k16, gs_sup Gfull = sup_τ |∇U| per radial cell, max per zone.

| zone | [1, 1.004] | [1.004, 1.05] | [1.05, 1.1] | [1.1, 1.15] | [1.15, 1.2] | [1.2, 1.323] | [1.323, 100] | r ≥ 100 |
|---|---|---|---|---|---|---|---|---|
| g ≤ | 8.580 | 8.219 | 6.462 | 4.890 | 3.853 | 3.271 | 2.551 | 0.0890 |

U(r) ≤ min(1.43, ∫₁^r g). U_far (r > 100, ext) = 1.43 is the **ASSUMED** stand-in, as in 225.

**Model D** is this piecewise-constant majorant.
- Weight file: scratchpad/d233/gs_D.json. Cells have ratio ≤ 1.004 and do not cross zone edges. midk's node weight is the max over the cells meeting [re^{−1.01h}, re^{1.01h}], so zone values bleed outward by one node (conservative).
- U file: d225/us_3zone.json (1.43), clipped by ∫g inside midk.
- Other constants are as in 225 model A: U∞ = 1.43, g_f = 8.580, g_sym = 4.2924 (225's value, not re-derived per zone), Λ₁/Λ₁′ from pol_k16, Ω_lo = 0.4355.

Scripts and data:
- `scripts/bound233.py [A|B|C|D] K…`, with env ARB=1 for variant (ii). It is a copy of bound225 plus model D and the ARB switch.
- Data: scratchpad/d233/{z_core, z_ext, sw_core120, sw_ext120, b233}.txt.
- Weighted norms come from midk225.py (hx 1e-3, OMP = 1). Total runtime is about 4 min.
- Sanity check: the same run with the 3-zone file reproduces 225 A exactly (Ng 12.7445, NU 3.3665; m = 1: 3.1280 / 0.6458).

## 0. Verdict
| item | status |
|---|---|
| Model D N_g, N_U: m = 0 0F core + ext at k ∈ {120, 140, 160, 240, 960, 3840, ∞} | computed exactly as in 225 (FD, **IND**) |
| m ≥ 1 sweep, k = 120: core m = 1–30, 40–220 step 20; ext m = 1–30, 40–440 step 20 | computed as in 225 (subsampled, hx 1e-3 **not converged**: same caveat as 225 §2 and Referee 225). **Not binding**: all m ≥ 1 values lie below the 0F values |
| (i) FD constants, target 2.0 | x·y = **2.37 at K = 120: FAILS.** ≤ 2.0 from **K = 125** (1.995); 1.18 at 143 |
| (i) FD constants, target 2.5 | **passes on all of [120, ∞)** in the table (2.37 at 120) |
| (ii) arb-scaled constants, target 2.0 | x·y = **3.12 at K = 120: FAILS.** ≤ 2.0 from **K = 134** (1.99); 1.56 at 143 |
| (ii) arb-scaled constants, target 2.5 | ≤ 2.5 from **K = 127** (2.46) |
| Band bottom [120, ~143] | **OPEN.** The failing band shrinks: FD from K ≤ 133 (A) to K ≤ 124 (D); arb-scaled from K ≲ 142 (A) to K ≤ 133 (D). **CLOSED (IND) for K ≥ 125 (FD) / K ≥ 134 (arb-scaled), target 2.0** |

## 1. Weighted norms (model D; A and B for comparison)
**0F, m = 0 (FD, hx 1e-3):**

| k | 120 | 140 | 160 | 240 | 960 | 3840 | ∞ |
|---|---|---|---|---|---|---|---|
| N_g core D | 10.709 | 10.730 | 10.746 | 10.790 | 10.880 | 10.915 | **10.949** |
| N_U core D | **3.193** | 3.154 | 3.121 | 3.026 | 2.772 | 2.628 | 2.493 |
| N_g ext D | 12.721 | 12.750 | 12.774 | 12.837 | 12.965 | 13.016 | **13.063** |
| N_U ext D | **4.253** | 4.203 | 4.161 | 4.039 | 3.813 | 3.812 | 3.812 |

N₀ and N₁ are weight-free and identical to 225.

N_g(∞) across models:

| model | core | ext |
|---|---|---|
| A | 12.924 | 15.848 |
| D | 10.949 (−15 %) | 13.063 (−18 %) |
| B, pol_k16 | 6.10 | 7.92 |

**m ≥ 1 (k = 120), D:**

| layer | quantity | m = 1 | m = 2 | m = 10 | m = 100 | m = 200 | m = 440 |
|---|---|---|---|---|---|---|---|
| core | N_g | 3.125 | 2.345 | 0.874 | … | … | |
| core | N_U | 0.646 | 0.412 | 0.330 | ≤ 0.33 | ≤ 0.33 | |
| ext | N_g | 4.535 | 3.149 | 1.231 | 0.195 | 0.102 | 0.059 |
| ext | N_U | 2.078 | 1.563 | 1.563 | 1.555 | 1.533 | 1.438 |

m ≥ 1 is essentially unchanged from A: the m ≥ 1 adjoint mass sits near S, not in the wall layer.
Lemma 225 cutoffs at K = 120 (D, FD): m₀^U = 193 / 372 and m₀^g = 9 / 12, all inside the swept range. For K ≥ 155 (FD) the cap binds and the Lemma M tail enters (NU^ 3.22–3.52), as in 225.

## 2. Variant (ii): arb scaling (exactly as Referee 226)
For m = 0 only, and for each layer and each constant q ∈ {N_U, N_g}:

  q_arb(D) := q_arb226(pol_k16) × q_FD(D) / q_FD(pol_k16).

- N_U is scaled at the same table k (120, 140, 160, 240, 960).
- N_g is scaled as 226's k-uniform value (main(∞) + g_f·E₀(120) = 6.1327 core / 8.0578 ext) × FD_D(∞)/FD_B(∞).
- N₀, N₁ and m ≥ 1 stay FD (arb N₀ and N₁ are within 0.5 % / 2.6 % of FD, and are weight-free).
- **This is a heuristic.** It assumes the arb/FD ratio is weight-independent. It is not a certified bound for D. A true arb run with gs_D.json needs arb226 with the D weights.

Resulting constants at K = 120:

| constant | core | ext |
|---|---|---|
| N_U | 3.851 | 8.661 |
| N_g | 11.008 | 13.286 |

The ext N_U (×2.04 lossy, 226 §2.4) is now the largest single inflation.

## 3. Band table (bound233; y_S, T/K as in 225)
| K | 120 | 125 | 127 | 130 | 134 | 135 | 140 | 143 | 145 | 150 | 155 | 160 | 200 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T/K | 0.0886 | 0.0809 | | 0.0742 | | 0.0685 | 0.0636 | 0.0609 | 0.0593 | 0.0554 | 0.0520 | 0.0490 | 0.0329 |
| **D (i) FD** x·y | **2.366** | **1.995** | 1.870 | 1.704 | 1.514 | 1.472 | 1.278 | 1.182 | 1.124 | 0.996 | 0.890 | 0.801 | 0.409 |
| **D (ii) arb-sc.** x·y | **3.116** | 2.627 | **2.462** | 2.243 | **1.992** | 1.936 | 1.682 | 1.555 | 1.479 | 1.310 | 1.169 | 1.046 | 0.518 |
| A (i) FD (= 225) | 3.118 | 2.626 | | 2.240 | | 1.932 | 1.673 | 1.546 | 1.469 | 1.301 | 1.159 | 1.035 | 0.517 |
| A (ii) arb-sc. (= Ref 226) | 4.017 | 3.382 | | 2.883 | | 2.486 | 2.152 | 1.989 | 1.890 | 1.672 | 1.490 | 1.329 | 0.653 |

Thresholds for model D:

| variant | target 2.0 | target 2.5 |
|---|---|---|
| (i) FD | K ≥ 125 (124: 2.062) | K ≥ 120 (2.366) |
| (ii) arb-scaled | K ≥ 134 (133: 2.051) | K ≥ 127 (126: 2.543) |

Composition at K = 120, D (i):
- y = 0.257 + 0.0886·(3.19 + 10.95 + θ-term) = 1.524
- x = 0.0886·(4.25 + 13.06 + θ) = 1.552

N_g is 77 % of the core bracket and 75 % of the ext bracket.

**What would close K = 120 at 2.0:**
- **(i)** Scaling all remainder constants by s gives x·y = 2.0 at s ≈ 0.915. The equivalent is N_g ≈ 9.6 core / 11.6 ext, which is about 12 % below D.
- **(ii)** Reaching 2.0 needs ×0.79 overall. Recovering the ext N_U to FD (226 §5.3) gives 8.66 → 4.25; by hand, x·y ≈ (0.257 + 0.0886·15.0)(0.0886·17.5) ≈ 1.59·1.55 ≈ 2.47. That is still > 2.0 without a finer g profile.
- The zone maxima 8.219 on [1.004, 1.05] and 6.462 on [1.05, 1.1] carry most of N_g: 211 puts about 43 % of ‖gz‖² on [1, 1.31], concentrated in e1/e2.
- A finer per-cell profile inside [1.004, 1.1] (the true g decays across the wall layer, but the 8-zone max is flat on each zone) is the cheapest lever. The per-cell JSON (POD) is needed, not zone maxima.

## 4. Status
- **CLOSED (IND)**, target 2.0: K ≥ 125 (FD) / K ≥ 134 (arb-scaled heuristic), through K = 200. K > 200 follows as in 225 (decreasing).
- **CLOSED (IND)**, target 2.5: all K ≥ 120 (FD); K ≥ 127 (arb-scaled).
- **OPEN**: K ∈ [120, 124] (FD) / [120, 133] (arb-scaled) at target 2.0. The deficit at K = 120 is 18 % (FD) / 56 % (arb-scaled).
- The status is not upgraded, for these reasons (inherited from 225/226):
  - The m ≥ 1 sweep is subsampled and not hx-converged. It is not binding here: the m ≥ 1 max is 3.13 / 4.54 for N_g against 10.95 / 13.06 at 0F.
  - The k-sup between table points is IND.
  - D's m = 0 constants are FD, not arb. Variant (ii) is ratio-scaled, not certified.
  - Still stand-ins: g_sym (4.2924), Λ₁ and Λ₁′ from pol_k16, Ω_lo = 0.4355 (conservative vs St 0.14534), and U_far = 1.43 for r > 100.
  - The zone data is certified gs_sup; the node-bleed of midk's weight mapping is conservative.
- POD, to close the bottom:
  - (a) Per-cell R200 gs_sup JSON into midk225 (replace gs_D.json) and rerun bound233 D.
  - (b) `NG=200 python3 arb226.py 120 140 160 240 960 inf` (core + LAY=ext) with the R200 per-cell weights, in place of the ratio scaling.
  - (c) The local S-solve for ext N_U (226 §5.3).
