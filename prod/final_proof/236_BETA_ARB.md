# 236 — β = 13 exponent audit in rigorous interval arithmetic (arb)

Redo of 228 §3 (and Referee 227/228 items) with python-flint 0.9.0 arb, prec 200 bits. Script: `scripts/arb236.py` (0.08 s, single thread; `OMP_NUM_THREADS=1 python3 arb236.py`).
Inputs as 228: ν = 2/65, D = 1.3635, A = D/√(4πν) = 2.1927640, R₀ = 200, β = 13, η_c = 31.6, a = 15.8, C_mv = 8.465, c(δ_p) = 0.0707107(1.931+2.007+1.931(1+δ_p)+0.02). Decimal inputs enter as exact arb balls of the printed decimals (they are data, not re-derived here).

## 1. Barrier margin (exact geometry)
m(η,x) = (x/r)β[d(1−2νβ)+ν] − 1 − T η e^{−η²/4} − c, d = x(√(1+s)−1) = νη²/(√(1+s)+1), s = νη²/x, x/r = (1+s)^{−½}, T = βA√ν = 5.0002712.

- **x-reduction (proof):** at fixed η, s ↓ in x, so d = νη²/(√(1+s)+1) ↑ and x/r ↑; the β-bracket is ≥ 0 (1−2νβ = 0.2 > 0). Hence min over x ≥ R₀ is at x = R₀. The transport term does not depend on x (quadratic form, as in 228 — IND, unchanged).
- **η ∈ [η_b, 60]:** interval branch-and-bound (bisection, arb enclosure of m on each box; lower bound = min of leaf lower bounds). 43–49 boxes per row.
- **η ≥ 60 (proof):** (x/r)d = R₀(1 − (1+s)^{−½}) ↑ in η, (x/r)ν ≥ 0, so m ≥ β(0.2)R₀(1−(1+s)^{−½})|_{η=60} − 1 − T·60e^{−900} − c ≥ 92.7 for every row.
- **Result:** min over the whole domain is attained at η = η_b (lower bound = value at η_b to 6 d.p.).

## 2. B = e^{0.2η_b²}·C_mv·Mf(m) (certified upper bounds)
Boundary factor: sup_x βd(x,η_b) ≤ βνη_b²/2 = 0.2η_b² since √(1+u)−1 ≤ u/2 (proof). Mf(m) = ((1−e^{−2m})/2m)^{½}/(1−e^{−m}) is decreasing in m (numerator ↓, denominator ↑), so Mf(m_lower) is an upper bound. η_b = 228's float optimum (choice only; any η_b with certified m > 0 is valid).

| δ_p | c | η_b | m (certified ≥) | Mf ≤ | B ≤ | ln B ≤ | 228 |
|---|---|---|---|---|---|---|---|
| 1.78 | 0.65946 | 6.065 | 0.201489 | 4.97143 | 6.5940e4 | 11.0965 | 6.59e4 |
| **2.51** | 0.75914 | 6.26 | 0.198374 | 5.04925 | **1.0831e5** | **11.5927** | 1.08e5 |
| 3.82 | 0.93801 | 6.61 | 0.198981 | 5.03388 | 2.6582e5 | 12.4906 | 2.66e5 |
| 10.3 | 1.82280 | 8.125 | 0.195859 | 5.11386 | 2.3465e7 | 16.9710 | 2.35e7 |
| 25.7 | 3.92555 | 10.94 | 0.193044 | 5.18819 | 1.0921e12 | 27.7190 | 1.09e12 |
| **33.4** | 4.97693 | 12.115 | 0.191966 | 5.21724 | **2.4753e14** | **33.1426** | 2.48e14 |
| 64.1 | 9.16878 | 16.015 | 0.188803 | 5.30437 | 8.5085e23 | 55.1005 | 8.51e23 |

As a function: for any δ_p, η_b, B(δ_p) ≤ e^{0.2η_b²}·8.465·Mf(minmarg(η_b, c(δ_p))) with minmarg from `minmarg()` in the script (certified whenever it returns > 0).
Status: **CLOSED (arb)** for the margin/B chain, given the transport term in its 228 quadratic form (IND) and the decimal inputs.

## 3. Skew kill
E(η) = −2βd(R₀,η) + η_c²/4 + a(η−η_c), η ≥ η_c.
- d′(η) = νη(1+νη²/R₀)^{−½} is increasing, so E′(η) ≤ E′(η_c) = **−7.7367 < 0** for **all** η ≥ η_c (not only the 228 window [31.6, 2031.6]). Max at η_c (proof + arb).
- **E_max = −135.5197649** (arb); asymptotic slope −48.6980620.
- Thresholds (2 ln B + E_max + cell < 0): cell e^{13}: ln B < **61.2599**; cell e^{13√2} (primary): ln B < **58.5675**. With 199's conservative −133.9: 60.45 / **57.7576** (confirms 228).
- Exponents E_max + 13√2 + 2 ln B (certified ≤): δ_p 2.51 **−93.95**; 33.4 **−50.85**; 64.1 **−6.93** (with −133.9: −92.33 / −49.23 / −5.31). All < 0.
- Lemma BX: δ_skew ≤ P·e^{E_max+13√2+2lnB} = P·e^{−117.135+2lnB} (228 used −115.5 via −133.9: conservative, keep either).
Status: **CLOSED (arb)**. 199's −133.9 still not reproduced; arb confirms −135.52 (−133.9 is safe by 1.62).

## 4. Off-wake and source comparisons
| quantity | arb value | status |
|---|---|---|
| a/√(νR₀) | 6.3691836 | CLOSED |
| net 2β − a/√(νR₀) | **19.6308164** | CLOSED (arb) |
| η_c re-chosen: √(δ/2)/ν, δ = 0.1 | 7.2672209; net **18.7327791** | CLOSED (arb) |
| Oseen ω₀ rate 1/(2ν) − β | 16.25 − 13 = 3.25 | arithmetic CLOSED; the rate 1/(2ν) itself IND (not re-derived) |
| source Gaussian e^{−η²/4} vs e^{−βd}: βd ≤ βνη²/2 = 0.2η² ∀x (proof) | gap 0.05η² | CLOSED |
| (T-a) coefficient at η_b 6.25 / 6.26 | 0.0532129 / **0.0526791** | CLOSED (arb) — 228's "0.0533 at 6.26" is a slip (larger η_b makes it smaller); harmless |

## 5. Summary
| item | certified | changes vs 228 |
|---|---|---|
| margin min over domain | at (x,η) = (R₀,η_b); x-monotonicity + B&B + η ≥ 60 tail | none; now rigorous |
| B, ln B | 2.51: ≤ 1.0831e5 / 11.593; 33.4: ≤ 2.4753e14 / 33.143; 64.1: ≤ 8.5085e23 / 55.101 | none |
| E_max | −135.51976 for all η ≥ η_c | window restriction removed |
| threshold (√2 cell) | ln B < 58.57 (57.76 with −133.9) | none |
| worst skew exponent | outlier −6.93 (−5.31 conservative); 33.4: −50.85 | none |
| off-wake net | 19.6308 / 18.7328 | none |
| (T-a) at 6.26 | 0.05268 | 228 slip 0.0533 → 0.0527 (smaller, favourable) |

**Nothing changes in any verdict.** Remaining non-rigorous parts: transport term 5.00027·ηe^{−η²/4} in its quadratic-form evaluation (IND, ≤ 3e-3 at η_b ≥ 6), the Oseen ω₀ off-wake rate (IND), decimal inputs (C_mv, 1.931, 2.007, 0.0707107, D) taken as given, and the δ_p range itself (unbounded at present; outlier 64.1 passes by 2.7 in ln B). 02_LEAF_LEDGER.md not edited.

## Referee 234/235/236/237 (on 236)
Rerun `arb236.py` (0.08 s): all lines reproduce (B, ln B, E_max = −135.5197649, threshold 58.5675/57.7576, exponents −93.95/−50.85/−6.93, (T-a) 0.0526791).
- **B&B: SOUND.** It uses arb enclosures on boxes. The global lower bound is the min of leaf lower bounds, including pruned leaves (line 25). The tail at η ≥ 60 uses a monotone first term with the other terms bounded above. ✓
- **x-monotonicity: CORRECT.** d = νη²/(√(1+s)+1) ↑ x and x/r ↑ x, with bracket ≥ 0. The product of positive increasing factors minus x-independent terms gives min at R₀ ✓. Mf decreasing ✓. √(1+u) − 1 ≤ u/2 ✓.
- E′(η_c) < 0 with d′ increasing gives E concave, so the max is at η_c for all η ✓. Hand check: d(R₀, 31.6) = 14.813, so −26·14.813 + 249.64 = −135.5 ✓. The (T-a) correction is right: 0.0533 → 0.0527.
- **Caveat:** CLOSED (arb) only relative to the inputs. c(δ_p) is built from 1.931 and 2.007, which are per-‖q‖_e values (Referee 227 / 234 §0). In absolute units (234 row R) the flat part is 0.0707·(9.18 + 8.21) = 1.23, not 0.28. That is an equivalent δ_p shift of ≈ +7. It still passes (ln B ≈ 16–17 < 57.76), but the table's δ_p labels are not the physical δ_p. The drift-reading flag (237 §2.4) applies to this margin as well.
