# 314: Item 4, level 3. Transfer re-derived, tails enclosed, row formulas and rows314.py ready. The stand-in rows FAIL in N₃

Scripts are in `scripts/a314/` (OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077, PPL_D=1.47, R0V=300):

| script | what it does | log |
|---|---|---|
| `ag314.py [NP]` | **arb**. This is ag307 with two changes: (1) `transfer314`, an independent H→w transfer (§1); (2) every η > 60 tail enclosed (§2). It also prints 307's transfer for comparison (`CMP307=0` skips it) | `ag314_N{21,41,61}.log` |
| `kern314.py` | **arb**, no orbit input. The N₃ kernel constants: Biot–Savart η-derivative constants (μ′, tail μ), entrainment N₃ ratios, and G-family data ratios | `kern314.log`, `kern314.json` |
| `rows314.py ORBIT.npz` | Part A (float, IND/POD): measures every orbit-dependent row. Part B: the §3 formulas, then chain304 (two runs), threshold, and item 6 | `rows314_<orbit>.{log,json}`, `standin314*.log` |

No existing file is edited. rows314 reads chain304.py and patches only its in-memory copy.

## 0. Verdict
| item | result | status |
|---|---|---|
| (1) H→w transfer | **Re-derived from scratch** (§1). The input is split as ψ_H + ψ_b, the six-step argument is written out, and every constant (JR, J2R, β̂, κ̂, ũ_b) is computed independently. A(η) and ∫A use cell enclosures, not the closed form. The final step is a rigorous θ-scan. The numbers reproduce 307: c_FV^w 1.34775, c_K^w 1.17863, c_ρ^w 0.39865 (NP 61) | **CERTIFIED (arb)**. 307's template caveat is removed |
| AG row | **a₃^AG(ε₀) ≤ 0.40737, A3K ≤ 2.98463** (NP 61). NP 41 gives 3.17192 and NP 21 gives 3.68127. κ ≤ 1.19171 | **CERTIFIED (arb)** |
| (2) η > 60 tails | Lemmas T1–T3 (§2) plus the Env majorant algebra. Max sup tail ≤ 2.2e-385; max ∫ tail ≤ 3.8e-232. They replace 307's asserted 1e-30 / 1e-60 | **ENCLOSED (arb)** |
| (3) M rows, N₃ form | explicit formulas (§3.1) | **PROVED (algebra)**. Values: **POD** |
| (3) source rows | θ_S formula for the Gaussian-localised data (§3.2, kern314 B) | **PROVED (algebra) + arb kernels**. Values: **POD**. Non-Gaussian A-data pieces are not covered |
| (4) loop back-map in N₃ | Kernel side is analytic: μ_u′, μ_v′, tail μ's, and the entrainment θ ≈ 3.0–3.5 (§4). **Gerf is unchanged**, because ∂_η does not reach the input functional | kernel side **CERTIFIED (arb)**. Input side: ‖∂_ηD‖/‖D‖ (THD) is **OPEN** |
| rows314.py plumbing | runs on all `/tmp/claude-0/sd/*.npz` (§5). **Every slice is flagged UNRESOLVED** (M = 24); the rows are meaningless there | **READY** |
| **stand-in assessment** | With 246/265 stand-in rows, the level-3 M contribution is **Δa₃(τ₀) = 2.19**, so a₃(τ₀) = 2.63: **FAIL**. With the tail rows dropped it is still 1.24: **FAIL**. The rows must be ≤ 0.257× stand-in. θ_S = 4.13. Loop in N₃ is 0.49 / 0.65 / 0.98 at THD 0 / 1 / 3, even with M rows at 0.1× | **planning: FAILS at stand-in rows** |
| item 4 | **OPEN.** The certificates are in place. The decisive inputs are now the orbit rows (POD) and THD | — |
| item 6 | C_ag/C_mv = 0.0066210 (arb); N₁/N₀ = 1.40389 | unchanged: **CLOSED structurally** |

## 1. The H→w transfer, re-derived (`transfer314` in ag314.py)
Setup:
- ψ ∈ L²_w on the half line, with ψ = Lφ and φ odd and flux-free (∫₀^∞ηφ = 0).
- Then ψ is flux-free automatically, since ∫ηLφ = 0 for every φ.
- Write a = ‖ψ1_{[0,R]}‖_w and b = ‖ψ1_{(R,∞)}‖_w, so a² + b² = 1.
- For the operator, O = Σ_k m_k·comp_k.

The six steps:
- **(i)** Set β := −∫_Rηψ / ∫₀ηG′. Since ∫₀^∞ηG′ = −√π, this gives |β| ≤ β̂b with β̂ = J2R^{½}/√π. Then ψ_H := ψ1_{[0,R]} + βG′ is odd, lies in H, and is H-orthogonal to G′, because ⟨·, G′⟩_H = −½ flux. So ψ_H lies in the range of L on span{φ_n : n ≥ 3 odd}, which is the class on which c_H is certified.
- **(ii)** Set φ_H := L⁻¹ψ_H (flux-free), ψ_b := ψ − ψ_H and φ_b := φ − φ_H. Then ‖ψ_b‖_w ≤ b(1 + β̂‖G′‖_H), and ‖φ_b‖_w ≤ ‖ψ_b‖_w/g, since Q ≥ g‖·‖² on the flux-free class and Q = ⟨−L·, ·⟩_w.
- **(iii)** On the core [0, R]:
  - ψ_b = −βG′;
  - d⁻¹ψ_b = −βG − c, with |c| ≤ b·JR^{½};
  - φ_b = κG′ + βp, using LG′ = 0, Lp = −G′ and p′(0) = 0;
  - the flux of φ_b vanishes, which gives |κ| ≤ b(β̂|∫₀^Rηp| + J2R^{½}ũ_b)/|∫₀^RηG′|;
  - d⁻¹φ_b = κ(G − G(R)) − β∫_η^Rp − I, with |I| ≤ b·JR^{½}ũ_b.
- **(iv)** Core estimate: ‖Oψ‖_{w,core} = ‖Oψ‖_{H,core} ≤ c_H·a + D₁·b.
- **(v)** Tail, using the full ψ:
  - the ψ-, d⁻¹ψ- and ∫d⁻¹ψ-components are ∝ b (√J and K₂ bounds; ∫₀^∞d⁻¹ψ = −∫ηψ = 0);
  - the φ-components use ‖φ‖ ≤ 1/g and ‖φ′‖ ≤ s1g;
  - so ‖Oψ‖_{w,tail} ≤ T_b·b + T₁.
- **(vi)** ‖Oψ‖²_w ≤ (c_H·a + D₁b)² + (T_b·b + T₁)². This is maximised over a² + b² = 1 by a 20000-cell arb θ-scan. 307's form √(c_H² + (D₁ + T)²) is an upper bound of the same quantity, by Cauchy–Schwarz.

Every step uses only the component structure. **Nothing depends on the multiplier table**, which was the substance of 307's caveat.

The independent constants (JR, J2R, β̂, ũ_b) agree with r8c to 7 digits. κ̂ = 0.041846, slightly below r8c's 0.042287, because the interval integral of ηp is sharper.

| NP | c_FV^w | c_K^w | c_ρ^w | κ | a₃^AG(ε₀) | A3K |
|---|---|---|---|---|---|---|
| 21 | 1.80187 | 1.33478 | 0.71555 | 1.22277 | 0.50245 | 3.68127 |
| 41 | 1.47010 | 1.22472 | 0.49252 | 1.20071 | 0.43293 | 3.17192 |
| 61 | **1.34775** | **1.17863** | 0.39865 | **1.19171** | **0.40737** | **2.98463** |

## 2. Tails beyond η = 60 (enclosed)
Every multiplier is built from arb constants, η, +, −, ×, powers, |·|, exp(−cη²) and √. Evaluating the same lambda on an `Env` object gives a majorant Σ A_i η^{d_i} e^{−b_iη²}.

- **T1.** If b > 0 and 60² ≥ d/2b, then η^d e^{−bη²} is decreasing on [60, ∞). So sup ≤ Σ A·60^d e^{−3600b}.
- **T2.** If β = b − ¼ > 0, the logarithm of the integrand is concave. So ∫_T^∞ η^d e^{−βη²} ≤ T^d e^{−βT²}/(2βT − d/T).
- **T3.** w ≤ e^{η²/4} on the tail, because 2m = η²/4 − 2(F_m(η) − F_m(R)) and F_m′ = √(η²/16 − c) ≥ 0 (sympy, exact).

σ_S uses an explicit tail majorant (G̃ ≤ G/(1 − ε)). The tail of ‖G′‖_H is also enclosed.

**Inherited (unchanged):** r8c's own internal asserted tails (Hh beyond 40 at 1e-100; `outer` beyond R + 30 at 1e-40). They belong to the accepted r8c certificate, and ag314 now uses its own ‖G′‖_H.

## 3. Row formulas (`rows314.py` Part B)

### 3.1 M rows in N₃
The coefficient is c = f₀ − AG (263: M[f₀] − M[AG] = M[f₀ − AG]). Part A uses the flux-matched A_eff (246 §4), with c_τ = f_τ − A_eff,τ·G.

**Readouts per √Q(w)** (w = Lk, k odd and flux-free; 304 (W) and (E)):
- ‖w‖ ≤ 1/√g = 1.01488 and ‖w′‖ ≤ √(1+1/g) = 1.42477;
- ‖k‖ ≤ ‖w‖/g = 1.04529 and ‖k′‖ ≤ s1g‖w‖ = 1.46747;
- ‖k″‖ and ‖2sk′‖_t are each ≤ E_k = √((1+1/g)² + s1g²/2)·‖w‖ = 2.30674, since ‖k″‖² + ∫_tηs k′² = ‖Lk − k‖² + ½‖k′‖² and 4s² ≤ ηs.

**The N₃ pieces** (cw = √(1+1/g), iw = 1/√g):
- **Zero-order term c·k:**
  N₃ ≤ cw(sup|c′|‖k‖ + sup|c|‖k′‖) + iw(sup|c|‖k‖ + min{½sup_t|ηc′|‖k‖ + sup|c|‖2sk′‖_t, ½sup_t|ηc′|‖k‖ + ½sup_t|ηc|‖k′‖}).
  - Applied to c: rows F0, F1, Tc0, Tc1.
  - Applied to c′ (the F₁ slot): rows F1, F2, Tc1, Tc2.
- **Drift term b·k′** (b = ∫₀^η c_τ):
  N₃ ≤ cw(F0t‖k′‖ + B0‖k″‖) + iw(B0‖k′‖ + ½Tft‖k′‖ + ½Tb‖k″‖).
  - Tb < ∞ needs b(∞) = 0. That holds for the zero-flux remainder only (§5).
- **κ-fold term m·w**, with m = ec/(1 − ec):
  N₃ ≤ cw(sup|m′|‖w‖ + sup|m|‖w′‖) + iw(sup|m|‖w‖ + ½sup_t|ηm′|‖w‖ + ½sup_t|ηm|‖w′‖).
  - Here sup|m| ≤ eF0/q, sup|m′| ≤ eF1/q², and q = 1 − eF0.
- **Total:** Δa₃(e) = e·(N_c + N_c′ + N_b) + N_κ(e), with e = R₀^{−½}e^{−s/2}. It enters chain304 as a₃ = A3K·ε + Δa₃(e) + d₃ + C_max/g.

### 3.2 Source / data rows
For S = c·K with K ∈ {G, G′, G″, G‴}, per unit of the L²_w budget sup|c|·‖K‖_w:

  θ_K = cw(r₁ + ‖K′‖/‖K‖) + iw(1 + ‖2sK′‖_t/‖K‖ + r₂‖K‖_t/‖K‖),

where:
- r₁ = sup|f₀′|/sup|f₀| or sup|∂_η∂_τf₀|/sup|∂_τf₀|;
- r₂ = sup_t|η(·)′|/(2 sup|·|).

The kernel ratios are in arb (kern314 B). For example G‴ has ‖K′‖/‖K‖ = 1.41352, so θ ≥ 1.425·1.414 + 1.27 = 3.29 even at r₁ = 0. θ_S is the maximum over the G-family × {f₀, f₀_τ}.

**Not covered:** E_ν and the interface/trace pieces of the A-data.

## 4. Loop back-map in N₃ (`kern314.py`, arb)
The coupling is ε[−(ηG)″/2·Du + G″·Dv] (A_ROUND4 3.2).

**Linear (Schur) part:** N₃(K·D) ≤ A_K‖D‖ + B_K‖D′‖, with A_K = cw·μ′ + iw(μ + μ_t′) and B_K = cw·μ + iw·μ_t.

| kernel | μ (206) | μ′ = sup\|K′\|e^{η²/8} | μ_t | μ_t′ | A_K | B_K |
|---|---|---|---|---|---|---|
| (ηG)″/2 | 0.67790 (0.67782) | 0.93513 | 0.1901 | 0.5764 | 2.6053 | 1.1588 |
| G″ | 0.57305 (0.57301) | 0.67790 | 0.0594 | 0.1901 | 1.7404 | 0.8767 |

So the linear loop constants grow by A/μ = 3.84 and 3.04, plus B·THD with THD = ‖∂_ηD‖/‖D‖.

**THD is OPEN.** Derivation sketch:
- ∂_yδu = Rω, where R = ∂ₓ²Δ⁻¹ is a multiplier with values in [0, 1]. That suggests ‖∂_ηDu‖ ≲ ‖φ‖-type (n₀) up to the window distortion.
- ∂_yδv = −∂ₓδu suggests ‖∂_ηDv‖ is of m₂/m₃ type.
- Neither is proved here.

**Entrainment part:** Du and Dv/η do not depend on η at leading order. So N₃(S)/‖S‖_w equals N₃(K)/‖K‖_w exactly:
- (ηG)″/2: **3.28645**;
- ηG″: **3.03516**;
- the log-corrected Du kernel (A_ROUND4 l.961): 3.48010.

Gerf (the input functional |∫Gf| ≤ ‖F₀e^{−η²/4}‖_H‖φ‖_H) is **untouched**, since ∂_η acts on the output only.

In rows314 the loop gain N₃ → N₃ is run with TH = 1 and the N₃ kernels. The readouts and Z2 are run separately, with TH = θ_S and the L² kernels.

## 5. Plumbing on `/tmp/claude-0/sd/*.npz` and the stand-in assessment
**Plumbing.** r100 (GAL_R 100), r200, r200b, s300, r300 and r300k4 all run end to end (`rows314_*.log/json`). The slice range is auto-limited so that the whole stencil stays inside r ≤ R.

**All slices are UNRESOLVED.** M = 24 gives an η-spacing of the top mode, X·π/(M√(νX)), of 5.5–12.7, and a spectral tail of 0.1–0.7. Example: r300 at x = 250 gives f_max 0.64, against Oseen 2.36. These rows are not data.

**Resolution warning for the pod orbit.** M = 270 still gives δη ≈ 0.85 (x = 165) to 1.13 (x = 290). η-derivatives up to order 3 need δη ≲ 0.5, i.e. M ≳ 610 at x = 290. At M = 270 the band resolves only for x ≲ 50·(M/270)². Rows for x ≥ R₀ must ultimately come from the exterior route of 246 §1 (trace plus Oseen extension), not from the orbit band.

**Stand-in** (`standin314*.log`; 246/265 rows, with tail rows = 7 × base row as a planning guess):

| variant | Δa₃(τ₀) | a₃(τ₀) | θ_S | loop N₃ (THD 0/1/3) | n₀/n₁/LkJ/m₂ (TH θ_S) | threshold |
|---|---|---|---|---|---|---|
| stand-in | 2.194 | **2.629 FAIL** | 4.13 | — | — | — |
| tails dropped | 0.800 | **1.235 FAIL** | 4.10 | — | — | — |
| M × 0.1 | 0.219 | 0.654 | 4.13 | **0.491 / 0.655 / 0.981** | 10.98 / 15.42 / 8.95 / 18.15 | 0.6808 (Z2 1754.2) |
| M × 0.2, THD 1 | 0.437 | 0.872 | 4.13 | 1.204 | — | — |

The drift term dominates. B0 costs 4.78 per unit, against level 2's c_d = 1.84, and F0t·‖k′‖ is new. The M budget for a₃(τ₀) < 1 is 0.565 = 0.257× the stand-in. Stand-in rows **FAIL**. A closing orbit needs its rows (x ≥ 300, zero-flux remainder) at ≲ 0.1–0.2× the R = 100 stand-ins, **and** THD ≲ 2.

## 6. Status
| item | status |
|---|---|
| 4 | **OPEN.** Certified: AG A3K ≤ 2.98463 (independent transfer, enclosed tails) and κ ≤ 1.19171. Ready: the N₃ kernel constants, the M/source row formulas, and rows314.py. Open: the POD row values (and their resolution, §5), THD, and non-Gaussian A-data θ. Planning verdict: the level-3 route **fails at stand-in rows** |
| 6 | **CLOSED structurally** (C_ag/C_mv = 0.0066210, arb). n₀ waits on item 4 |

**Pod command** (needs only `scripts/gal`, numpy and the two a314 files):
```
mkdir -p <scripts>/a314 && cp rows314.py kern314.json <scripts>/a314/ && cd <scripts>/a314
for X in "" "40,100,7"; do X314="$X" GAL_R=300 OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 \
  python3 rows314.py <M270 ckpt>.npz --rows-only --json rows314_M270${X:+_band}.json; done
```
Return the two json files. Locally, run `python3 rows314.py --rows rows314_M270.json` for the chain, threshold and item 6. Use `X314=""` to get the default band.

## Referee (v67, 2026-10-01): ACCEPTED_WITH_NOTES (the negative finding is planning-grade)
- **The certified parts are accepted:** the transfer re-derivation, the T1–T3 tails, A3K ≤ 2.98463 and κ ≤ 1.19171. These remove 307's caveat.
- **The stand-ins are NOT the right comparison for a FAIL verdict.**
  - They are R = 100 rows (246/265) evaluated near x ~ 100.
  - The tail rows are a 7× guess.
  - The production rows live at x ≥ 300 and act on the zero-flux remainder.
- **The 0.26× requirement is plausible but unproven.** The rows carry the wake defect relative to Oseen. The leading orders scale like x^{−½}…x^{−1}, so going 100 → 300 gives ×0.58…×0.33. That is borderline against 0.257× before any tail-row correction. With the tails dropped (a₃ 1.235), an x^{−1} scaling would come close to closing.
- **Read the stand-in table as "no margin", not as "fails".**
- **The resolution point (M ≳ 610 at x = 290) is correct, and is the more serious finding.** Rows for x ≥ R₀ must come from the exterior/Oseen route of 246 §1, not from the orbit band.
- THD remains OPEN.
