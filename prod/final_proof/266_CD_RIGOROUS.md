# 266 — Rigorous level-2 drift constant c_d in L²_w (+ the tail drift row B_w)

Parameters: ν = 2/65, R₀ = 200, e₀ = R₀^{−½} = 0.07071, D ∈ [1.36, 1.47] (point ends, 253), final weight (λ₀, R) = (0.98, 7), γ = 4λ₀+3 = 6.92, c = λ₀+¾ = 1.73. C² cut (no χ enters).
Inputs: 265 §1, §3 (+ Referee R2, R4, R5); 264 §1.2; A_ROUND4 l.274 (φ-variable spectrum), l.1204–1209 (c_h, s1g); agrp_r8c_Dint.py `config` (gform, g, weight); 248 §2.3 (b_∞, flux split); 234 (f_D τ-rows).
Scripts (scratchpad `a266/`, OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077):
- `cd266.py` (arb, ≈ 40 s): `PPL_D=<D> python3 cd266.py` — gform, g, r(R), the W-bound, c_d.
- `gfold266.py` = 265's `gfold.py` with env `BW` replacing (R/2)B₀ in c₁ and a `FROZEN` line: `PPL_D=<D> CD=1.451011 [BW=2.44] python3 gfold266.py`; `P2`/`FROZEN` lines → `a253/arb206_loop_Dint.py` (R8_G=0.966424).
- `bw266.py` (float, IND): `python3 bw266.py <db_orbit_R100_h0.0299_N192.npz> 1.3635 60 70 80 90 95` — the B_w row on the R = 100 stand-in.

## 0. Correction first: the stand-in 0.943 was the wrong Hermite ladder. Status: **CLOSED (algebra)**
- The level-2 variable is the φ = ∂_ηf variable with L_φ = ∂² + (η/2)∂ + 1 (A_ROUND4 l.274; r8c's potential U = −m′² + ηm′/2 − ¾ is exactly this operator, §1). Spectrum on G⁽ⁿ⁾: **−(n−1)/2**, not −n/2.
- In H = L²(e^{η²/4}): ‖G⁽ⁿ⁺¹⁾‖²/‖G⁽ⁿ⁾‖² = (n+1)/2, both ‖k′‖² and ‖L_φk‖² are Hermite-diagonal, so the sharp H constant is
  c_d,H² = sup_{n odd ≥ 3} 2(n+1)/(n−1)² = 2 (n = 3), **c_d,H = √2 = 1.4142**, attained at G‴.
- 264's 2(n+1)/n² = 8/9 is the f-variable ladder (L_f = L_φ − ½). **0.943 undercounts by ×1.5; 265's §3–4 numbers used it** (redone in §3).

## 1. Definition. Status: **definition**
In the level-2 estimate (265 §3; test function −L_φk, X = ‖L_φk‖_w ≥ √(gQ)), the drift piece of M[f_r] is bounded as
  |⟨e^{−τ/2}b∂_ηk, L_φk⟩_w| ≤ e^{−τ/2} B₀ ‖k′‖_w X,  B₀ := sup_{τ,η} e^{τ/2}|b|,  b = ∫₀^η ∂_τf_r,
so **c_d := sup {‖k′‖_w / ‖L_φk‖_w : k odd, ∫ηk dη = 0 (flux-free), k ∈ D(L_φ)}** in L²_w, w = e^{2m}: m = η²/8 on |η| ≤ R; m′ = r(η) = η/4 − √(η²/16 − c) for |η| > R (w ~ |η|^γ).
- X is the pure OU operator ‖L_φk‖_w, as in r8c (A_ROUND4 Round 4b and the d₂ commutator, which already uses ‖k′‖ ≤ s1g‖Lk‖). The εT̃ part is in a_g, not in X. If 265's "L_c" were read as L_φ + εT̃, add the factor 1/(1 − ε₀‖T̃‖_w/gform) = 1/(1 − 0.167·1.675/0.980) = 1.40 (D 1.47), giving c_d = 2.03. That reading is **not** the chain's (a_g carries T̃ relative to ‖L_φk‖); flagged only.

## 2. The bound. Status: **CLOSED (arb)** — c_d ≤ 1.43600 (gform) / **1.45101 (g, adopted)**

### 2.1 Two identities (v = e^{m}k, so ‖k‖_w = ‖v‖_{L²}). Status: **PROVED**
m is continuous and m′ jumps at ±R by −j, j = R/4 − r(R) = **1.15434**. So m″ = (smooth part) − jδ_{±R}.
(I1) Q_w(k) := −⟨L_φk, k⟩_w = ∫ v′² + U v², U = −m′² + ηm′/2 − ¾.
  Proof: −∫(k″ + ηk′/2 + k)kw = ∫wk′² + ∫w(2m′ − η/2)kk′ − ∫wk². The middle term integrates to −½∫k²[w(2m′−η/2)]′. Then ∫wk′² = ∫v′² + (m″ + m′²)v². **The δ-parts of m″ cancel between the two**, so U has no delta. Boundary terms vanish (k ∈ D(L_φ), odd class decays). This holds for any m; L_φ is **not** w-symmetric in the tail (first-order part), but the form identity is exact.
(I2) ‖k′‖²_w = ∫ v′² + (m″ + m′²)v² = Q_w(k) + ∫ W v² − 2j v(R)², with
  W = 2m′² + m″_smooth − ηm′/2 + ¾ = **1 on the core** (m′ = η/4, m″ = ¼), and on the tail (U ≡ λ₀ ⇒ ηr/2 = c + r²) **W = r² + r′ − λ₀ ≤ r(R)² − λ₀ = −0.625** (r ↓, r′ < 0).
  Hence **‖k′‖²_w ≤ Q_w(k) + ‖k‖²_w** (drop −2jv(R)² ≤ 0 and use W ≤ 1). In H (R = ∞) this is the oscillator identity with equality.

### 2.2 Spectral step. Status: **PROVED**, constant **CLOSED (arb)** (r8c C1)
- On odd flux-free k: Q_w ≥ gform ‖k‖²_w, gform = **0.97985** (r8c C1: exact ₁F₁ eigenfunctions, overlap, Sturm count; its node-count caveat, A_ROUND4 l.1229 item 3, is inherited).
- Cauchy–Schwarz on (I1): Q_w ≤ X‖k‖. So ‖k‖ ≤ X/gform and Q_w ≤ X²/gform.
- **c_d² ≤ 1/gform + 1/gform²**. This is sharp in H (gform = 1 gives 2 = c_d,H²).

| constant | value (arb, both D) | use |
|---|---|---|
| gform | [0.9798523153 ± 2e-11] | pure spectral gap of Q_w |
| g = gform − ν-commutator | [0.9664244307 ± 4e-11] | chain's X ≥ √(gQ) |
| **c_d(gform)** | **1.436004** | valid for pure L_φ |
| **c_d(g)** (adopted; = r8c's s1g) | **1.451011** | conservative, consistent with d₂ |
| sharp H value | √2 = 1.414214 | lower bound for any w-bound (w ⊃ H on core) |
| 264 crude | 3.04 | superseded |

- Gap to sharp: 1.451/1.414 = +2.6%. No Hardy/IBP refinement can gain more than that. The sup is essentially the G‴ mode, which is Gaussian-supported, so the polynomial tail costs nothing.
- **c_d = 1.451 < 1.8. The binding item of 265 §5.1 is CLOSED**, subject to the §1 reading of X.

## 3. Consequences at R₀ = 200. Status: a(τ₀), Γ₁ **IND** (float RK4, as 265); loops **arb on planning inputs**
Rows as in 265 (E, IND, R = 100 stand-in): F₀ʳ 0.382, F₁ʳ 0.425, F₀τʳ 0.74, B₀ʳ 1.334.

| D | c_d | a(τ₀) = a_g + Δa + d₂ | Γ₁ Grönwall | loop P2 (265 convention) | loop FROZEN (all at a(τ₀), Referee R4 bracket) |
|---|---|---|---|---|---|
| 1.36 | 0.943 (265) | 0.717 | 1.380 | 0.402 | — |
| 1.36 | **1.451** | **0.765** | **1.447** | **0.461** | **2.258** FAILS |
| 1.47 | 0.943 (265) | 0.782 | 1.457 | 0.566 | — |
| 1.47 | **1.451** | **0.829** | **1.544** | **0.679** | **5.861** FAILS |
| 1.47 | 2.03 (εT̃-in-X reading) | ≈ 0.884 | — | not run | — |

- a(τ₀) < 1 at both ends, margin 0.17 at D 1.47. The Δa row is 0.2237 (it was 0.176).
- The P2 loop stays < 1 (0.68 at D 1.47). **The frozen bracket fails badly**: frozen Gw/n₀/n₁/LkJ/m₂ at a = 0.83 give 8.8/13.8/16.1/46.9. So 265 §5.2 (the time-dependent window constants) is now **the binding item**, not c_d. This failure is not caused by c_d: 265's c_d 0.943 frozen bracket would also be ≫ 1, since a(τ₀) = 0.78 already gives 1/(1−a) ≈ 4.6.

## 4. The tail drift row (Referee 265 R2). Status: **row DEFINED; rigorous-structure bound PROVED given B₀; IND value**
Level-1 drift: 2⟨bk′,k⟩_w = −⟨(b′ + (w′/w)b)k,k⟩_w (b(0) = 0 kills the boundary term). The needed row is
  **B_w := sup_{τ≥τ₀, η} e^{τ/2}|(w′/w)(η)·b(τ,η)|**, w′/w = 2m′,
and c₁ = F₀+F₁ + ½(2F₀τ + B_w + F₀/2), with B_w replacing (R/2)B₀.

**4.1 w′/w is bounded for this w. Status: PROVED.** 2m′ = η/2 on |η| ≤ R (≤ 3.5), and 2r(η) on the tail with r ↓ and r(R) = 0.5957, so 2r ≤ **1.1913** and 2r ~ γ/η → 0. So R2's "unbounded w′/w" premise does not hold for the equipotential weight; it would for an untruncated Gaussian. **B_w ≤ 3.5 B₀ is rigorous as it stands** (this is what 265's c₁ used).

**4.2 Why a sup|ηb| row is the wrong row.** b(±∞) = ±½∂_τM_r ≠ 0 (flux defect; 248 §2.3 IND 0.03–0.21). So sup|ηb| = ∞. Only (w′/w)b is finite. On the tail, |2r b| ≤ (2c/η)(1+O(η⁻²))·(½|Φ_τ| + T_∞(η)), with Φ_τ, T_∞ the 248 rows.

**4.3 f_D + f_r split. Status: PROVED (structure); f_D part CLOSED (IND τ-sup, 234)**
  B_w ≤ 3.5·B₀[f_D] + B_w[f_r], B₀[f_D] ≤ 1.9e-4 ⇒ **f_D part ≤ 6.7e-4** (negligible, ∝ 1/X).
  B_w[f_r] ≤ max( ½ sup_{|η|≤R}|η b_r|, 2r(R)·sup_{|η|>R}|b_r| ) ≤ max(3.5, 1.19)·B₀ʳ. The core value is set by where |b_r| peaks: |b_r| ≤ min(|η|F₀τ, B₀), so no gain unless b_r peaks well inside the core.

**4.4 IND values (`bw266.py`, R = 100 stand-in, sector |θ| ≤ 0.6, D 1.3635):**
| r | B₀ | B_w = sup\|2m′b\| | B_w/B₀ | argmax η | ½sup_core\|ηb\| | b(±∞) | tail sup 2r\|b\| |
|---|---|---|---|---|---|---|---|
| 60.1 | 1.291 | 2.444 | 1.89 | −4.3 | 2.444 | ±0.208 | 0.379 |
| 69.8 | 1.177 | 2.276 | 1.93 | −4.7 | 2.276 | ±0.188 | 0.395 |
| 81.1 | 0.828 | 1.510 | 1.82 | −5.0 | 1.510 | ±0.067 | 0.223 |
| 88.7 | 0.595 | 0.567 | 0.95 | −7.0 | 0.241 | ∓0.102 | 0.567 |
| 94.2 | 1.029 | 1.676 | 1.63 | −5.4 | 1.676 | ∓0.026 | 1.163 |
- **IND B_w ≤ 2.44** (vs rigorous-structure 3.5·1.334 = 4.67). The ratio B_w/B₀ ≤ 1.93, because b peaks at |η| ≈ 4–5, not at R.
- With B_w = 2.44: c₁ 3.977 → **2.862**; Γ 1.770 → 1.751 / 1.898 → 1.860; Γ_g 4.782 → **4.517** / 5.210 → **4.898** (D 1.36/1.47; ×1.20 over base instead of ×1.28). Level 2 is unchanged (the drift enters there via B₀c_d).
- Same caveat as all f_r rows: stand-in, not converged in N (246 §3); x ≥ 200 is **POD** (263 §2.1 command, with bw266's row added: run `bw266.py` on `db_orbit_R200_<grid>.npz` at radii 150 180 195).

## 5. Status
| item | result | status |
|---|---|---|
| stand-in 0.943 | wrong ladder (f- not φ-variable); sharp H value √2 | **CLOSED (algebra)** — 264/265 numbers optimistic |
| c_d definition | sup‖k′‖_w/‖L_φk‖_w, odd flux-free, w = (0.98, 7) | definition |
| c_d bound | ‖k′‖² ≤ Q_w + ‖k‖² (δ-cancellation, W ≤ 1) + gap ⇒ c_d² ≤ 1/g + 1/g² | **PROVED** |
| c_d value | **1.451011** (g) / 1.436004 (gform); sharp ≥ 1.4142 | **CLOSED (arb)**; < 1.8 ✓ |
| reading of X | pure L_φ (r8c); if εT̃-inclusive, 2.03 (> 1.8) | stated assumption; check against r8c level-2 line |
| a(τ₀), Γ₁ | 0.765/0.829; 1.447/1.544 | IND (rigorous ODE: 265 §5.3, routine) |
| loop | P2 0.461/0.679 < 1; **frozen bracket 2.26/5.86 FAILS** | REDUCED; binding now = time-dependent window constants (265 §5.2) |
| tail row B_w | w′/w bounded (≤ 3.5, tail ≤ 1.19) ⇒ B_w ≤ 3.5B₀ rigorous; sup\|ηb\| = ∞ (b_∞ ≠ 0), wrong row; f_D part ≤ 6.7e-4 | **PROVED**; IND B_w ≤ 2.44 (c₁ 2.86, Γ_g ×1.20); R = 200 value POD |

**Honest status:** the c_d item is **CLOSED** (arb, 1.451 < 1.8) under the chain's X = ‖L_φk‖_w convention. The R₀ = 200 fold is still **NOT CLOSED**: (i) the window constants must be re-derived time-dependently, because the frozen-a loop is 5.9 at D 1.47; (ii) the f_r rows (F₀, F₁, F₀τ, B₀, B_w) at x ≥ 200 are POD; (iii) 265's items 3, 6–8 are unchanged.

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 266/267/268
(hostile; reruns in scratchpad a266/, a268/; OMP_NUM_THREADS=1, PPL_NU=2/65)

**R1 (266 §2.1 identities) — CONFIRMED by hand.** With v = e^m k: ‖k′‖²_w = ∫v′² + (m″+m′²)v² (IBP of −2m′vv′); Q_w: middle term gives −½(2m″−½)v² − (2m′−η/2)m′v², the m″ (incl. −jδ_{±R}) cancels exactly, U = −m′²+ηm′/2−¾. Difference W = 2m′²+m″_s−ηm′/2+¾ = 1 on core, r²+r′−λ₀ on tail (using ηr/2 = c+r²); −2j v(R)² ≤ 0 (odd v, both ends). Inequality ‖k′‖² ≤ Q_w+‖k‖² holds.
**R2 (c_d value) — CONFIRMED (arb rerun, 2.5 s).** cd266.py D 1.47: gform 0.9798523153, g 0.9664244307, c_d(g) ≤ 1.451011, c_d(gform) ≤ 1.436004, W_tail ≤ −0.625189, j 1.15434, 2r(R) 1.19132. c_d² ≤ 1/g+1/g² follows from Q ≤ X‖k‖, Q ≥ g‖k‖². Using g < gform is conservative. Caveat inherited: r8c C1 node-count caveat; "√2 is a lower bound for any w" is heuristic (core-only Gaussian), not needed.
**R3 (×1.5 correction) — CONFIRMED.** A_ROUND4 l.274: ∂_η L = (L+½)∂_η, spectrum −(n−1)/2 on φ_n; G ↦ +½ checked. 2(n+1)/(n−1)² at n=3 = 2 vs 8/9; ratio √(9/4)=1.5. 264/265's 0.943 was the f-ladder: all 265/267 "c_d 0.943" rows are optimistic.
**R4 (X convention) — PLAUSIBLE.** r8c (agrp_r8c_Dint.py l.132, 278) uses s1g against the pure-OU ‖Lk‖ in the d₂ commutator, consistent with 266 §1. Not proved from 265's level-2 derivation that εT̃ sits only in a_g; 2.03 sensitivity stays needed.
**R5 (B_w row) — CONFIRMED structure.** w′/w bounded (≤3.5 core, ≤1.1913 tail); sup|ηb| = ∞ argument correct since b(±∞) ≠ 0. B_w ≤ 2.44 is IND on the R = 100 stand-in only.
**R6 (267 frozen failure; time-dependent formulas) — CONFIRMED, one defect.** Frozen loop ≥ 1 is correct. Gw² formula: ρ nondecreasing ⇒ 1/ρ(left) and left-Riemann ∫ρ are the right directions. **Defect: the sup_t is a right-limit at the window-count jumps (argmax t = 0⁺, 1⁺), so the h = 0.01 grid under-reports.** h = 0.001: b0_A 17.663 → 17.956 (+1.7%, R₀ 250, D 1.47); h = 0.0005 loop: 250: 0.664 → **0.681**, 300: 0.350 → 0.356, 400: 0.168 → 0.170. Fix: evaluate at t = k⁺ analytically (the sup is attained at the jump points up to monotone pieces).
**R7 (268 §0 free r) — CONFIRMED.** loop268.py asserts r ≤ r₀ in arb; r enters only β, c_S, c_split, ρ_q, all valid for any admissible Schur rate. Profile R₀ 400, D 1.47: r 0.2/0.3/0.38/0.41/0.415/0.42/0.43/0.45 → 0.2092/0.1802/0.1692/0.16781/**0.16778**/0.16783/0.1682/0.1706: smooth, unimodal, min ≈ 0.415. At R₀ 200/250 best is r = r₀ (loop decreasing in r below r₀), so the correction changes nothing there.
**R8 (268 table) — REPRODUCED** (D 1.47, c_d 1.451, R 7): R₀ 200 **2.1496**, 250 **0.6631**, 400 **0.1678**. Monotone in R₀ as sup over x ≥ R₀: correct by definition, but only for true rows; the stand-ins are R = 100-orbit values at r 60–95, so the monotonicity argument does not certify them for any R₀.
**R9 (§5 interior cost; dd_bounds) — CONFIRMED hard-coding** (dd_bounds.py l.89–90 dd_recip on [1,100]; l.158/195/572/583 uniform_geometric R=100). Already a defect at R = 200. Cost table is an estimate (labeled so); fine.
**R10 (R₀ = 200) — out under stand-in rows, not "definitively".** c_d cannot fall below ≈1.414 (266), so the c_d lever is exhausted. Row-scaling at R₀ 200, D 1.47, c_d 1.451: rows ×0.7 → 1.270, ×0.5 → 0.976, ×0.4 → **0.871**. R₀ = 200 revives only if true x ≥ 200 rows are ≲ 0.45× stand-in (POD). Not to be planned on.

**Verdict.** 266 c_d = 1.451: CLOSED (arb) under R4's convention. 267: CONFIRMED (formulas), sup_t grid defect +2.5%. 268: CONFIRMED with grid correction. Minimal R₀ at stand-in rows: 250 (0.681, too thin: fails rows ×1.5 and c_d 2.03 at R 6). **Minimal safe R₀ = 300** (0.356; rows ×1.5 0.53; fails rows ×2). **Robust choice R₀ = 400** (0.170; rows ×2 0.28). R₀ = 200: out unless rows shrink ≥ 2.2×.
