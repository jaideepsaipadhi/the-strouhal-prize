# 261 — The Biot–Savart velocity on U = {r > R₀, x < R₀}: the dipole (odd-φ) bound for the wake column, and a steeper barrier for U's own vorticity; a_U, and ∇w_A on U

Inputs: 251 §2.2–2.4 and its Referee R9–R11 (barrier, harmonic part, K∗(ω_A1_D) OPEN), 243 §1.1 (f = ∫_η^∞φ, T(η), Agmon |φ|² ≤ N0N1/w), 250 R2 (M″ needs sup_D|w_A| ≲ 0.011), 215/223 (Oseenlet sup 1.608232·D·r^{−½}; r|u_{D,2}| ≤ 0.38 at D = 1.3635).
ν = 2/65, R₀ = 200, λ₀ = 0.98, γ = 4λ₀ + 3 = 6.92, c_f = 0.941412 (reproduced). W² = (1 + r)(1 + s), s = r − x.
Units: N0 and N1 are the group-A **bound** rows (243/251 convention). They are **O(A₁²)**, not residual-sized (251 R8). e_in is the interior e-row on the arc (ASM §12). a_in^∂ := sup_{r=R₀}|w_A| is the interior velocity row on the circle (229). Everything is **unweighted** unless W is written.
Scripts:
- `scripts/a261/bsU261.py` (numpy float, **IND**). Parts: `A` barrier + traces, 4 s; `B` wake quadrature, 23 s; `C` diagnostic (see §3.3).
- `scripts/a261/selfU261.py q…` (scipy quad, **IND**), 6 s.
- Run both with `OMP_NUM_THREADS=1 python3 …`.
D: nothing here depends on D except the drift conditions (C1)/(C2) (§2.1). Both are quoted at both ends of D ∈ [1.36, 1.47].

## 0. Verdict
| item | status | value |
|---|---|---|
| 1 Wake column (vorticity on x ≥ R₀) seen from U: odd φ ⇒ ω = −∂_yΦ, Φ = x^{−½}f(η) ⇒ dipole kernel | **CLOSED as a lemma**; constants **IND** (float quadrature over a grid of U) | ℓ = 1: **sup_U W\|u_wake\| ≤ 0.694·N0 + 0.735·√(N0N1)**; unweighted **≤ 0.0490·N0 + 0.0519·√(N0N1)** |
| 2 U's own vorticity: the barrier (1+s)^{−q} with q > 1 (251 used q = ½, which is not integrable) | **CLOSED as a lemma** under (C1)–(C2); margin **IND** | q ≤ 1.73 = γ/4 (x = R₀ trace). Chosen **q = 1.15**: \|ω_A\| ≤ K_q(1+s)^{−1.15}, with **K_q = max(0.0285√(N0N1), 3.471·e_in) + 32.2·Σ_U** |
| 3 Self-induced velocity K∗(ω_A1_U), unweighted | **CLOSED as a lemma**; constant **IND** | **sup \|u_self\| ≤ 6.913·K_q** (q = 1.15; near ball + Hölder p = 1.9) |
| 3′ Same, weighted W\|u_self\| | **OPEN** (a structural obstruction, not a missing computation) | grows like r^{2−q}. It needs q ≥ 2, i.e. γ > 8 (λ₀ > 1.25) in the x = R₀ trace, and 401^{1.5}-type arc amplification |
| 4 Harmonic part, unweighted (maximum principle) | **CLOSED as a lemma** (no constant) | sup_U\|h\| ≤ sup_{r=R₀}\|h\| |
| 5 **a_U = sup_U\|w_A\|** (unweighted; the quantity 250 M″ and 251 §2.4 use) | **REDUCED** to (N0, N1, e_in, a_in^∂, Σ_U) plus the bootstrap (C1)–(C2) | **a_U ≤ a_in^∂ + 0.0979N0 + 0.1037√(N0N1) + 13.83K_q** |
| 5′ a_U weighted (sup_U W\|w_A\|) | **OPEN** (3′); the wake part alone is CLOSED (IND) | — |
| 6 ∇w_A on U (251 §2.4 with a_U, Ω_U = K_q) | **REDUCED** (inherits 5) | **\|∇w_A\| ≤ 5.657a_in^∂ + 0.554N0 + 0.587√(N0N1) + 2173·K_q** (+ 251's source terms) |

## 1. The wake column seen from U (dipole lemma)

### 1.1 Lemma W (CLOSED as a lemma)
Setup: fix x′ > R₀. The whole vertical line lies in D. ω_A(x′, ·) = ν^{−½}x′^{−1}φ(τ, η) is odd in y (Fix(S)).
- Zero net circulation per slice, so Φ(x′, y′) := ∫_{y′}^∞ω_A dy″ = x′^{−½}f(τ, η) is even and → 0 at ±∞. Also ω_A = −∂_{y′}Φ.
- 243 §1.1 gives **|Φ| ≤ x′^{−½}·N0·t(η), with t := (T(|η|)/2)^{½}**.

Split H := {x′ > R₀} into two pieces:
- S₁ = {R₀ < x′ < R₀ + ℓ} is handled directly. It uses the Agmon bound |ω_A| ≤ ν^{−½}x′^{−1}√(N0N1)·w(η)^{−½}.
- S₂ = {x′ ≥ R₀ + ℓ} is integrated by parts in y′ along full lines. There are no boundary terms because Φ(±∞) = 0. Since |∂_yK| ≤ 1/(2π|w|²):
  **|u_{S₂}(z)| ≤ (1/2π)∫_{S₂}|Φ(z′)|·|z − z′|^{−2}dz′.** For z ∈ Ū this kernel is regular, because |z − z′| ≥ ℓ.
- S₁ uses the near ball: (1/2π)∫f/|w| ≤ ρ·M_loc(z) + (1/2π)∫f/max(|w|, ρ), with ρ = 1 and M_loc the majorant's sup on B_ρ(z) ∩ S₁.
- Every step is exact. The only float step is the quadrature of the explicit majorants ((x′, η) grids, x′ up to 10⁸ plus an analytic tail) and the sup over a grid of Ū (arc, corner, x = R₀ line, upstream, lateral, r ≤ 10⁶). So the constants are **IND**.

### 1.2 Numbers (bsU261.py B)
| ℓ | sup_U W\|u_{S₂}\| / N0 | sup_U W\|u_{S₁}\| / √(N0N1) | unweighted (S₂ / S₁) | at r ≈ 10⁶ (S₂ / S₁) |
|---|---|---|---|---|
| **1** | **0.694** (corner (200, 0)) | **0.735** (corner) | **0.0490 / 0.0519** | 0.154 / 0.080 |
| 5 | 0.239 | 1.484 | 0.0169 / 0.105 | 0.154 / 0.399 |
| 20 | 0.154 (lateral far field) | 2.459 | 0.0048 / 0.174 | 0.154 / 1.567 |
How the weighted wake velocity behaves:
- **It is bounded.** The analytic far-field asymptote is W|u_{S₂}| → √ν·∫t·dη/4 ≈ 0.154 laterally and less upstream. This is the dipole order |u| ~ r^{−1} that 243 §1.2 predicted.
- Without the oddness, |u| would carry the divergent √L of ∫|ω_A|. That is exactly 251 §2.3's obstruction, and it is **removed**.
- Choose ℓ = 1 when N1 ≳ N0, and ℓ ≈ 5 when N1 ≫ N0.

## 2. U's own vorticity: the barrier (1+s)^{−q}

### 2.1 The q-barrier (generalises 251 Lemma V″, p = 0)
Let F = (1+s)^{−q} and L = Ū·∇ − νΔ with Ū = e₁ + δ. Exactly:
  LF/F ≥ qs/(r(1+s)) − ν[(2q² + 2q)s/(r(1+s)²) − q/(r(1+s))] − |δ₁|qs/(r(1+s)) − |δ₂|q√(2s/r)/(1+s).
- At q = ½ this reproduces 251 (m = 1.362e-2 ✓).
- Conditions:
  - **(C1) sup_U|δ₁| ≤ 0.2.** It needs a_U ≤ 0.045 at D = 1.3635 (Oseenlet 0.155), or a_U ≤ 0.033 at D = 1.47 (0.167).
  - **(C2) sup_U r|δ₂| ≤ 1.** It needs r|w_{A,2}| ≤ 0.62 at D = 1.3635, or 0.59 at D = 1.47.
  - Both are **REDUCED (bootstrap inside the NK ball)**, as in 251.
- The grid (r ∈ [200, 10⁶], s ∈ [0, 2r], dense near s = 0) gives m(q) := min r(1+s)LF/F:
| q | 0.5 | 1.0 | 1.1 | **1.15** | 1.25 | 1.5 | 1.7 |
|---|---|---|---|---|---|---|---|
| m(q) | 1.362e-2 | 2.708e-2 | 2.975e-2 | **3.108e-2** | 3.374e-2 | 4.036e-2 | 4.561e-2 |
| 1/m | 73.4 | 36.9 | 33.6 | **32.2** | 29.6 | 24.8 | 21.9 |
- The margin **improves** with q, because ν(2q²+2q)/(1+s) is beaten by q·s/r only once q < 1/(2ν) − 1. So the operator side is not what limits q.
- **The traces limit q.**
  - x = R₀ line (s ≤ νη²/2 there): K_line = ν^{−½}R₀^{−1}sup_η(1+νη²/2)^q w^{−½}·√(N0N1). This is finite iff 2q < γ/2, i.e. **q < γ/4 = 1.73**. For q ≤ 1.72 it equals **0.0285√(N0N1)** (sup at η = 0).
  - Arc (|ω| ≤ e_in/W, s ≤ 400): K_arc = e_in·401^{q−½}/√201. Values: 1.41 / 2.57 / **3.47** / 6.32 / 28.3 / 93.8 e_in for q = 1, 1.1, 1.15, 1.25, 1.5, 1.7.
- **Lemma V_q.** Under (C1)–(C2), with ω_A → 0 at ∞ and continuity to ∂U:
  **|ω_A| ≤ K_q(1+s)^{−q} on U, K_q := max(K_line, K_arc) + Σ_U(q)/m(q), Σ_U(q) := sup_U r(1+s)^{1+q}|s_A|.**
  The proof is 251's comparison verbatim. ∎
- Ω_U ≤ K_q, since F ≤ 1.

### 2.2 The self-induced velocity (CLOSED as a lemma, constant IND)
Split at the ball B_ρ(z):
  |K∗(F1_U)|(z) ≤ ρ·sup F + (1/2π)‖F‖_{L^p(U)}‖max(|w|, ρ)^{−1}‖_{L^{p′}},  with ‖max(|w|,ρ)^{−1}‖_{p′}^{p′} = πρ^{2−p′}p′/(p′ − 2) (exact).
‖F‖_p is finite iff qp > 2, and p′ > 2 needs p < 2. So **q > 1 is necessary**; q = ½ (251) fails. The scipy quad over U (tail r > 10⁸ analytic, using s ≥ r − R₀ on U) gives:
| q | 1.10 | **1.15** | 1.20 | 1.25 | 1.35 | 1.5 | 1.7 |
|---|---|---|---|---|---|---|---|
| sup\|K∗(F1_U)\| ≤ | 10.32 | **6.913** | 5.973 | 5.451 | 3.848 | 3.138 | 2.611 |
| × K_arc (per e_in) | 26.5 | **24.0** | 28.0 | 34.5 | 44.3 | 88.7 | 244.9 |
| × 1/m (per Σ_U) | 347 | **223** | 185 | 161 | 106 | 78 | 57 |
- **q = 1.15** minimises the arc-trace term, which is expected to dominate once e_in is residual-sized.
- If Σ_U dominates, take q ≈ 1.5–1.7. (Σ_U(q) carries the weight (1+s)^{1+q}, so the columns are not strictly comparable across q.)
- **sup_U|u_self| ≤ 6.913·K_{1.15}.**

### 2.3 Weighted self part: OPEN (structural)
- With |ω| ~ r^{−q} on U, the velocity near |z| = r is ~ r^{1−q}, so W|u_self| ~ r^{2−q}.
- The oddness does not rescue this. The dipole moment ∫|y′||ω| needs q > 3, and weighted boundedness needs q ≥ 2.
- The x = R₀ trace caps q at γ/4. q = 2 needs γ > 8 (λ₀ > 1.25), and even then K_arc ≈ 566e_in.
- bsU261.py C (polar quadrature, **diagnostic only**) shows the growth: W|u| ≈ 100 → 132 per K between r = 10⁵ and 10⁶ at q = 1.7. Its absolute values near the (R₀, 0) cusp are **quadrature artefacts**: the cusp is under-resolved on rings through the corner. Use §2.2 for bounds.

## 3. a_U and ∇w_A on U

### 3.1 Harmonic part (unweighted)
- Write w_A = h + K∗(ω_A1_D) on D. h is harmonic, and → 0 at ∞ (w_A → 0; the Biot–Savart part → 0 because the wake part is dipole-order and F ∈ L^p ∩ L^∞ with p < 2).
- |h| is subharmonic, so **sup_U|h| ≤ sup_{r=R₀}|h| ≤ a_in^∂ + sup_{arc}|u_wake| + sup_{arc}|u_self|**. There is no Poisson constant. (251's K_P = 2.766 is only needed for the weighted version.)

### 3.2 a_U (REDUCED)
  **a_U ≤ a_in^∂ + 2[0.0490N0 + 0.0519√(N0N1) + 6.913K_q]**, with K_{1.15} = max(0.0285√(N0N1), 3.471e_in) + 32.2Σ_U(1.15).
Expanded: a_U ≤ a_in^∂ + 0.0979N0 + 0.1037√(N0N1) + 13.83·max(0.0285√(N0N1), 3.471e_in) + 445.3Σ_U.
Reading (not a proof):
- 250 M″ needs a_U ≲ 0.011, and (C1) needs a_U ≲ 0.033.
- The e_in term alone needs **e_in ≲ 2.3e-4**.
- The N-terms need N0 ≲ 0.05. That is **not** met if N0 is O(A₁²) = O(1) (251 R8). It is met only after 251 R8's split, where the explicit Reynolds response w_R is subtracted and computed separately, and the same lemma applies to w_R's vorticity if it is odd.

### 3.3 ∇w_A on U (251 §2.4, plugging a_U and Ω_U ≤ K_q)
  |∇w_A| ≤ 5.657a_U + 2095Ω_U ≤ **5.657a_in^∂ + 0.554N0 + 0.587√(N0N1) + 2173·K_q** (+ 251's s_A terms, 2117/2166 at ‖s_A‖_{B₃} = 1e-3/1e-2).
- K_q dominates: 2173 × 3.471 = **7.5e3·e_in**, i.e. 1e-2 needs e_in ≲ 1.3e-6.
- This inherits 251's ν⁻¹-twice weakness, which a direct Oseen–Schauder step on U would improve. It is not done here.

## 4. Status summary
| item | status | key numbers |
|---|---|---|
| Dipole lemma (odd φ ⇒ IBP in y, zero slice circulation) | **CLOSED (lemma)** | exact; removes the √L divergence |
| Wake-column velocity on Ū | **CLOSED (lemma), constants IND** | W: 0.694N0 + 0.735√(N0N1); unweighted 0.049N0 + 0.052√(N0N1) |
| q-barrier on U | **CLOSED (lemma)**; margin IND; (C1)/(C2) REDUCED (bootstrap) | q < γ/4 = 1.73; q = 1.15: 1/m = 32.2, K_arc = 3.47e_in, K_line = 0.0285√(N0N1) |
| U self-velocity, unweighted | **CLOSED (lemma), constant IND** | ≤ 6.913K_{1.15} |
| U self-velocity, weighted | **OPEN (structural)** | W\|u\| ~ r^{2−q}; needs q ≥ 2 ⇔ γ > 8 |
| Harmonic part, unweighted | **CLOSED** | sup_U\|h\| ≤ sup_arc\|h\| |
| a_U (unweighted) | **REDUCED** to N0, N1, e_in, a_in^∂, Σ_U(1.15), (C1)–(C2) | a_U ≤ a_in^∂ + 0.098N0 + 0.104√(N0N1) + 13.83·max(0.0285√(N0N1), 3.47e_in) + 445Σ_U |
| ∇w_A on U | **REDUCED** | ≤ 5.657a_in^∂ + 0.554N0 + 0.587√(N0N1) + 2173K_q |
| Σ_U(q) (street + Oseenlet residual on U, weight r(1+s)^{1+q}) | **OPEN / REDUCED** (as 251: street on U is 242's common gap; g_D quadrature not written) | — |
Not done:
- A rigorous (arb) version of the §1.2 and §2.2 quadratures. Both integrands are explicit and monotone-majorised, so a B&B like 223 is routine. It is **not written**.
- The w_R split of 251 R8, which determines whether N0 is small at all.
No other doc was edited.

## Referee 261/262
Re-ran `bsU261.py A` (m(q), K_line = 0.028504√(N0N1), K_arc = 3.4709e_in at q = 1.15, q < γ/4 = 1.730: all reproduced). Parts B/C and selfU261 not re-run (IND constants taken as stated).
- R1 Dipole lemma: CONFIRMED. ω odd ⇒ Φ(−y) = Φ(y) − (total) = Φ(y), Φ(±∞) = 0, u_{S₂} = ∫∂_{y′}K·Φ, |∇K| = 1/(2π|w|²); S₁/S₂ split and z ∈ Ū at distance ≥ ℓ from S₂ correct. Status CLOSED (lemma), constants IND — agreed.
- R2 Barrier: LF/F formula reduces to 251 at q = ½ (m reproduced). Trace cap: s = νη²/2 on x = R₀, w^{−½} ~ |η|^{−γ/2} ⇒ bounded iff q ≤ γ/4; q = 1.15 ∈ (1, 1.73] ✓. K_arc = e_in·401^{0.65}/√201 = 3.47e_in ✓.
- R3 Self velocity: q > 1 necessary (qp > 2, p < 2) ✓; weighted OPEN is structural (W|u| ~ r^{2−q}, q ≥ 2 ⇔ γ ≥ 8, λ₀ ≥ 1.25) — agreed.
- R4 Harmonic part: max principle is applied on D = {r > R₀} (circle = arc ⊂ ∂U), not on U — fine, but the doc should say so; h → 0 at ∞ requires K∗(ω_A1_D) → 0 on the WHOLE of D (inside the wake too), not just on U. Not shown; mark as an assumption.
- R5 Arithmetic: 2×0.0490, 2×6.913 = 13.83, 13.83×32.2 = 445.3, 5.657×0.0979 = 0.554, 2095 + 78.2 = 2173, e_in ≤ 0.011/(13.83·3.471) = 2.29e-4 ✓.
- R6 **ERROR (§3.2 reading): "N0 ≲ 0.05" omits the K_line term 13.83×0.0285 = 0.394√(N0N1).** With N1 ~ N0 the N-coefficient is 0.098 + 0.104 + 0.394 ≈ 0.60 ⇒ **N0 ≲ 0.018** for M″ (0.011), N0 ≲ 0.055 only for (C1). ∇w_A needs 2173×0.0285 ≈ 62√(N0N1) ≤ 1e-2 ⇒ N0 ≲ 1.6e-4.
- R7 With 254's split: N0(w̃) is residual-sized (~2e-5, 243/254) ⇒ R6 met for w̃. But w_R must be handled on U too: 254 table gives sup|w_R| = 9.0e-4 (θ = 0) … 4.0e-2 (modulus), N0(w_R) = 0.023…0.97·A₁². Only the θ = 0/¼ columns pass a_U ≲ 0.011; the modulus majorant (the only rigorous-shaped one) fails. The dipole lemma for w_R needs odd ω_R — not verified in 254. Status of 5/6 stays REDUCED; add "w_R on U" as an explicit input.
Verdict 261: accepted with R4 caveat and R6 correction.

### 262 (edits)
Diffed all six files vs .bak_v56: exactly the changes listed in 262 §1, nothing else. `py_compile` PASS, `bash -n` PASS. Stub call of check_st_drag: (0.14534, 1.4557) PASS/PASS + INFO; St 0.07, D None → FAIL/SKIP/INFO "n/a" — no crash ✓. Minor inconsistency: 00_THEOREM says C_d ∈ [1.38, 1.47], INFO row says ref [1.39, …] (cosmetic). 105 edit is markup only (text unchanged) ✓. Ledger line appended, l.869 untouched ✓. Verdict 262: ACCEPTED.
