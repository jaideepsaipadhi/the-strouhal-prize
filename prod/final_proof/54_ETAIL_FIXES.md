# 54 — Energy-tail fixes: referee C1, C2, C6–C8 of 47

2026-09-28. Answers REFEREE_LOG "2026-09-28 referee of 47", items C1 (a, b), C2, C6, C7 and C8. C9 is noted only in §7.

Not done here, because other docs own them: C3 (c_E, doc 58), C4 (tail Poincaré constants, doc 61), gluing/Péclet (doc 62), and the time tail (doc 59). Where this doc needs those constants, it carries them as symbols or uses the INDICATIVE values of 47 and `etail_poinc.py`.

**02_LEAF_LEDGER.md was not edited, and neither was any other proof file.** Every local sup (G_sym, G_full, ΔU_θ) is still the ASSUMED round value of 37/47, so nothing here uses x̄.

**Scripts** (all float; together they take under 3 min):

| script | output | what it does | time |
|---|---|---|---|
| `scripts/etail_gamma.py` | `etail_gamma.log` | Stokes-pressure constants γ_m, β_m and the leak | < 1 s, mpmath |
| `scripts/etail_sizes.py` | `etail_sizes.log`, `.json` | sizes under one rule for both routes, per-element coercivity, headline sizing | 5 s |
| `scripts/etail_schur.py` | `etail_schur.log` | zero-mean Schur rule check at Pe 1.0–2.0 | ~2 min |
| `scripts/etail_rows.py` | `etail_rows.log` | the new ‖A‖ blocks and Lip rows | < 1 s |

## 0. Status

| # | item | result | label |
|---|---|---|---|
| C1(a) | H³-conformity | Tail = (1−ξ²)³P_n^{(3,3)} radial bubbles ⊕ an angular tail that is C² across nodes, so ψ_t ∈ H³ and ‖Δu_t‖ < ∞. Core = 34's ψ/ω pair (C¹ in ψ and in ω ⇒ C² in ψ). The direct sum is stated with a mode-by-mode rule at M-jumps (§1) | PROVED (construction) |
| C1(b) | condition at r = 100 | ψ_t = ∂_rψ_t = ∂_r²ψ_t = 0 at r = 100 gives u_t = ∇u_t = 0 there. Both boundary terms (∮ū∂_nu and ½∮(U·n)\|∂_nu\|²) then vanish **identically in every element, the far one included** | PROVED |
| C1(b)′ | **NEW gap N1** created by C1(b) | The r = 100 trace of \|m\| > M_far is now in neither the core nor the tail, but the T-row of 18 matches that trace. Needs a trace-lift component (§1.3) | **OPEN** (route given) |
| C1 | wall pressure | 47 left this OPEN. Now **closed** by testing with the Stokes form −PΔv. ‖∇π‖² ≤ γ²‖Δu‖² with **γ_m² = m/(3m−4)** (flat limit 1/3, analytic); the transport corrections are wall-localised through β_m ≈ 1/(√2m) | flat limit PROVED; γ_m for finite m COMPUTED (mpmath, not interval); sup over m by observed monotonicity: INDICATIVE |
| C1 | coercivity and contraction | **Re b(u,u) ≥ ν(1 − γ² − Q − q_π)‖Δu‖²** in every element (§2). Headline sizing gives **‖T‖_{Y_T→T} ≤ 1/(0.7ν(1−γ²)) = 69.8** (47 had 46.4) | formula PROVED given the Poincaré constants (doc 61); numbers INDICATIVE |
| C2 | G_full | Q_e = (G_sym/Λ₂² + G_full/(Λ₁Λ₂))/ν. G_full is ASSUMED to be 2G_sym, so Λ is ×1.22 at equal q | PROVED; G_full ASSUMED |
| C6 | Schur rule | Referee's Λ_θ ≥ ΔU/(1.6ν) confirmed: bound 0.455 (0.5 is crossed at Pe ≈ 1.73). **But in 2-D the Schur bound carries ν‖T‖ = 1/κ = 2.15, so the rule becomes Λ_θ ≥ ΔU/(1.05ν)** (1-D bound ≤ 0.233) | INDICATIVE (1-D) |
| C7 | one sizing rule | U1 (tail-Poincaré ≥ Λ) and U2 (37 band rule) are each applied to both routes. The sup/E n-ratio is **11–38×** (like-for-like, which has no outer charge), **48–327×** (42 rigorous q ≤ 0.25) and **266–1800×** (q ≤ 0.07). "≥ 10²× in n" survives **only** against the rigorous sup variants | INDICATIVE |
| C8 | ‖A‖ and Lip | Four A-blocks, four Lip orderings, and the new row A_TS × Lip_S = 3.53e4·θ_T·κ_tc. That row adds a second cap to the θ_T window, **θ_T ≲ 22/κ_tc** (§6) | formulas PROVED; κ_tc, κ_Q, C_∇, c_E OPEN |

## 1. The tail space (C1a, C1b)

### 1.1 Element split
On an element e = [r_a, r_b] with ξ ∈ [−1, 1], every degree-N polynomial ψ splits uniquely into two parts:
- a quintic-Hermite nodal part: ψ, ψ′ and ψ″ at the two ends, 6 functions;
- (1−ξ²)³·(a polynomial of degree N−6).

The bubbles are B_n = (1−ξ²)³P_n^{(3,3)}(ξ), each of degree n+6 and orthogonal in the (1−ξ²)³ weight. Each bubble satisfies B_n = B_n′ = B_n″ = 0 at ξ = ±1.

A C² piecewise polynomial is in H³_loc, because ψ‴ is piecewise polynomial with only jump discontinuities. So:
- u_t = ∇^⊥ψ_t ∈ H²;
- Δu_t = ∇^⊥ω_t with ω_t ∈ H¹;
- ‖Δu_t‖ = ‖∇ω_t‖ < ∞.

This fixes C1(a).

**Core.** 34 already imposes C¹ on ψ and on ω = ψ″ + ψ′/r − m²ψ/r². Together these give ψ″ continuous, so the core is C² as well and hence H³. No change to 34 is needed.

### 1.2 T_k (replaces 47 §1), mode by mode in m
Core degree N_e = n₀,e + 5, with n₀,e the first tail bubble index.

1. **|m| ≤ M_e on element e:** the tail part on e is span{B_n : n ≥ n₀,e}.
2. **|m| > M_e on element e:** the whole mode belongs to T on e, with one exception. The nodal (ψ, ψ′, ψ″) functions at a node belong to J (the core) if |m| ≤ max(M_e, M_{e+1}) at that node, and to T otherwise. This bookkeeping at M-jumps adds ≤ 3 core functions per mode per jump node.
3. **Boundary conditions:**
   - at r = 1: ψ = ψ′ = 0 (no-slip);
   - at r = 100, on **all of T**: ψ = ψ′ = ψ″ = 0 (C1b).

   At r = 1, ψ″ is free for the angular part of T (wall vorticity). This matters in §2.

With these conditions, u_t = 0 and ∇u_t = 0 on r = 100: every θ-derivative vanishes, u_θ = −ψ_r = 0, and ∂_r u_θ = −ψ_rr = 0.

### 1.3 NEW GAP N1 (created by C1b)
The T-row of 18 matches v_int|_{r=100} to the exterior. So the interior unknown must be able to carry arbitrary traces at r = 100.
- After C1(b), the trace of ψ, ψ′, ψ″ at r = 100 lies only in the core, and the core only has |m| ≤ M_far.
- So high-m traces are **not representable**. X_E is then not a complete space for the problem, because the true orbit has a nonzero (small, geometrically decaying) high-m trace.

**Route.** Add a trace-lift component. For |m| > M_far, take ℒτ := Σ_m τ_m χ_m(r)e^{imθ}, with χ_m a fixed C² profile supported in [100 − δ_m, 100].
- Measure it in the exterior's sup/Wiener-in-angle trace slot (18: sup_{r=100}W|τ|, which already exists in Y_T of 18).
- The tail equation then solves for u_t − ℒτ, and ℒτ enters as data L(ℒτ) ∈ Y_T.
- Its cost is a new Lip/Z₀ column of size ‖L ℒ‖ ~ m^{3/2}-weighted. This is harmless if the exterior's high-m trace decays geometrically, but it is **not yet estimated**.

This belongs to D1-b. The alternative is to drop only ψ″(100) = 0. That keeps ∇u ≠ 0 at r = 100 and brings back the Péclet ≈ 8 boundary term, so the lift is preferred.

## 2. Coercivity with the wall and the outer boundary, in every element (C1)

### 2.1 Petrov–Galerkin tail operator
Define Tf ∈ T as the solution of

  b(u, v) := ⟨Lu, −PΔv⟩ = ⟨f, −PΔv⟩  for all v ∈ T,

where P is the Leray projector on D (div-free fields with u·n = 0).

Write Δu = PΔu + ∇π. Here Δu = ∇^⊥ω is div-free as a distribution (ω ∈ H¹), so π is harmonic with ∂_nπ = ∂_τω on ∂D:
- at r = 100, ∂_nπ = 0 because ω(100) = 0;
- at r = 1, ∂_nπ = ∂_θω(1, ·). This is nonzero only for the angular tail, |m| > M_w.

What carries over from 47 §5.1:
- TL = I on T, so the gluing algebra I − AL = (I − TL)(I − CL) and Z₀ ≤ ε + max(κ_ct/θ_T, ‖S‖) are unchanged.
- The pressure drops out: ⟨∇p, PΔv⟩ = 0.
- Nothing needs an orthogonal P_T, because T is defined intrinsically.

### 2.2 The terms (u ∈ T, one harmonic set |k| < K_GP, space–time L²)

| term | value | why |
|---|---|---|
| Re⟨iΩku, −PΔu⟩ | 0 | ⟨u, ∇π⟩ = 0 (u is div-free, u·n = 0). ⟨u, −Δu⟩ = ‖∇u‖² − ∮ū∂_nu = ‖∇u‖², because u = 0 at r = 1 **and at r = 100 (C1b)** |
| ⟨−νΔu, −PΔu⟩ | ν‖PΔu‖² = ν(‖Δu‖² − ‖∇π‖²) ≥ ν(1 − γ²)‖Δu‖² | orthogonality; γ from §2.3 |
| Re⟨(U·∇)u, −Δu⟩ | = Re Σ_i⟨(∂_iU·∇)u, ∂_iu⟩ ≤ G_sym,e‖∇u‖²_e per element | The boundary term ∮(U·∇u)·∂_nu vanishes: U = 0 at r = 1, ∇u = 0 at r = 100. Skew part: ½∮(U·n)\|∂_iu\|² = 0 at both boundaries. **Far element: no boundary term survives** |
| \|⟨(u·∇)U, −Δu⟩\| | ≤ Σ_e G_full,e‖u‖_e‖Δu‖_e | C2: full gradient |
| \|⟨(U·∇)u, ∇π⟩\| | ≤ G_full,w β_{M_w} γ‖∇u‖‖Δu‖ | \|U\| ≤ G_full(r − 1) (no-slip); ‖(r−1)∇π‖ ≤ β‖∇π‖ |
| \|⟨(u·∇)U, ∇π⟩\| | ≤ G_full,w γ‖u‖_w‖Δu‖ + leak | ‖∇π‖_{r>1.5} ≤ leak·‖∇π‖ |

With ‖∇u‖_e ≤ ‖Δu‖_e/Λ₂,e and ‖u‖_e ≤ ‖Δu‖_e/(Λ₁Λ₂)_e (doc 61; Λ₁ = Λ₂ = Λ_e is used here, INDICATIVE):

  **Re b(u,u) ≥ ν(1 − γ² − Q − q_π)‖Δu‖²,**
  Q = max_e (G_sym,e + G_full,e)/(νΛ_e²),
  q_π = γG_full,w(β/Λ_w + 1/Λ_w²)/ν + γ·leak·max_{e≠w}G_full,e/(νΛ_e²).

Since |⟨f, −PΔu⟩| ≤ ‖f‖‖Δu‖, this gives **‖T‖_{Y_T→T} ≤ 1/(νκ)** with κ := 1 − γ² − Q − q_π. This is an exact inverse bound (Lax–Milgram), not a parametrix.

Element-locality:
- Q is a max over elements.
- q_π is wall-only up to the leak term.
- γ² is global, because the no-slip compatibility of ω is global.

### 2.3 The Stokes-pressure constant γ (`etail_gamma.py`)
Fix a mode m. Then ‖∇π_m‖² = m(1+ε)/(1−ε)|ω(1)|², with ε = 100^{−2m}.

The minimum of ‖∇ω‖² is taken over ω with ω(1) = 1, ω(100) = 0 and ∫ω r^{1±m}dr = 0. The last condition is no-slip compatibility at both ends: ψ = ψ′ = 0 at both ends is equivalent to ω ⟂ the harmonics. The Lagrange solution lies in span{r^{±m}, r^{m+2}, r^{2−m}}, so it is a 4×4 system with closed-form power integrals.

| m | 2 | 5 | 10 | 20 | 52 | 120 | 300 | ∞ |
|---|---|---|---|---|---|---|---|---|
| γ_m² | 0.861 | 0.4545 | 0.3846 | 0.3571 | 0.3421 | 0.3371 | 0.3348 | **1/3** |
| β_m | 0.577 | 0.167 | 0.0765 | 0.0367 | 0.0138 | 0.0059 | 0.0024 | — |

- For m ≥ 5, γ_m² = m/(3m−4) to all printed digits, and β_m = √(2/((2m−1)(2m−2))).
- **Flat limit, PROVED by hand.** For the flat wall at m = 1: minimise ∫|ω′|² + |ω|² subject to ω(0) = 1 and ∫ωe^{−y} = 0. The minimiser is ω = (1−2y)e^{−y}, with E = 3 and ‖∇π‖² = 1, so γ² = 1/3.
- Only |m| > M_w matters, since the radial bubbles have ω(1) = 0. The headline sizing has M_w = 263, so γ² = 0.335.

### 2.4 Per-element numbers (`etail_sizes.log`, ASSUMED sups, G_full = 2G_sym)
Two sizings were run:
- **47-style (Q ≤ 0.3):** Λ = 42.3 / 28.5 / 28.5 / 14.0 (×3) / 4.77 (×9), with q_π = 0.171, γ² = 0.340, κ = 0.189 and ‖T‖ ≤ 172. That is too weak.
- **Headline (same relative margin as 47): Q + q_π ≤ 0.3(1 − γ²).** The split is optimised to t₁ = 0.188 (all elements) and t₂ = 0.0099 (wall pressure):

| element | wall [1, 1.5] | [1.5, 4] | [4, 28] | [28, 100] (**far, incl. [92, 100]**) |
|---|---|---|---|---|
| Λ_e | 175.3 (set by q_π) | 36.0 | 17.6 | **6.03** |
| Q_e | ≤ 0.188 | 0.188 | 0.188 | **0.188**, with no boundary term (C1b) |

- Overall: κ = 0.4655 and **‖T‖ ≤ 69.8**, against 46.4 in 47.
- The far element is coercive with the same Q as the interior elements. The referee's Péclet ≈ 8 term is gone identically, and C₀ never enters.

## 3. C2
q₂ = (G_sym/Λ₂² + G_full/(Λ₁Λ₂))/ν, with Λ² ≥ (G_sym + G_full)/(νq). At G_full = 2G_sym this is ×1.5 in Λ², i.e. ×1.22 in Λ.
- **P10-2 must measure G_full,e = sup_{x∈e, t}|∇U|_op separately.** In vortex cores, sym ∇U → 0 while |∇U| does not, so the ratio 2 is ASSUMED, not safe.
- 47 §7's P10-2 line ("G_tot = sup|sym∇U|") is superseded by (G_sym,e, G_full,e) per element.

## 4. Sizes, one rule for both routes (C7; `etail_sizes.log`)
The two resolution rules, each applied to **both** routes:
- **U1 (tail Poincaré ≥ Λ):** (3,3)-bubble n₀(n₀+1) ≥ Λ²h²r_b/r_a with N_e = n₀ + 5; angular M = ⌈Λr_b⌉.
- **U2 (37 band rule):** 1.2Λ per unit length; M = 2.44Λr.

The sup route keeps its k-reduction and E has none, which is conservative for E. Fine-element cost model as in 47 (note that 46's referee REJECTED 47's cost model under the 71 GB cap; only the n-ratios are meaningful).

| option | rule | Λ wall/…/far | Nx | Np | n ring-var |
|---|---|---|---|---|---|
| sup like-for-like (no outer charge) | U1 / U2 | 96/154/116/42 | 3939 / 7522 | 8457 / 20631 | 7.4e7 / 3.6e8 |
| sup 42 rigorous q ≤ 0.25 | U1 / U2 | 171/212/167/107 | 7430 / 14841 | 21467 / 52377 | 3.2e8 / 1.65e9 |
| sup q ≤ 0.07 | U1 / U2 | 356/606/466/238 | 18183 / 36011 | 47551 / 116021 | 1.8e9 / 9.0e9 |
| **E headline, sectors** | U1 | 175/36/17.6/6.0 | 714 | 1207 | **1.96e6** |
| E headline, ring Fourier, C6 as refereed (1.6) | U1 | Λ_θ ≤ 20 | 714 | 4065 | 4.4e6 |
| **E headline, ring Fourier, 2-D-transferred (1.05)** | U1 | Λ_θ ≤ 31 | 714 | 6193 | **6.6e6** |
| E (47-style Q ≤ 0.3), sectors | U1 / U2 | 42/29/14/4.8 | 552 / 932 | 955 / 2329 | 1.2e6 / 5.0e6 |

**n-ratios, rule U1** (sup/E):

| sup variant | E sectors | E ring (1.6) | E ring (1.05) |
|---|---|---|---|
| like-for-like | 38 | 17 | 11 |
| 42 rigorous | 162 | 72 | 48 |
| q ≤ 0.07 | 898 | 398 | 266 |

Under U2 the ratios are 24–72, 108–327 and 591–1790 (47-style E).

**Verdict on C7.** The referee's "normalised, still ≥ 10²×" holds against the **rigorous** sup variants for sectors, and holds narrowly or fails for ring Fourier. The like-for-like variant omits 42's outer charge, so it is not a valid sup design. The decision D1 = E stands, but the size margin is **1–3 orders of magnitude, not 2–4**.

Even the E headline (1.96e6, sectors) is ×1.6 above 47's 1.2e6. The causes are C2, the γ-margin and the (3,3) bubbles.

## 5. Schur rule (C6; `etail_schur.py`, same operator as d1_glue1d_scan zm)

| Pe = ΔU/(νΛ) | 2.03 | 1.81 | 1.71 | 1.63 | 1.48 | 1.35 | 1.25 | 1.08 | 1.02 |
|---|---|---|---|---|---|---|---|---|---|
| ‖S‖ coercivity bound (1-D) | 0.635 | 0.534 | 0.492 | **0.455** | 0.393 | 0.343 | 0.301 | 0.238 | 0.213 |

- **Referee's rule confirmed in 1-D:** Λ_θ ≥ ΔU/(1.6ν) gives 0.455 ≤ 0.5.
- **Missing transfer factor.** The 1-D bound uses 1/(ν(1 − q_1D)) with q_1D ≈ 0.002. The 2-D bound is ‖S‖ ≤ ‖T‖·‖L_tc C L_ct‖ = (1/κ)·(1-D-type factor) with κ = 0.4655 (47: 0.7). So ≤ 0.5 in 2-D needs the 1-D column ≤ 0.233, i.e. **Λ_θ ≥ ΔU/(1.05ν)** (47's κ = 0.7 would already have required ≈ ΔU/(1.35ν)).
- This is the ring-Fourier (1.05) row of §4. Sectors are unaffected, since there δ is small by construction.
- Doc 62 (gluing/Péclet) should adopt either this transferred form or a 2-D ‖S‖ computation.

## 6. ‖A‖ and Lip rows (C8; `etail_rows.log`)
Inputs: ‖T‖ = 69.82, Λ_min = 6.03 (far element), √(2K_GP) = 23.96, I_W = 1.584, Agmon 0.5642, κ_R = 142.48, Lip_S = 506, ‖C_S‖ = 1.56e3.

New OPEN symbols:
- κ_Q = ‖C_T‖_{Y_T→X_S};
- κ_tc = ‖L_tc C_S‖_{Y_S→Y_T};
- κ_tcQ = ‖L_tc C_T‖_{Y_T→Y_T};
- C_∇ and c_E, as before.

κ_tc and κ_tcQ are new certinv outputs, to be added to the D1-c list.

**‖A‖ blocks.** Y_E is an ℓ¹-sum and X_E an ℓ^∞-max, so ‖A‖ = max of the scaled blocks (PROVED).

| block | formula | float |
|---|---|---|
| A_SS = C_S | unchanged | 1.56e3 |
| **A_ST = C_T** | κ_Q/θ_Y | κ_Q/θ_Y |
| **A_TS = −T L_tc C_S** | θ_T‖T‖κ_tc | **69.8 θ_T κ_tc** |
| **A_TT = T(I − L_tc C_T)** | (θ_T/θ_Y)‖T‖(1 + κ_tcQ) | 69.8(θ_T/θ_Y)(1 + κ_tcQ) |

**Y-bound (blockwise):**

  Y ≤ max(‖C_S F_S‖ + κ_Q‖F_T‖, θ_T·69.8(κ_tc‖F_S‖ + (1 + κ_tcQ)‖F_T‖)).

**Lip rows into Y_T.** DF(x) − DF(y) = 2B(x − y, ·), with all four (input, direction) orderings:

| ordering | formula (× r) | float |
|---|---|---|
| (c,c) | 2I_W C_∇ θ_Y | 3.168 θ_Y C_∇ |
| **(c,t) + (t,c)** | 2 × (1/Λ + C_∇/Λ²)/√2 · θ_Y/θ_T | 0.2347(1 + 0.166C_∇)θ_Y/θ_T |
| **(t,t)**, ×2 per C8 | 2√(2K_GP)·0.5642c_E/Λ² · θ_Y/θ_T² | 0.7447 c_E θ_Y/θ_T² |
| T → interface sup rows | κ_R²·0.5642c_E/(Λ_far θ_T) | 1901 c_E/θ_T |

**Z₂ products** (reference: A_SS × Lip_S = 7.89e5):

| product | now | 47 |
|---|---|---|
| A_TT × (c,c) | 221 θ_T C_∇(1 + κ_tcQ) | 147 θ_T C_∇ |
| A_TT × (c,t)+(t,c) | 16.4(1 + 0.166C_∇)(1 + κ_tcQ) | 8.2(1 + C_∇/4) |
| A_TT × (t,t) | 52.0 c_E(1 + κ_tcQ)/θ_T | 39 c_E/θ_T |
| **A_TS × Lip_S** | **3.53e4 θ_T κ_tc** | missing |
| **A_ST × Lip_T** | 3.17 κ_Q C_∇ + O(1/θ_T) | missing |

Z₂ = max over output blocks of Σ_in ‖A_{out,in}‖·Lip_in.

**θ_T window:** κ_ct < θ_T ≲ min(3.6e3/C_∇, **22/κ_tc**). The second cap is new, so the window is non-empty iff κ_ct·κ_tc ≲ 22. For c_E up to 30, the c_E rows (52c_E/θ_T and 1901c_E/θ_T) stay ≪ 7.9e5 for any θ_T ≥ 1, so **c_E does not close the window**. This answers the "re-check the window with c_E" part of C3; the value of c_E is doc 58's.

## 7. Not done here
- **C3** (c_E): doc 58.
- **C4** (Λ₁, Λ₂ for T): doc 61. Note for 61: the angular Poincaré for a **vector** mode m is (|m|−1)/r, not m/r: |∇u|² ≥ ((m²+1) − 2m)|u|²/r² from the polar connection terms. 47's "(M+1)/r_max" is therefore off by one. §4 used M = ⌈Λr_b⌉, so (M+1−1)/r_b ≥ Λ holds.
- **C5**: text only, already folded in by 53.
- **C9** (time tail): doc 59. It inherits C1(b) and N1 unchanged.

## 8. Self-referee (adversarial)
- **S1. Is γ² < 1 genuinely uniform?** The flat limit 1/3 is analytic. Finite-m values come from a closed-form Lagrange system in mpmath at ≥ 4m digits; this is not interval arithmetic, so COMPUTED. The pattern m/(3m−4) matches but is **not proved**, and the sup over m > M_w relies on the observed monotone decrease: INDICATIVE. A rigorous proof would do the Lagrange algebra symbolically; it is a 4×4 system, so this is feasible.
- **S2. Is the γ² loss real, or an artefact of testing with PΔ?** Testing with −Δv brings back the pressure boundary term ∮p∂_θω at r = 1, and p is global and unbounded in the tail norm. PΔ is the standard exit. The loss (1 − γ²) ≈ 0.665 is the price, and it is global, because no-slip compatibility is global. It **could** be localised by a mixed functional, but that was not attempted.
- **S3. Wall Λ = 175 looks extreme.** It is chosen because the wall element is cheap: M_w = 263 at r = 1.5 is below the far ring's Np. It is optimised against n; t₁ = 0.95 of the budget.
- **S4. G_full = 2G_sym** is ASSUMED everywhere. The far-wake vortex cores can exceed it, and P10-2 decides this.
- **S5. N1 is a genuine new hole created by the fix.** It has to be closed before X_E is a valid NK space. The lift route is standard, but its constants are unestimated.
- **S6. The C6 transfer** assumes that the 1-D ‖L_tc C L_ct‖ calibration carries over apart from the ‖T‖ factor. That is the same modelling assumption as 47 §5.3, and it is INDICATIVE.
- **S7. C7:** 47's "≥ 10² in n" is **downgraded**: 11–38× like-for-like, 48–162× rigorous (U1). The decision survives on the rigorous sup variants and on the sup route's OPEN rows (49), not on size alone.
- **S8. Unchanged:** the ℓ²_k skewness argument. Truncation to |k| < K_GP preserves Re⟨(U·∇)w, w⟩ = 0, because the test function lies in the range.

## 9. For the ledger (not edited; the owner applies)
- D1-b: C1(a, b) DONE (§1–2), wall pressure DONE modulo S1, **new N1 (r = 100 trace lift) OPEN**.
- P10-2: measure (G_sym,e, G_full,e) per element.
- D1-c: add κ_tc and κ_tcQ to the certinv outputs.
- Sizes: headline E n = 1.96e6 (sectors), 6.6e6 (ring Fourier). ‖T‖ ≤ 69.8.
- C6: in 2-D the rule is ΔU/(1.05ν).
