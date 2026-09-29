# 59 — Closing the time-tail b-row gap: energy time tail GP-E (option A) vs H³ spatial tail (option B)

2026-09-28. Answers 47 §6, REFEREE_LOG "referee of 47" **C9**, and 02 D1-e. Inputs: 47 (energy tail T, §§1–6), 46 + "referee of 45–46" (K_GP, K₂, K_E, cost), 19/26 (Lemma GP, Fix(S), R4 ρ ≤ 1.01), 30 (wall layer), 02 v14–v15. **02_LEAF_LEDGER.md was NOT edited. No other proof file was edited.**

Script (float, INDICATIVE; ≈ 3.3 min wall): `scripts/ttail_KE.py` → `scripts/ttail_KE.log`. It optimises the quadratic forms of §2 over the pairing parameters, bisects for K_E and evaluates the gluing constants of §4.

Parameters: ν = 2/65, Ω = 0.42 (the worst end). The sups are ASSUMED, as in 46/47:
- G = G_full = sup_{x,t}|∇U|, and G_s = sup|sym∇U| ∈ {G, G/2}. At the wall G_s = G/2 (C2).
- C_U = sup_{x,t}|U| ∈ {1.75, 2.1}, i.e. C₀ + C_osc.
- C_osc = Σ_{j≠0} sup|U_j| ∈ {0.25, 0.5}.
- G_osc = Σ_{j≠0} sup|∇U_j| = G/2.

Labels are as in 15/47: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN.

## 0. Status

**DECISION: option A (GP-E), at level 0 + 2 on D, with time weight w_k = |k|^{1/2}.** It closes the b-row gap structurally. GP-E has no vorticity-sup slot, and its data are velocity-form L², so T feeds it with ‖∇u_t‖ and ‖u_t‖ only. ∇K never appears.

The price is that **K_E is ≈ 2× larger than 47/46 said** once the terms C9 flagged are included. It stays below the sup route's real tail start (K₂ / 45-corrected K₃) at every G, and GP-E carries no new wall item beyond the D1-b pressure term that T already has.

| # | item | result | label |
|---|---|---|---|
| 1 | Norm (§1) | X_E: v = (v_k)_{\|k\|≥K_E}, v_k div-free on D, v = 0 on r = 1, v = ∇v = 0 on r = R₁ (C1(b)). ‖v‖²_E = Σ\|k\|[\|k\|Ω‖v_k‖² + ν‖∇v_k‖² + λ(\|k\|Ω‖∇v_k‖² + ν‖Δv_k‖²)]. Y_E = (Σ\|k\|‖f_k‖²_{L²(D)})^{½}, velocity-form rows tested against V | DEFINED |
| 2 | Level-0 coercive inverse (§2.1) | ‖wv‖ ≤ √(1+s²)/(s(ΩK − c(s)))·‖wf‖, **c(s) = G + G_s/s + sC_U²/(4ν)**, optimal c* = G + C_U√(G_s/ν). This is the requested "‖u‖ ≤ C/(\|k\|Ω − cG)‖f‖" form, for the coupled block. No-slip, pressure and the R₁ boundary are all exact: the test functions lie in V | **PROVED** (α = 0; weight commutator §2.3 PROVED) |
| 3 | Level-2 part (§2.2) | Skew transport and boundary terms: exact (U = 0 on the wall, ∇v = 0 at R₁). The i·sgn transport term ≤ C_U‖D²v‖‖∇v‖, with **‖D²v‖ ≤ ‖Δv‖ + 2‖∇v‖ on the disc exterior (new Grisvard + trace lemma, PROVED)**. The Leray/pressure boundary term is the same object as T's D1-b; there is nothing new | PROVED except the D1-b pressure term (OPEN, inherited) |
| 4 | K_E (§3) | q ≤ ½: **G = 2.5 / 5.5 / 11.22 / 15 / 20 → 130 / 193 / 287 / 340 / 403** (G_s = G, C_U = 1.75, C_osc = 0.25). Wall-shear G_s = G/2: 102 / 150 / 224 / 266 / 318. Pessimistic (C_U = 2.1, C_osc = 0.5): 158 / 230 / 336 / 395 / 467. q ≤ ¾: ≈ 0.58 × these | INDICATIVE (sups ASSUMED) |
| 5 | Contraction constant | The inverse is exact on the block (Lax–Milgram/T-coercivity), so there is no tail Z₀ term from GP-E itself. q_E = ½ is the design coercivity ratio. The inverse constants at K_E: ‖wv‖ ≤ 0.019–0.052, ‖w∇v‖ ≤ 0.79–1.42, ‖wΔv‖ ≤ 43–49 per ‖wf‖ | INDICATIVE numbers; form PROVED/cond. |
| 6 | Gluing (§4) | T↔E band loop (one-sided C⁺ = C_osc/2): **0.027–0.23** at T's q₂ ∈ [0.3, ½], using 47's rigorous-as-stated T inverse. Core↔E Schur: ≤ κ′_c·(0.0025–0.008·κ_∇ + 0.045–0.072·κ₀) (certinv κ's, OPEN with x̄). E → interface rows [98, 100]: Agmon on the zero extension, **no c_E** | formulas PROVED; numbers INDICATIVE; κ's OPEN (D1-c) |
| 7 | Exterior at \|k\| ≥ K_E | It stays in 15's sup class (row v covers all k). The D/ext coupling at \|k\| ≥ K_E is T's C1(b)/IFACE-REG item. Overlap Schwarz decay rate β_E ≈ 8–14, so e^{−β_Eδ} ≤ 4e-4 at δ = 1 | inherited OPEN; decay INDICATIVE |
| 8 | Z₂ (§4.4) | E×E into the low-harmonic T/core rows is finite **only because of level 2 + w_k = \|k\|^{½}**. A level-0-only GP-E would have an infinite Z₂ (H¹·∇H¹ ∉ L²). The constants carry c_E (C3, inherited from T) | formula PROVED given c_E |
| 9 | Option B (H³ spatial tail, §5) | It keeps 287–760+ sup-GP harmonics and every sup-GP OPEN item (40 δq, 45 N1–N4, wall b-row). It adds C² elements, level-3 Stokes compatibility (no energy pairing exists at level 3 with no-slip) and H³ c_E. Cost ≈ ×5–15 A | INDICATIVE |
| 10 | Recommendation | **A.** Revised harmonics to certify: **≈ 130–340 (q ≤ ½) / 75–200 (q ≤ ¾) over G 2.5–15**, replacing 47's "~100" and 46's "60–190" | — |

---

## 1. The GP-E norm

**Block.** B_E = {k : |k| ≥ K_E}, with K_E ≥ 13. Because x̄ is a trigonometric polynomial with K_x̄ = 25, U_j = 0 for |j| > 25. So two harmonics coupled inside B_E never have opposite signs (the no-crossing condition, 47 §6). All of D's content at these harmonics lives in E: there is no spatial core, no T and no vorticity-sup slot. 19's sup-GP rows on D are **deleted** for |k| ≥ K_E. The exterior E_ext = {r > R₁} keeps 15's sup class at all k.

**Space.** V_E := {v ∈ H²(D)² : div v = 0, v|_{r=1} = 0, v|_{R₁} = 0, ∇v|_{R₁} = 0}. In stream-function terms that is ψ = ψ′ = 0 at r = 1 and ψ = ψ′ = ψ″ = 0 at R₁ (C1(b)). The discretisation is irrelevant: E is an infinite-dimensional Hilbert component with an exact inverse. **H³-conformity (C1(a)) does not arise**, because nothing is ever evaluated at level 3.

**Weights.** w_k = |k|^α with α = ½. §2.3 shows that the weight costs only a first-order commutator ∝ (1 + 25/K)^α − 1 ≈ 0.06 at K = 193. It is needed for the ℓ¹-in-time sums in Z₂ (§4.4). 47's objection to time weights was that they break skewness by C_osc/(νΛ). That objection is for weights that vary on the scale of the coupling; |k|^{½} at |k| ≥ K_E varies by 6% over |j| ≤ 25.

**Norms.**
- ‖v‖²_{X_E} := Σ_{|k|≥K_E} w_k²[|k|Ω‖v_k‖² + ν‖∇v_k‖² + λ(|k|Ω‖∇v_k‖² + ν‖Δv_k‖²)], with λ the level-2 mixing parameter of §2 (the optimiser picks λ ~ 1e-3–1e-2).
- ‖f‖_{Y_E} := (Σ w_k²‖f_k‖²_{L²(D)})^{½}, where f_k is the momentum residual tested against V. Pressure never enters.

## 2. The coercive inverse

Work with the real space–time field v(t, x) = Σ_{|k|≥K_E} v_k e^{ikΩt}. H := −i·sgn(k) (the Hilbert transform in t) is real, skew and isometric. It commutes with ∇, Δ, with multiplication by Ū, and, by no-crossing, with the compressed coupling P_E(U_j·∇)P_E. L v = ∂_t v − νΔv + P_E[(U·∇)v + (v·∇)U] + ∇p. Write x = ‖wΔv‖, y = ‖w∇v‖, z = ‖wv‖, and N_ℓ² = Σw²|k|Ω‖∇^ℓ v_k‖² ≥ ΩK_E(·)².

### 2.1 Level 0 [PROVED]
Pair with w²v and with −w²Hv. Both are in V, so ⟨∇p, ·⟩ = 0.

- ⟨∂_t v, w²v⟩ = 0, and ⟨∂_t v, −w²Hv⟩ = N₀² ≥ ΩK z².
- ν⟨−Δv, w²v⟩ = νy², and ν⟨−Δv, −w²Hv⟩ = 0. The boundary terms vanish because v = 0 on ∂D.
- **Transport, real part:** Re⟨(U·∇)ṽ, ṽ⟩ = −½∫div U|ṽ|² + ½∮(U·n)|ṽ|² = 0. On r = 1 U = 0; on r = R₁ ṽ = 0 (**no Péclet boundary term; this is why C1(b) is needed**).
- **Transport, imaginary part (the term C9 said was missing):** ⟨(U·∇)ṽ, Hṽ⟩ is *symmetric*, not zero, and |·| ≤ C_U‖∇ṽ‖‖ṽ‖. Here C_U = sup_{x,t}|U|, not sup|Ū|.
- Reaction: Re⟨(v·∇)U, v⟩ ≥ −G_s z², and |⟨(v·∇)U, Hv⟩| ≤ G z².

Summing (Re) + s(Im) with ρ := √(1+s²):

  νy² − sC_U yz + (sΩK − G_s − sG)z² ≤ ρ‖wf‖z.

Minimising over y gives **m(s)·z ≤ ρ‖wf‖, with m(s) = sΩK − G_s − sG − s²C_U²/(4ν)**. So

  **‖wv‖ ≤ √(1+s²)/(s(ΩK − c(s)))·‖wf‖,  c(s) = G + G_s/s + sC_U²/(4ν),  min_s c = G + C_U√(G_s/ν)** (at s* = 2√(νG_s)/C_U).

- **Existence:** Galerkin in (k, space). The bound is uniform, a weak limit exists, and uniqueness follows from the bound. **Standard; PROVED.**
- The per-harmonic content: as K → ∞, ‖v‖ ≤ (1 + o(1))/(ΩK)‖f‖, which matches the symbol bound.
- **Level-0 thresholds** (`[1]` of the log, q := c*/(ΩK)): G = 5.5 needs K₀(q ≤ ½) = 138 (G_s = G) or 105 (G_s = G/2). G = 11.22 needs 213 / 166.
- **Why level 0 is not enough on its own:** see §4.4 (Z₂).

### 2.2 Level 2 [PROVED except the D1-b pressure term]
Pair with −w²Δv and w²HΔv.

- ⟨∂_t v, −w²Δv⟩ = 0 (boundary ∮∂_t v·∂_nv = 0). ⟨∂_t v, w²HΔv⟩ = N₁² ≥ ΩK y².
- ν: νx², and 0.
- Transport: ⟨(U·∇)v, −Δv⟩ = Σ_i⟨∂_i((U·∇)v), ∂_iv⟩ − ∮((U·∇)v)·∂_nv. The boundary term is 0 because U = 0 on r = 1 and ∂_nv = 0 on R₁. Then:
  - (Re) Σ⟨(∂_iU·∇)v, ∂_iv⟩ + 0 (skew, same boundary argument) ≥ −G y²;
  - (Im) Σ⟨(∂_iU·∇)v, H∂_iv⟩ + ⟨(U·∇)∂_iv, H∂_iv⟩ ≤ G y² + C_U‖D²v‖y.
- Reaction ≤ G z x in both.

**Lemma (D² on the disc exterior) [PROVED].** For v ∈ V_E, ‖D²v‖ ≤ ‖Δv‖ + 2‖∇v‖. Proof:
- Grisvard's identity for each component w = v_i (w = 0 on ∂D) is ∫|D²w|² = ∫|Δw|² − ∮κ|∂_nw|². On r = 1 the fluid side is concave, κ = −1. On R₁ we have ∂_nw = 0. So ‖D²v‖² = ‖Δv‖² + ∮_{r=1}|∂_rv|²dθ. (Radial check: |D²w|² − |Δw|² = −2w″w′/r integrates to 2πw′(1)².)
- div(e_r/r) = 0 gives ∮_{r=1}|g|²dθ = −∫(1/r)∂_r|g|² ≤ 2‖g‖‖∂_rg‖. With g = ∂_rv: ‖D²v‖² ≤ ‖Δv‖² + 2‖∇v‖‖D²v‖. ∎
- This also settles the *curvature* half of C3 for H¹₀ fields: the constant is explicit, not O(5–30). The *extension* half (c_E, needed only for sup near the wall) is untouched.

**Pressure (OPEN = D1-b, inherited).**
- The E-row is P(·), and −Δv is not in H (Δv·n ≠ 0 on r = 1). So the exact pairing is with the Stokes operator Av = −Δv + ∇π, which adds ⟨g, ∇π⟩ terms.
- Structure (PROVED, for the record of D1-b): with ω = curl v and h the harmonic function with h = ω on r = 1, one has ∇π = ∇^⊥h and **‖Δv‖² = ‖Av‖² + ‖∇h‖²**, with ‖∇h_m‖² = 2π|m||ω_m(1)|² per angular mode. So D1-b reduces to a trace bound Σ|m||ω_m(1)|² ≲ ‖Av‖·(…), for T and GP-E alike.
- GP-E adds nothing to D1-b. The script sets this term to 0, exactly as 47 §2.1 does for T.

### 2.3 Weight commutator [PROVED]
(w P_E(U·∇)v)_k − ((U·∇)(wv))_k = Σ_j (w_k/w_{k−j} − 1)(U_j·∇)(wv)_{k−j}. Its norm is ≤ δ C_osc‖∇ṽ‖, with δ = (1 + 25/K)^α − 1, and the same holds with G_osc for the reaction term. These are first-order terms, so they are absorbed like the transport term (a cost of ≈ 5–8% in K; see `[2]`, α = ½ vs α = 0).

### 2.4 Combined form
- λ(Re₂ + s₂Im₂) + (Re₀ + s₀Im₀) ≥ vᵀMv on v = (x, y, z) ≥ 0, with right-hand side ‖wf‖(λ√(1+s₂²)x + √(1+s₀²)z).
- q := 1 − λ_min(D^{−½}MD^{−½}), where D is the diagonal of the good terms (λν, λs₂ΩK + ν, s₀ΩK). K_E(q̄) = min{K : min_{λ,s₀,s₂} q ≤ q̄}.
- The solution bounds are the exact maxima of x, y and z over the ellipsoid vᵀMv ≤ ℓ·v.

## 3. K_E [INDICATIVE; `ttail_KE.py` [2]]

| G | G_s = G, C_U 1.75, C_osc .25 | G_s = G/2 (wall shear) | C_U 2.1, C_osc .5 | q ≤ ¾ (first col.) | level 0 only, q ≤ ½ | 46/47 claim | sup route (46 K₂; 45-corr.) |
|---|---|---|---|---|---|---|---|
| 2.5 | **130** | 102 | 158 | 75 | 87 | 60 | 628 |
| 5.5 | **193** | 150 | 230 | 112 | 138 | 98 | 1202 (G=5) |
| 11.22 | **287** | 224 | 336 | 166 | 213 | 156 | 2566; ≈ 760 (K₃, 45 N1) |
| 15 | **340** | 266 | 395 | 197 | 255 | 190 | 3364 |
| 20 | **403** | 318 | 467 | 234 | 308 | 233 | 4410 |

- 47/46's formula undercounts by ≈ ×1.8. The level-2 imaginary transport term C_U(‖Δv‖ + 2‖∇v‖)‖∇v‖ is the dominant extra cost; the i·sgn level-0 term is the rest.
- **Choice of q.** The inverse is exact, so q only enters the constants, as 1/(1−q). Running at q = ¾ multiplies the §5 constants by ≈ 2 and cuts the harmonics by ≈ 42%. The certified-harmonic cost is linear in K_E (46), while the Z₀ gluing entries in §4 are ≤ 0.23. So **q = ¾ is the cost-optimal design** unless the D1-b pressure term eats the margin. Recommended: size at q = ¾ and keep ½ as the fallback.

## 4. Gluing: which slot feeds which

### 4.1 Band structure [PROVED]
E couples to the harmonics |k′| < K_E only through U_j, 1 ≤ |j| ≤ 25, i.e. only in the band B = {K_E − 25 ≤ |k′| < K_E}. For k > 0 the upward crossing needs j > 0 and the return needs j < 0. So each direction of the loop sees the one-sided sums **C⁺ = Σ_{j≥1}sup|U_j| = C_osc/2** and **G⁺ = G_osc/2** (U_{−j} = Ū_j).

| from → to | data norm needed | what supplies it | label |
|---|---|---|---|
| T (band) → E | L²: C⁺‖∇u_t‖ + G⁺‖u_t‖ | T is H²; ‖∇u_t‖ ≤ ‖Δu_t‖/Λ₂. **No b-row, no ∇K: C9 closed** | PROVED |
| E → T (band) | L² (Y_T): C⁺y + G⁺z | §2 bounds | PROVED |
| core → E | L²: C⁺‖∇u_c‖ + G⁺‖u_c‖ | κ_∇, κ₀ := ‖∇u_c‖, ‖u_c‖_{L²(D)} per ‖x_c‖_{X_S} (finite-dimensional, certinv) | OPEN (D1-c, x̄) |
| E → core Q-rows | pairing only; integrate by parts onto the test function: ⟨v, (U_j·∇)t_i − (∇U_j)ᵀt_i⟩ ⇒ **‖v‖ only** | κ′_c := ‖C Q̃‖_{L²→X_S} (47 §3 item 3 type) | OPEN (D1-c) |
| E → interface rows (n_v, T-row, P̃ on [98, 100]) | sup W\|v\| | **Agmon on χv**, χ = 1 on r ≥ 98, 0 on r ≤ 50. v = ∇v = 0 at R₁, so extension by 0 is H²(ℝ²) **exactly**. ‖χv‖_∞ ≤ π^{−½}‖χv‖^{½}‖Δ(χv)‖^{½}. **No c_E** (the wall is not touched) | PROVED |
| E → vorticity sup slots e₀, d½, b | — | none exist for \|k\| ≥ K_E on D (19's GP rows are deleted) | — |
| exterior (\|k\| ≥ K_E) ↔ E | transmission rows at R₁ | same C1(b)/IFACE-REG item as T. The approximate inverse is block-diagonal with overlap δ; the mismatch decays like e^{−β_Eδ}, with β_E from νβ² + C_Uβ = ΩK_E/4 | inherited OPEN; β_E INDICATIVE |

### 4.2 Z₀ algebra [PROVED]
Replace 47 §5.1's tail inverse T by the block-Gauss–Seidel inverse of the pair (T, E): T̃ = [[L_TT⁻¹, 0], [−L_EE⁻¹L_ETL_TT⁻¹, L_EE⁻¹]]. Then (I − T̃L_tail) has the single non-zero column (−L_TT⁻¹L_TE, L_EE⁻¹L_ETL_TT⁻¹L_TE). With θ_E ≪ θ_T in the max-norm, the Z₀ entries become

  **Z₀ ≤ ε_core + max(κ_ct/θ_T, ‖S‖_T, ℓ_TE + (θ_E/θ_T)·κ_TE, ‖S_cE‖),**
  **ℓ_TE ≤ (C⁺y_T + G⁺z_T)(C⁺y_E + G⁺z_E),  ‖S_cE‖ ≤ κ′_c·z_E·(C⁺κ_∇ + G⁺κ₀).**

(y_T, z_T are the H¹ and L² outputs of L_TT⁻¹ per unit L² datum at the lowest band harmonic K_T = K_E − 25.)

### 4.3 Numbers [INDICATIVE; `ttail_KE.py` [3]]
Per unit ‖wf‖ at K_E(½):

| row (G, G_s, C_U, C_osc) | K_E | z_E | y_E | x_E | E band factor C⁺y+G⁺z | ℓ_TE (T q₂ = .3 / .5, 47 bound) | ℓ_TE (kΩ-aware T) | S_cE per κ′κ_∇ / κ′κ₀ | β_E |
|---|---|---|---|---|---|---|---|---|---|
| 5.5, 5.5, 1.75, .25 | 193 | .037 | 1.08 | 43 | .19 | **.041 / .080** | .045 / .068 | .0046 / .051 | 9.9 |
| 5.5, 2.75, 1.75, .25 | 150 | .052 | 1.42 | 49 | .25 | .055 / .107 | .097 / .18 | .0065 / .072 | 7.9 |
| 11.22, 11.22, 1.75, .25 | 287 | .020 | 0.81 | 47 | .16 | .027 / .053 | .029 / .043 | .0025 / .056 | 13.8 |
| 5.5, 5.5, 2.1, .5 | 230 | .032 | 1.07 | 43 | .31 | .12 / **.23** | .13 / .18 | .0081 / .045 | 10 |
| 11.22, 11.22, 2.1, .5 | 336 | .019 | 0.79 | 46 | .25 | .072 / .14 | .075 / .10 | .0047 / .053 | 13.9 |

- **ℓ_TE ≤ 0.23 in every row.** The T↔E gluing is not binding.
- For comparison, the symbol bound 1/√(2νΩK) on y is 0.4–0.6, so the energy constants lose ×2–3.
- S_cE is ≤ 0.1 as long as κ′_c·κ₀ ≲ 2. κ′_c, κ₀ and κ_∇ are x̄/certinv outputs (D1-c).
- Overlap: e^{−β_E·1} ≤ 4e-4 and e^{−β_E·2} ≤ 1.4e-7. Negligible *if* the Schwarz form is adopted for C1(b).

### 4.4 Z₂ (Lip rows) [formula PROVED given c_E]
E×E products land at *all* harmonics, including the T/core rows (L² data) and the exterior rows.
- Level 0 alone gives v ∈ H¹, so (v·∇)v′ ∉ L² and **Z₂ = ∞**. This is why level 2 is kept, even though it costs K (§3).
- With level 2: ‖(v·∇)v′‖_{L²} ≤ Σ_k‖v_k‖_∞‖∇v′_{m−k}‖, and ‖v_k‖_∞ ≤ 0.564·c_E‖v_k‖^{½}‖Δv_k‖^{½}. The ℓ¹-in-time sum closes only with w_k = |k|^{½}:

  Σ_k‖v_k‖_∞ ≤ 0.564·c_E·2^{−½}(λνΩ)^{−¼}·(Σ_{|k|≥K_E}|k|^{−3/2})^{½}·‖v‖_{X_E},  where Σ|k|^{−3/2} = 0.21–0.32 at the design K_E.

- c_E enters only here and in the sup of v *near the wall*. This is C3, inherited from T; not new.
- Products landing in the exterior rows are supported in D, so they only touch the interface rows (§4.1, no c_E).

## 5. Option B — H³ spatial tail (47 §6 (i))

What it would take:
1. **Level-3 energy does not exist with no-slip.** Pairing with A_S²v (or Δ²v) needs PΔv ∈ V, i.e. compatibility Δv·n = 0 and (PΔv)|_wall = 0. The solution does not satisfy this: νΔv = ∇p − f on the wall. One is forced to fractional powers A_S^{3/2}, with no explicit constants, or to the vorticity with its non-local wall condition, which is 30's layer machinery again. **OPEN, hard.**
2. C² (H⁴-stream-function) elements: (1−ξ²)³ bubbles become (1−ξ²)⁴, plus C² angular continuity. A 3-term (Seeley) c_E becomes a 4-term one at H³. The ∇²U terms enter q₃ (sup|∇²U| at the wall ≫ G).
3. It **keeps the sup-GP time tail at K_GP** and all of its OPEN items: 40's δq obstruction (K₂ ≈ 230·G_A), 45 N1–N4 (G_W ≲ 3.85–3.95 or K₃ ≈ 760), the wall b-row, and the 19 collar datum Ξ.
4. Cost (INDICATIVE): Λ ×√1.5 gives n ×≈1.44 per harmonic, so ≈ ×2.1 in 38's n·nnz rate. Harmonics are max(K_GP, K₃) ≈ 290–760 against GP-E's 110–340. That is **≈ ×5–15 A's pod-hours**, on top of the 46-referee infeasibility that both routes share.

B's only merit is that the vorticity-sup slot machinery (13/19) is reused unchanged. It is not recommended.

## 6. Recommendation

**A (GP-E).** Concretely:
- (i) Delete 19/26's GP rows on D for |k| ≥ K_E. Keep the exterior sup class at all k.
- (ii) Use X_E/Y_E of §1 (level 0 + 2, w = |k|^{½}, ψ = ψ′ = ψ″ = 0 at R₁).
- (iii) Size K_E at q = ¾ with the measured sups. At the ASSUMED sups that is 112 (G = 5.5) to 166 (G = 11.22); the q = ½ fallback is 193–287.
- (iv) Glue per §4.2; the T↔E loop is ≤ 0.23.
- (v) The open work reduces to items that already exist: D1-b (pressure trace term, now in the exact form ‖Δv‖² = ‖Av‖² + ‖∇h‖²), C3/c_E (Z₂ only), C1(b)/IFACE-REG at R₁, and the D1-c κ's.

**The b-row gap is closed:** no GP-E row has a b slot, and no T→E feed needs more than ‖∇u_t‖.

## 7. Self-referee (adversarial)

- **R1. Is the Im-transport bound C_U‖∇v‖‖v‖ sharp enough, or is K_E inflated?** It is the dominant term. The symbol analysis shows it is real, not an artefact: the free stream e₁ makes ⟨∂₁v, Hv⟩ ≠ 0, and resonance ξ₁ ≈ −kΩ is only cured by ν. The ×2–3 loss in y_E versus the symbol (§4.3) suggests K_E is ≤ 1.5× pessimistic. **Survives, labelled INDICATIVE.**
- **R2. Does H really commute with the compressed coupling?** It does on B_E, if and only if K_E > 12.5 (no crossing). At the boundary of B_E, P_E(U_j·∇)P_E drops the terms that leave B_E, and H commutes with P_E (a Fourier projector). ✓
- **R3. Transport skewness at R₁.** It needs v = 0 (level 0) and ∇v = 0 (level 2) there. That is exactly C1(b), which V_E imposes. Without it the Péclet ≈ 8 boundary term returns (47 C1(b)). ✓, *but* the true solution does not vanish at R₁. That is carried by the exterior and the transmission rows (IFACE-REG). **Inherited OPEN, same as T. Not closed here.**
- **R4. The level-2 pressure term is set to 0 in the numbers.** True. This is the one place the numbers are conditional. If D1-b yields ⟨g, ∇π⟩ ≤ c_π C_U‖∇v‖‖Av‖ with c_π ~ 1, the Re₂ part gains a first-order term with no s-factor, and K_E could rise by O(C_U²c_π²/(νΩ)) ≈ 200. **This is the main risk to the K_E table.** The exact identity of §2.2 is the starting point. A mode-wise (|m| ≥ 3 Hardy) bound suggests c_π ≲ 1.4, which is INDICATIVE and not used.
- **R5. Is the level-0 part really wall-free?** Yes. The test functions v and Hv are in V, so the pressure drops out, and U = 0 on the wall gives transport skewness. Level 0 alone is a PROVED coercive inverse with K₀ = (G + C_U√(G_s/ν))/(qΩ). It is not usable alone because Z₂ = ∞ (§4.4).
- **R6. Weight commutator at level 2:** I dropped a δG_osc y² term. With δ ≤ 0.07 and G_osc = G/2 it changes the G y² coefficient by < 2%. Negligible, but it should go into the script before certification.
- **R7. ρ ≤ 1.01 (R4 of the 47 referee):** GP-E is ℓ²_k with |k|^{½}, not ρ^{|k|}. The only ρ-weighted rows it feeds are the exterior/interface rows at |k′| ∈ B. Those pick up ρ^{K_E} ≤ e^{0.01·340} ≈ 30 at the worst row. This multiplies the E→interface entry, **not** the loop ℓ_TE. It must be booked in the interface Z₀ row (IFACE-REG).
- **R8. The spectral decay of U_j** (r_U ≈ 0.3) was not used. C⁺ = Σ_{j≥1} is conservative. ✓
- **R9. All sups are ASSUMED.** K_E scales like (G + C_U√(G_s/ν))/Ω. The deciding data are sup_{x,t}|U|, sup|∇U| and sup|sym∇U| on D from the rdeal orbit (remeasure_pod.sh / gw_cw.py already measure G_W and C_W; add C_U, G_s).

## 8. Ledger lines proposed (for 02; not edited here)

- **59 time tail (D1-e):**
  - Option A, GP-E on D for |k| ≥ K_E at level 0 + 2 with w = |k|^{½}.
  - The level-0 inverse is PROVED (‖v‖ ≤ √(1+s²)/(s(ΩK − c(s)))‖f‖, c* = G + C_U√(G_s/ν)).
  - The level-2 inverse is PROVED except the D1-b pressure term (inherited). New lemma: ‖D²v‖ ≤ ‖Δv‖ + 2‖∇v‖ on the disc exterior.
  - K_E(½) = 130 / 193 / 287 / 340 at G = 2.5 / 5.5 / 11.22 / 15; K_E(¾) = 75 / 112 / 166 / 197. This replaces 46 row 5 / 47 §6's 60–233, which omitted the i·sgn and level-2 transport terms (C9).
  - The T↔E loop is ≤ 0.23. The core↔E Schur term is κ′_c(0.005κ_∇ + 0.07κ₀).
  - b-row gap: **CLOSED** (structurally).
  - Z₂ finite only at level 2 + weight.
  - Option B rejected (no level-3 energy with no-slip; keeps K_GP and every sup-GP OPEN item).
  - INDICATIVE numbers, unrefereed.
- **D1-b** now also covers GP-E's pressure term (same object). Exact form: ‖Δv‖² = ‖Av‖² + ‖∇h‖², ‖∇h_m‖² = 2π|m||ω_m(1)|².
- **C3:** the curvature part is closed for H¹₀ fields (Grisvard + trace, constant 2). The extension c_E stays OPEN and is needed only for sup near the wall (Z₂).
