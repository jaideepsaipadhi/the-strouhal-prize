# 221 — The k = 1 residual rate c_r (C_res re-derived); the tail-lemma constant B stays out of the NK X-norm (Lemma BX)
Parameters: ν = 2/65, R₀ = 200, Ω = 0.4365432, ε₀ = 0.155052, ε(x) = ε₀(R₀/x)^{½}, D = 1.3635. k = 1: λ₁ = −0.0058584 − 0.4363858i (decay 170.7), a := |Im λ₁| = 0.43639.
Inputs: 213 §1 + Ref., 207 §1 + Ref., 199 §4–5 + Ref., 205 §3 + Ref., 212 §1.4–1.5 + Ref., A_ROUND4 R15–R20, R24 + reports; re65/agrp_r8c.py (C3/b0A);
ASM_THEOREM/ASM_LEDGER/NK json (grep + read of the consumers named below).
Scripts (scratchpad `a221/`, float/numpy, **IND**, each < 2 min single-thread): `mrate.py` (residual operator M(x) in H, norm and Hermitian part),
`mconv.py` (η-grid convergence), `cres.py` (C_res with the derived rate; `MIN=1` = model with u_k·∇Ω̄ included). Reproduces 213's c_r = 1 value 1.894e-3.

## 1. The rate c_r behind C_res (k = 1). Status: **c_r DERIVED (IND constants); 213's c_r = 1 is WRONG by ×21–27; deficit-coupled verdict → BINDING unless the DtN model also carries u_k·∇Ω̄**

### 1.1 Setting (what "deficit-coupled" must mean)
Linearised k-mode vorticity equation about Ū = (1 − u_def, v_def), Ω̄ = ∂_y u_def (magnitudes):
  λ₀ω + (1 − u_def)∂ₓω + v_def∂_yω − νΔω + u_k·∇Ω̄ = 0,  λ₀ = ikΩ,  u_k = K * ω_k (Biot–Savart).
Deficit (OU ground state): u_def = εG(η), G = e^{−η²/4}; continuity ⇒ **v_def = ½ε(ν/x)^{½}ηG** (exact: ∫(G + ηG′) = ηG).
Model used in 213 (C_err/C_res columns): exact time-harmonic Oseen + the deficit convection −u_def∂ₓ (the skew multiplier iaεG to leading order).
Its residual R = v_def∂_y + u_k·∇Ω̄ (+ ν∂ₓₓ envelope cross terms, which are part of the exact Oseen kernel of the DtN and are NOT model error).
In φ = xν^{½}ω, H = L²(e^{η²/4}dη), per unit x:
| term | operator on φ | size | class |
|---|---|---|---|
| (a) v_def∂_y | (1/x)·b(η)∂_η, b = ½εηG | sup\|b\| = 0.4289ε; Hermitian part −¼εG/x (exact: −(bρ)′/(2ρ) = −½(b′ + bη/2)) | ε/x, first order |
| (b) v_k∂_yΩ̄ | nonlocal, rank-structured: xν^{½}·v_k·εG″/(νx) | see 1.2 | **ε/√(νx)** |
| (c) u_k∂ₓΩ̄ | xν^{½}·u_k·(ε/(x√(νx)))(G′ + ½ηG″) | O(1/√(νx)) below (b) | ε/(x·√(νx))·x |
213 (and Ref. 22 1b) assigned (a)–(c) the rate ε/x (c_r = 1). (a) is ε/x; **(b) is not**: ∂_yΩ̄ = εG″/(νx) carries 1/(νx), and v_k is O(|C_k|) (a vortex
sheet of strength C e^{−iax} induces |v| = ½|C| on its axis), with |C| ≤ x^{−½}(2√π)^{½}‖φ‖. Sheet estimate: ‖(b)‖ ≤ ½·(2√π)^{½}‖G″‖_H·ε/√(νx) = √(2π)/2·ε/√(νx)
(‖G″‖_H = π^{¼}, exact). Finite width reduces ½ to ½E[e^{−a√(νx)|η|}] (0.406·½ at R₀), and the operator is i·(G″⊗G) + …, NOT skew (G″⊗G ≠ G⊗G″).

### 1.2 The derived rate (frozen-x Biot–Savart, exact in η; `mrate.py`)
Mode ω = e^{−iax}f(y): ψ̂ = (2a)^{−1}∫e^{−a|y−y′|}f, v = −iaψ̂, u = ∂_yψ̂. M(x) := φ ↦ xν^{½}(u_k·∇Ω̄), computed as a matrix in H (481–1601 η-nodes, |η| ≤ 16–20; converged to 1e-4 rel).
| x | 200 | 250 | 300 | 370 | 500 | 1000 | 3000 |
|---|---|---|---|---|---|---|---|
| ‖M‖_H | 1.625e-2 | 1.205e-2 | 9.44e-3 | 7.13e-3 | 4.77e-3 | 1.87e-3 | 4.10e-4 |
| ‖Herm M‖_H (energy rate) | 3.89e-3 | 2.62e-3 | 1.89e-3 | 1.29e-3 | 7.44e-4 | 2.06e-4 | 2.60e-5 |
| **c_r := ‖M‖·x/ε** | **21.0** | 21.7 | 22.4 | 23.1 | 24.3 | 27.0 | 30.7 |
| ‖M‖√(νx)/ε | 0.260 | 0.241 | 0.227 | 0.211 | 0.191 | 0.150 | 0.098 |
**Derived rate: r(x) = ‖M(x)‖ ≈ 0.26 ε/√(νx) at R₀, i.e. c_r(x) = 21–27 over the decay range (x ≤ R₀ + 800), not 1.** Structure: c_r ≈ C(a√(νx))·√(x/ν);
for a√(νx) ≫ 1 the finite-width factor ~ 1/(a√(νx)) turns this into c_r → O(1/(aν)) = O(74)·const (slow growth seen in the table).
Transport (a): r_a = 0.4289ε·g(τ)/x with g(τ) = sup_{n even}((1+n)/2)^{½}e^{−nτ/2} (bound on ‖φ_m′‖/‖φ_m‖ for the model, OU smoothing; integrable ~ τ^{−½}).

### 1.3 True propagator decay (was "assumed = model, IND" in 213)
Energy: d/dx‖φ‖ ≤ (Re λ + 1/(2x) + ρ_E(x))‖φ‖ on the even class, ρ_E = ‖Herm M‖ + ε/(4x) (skew iaεG free).
ρ_E(R₀) = 4.08e-3 < |Re λ₁| = 5.86e-3 ⇒ the TRUE k = 1 propagator decays (after the e^{τ/2} flux factor) at rate ≥ 1.78e-3 near R₀,
improving downstream; ∫_{R₀}^{R₀+s}ρ_E = 0.109 / 0.285 / 0.401 / 0.782 at s = 30 / 100 / 170 / 1000. **Status: IND** (frozen-x BS; energy argument itself exact).

### 1.4 C_res with the derived rate (`cres.py`)
Duhamel with the true propagator: ‖δφ(x)‖ ≤ W(x)·e^{τ/2}e^{Re λ s}‖h‖, W′ = ‖M‖ + r_a + ρ_E W, W(R₀) = 0; used weight min(W, 1 + e^{∫ρ_E}).
W = 0.18 / 0.49 / 1.46 / 2.26 at s = 10 / 30 / 100 / 170 (saturates at ≈ 1.5–2.2 beyond s ≈ 100). Slice sum as 213 (per-slice dual norm):
| model (odd-k DtN) | residual kept | C_res(θ = 0) | C_res(θ = 0.03) |
|---|---|---|---|
| 213 (c_r = 1, rate ε/x) | — | 1.894e-3 (reproduced) | 1.846e-3 |
| **Oseen + deficit convection (213's "deficit-coupled")** | **(a)+(b)+(c), derived** | **4.67e-2** | 4.55e-2 |
| Oseen + deficit convection + u_k·∇Ω̄ (locally parallel) | (a) only | 1.61e-3 | — |
| uniform Oseen (213 C_err, for comparison) | all | 9.17e-2 | 8.76e-2 |
The ×25 jump is almost entirely (b): r_a integrates to only 0.044 over the decay length; ‖M‖ integrates to 1.81.

### 1.5 k = 1 E_int / η₁ verdict (update of 213 §1 table)
η₁ ⊇ b₁·Lip_int‖γ₁‖·C_res, b₁ ∈ [44, 260] (k = 1 not measured):
| odd-k DtN model | C_· | η₁ contribution | verdict |
|---|---|---|---|
| uniform Oseen | 0.0917 | (4.0–23.8)·Lip‖γ₁‖ | BINDING (213, unchanged) |
| Oseen + deficit convection | **0.0467** | **(2.05–12.1)·Lip‖γ₁‖** | **BINDING** unless Lip_int‖γ₁‖ ≲ 0.08–0.5 (213's "marginal" WITHDRAWN) |
| + u_k·∇Ω̄ in the model | 1.6e-3 + (non-parallel BS error, unquantified) | (0.07–0.42)·Lip‖γ₁‖ + … | marginal: < 1 iff Lip‖γ₁‖ ≲ 2.4 (b₁ = 260) |
**Consequence (design):** the odd-k DtN_model must carry the base-vorticity coupling u_k·∇Ω̄ (the induced cross-stream velocity of the flux sheet
against ∂_yΩ̄), not only the deficit convection. With it, the remaining residual is the ε/x transport (c ≈ 0.43·g(τ)) plus the non-parallel
correction to the frozen-x Biot–Savart (relative O(1/(a x)) ~ 1e-2 of ‖M‖ by scaling, i.e. ≲ 5e-4 in C_res; not computed).
Also: Referee 22's ordering "v_def∂_yω, u_k·∇Ω̄ are smaller: O(εν^{−½}x^{−½})" is half right: the rate is ε/√(νx) for (b) (not ε/x), and at x = R₀ it is
**not** smaller than the skew term (0.26ε/√(νx) = 1.62e-2 vs aε = 6.77e-2 → ratio 0.24 in operator norm, 0.92 in the sheet estimate).
**Remaining (named):** b₁ (POD, D3 script at k = 1); Lip_int‖γ₁‖; the model with u_k·∇Ω̄ as an actual DtN row (the rank-structured
G″⊗(sheet functional) block is explicit: ~2 extra columns per slice); non-parallel BS error; arb versions of M(x) (matrix norms, rigorous
quadrature of e^{−a|Δy|} kernels: routine).

## 2. Lemma BX: B enters the NK constants only through the skew term. Status: **PROVED as a structural lemma under (H1)–(H6); CONDITIONAL on (H6) = (T-a) not being closed via Lemma T**

### 2.1 Objects
- Lemma T (A_ROUND4 R19 item 4a + Ref. 19 patch): on D = {x ≥ R₀, |η| ≥ η_b}, |ω_{k1}| ≤ M·e^{−β(r−x₁)}, β = 10,
  M ≤ max(m₀, e^{0.2η_b²}C_mv·m_core) + min(s/m, Mf(m)·sup_win‖s‖), Mf(m) = ((1−e^{−2m})/2m)^{½}/(1−e^{−m}).
  m₀ (x = R₀ trace, Gaussian: φ₁(τ₀) = 0), m_core = first-level core norm, s = Gaussian sources — all linear in the first-level data norm N.
  Hence |ω_{k1}| ≤ **B·N·e^{−β(r−x₁)}**, B := e^{0.2η_b²}·C_mv·Mf (the three factors cannot simultaneously be avoided; 212 table: B = 1.04e5 at δ_p 2.51, 1.5e14 at 33.4).
- φ′ bound (R19 4b + Ref.): |∂_yω| ≤ C_g e^{βρ}·B·N·e^{−β(r−x₁)} on parabolic cells (ρ = 0.1: e; ρ = 1: e^{10}).
- NK objects: X (k = 0: sup W|u₀|, sup W|ω₀|, a₀^W; k ≠ 0: ASM X̂), b0 / A_norm, Z2 / Lip_DF, Z1, Y, and in the DtN architecture η_k = ‖T_R^{−1}Δ_R‖.

### 2.2 Statement
**Lemma BX.** Assume
(H1) Lemma T holds on D with margin m > 0 (m = 0.20–0.21 at the 212 η_b*; linear use m_lin ≥ m) and its data are first-level (N-controlled);
(H2) the X-norm contains no Gaussian/tail row of k1 (A_ROUND4 R17b-1: rejected; R20 Ref.: sup Ŵ²|∇ω₀| removed from X₀);
(H3) the k1 second-level estimate is taken in the Round-7 weight w: pure Gaussian on |η| ≤ η_c = 31.6, exponential (rate a) beyond, so its
     non-self-adjoint part is A(k, k_τ) = ½∫_{|η|>η_c}(u′k − uk′)(η/2 − 2m′)w (supported beyond η_c ≥ η_b);
(H4) ln B < 61.9 (with the ρ = 1 cell factor e^{10}; < 66.9 with ρ = 0.1);
(H5) Γ₁, the Biot–Savart loop, Γ, Γ_g, a_g, b0_A, Z2_00 are the formulas of re65/agrp_r8c.py (`gammas`, `b0A`, `G1_ = 1/((1−a_g−d2)√g)`), which take
     (g, a_g, d2, T̃, C_T̃) only;
(H6) no NK or η_k constant is obtained by bounding a k1 (or h) norm through Lemma T's pointwise bound.
Then every NK constant (X-norm, b0/A_norm, Z1, Z2, Y, η_k) is independent of B, except that the second-level coercivity constant a_g acquires the
additive term δ_skew ≤ P·B²·e^{−133.9+10} ≤ e^{−59}·P (P polynomial, ≤ e^{2}), which changes Γ₁, the loop and b0_A by relative O(e^{−57}).

### 2.3 Proof (every consumer of M)
1. **Γ₁ (second level).** By (H3), ⟨L_w k, k_τ⟩_w = ⟨Sk, k_τ⟩ + A(k, k_τ), S self-adjoint (the H computation of agrp_r8c). On |η| > η_c ≥ η_b, (H1)+φ′ bound give
   |k|,|k′|,|k_τ| ≤ C·B·N·e^{−0.2η²}·poly(x)e^{10}. With w ≤ e^{η_c²/4 + a(η−η_c)}: |A| ≤ poly·B²N²·sup_{η≥η_c}e^{E(η)}, E = −2βd + η_c²/4 + a(η−η_c),
   max E = −133.9 at η_c (199 §5 arb value −117.9 minus its built-in log M² = 16; asymptotic slope −48.7, so uniform in η). Adding e^{10} (cell) and 2 ln B:
   |A| ≤ P·e^{−123.9 + 2 ln B}·N², which is < P·N² iff ln B < 61.9 (H4), and ≤ e^{−59}P·N² for ln B ≤ 32.6 (δ_p ≤ 33.4). N² ≤ Γ²‖k‖²-type, so A is a relative
   perturbation δ_skew of the coercivity (a_g → a_g + δ_skew in `G1_`), monotone and O(e^{−59}). **B enters Γ₁ only here.**
2. **Biot–Savart loop ≤ 0.80.** Computed from Γ₁ and first-level constants (R15 §6: b0_A_eff = 17.72·1/(1−0.80)); the v₁ term is a *source* s in Lemma T,
   i.e. it enters M, never the loop. B enters the loop only via Γ₁ (step 1).
3. **b0_A / b0_A_eff / A_norm.** `b0A(g, a, T, CT)` uses (g, a_g + d2, T̃, C_T̃): no η_b, C_mv, Mf. B enters only via a_g (step 1).
   R17b-1's b0 ≈ 1e4·89 arises only if the Gaussian row is put in X — excluded by (H2).
4. **Z2 / Lip_DF.** The Lipschitz use of Lemma T (m = 1.21-type, M[f₀]k₁ coefficient c inside the margin) is again only the second-level skew of the
   difference k1(x̄+v) − k1(x̄); same bound with N → N_Lip. The coefficient c enters only m ⇒ only B (212 §1.5; `etab212.py`). Z2_par, Γ_g: first level, no Lemma T.
5. **X-norm.** Rows listed in 2.1 (ASM_THEOREM §12 after 213 edits; D3 l.15; json X string): none is Gaussian-weighted; the tail of k1 is
   bounded *in* X by the Γ-chain (algebraic weights), not by Lemma T. (H2).
6. **Off-wake / exponential zone** (199 §4: e^{−26|y|} vs weight e^{6.37|y|}): this is the same skew integral on |y| ≳ x (d ~ |y|), covered by step 1's uniform sup.
7. **Dead consumers** (no longer in the assembly): R20 off-wake "negligible" in sup Ŵ²|∇ω₀| (row removed); R20 ρ₀ upstream term in E_int
   (E_int removed by the R24 DtN switch; also Lemma T does not cover x < R₀ — Ref. 20); Neumann b0 = 89 route (NO-GO).
8. **DtN architecture (η_k).** Group-A enters η₀ = ‖T_R^{−1}(DtN_true − DtN_model)‖ through the Γ-constants and the exterior solution-operator bounds
   (Ref. 24), i.e. through steps 1–4. Lemma T is not used to bound the DtN defect in 207/208/212/213 (grep + read). ∎ under (H6).

### 2.4 The one live exception: (H6) and (T-a)
207 (T-a) proposes "interior traces on |y| ≤ 22.6 **plus Lemma T off-wake**" to get h ∈ H (H = L²(e^{η²/4})), and ‖h‖_H multiplies C_free / C_coh / C_res
(the DtN coupling blocks). If (T-a) were closed that way, B would enter **linearly** with no kill:
  ‖h·1_{|η|>η_b}‖_H ≤ B·N·(∫_{|η|>η_b}e^{−0.4η²+0.25η²})^{½} = B·N·(√(π/0.15)·erfc(√0.15·η_b))^{½} = **0.056·B·N** at η_b = 6.25 (≈ 5.8e3·N at δ_p 2.51).
Moreover the route is **vacuous**: h is the x = R₀ trace, which is Lemma T's own boundary datum (m₀); Lemma T gives no information *on* x = R₀.
And the X rows at x = R₀ give only |φ| ≤ 2.84(1 + 0.02η²)^{−½}‖v‖ (algebraic), which is **not in H**.
⇒ (T-a) must be closed by an interior Gaussian trace output on the full ring slice (or by changing the DtN functional's pairing space to an algebraic
weight). **(T-a) cannot use Lemma T: record as a constraint.** With that, (H6) holds and Lemma BX applies.

### 2.5 Validity range
ln B < 61.9 ⇔ (212 table) δ_p ≲ 60 (lnB 53.6 at the N96 outlier 64.1 with C_mv 8.465; C_mv(η_b) growth ×≤1.4 shifts ln B by ≤ 0.35).
δ_p is a certificate row, unbounded at present ⇒ Lemma BX is **conditional on δ_p ≤ ~60** (all IND rows 1.8–33 pass; e^{−59} at 33.4, e^{−101} at 2.51).

## Summary
| item | result | status |
|---|---|---|
| 1 c_r | u_k·∇Ω̄ has rate ‖M‖ = 0.26ε/√(νx) at R₀ ⇒ c_r = 21–27 (not 1); transport 0.43ε g(τ)/x | DERIVED (IND: frozen-x BS, float) |
| 1 true decay | ρ_E(R₀) = 4.1e-3 < 5.86e-3 ⇒ true k = 1 propagator decays | IND |
| 1 C_res | **4.67e-2** (213: 1.9e-3); with u_k·∇Ω̄ in the model: 1.6e-3 + non-parallel term | IND |
| 1 k = 1 verdict | deficit-convection-only DtN: **BINDING** (2.05–12.1·Lip‖γ₁‖); u_k·∇Ω̄-coupled DtN: marginal (< 1 iff Lip‖γ₁‖ ≲ 2.4) | REDUCED |
| 2 Lemma BX | B enters NK constants only via skew δ_skew ≤ P·B²e^{−123.9} (≤ e^{−59}P for δ_p ≤ 33.4) | PROVED under (H1)–(H6); conditional on δ_p ≲ 60 |
| 2 exception | (T-a) via Lemma T would put B linearly (0.056·B) into ‖h‖_H, and is vacuous at x = R₀ | NEW constraint: (T-a) must be an interior Gaussian trace output |
02_LEAF_LEDGER.md not edited. New leaves: c_r derived; C_res 4.67e-2; "odd-k DtN must carry u_k·∇Ω̄"; Lemma BX (H1–H6); (T-a) ≠ Lemma T.

## Referee 218/219/220/221 (item 221)
- v_def: continuity gives |v_def| = ½ε(ν/x)^{½}|η|G CHECKED (sign dropped, harmless). ∂_yΩ̄ = εG″/(νx) CHECKED. Rate arithmetic: ‖M‖x/ε = 1.625e-2·200/0.15505 = 20.96; ‖M‖√(νx)/ε = 0.260; sheet bound 0.406·√(2π)/2·ε/√(νx) = 3.2e-2 ≥ 1.625e-2 consistent. The scaling ratio √(x/ν) ≈ 81 explains c_r ≈ 21. **c_r DERIVED (IND) ACCEPTED**; 213's c_r = 1 is refuted. C_res 4.67e-2 not rerun; **IND**. BINDING verdict follows; ACCEPTED as REDUCED.
- Lemma BX: kill threshold 2 ln B − 123.9 < 0 ⇔ ln B < 61.95 CHECKED; ln(1.5e14) = 32.6 → e^{−58.7} CHECKED. Steps 2–8 are a consumer audit by grep; ACCEPTED as structural, conditional on (H6) and δ_p ≲ 60.
- **Error found (§2.4, and the "e^{−0.2η²}" in §2.3 step 1):** the Gaussian rate β(r − x₁) ≈ βνη²/2 is **0.154η²** at Re 65 (ν = 2/65, β = 10), not 0.2η² (0.2 = βν/2 at ν = 2/50, i.e. the Re-50 legacy value from A_ROUND4 l.1868/2101). Consequences: (i) 0.056·B·N becomes (√(π/0.0577)·erfc(√0.0577·6.25))^{½}·B·N ≈ **0.50·B·N** — 9× worse, so the (T-a) ≠ Lemma T conclusion is strengthened; (ii) step 1's arb value −133.9 is taken from 199 §5 and should be checked to use 0.154 (not re-verified here); the e^{0.2η_b²} factor in B (198/199) likely carries the same legacy exponent and should be re-audited. Margin to e^{0} is large, so BX likely survives, but it is **not** closed until the exponent is audited.
- New constraint "(T-a) must be an interior Gaussian trace output" ACCEPTED; vacuity argument (Lemma T gives nothing on x = R₀) correct.
