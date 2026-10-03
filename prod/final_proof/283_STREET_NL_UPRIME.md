# 283 — Street far field: Lemma NL (corrected), complete Theorem U′ with the reduction U′ ⇒ street closure, and the decay weight for the Z2 k = 0 row

Inputs: 271 (§1–§4, Lemma G2, Theorem U), 274 (§1 majorant, §3 Lemma NL, §4–§5 U′, Referee R1/R4/R5/R6), 277 (w_R convention), 242 (λ_k, κ_k, γ_k, Lemma E), 254 (c_N), 195 §3 (Theorem A, D_w).
ν = 2/65, β = ⅛, R₀ = 200, orbit end Ω = 0.45660, D = 1.4557, γ₁ = 4.75e-3 (v29 end only where stated).
Scripts (new, `scripts/a283/`, numpy/scipy float ⇒ every printed constant is **IND**; one thread):
- `nl283.py` (2 s): resolvent check, exact NL identity by quadrature, the ball counterexample, the band bound δ(ξ).
- `perron283.py [Ω D]` (≈ 3 min, log `perron283.log`): 274's majorant with the weight W chosen as e^{σs} or (x/R₀)^α; reproduces 274.
- `u283.py` (≈ 2 min, log `u283.log`): U′ constants q_T, c_in, ĉ_out and the pass threshold Ĝ* per K_c.
No other doc or script was edited.

## 0. Verdict
| # | item | status | key numbers |
|---|---|---|---|
| a1 | 274 Referee R4 mechanism ("‖(∂_y²+λ²)^{−1}‖ ~ 1/(2κkΩ), not 1/\|λ\|²") | **REFUTED** (sign error). νλ_k² = λ_k + ikΩ ⇒ Re λ_k² = −κ_k/ν < 0 ⇒ min_ξ\|λ²−ξ²\| = \|λ\|² exactly | ratio 1.000000 for k = 1..8, both ends; R4's claimed loss factor would have been 35.6 (k = 1) |
| a2 | Lemma NL in 274's form (relative bound ‖u−u^loc‖ ≤ δ_k‖u^loc‖ used as a Z1 block on the whole graded ball) | **REFUTED** (explicit counterexample, §1.2) | non-oscillating h_k: relative defect \|σ²−λ²\|/(ξ²−σ²) = 2.3 (ξ 0.3), 20.8 (ξ 0.1), 83 (ξ 0.05) |
| a3 | **Lemma NL′** (exact identity u = u^loc + u^B + u^E per y-mode) | **CLOSED (lemma)**; quadrature check rel. err ≤ 2.3e-5 | — |
| a4 | NL′ band bound on the envelope class (H_ϵ) | **CLOSED (lemma)**; constants IND (ϵ = μ_k + C_η/R₀, C_η = 2 IND) | k = 1: δ(ξ) ≤ 0.1 for ξ ≥ 0.267, ≤ 0.2 for ξ ≥ 0.175, → 0.026 as ξ → ∞; δ(0.05) = 2.2. 274's single number 0.051 is δ near ξ ≈ \|λ₁\| only |
| a5 | Consequence for the majorant | **REDUCED / OPEN**: NL′ applies to x̄ (known ⇒ Y) and to outputs of 𝔇⁻¹ (needs a regularity constant, OPEN); the Z1 nonlocal block on the ball must be an **absolute** constant c_nl (OPEN). New objection N1: 271's C_{j,l} (∂ₓ ↔ λ_l) has the same envelope-class restriction | 274's "+BS" columns are not bounds; the local-model columns below are reported separately |
| b1 | **Theorem U′** complete statement (spaces, (U1)–(U6), 2×2 small-gain matrix, explicit solution bound) | **CLOSED (theorem)**, §2.2 | condition reduces to 274 (iii) q_T + Ĝ_core c_in ĉ_out < 1 when c_nl = 0; Γ_core enters the bound, not the condition (answers 274 R6) |
| b2 | **Theorem U′-NK** (U′ ⇒ street closure: existence, uniqueness, Lipschitz trace dependence) | **CLOSED (theorem)**, §2.3 | closure ⇔ 4·B_S·Z₂·Y_w < 1 |
| b3 | Exact list of POD/analytic inputs | **SPECIFIED** (§2.4, 14 items) | — |
| b4 | U′ thresholds (local model, W = (x/R₀)^{¼}) | **IND, model constants** | model-twist A₁ 0.86: Ĝ* = 1.78 (K_c 4), 4.8 (6), 14 (10); core majorant root q_𝒦 = 2.6, so the pod must beat the majorant |
| c1 | Decay weight for the Z2 k = 0 row | **CLOSED (lemma)**: W(s) = (x/R₀)^α on k ≠ 0 rows; row 0 finite **iff α ≥ ¼** (under 274's scaling S ~ x^{½}A²); α = ¼ chosen | D_w ratio 1.951 (α ¼) vs ∞ (α < ¼, σ = 0) |
| c2 | Why polynomial, not e^{σs} | **CLOSED (lemma)**: e^{σs} makes the trace field u^B (decay e^{−\|ξ\|s}) and the low band \|ξ\| < σ infinite in the norm; (x/R₀)^{¼} does not | — |
| c3 | Recomputed q′, Z2, Y_max | **IND, model constants** | model-twist A₁ 0.3 (local): q 0.695, floored q′ **0.711**, Z2 **3.93**, **Y_max 5.3e-3**; cancel: 0.591 / 3.45 / 1.2e-2; twist A₁ 0.2: 0.466 / 3.82 / 1.9e-2. A₁* (α ¼): 0.481 / 0.410 / 0.319 / **0.098** (c_N 7.47) / 0.072 (modulus) |
| Overall | street far field (Θ) | **REDUCED** (unchanged). U′ is now a complete theorem with a fixed input list; decisive inputs remain POD (Γ_core, Ĝ_core, x̄, w_R) plus two analytic OPENs (c_nl, N1) | — |

## 1. Lemma NL
### 1.1 The resolvent (274 Referee R4)
- Local model (242): ψ_k = e^{λx}g, g(x,·) = (∂_y² + λ²)^{−1}f(x,·).
- λ = λ_k = (1 − √(1 + 4iνkΩ))/(2ν) satisfies νλ² − λ = ikΩ. Hence **Re λ² = Re λ/ν = −κ_k/ν < 0** for every k ≥ 1.
- On L²(ℝ_y), ‖(∂_y² + λ²)^{−1}‖ = 1/min_ξ|λ² − ξ²|. If Re λ² ≤ 0, then |λ² − ξ²|² = (Re λ² − ξ²)² + (Im λ²)² ≥ |λ²|². So the norm is **exactly 1/|λ|²**.
- R4 measured the distance of −λ² (near the positive axis) to [0, ∞). The operator's spectrum is λ² − [0, ∞), so the relevant distance is that of λ² (near the **negative** axis). nl283 (1): ratio 1.000000 for k ∈ {1,2,3,5,8} at both ends.
- **R4's mechanism is wrong. That does not rescue Lemma NL** (§1.2).

### 1.2 The ball form of Lemma NL is false
- 274 uses δ_k as a Z1 block, so it needs ‖u^{nl}[h]‖ ≤ δ_k‖u^{loc}[h]‖ for **every** h in X_v. Elements of X_v have no x-regularity. Their phase need not follow e^{λx}.
- Counterexample. Take ω̂_k(x, ξ) = e^{−σs}P(ξ). Then h_k ∈ X_v (A_k(s) = e^{−σs}).
  - Exact (full plane, strip support): û = iξψ̂, ψ̂ = −(2|ξ|)^{−1}∫e^{−|ξ||x−x′|}ω̂ dx′ ≈ −ω̂/(ξ² − σ²).
  - Local: ψ̂^{loc} = ω̂/(λ² − ξ²).
  - Relative defect: |σ² − λ²|/|ξ² − σ²| ≈ |λ|²/ξ². nl283 (3) at x = R₀ + 1000: **83.4 / 20.8 / 2.32 / 0.83 at ξ = 0.05 / 0.1 / 0.3 / 0.5**. These match the closed form to all digits.
- A δ-relative nonlocal block bounded uniformly on the ball therefore does not exist. **Lemma NL (274) is REFUTED as used.** Every "+BS"/"+NL274" column in 274 §1.3 and here is a comparison only, not a bound.

### 1.3 Lemma NL′ (exact identity; CLOSED)
Setting: fix k ≠ 0, λ = λ_k, ξ ≠ 0 (y-Fourier). The strip vorticity is ω̂(x′, ξ) = e^{λx′}F(x′, ξ) for x′ ≥ R₀. F(·, ξ) ∈ C¹ with e^{λx′}F, e^{λx′}∂ₓF integrable. Exact stream function: ψ̂ = −(2|ξ|)^{−1}∫_{R₀}^∞ e^{−|ξ||x−x′|}ω̂ dx′.

**Lemma NL′.** For x ≥ R₀ and s = x − R₀, ψ̂ = ψ̂^{loc} + ψ̂^B + ψ̂^E, where
- ψ̂^{loc} = e^{λx}F(x, ξ)/(λ² − ξ²) (the 242 local model),
- ψ̂^B = e^{λR₀}e^{−|ξ|s}F(R₀, ξ) / (2|ξ|(λ + |ξ|)) (trace term),
- ψ̂^E = (2|ξ|)^{−1}[ (λ + |ξ|)^{−1}∫_{R₀}^x e^{−|ξ|(x−x′)}e^{λx′}∂ₓF dx′ + (λ − |ξ|)^{−1}∫_x^∞ e^{−|ξ|(x′−x)}e^{λx′}∂ₓF dx′ ] (envelope term).

For the velocities (u = ψ_y, v = −ψ_x):
- û^• = iξψ̂^•, so the 1/|ξ| cancels (|iξ/(2|ξ|)| = ½);
- ∂ₓψ̂^E = −e^{λx}∂ₓF/(λ² − ξ²) + ½[−(λ + |ξ|)^{−1}∫₋ + (λ − |ξ|)^{−1}∫₊] (no 1/|ξ|).

Proof:
- Split ∫ = ∫_{R₀}^x + ∫_x^∞ and integrate each once by parts against e^{(λ±|ξ|)x′}. Since Im λ ≠ 0, λ ± |ξ| ≠ 0.
- The two point terms at x′ = x sum to e^{λx}F·(1/(λ + |ξ|) − 1/(λ − |ξ|)) = −2|ξ|e^{λx}F/(λ² − ξ²). This is the local term.
- The lower limit x′ = R₀ gives ψ̂^B. The upper limit vanishes (Re λ < 0).
- The remaining integrals are ψ̂^E.
- Differentiating ψ̂^E under the integral, the point terms at x′ = x give the local-type term; the kernels' x-derivative cancels the 1/(2|ξ|). ∎

Check (nl283 (2), F = e^{μs}(1 + 0.3 sin 0.01s)/x): rel. error 2e-6 to 2.3e-5 at ξ ∈ {0.05, 0.3, 1}, x ∈ {250, 900}. This is quadrature error.

**Band bound (CLOSED as a lemma, given (H_ϵ)).**
- (H_ϵ): |e^{λx′}F(x′, ξ)| ≤ P(ξ)e^{−γs′} and |e^{λx′}∂ₓF| ≤ ϵP(ξ)e^{−γs′}, with 0 ≤ γ < |ξ|.
- Use |λ ± |ξ|| ≥ |Im λ|. Then
  |û^E| ≤ ϵP e^{−γs}·½|Im λ|^{−1}[(|ξ| − γ)^{−1} + (|ξ| + γ)^{−1}].
- Relative to the local majorant scale |ξ|P/(ξ² + |λ|²) (a reference scale, not a lower bound for |û^{loc}|):
  **δ(ξ) = (ϵ/(2|Im λ|))·[(|ξ|−γ)^{−1} + (|ξ|+γ)^{−1}]·(ξ² + |λ|²)/|ξ|.**
- k = 1, ϵ = μ₁ + 2/R₀ = 0.01166 (IND):
  - δ ≤ 0.1 for ξ ≥ 0.267 and ≤ 0.2 for ξ ≥ 0.175;
  - δ(ξ) ↓ ϵ/|Im λ| = 0.026 as ξ → ∞;
  - δ(0.05) = 2.2.
- k = 2, 3, 4: δ ≤ 0.1 for ξ ≥ 0.321 / 0.389 / 0.451.
- The low band |ξ| ≲ 0.2 is **not** relatively small. There, use the absolute bound |û^E| ≤ ϵP·½|Im λ|^{−1}·[∫₀^s e^{−|ξ|(s−t)}e^{−γt}dt + (|ξ|+γ)^{−1}]. It decays at rate min(|ξ|, γ).
- Trace term: |û^B| ≤ ½|ω̂(R₀, ξ)|e^{−|ξ|s}/|Im λ|. It is a linear functional of the trace h_k(R₀), so it belongs in **Y / trace defect** (274 §3 (c), now explicit). In y-space it is a Poisson field: algebraic decay ~ 1/s.

### 1.4 Where this leaves the nonlocal Biot–Savart
- **x̄ (known street)**: x̄ satisfies (H_ϵ) with ϵ from the enclosed a_j′, p_j (POD). NL′ bounds u^{nl}[x̄] band-wise plus the absolute low band. This goes to Y. **REDUCED (POD for ϵ).**
- **Z1 on the ball**: needs an absolute constant c_nl := sup_{‖h‖≤1}‖u^{nl}[h]·∇Ω̄ (+ coupling analogues)‖_S. It is not of size δ‖M‖.
  - Route 1: right-preconditioning (Neumann series for I − 𝔈𝔇⁻¹ on sources). The block then acts on 𝔇⁻¹g, which satisfies ∂ₓφ = 𝒜_kφ + g. So (H_ϵ) holds with ϵ‖F‖ ≤ ‖𝒜_kφ‖ + ‖g‖. This needs a parabolic regularity constant for 𝔇_k in H_β (C_reg). **OPEN.**
  - Route 2: a direct exact-kernel bound. It must use the polynomial weight, because of the low band (§3.2).
- **New objection N1 (same root).** 271's coupling constants C_{j,l} = c_J C_β R₀^{−½}(|λ_l| + 0.71/√(νR₀)) replace ∂ₓh_l by λ_l h_l. That is also an envelope-class statement. Every Z1/Z2 entry with ∂ₓ acting on an h needs Route 1 (or a C¹-in-x norm). **OPEN (flag; it affects 271/274/283 majorants equally).**

## 2. Theorem U′
### 2.1 Spaces (with the 283 weight, §3)
- Harmonics: core 𝒦 = {0, ±1, …, ±K_c}, tail 𝒯 = {|k| > K_c}. Fix(S) parity classes throughout (odd k ↔ even φ; even k incl. 0 ↔ odd φ). Negative k are carried explicitly (or by conjugate symmetry; the norms only see |k|).
- Weight W(s) := (x/R₀)^{¼}, s = x − R₀. Weights v > 0 (core weights v_𝒦 free; tail weights = tail Perron vector).
- Solution space X:
  - ‖h₀‖ := N0(h₀) (Theorem A, unweighted in s);
  - ‖h_k‖ := sup_s W(s)A_k(s), k ≠ 0 (A_k as in 271 §1.1, H_β trace units);
  - ‖h_𝒦‖_X := max_{k∈𝒦}‖h_k‖/v_k, and likewise ‖h_𝒯‖_X.
- Source space S:
  - k = 0: D_w(g₀) (195 §3 window norm), k ≠ 0: sup_s W(s)‖g_k(s)‖_{H_β};
  - ‖g_𝒦‖_S := max_{k∈𝒦}‖g_k‖/v_k (same for 𝒯).
- Trace space T: |a| := max_k ‖a_k‖_{H_β}/v_k for k ≠ 0. Also the bordered flux scalar δD with the 254 §5 normalisation.
- Operator: 𝕃 = 𝕃^{loc} − 𝔈^{nl} with 𝕃^{loc} = 𝔇 − 𝔈 (271 §1.2, frozen-x local BS, one-way). In block form
  𝕃^{loc} = [[𝕃_𝒦, −𝔈_{𝒦𝒯}], [−𝔈_{𝒯𝒦}, 𝔇_𝒯 − 𝔈_{𝒯𝒯}]].

### 2.2 Statement and proof (CLOSED as a theorem)
**Hypotheses.**
- **(U1) core solve [POD].** For every (a_𝒦, g_𝒦) ∈ T × S_𝒦 the core IVP 𝕃_𝒦h_𝒦 = g_𝒦, h_𝒦(R₀) = a_𝒦 (bordered k = 0 block included) has a unique solution with
  ‖h_𝒦‖_X ≤ Γ_core|a_𝒦| + G_core‖g_𝒦‖_S.
  Equivalent normalised form: Ĝ_core := ‖(I − 𝔇_𝒦^{−1}𝔈_{𝒦𝒦})^{−1}‖_{X_𝒦}.
- **(U2) tail diagonal [Lemma E, IND→POD].** For k ∈ 𝒯: ‖𝔇_k^{−1}(a_k, g_k)‖ ≤ ‖a_k‖ + G_W(γ_k, 0)‖g_k‖. The trace factor is 1 because sup_s W(s)e^{−γ_k s} = 1 when γ_k ≥ ¼/R₀ (= 1.25e-3; γ₁ = 4.75e-3 ✓).
- **(U3) tail majorant [IND].** ‖𝔇_𝒯^{−1}𝔈_{𝒯𝒯}‖_{X_𝒯} ≤ q_T (Collatz–Wielandt with the tail weights).
- **(U4) couplings [IND, from the majorant].**
  - ‖𝔇_𝒯^{−1}𝔈_{𝒯𝒦}h_𝒦‖_X ≤ c_in‖h_𝒦‖_X;
  - ‖𝔇_𝒦^{−1}𝔈_{𝒦𝒯}h_𝒯‖_X ≤ ĉ_out‖h_𝒯‖_X (equivalently ‖𝔈_{𝒦𝒯}h_𝒯‖_S ≤ c_out‖h_𝒯‖_X in the G_core form).
- **(U5) nonlocal BS [OPEN, §1.4].**
  - ‖𝕃_𝒦^{−1}𝔈^{nl}_{𝒦·}h‖_X ≤ n_𝒦‖h‖_X;
  - ‖𝔇_𝒯^{−1}𝔈^{nl}_{𝒯·}h‖_X ≤ n_𝒯‖h‖_X;
  - in the G_core form, n_𝒦 ≤ G_core·c_nl^𝒦.
- **(U6) small gain.** The nonnegative matrix
  𝔐 := [[n_𝒦, Ĝ_core ĉ_out + n_𝒦], [c_in + n_𝒯, q_T + n_𝒯]]
  has spectral radius r < 1. For 2×2 nonnegative matrices this holds iff n_𝒦 < 1, q_T + n_𝒯 < 1 and (1 − n_𝒦)(1 − q_T − n_𝒯) > (Ĝ_core ĉ_out + n_𝒦)(c_in + n_𝒯).

**Theorem U′.** Under (U1)–(U6), 𝕃 : X → T × S (h ↦ (trace, 𝕃h)) is boundedly invertible. Let w = (w_𝒦, w_𝒯) > 0 satisfy 𝔐w ≤ r′w with r′ < 1 (the Perron vector gives r′ = r). In ‖h‖_w := max(‖h_𝒦‖_X/w_𝒦, ‖h_𝒯‖_X/w_𝒯), the solution of 𝕃h = g, h(R₀) = a satisfies
  ‖h‖_w ≤ (1 − r′)^{−1}·max( (Γ_core|a_𝒦| + G_core‖g_𝒦‖_S)/w_𝒦 , (|a_𝒯| + G_T‖g_𝒯‖_S)/w_𝒯 ),  G_T := max_{k∈𝒯}G_W(γ_k, 0).
With c_nl = 0, (U6) reads **q_T + Ĝ_core c_in ĉ_out < 1**. This is 274's (iii) in normalised form. Γ_core appears only in the bound, because traces are data. This answers 274 R6.

Proof:
1. Let h⁰ solve the block-diagonal problem: the core with 𝕃_𝒦 (U1), the tail with 𝔇_𝒯 (U2), same data (a, g). Then ‖h⁰_𝒦‖ ≤ Γ_core|a_𝒦| + G_core‖g_𝒦‖ and ‖h⁰_𝒯‖ ≤ |a_𝒯| + G_T‖g_𝒯‖.
2. 𝕃h = g with h(R₀) = a ⇔ h = h⁰ + 𝒯h, where
   (𝒯h)_𝒦 = 𝕃_𝒦^{−1}[𝔈_{𝒦𝒯}h_𝒯 + 𝔈^{nl}_{𝒦·}h] and (𝒯h)_𝒯 = 𝔇_𝒯^{−1}[𝔈_{𝒯𝒦}h_𝒦 + 𝔈_{𝒯𝒯}h_𝒯 + 𝔈^{nl}_{𝒯·}h],
   with zero traces.
3. Bounds (with 𝕃_𝒦^{−1}𝔈_{𝒦𝒯} = (I − 𝔇_𝒦^{−1}𝔈_{𝒦𝒦})^{−1}𝔇_𝒦^{−1}𝔈_{𝒦𝒯}, by (U1)/(U4)):
   - ‖(𝒯h)_𝒦‖ ≤ n_𝒦‖h_𝒦‖ + (Ĝ_core ĉ_out + n_𝒦)‖h_𝒯‖;
   - ‖(𝒯h)_𝒯‖ ≤ (c_in + n_𝒯)‖h_𝒦‖ + (q_T + n_𝒯)‖h_𝒯‖.
   (The nonlocal terms are bounded crudely by ‖h‖ ≤ ‖h_𝒦‖ + ‖h_𝒯‖, hence n in both columns.)
4. Hence ‖𝒯h‖_w ≤ max_i (𝔐w)_i/w_i·‖h‖_w ≤ r′‖h‖_w. The Neumann series gives existence, uniqueness in X and the bound. Uniqueness holds in all of X, not only in a ball.
5. Parity: every block preserves the Fix(S) classes, so the solution lies in the class. ∎

Remark (consistency). If the core majorant contracts (q_𝒦 < 1), then Ĝ_core ≤ 1/(1 − q_𝒦), and (U6) is implied by Theorem U on the full majorant. U′ is strictly stronger only when the pod's Ĝ_core beats the majorant.

### 2.3 Theorem U′-NK: U′ ⇒ street closure (CLOSED as a theorem)
Far-field equation (271 §1.2): 𝕃h = −Y − 𝔑(h, h), h(R₀) = a, with a the ball traces. 𝔑 is the full quadratic remainder: all k-pairs, w̃·∇ω̃, and the nonlocal BS inside 𝔑.

Define:
- B_S := sup_{‖g‖_S ≤ 1}‖𝕃^{−1}(0, g)‖_w ≤ max(G_core/w_𝒦, G_T/w_𝒯)/(1 − r′);
- Y_w := ‖𝕃^{−1}(a − a_x̄, Y)‖_w (residual of x̄ plus trace defect, through Theorem U′);
- Z₂ := sup ‖𝔑(h, h′)‖_S/(‖h‖_w‖h′‖_w) (symmetric bilinear form).

**Theorem U′-NK.** Assume (U1)–(U6) and **4·B_S·Z₂·Y_w < 1**. Put ρ₋ := (1 − √(1 − 4B_SZ₂Y_w))/(2B_SZ₂). Then:
- (i) the far-field equation has a solution h with ‖h‖_w ≤ ρ₋;
- (ii) it is unique in the ball ‖h‖_w < 1/(2B_SZ₂);
- (iii) it depends Lipschitz-continuously on the traces: ‖h(a) − h(a′)‖_w ≤ Λ|a − a′|/(1 − 2B_SZ₂ρ), with Λ := max(Γ_core/w_𝒦, 1/w_𝒯)/(1 − r′), on any ball radius ρ < 1/(2B_SZ₂) containing both solutions.

Consequently the street closure items read off from h:
- N0(w̃) ≤ v₀w_𝒦ρ₋ (for 261/277's a_U);
- the k = 1 trace-to-flux map and its Lipschitz constant Λ (for E_int / η₁, 271 §5);
- Θ (242 §5) is replaced by (iii).

Proof:
- Φ(h) := 𝕃^{−1}(a, −Y − 𝔑(h, h)) = h_Y − 𝕃^{−1}(0, 𝔑(h, h)), with ‖h_Y‖_w ≤ Y_w.
- ‖Φ(h)‖ ≤ Y_w + B_SZ₂‖h‖², and 𝔑(h,h) − 𝔑(h′,h′) = 𝔑(h + h′, h − h′) gives Lip(Φ|_{B_ρ}) ≤ 2B_SZ₂ρ.
- ρ₋ is the smaller root of B_SZ₂ρ² − ρ + Y_w. At ρ₋: Φ(B_{ρ₋}) ⊂ B_{ρ₋} and 2B_SZ₂ρ₋ = 1 − √(1 − 4B_SZ₂Y_w) < 1. Banach gives (i).
- (ii): two solutions in B_ρ with ρ < 1/(2B_SZ₂) differ by a fixed point of a contraction.
- (iii): subtract the equations. The trace part is bounded by Λ (U′ with g = 0), and the 𝔑-difference by 2B_SZ₂ρ. ∎

### 2.4 Exact input list (what the pod / analysis must deliver)
| # | input | enters | norm / units | source | status |
|---|---|---|---|---|---|
| 1 | **Γ_core** = sup‖Φ_𝒦(s, t)‖ | U′ bound, Λ | X_𝒦 ← T, with W = (x/R₀)^{¼}, N0 on k = 0, block-max with v_𝒦; the k = 0 border (δD) included | pod, `propagate` | POD |
| 2 | **G_core** (or **Ĝ_core**) | (U6), B_S | S_𝒦 → X_𝒦; the k = 0 source measured in **D_w**, not sup-ℓ² | pod | POD |
| 3 | enclosed street x̄_j (a_j(s), p_j(η)), \|j\| ≤ 2K_c, and ϵ_j = sup\|∂ₓ log env\| | coefficients of 𝕃_𝒦; NL′ for Y | sup over steps | 242 march + trace242 | POD |
| 4 | w_R enclosure (c_N, ρ = √(N1/N0)) | B₀ₗ blocks, row 0 | N0 | 254 §4.4 | POD |
| 5 | q_T, c_in, ĉ_out at the chosen K_c | (U3), (U4) | X_𝒯 with the tail Perron weights | `u283.py` (model) → recompute with the measured A₁, c_J, c_N | IND |
| 6 | n_𝒦, n_𝒯 (c_nl) | (U5) | absolute, on the ball | §1.4 Route 1/2 | **OPEN** |
| 7 | Y_𝒦: street residual, one-way defect νφ_xx, c-division, u^{nl}[x̄] via NL′, u^B trace field | Y_w | S | 224, 242 R1, §1.3 | REDUCED |
| 8 | trace defect a − a_x̄ = r_NK‖γ_k‖ | Y_w | T | interior NK | POD |
| 9 | Z₂: core-row quadratic constants with true profiles (c_J of the orbit), row 0 with W | Theorem U′-NK | S ← X×X | jac.py on the trace + §3 | POD / IND |
| 10 | tail Z₂ rows | Z₂ | as 9 | `perron283.py` | IND |
| 11 | η-discretisation remainder (Hermite truncation, Gaussian η-tail) | 1, 2, 7 | — | 250 §5 / 271 §7.4 | OPEN |
| 12 | Fix(S) check on the orbit | parity in U′ step 5, Lemma P | — | POD one-liner (271 §6) | POD |
| 13 | condition γ_k ≥ ¼/R₀ (trace factor 1 in U2) | (U2) | — | analytic | CLOSED (γ₁ = 4.75e-3 ≥ 1.25e-3; γ_k ≥ γ₁) |
| 14 | 274 R5 calibration (skeleton couplings ≈ 85× small) **and** weight change e^{σs} → (x/R₀)^{¼} in `enclose_u_prime.py` (ψ_k = W e^{−κ_k s}φ_k/v_k, i.e. B_kk += (¼/x)I instead of σI) | 1, 2 | — | skeleton | **BLOCKING** (not done here) |

### 2.5 Thresholds for the pod (u283, local model, W = (x/R₀)^{¼}, c_nl = 0; IND)
Pass condition: Ĝ_core < Ĝ* := (1 − q_T)/(c_in ĉ_out). q_𝒦 is the core majorant root; for reference, the majorant alone gives Ĝ_core ≤ 1/(1 − q_𝒦) only if q_𝒦 < 1.
| scenario | A₁ | K_c = 1 | 3 | 4 | 6 | 10 | 15 | q_𝒦 |
|---|---|---|---|---|---|---|---|---|
| model-twist (c_J .15, c_N .146) | 0.3 | 2.3 | 28 | 51 | 118 | 323 | 638 | 0.70 |
| | 0.86 | q_T 1.04 ✗ | 0.80 | **1.78** | **4.8** | 14 | 29 | 2.6 |
| | 1.63 | ✗ | ✗ | ✗ | ✗ (q_T 1.14) | 0.29 | 1.0 | 7.3 |
| model c_J .21 | 0.86 | ✗ | ✗ | 0.18 | 0.89 | 3.3 | 7.1 | 4.0 |
| c_J .15, c_N 7.47 | 0.3 / 0.86 | as twist: 2.3 / ✗ | 28 / 0.80 | 51 / 1.78 | 118 / 4.8 | 323 / 14 | 638 / 29 | 3.1 / 9.8 |
| modulus (c_J 1, c_N .97) | 0.3 | ✗ (q_T ≥ 1.13 for all K_c ≤ 15) | | | | | | 10 |

Readings:
- c_N enters only row 0, which sits in the core. So **c_N = 7.47 no longer limits U′** once K_c ≥ 1: it only enlarges ĉ_out at K_c = 1–2 and q_𝒦. Its cost moves into Ĝ_core, which the pod measures. This is the structural gain of U′ over U.
- At A₁ = 0.86 (model c_J), K_c = 6–10 leaves a margin Ĝ* ≈ 5–14 against a majorant q_𝒦 ≈ 2.6–4. The pod must show the true core amplification is O(1–5), i.e. far below the majorant's (non-contracting) value.
- At A₁ = 1.63, K_c ≥ 15 is needed for model c_J 0.15. The modulus c_J = 1 fails at every K_c (the slaved street amplitudes a_k themselves blow up). So c_J of the orbit (POD) remains decisive.
- K_c here (weight ¼, local) is slightly larger than 271's tail271 table (which used "tail root ≤ ½" rather than the U′ condition).

## 3. The Z2 k = 0 row and the decay weight
### 3.1 Weight specification
On k ≠ 0 rows: ‖h_k‖_k := sup_s (x/R₀)^{α}A_k(s), with **α = ¼**. k = 0 is unweighted (N0). Gains become
  G_W(a, b; α_out, α_in) := sup_s W(s)^{α_out/α}∫₀^s e^{−a(s−t)}e^{−bt}W(t)^{−α_in/α}dt,
computed on a grid (ds = 0.5, s ≤ 6e4, exact-exponential trapezoid; `perron283.Gw`). For W ≡ 1 this is 271's G(a, b). Block by block:
- k ← l (k, l ≥ 1): G_W(γ_k, |k∓l|γ₁; α, α);
- k ← 0: G_W(γ_k, kγ₁; α, 0);
- 0 ← l: 2c_N a_l D_w(x^{½}e^{−lγ₁s}W^{−1})/D_w(x^{½}e^{−2γ₁s});
- Z2 rows k ≥ 1: G_W(γ_k, 0; α, 2α);
- Z2 row 0: 2c_N Σ_l v_l² D_w(x^{½}W^{−2})/D_w(x^{½}e^{−2γ₁s})/v₀.

### 3.2 Lemma W¼ (CLOSED, given 274's scaling)
Scaling (274 §1.2, source now named). For h_l, h_{−l} in the ball, the exact-BS velocity of a non-oscillating element is ~ ω·width = A x^{−½} (§1.2 counterexample class). The streamwise term u∂ₓω ~ A x^{−½}·|λ|A x^{−1}ν^{−½}. Hence S = ν^{½}x²q ~ x^{½}A_lA_{−l}.

- With |A_l| ≤ ‖h‖W^{−1}: |S| ≲ x^{½}(x/R₀)^{−2α}.
- D_w(S)² = sup_T∫_T^{T+1}x^{1−4α}R₀^{4α}dτ is finite **iff α ≥ ¼**. At α = ¼ it equals R₀ (constant integrand).
- Ratio to D_w(x^{½}e^{−2γ₁s}) (perron283): **1.951 (α ¼)**, 1.857 (0.3), 1.551 (0.5); α = 0.2 grows without bound (37 at τ ≤ 30); σ = 0: ∞; e^{σs} with σ = 1e-3: 1.885. ∎

Why polynomial rather than 274's e^{σs} (c2, CLOSED):
- (i) the trace field û^B ∝ e^{−|ξ|s} (Lemma NL′) and the low band of û^E decay at rate |ξ|. With e^{σs} the norm of the modes |ξ| < σ is infinite unless ω̂(R₀, ξ) vanishes there. So the exact BS is not bounded on e^{σs}-spaces.
- (ii) With W = (x/R₀)^{¼}, sup_s W e^{−|ξ|s} ≤ max(1, (1/(4e|ξ|R₀))^{¼}e^{|ξ|R₀}). This is ~ |ξ|^{−¼}, integrable at ξ = 0.
- (iii) α = ¼ is the minimal admissible weight (W¼). It has no free parameter. The trace factor is 1 (U2).

### 3.3 Recomputed numbers (`perron283.log`; model constants, IND; "local" = no NL block, since §1.2 shows 274's block is not a bound; floors scanned 0.002–0.05)
Reproduction: W ≡ 1 gives 274's σ0 column (0.500/0.428/0.332/0.103/0.075). e^{σs} with σ = 1e-3 and the NL274 block gives 274's reference column (0.417/0.355/0.277/0.085/0.063). At floor 0.02, q′ = 0.961, Z2 = 5.37 vs 274's 0.960 / 5.19 (274 used G(γ−σ, 2σ) for the Z2 rows; G_W is the exact weighted gain).

A₁* (q = 1), orbit end, R₀ 200:
| scenario | α ¼ local | α 0.3 | α ½ | α ¼ + NL274 (comparison only) |
|---|---|---|---|---|
| model c_J .15, c_N .023 | **0.481** | 0.477 | 0.461 | 0.430 |
| model c_J .15, c_N .146 | **0.410** | 0.407 | 0.391 | 0.367 |
| model c_J .21, c_N .146 | **0.319** | 0.317 | 0.305 | 0.286 |
| c_J .15, c_N 7.47 | **0.098** | 0.097 | 0.092 | 0.089 |
| modulus c_J 1, c_N .97 | **0.072** | 0.072 | 0.069 | 0.065 |

Radii room (best floor; Z2 is the row-0 value in every twist case):
| case | weight | q | q′ | Z2 | Y_max = (1−q′)²/(4Z2) |
|---|---|---|---|---|---|
| twist, A₁ 0.3 | **(x/R₀)^{¼}** | 0.695 | **0.711** | **3.93** | **5.3e-3** |
| twist, A₁ 0.3 | e^{σs}, σ 1e-3 / 5e-4 | 0.707 / 0.682 | 0.725 / 0.696 | 3.85 / 4.28 | 4.9e-3 / 5.4e-3 |
| twist, A₁ 0.3, + NL274 | (x/R₀)^{¼} | 0.813 | 0.838 | 4.46 | 1.5e-3 |
| cancel, A₁ 0.3 | (x/R₀)^{¼} | 0.568 | 0.591 | 3.45 | 1.2e-2 |
| twist, A₁ 0.2 | (x/R₀)^{¼} | 0.443 | 0.466 | 3.82 | 1.9e-2 |

Readings:
- The weight costs essentially nothing against e^{σs} (A₁* within 2 %). Unlike e^{σs}, it is compatible with the exact BS.
- 274's "Y room ~1e-4 (twist, A₁ 0.3)" came from (i) the floor 0.02 (non-optimal; 0.002–0.005 is better) and (ii) the NL274 block. **Without the (refuted) NL block the local-model room is 5.3e-3**, comparable to the one-way defect alone (νφ_xx ≈ 5.5e-3, 271 §7.2). Theorem U at A₁ 0.3 (twist) is therefore marginal, not hopeless — **in the local model**. The true nonlocal block (c_nl, OPEN) can only reduce this.
- Z2 is set by the k = 0 Reynolds row (2c_N·1.951·Σv_l²/v₀). A direct w_R enclosure (smaller c_N) improves Z2 linearly.
- "Z2 uniform in K" (274 R2) is still numerical (K = 40). The floored rows k ≤ 40 are all below row 0. **IND**; the ℓ¹-tail argument is not written.

## 4. What remains (for CLOSED)
1. c_nl (U5): Route 1 (parabolic regularity constant C_reg for 𝔇_k in H_β), or Route 2 (direct exact-kernel bound in the W-weighted norm). **OPEN.** The same goes for objection N1 (∂ₓ ↔ λ_l in every C_{j,l}).
2. The pod: the inputs of §2.4, after item 14 (calibration + weight change in the skeleton). This is **BLOCKING** for any Γ_core/Ĝ_core number.
3. ϵ for x̄ (NL′ in Y), the low band and the trace field u^B in Y: POD + REDUCED.
4. 274's scaling S ~ x^{½}A² is now tied to the exact-BS worst case (§1.2/§3.2). It still inherits N1 for the ∂ₓ factor.
5. All majorant constants remain model/IND (271 §7.7). No A₁* or Ĝ* is enclosed.

## 5. Self-check (not an independent referee)
- nl283 (2) identity: residual at quadrature level (≤ 2.3e-5) at three ξ and two x, including ξ = 0.05 where |B|/|loc| = 0.52. So the trace term is exercised.
- The U′ proof uses only (U1)–(U6) and Banach's theorem. The 2×2 radius criterion is the standard one for nonnegative 2×2 matrices.
- With n = 0 and Ĝ_core = 1/(1 − q_𝒦), U′ ⇒ Theorem U's conclusion (consistency).
- perron283 reproduces 274's printed columns exactly at W ≡ 1 and at σ = 1e-3 + NL274.
- Not checked here: K = 120 truncation for the weighted runs (274 found K = 40 ≡ 120 to 5 digits with e^{σs}); the v29 end and R₀ = 300 (run `perron283.py 0.4365432 1.3635`, `R0=300`).

## Referee (v62)
**ACCEPTED_WITH_NOTES.**
- a1: the R4 refutation is correct. νλ² = λ + ikΩ gives Re λ² = Re λ/ν < 0, so min_ξ|λ² − ξ²| = |λ|².
- a2: the counterexample is valid. With ω̂ = e^{−σs}P, the exact-to-local relative defect is |λ² − σ²|/|ξ² − σ²|. I re-derived it, and it blows up as ξ ↓ σ. The objection rests on X_v (sup_s W·A_k) imposing no phase or x-regularity, and that is true of 271 §1.1's norm. **Lemma NL (274) is REFUTED as a Z1 block.**
- a3: the NL′ integration by parts is correct (point terms 1/(λ+|ξ|) − 1/(λ−|ξ|) = −2|ξ|/(λ²−ξ²); the upper limit vanishes since Re λ < 0).
- **N1 is confirmed.** 271 l.65: C_{j,l} = c_J C_β R₀^{−½}(|λ_l| + …) puts |λ_l| in place of ∂ₓ on h_l. This is the same envelope-class assumption, and it is not valid on X_v. It affects every 271/274/283 majorant entry where ∂ₓ hits an unknown h. Entries where ∂ₓ hits the known x̄ are fine, given POD ϵ.
- Theorems U′ and U′-NK are correct as abstract statements: the 2×2 Neumann argument and the Perron-weighted norm work. Their value is conditional on the OPEN c_nl, N1 and C_reg. Route 1 (right-preconditioning) is the right fix for both NL and N1, so it should be the next analytic item.
- The ¼ weight lemma is accepted under 274's S ~ x^{½}A² scaling, which is itself IND.
