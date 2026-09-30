# 213 — E_int at odd k (k = 1); C_free tail and θ scan; C_u^W and the assembly edits; w_c and the k = 0 border rows
Parameters: ν = 2/65, R₀ = 200, Ω = 0.4365432 (v29 orbit), ε₀ = 0.155052, A = 2.19276, D = 1.3635.
Inputs: 200 §3 + Ref., 205 §4 + Ref., 207 + Ref., 201, 208 + Ref., A_ROUND4 rounds 17–24 (l.1973–2720), ASM_N57/N57V.
Scripts (scratchpad `a213/`, all < 2 min, float/mpmath, **IND**): `k1.py k θ-list` (odd-k BS functionals), `k1ref.py` (grid ×2),
`k1res.py` (deficit-coupled residual), `thscan.py N θ-list` / `thscan2.py N ny θ` (C_free head, uses a207/cfree.py), `tailbd.py`, `bn.py`
(proof-route tail bounds, both FAIL, §2.3), `zm.py` (N57V (a) with zero slice-mean), `cuw.py R` / `cuw_chk.py` (C_u^W).

## 1. Odd-k (k = 1) E_int back-reaction. Status: **REDUCED** (constants IND); **binding unless the odd-k DtN is deficit-coupled**
**Setting.** Odd k: ω_k even in y (207 §2(d)), C_k = ∫ω_k dy ≠ 0. Even-class time-harmonic model in φ = xν^{½}ω, τ = ln(x/R₀):
  φ_k(τ) = e^{λ_k s}·e^{τL}h, s = x − R₀, λ_k = (1 − √(1+4iνkΩ))/(2ν) (exact Oseen flux root), e_n even, e^{τL}e_n = (x/R₀)^{(1−n)/2}e_n.
λ₁ = −0.005858 − 0.43639i ⇒ decay length **170.7** (λ₃: 19.1). n = 0 is the flux mode: C(R₀) = R₀^{-½}∫h dη, |C(R₀)| ≤ (2√π)^{½}R₀^{-½}‖h‖_H = **0.1331‖h‖_H**.
Exact functional u(z) = Σ_{n even} a_n b_n(z), b_n = (2π)^{-1}∫dx x^{-½}e^{λs}(x/R₀)^{(1−n)/2}∫K(z−(x,√(νx)η))e_n dη (207 §1 with the phase/decay).
Three constants, per unit ‖h‖_H (z = R₀e^{iθ}; sup over the disc on the circle by subharmonicity, 207 Ref.):

| θ | 0 | 1e-3 | 1e-2 | 3e-2 | 0.1 | 0.3 | 1 |
|---|---|---|---|---|---|---|---|
| C_coh (model, coherent, n ≤ 40) | **2.109e-2** | 2.101e-2 | 1.741e-2 | 1.142e-2 | 2.63e-3 | 8.2e-4 | 2.5e-4 |
| of which \|b_0\| (flux mode) | 1.455e-2 | 1.454e-2 | 1.284e-2 | 5.36e-3 | 3.8e-4 | 1.3e-4 | 1.2e-4 |
| C_inc (any phase; per-slice CS, ‖e^{τL}‖ ≤ e^{τ/2} on even class) | **0.1098** | 0.1095 | 0.1042 | 0.0834 | 0.0499 | 0.0292 | 0.0129 |
| C_err (uniform-Oseen model error, weight min(2, κ(x))) | **0.0917** | 0.0917 | 0.0911 | 0.0876 | 0.0727 | 0.0487 | 0.0228 |
| C_res (deficit-coupled model, weight min(2, 2ε₀(1−√(R₀/x)))) | **1.89e-3** | — | — | 1.85e-3 | — | — | — |
Grid ×2 (s step 0.4 → 0.2, y ×2): C_coh 2.1088e-2 → 2.1061e-2, C_err unchanged to 1e-5. k = 3 at θ = 0: C_coh 1.06e-2, C_inc 0.0655, C_err 0.0478.

**C_err (derivation, leading order).** True minus uniform-Oseen: the convective mismatch −u_def∂ₓω ≈ ikΩ·εG(η)φ (Ref. 22 1b) is i·(real
multiplier), **skew in H**, so both propagators obey ‖φ(τ)‖ ≤ e^{τ/2}e^{Re λ s}‖h‖ and Duhamel gives
  ‖δφ(x)‖ ≤ min(2, κ(x))·e^{τ/2}e^{Re λ s}‖h‖,  κ(x) = kΩ∫_{R₀}^x ε = kΩ·2ε₀√R₀(√x − √R₀)  (sup G = 1).
κ = 2 at s ≈ 32; the phase error is O(1) over the decay length 170 (κ(R₀+170) ≈ 7): the uniform-Oseen DtN misplaces the k = 1 flux wholesale.
Neglected: v_def∂_yω, u_k·∇Ω̄ (rate ε/x, i.e. O(ε) per unit τ), ν∂ₓₓ cross terms — these are what C_res models (c_r = 1, IND).
Near contact κ ~ kΩε₀s kills the s^{-3/4} C-S singularity, so C_err is a far-field (s ~ 30–300) quantity, unlike k = 0.

**Where it enters (architecture actually used: DtN-coupled, round 24 + Ref. 24).**
- The model part (C_coh) is inside T_R (the odd-k DtN carries the exterior vorticity exactly): no smallness needed; C_coh = 0.021 only sizes
  the coupling block (cf. k = 0 C_free = 0.0326).
- The model error is a Δ_R term: η₁ ⊇ ‖T₁⁻¹‖·Lip_int·‖γ₁‖_{X̂→H}·C_·, with C_· = C_err (uniform-Oseen DtN) or C_res (deficit-coupled).
  With b₁ := ‖T₁⁻¹‖ ∈ [44, 260] (k = 0 / k = 2 values of D3; **k = 1 not measured**) and Lip_int·‖γ₁‖ unmeasured:
| odd-k DtN | C_· | η₁ contribution | verdict |
|---|---|---|---|
| uniform Oseen | 0.0917 | (4.0 – 23.8)·Lip_int‖γ₁‖ | **BINDING** unless Lip_int‖γ₁‖ ≲ 0.04 (not plausible, Ref. 23: Lip ~ O(1–27)) |
| deficit-coupled (ḡ(x) from the trace, Ref. 24 fix) | 1.9e-3 (IND model, c_r = 1) | (0.08 – 0.49)·Lip_int‖γ₁‖ | **marginal**: < 1 iff Lip_int‖γ₁‖ ≲ 2 (b₁ = 260) |
- The odd-k flux (n = 0) mode grows as (x/R₀)^{½} in φ (flux conservation), so no time weight (200 Step 2) is available: the Neumann route
  (b0 = 89) would give (0.1098 + …)·89 ≈ 9.8·Lip_int at k = 1 — three times the k = 0 value 3.05; the Neumann NO-GO is reinforced.
- **Remaining (named):** b₁ = ‖T₁⁻¹‖ (R = 200 orbit, POD with the D3 k = 2 script at k = 1); ‖γ₁‖ and Lip_int; c_r (the ε/x residual
  rates, analytic, not done); the Re λ decay of the TRUE propagator (assumed = model, IND); h ∈ H for the even class (T-a).

## 2. C_free (k = 0, odd class). Status: **IND-improved (0.0326)**; proved tail **OPEN** (both analytic routes tried fail)
### 2.1 Head, higher N (IND)
cfree grid with a dense linear η block (|η| ≤ 14, 6000 pts; resolves n ≤ 961): head(n ≤ 241) = 0.032261 (was 0.032263), **head(n ≤ 961) = 0.032459**.
|b_961| = 1.081e-4, fitted exponent on n = 643…961: **−0.849** (was −0.806 on 163…241: the decay steepens, consistent with n^{-1}log n).
Tail (n > 961, |b_n| ≤ |b_961|(n/961)^{-p}): Σ|b_n|² ≈ 1.17e-8·480.5/(2p−1) = 8.0e-6 (p = 0.849), 1.12e-5 (p = 0.75), 1.4e-5 (p = 0.70).
**C_free = √(head² + tail) = 0.03258 (p 0.85) / 0.03263 (p 0.75) / 0.03267 (p 0.70) ⇒ use 0.0327 → 0.0326 (IND)**; the fitted share of
the norm² drops from 2.6% (207) to 0.8%.
### 2.2 Finer θ scan (n ≤ 241, IND)
| θ | 0 | 5e-5 | 1e-4 | 2e-4 | 5e-4 | 1e-3 | 2e-3 | 5e-3 | 1e-2 | 2e-2 | 5e-2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| head | .032263 | .032262 | .032260 | .032253 | .032204 | .032040 | .031528 | .030185 | .027825 | .022442 | .009022 |
Monotone decreasing from θ = 0 on 11 points in [0, 0.05] (plus 207's 0.1, 0.3); |b_last| and the exponent are flat for θ ≤ 5e-3, so the
tail share is θ-independent there. **Max at the contact point θ = 0 (IND; no proof between grid points).**
### 2.3 Proved-tail attempts (both FAIL; kept as negative results)
- (P1) Pointwise Mehler: for a_n = 0 (n < N), |e^{τL}h(η)|² ≤ q^{(1−θ)(N−1)−θ}·½(π(1−q^{2θ}))^{-½}e^{−ξ²/(1+q^θ)} (q = e^{-τ}, ξ = η/√2; exact
  Mehler diagonal, checked at q → 0), with |z−z′| ≥ dist to the disc. Gives **T(N) ≈ 1.35 / 1.25 / 1.14 at N = 41 / 241 / 961**: useless.
  Reason: the heat-smoothed pointwise sup is ~τ^{-1/4} ~ s^{-1/4} at contact, and the uniform-in-z distance is parabolic (s + νη²/2),
  so T(N) ~ N^{-1/4} with a coefficient ~ 2.
- (P2) Per-mode Cramér: |e_n| ≤ c_e e^{-η²/8}, c_e = 2^{-½}·1.086435·π^{-¼} = 0.577; |z − z′|² ≥ s² + y′² after a Hardy–Littlewood rearrangement
  (valid for every z in the disc: z₁ ≤ R₀, both factors symmetric-decreasing); η-integral exact: (νx)^{-½}e^{β}K₀(β), β = s²/(16νx). So
  |b_n(z)| ≤ B_n := (c_e/2π)ν^{-½}∫ds x^{-1}(R₀/x)^{(n−1)/2}e^{β}K₀(β) — **rigorous, uniform in z** (mpmath). But B_n = 0.0217 (n = 241),
  8.3e-3 (961), 9.0e-4 (15361) ~ n^{-0.82}, i.e. **≈ 60× the true |b_n|**; Σ_{n>241}B_n² ≈ 0.09: useless.
- **Missing lemma (T-b, restated):** the true decay comes from η-oscillation of e_n against the s-coherent, log-singular kernel near
  contact (Ref. 207 note (b)). Route: split s < δ, freeze x = R₀ there (error O(δ/R₀)), Hermite coefficients of the explicit
  Q_δ(η) = ∫₀^δ R₀^{-½}K(z − (R₀+s, √(νR₀)η))ds (a log|η|-type function: |⟨Q_δ, e_n⟩| ≤ C n^{-3/4} by one integration by parts against
  the ladder operator), plus P2 for s > δ with q^{(n−1)/2} ≤ (1+δ/R₀)^{-(n−1)/2}. Not done here. For arb: head = one enclosure per n
  (oscillatory 2-D quadrature, POD-scale for n ≤ 961).

## 3. C_u^W and the assembly edits. Status: **C_u^W(R₀) ≈ 61 (IND, truncated domain)**; unbounded exterior **FALSE (new negative)**; edits MADE
### 3.1 Correction to 205 §4.1 (parity)
Vorticity flux g = −ũω₀ (Lω = ∇·g, N57V). In Fix(S): ω₀ odd, ũ₁ even, ũ₂ odd ⇒ **g₁ odd, g₂ EVEN** in y₂. So m₁ ≡ 0 and ∫g₁ = 0, but
**m₂(y₁) = ∫g₂dy₂ ≢ 0**. 205 wrote g₂ = ω₀u₁ — that is the momentum-forcing component f₂ (f = ωu^⊥), not the vorticity flux g₂ = −f₁.
N57V failure (a) (wake axis, g = (0, W⁻²), g₂ even) is therefore NOT killed by Fix(S). (Referee 205 accepted "m₂ ≡ 0"; it is wrong.)
### 3.2 V-a does not help either (IND, exact Φ)
Impose m₂ ≡ 0 anyway. Dual of the constrained sup: sup_{|g₂|≤W⁻², ∫g₂(y₁,·)=0} Φ*g₂(L,0) = ∫dy₁ min_c ∫|Φ(L−y₁,−y₂) − c|W⁻²dy₂ (weighted median).
| L | 10 | 30 | 100 | 300 | 1000 | 3000 |
|---|---|---|---|---|---|---|
| W·sup, no constraint | 6.46 | 15.7 | 35.8 | 69.8 | 137.9 | 248.9 |
| W·sup, zero slice mean | 6.41 | 14.9 | 31.1 | 56.5 | 105.6 | 185.1 (≈ 3.4√L) |
The Φ slice (width √(νs)) is narrower than the data slice (√y₁), so a zero-mean g₂ oscillating inside it keeps O(1) mass per slice.
**⇒ sup_{r≥1} W|∇ψ₀| ≤ C·(Y₀ ⊕ V-a) is FALSE in Fix(S).** (Hölder data R-a does not fix it either: the leading term is then
∫g₂(L−s, 0)ds ~ log L.) V-a is **not adopted**.
### 3.3 Truncated domain: what IS deliverable
DtN architecture: interior 1 ≤ r ≤ R₀, data supported there. N57V §1 kernel at ν = 2/65: |H(z)| ≤ 1/(2π|z|) + 0.7278e^{−ad/2}/|z| + 1.6081e^{−ad}/√|z|
(a = 16.25; the second coefficient νC_Φ = 4.573/(2π) is ν-free; the third is (2√(πν))⁻¹). C_u^W(R) := sup_{1≤|x|≤R} W(x)∫_{1≤|y|≤R}|H(x−y)|W(y)⁻²dy:
| x | (199,0) | (170,0) | (120,0) | (60,0) | (20,0) | (199, θ=π) | (199, θ=0.1) |
|---|---|---|---|---|---|---|---|
| pot / ν∇Φ / Φ | 3.0 / 3.1 / 54.9 | 3.9 / 3.0 / 49.7 | 4.3 / 3.0 / 40.2 | 4.3 / 2.8 / 25.7 | 3.8 / 2.4 / 11.8 | 20.5 / 0 / 0 | 3.8 / 1.2 / 14.1 |
| total | **60.9** | 56.6 | 47.4 | 32.8 | 17.9 | 20.5 | 19.1 |
56-point x-grid (r ∈ {1.5…199}, 8 angles); fine-grid check at (200, 0): 60.85. **C_u^W(200) ≈ 61 per unit sup W²|g|** (IND: whole-plane
kernel, cylinder/Γ correction of N57 §5 not included, grid sup). Growth ≈ 3.9√R + 6 (Φ part). Compare weight-1 C_u = 26.69.
Consequences: ASM L1 (j = 0, k = 0 monomial) **REDUCED** on r ≤ R₀: W²|ω₀||∇ψ₀| ≤ e·a₀^W (factor 1). T_W (ring trace) can be read from
a₀^W directly (no ×14.16). Group A's a(η) envelope on H₊ is Theorem A's own row, not a Y₀-inverse output: unaffected.
### 3.4 Edits made (backups `*.bak_v51` beside each file)
| file | edit |
|---|---|
| ASM_THEOREM.md §10.2-R1 (after l.401) | new sub-bullet: a₀^W on r ≤ R₀, L1 REDUCED conditional on C_u^W ≈ 61; unbounded-exterior FALSE incl. parity correction and the 3.4√L zero-mean result |
| ASM_THEOREM.md §12, first bullet | "a₀ … weight 1" → "… **and** a₀^W = sup_{1≤r≤R₀} W\|∇ψ₀\| (C_u^W ≈ 61 IND; V-a NOT adopted)" |
| ASM_THEOREM.md §12, second bullet | adds the pair (e, a₀^W) to the monomial list; L1 ≤ e·a₀^W on r ≤ R₀ |
| ASM_R1ADOPT.md §1 a₀ line | companion row a₀^W, C_u^W(200) ≈ 61; V-a not adopted; Y5₀ stays weight 1 |
| ASM_R1ADOPT.md table Z2 | + "a₀^W: C_u^W ≈ 61 (IND)" |
| ASM_R1ADOPT.md table L1 | OPEN, BLOCKING → **REDUCED on r ≤ R₀** (conditional on C_u^W, DtN architecture); OPEN on unbounded r ≥ 1 |
| ASM_R1ADOPT.md table L6 | "excluding L1" → L1 included on r ≤ R₀ (factor 1), conditional |
| ASM_N57V.md | new §4′: parity correction (g₂ even, m₂ ≢ 0), V-a insufficient (table 3.2), truncated-domain C_u^W = 60.9; **V-a NOT ADOPTED** (205 asked "mark V-a ADOPTED": not done, it does not work) |
| ASM_WD3.md l.4 | k = 0 rows uncapped (e, a₀^W), k ≠ 0 Ŵ; conversion lemma 6.47 (line) / 14.16 (ring) |
| D3_EXTERIOR.md l.15 | k = 0 norm + sup_{r≤R₀} W\|∇ψ₀\| |
| re65/asm_nk_inputs_real.json | X string updated (k = 0 uncapped e, a0W truncated, Fix(S)); keys `C_uW` ("MISSING (IND 60.9 …)"), `line_conv` 6.47, `ring_conv` 14.16; JSON validated |
| re65/asm_wd3_consts.py | appended the two sups; run gives 6.47467 / 14.15980 |
02_LEAF_LEDGER.md not edited (rules). New leaves for it: C_u^W (arb/cylinder version), the parity correction to 205 §4.1, "V-a rejected".

## 4. I2 border weight w_c and the k = 0 border-row constants. Status: **DECIDED (w_c = κ_b/N_in)**; constants **REDUCED/IND** (orbit inputs)
**Decision:** w_c := κ_b/N_in (208 §4 optimum; ≈ 21.9 at κ_b = 219, N_in ≈ 10). Then ‖X̂₀‖_{Y0→X} ≤ max(N_in, κ_b/w_c) = **N_in**, and every
Y0-row constant M_Y + w_c·M_c becomes, in X units, **N_in·C_Y·M + κ_b·M_c** (w_c cancels). Row c-constants: direct c-row where better.
| row | Y0 bound (‖f‖_{Y0} ≤ …) | X-level constant (formula) | planning value (C_Y 11.8, N_in 10, κ_b 219) |
|---|---|---|---|
| R1 cross ũ⊗v (Stein–Weiss, 208 §4) | (2√I_W·C_Y + 6.20·w_c)‖v‖_W | 2√I_W·N_in·C_Y + 6.20·κ_b | 1644 + 1358 = **3.0e3**·‖v‖_W |
| R2 H5, v⊗w + w⊗v (w = k ≠ 0 harmonics; 201) | (C_Y + 0.50463·w_c)·2S_w·a | 2S_w(N_in·C_Y + 0.50463·κ_b)·a | (118 + 110.5)·1.74·a = **398·a** (S_w = 0.87) |
| R3 H8, v⊗v (L⁴, 208 §1) | C_Y·(31.10a(X+a/4) + 26.19a²) + 0.450·w_c·a² | N_in·C_Y·(31.10a(X+a/4)+26.19a²) + 0.450·κ_b·a² | T_v = 0: 198.1·118·X² + 394X² = **2.38e4·X²** |
a = ‖r^{-½}v‖ ≤ 2X + T_v, T_v ≤ 0.5588‖v‖_W. c-rows: R1 direct 6.20 = (√2/π)·2S·3.0629 (208); R2 via 201 (0.50463·2S_w = 1.009S_w beats the direct
(√2/π)·2·√(π/2)S_w = 1.128S_w); **R3 direct (NEW):** |c(v⊗v)| ≤ (1/2π)·2√2∫r^{-3}|v|² ≤ (√2/π)a² = 0.450a² (vs 0.50463·‖g‖₄² ≤ 100X²; ×55 better).
The border itself costs nothing extra: its output v_b is already in the κ_b term.
**Inputs from the R = 200 orbit (all IND or MISSING now):** N_in (Y0 → X inverse, H1/H3), κ_b and p_b (⇒ C_Y = 4.83 + 0.50463p_b) on the FINAL x̄,
I_W(ũ, 200) (splice on [100, 200]; 2√I_W = 13.93), S (6.20 row; 2.2485 grid, r ≤ 100), S_w on [100, 200] (0.87 is r ≤ 100). Orbit-free:
0.50463, 4.83, 31.10/26.19, 0.450, 0.5588, the (√2/π) c-kernel.
Note R3 is dominated by N_in·C_Y·198.1 (the c-row is 1.7%): w_c cannot help Z2_00; only N_in, C_Y or the L⁴ constant can.

## Summary
| item | status | key numbers |
|---|---|---|
| 1 odd-k E_int (k = 1) | REDUCED (IND) | λ₁ decay 170.7; flux ≤ 0.133‖h‖; C_coh 0.0211 (inside the DtN); model error C_err **0.092** (uniform-Oseen DtN) ⇒ η₁ ⊇ (4–24)·Lip‖γ₁‖: **BINDING**; deficit-coupled C_res ≈ 1.9e-3 ⇒ (0.08–0.49)·Lip‖γ₁‖: marginal; b₁ unmeasured; Neumann k = 1 ≈ 9.8·Lip_int |
| 2 C_free | IND-improved; proved tail OPEN | head(n ≤ 961) 0.032459, exponent −0.849; **C_free 0.0326 (0.03258–0.03267)**; θ-scan max at θ = 0 (11 pts); Mehler (T ≈ 1.25) and Cramér (B_n ≈ 60× true) tail routes FAIL; missing lemma stated |
| 3 C_u^W + edits | C_u^W ≈ **61** (r ≤ R₀, IND); unbounded exterior FALSE; edits MADE | 205's m₂ ≡ 0 is a parity slip (g₂ even); zero-mean data still 3.4√L; L1 REDUCED on r ≤ R₀; 13 edits in 7 files, backups .bak_v51 |
| 4 w_c | DECIDED; constants REDUCED/IND | w_c = κ_b/N_in; X-constants N_in·C_Y·M + κ_b·M_c: R1 3.0e3‖v‖_W, R2 398a, R3 2.38e4X² (new direct c-row 0.450a²) |

## Referee 213
Reruns: λ₁ = −0.0058584 − 0.4363858i (decay 170.69), λ₃ decay 19.10; (2√π)^{½}R₀^{-½} = 0.13313; k1.py 1 0: C_coh 2.1088e-2, |b₀| 1.4554e-2, C_inc 0.10979, C_err 9.1667e-2; zm.py: 6.41…185.1 (185.1/√3000 = 3.38); cuw_chk.py: 60.85 (split 2.89/3.06/54.90); asm_wd3_consts.py: 6.4747 / 14.1598; JSON parses. All match.
| item | verdict | notes |
|---|---|---|
| 1 k = 1 E_int | ACCEPTED_WITH_NOTES | Skew argument valid (i·real multiplier is skew in any weighted L²). η₁ arithmetic checked (44–260 × 0.0917 = 4.0–23.8; ×1.89e-3 = 0.08–0.49; Neumann 0.1098·89 = 9.8). "BINDING"/"marginal" are conditional: b₁, Lip_int‖γ₁‖ unmeasured and C_res uses c_r = 1 with no derivation, so the deficit-coupled verdict is a model estimate, not a bound. |
| 2 C_free | ACCEPTED_WITH_NOTES | Tail arithmetic checked (even-n sum, 480.5/(2p−1)). **Objection:** "use 0.0327 → 0.0326" rounds DOWN below the p = 0.70 value 0.03267; the conservative IND value is 0.0327. θ-max at 0 is grid evidence only. Failed tail routes correctly recorded as negative. |
| 3.1 parity | ACCEPTED | ω₀ odd, ũ₂ odd ⇒ g₂ = −ũ₂ω₀ even; 205's m₂ ≡ 0 confused f₂ with g₂. Referee 205's acceptance withdrawn. |
| 3.2 V-a | ACCEPTED | Zero-mean sup ≈ 3.4√L reproduced; unbounded-exterior a₀^W FALSE (IND, but the growth is structural). |
| 3.3 C_u^W ≈ 61 | ACCEPTED_WITH_NOTES | IND: whole-plane kernel, no cylinder correction, 56-point sup, geometric/linear quadrature. Needs arb + N57 §5 correction before any row uses it; L1 REDUCED is correctly conditional. |
| 3.4 edits | ACCEPTED_WITH_NOTES | Diffed all 7 files against .bak_v51: every edit matches the table, nothing extra. Other .bak_v51 files (tstep65.py, 105_PARAMETRIX.md) are other work (tstep v5.2, doc 214), not 213's. Minor: the JSON X string still opens with "W_hat throughout" before the k = 0 override, and writes a0W as W\|u₀−e₁\| where the docs write W\|∇ψ₀\|; harmless but should be made uniform. C_uW correctly stored as MISSING. |
| 4 w_c | ACCEPTED | w_c = κ_b/N_in ⇒ ‖X̂₀‖ = N_in; R1 3.0e3, R2 398a, R3 2.38e4X², direct c-row √2/π = 0.450 all re-derived. All orbit inputs IND/MISSING. |
Final statuses: 1 REDUCED (IND; binding under uniform-Oseen DtN, conditional); 2 C_free 0.0327 IND, proved tail OPEN; 3 parity correction CONFIRMED, V-a rejected, C_u^W ≈ 61 IND, L1 REDUCED on r ≤ R₀ (conditional), edits verified; 4 DECIDED, constants REDUCED/IND.
