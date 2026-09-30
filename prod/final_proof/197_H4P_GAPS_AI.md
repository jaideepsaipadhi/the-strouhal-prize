# 197 — H4′ gaps closed; Theorem-A condition (A-i): the tail lemma written out at Re = 65

## 1. H4′ Gap 1 — extension of ∇v across the wall r = 1
Inversion reflection Φ(x) = x/|x|² (conformal, fixes |x| = 1): Eg := g on |x| ≥ 1, g∘Φ on |x| < 1. Continuous across |x| = 1 ⇒ Eg ∈ H¹(R²).
‖g∘Φ‖²_{L²(|x|<1)} = ∫_{|y|>1}|g|²|y|^{-4}dy ≤ ‖g‖²; Dirichlet energy is conformally invariant ⇒ ‖∇(g∘Φ)‖_{L²(|x|<1)} = ‖∇g‖.
So ‖Eg‖² ≤ 2‖g‖², ‖∇Eg‖² = 2‖∇g‖², and Ladyzhenskaya gives **‖g‖²_{L⁴(r>1)} ≤ √2‖g‖‖∇g‖** for any g ∈ H¹ (no trace condition) —
×2 against the zero-trace form 2^{-1/2}. Applied to g = r^{1/2}∇v: ‖r^{1/2}∇v‖₄² ≤ √2‖r^{1/2}∇v‖(‖r^{1/2}∇²v‖ + ½‖∇v‖).
Per-pair constant (with ‖v‖_{H4′} ≤ N): (a) 0.884 (unchanged, zero-trace); (b) two terms ‖r^{1/2}∇v‖₄‖r^{1/2}w‖₄ ≤
[√2·1.5N²]^{1/2}[2^{-1/2}·1.5N²]^{1/2} = 1.5N² each ⇒ 3.0. **C_L ≤ 3.88 per pair. Gap 1 CLOSED.**

## 2. H4′ Gap 2 — the mean-flow terms
Classify the k = 0 data coming from ū⊗v + v⊗ū (ū = x̄'s velocity, v = perturbation):
- ū₀ = e₁ + w̄₀: the e₁ part is the linear Oseen operator itself (not data); w̄₀⊗v₀ (k=0×k=0) lives in the inner bounded region (standard)
  and in group A's norm beyond R₀ — not H4′'s business.
- **ū_j⊗v_{−j}, j ≠ 0** (x̄'s harmonics × perturbation harmonics): ‖r^{1/2}ū_j⊗v‖ ≤ ‖ū_j‖∞‖r^{1/2}v‖;
  ‖r∇(ū_j⊗v)‖ ≤ sup(r^{1/2}|∇ū_j|)‖r^{1/2}v‖ + sup(r^{1/2}|ū_j|)‖r^{1/2}∇v‖. Needed: the fixed weighted sups of x̄'s harmonics.
  Measured on the M=160-class mean data (db_orbit N192, r ≤ 100, IND): **sup r^{1/2}|u₁| = 0.839 (at r ≈ 30, decaying beyond:
  0.69 / 0.41 at r = 60 / 90), sup r^{1/2}|ω₁| = 0.887** (proxy for |∇u₁|); higher harmonics smaller (ratio ≈ 0.27/harmonic).
  Beyond r = 100: the R = 200 orbit (k = 1 decays like e^{−κ₁x}x^{-1/2} in the wake ⇒ r^{1/2}|u₁| → decreasing; to be confirmed there).
**Gap 2 CLOSED in structure; constants IND (float, r ≤ 100).**

## 3. Theorem A, condition (A-i): Γ₁ via the tail lemma — written out at Re = 65
Referee 16 accepted Γ₁ (= the second-level estimate that needs the k1 tail to be small to kill the skew term) conditional on writing
the tail lemma **on the unrepaired physical vorticity ω₁ of the k1 component** (local equation), with corrected constants. Written here:
**Equation.** U₀·∇ω₁ + v₁·∇ω₀ − ν∆ω₁ = S (Gaussian sources), with v₁ the Biot–Savart velocity of ω₁ (bounded by the X rows).
**Barrier.** Ψ = M(τ)e^{−βd}, d = r − x₁, β = 13 < 1/(2ν) = 16.25 (Re = 65). Exact identity (referee 13/16):
(∂₁ − ν∆)e^{−βd} = e^{−βd}(β/r)[d(1 − 2νβ) + ν] > 0 everywhere (1 − 2νβ = 0.200). In the wake d ≈ νη²/2 ⇒ βd = (βν/2)η² = 0.200η²
(same Gaussian rate as referee 16's β = 10 at ν = 0.04).
**Margin (per unit similarity time, x ≈ r in the wake):** β[d(1 − 2νβ) + ν] = βν[(1−2νβ)η²/2 + 1] = 0.4(0.1η² + 1) = **0.04η² + 0.4 ≥ 1.60 at η_b = 5.48.**
**Competing terms (Re = 65, D = 1.3635, A = D/√(4πν) = 2.193, R₀ = 200):**
- deficit transport β A √ν η e^{−η²/4} = 13·2.193·0.1754·η e^{−η²/4} = 5.00·η e^{−η²/4} → **0.015** at η_b;
- M[f₀]k1 coefficients e^{−τ₀/2}(sup f₀ + sup f₀′ + C_τ) = 0.0707·(1.715 + 1.844 + 1.8) = **0.379** (referee-16 worst case incl. u_c);
- p ≤ 1.6 scaling cost (f = √x u): absorbed (referee 16).
⇒ **net margin m ≥ 1.60 − 0.394 = 1.21** (referee 16 had 0.37 using the L_φ-Gaussian margin; the physical margin is larger).
**M(τ) ODE.** M′ ≤ −mM + c_S‖S_BS(τ)‖ (only the Biot–Savart v₁·∇ω₀ term needs window-L²): factor ((1−e^{−2m})/(2m))^{1/2}/(1−e^{−m})
= **0.88** at m = 1.21 (2.72 at m = 0.37).
**Boundary and initial data.** On |η| = η_b: M ≥ e^{0.2·30}·C_mv·(first level) = 403·9.3·(first level); initial data Gaussian (dominated).
**Skew kill.** In the Round-7 weight, 31.6 ≤ |η| ≲ 70: integrand ≤ e^{−0.4η² + η_c²/4 + a(η−η_c)} ≤ e^{−150} (prefactor M² ~ e^{16}); off-wake
e^{−βd} ~ e^{−13|y|} against the weight e^{5.6|y|}: decays. Negligible.
**Conclusion (A-i):** the tail lemma holds at Re = 65 with net margin 1.21 and M-factor 0.88; hence the second-level estimate behind
Γ₁ is justified, and Γ₁ takes the value computed by the r8c chain at Re = 65, D = 1.3635: **Γ₁ = 2.4103 (arb, 195)**. The Biot–Savart
loop bound (≤ 0.80 at Re = 50 constants) follows by the same argument; its Re = 65 value is a formula evaluation (to redo in arb).
**(A-i) CLOSED as written (IND arithmetic on the margins; the r8c constants are arb).**

**Caveat carried forward (from referee 17, unchanged by this round):** the k = 0 X rows must use the UNCAPPED weight W (sup W|ω| + sup W|u|);
with the capped Ŵ group A does not close. And E_int ≲ 23.6·Lip_int (the interior back-reaction) remains the likely binding item of the whole
scheme — these belong to (A-ii)/(A-iii), not (A-i).

## Referee 197 (supersedes the text above where they conflict)
- §1 ACCEPT (minor): inversion reflection L² bound, componentwise conformal invariance, H¹ across |x| = 1, √2 constant all correct;
  C_L = 0.884 + 3.0 = **3.884 → state ≤ 3.89**. **Gap 1 CLOSED.**
- §2 AMEND: classification correct (e₁ = operator; k=0 data ū₀⊗v₀ + Σ_j ū_j⊗v_{−j}). **ω₁ is NOT a proxy for ∇u₁** (the potential part of u₁
  contributes to ∇u₁, not to ω₁) — measure sup r^{1/2}|∇u₁| directly (cheap). Coverage r ≤ 100 vs R₀ = 200 → **Gap 2 OPEN** (structure fine).
- **§3 REJECTED as CLOSED.** Re-derivations check (1−2νβ = 0.200, βν = 0.4, margin 1.601 at η_b, transport 0.0150, M-factor 0.874/2.72).
  **But the physical margin exceeds the L_φ margin by exactly p = 1 (the similarity-rescaling cost), and the competing terms are in
  similarity normalisation, so the barrier must pay x^{−p}:** p = 1 (φ = xν^{1/2}ω) ⇒ m = 1.60 − 1 − 0.394 = **0.21**, M-factor ≈ **4.8**;
  p = ½ (f) ⇒ m ≈ 0.71, M-factor ≈ 1.44. 1.21 / 0.88 withdrawn. Constants carried from ν = 0.04 must be recomputed at Re = 65:
  1.715 / 1.844 / 1.8 (f₀ incl. u_c, C_τ), C_mv = 9.3, η_b, the Round-7 weight parameters (η_c, a) in the e^{−150} skew check, the
  off-wake rate 5.6. State which M-factor/margin the r8c chain's Γ₁ = 2.4103 uses. BS loop "to redo". **(A-i): OPEN — structure accepted,
  constants pending.** (Margin still positive for either p, so the lemma is expected to survive with a larger M-factor.)
