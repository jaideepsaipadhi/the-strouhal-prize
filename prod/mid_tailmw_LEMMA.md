# mid-tail-mweight (prefix mid_tailmw_): the |m|>24 tail in the Lemma HG weight
Pure math. The only evaluation is mid_tailmw_consts.py (float mpmath, <1 s). No MORNING_RUNS entry.
Setting as in mid_cylcorrgrad_LEMMA: ν=0.04, a=12.5, R=25, x=aR=312.5, c₈=1−1/(8x), B=11.624, p=|m|+½.
α convention (mid_extdebyenorm §1): ω_c(R,θ)=E_z(θ)Σα_m e^{imθ}, E_z=e^{x(cosθ−1)}.

## 1. The exact weight, for all m (corrects "≈12.2+1.08|m|")
In Lemma HG, (T5) is used only through q_m(x)−1 < σ_m(x) := (p+√(p²+x²))/x − 1, and σ_m is decreasing in x
(d/dx[(p+√(p²+x²))/x] = [x²/√(p²+x²) − p − √(p²+x²)]/x² < 0). So Lemma HG holds with the sharper weight
  w_m := (1+1/R)·x·σ_m/c₈ + B(1+σ_m).                                                     [PROVED given Segura, as HG]
Since √(p²+x²) ≤ x + min(p²/2x, p), σ_m ≤ p/x + min(p²/2x², p/x) ≤ 2p/x. Hence
  w_m ≤ 11.624 + 1.0776·p + 1.0776·min(p²/(2x), p)   and   w_m ≤ 11.624 + 2.1552·p     (all m).
Values: w₀=12.163, w₂₄=39.059. **The linear form 12.2+1.08|m| is NOT a majorant: it fails from m=5 on** (quadratic term),
and for |m|≫x the true slope is 2.155, not 1.08. Use w_m (or the 2.1552 majorant) everywhere.

## 2. Conversion constants: Σ_{|m|>24} w_m|α_m| ≤ C·‖α_tail‖_T   [PROVED; numbers float]
(C1) T = Σ(1+|m|)|α_m|: C = sup_{|m|≥25} w_m/(1+|m|) ≤ 2.1552 + (11.624−1.0776)/26 = **2.561** (rigorous from §1); float sup 2.1553 (the m→∞ limit).
(C2) T = ‖∂_θ² f_tail‖_{L²(dθ/2π)} = (Σ m⁴|α_m|²)^{1/2}, where f := Σα_m e^{imθ}: Cauchy–Schwarz gives
     C = (Σ_{|m|≥25} w_m²/m⁴)^{1/2} ≤ **0.426** (float sum to 2·10⁴ + majorant tail). Rigorous crude: 2.561·(2Σ_{m≥25}(1+m)²/m⁴)^{1/2} ≤ 2.561·1.04·(2/24)^{1/2} ≤ 0.769.
(C3) T = Σ|μ_m||α_m|, μ_m = exterior DtN symbol of the conjugated field, μ_m = −a(q_m − m/x). Using the Segura LOWER bound
     q_m > (m+√(m²+x²))/x [CITED, same paper as T5], |μ_m| ≥ √(m²+x²)/R, so C = sup R·w_m/√(m²+x²) ≤ **53.9** (limit R·2.1552).
     At m=25 the ratio is only 3.21; the sup is reached as m→∞.
(C4) T = Σρ_θ^{|m|}|α_m|: C = sup_{m≥25} w_mρ_θ^{−m} = 50.65 (ρ_θ=1.01), 11.88 (1.05), 3.71 (1.1).
     But mid_extdebyenorm N1: E_z costs e^{x(ρ_θ+1/ρ_θ−2)/2} on angular-weighted rows, so only ρ_θ≤1.01 is usable; (C4) gives nothing better than (C1).

## 3. Which existing bound controls Σ|m||α_m|?  NONE.  [finding]
- The α tail |m|>24 is called "the exact tail block" (mid_extdebyenorm I1, mid_cylcorr25) but no norm or inverse is ever defined for it.
- The forward/ASM tail (ASM_THEOREM §2.2 line 70, N5.4; FFT_TAIL §2) is L²/H¹ in velocity, i.e. ω ∈ L². Its trace on r=R is not even
  defined, and any T in §2 needs the angular trace of ω̃ in H^{3/2+ε} (C1/C3: ℓ¹ with |m|, i.e. Wiener-A¹) or H² (C2). Gap: ≥1.5 derivatives.
- Physical ω on r=R cannot supply it either: f = e^{x(1−cosθ)}ω(R,θ), and multiplication by e^{−x cosθ} has Wiener norm e^{x}, so
  ‖f‖ ≤ e^{2x}‖ω(R,·)‖ (= e^{625}); mid_gcyl Lemma 1 shows this is sharp in kind. Any T must be measured on the CONJUGATED trace
  ω̃ := e^{a(R−x₁)}ω, for which α_m are exactly the Fourier coefficients of ω̃(R,·) and ∂_rω̃_m(R)=μ̂_mα_m is diagonal.
- Positive structural fact: in the NK set-up x̄ has α_m=0 for |m|>24, so the weighted tail enters only through the α-tail rows of A
  (Z-bounds), i.e. it is a column/row norm of A_tail into ℓ¹_w, not a residual term.

## 4. Missing leaf (to be added to ASM_THEOREM N5.4, under the α-tail block)
  (L-αw) The α-tail block X_α,tail := {(α_m)_{|m|>24}} carries the norm Σ_{|m|>24} w_m|α_m| (w_m of §1; for |m|≥25, 1.0776(1+|m|) ≤ w_m ≤ 2.561(1+|m|),
  so this is equivalent to the norm Σ(1+|m|)|α_m|), and the tail approximate inverse A_tail maps the tail rows into it
  with an explicit bound ‖A_tail‖_{Y_tail→ℓ¹_w}. Sufficient route: pose the |m|>24 matching rows in the conjugated variable,
  where they are diagonal (α_m = ω̃_m(R), μ̂_mα_m = ∂_rω̃_m(R)); then by (C3) it suffices that Y_tail controls Σ_{|m|>24}|∂_rω̃_m(R)|
  (a Wiener-type trace norm of the conjugated interior tail), with constant 53.9. With the present H¹ tail this is FALSE; the
  interior tail norm must be upgraded in the conjugated annulus variable (H^{3/2+ε} angular trace), or an angular-ℓ¹ tail norm adopted.
Status: MISSING (design + proof). Not closable by computation.

## Status
| piece | status |
|---|---|
| exact weight w_m, majorants 11.624+2.1552p; linear 12.2+1.08|m| refuted for m≥5 | PROVED (given Segura) |
| C1 2.561 rig./2.155 float; C2 0.426 float/0.769 rig.; C3 53.9 (Segura lower bound cited); C4 table | PROVED; float numbers |
| a forward/ASM bound controlling Σ|m||α_m| | NONE EXISTS; leaf (L-αw) MISSING |
| physical-trace route | REFUTED (e^{2x}) |
