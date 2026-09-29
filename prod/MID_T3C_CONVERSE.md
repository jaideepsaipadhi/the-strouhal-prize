# MID_T3C_CONVERSE: the converse (uniqueness) of T3 for infinitely many harmonics (middle team, item mid-t3-converse-infinite, prefix mid_t3c_)

This is pure mathematics. Nothing was run and there is no MORNING_RUNS entry, because no computation is needed.
Tags: [PROVED] means a complete proof is given here. [CITED] means a standard theorem, with a reference.
Notation follows MID_DTN_TRANSFER.md (MDT):
- ν = 0.04, Ω > 0, D = {r > 1}, D_R = {1 < r < R}, E_R = {r > R}, Γ_R = {r = R}.
- R ≥ 4. On E_R, U_R = e₁.
- Ev is the glued field: v on D_R, and w_k := w_{v_k|Γ} (MDT Thm 1.3) on E_R.

## 0. Statement

Let X_Q^R := { v = Σ_{|k|≥k₀} v_k e^{ikΩt} : v_k ∈ V_R ∩ H²(D_R), ‖v‖²_R := Σ_k (k²Ω²‖v_k‖² + ‖v_k‖²_{H²(D_R)}) < ∞ }.
This is the D_R-analogue of X_Q, the strong class for (TP), and it is the class the forward team's spectral v lives in.

**Theorem [PROVED, modulo the CITED Stokes regularity facts R1 and R2].** Suppose v ∈ X_Q^R solves (TP) with f ∈ Y_Q, where f(t) is supported in D̄_R. Then:
1. Ev ∈ X_Q.
2. Hence (MDT §4(b)) Ev = 𝒟_R⁻¹ f, and v = (𝒟_R⁻¹ f)|_{D_R}.
3. (TP) therefore has at most one solution in X_Q^R, for **any** number of harmonics. This closes MDT §4 remark 3 ("general class OPEN").

**Quantitative bound.** Let K_E be the reflection constant of Lemma 2, which depends only on R. Then

    Σ_{|k|Ω≥1/ν} k²Ω²‖w_k‖²_{L²(E_R)} ≤ 100 K_E² Σ_k ( k²Ω²‖v_k‖² + ν|k|Ω‖v_k‖²_{H¹} ) ≤ 100 K_E²(1+ν)‖v‖²_R.

**Boundary-value form (the time regularity asked for).** The requirement on the trace g = v|_{Γ_R} is the parabolic trace class

    g ∈ H^{3/4}_per(L²(Γ_R)) ∩ L²_per(H^{3/2}(Γ_R))   (zero flux),

that is, Σ_k (|k|^{3/2}‖g_k‖²_{L²(Γ)} + ‖g_k‖²_{H^{3/2}(Γ)}) < ∞. Two facts connect this to the theorem:
- Every v ∈ X_Q^R has a trace in this class. This is proved in §3 and needs only the multiplicative trace inequality.
- Every g in this class gives Ev ∈ X_Q on E_R. This is CITED: the Lions–Magenes anisotropic lifting, followed by Lemma 2 and Lemma 1.

The mechanism: X_Q gives ∂_t ∈ L², but MDT Thm 1.3 loses a factor c_k⁻¹ = O(|k|). The fix is a **k-uniform parabolic energy estimate** (Lemma 1) together with a **k-independent divergence-free lifting built from v itself** (Lemma 2). Lemma 1 costs only |k|Ω‖G‖² + ν‖∇G‖².

## 1. Lemma 1 (k-uniform exterior estimate) [PROVED]

Let |k|Ω ≥ 1/ν (|k| ≥ 65.4 at Ω = 0.3825). Let G ∈ H¹(E_R) be divergence-free with G|_Γ = g, and let w be the MDT Thm 1.3 solution. Then

    E(w) := ν‖∇w‖² + |k|Ω‖w‖² ≤ 66|k|Ω‖G‖² + 98ν‖∇G‖².

*Proof.* Write z = w − G ∈ V_E, X = ‖∇z‖, Y = ‖z‖.
- Re a_k(z,z) = νX² (MDT L1.1).
- |Im a_k(z,z)| ≥ |k|ΩY² − XY.
- So Re a + |Im a| ≥ νX²/2 + |k|ΩY² − Y²/(2ν) ≥ E(z)/2, using 1/ν ≤ |k|Ω.
- The left side is ≤ 2|a_k(z,z)| = 2|a_k(G,z)| ≤ 2(αY + νβX), with α = |k|Ω‖G‖ + ‖∂₁G‖ and β = ‖∇G‖.

Young's inequality gives 4αY ≤ |k|ΩY²/2 + 8α²/(|k|Ω) and 4νβX ≤ νX²/2 + 8νβ². Hence E(z) ≤ 16α²/(|k|Ω) + 16νβ² ≤ 32|k|Ω‖G‖² + 48ν‖∇G‖², where 1/(|k|Ω) ≤ ν is used again. Finally E(w) ≤ 2E(z) + 2E(G). ∎

(For the finitely many k₀ ≤ |k| < 1/(νΩ), MDT Thm 1.3 gives a finite bound for each k. They do not affect summability.)

## 2. Lemma 2 (divergence-free lifting from v, k-independent) [PROVED]

Let A⁻ = {R−1 < r < R}. Since v_k is divergence-free with v_k = 0 on Γ_w, it has zero flux, so v_k = ∇^⊥ψ_k with ψ_k single-valued. Normalize ∫_{A⁻} ψ_k = 0; by Poincaré, ‖ψ_k‖_{H^{m+1}(A⁻)} ≤ C_P‖v_k‖_{H^m(A⁻)} for m = 0, 1, 2.

Let s = r − R and let ψ^E(R+s, θ) = Σ_{j=1}^3 a_j ψ(R − js, θ) be the Hestenes reflection, with Σ_j a_j(−j)^m = 1 for m = 0, 1, 2 (so a = (6, −8, 3)). It is C² across Γ_R and bounded H^m(A⁻) → H^m(0 < s < 1/3) for m ≤ 3.

Set G_k := ∇^⊥(η ψ^E_k), where η(s) = 1 near 0 and η is supported in s < 1/3. Then:
- G_k is divergence-free, lies in H², and is supported in R < r < R + 1/3.
- G_k|_Γ = ∇^⊥ψ_k|_Γ = g_k, because ψ and ∂_rψ match.
- ‖G_k‖ ≤ K_E‖v_k‖_{L²(D_R)} and ‖∇G_k‖ ≤ K_E‖v_k‖_{H¹(D_R)}, where K_E depends on R and η only, **not on k**. ∎

**Corollary.** Lemma 1 with G = G_k gives E(w_k) ≤ 98K_E²(|k|Ω‖v_k‖² + ν‖v_k‖²_{H¹}). Multiplying by |k|Ω and using |k|‖v_k‖²_{H¹} ≤ |k|‖v_k‖‖v_k‖_{H²} ≤ ½(k²‖v_k‖² + ‖v_k‖²_{H²}) gives the quantitative bound in §0. So:
- Ev ∈ H¹_per(L²(D)), and also ∈ L²(H¹);
- on E_R, Σ_k ν|k|Ω‖∇w_k‖² < ∞ as well.

## 3. Trace class [PROVED]

The multiplicative trace inequality on D_R [elementary] is ‖u|_Γ‖² ≤ C_T‖u‖‖u‖_{H¹}. Together with ‖u‖²_{H¹} ≤ ‖u‖‖u‖_{H²} it gives:
- ‖g_k‖² ≤ C_T‖v_k‖^{3/2}‖v_k‖_{H²}^{1/2}, hence |k|^{3/2}‖g_k‖² ≤ C_T(k²‖v_k‖²)^{3/4}(‖v_k‖²_{H²})^{1/4} ≤ C_T(k²‖v_k‖² + ‖v_k‖²_{H²});
- ‖g_k‖²_{H^{3/2}(Γ)} ≤ C‖v_k‖²_{H²} [trace theorem].

So every v ∈ X_Q^R has trace in H^{3/4}L² ∩ L²H^{3/2}. Conversely, the Lions–Magenes lifting [CITED: Lions–Magenes II, Thm 4.2.3] of such g, applied to the stream function and followed by Lemmas 1 and 2, puts the exterior part in H¹_t L². This class is sharp, being the parabolic trace space of H¹L² ∩ L²H².

## 4. H²-in-space of Ev (the L²(D(A)) part of X_Q) [PROVED given R1, R2]

(a) **Far field, r > R+1.** Let ζ be the smoothstep cutoff that is 1 on r ≥ R+1 and 0 on r ≤ R+1/2, with L := ‖∇ζ‖_∞ = 3.
- ω_k = curl w_k solves ikΩω − νΔω + ∂₁ω = 0.
- Test with ζ²ω̄ and take the real part; the ikΩ term drops out, and Re∫ζ²ω̄∂₁ω = −∫ζ∂₁ζ|ω|². This gives ‖ζ∇ω_k‖² ≤ (4L² + 2L/ν)‖ω_k‖² = 186‖ω_k‖² ≤ 372‖∇w_k‖², a **k-independent** constant. The test is justified by a second cutoff at radius ρ → ∞; its terms are O(1/ρ) and are absorbed.
- Since div w = 0, Δ(ζw) = ζ∇^⊥ω + 2(∇ζ·∇)w + wΔζ ∈ L²(ℝ²). Plancherel gives ‖D²(ζw_k)‖_{L²(ℝ²)} = ‖Δ(ζw_k)‖ ≤ C(‖∇w_k‖ + ‖w_k‖).

(b) **Across Γ_R, R−2 < r < R+2.** Ev is a weak solution on D (MDT §4(b) computation; it needs only Ev ∈ L²H¹ with matching traces, which holds). So for each k,

    ν(∇Ev_k, ∇Φ) = (F_k, Φ)   for all Φ ∈ C^∞_{c,σ},

with F_k = f_k − ikΩEv_k − (B_R Ev)_k. The sum Σ‖F_k‖² ≤ 3(‖f‖² + ‖∂_t Ev‖² + (a‖∇Ev‖ + G‖Ev‖)²) is finite by §2.

[R1, CITED: interior Stokes H² regularity, Galdi Thm IV.4.1] gives ‖Ev_k‖_{H²(R−1<r<R+1)} ≤ C_S(‖F_k‖ + ‖Ev_k‖_{H¹(R−2<r<R+2)}).

(c) **Near the wall.** v ∈ L²H²(D_R) by hypothesis. [R2, CITED: Galdi IV.5, boundary regularity] is used only in MDT's strong-form DtN, not here.

Summing (a), (b) and (c) over k gives Σ‖Ev_k‖²_{H²(D)} < ∞. Also Ev = 0 on Γ_w, div Ev = 0, and only |k| ≥ k₀ appear. Therefore Ev ∈ X_Q. ∎ Theorem.

## 5. Status

| Claim | Status |
|---|---|
| Lemma 1: k-uniform exterior energy bound, E(w) ≤ 66|k|Ω‖G‖² + 98ν‖∇G‖² for |k|Ω ≥ 1/ν | PROVED |
| Lemma 2: k-independent divergence-free reflection lifting (Hestenes a = (6, −8, 3)) | PROVED (K_E not numerical; depends on R only) |
| Trace class H^{3/4}L² ∩ L²H^{3/2} is automatic for v ∈ X_Q^R | PROVED; sharpness/converse lifting CITED (Lions–Magenes) |
| Far-field H² via vorticity, constant 4L² + 2L/ν = 186 (k-independent) | PROVED |
| H² across Γ_R | CITED (interior Stokes, R1) |
| T3 converse / uniqueness of (TP) in X_Q^R for infinitely many harmonics | PROVED modulo R1 and the Galdi III.4 closure already cited in MDT |
| Uniqueness in the weaker energy class L²H¹ ∩ H^{1/2}L² | OPEN, and NOT needed: MID_LEMMA1 injectivity pairs with ∂_t v, so a bootstrap would be needed |

What is not needed: Route B uses direction (a). Direction (b) is used only to certify that the computed v, which is spectral and lies in X_Q^R, **is** the restriction of 𝒟_R⁻¹f. That is now covered for any number of harmonics.
