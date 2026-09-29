# FFP_EPSPSI: explicit ψ-row (Oseen DtN) truncation defect ε_ψ at R = 200, and the η_in lemma (ffp_, Sept 25)

Method: mathematics only. The only computation was ffp_check.py, a few-second quadrature sanity check of the proved
per-mode bound. **No MORNING_RUNS entry is proposed**, because no computation would close a gap here (see §6).

## 0. Setting and conventions
- The k = 0 exterior is the steady Oseen equation with λ = 1/(2ν) and z := λR. At ν = 0.04: λ = 12.5, so **z = 2500** at R = 200.
  At Re_c (ν = 0.0431): λ = 11.6, z = 2320. All numbers below use z = 2500; §5 gives the Re_c values.
- Fix(S): ω and ψ are odd in x₂. They are sine series in θ, so the m = 0 mode is identically absent. The lift Oseenlet
  (even) is excluded by symmetry. The drag Oseenlet is handled exactly by the D-column (s_src). Caveat: s_src itself is a
  floating quad with an approximated tail, and it still needs an enclosure (§4).
- What remains of the exterior field is the multipoles ω⁽ⁿ⁾ = e^{λ r cosθ} K_n(λr) sin nθ for n = 1..M, with M = Nt/2 = 24.
  **Amplitude normalization:** A_n := e^{z} K_n(z) = sup_{r=R} |ω⁽ⁿ⁾| (the supremum is attained as θ → 0 up to the sin factor, and it is an upper bound).
- The ψ outer row (omann.py) is (r∂_r + Λ)ψ − R s_src D, with Λ = |m| on θ-modes. The interior ψ rows are r²(Δψ + ω),
  whose natural unit at r = R is R²·A_n. **Every ψ defect is measured relative to R²A_n.**
- **Hypothesis H:** the multipole's ψ-companion is the solution of Δψ = −ω that decays at infinity, with ψ_m, rψ_m′ = o(r^m) for m ≥ 1.
  This holds by definition of the exterior solution once the free stream and the Oseenlets are removed.

## 1. Exact form of the defect
For sine mode m ≥ 1, (r∂_r − m)(r∂_r + m)ψ_m = r²(ψ_m″ + ψ_m′/r − m²ψ_m/r²) = −r²ω_m. Put g_m := rψ_m′ + mψ_m. Then
∂_r(r^{−m} g_m) = −r^{1−m} ω_m, and H gives r^{−m}g_m → 0, so

  **g_m(R) = ∫_R^∞ (R/s)^m s ω_m(s) ds**   (this is the row's defect on mode m; the discrete Λ is exact for m ≤ Nt/2).

## 2. Lemma P (per-mode bound). Proved.
For n ≥ 1, m ≥ 1 and z = λR > 0:

  **|g_m(R)| / (R² A_n) ≤ C_ψ · n · z^{−3/2},   C_ψ = π^{5/2}/(4√2) = 3.0930**, uniformly in m.

Proof.
(a) Sine coefficient: b_m(s) = K_n(λs)·(I_{|m−n|} − I_{m+n})(λs). This follows from e^{x cosθ} = Σ I_j(x)e^{ijθ} and
    2 sin nθ sin mθ = cos(m−n)θ − cos(m+n)θ.
(b) |cos aθ − cos bθ| = 2|sin((a+b)θ/2) sin((b−a)θ/2)| ≤ (b² − a²)θ²/2 = 2mnθ², with a = |m−n| and b = m+n.
(c) Jordan: 1 − cosθ = 2sin²(θ/2) ≥ 2θ²/π² on [0, π]. Hence
    |I_a − I_b|(x) ≤ (2mn/π) e^{x} ∫_0^∞ θ² e^{−2xθ²/π²} dθ = mn π^{5/2} e^{x} / (4√2 x^{3/2}).
(d) For ν ≥ 1/2, √x e^{x} K_ν(x) is nonincreasing (DLMF 10.32.8: the integrand of the Laplace representation is
    nonincreasing in x). So K_n(λs) ≤ A_n √(R/s) e^{−λs} for s ≥ R.
(e) From (a), (c) and (d): |b_m(s)| ≤ A_n · mn · C_ψ · √R λ^{−3/2} s^{−2}. Then
    |g_m| ≤ A_n mn C_ψ √R λ^{−3/2} R^m ∫_R^∞ s^{−1−m} ds = A_n n C_ψ √R λ^{−3/2}.
    Dividing by R²A_n gives C_ψ n (λR)^{−3/2}. ∎

Sanity check (ffp_check.py, exact quadrature, z = 2500): the true ratio / bound is 0.23–0.25 for m ≤ 24 and n = 1, 5, 24,
and it falls off for m ≳ √z = 50. So the bound is valid with about 4× slack, and it is **sharp in its m-uniformity up to m ~ √z**.
The last point is not an artefact of the proof: the wake has angular width z^{−1/2}, so modes up to m ~ √z are all excited.

At z = 2500: C_ψ z^{−3/2} = 2.474e-5, so the per-mode defect of multipole n is ≤ **2.47e-5·n** (5.94e-4 at n = 24).

## 3. ε_ψ in explicit norms (a number is only meaningful with a norm)
d_n^{(mode)} := sup_m |g_m|/(R²A_n) ≤ 2.47e-5·n, and d_n^{(θ)} := sup_θ |Σ_{m≤M} g_m sin mθ|/(R²A_n) ≤ M·2.47e-5·n.

| convention (trace norm → row norm) | ε_ψ formula | ε_ψ (z = 2500, M = 24) |
|---|---|---|
| (i) ℓ∞-amplitudes, Fourier-mode sup (same convention as ε_ω ≤ 1.3e-4: sum over n) | C_ψ z^{−3/2} M(M+1)/2 | **7.42e-3** |
| (ii) ℓ¹-amplitudes, Fourier-mode sup (max over n) | C_ψ z^{−3/2} M | 5.94e-4 |
| (iii) ℓ¹-amplitudes, sup over θ | C_ψ z^{−3/2} M² | 1.42e-2 |
| (iv) ℓ∞-amplitudes, sup over θ | C_ψ z^{−3/2} M²(M+1)/2 | 0.178 |

For comparison, ε_ω in the same conventions: (i) ≤ 1.27e-4 crude (FF_CONSTANTS), or 2.87e-5 with the full sum
Σ_{m≤24}(m⁴/4 + 13m²/8 + m⁴/(4z²))/z³, checked. (ii) ≤ 24⁴/(4z³)(1 + O(z⁻²)) = 5.3e-6.

**The ψ row dominates the ω row by a factor of about 60 in every convention.** Its rate is z^{−3/2} per mode (= R^{−3/2}),
not R^{−1/2}. The "O(R^{−1/2})" of ROUTE_B_MATH Lemma C is the rate only in the θ-sup norm with M ~ √z modes, where
M z^{−3/2} ~ z^{−1}. So the earlier claim was pessimistic per mode, and it did not specify the norm.

## 4. Lemma E (η_in). Every constant is explicit. The inputs flagged † are NOT yet rigorous.
Let T_R be the k = 0 truncated operator on r ≤ R, with the drag Oseenlet column exact, in Fix(S). Let the exterior trace
space carry the norm of convention (c) ∈ {i, …, iv}. Suppose ‖T_R⁻¹‖ ≤ b_in in the matching X/Y norms, where Δ is the
defect of the outer rows on the true exterior field (multipoles n ≤ M) and H holds. Then

  **η_in := b_in·(ε_ω + ε_ψ) with ε_ψ ≤ C_ψ z^{−3/2}·S_c(M), where C_ψ = π^{5/2}/(4√2),
  S_i = M(M+1)/2, S_ii = M, S_iii = M², S_iv = M²(M+1)/2.**

If η_in < 1, then ‖(T_R + Δ)⁻¹‖ ≤ b_in/(1 − η_in) by the Neumann series, with a single R and no doubling or tail sum.

Numbers, using b_in = 29.3† (FF_CONSTANTS §4: floating inverse, Re_c, FD, ad hoc norms):
- (i): η_in = 29.3·(1.27e-4 + 7.42e-3) = **0.221** → ‖L₀⁻¹‖ ≤ 37.6
- (ii): 29.3·(5.3e-6 + 5.94e-4) = 0.018
- (iii): 29.3·(~1.3e-4 + 1.42e-2) = 0.42 → 50.5
- (iv): 29.3·(1.3e-4 + 0.178) = **5.2, which FAILS**. A larger R does not rescue it quickly: ε ∝ R^{−3/2}, and you need z ≳ 2500·(5.2)^{2/3} ≈ 7500, i.e. R ≈ 600. The angular grid must also follow (wake rule).

† Open items that stay open. None of them is computational now:
1. b_in in the SAME norm as the chosen convention. d3q13's weights are none of (i)–(iv). This is the decisive item:
   (i)–(iii) close with margin, (iv) does not.
2. Multipoles n > M and modes m > Nt/2 are aliasing/discretization, not truncation. They belong to the residual budget.
3. s_src (drag Oseenlet column) is a floating quad (rel 1e-9/1e-11) with the tail approximated by (1/(2z))·200^{−m}/m.
   It needs an interval enclosure. That is pure analysis, using the same kve·ive monotonicity as Lemma P (d).
4. The ω-row E_m bound (D17) is used as given in FF_CONSTANTS. Its norm convention should be checked to be (i).
5. Everything is at ν = 0.04. At Re_c (z = 2320), multiply ε_ψ by (2500/2320)^{3/2} = 1.118: (i) → 8.30e-3, η = 0.247.

## 5. Status
- VERIFIED (proof above, and checked numerically with 4× slack): Lemma P, and the formulas for ε_ψ in all four conventions.
- VERIFIED arithmetic: ε_ψ(i) = 7.42e-3, (ii) 5.94e-4, (iii) 1.42e-2, (iv) 0.178 at z = 2500. ε_ω full sum 2.87e-5.
- ESTIMATED / conditional: every η_in value, because b_in is indicative and in the wrong norm. H is standard but is stated as a hypothesis.

## 6. Computation
None proposed. The only candidate would re-derive b_in, and FF_CONSTANTS §4 already rules that out: b_in must come from the coupled
certificate's k = 0 row in the chosen norm. That depends on items that do not yet exist, so it is not certain to close anything.
