# MID_DTNB: explicit bounds for the Oseen DtN map Λ_k and the lifting constant (middle team, item mid-dtn-bound, prefix mid_dtnb_)

This is pure mathematics. The only computation was one sympy integral of a fixed polynomial and one evaluation of closed forms, a few seconds in all. There is no MORNING_RUNS entry: no small computation would close a remaining gap here.
Status tags: [PROVED], [CITED], [INDICATIVE], [OPEN]. The notation is that of MID_DTN_TRANSFER.md (MDT):
- ν = 0.04, κ := |k|Ω, E_R = {r > R}, Γ_R = {r = R};
- a_k(w,φ) = iκ̃(w,φ) + ν(∇w,∇φ) + (∂₁w,φ), with κ̃ = kΩ;
- Λ_k is defined on H^{1/2}_0(Γ_R), the zero-flux traces (MDT C2), by ⟨Λ_k g,h⟩ = −a_k(w_g, W h).

**Headline.**
1. No bound on ‖Λ_k‖_{H^{1/2}→H^{-1/2}} is uniform in k. The norm grows at least like κR²/8 (Thm C). The cause is added mass: normal data at low m force a potential flow of size R, and its pressure is ∝ ikΩ.
2. A bound that is uniform in k for |k|Ω ≥ 1/ν does hold in the natural k-energy trace norm τ_k (Thm A, constant ≤ 18).
3. τ_k is equivalent to an explicit Fourier-weighted trace norm N_k. The lifting constant is explicit (Thm B).

## 0. Norms

- Trace modes: g = Σ_m (g_{r,m} e_r + g_{θ,m} e_θ) e^{imθ}. Zero flux means g_{r,0} = 0.
- ‖g‖²_{L²(Γ)} = 2πR Σ_m |g_m|².
- H^{1/2} convention: ‖g‖²_{1/2} := 2π Σ_m (1+|m|)|g_m|², which is scale invariant; H^{-1/2} is its dual. With this convention ‖g‖²_{L²(Γ)} ≤ R‖g‖²_{1/2}.
- k-energy: E_k(v) := ν‖∇v‖² + κ‖v‖² on E_R.
- Extension norm: τ_k(g) := inf{ E_k(G)^{1/2} : G ∈ H¹(E_R)², div G = 0, G|_Γ = g }.
- Fields with different m are L²- and H¹-orthogonal on E_R, because the pointwise inner products are rotation invariant. So all energies below add over m.

## 1. Coercivity and continuity in E_k [PROVED]

**Lemma 1 (sharpened version of MDT Lemma 1.1).** For z ∈ H¹_0(E_R)²:

    |a_k(z,z)| ≥ α_k E_k(z),   α_k := min(1, νκ)/4.
    |a_k(w,φ)| ≤ M_k E_k(w)^{1/2} E_k(φ)^{1/2},   M_k := 1 + (νκ)^{-1/2}   (for all w, φ ∈ H¹).

*Proof.* Write X = ‖∇z‖ and Y = ‖z‖.
- Re a = νX² and |Im a| ≥ κY² − XY.
- For μ := min(1, νκ): |a| ≥ (Re a + μ|Im a|)/(1+μ).
- Young's inequality gives μXY ≤ νX²/2 + μ²Y²/(2ν). So the numerator is ≥ νX²/2 + μ(κ − μ/(2ν))Y² ≥ νX²/2 + (μκ/2)Y², because μ ≤ νκ.
- That is ≥ (μ/2)E_k, since μ ≤ 1. Also 1 + μ ≤ 2.
- Continuity: νX_wX_φ + κY_wY_φ ≤ E^{1/2}E^{1/2}, and X_wY_φ = (ν^{1/2}X_w)(κ^{1/2}Y_φ)/(νκ)^{1/2}. ∎

Solving w_g = G + z as in MDT Thm 1.3 gives ‖z‖_E ≤ (M_k/α_k)‖G‖_E. Hence E_k(w_g)^{1/2} ≤ (1 + M_k/α_k) τ_k(g), taking the infimum over G. Existence still uses the CITED closure fact H¹_{0,σ} = {div = 0} ∩ H¹_0 from MDT.

## 2. Theorem A: DtN bound in the k-energy trace norm [PROVED, given MDT's CITED closure fact]

For every k ≠ 0 and g, h ∈ H^{1/2}_0(Γ_R):

    |⟨Λ_k g, h⟩| ≤ K_k τ_k(g) τ_k(h),   K_k := M_k(1 + M_k/α_k),
    |⟨Λ_k g, g⟩| ≥ α_k τ_k(g)² − ½‖g‖²_{L²(Γ_R)}.

*Proof of the upper bound.* |a_k(w_g, W h)| ≤ M_k‖w_g‖_E‖Wh‖_E. Then take the infimum over the extension Wh; the definition does not depend on the choice of extension (MDT §2).

*Proof of the lower bound.* Take W g = w_g itself: w_g − (any compactly supported extension) ∈ V_E. Then −⟨Λg,g⟩ = a_k(w,w), with the same algebra as Lemma 1 except that Re(∂₁w,w) = −½∫_Γ|g|² cosθ ds (outward normal of E_R is −e_r). That term has modulus ≤ ½‖g‖²_Γ, and dividing by 1+μ ≥ 1 only shrinks it. Finally E_k(w) ≥ τ_k². ∎

Values at Ω = 0.3825 and ν = 0.04 (closed-form evaluation, exact given Ω):

| k | νκ | α_k | M_k | K_k |
|---|---|---|---|---|
| 1 | 0.0153 | 3.83e-3 | 9.08 | 2.16e4 |
| 5 | 0.0765 | 1.91e-2 | 4.62 | 1.12e3 |
| 10 | 0.153 | 3.83e-2 | 3.56 | 334 |
| 35 | 0.536 | 0.134 | 2.37 | 44.2 |
| 40 | 0.612 | 0.153 | 2.28 | 36.2 |
| ≥ 66 (νκ ≥ 1) | ≥ 1 | 1/4 | ≤ 2 | **≤ 18 (uniform)** |

For small νκ, K_k ~ 4(νκ)^{-2}. This is a real loss of the Lax–Milgram route, and it is not known to be sharp. Ω is quoted as a number, so an interval Ω changes K_k continuously.

## 3. Theorem B: explicit lifting, τ_k ≤ N_k [PROVED]

Put ρ_m := max(1, |m|, R√(κ/ν))/R and C_η := 24916/3465 ≈ 7.1908. C_η is an exact rational (sympy).

    τ_k(g)² ≤ Σ_m [ 4πκR²|g_{r,m}|²/|m| + 8πν(|m|+1)|g_{r,m}|² + 32π C_η νRρ_m (|g_{θ,m}|² + |g_{r,m}|²) ]  =: N_k(g)²,

where terms with m = 0 have g_{r,0} = 0.

*Construction.* The lifting is G = ∇φ + J∇ψ, built mode by mode.

- **Potential part (m ≠ 0).** φ = c r^{-|m|}e^{imθ} with c = −g_{r,m}R^{|m|+1}/|m|. Then:
  - φ is harmonic, so ∇φ is divergence-free and has normal trace g_{r,m}. Its tangential trace is −i sgn(m) g_{r,m}.
  - φ is (anti)holomorphic up to a conjugate, so |∇φ|² = 2m²|c|²r^{-2|m|-2} and |∇²φ|² = 4m²(|m|+1)²|c|²r^{-2|m|-4}.
  - Integrating gives ‖∇φ‖² = 2πR²|g_{r,m}|²/|m| and ‖∇²φ‖² = 4π(|m|+1)|g_{r,m}|².
- **Layer part.** ψ = b f(r)e^{imθ} with b = g_{θ,m} + i sgn(m)g_{r,m} (b = g_{θ,0} if m = 0). Here f(r) = ℓ q((r−R)/ℓ), q(s) = s(1−s)³(1+3s), and ℓ = 1/ρ_m ≤ R.
  - q(0) = 0, q'(0) = 1, and q = q' = q'' = 0 at s = 1, so ψ ∈ H².
  - J∇ψ is divergence-free, with trace (0, b) in (e_r, e_θ).
  - Use the polar Hessian |∇²ψ|² = |f''|² + 2m²|f'/r − f/r²|² + |f'/r − m²f/r²|², r ∈ [R, 2R], and mℓ ≤ R, ℓ ≤ R. This gives ‖J∇ψ‖² ≤ 4πRℓ|b|²(I₁+I₀) and ‖∇J∇ψ‖² ≤ 4πR|b|²(I₂+6I₁+6I₀)/ℓ.
  - The integrals are I₀ = 52/3465, I₁ = 8/35, I₂ = 192/35.
  - Since κ/ρ ≤ √(νκ) ≤ νρ, E_k ≤ 4πRνρ_m C_η|b|² with C_η = I₂ + 7I₁ + 7I₀.
- **Totals.** Use (a+b)² ≤ 2a² + 2b² and |b|² ≤ 2|g_m|². ∎

**Lower companion [PROVED].** τ_k(g)² ≥ κ·2πR² Σ_{m≠0} |g_{r,m}|²/|m|.

*Proof.* Among divergence-free L² fields with normal trace g_r, the potential ∇φ minimises the L² norm: for such G, G − ∇φ has zero normal trace and is L²-orthogonal to gradients of decaying harmonic functions. Then use τ² ≥ κ‖G‖². ∎

So the κR²/|m| added-mass weight in N_k is sharp in order. The other weights, νρ_m (tangential, boundary layer √(νκ)) and ν|m|, are sharp in order by the usual layer scaling. That sharpness is [INDICATIVE]; only the upper bound is used.

**Corollary (standard norms) [PROVED].** From N_k(g)² ≤ C_k ‖g‖²_{1/2} with

    C_k := 2κR² + 8ν + 16 C_η (ν + R√(νκ)),

we get

    ‖Λ_k‖_{H^{1/2}_0 → (H^{1/2}_0)'} ≤ K_k C_k,

and the lifting constant (divergence-free, H¹ with the k-weight) is C_lift,k = C_k^{1/2}.

*Proof of the comparison.* Take the ratio of weights per mode: κR²/|m| ≤ κR²(1+|m|)/2, ν(|m|+1) is immediate, and Rνρ_m ≤ (ν + R√(νκ))(1+|m|). ∎

Unweighted lifting (the constant MDT Lemma 1.2 left implicit): with κ replaced by 1 in E and ν replaced by 1, the same construction gives ‖G‖²_{H¹} ≤ Σ 4π(R²/|m| + 2(|m|+1))|g_r|² + 32πC_η R ρ'_m |g_m|², where ρ'_m = max(1,|m|)/R. So ‖G‖_{H¹} ≤ (2R² + 8 + 16C_η)^{1/2}‖g‖_{1/2}. This is [PROVED] by the same algebra.

## 4. Theorem C: no uniform bound in H^{1/2} → H^{-1/2} [PROVED]

Take g = e_r e^{iθ}. It has zero flux (its m = 0 normal mode vanishes), ‖g‖²_{1/2} = 4π and ‖g‖²_Γ = 2πR. Thm A (lower bound) and the lower companion give |⟨Λ_k g,g⟩| ≥ α_k κ 2πR² − πR. Hence

    ‖Λ_k‖ ≥ α_k κR²/2 − R/4   ( = κR²/8 − R/4 for νκ ≥ 1 ),

which grows linearly in |k|. So any NK constant that uses ‖Λ_k‖ in fixed H^{±1/2} norms must carry a factor |k|R². The uniform alternative is to measure boundary traces in τ_k or N_k. In the E_k-based tail norms of MID_LEMMA1 this is the natural choice: τ_k(v|_Γ) ≤ E_k(v on the exterior), because the glued Ev is itself an extension. With that choice the Λ-row costs at most K_k ≤ 18 for |k| ≥ 66, and K_k ≤ 44.2 at k₀ = 35.

## 5. Status and what remains

- PROVED: Lemma 1 (α_k, M_k); Thm A (both bounds); Thm B (lifting N_k, C_η exact); lower companion; Corollary (C_k, C_lift,k); unweighted lifting constant; Thm C (growth ∝ |k|R², so no uniform standard-norm bound).
- CITED (inherited from MDT): the closure H¹_{0,σ}(E_R) = {div = 0} ∩ H¹_0(E_R), Galdi III.4.
- INDICATIVE: sharpness of the ν-weights; K_k for νκ ≪ 1 is probably far from sharp (4(νκ)^{-2}). An explicit Bessel-symbol computation of Λ_k per mode (omdtn_e.py structure) would give sharp per-mode norms, but that is not needed for the tail k ≥ k₀.
- OPEN: k = 0 (steady Oseen; no L² coercivity, MID_EXTERIOR/D3); a sharp small-k constant.
- Use downstream: in NK tail constants, pair Λ_k with τ_k-controlled traces (Thm A), not with H^{1/2} norms (Thm C).
