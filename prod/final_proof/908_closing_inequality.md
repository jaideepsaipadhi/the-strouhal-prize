# 908 — A constructive right inverse, and one inequality that closes the proof

DRAFT (numbers being filled in)

## 1. What changed
907 bounded the linearised operator from below with about 20 forward solves. This document turns that into a constructive right inverse and draws the consequence for the nonlinear problem.

The old scheme (901–905) needed an approximate inverse of a huge discrete system, an outer feedback operator, and several L^p lemmas. None of that is needed for the oscillating harmonics now. What is left is one number for the error of the computed orbit, one number for the amplification, and one inequality between them.

## 2. Setting
ū is the computed flow, frequency Ω̄, L its linearisation, L* the adjoint, 𝒟 the smooth divergence-free no-slip test fields of the orbit's symmetry class with compact support. ⟨·,·⟩ is the L² pairing averaged over one period.

The unknown is a pair (w,δ): U = ū + w, Ω = Ω̄ + δ. Tested against z ∈ 𝒟 the equation is

⟨w, L*z⟩ + δ⟨∂_τū, z⟩ = −F̄(z) − N(w,δ)(z),  F̄(z) = ⟨F(ū), z⟩,  N(w,δ)(z) = −⟨w⊗w, ∇z⟩ − δ⟨w, ∂_τz⟩.

Forces are measured in the dual of

‖z‖_Z² = ην‖∇z‖² + C₀Σ_{k≠0}‖z_k‖²  (η = 0.3, C₀ = 0.002),

with an extra term at k = 0 discussed in §7. This dual norm forgives fine-scale error: a force of wavenumber κ counts with weight about 1/(√(ην)κ).

## 3. Theorem D″ (constructive right inverse)
Let 𝒰 be a Hilbert space, L*: 𝒟 → 𝒰′ and J: 𝒟 → 𝒰 linear, and ‖·‖_Z ≤ ‖·‖_+ Hilbert norms on 𝒟, whose completion under ‖·‖_+ is Z₊. Assume

- **(A)** ⟨L*z, Jz⟩ ≥ ‖z‖_+² − Σ_{i≤n}β_ie_i(z)²,
- **(J)** ‖Jz‖_𝒰 ≤ j‖z‖_+,
- **(B)** x_i ∈ 𝒰 with ⟨L*z, x_i⟩ = e_i(z) + ρ_i(z), where e_i, ρ_i ∈ Z′,
- **(C)** Σβ_iρ_i(z)² ≤ R²‖z‖_Z² with R < 1.

**Theorem D″.** For every f ∈ Z′ there are z₀ ∈ Z₊ and c ∈ ℝⁿ, linear in f, such that

  u = Jz₀ + 2Σβ_i^{1/2}c_i x_i

satisfies Lu = f + Kf with ‖K‖_{Z′→Z′} ≤ R. With F = ‖f‖_{Z′} there is a number y ∈ [0,F] with

  ‖z₀‖_+ ≤ y,  |c|² ≤ y(F − y).

So G = G₀(1+K)^{-1}, G₀f = u, is a linear right inverse of L, and the same bounds hold for Gf with F replaced by F/(1−R).

*Proof.*
1. Put B(z₀,z) = ⟨L*z,Jz₀⟩ + 2Σβ_ie_i(z₀)e_i(z) for z₀ ∈ Z₊, z ∈ 𝒟. By (A), B(z,z) ≥ ‖z‖_+² + Σβ_ie_i(z)² on 𝒟.
2. Take finite-dimensional 𝒟₁ ⊂ 𝒟₂ ⊂ … whose union is dense in 𝒟 (z in Z₊ and L*z in 𝒰′). On 𝒟_N there is a unique z_N with B(z_N,z) = f(z) for all z ∈ 𝒟_N.
   Test with z_N itself: ‖z_N‖_+² + |c_N|² ≤ f(z_N) ≤ F‖z_N‖_+, where c_{N,i} = β_i^{1/2}e_i(z_N). With y_N = ‖z_N‖_+ this says y_N ≤ F and |c_N|² ≤ y_N(F − y_N).
3. These maps f ↦ z_N are linear and uniformly bounded. Along a subsequence they converge weakly for f in a countable dense set, hence for all f, and the limit z₀(f) is linear in f. The e_i are weakly continuous and norms are weakly lower semicontinuous, so the bounds survive with y a limit point of y_N.
   For fixed z ∈ 𝒟_M, B(·,z) is weakly continuous by (J), so B(z₀,z) = f(z). By density this holds for all z ∈ 𝒟.
4. By (B), ⟨L*z,u⟩ = B(z₀,z) + 2Σβ_i^{1/2}c_iρ_i(z) = f(z) + (Kf)(z). By (C), ‖Kf‖ ≤ 2R|c| ≤ RF, because |c| ≤ F/2. ∎

**Why this form matters.** Everything large in Gf sits in the second term, which is an explicit combination of the computed x_i. The abstract part Jz₀ has gain O(j), not thousands. Theorem D′ gave the same constant but no such splitting.

*Pairs.* The frequency is included by taking 𝒰 × ℝ, with L* replaced by z ↦ (L*z, ⟨∂_τū,z⟩), J by z ↦ (Jz,0), and certificates (x_i,δ_i).

## 4. The closing inequality
**Lemma N.** For fields w, w′ and z ∈ 𝒟, with T the symmetric trace-free part of w⊗w′,

|⟨w⊗w′ + w′⊗w, ∇z⟩|/2 ≤ ½‖|w||w′|‖₂‖∇z‖₂, hence ‖div(w⊗w′)_sym‖_{Z′} ≤ (4ην)^{-1/2}‖w‖₄‖w′‖₄ = 4.56‖w‖₄‖w′‖₄.

*Proof.* ∇z is trace-free, so only T counts, and |T|² = ½|w|²|w′|² in two dimensions. T is symmetric, so only the strain e(z) counts, and ‖e(z)‖₂² = ½‖∇z‖₂² for divergence-free z that vanishes on the boundary. ∎

**Theorem C (closing).** Let G be the right inverse of §3. Suppose N, polarised, satisfies ‖N(Gf,Gf′)‖_{Z′} ≤ b‖f‖_{Z′}‖f′‖_{Z′}. If

  **4b‖F̄‖_{Z′} < 1**,

there is an exact time-periodic solution (ū + w, Ω̄ + δ) with (w,δ) = Gf, ‖f‖_{Z′} ≤ 2‖F̄‖_{Z′}.

*Proof.* Φ(f) = −F̄ − N(Gf,Gf) maps the ball of radius 2φ, φ = ‖F̄‖_{Z′}, into itself since φ + 4bφ² ≤ 2φ, and it contracts there with factor 4bφ. At the fixed point L(w,δ) = f = −F̄ − N(w,δ). ∎

The fixed point is taken in the space of *forces*. That is why no regularity is lost in δ∂_τw and why no Fredholm theory or phase condition is needed.

## 5. The abstract part v = Jz₀ is small
Write g = f − 2Σβ_i^{1/2}c_ie_i. Subtracting the certificates gives Lv = g, and ‖g‖_{Z′} ≤ F + 2E|c| ≤ (1+E)F, where E² is the largest eigenvalue of the matrix of the β_i^{1/2}e_i in Z′.
Three quadratic-form constants enter, all of the same type as (A) and checked by the same computation:
‖(Jz)~‖₂ ≤ j₂‖z‖_+ for the harmonics k ≠ 0, ∫|S||Jz|² ≤ μ²‖z‖_+², and E.

**Lemma V.** For the oscillating part of v, with T the period and y = ‖z₀‖_+:

1. ‖ṽ‖₂ ≤ j₂y.
2. ν‖∇v‖₂² ≤ μ²y² + ‖g‖_{Z′}‖v‖_Z.
3. sup_t‖v(t)‖₂² ≤ ‖v‖₂² + 2T(μ²y² + ‖g‖_{Z′}‖v‖_Z).
4. ‖v‖₄⁴ ≤ 0.171·sup_t‖v(t)‖₂²·‖∇v‖₂².

*Proof.* 1 is the definition of j₂. 2 is the energy identity ν‖∇v‖² = g(v) − ∫v·Sv. 3 is the same identity on [s,t], averaged over s. 4 is the Gagliardo–Nirenberg inequality with its sharp constant 2/‖Q‖₂² = 0.1709 (Weinstein), applied to |v| at each time. ∎

(v is first obtained only in L². It solves a linear parabolic problem with smooth bounded coefficients and right side in L²H⁻¹, so it has the regularity used in 2 and 3.)

So if ‖v‖₄ ≤ g_v y and ζ₄ = max_{|c|=1}‖Σc_iβ_i^{1/2}x_i‖₄, then

  ‖w‖₄ ≤ max_{0≤y≤F}[g_vy + 2ζ₄√(y(F−y))] = ½(g_v + √(g_v² + 4ζ₄²))·F =: g₄⁰F,  and g₄ = g₄⁰/(1−R).

**The abstract part hardly matters.** With ζ₄ = 177, g_v = 0, 50, 100, 150 give g₄⁰ = 177, 204, 234, 267. A crude estimate of g_v is enough.
