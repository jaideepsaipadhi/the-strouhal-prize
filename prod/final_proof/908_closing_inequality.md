# 908 — A constructive right inverse, and one inequality that closes the proof

**Status.** Proved below: Theorem D″, Lemma N, Theorem C, Lemma V, Lemmas P and O, Proposition S, Lemmas M′, T and H. Every number is floating point.
**With the present numbers the closing inequality holds**: the allowed error is about 6.7·10⁻⁷ and the computed orbit has 3.0·10⁻⁷ (§11). This is not yet a proof. §13 lists what is missing.

> **Later (30 Dec, see 918).** Theorem D″, Theorem C, Lemma N and Lemma V are used in the final proof. All numbers of this document are outdated.
>
> **Correction (26 Dec, see 910).** The residual 3.0·10⁻⁷ below was measured for r < 800 only. Further out the computed steady wake was wrong: the residual grows to 2.8·10⁻⁴ at r = 3,000. With the explicit wake of 910 it is 3–5·10⁻⁷ on the whole exterior. Condition (A) for all fields is done in 909, with a changed multiplier. The constants of §§5, 10 and 11 still belong to the old multiplier. The value R² = 0.043 was measured with test fields that were too coarse for r > 120 and should not be used. New certificates and constants: 911.

## 1. What changed
907 bounded the linearised operator from below with about 20 forward solves. This document turns that into a constructive right inverse and draws the consequence for the nonlinear problem.

The old scheme (901–905) needed an approximate inverse of a huge discrete system, an outer feedback operator, a cut at R = 10⁴ and several L^p lemmas. None of that is needed now. What is left is one number for the error of the computed orbit, one number for the amplification, and one inequality between them. The steady far wake, open in 907, is included.

## 2. Setting
ū is the computed flow, frequency Ω̄, L its linearisation, L* the adjoint, 𝒟 the smooth divergence-free no-slip test fields of the orbit's symmetry class with compact support. ⟨·,·⟩ is the L² pairing averaged over one period.

The unknown is a pair (w,δ): U = ū + w, Ω = Ω̄ + δ. Tested against z ∈ 𝒟 the equation is

⟨w, L*z⟩ + δ⟨∂_τū, z⟩ = −F̄(z) − N(w,δ)(z),  F̄(z) = ⟨F(ū), z⟩,  N(w,δ)(z) = −⟨w⊗w, ∇z⟩ − δ⟨w, ∂_τz⟩.

Forces are measured in the dual of

‖z‖_Z² = ην‖∇z‖² + C₀Σ_{k≠0}‖z_k‖²  (η = 0.3, C₀ = 0.002),

with an extra term at k = 0 introduced in §6. This dual norm forgives fine-scale error: a force of wavenumber κ counts with weight about 1/(√(ην)κ).

## 3. Theorem D″ (constructive right inverse)
Let 𝒰 be a Hilbert space, L*: 𝒟 → 𝒰′ and J: 𝒟 → 𝒰 linear, ‖·‖_+ a Hilbert norm on 𝒟 with completion Z₊, and ‖·‖_Z ≤ ‖·‖_+ another norm with separable dual Z′. Assume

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
Three constants enter. Each is the largest ratio of two quadratic forms in z₀, so each is checked by the same elimination as (A):
‖(Jz)~‖₂ ≤ j₂‖z‖_+ for the harmonics k ≠ 0; ∫|S||Jz|² ≤ μ²‖z‖_+²; and ‖A(z)‖₂ ≤ m‖z‖_+ for A(z) = (ū − e₁)⊗Jz + Jz⊗(ū − e₁).

**Lemma V.** Let T be the period, y = ‖z₀‖_+, and let ṽ be the oscillating part of v.

1. ‖ṽ‖₂ ≤ j₂y.
2. ν‖∇v‖₂² ≤ μ²y² + ‖g‖_{Z′}‖v‖_Z.
3. sup_t‖ṽ(t)‖₂² ≤ ‖ṽ‖₂² + 2T(my‖∇ṽ‖₂ + ‖g‖_{Z′}‖ṽ‖_Z).
4. ‖ṽ‖₄⁴ ≤ 0.171·sup_t‖ṽ(t)‖₂²·‖∇ṽ‖₂².

*Proof.* 1 is the definition of j₂. 2 is the energy identity ν‖∇v‖² = g(v) − ∫v·Sv.
For 3 write the equation of ṽ as ∂_tṽ + ∂₁ṽ − νΔṽ + ∇p = g̃ − div Ã, with Ã the oscillating part of A(z₀). Pairing with ṽ removes ∂₁ṽ, so d/dt ½‖ṽ‖² ≤ ∫Ã:∇ṽ + g̃(ṽ). Integrate over [s,t] and average over s.
4 is the Gagliardo–Nirenberg inequality with its sharp constant 2/‖Q‖₂² = 0.17093 (Weinstein), applied to |ṽ| at each time. ∎

(v is first obtained only in L². It solves a linear parabolic problem with smooth bounded coefficients and right side in L²H⁻¹, so it has the regularity used in 2 and 3. A force ∂₁(He₁) of §6 is split off first, as in the proof of Proposition S.)

So if ‖ṽ‖₄ ≤ g_v y and ζ₄ = max_{|c|=1}‖Σc_iβ_i^{1/2}x_i‖₄, then

  ‖w‖₄ ≤ max_{0≤y≤F}[g_vy + 2ζ₄√(y(F−y))] = ½(g_v + √(g_v² + 4ζ₄²))·F =: g₄⁰F,  and g₄ = g₄⁰/(1−R).

**The abstract part hardly matters.** The elimination of §8 gives j₂² ≤ 380, μ² ≤ 18 and m² ≤ 120 (harmonics up to 4, r < 600), hence, for F = 1 and c = 0, ‖ṽ‖₂ ≤ 19.5, ‖∇v‖₂ ≤ 22.7, sup_t‖ṽ‖₂ ≤ 93 and **‖ṽ‖₄ ≤ 29.5**. For c ≠ 0 the right side g also contains the functionals (E = 6.2); `budget.py` takes this into account. The certificates give ζ₄ = 181, so the abstract part adds only about a tenth.

## 6. The steady part
At k = 0 nothing controls ‖z₀‖₂ at infinity, so the steady component needs its own norms. 907 left this open. Here is how it closes, with no smallness at infinity and no contraction in the far wake.

**Norms.** Far out the multiplier is ε = e₀r, so the reserve in (A) controls ‖r^{1/2}∂₁z₀‖₂. By Hölder, ‖∂₁z₀₁‖_{L^{3/2}(r>ρ)} ≤ (2π/ρ)^{1/6}‖r^{1/2}∂₁z₀₁‖₂. So the test norm gets the extra term κ‖∂₁z₀₁‖²_{L^{3/2}(r>ρ)}.
Steady forces are written f₀ = div T + ∂₁(He₁) with T ∈ L², H ∈ L³, ∇H ∈ L², H = 0 near the cylinder, and measured by the smallest value of ‖T‖₂²/(ην) + (‖H‖₃² + ‖∇H‖₂²)/κ. This is at least the dual norm, so Theorem D″ applies, provided (C) is checked in the same measure. It is: all residuals in this document are measured with H = 0.
Steady solutions are measured by ‖w₀₁‖₆, ‖w₀₂‖₃ and ‖∇w₀‖₂.

**Lemma P (the quadratic term fits).** Let a ∈ L⁶, ∇a ∈ L² and let 𝒮 be the average over discs of radius 1. Then

‖𝒮(a²)‖₃ ≤ ‖a‖₆², ‖∇𝒮(a²)‖₂ ≤ 1.66‖a‖₆‖∇a‖₂, ‖a² − 𝒮(a²)‖₂ ≤ 1.30‖a‖₆‖∇a‖₂.

*Proof.* a² − 𝒮(a²) = 𝐤 ∗ ∇(a²) with 𝐤(x) = (x/2π|x|²)(1 − |x|²) for |x| < 1 and 0 outside, by Newton's shell theorem. ‖∇(a²)‖_{3/2} ≤ 2‖a‖₆‖∇a‖₂. Young's inequality L^{6/5}∗L^{3/2} ⊂ L² gives both constants, from ‖𝐤‖_{6/5} = 0.646 and ‖𝟙/π‖_{6/5} = π^{-1/6} = 0.826. ∎

So for w₀ = (a,b), in div(w₀⊗w₀): the smoothed far part of a² goes into H, and everything else into T. The product ab is in L² by ‖ab‖₂ ≤ ‖a‖₆‖b‖₃, and b² by ‖b‖₄². Products w₀⊗w̃ are in L² by ‖w₀‖₆‖w̃‖_{L²_tL³_x}.

**Lemma O (Oseen: L² in, L⁶ and L³ out).** Let −νΔv + ∂₁v + ∇p = div T in the whole plane, T ∈ L². Then

‖∇v‖₂ ≤ ν^{-1}‖T‖₂, ‖v₂‖₂ ≤ ‖T‖₂, ‖v₁‖₆ ≤ π^{-1/3}ν^{-2/3}‖T‖₂ = 5.84‖T‖₂, ‖v₂‖₃ ≤ 0.745ν^{-1/3}‖T‖₂ = 2.18‖T‖₂.

*Proof.*
1. In Fourier space |v̂₁| ≤ |ξ₂||T̂|/|ν|ξ|² + iξ₁| and |v̂₂| ≤ |ξ₁||T̂|/|ν|ξ|² + iξ₁|, because the vectors δ_{ij} − ξ_iξ_j/|ξ|² (j = 1,2) have length |ξ₂|/|ξ| and |ξ₁|/|ξ|. This gives the two L² bounds, and ‖∂₂v₁‖₂ ≤ ‖T‖₂/ν, ‖∇v₂‖₂ ≤ ‖T‖₂/ν.
2. For each x, by Cauchy–Schwarz in ξ₁ and ∫ξ₂²dξ₁/(ν²|ξ|⁴ + ξ₁²) ≤ π/ν: ∫|v₁(x,y)|²dy ≤ ‖T‖₂²/2ν.
3. On a line ‖f‖₆⁶ ≤ (4/π²)‖f‖₂⁴‖f′‖₂² (Sz.-Nagy, sharp). Apply it in y and integrate in x: ‖v₁‖₆⁶ ≤ (4/π²)(‖T‖₂²/2ν)²‖T‖₂²/ν².
4. ‖v₂‖₃³ ≤ ‖v₂‖₂‖v₂‖₄² ≤ 0.171^{1/2}‖v₂‖₂²‖∇v₂‖₂. ∎

(`oseen_const.py` tries random T: the largest ratios found are 2.65 and 0.37, inside the bounds.)

**Proposition S.** For the abstract part v = Jz₀ of §3, the steady component satisfies ‖v₀₁‖₆ + ‖v₀₂‖₃ + ‖∇v₀‖₂ ≤ C‖f‖ with a constant built from Lemma O and quadratic-form constants of the type in (A).

*Proof.*
1. *Remove H.* Let v¹ be the Leray projection of He₁ in the whole plane. Then ∂₁v¹ + ∇p = ∂₁(He₁), so v¹ carries this force up to div(ν∇v¹), and ∇v¹ ∈ L² because ∇H is. Also ‖v¹₂‖₃ ≤ ‖R₁R₂H‖₃ ≤ ‖H‖₃, since 2R₁R₂ has norm 2 on L³ (Bañuelos–Méndez-Hernández). H vanishes near the cylinder, so v¹ is smooth and small there and a compactly supported stream-function cut-off makes it vanish on the wall.
2. *Everything else is an L² tensor.* v′ = v₀ − v¹ solves the Oseen system outside the cylinder with force div T′. T′ collects T, the terms from step 1, −(ū₀ − e₁)⊗v₀ − v₀⊗(ū₀ − e₁), and the mean of −(ũ⊗ṽ + ṽ⊗ũ).
   The last one is in L² because ṽ is. For the wake terms recall v₀ = z₀ − (ε𝓛z)₀. The second part has ‖r^{-1/2}(ε𝓛z)₀‖₂ ≤ C‖z₀‖_+, and |ū₀ − e₁| ≤ Cr^{-1/2}. For the first part use |ū₀ − e₁| ≤ C/r outside the wake with ‖z₀/r‖₂ ≤ C(‖∇z₀‖₂ + ‖r^{1/2}∂₁z₀‖₂), and in the wake the Hardy inequality along the parabolas y = c√x,
   ∫∫g|z|²/x ≤ 16∫∫g x|∂₁z + (y/2x)∂₂z|², g = g(y/√x),
   which holds because the area element grows like √x along them. So ‖T′‖₂ ≤ m‖z₀‖_+ + C‖f‖.
3. *Extend by zero.* Extended by 0 into the disc, v′ solves the Oseen system in the whole plane with one more force, the traction σ on the wall. Split σ = P·(uniform force on the circle) + σ′ with σ′ = 0 on constants. Testing with fields supported near the cylinder bounds |P|, and |σ′(φ)| ≤ C‖∇φ‖₂, so σ′ = div T_σ with T_σ ∈ L².
4. *Apply Lemma O* to T′ + T_σ, and add the uniform force. A unit uniform force produces ‖v₁‖₆ = 0.57 and ‖v₂‖₃ = 0.21 outside the cylinder (computed). The difference of the two solutions is a tempered solution of the homogeneous Oseen system, hence a polynomial, and the growth bounds of step 2 exclude all but 0. ∎

**Why this works.** The wake deficit is borderline for every scale-invariant perturbation argument, which is why 901–905 needed a cut at R = 10⁴. Here nothing is perturbed. The multiplier already controls the full operator, and Oseen theory is used once, on a right side that is known to be in L².

## 7. The multiplier, repaired
A no-slip field z = ∇^⊥ψ can have net swirl: ψ = c(t) on the cylinder and ψ → 0 at infinity. In the orbit's symmetry class this happens at odd harmonics. All my counts so far, in 907 and in the first runs for this document, set ψ = 0 at both ends, so they left these fields out.
They matter. With 907's multiplier they add **4 more negative directions** (harmonics 1 and 3). The reason is that 907's Jz = ∇^⊥(ψ − εD_tψ) depends on the additive constant of ψ and slips at the wall when c ≠ 0.

The repair is to subtract the angular mean ⟨·⟩ in the term with ∇ε:

  Jz = ∇^⊥(ψ − εD_tψ + ∫_1^r ε′(s)⟨D_tψ⟩(s,t)ds).

**Lemma M′.** This J depends on z only, Jz is divergence-free and vanishes on the wall, and ‖Jz − z‖₂ ≤ ‖(ε + rε′)𝓛z‖₂.

*Proof.* Jz − z = −ε𝓛z − (D_tψ − ⟨D_tψ⟩)∇^⊥ε. Adding c(t) to ψ adds c′(t) to D_tψ and to its mean. On the wall D_tψ = c′(t), because the fluid there is at rest, so the bracket is zero, and 𝓛z = 0. On each circle ∫|D_tψ − ⟨D_tψ⟩|²dθ ≤ ∫|∂_θD_tψ|²dθ ≤ r²∫|𝓛z|²dθ. ∎

With this J the swirl fields are harmless: the four extra directions become positive (0.21, 0.37, 0.99, 2.44 in the elimination), and the old count does not change.
The residual checks had the same gap. For the orbit the missing equation is the angular mean of the azimuthal momentum equation. It holds to 10⁻⁹ at every radius (`swirl.py`), so nothing changes there. All checks quoted below include net swirl.

## 8. Condition (A) on the whole exterior
Everything here is floating point on spline spaces. All harmonics up to K are coupled through the computed flow, nothing is frozen, and net swirl is included. The form is eliminated line by line from the cylinder outwards, with the functionals e_i carried along as a border (`gcount.py`, 4 to 7 minutes). η is the part of ν‖∇z‖² that is kept in reserve.

| region | harmonics | functionals | η | negative directions left |
|---|---|---|---|---|
| r < 400 | K = 4 | none | 0.3 | 28 |
| r < 10⁶ | K = 4 | none | 0.3 | 28 |
| **r < 8·10⁶** | K = 4 | **35** | 0.25 | **0** |
| **r < 10⁶** | K = 6 | **the same 35** | 0.22 | **0** |
| 400 < r < 3,500 | K = 1 | none | 0.3 | 0 |
| 600 < r < 10⁶ | steady | none | 0.9 | 0 |

So there are **28** dangerous directions, wherever the domain is cut, and going from 4 to 6 harmonics needs no new functional. (907 guessed 21 inside r < 48 plus about 5 outside.) The street itself has decayed to 3·10⁻⁴ at r = 600 and to 10⁻⁷ at r = 1,500, so beyond that the harmonics decouple.

**Why 35 functionals for 28 directions.** I computed 28 modes on r < 400 and used e_i = V(z_i,·), V(z,z) = ν‖∇z‖². One of the deepest modes has a steady tail along the wake that decays only like r^{-0.3}. Cutting it at 400 leaves a negative direction, and it gets deeper as the domain grows: −0.9 (r < 600), −3.1 (3,000), −4.8 (10⁵). Seven more functionals repair this and the swirl fields. There is a better choice, which needs no tail at all:

**Lemma T.** Let Q be a quadratic form with exactly n negative directions, and z₁,…,z_n fields with Q(z_i,z_j) = 0 for i ≠ j and Q(z_i,z_i) = −q_i < 0. Put e_i = Q(z_i,·)/q_i. Then Q + Σβ_ie_i² ≥ 0 whenever β_i ≥ q_i.

*Proof.* Write z = Σa_iz_i + z^⊥ with e_i(z^⊥) = 0. Then e_i(z) = −a_i and Q(z) = −Σq_ia_i² + Q(z^⊥). By Sylvester's law Q ≥ 0 on the common kernel of the e_i. ∎

The z_i can be cut off wherever one likes, as long as Q stays negative on their span. For a mode cut at radius R₁ this functional is V(z_i,·) plus a thin layer at R₁. The last two rows with 35 functionals use it for one mode, cut at r = 10⁵. Without the layer one direction survives.

## 9. From splines to all fields: the local lemma
The eliminations of §8 test spline fields only. A proof needs a lower bound for every field. This is the step I would do next. The tool is elementary and has explicit constants.

**Lemma H.** Let T be a rectangle with sides h₁, h₂ and Π_q the L²(T) projection onto polynomials of degree ≤ q in each variable, γ_q = 1/(2√((q+1)(q+2))).

1. ‖f − Π_qf‖² ≤ γ_q²(h₁²‖(1 − Π¹_{q−1})∂₁f‖² + h₂²‖(1 − Π²_{q−1})∂₂f‖²), where Π^i acts in the i-th variable.
2. For ψ ∈ H²(T) the projections Π_q of ψ, ∇ψ and ∇²ψ are linear functions of the moments of ψ on T, the moments of ψ and ∂_nψ on the four sides, and the corner values.
3. Let u be the vector of these fields, u′ = u − Π_qu, and C(x) a symmetric coefficient matrix. For every matrix W(x) > 0,
   ∫_T u·Cu ≥ ∫_T Π_qu·CΠ_qu − ∫_T |W^{-1/2}(1 − Π_q)(CΠ_qu)|² + ∫_T u′·(C − W)u′.

*Proof.*
1. In one variable, on an interval of length 2, put g = f − Π_qf and φ = ∫_{-1}^x g. Then φ vanishes at both ends and is orthogonal to polynomials of degree < q, so ‖g‖² = −∫φg′ = −∫φ(1 − Π_{q−1})f′. Expand g = Σ_{n>q}a_nP_n. Since ((1−x²)P_n′)′ = −n(n+1)P_n, φ = −Σa_n(1−x²)P_n′/(n(n+1)), and ‖φ‖² ≤ ∫φ²/(1−x²) = Σa_n²‖P_n‖²/(n(n+1)) ≤ ‖g‖²/((q+1)(q+2)).
   In two variables 1 − Π¹Π² = (1 − Π¹) + Π¹(1 − Π²) is an orthogonal sum.
2. Integrate by parts against polynomials.
3. u′ is orthogonal to polynomials, so ∫Π_qu·Cu′ = ∫(1 − Π_q)(CΠ_qu)·u′. Use 2|a·b| ≤ |W^{-1/2}a|² + |W^{1/2}b|². ∎

How it is used. The unknowns are the moments, which neighbouring cells share on their sides, so the first two terms in 3 form a finite matrix with the same block structure as in §8. The last term must be nonnegative. There the sub-cell part of ν‖∇²ψ‖² pays for the strain, by 1, with a factor of about (h/2√((q+1)(q+2)))²|S|/ν.
One term has a large coefficient, ε|D_tz − Sz|² with ε up to 18. For it keep only a lower-degree projection Π_p, p < q. If the coefficients are polynomials of degree q − p up to an error δ, then Π_p does not see u′ up to δ.
I estimate 10 to 30 minutes per elimination at degree 5 or 6. High harmonics and the region beyond the table are then done by hand: for k ≥ 1 one has ν|∇z|² + ε|D_tz|² ≥ k²Ω²|z|²/(|ū|²/ν + 1/ε) at every point (time average), which beats the strain where |S| is small.

## 10. The computations behind the numbers
**A direct solver on the whole exterior** (`gsolve.py`). It is the elimination of §8 applied to the linearised equation itself: from the cylinder to r = 700, harmonics 0–5 fully coupled (6–8 and 9–11 in further passes), net swirl and frequency included, any number of right-hand sides at once. One pass takes 2 to 5 minutes and reduces the residual by a factor of 10⁵ in its own space. Finer passes on annuli remove what is left. It corrects both the certificates and the orbit. A complete set of certificates now costs minutes instead of hours.

**The residuals are now measured on the whole exterior.** Test fields run over 1 < r < 300 and beyond, pass freely through the interface, and include net swirl (`certres4.py`, `baseres.py`). The angular resolution was refined until the numbers stopped changing. This showed several errors that the old checks could not see:
- *Interface.* With the exchange at r = 48 solved to 0.7 %, the glued certificates had residuals of order 1, because the x_i themselves are large. **My earlier view that a 1 % interface defect is harmless was wrong.**
- *Outer flow.* The new exterior solution (`osg2.py`: splines of degree 7 out to r = 10⁷, from an empty guess, exact potential tails) has a residual of 4·10⁻⁶, not 10⁻⁷ as I had believed. It is an angular discretisation error between r = 44 and 200.
- *Harmonics 9–11* were not exchanged between the two solutions. They added 1.8·10⁻⁵.
- *Functionals.* Their angular Fourier coefficients were computed with too few nodes and were wrong for |m| > 64.

All four are repaired.

| | before | now |
|---|---|---|
| ‖F(ū)‖_{Z′}, whole exterior | 2·10⁻⁵ | **3.0·10⁻⁷** |
| certificates: R², whole exterior, 35 functionals | above 1 | **0.043** |
| certificates: R², test fields in r < 48 only | 0.034 (907, 21 functionals) | 0.011 |

The orbit is now the interior solution, the exterior solution, their blend on 44 < r < 48, and seven small spline corrections. For the steady part beyond r ≈ 600 the residual is not covered by this check. It needs explicit asymptotics of the wake.

**Size of the explicit part.** ζ₄ = 181 in space-time L⁴; 85 % of it sits at r = 80–400. In the steady part ‖v₁‖₆ ≤ 62 and ‖v₂‖₃ ≤ 18 per unit |c|. Two directions dominate: the L² singular values are 1218, 244, 9, 7, …
The quadratic term was evaluated exactly on the 14 leading directions (`nl35.py`): b_XX = max_{|c|=1}‖N(Xc,Xc)‖_{Z′} = **1.13·10⁵**.

## 11. Does the inequality close?
Write the solution as v + 2Σβ_i^{1/2}c_ix_i with |c|² ≤ y(1−y) and ‖f‖ = 1 (`budget.py`). The quadratic term is at most

  b(1−R)² = max_y [4b_XX·y(1−y) + 9.13·‖v‖₄·2ζ₄√(y(1−y)) + 4.56‖v‖₄²],  R = 0.21.

The one constant I have not computed is the steady abstract part of Proposition S. Call it g₆ per unit of y and see how much is allowed.

| g₆ | b | allowed ‖F(ū)‖_{Z′} = 1/4b | margin over 3.0·10⁻⁷ |
|---|---|---|---|
| 0 | 2.6·10⁵ | 9.7·10⁻⁷ | 3.2 |
| 60 | 3.7·10⁵ | 6.7·10⁻⁷ | 2.2 |
| 120 | 5.3·10⁵ | 4.8·10⁻⁷ | 1.6 |
| 200 | 7.9·10⁵ | 3.2·10⁻⁷ | 1.05 |

I expect g₆ to be below 60, by comparison with the certificates (62 for the explicit part) and with g_v = 29.5. If only η = 0.22 is available in (A), as in the run with 6 harmonics, the allowed errors fall by about a quarter and the residual grows by at most 17 %. The margin is then 1.5 at g₆ = 60.
(The mixed frequency term δ∂_τṽ is left out. It is about 2 % of b, by the equation of ṽ.)

**Can the margin be improved?** The last two correction passes only brought 3.3·10⁻⁷ down to 3.0·10⁻⁷. What is left is spread out: 1.5·10⁻⁷ for test fields in r < 44, 2.3·10⁻⁷ for r > 48, about equally in harmonics 0, 1 and 2. A clear gain needs a finer spline space everywhere at once, not another local pass. (These residuals must be computed in double precision. In single precision the rounding of ψ in the overlap alone gives 4·10⁻⁶.)

## 12. Corrections to 907
- Its disc count of 21 leaves out fields with net swirl. The right count for the whole exterior is 28, with the multiplier of §7.
- Its estimate of about 5 further directions downstream should be 7.
- Its R² = 0.034 is right for test fields that vanish at r = 48, but says nothing about the interface or the outer flow.

## 13. What is still missing for a proof
1. **(A) for all fields**, not only splines: Lemma H, then the hand estimate for high harmonics and large r. The multiplier for k ≠ 0 should stop growing at r ≈ 600; the runs here let it grow. This is the largest piece.
2. **The far steady wake**: explicit asymptotics of ū beyond r ≈ 600, to third order, and the residual there.
3. **The constant g₆** and the traction constants in Proposition S.
4. **Interval arithmetic** for everything: the orbit, the certificates, their residuals, the eliminations, b_XX.
5. An independent check of the lemmas.

## 14. Next
Implement Lemma H for the form of §8. It decides whether (A) can be made rigorous at the present cost.

## Files
In `scripts/a908/`: `gsolve.py` (direct solver; `ORBIT=1` corrects the orbit), `gcount.py` (condition (A)), `gmodes2.py` (modes), `certres4.py` and `baseres.py` (residuals on the whole exterior), `certres2.py` (all |m| ≤ 272 inside r < 48), `gains35.py`, `nl35.py`, `budget.py`, `osg2.py` and `base2.py` (exterior flow), `oseen_const.py`, `swirl.py`. The orbit, its corrections, the modes and the certificates are too large for the repository and are kept with the session's output files.
