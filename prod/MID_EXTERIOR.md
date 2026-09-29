# MID_EXTERIOR — Lemmas A and C in the NK norms (middle team, item mid-exterior, prefix mid_ext_)

This item is pure mathematics. The only computation was a few-second mpmath evaluation of closed-form constants (§5). Nothing was run on orbit data. There is no MORNING_RUNS entry.

Conventions follow ASM_THEOREM §9.1/§9.2:
- ν = 0.04, Ω ≈ 0.3825 (the FD value, INDICATIVE).
- W = √(1+r)·√(1+r−x₁).
- The X seminorms, with harmonic weight ρ ≥ 1, are:
  - a = Σρ^{|k|} sup W|∇ψ_k|
  - b = Σρ^{|k|} sup W²|∇ω_k|
  - d = Σ_{k≠0} ρ^{|k|}|k| sup W³|ω_k|
  - ‖·‖_X is their sum, plus |Ω|.
- Y is defined per harmonic:
  - k ≠ 0: sup W³|f_k|.
  - k = 0: div form, f₀ = ∇·g ⊕ ℝ(mass), with ‖f₀‖ = sup W²|g|.
- χ_R = 1_{r>R}, and x̄^osc = (x̄_j)_{j≠0}.

Status tags: PROVED means complete as written here. REDUCED means reduced to a named 1-D quantity that has a stated rigorous enclosure method. INDICATIVE means an order-of-magnitude figure only.

---

## 0. Two corrections to the existing Lemma A (ROUTE_B_MATH / CRUSH §3 / ASM tree N5.6)

**C1 (structure).**
- "K_ext·A₁²·b_in" is added to ‖L₀⁻¹‖ in Prop. D. This is not an operator bound.
- In DF(x̄), the exterior Reynolds coupling k=0 ← k=±1 is **linear** in the perturbation h, with coefficient x̄_{±1}. It has size ∝ A₁, not A₁².
- A₁² appears only in the **residual** F(x̄) (the orbit's own exterior Reynolds stress), and there it is measured in Y, not as an interior velocity.
- So Lemma A splits into A-op (§1, goes into Z₀/η) and A-res (§2, goes into Y_NK).

**C2 (norm).**
- The old K_ext is a sup of interior velocity. That is not an X or Y quantity, so it cannot enter the NK inequality as written.
- The old bound also only covered |x| ≤ R₀/2 (risk R2).
- In the NK norms, no response integral is needed. The response is carried by ‖A‖, and the lemma only has to bound the coupling operator X → Y. This removes R2 entirely.

---

## 1. Lemma A-op (exterior harmonic coupling as an operator X → Y) — PROVED

Let B(h,k) = J(h_ψ,k_ω) + h_Ω∂_s k_ω, with J(ψ,ω) = ∇^⊥ψ·∇ω = ∇·(ω∇^⊥ψ). Define the exterior seminorms of the approximate orbit:

  E^ω_j(R) = sup_{r>R} W³|ω̄_j|,  E^ψ_j(R) = sup_{r>R} W|∇ψ̄_j|,  E^∇_j(R) = sup_{r>R} W²|∇ω̄_j|.

**(i) k = 0 target (Reynolds stress, the old Lemma A).** For h ∈ X, the flux

  g = χ_R Σ_{j=±1} (ω̄_j∇^⊥h_{ψ,−j} + h_{ω,−j}∇^⊥ψ̄_j)

satisfies

  ‖∇·g‖_{Y₀} ≤ K_A(R)·‖h‖_X,  **K_A(R) = ρ⁻¹(1+R)⁻¹·max(E^ω_1(R), E^ψ_1(R)).**

Proof.
- Pointwise, W²|g| ≤ W⁻²[(W³|ω̄_j|)(W|∇h_ψ|) + (W|∇ψ̄_j|)(W³|h_ω|)].
- For r > R, W⁻² = (1+r)⁻¹(1+r−x₁)⁻¹ ≤ (1+R)⁻¹, because 1+r−x₁ ≥ 1.
- The Wiener step uses ρ^{0} ≤ ρ^{−1}·ρ^{|−j|}. Also |x̄_{−1}| = |x̄_1|, since the field is real.
- Only j ≠ 0 enters, so referee caveat E1 (no W|ω₀| in X) does **not** apply.
- **Mass.** ∇·(χ_R g) is a distribution in Y₀ with zero ℝ-component. Two reasons: (a) χ_R = 0 at the wall; (b) |g| ≤ C W⁻², so the flux through |x| = ρ' tends to 0 (MID_NORMS). The cut is placed on the **flux**, not on f, so it creates no surface-mass leftover. ∎

**(ii) All harmonic targets (this closes ASM_SCHUR's missing η_coup, "k ≥ 1 ← k = 0, ±2 for r > R", for the j ≠ 0 part).**

  ‖χ_R[B(x̄^osc,h) + B(h,x̄^osc)]‖_Y ≤ K_B(R)‖h‖_X,

  K_B(R) = Σ_{j≠0} ρ^{|j|} max(E^ψ_j, E^∇_j, (1+R)⁻¹E^ω_j).

The proof is the §9.1 bilinear estimate restricted to r > R:
- For k ≠ 0 targets: W³|∇ψ̄_j||∇h_ω| ≤ E^ψ_j·(W²|∇h_ω|), and W³|∇h_ψ||∇ω̄_j| ≤ E^∇_j·(W|∇h_ψ|).
- For the k = 0 target: part (i).
- The Ω∂_s term does not involve the cut. ∎

**(iii) The mean flow cannot be cut.**
- For j = 0, E^ψ_0(R) = sup_{r>R} W|∇ψ̄₀| is **O(1) and does not decay in R**. On the wake axis, |∇ψ̄₀| ~ r^{−1/2} and W ~ r^{1/2}.
- So any truncation that replaces U by e₁ beyond R makes an O(1) error in these norms. This is the rigorous version of the D3-q k=0 failure.
- **Design consequence (for spec_/nk_/asm_):** the truncated operator T_R must keep the full mean flow (Oseen + drag Oseenlet + remainder) outside R. Only the oscillating coefficients x̄^osc may be cut, and those are what K_A and K_B measure.

**Use in NK.** With A the approximate inverse of the cut operator, the exterior part of Z₀ is ≤ ‖A‖_{Y→X}·K_B(R). Prop. D becomes ‖L⁻¹‖ ≤ b/(1 − η_in − b·K_A), which replaces "+K_ext A₁² b_in".

---

## 2. Lemma A-res (exterior Reynolds stress of x̄ in the residual) — PROVED

  ‖χ_R B(x̄^osc, x̄^osc)‖_Y ≤ Σ_{j+l=k, j,l≠0} ρ^{|k|}[...] ≤ (Σ_{j≠0} ρ^{|j|}E^ψ_j)·(Σ_{l≠0} ρ^{|l|}max(E^∇_l,(1+R)⁻¹E^ω_l)).

This is the only place where A₁² appears. It is a Y_NK contribution, and it is needed only if x̄ outside R is defined by the linear exterior representation (§3). The proof is the same as §1.

---

## 3. Enclosure of the exterior seminorms E_j(R) — REDUCED to named 1-D quantities

**Setting.** Assume x̄_j (j ≠ 0) is represented in r > R, as the Oseen DtN rows prescribe, by exact modes of the periodic Oseen operator about e₁:

  ω̄_j = e^{x₁/2ν} Σ_{|m|≤M} a_m^{(j)} K_m(β_j r) e^{imθ},  β_j = √(1 + 4iνjΩ)/(2ν).

This is exact: with ω = e^{x₁/2ν}φ, the equation ijΩω + ∂₁ω = νΔω becomes Δφ = β_j²φ.

Define the constants:
- b_j = Re β_j
- c_j = b_j − 1/(2ν) = (Re√(1 + 4iνjΩ) − 1)/(2ν) > 0, the wake decay rate (≈ νj²Ω²)
- X_R = b_j R

**Lemma 3.1 (Bessel monotonicity) — PROVED.** For real m and x > 0, let Λ_m(x) := √x e^x K_m(x).
- Λ_m is decreasing if |m| > 1/2, constant √(π/2) if |m| = 1/2, and increasing to √(π/2) if |m| < 1/2.
- Proof: K_m(x) = √(π/2x) e^{−x} Γ(m+½)⁻¹ ∫₀^∞ e^{−t} t^{m−½} (1 + t/2x)^{m−½} dt. The integrand is monotone in x, with the sign of m − ½. ∎
- Also |K_m(z)| ≤ K_m(Re z) for Re z > 0, from K_m(z) = ∫₀^∞ e^{−z cosh t} cosh(mt) dt.
- Hence, for r ≥ R: |K_m(β r)| ≤ Λ*_m e^{−b r}(b r)^{−1/2}, with **Λ*_m := max(Λ_m(X_R), √(π/2))**.

**Corollary 3.2 (vorticity) — PROVED.**
- Pointwise bound: |ω̄_j(x)| ≤ S_j·(b_j r)^{−1/2} e^{−c_j r} e^{−(r−x₁)/2ν}, with S_j := Σ_m |a_m^{(j)}| Λ*_m.
- Since sup_{s≥0}(1+s)^{3/2}e^{−s/2ν} = 1 when 3ν ≤ 1:

  **E^ω_j(R) ≤ S_j b_j^{−1/2} · F_j(R),  F_j(R) := sup_{r≥R} (1+r)^{3/2} r^{−1/2} e^{−c_j r}.**

- F_j is attained at max(R, r_j*), where r_j* = [(1−c) + √((1−c)² − 2c)]/(2c) is the larger root of 2c r² − 2(1−c) r + 1 = 0.

**Corollary 3.3 (∇ω) — PROVED.**
- Use ∇[e^{x₁/2ν}K_m(βr)e^{imθ}] and K_m' = −(K_{m−1} + K_{m+1})/2.
- This gives |∇ω̄_j| ≤ e^{x₁/2ν}Σ|a_m|[(1/2ν)|K_m| + |β|(|K_{m−1}| + |K_{m+1}|)/2 + (|m|/r)|K_m|].
- Bound each K term by Lemma 3.1. Then E^∇_j(R) ≤ S^∇_j b_j^{−1/2} F^∇_j(R), where F^∇_j = sup_{r≥R}(1+r)r^{−1/2}e^{−c_j r} (the same closed-form maximiser method).

**Lemma 3.4 (weighted Biot–Savart for exponentially localised exterior vorticity) — PROVED.**
Let u = ∇^⊥Δ⁻¹(χ_R ω) with |ω(y)| ≤ Q(|y|)e^{−(|y|−y₁)/2ν}. Then for |x| = r ≥ 1:

  |u(x)| ≤ (1/2π)[2M/r + 2π S(r/2) + M(r/2)],

where
- M(ρ) = ∫_{|y|>max(ρ,R)}|ω|, M = M(0)
- S(ρ) = sup_{|y|>max(ρ,R)}|ω|

Proof: split the domain into |y| ≤ r/2, the unit ball around x, and the rest.

Integrate over the angle using 1 − cos θ ≥ 2θ²/π²:

  ∫_{−π}^{π} e^{−r(1−cosθ)/2ν} dθ ≤ π^{3/2}√(ν/r).

With Q(s) = S_j(b s)^{−1/2}e^{−c s}, this gives the closed form

  **M(ρ) ≤ π^{3/2}√ν S_j b^{−1/2} e^{−c·max(ρ,R)}/c.**

So E^ψ_j(R) ≤ √2 sup_{r≥R}(1+r)|u| + (harmonic part). The harmonic part is Σ_{m≥1} explicit r^{−m−1}-terms plus the circulation term Γ_j/(2πr), and each is bounded by √2(1+R)/R times its coefficient. Every term is a closed-form 1-D sup. ∎

**Rigorous evaluation method.** a_m^{(j)} are finite data of x̄. Λ_m(X_R) is evaluated by an Arb/mpmath-iv K_m enclosure at one point per m. F_j comes from the closed-form maximiser. The whole enclosure costs O(M) interval Bessel evaluations, which takes seconds; it is not proposed as a run. It has **one precondition** (flag F1 below).

---

## 4. Lemma C (ψ-row multipole / truncation tail) — PROVED form, with a quantitative correction

**4.1 Exact ψ-DtN (PROVED).** Let ψ_n, ω_n be the angular Fourier components in r > R. The decaying exterior solution of Δψ = −ω satisfies, exactly at r = R:

  ∂_rψ_n + (|n|/R)ψ_n = 𝒞_n[ω] := R^{|n|−1} ∫_R^∞ s^{1−|n|} ω_n(s) ds   (n ≠ 0),

  ∂_rψ₀ = −R⁻¹∫_R^∞ s ω₀(s) ds.

Derivation: the Green solution is ψ_n = (2|n|)⁻¹[r^{−|n|}∫_R^r s^{|n|+1}ω_n + r^{|n|}∫_r^∞ s^{1−|n|}ω_n] + A r^{−|n|}. Evaluating at R gives ψ_p(R) = R^{|n|}J/2|n| and ψ_p'(R) = R^{|n|−1}J/2.

The harmonic row "∂_rψ + |n|ψ/R = 0" therefore has error **exactly 𝒞_n**, the non-harmonic companion. This is the rigorous content of Lemma C's ψ part. It is also the mechanism that D3-q round 2 identified numerically.

**4.2 Size (PROVED).**
- |𝒞_n| ≤ (2πR)⁻¹ ∫_{r>R}|ω| = M/(2πR), uniformly in n.
- With Lemma 3.4: |𝒞_n| ≤ **(π/2)·A_ω √(ν/(πR)) / c_j**, where A_ω := S_j(bR)^{−1/2}e^{−cR} is the trace-amplitude bound at r = R. (The factor π/2 comes from the crude angular bound; the sharp form is M/(2πR). The table lists √(ν/(πR))/c_j; multiply by π/2 for the rigorous bound.)
- So Lemma C's R^{−1/2} rate is correct, **but the constant is 1/c_j**:

| j | c_j | 1/c_j | √(ν/(πR))/c_j at R=25 |
|---|---|---|---|
| 1 | 0.00585 | 171 | **3.86** |
| 2 | 0.0233 | 43 | 0.97 |
| 3 | 0.0521 | 19 | 0.43 |
| 5 | 0.142 | 7.0 | 0.16 |
| 10 | 0.528 | 1.9 | 0.043 |

- For j = 1, 2 the harmonic ψ-row error is **not small** at R = 25. It is 3.9× the trace amplitude. The asymptotic regime needs R ≫ 1/c₁ ≈ 170.
- For j = 0, c = 0 and M = ∞, since W⁻¹-decay gives ∫|ω| ~ ∫dr. The k=0 companion is unbounded, which is the D3-q failure.

**4.3 Recommendation (math, PROVED to give zero error).** Put 𝒞_n **into** the ψ-row exactly: it is linear in the exterior ω-modes, which the ω-DtN already parametrises. Then the ψ-row truncation error vanishes identically, and Lemma C's ψ part costs nothing. Do not bound it. For k = 0 this is exactly the Oseenlet/drag column plus the div-form mass of ASM §9.2.

**4.4 ω-row (angular truncation) — REDUCED, with a conditioning flag.**
- The exact ω-DtN in physical angular modes is Λ_ω = e^{z cosθ} ∘ diag(μ_m) ∘ e^{−z cosθ}, with z = R/2ν = 312.5 at R = 25 and μ_m = βK_m'(βR)/K_m(βR).
- It is **not** band-diagonal: e^{±z cosθ} has Fourier coefficients I_n(z), which are flat up to |n| ~ z.
- Exact identity (PROVED): e^{z cosθ}∂_θ e^{−z cosθ} = ∂_θ + z sinθ =: 𝒟_z.
- So if μ_m = Σ_{i<I} γ_i(βR) m^{2i} + ρ_I(m) (Debye expansion in m²/(βR)², valid for |m| ≪ βR), then

  Λ_ω = Σ_{i<I} γ_i(−𝒟_z²)^i + e^{z cosθ} ρ_I e^{−z cosθ}.

- The polynomial part maps band-limited traces to band-limited ones (+2i modes). It is exact and local.
- The remainder needs Olver's Debye error bounds (named; Olver, *Asymptotics and Special Functions*, Ch. 10 §7). Its size in the weighted trace norm is NOT yet bounded: the conjugation can amplify by up to e^{2z} on upstream modes. This is ESTIMATE-level and stays open.
- The FD "E_m = O(m⁴z⁻²)" bound (CRUSH §2) concerns the FD radial Riccati and does **not** transfer to the spectral rows.

---

## 5. Key numbers (closed-form constants evaluated in seconds; amplitudes INDICATIVE)

- Decay rates c_j and 1/c_j: see the table in §4.2.
- r₁* = 169.6. Because r₁* > 25, **the sup defining E^ω_1(25) is attained at r ≈ 170, outside the certificate domain**. F₁(169.6)/F₁(25) = 2.77. For j = 2 the factor is 1.10, and for j ≥ 3 it is 1.
- Λ_m(312.5) = 1.2528 (m=0), 1.2548 (m=1), 1.470 (m=10), 3.14 (m=24), 49.3 (m=48). So M ≲ 24 keeps Λ* ≤ 3.2.
- **INDICATIVE consequence (quantitatively the most important finding).** Take the ROUTE_B indicative A₁ ≈ 0.185 at r = 25, with vorticity amplitude A_ω ~ A₁/√(νR) ≈ 0.19. Then:
  - K_A(25) ≈ ρ⁻¹(26)⁻¹·E^ω_1 ≈ ρ⁻¹·√26·2.77·A_ω ≈ **2.7/ρ**.
  - With ‖A‖ ~ 30–75, **b·K_A ≫ 1**. The exterior harmonic coupling in the §9.1 weights is **not perturbative at R = 25**.
  - For R ≥ r₁*: K_A(R) ≈ √(1+R)·A_ω(R) ≈ 0.95·e^{−c₁(R−25)} (for ρ = 1). To get b·K_A ≤ 0.1 with b = 50, one needs c₁(R−25) ≳ 6.1, i.e. **R ≈ 1.1·10³**.
  - Harmonics j ≥ 2 decay about j² times faster, so j = ±1 is binding.
- The old claim "K_ext(25) A₁² ≈ 0.08" measured a different (interior-velocity, quadratic) quantity and is superseded.

**Levers (math, for asm_/forward team).**
- (a) Take ρ larger. K_A scales as ρ⁻¹, but ρ also multiplies interior couplings.
- (b) Use a W-weight for ω_{±1} lighter than W³, e.g. W^{1+ε}. This breaks the §8.4 product balance for J(ψ₀, ω_k) unless the Y_k weight is lowered in step. Needs a redo of §8.4 per harmonic.
- (c) Keep x̄_{±1} exactly in the exterior operator: the cut operator is linear with the known exterior modes (§3 representation). Then K_A applies only to j with |j| ≥ 2, where c₂R ≈ 0.58 and the factor 1.10 gives K ≈ 1/4 of the j=1 value times |ω̄₂|/|ω̄₁| (≈0.12, INDICATIVE). That is the most promising lever.

---

## 6. Flags

- **F1.** The enclosure in §3 uses the exterior coefficients a_m^{(j)}. Recovering them from a trace involves e^{−R cosθ/2ν} ~ e^{±312}, which amplifies upstream round-off catastrophically. spec_/nk_ must carry the a_m as primary unknowns (or in a scaled form), never recover them from traces. Until then, S_j is not rigorously evaluable.
- **F2.** S_j is an ℓ¹ sum over m. It may overestimate the sup by up to ~√M–M.
- **F3.** §1(iii): the mean flow must stay in T_R. Any cut of U is an O(1) error in the NK norms.

## 7. Status summary

| piece | status |
|---|---|
| A-op, k=0 target: K_A = ρ⁻¹(1+R)⁻¹max(E^ω₁,E^ψ₁) | PROVED |
| A-op, all targets (η_coup, j≠0): K_B | PROVED |
| A-res (A₁² residual in Y) | PROVED |
| mean flow cannot be cut (O(1)) | PROVED |
| E^ω, E^∇, E^ψ enclosures via Λ*_m, F_j, closed-form M(ρ) | REDUCED (needs a_m^{(j)}: F1) |
| Lemma C ψ-row: exact companion 𝒞_n; bound A_ω√(ν/πR)/c_j | PROVED; recommend including it exactly (zero error) |
| Lemma C ω-row, spectral: conjugated Debye form | structure PROVED; remainder OPEN |
| K_A(25) ≈ 2.7/ρ, so R ~ 10³ or lever (c) | INDICATIVE |
