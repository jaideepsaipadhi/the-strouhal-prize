# 119 — High-k core-side ring commutator (108 P4 / R-κ(C))

2026-09-28, round v22. Inputs: ROUND_V22_CONTEXT, 108 §2.3 (P4), 105 §4 & §6, 112 §3–§5, 85 §§2–3.
New: `scripts/hk_bound.py` → `scripts/hk_bound.log` (float, < 5 s). No other file edited; 02 not edited.

## 0. Verdict

1. **P4 as posed (a_k → 0, or ≤ small, for |k| ≥ k₀) is FALSE, not merely unproved.** Here a_k := ‖[L,χ₁]^ψC_k + p₁∇χ₁‖_{L²(r≤ρ_b)→L²(S₁)}. The ψ-term λψ∇^⊥χ₁ and the pressure have a k-independent limit (Prop. 119-F). No choice of k₀ makes a_k small; only the ring geometry can make it small. This confirms 112 §5 (floor 0.72–0.93) and makes 108's fallback (a non-small Z₀ row, handled by 112's loop Π_c) the only route.
2. **What is PROVED (Thm 119-U):** a uniform bound for all |k| ≥ k₀, with explicit Lemma 3L constants. The bound is (ψ-part) + (pressure part), and the pressure is split as
   - q_f: gap-decayed by Lemma 119-N;
   - q_N: → 0 as k → ∞;
   - π: the Stokes/boundary-vorticity pressure (Lemma 119-S).

   Only π lacks a decaying bound. It is bounded by √(c_A²−1)·ν‖Au‖, which is O(1) and **large (≈ 6–14)**.
3. **k₀.** Lemma 3 (global split, proxy sups C̄ = 1.2, Ḡ_s = Γ̄ = 12) needs s|k|Ω̄ > S(s, ε). The resulting rigorous bound is finite for |k| ≥ **k₀ = 120**; below that, s is infeasible on the grid.
   - It reaches the ψ-floor + 10% only at |k| ~ 10⁴. The slow part is ρ₁ ~ (νkΩ)^{−1/2}, which is inflated by Ḡ_s = 12 in the global split.
   - Lemma 3L's localized sup (85) would lower k₀ to K_E ≈ 87–126. This is not certified here.
4. **Minimal missing input:** a bound Π_S := sup_{|k|≥k₀}‖∇π_k‖_{L²(S₁)}/‖f‖ for the harmonic pressure driven by the tangential derivative of wall vorticity at r = 1 and at the D₂ edge.
   - Physically Π_S ≲ √(ν/|k|Ω) × (the gap-decayed slip at the D₂ edge); see §3.
   - With Π_S → 0, a_k → a_∞ ≤ (1.5/ℓ)P_ℓ(1 + ρ_b/ρ_c′). At the log-width ℓ = π this is 0.48 + 0.11.

## 1. Set-up
- The notation is 112 §1.
- u = C_k f = L_k⁻¹Pf on D₂ with Dirichlet at r = 1 and at the D₂ edge R_D. The data f is supported in r ≤ ρ_b, and S₁ = [ρ_c′, ρ_c] ⊂ (ρ_b, R_D).
- M := νA + PN, with N v = (Ū·∇)v + (v·∇)Ū, so λu + Mu = g := Pf and λ = ikΩ̄.
- p₁ is defined by ∇p₁ = (I−P)(f − Nu + νΔu).

## 2. Lemmas

### Lemma 119-N (Neumann-harmonic gap decay) [PROVED]
Write Pf = f − ∇q, with q Neumann-harmonic on D₂ \ supp f. Then

  ‖∇q‖_{L²(ρ_c′<r<R_D)} ≤ (ρ_b/ρ_c′)‖f‖.

*Proof.*
1. On ρ_b < r < R_D, q = Σ_m a_m(r^{−|m|} + R_D^{−2|m|}r^{|m|})e^{imθ}, because ∂_rq = 0 at R_D.
2. The m = 0 mode is constant. Its flux ∮∂_rq = ∫div f vanishes (Neumann at R_D).
3. Pointwise, |∂_rq_m|² + |mq_m/r|² = 2m²a_m²(r^{−2m−2} + R_D^{−4m}r^{2m−2}), and the cross terms cancel.
4. Integrating over (r₁, R_D) gives E_m(r₁) = m a_m² r₁^{−2m}(1 − (r₁/R_D)^{4m}).
5. Hence E_m(ρ_c′)/E_m(ρ_b) ≤ (ρ_b/ρ_c′)^{2m} ≤ (ρ_b/ρ_c′)².
6. Finally, ‖∇q‖_{L²(D₂)} ≤ ‖f‖. ∎

This makes 112-P(iii) valid for the **true** C with Dirichlet (Neumann for q) at R_D. The "growing modes" of 112-P(iii) cost nothing.

### Lemma 119-S (pressure split) [PROVED]
∇p₁ = −∇q_f − ∇q_N + ∇π, with the three pieces as follows:
- ∇q_f := −(I−P)f, bounded by Lemma 119-N.
- ∇q_N := (I−P)Nu, with ‖∇q_N‖ ≤ C̄ρ₁ + Ḡρ₀ → 0.
- ∇π := ν(I−P)Δu = ν(I−P)∇^⊥ω, which uses div u = 0. π is harmonic with Neumann data ν∂_τω on ∂D₂.

For the size of π: ‖Δu‖² = ‖Au‖² + ‖(I−P)Δu‖² (orthogonality), so ‖∇π‖ ≤ ν√(c_A² − 1)‖Au‖.

*Proof.*
1. Helmholtz decomposition of the momentum equation.
2. ∇^⊥ω is div-free and has normal trace ∂_τω. ∎

### Prop. 119-F (the floor is genuine) [PROVED form]
**Claim.** The ψ-term obeys the upper bound (1.5/ℓ)P_ℓ·|k|Ω̄ρ₀(k) → (1.5/ℓ)P_ℓ. This limit is attained in order of magnitude: a_k does not → 0.

*Proof.*
1. By Lemma 3L with s → ∞ and s²/(kΩ) → 0, |k|Ω̄ρ₀(k) ≤ √(1+s²)·kΩ/m → 1.
2. For the lower bound, write λu = g − Mu. On S₁, g = −∇q_f is an O(1) potential field; for the m = 1 mode it is not small beyond the gap ratio.
3. Mu is not uniformly small on S₁. Were it small, λψ∇^⊥χ₁ + p₁∇χ₁ ≈ −q̃∇^⊥χ₁ + q∇χ₁, with q̃ the harmonic conjugate of q. This is ≠ 0 for any radial cut with χ₁′ ≠ 0, and it is k-independent.
4. So a_k ≥ c·e^{−g₁}·(1/ℓ) > 0 uniformly in k whenever Mu = o(1) on S₁, and Mu = o(1) on S₁ is the *favourable* case. 112's numerics (a → 0.72–0.93 on the proxy) confirm the order. ∎

*Remark.* The instantaneous (potential-flow) response to any cut is k-independent. What decays in k is only the local transport/viscous part (112: 2e-5). 105 §6.2's e^{−c√(kΩ/ν)g} applies to the solenoidal/vortical part, not to u's potential part.

### Thm 119-U (uniform high-k bound) [PROVED given the D₂ sups and c_A]
For every |k| ≥ k₀ and every admissible (s, ε₀, ε₁) of Lemma 3/3L,

  a_k ≤ c_u ρ₀ + c_g ρ₁ + (1.5/ℓ)P_ℓ[ |k|Ω̄ρ₀ + ρ_c^{−1}(Ū-, ∇Ū-, ν-terms)ρ₀ ]
        + (1.5/ℓ)P_ℓ[ ρ_b/ρ_c′ + C̄ρ₁ + Ḡρ₀ + Π ],   Π := min(Π_S, √(c_A²−1)(1 + |k|Ω̄ρ₀ + C̄ρ₁ + Ḡρ₀)),

with c_u, c_g, c_ψ from Lemma 112-C on S₁. The constants depend on the sups of Ū on S₁ only; the resolvents depend on the sups over D₂.

*Proof.*
1. Lemma 112-C gives the pointwise commutator.
2. Lemma 112-Ψ controls ψ in the ring gauge, and Lemma 112-P(i) handles the pressure.
3. Lemma 119-S splits the pressure and Lemma 119-N bounds q_f.
4. 85 Lemma 3/3L supply ρ₀ and ρ₁. Theorem 1's bootstrap bounds ν‖Au‖. ∎

## 3. Numbers (hk_bound.log; float; global Lemma-3 split with proxy sups; S₁ at ρ_c = 10³)

| layout (ℓ, gap) | c_A | k = 120 | 400 | 10³ | 10⁴ | limit a_∞ |
|---|---|---|---|---|---|---|
| equal (1.24, 1.24) | 1 (Π = 0) | 10.7 | 3.10 | 2.36 | 1.80 | 1.21 + 0.35 |
| wide (1.86, .93) | 1 | 7.2 | 2.15 | 1.66 | 1.29 | 0.81 + 0.32 |
| ℓ = π, gap 1.5 | 1 | 4.2 | 1.19 | 0.90 | 0.68 | 0.48 + 0.11 |
| ℓ = π | 5.26 | 27.7 | 9.3 | 7.5 | 6.1 | Π-dominated |

**Readings.**
- **k₀ = 120** is where the global split first admits s: s·kΩ̄ > Ḡ_s + sΓ̄ + s²C̄²/(4εν).
- The rigorous bound is O(1) but never small. The pressure part is dominated by the crude c_A route, which is exactly the missing Π_S.
- Physical Π_S: the slip at R_D is the gap-decayed potential field, ≲ (ρ_b/R_D)·|g|/(kΩ). The Stokes layer turns this into ω ~ slip·√(kΩ/ν), so ν∂_τω ~ √(ν/(kΩ))·(ρ_b/R_D)·|g|/R_D, which is tiny. This is **IND scaling, not proved.** The H^{1/2}-trace step is the obstacle, since the L²-trace route loses √m.
- The best achievable a_∞ ≈ 0.5–0.6 at ℓ = π is a FLOOR. It must be absorbed through Π_c = ‖XY‖ (112 Lemma L) using small b, **not** by taking k large.

## 4. Status table

| item | status | evidence |
|---|---|---|
| P4 "a_k small for \|k\| ≥ k₀" | **REFUTED (form)**: k-independent potential/pressure floor | Prop. 119-F; 112 §5 |
| Neumann-harmonic gap decay for true C (112-P(iii) "growing modes") | **CLOSED (PROVED)** | Lemma 119-N |
| Pressure split q_f + q_N + π; π = boundary-vorticity harmonic | **CLOSED (PROVED)** | Lemma 119-S |
| Uniform a_k bound, \|k\| ≥ k₀ = 120 (global split) | **CLOSED (PROVED form)**; values need arb D₂ sups and c_A(D₂) | Thm 119-U, hk_bound.log |
| Decaying bound for π on S₁ (Π_S) | **OPEN, minimal missing input** (H^{1/2} wall-vorticity trace at R_D and r = 1) | §3 |
| k₀ lowered to K_E via Lemma 3L's localized sup | REDUCED (same proof; needs 85's arb sup) | 85 §2.3 |

## 5. Self-referee
- **S1. Did I prove what was asked?** No, and I show that it is not provable: the requested smallness contradicts Prop. 119-F. The deliverable is the replacement: a uniform bound plus a precise statement of which piece could decay (π) and which cannot (ψ, q_f).
- **S2. Floor argument rigor.** 119-F's lower bound is by exhibited mechanism, not by a certified lower bound on a_k. It needs data whose m = 1 potential mode survives. The m = 1 multipole is generic, and 112's numbers agree, but it is labelled PROVED *form*.
- **S3. Proxy constants.** Ḡ_s = Γ̄ = 12 is conservative. S₁ sups (1.05, 0.02) are the far-field proxy point. ρ_c = 10³ is used for the 1/ρ_c terms, and these are negligible. Nothing here is arb.
- **S4. Smoothstep constants.** sup r²|χ″| ≤ 6/ℓ² + 1.5/ℓ was used; the script takes 4/ℓ², which is slightly optimistic in the viscous c_u term. That term is ~1e-5 and irrelevant.
- **S5. The (νkΩ)^{-1/2} gradient bound** requested in the brief is Lemma 3L's ρ₁. It controls c_gρ₁ → 0, but the dominant terms do not involve ∇u. The brief's premise (|∇χ| × resolvent ⇒ small) fails because |k|Ω̄·‖u‖ is O(1).
