# mid-coern-exterior-far (mid_coernf_) — Oseen far-field tail for r > R

Purpose: replace the vacuous exterior part of N5.4. On r ≥ 1 we have β = ∞, because r²s/ν ~ 53 r in the Oseen wake. Pure mathematics; no runs.

Notation:
- ν = 0.04, U = e₁ + w.
- Far field decomposition: w = w_pot + w_wk. The potential/off-wake part obeys |w_pot| ≤ C_p/r and |∇w_pot| ≤ C_p/r². The wake part obeys |w_wk| ≤ A r^{-1/2} and |∇w_wk| ≤ A ν^{-1/2} r^{-1}, and is supported in the parabolic wake |x₂| ≲ √(νr), x₁ > 0. These are the Babenko/Lemma-V profiles (GALDI_B §8–9); per GALDI_B §9 they are not re-cited here.
- Tail norm T: ‖v‖_T = ‖∇v‖ = ‖ζ‖_{L²}. Data lie in T' = Ḣ^{-1}.
- The Fourier transform is unitary.

## 1. The Oseen space Z_k (PROVED)

**Symbol.** For harmonic k, m_k(ξ) = i(kΩ + ξ₁) + ν|ξ|². The Leray projection commutes with it, and the pressure drops out on the divergence-free space.

**Norms.**
- ‖v‖²_{Z_k} = ∫ |m_k| |v̂|² dξ.
- ‖f‖²_{Z_k'} = ∫ |f̂|² / |m_k| dξ.

**(Z1) Isometric inf–sup, whole plane.** Let O_k be the operator with symbol m_k. Test with ŵ = (m_k/|m_k|) v̂. Then

  ⟨O_k v, w⟩ = ‖v‖²_Z  and  ‖w‖_Z = ‖v‖_Z.

So O_k : Z_k → Z_k' is an isometric isomorphism.

This is the non-energy estimate that the quadratic form cannot give. mid_coerx §3 showed the form itself fails at k = 0.

**(Z2) Compatibility with T.** Because |m_k| ≥ ν|ξ|²:
- ‖v‖²_Z ≥ ν ‖∇v‖²
- ‖f‖²_{Z'} ≤ ν^{-1} ‖f‖²_{Ḣ^{-1}}

Hence any bound ‖L^{-1}‖_{Z'→Z} ≤ M gives ‖L^{-1}‖_{T'→T} ≤ M/ν. With M = 1/(1−η) this is exactly the N5.4 form, with 1/μ replaced by 1/(ν(1−η)).

**(Z3) Anisotropy of divergence-free fields.** Since v̂ ⊥ ξ, we have |v̂₂| = (|ξ₁|/|ξ|) |v̂|. It follows that

  ‖|D|^{1/2} v₂‖² = ∫ (ξ₁²/|ξ|) |v̂|² ≤ ∫ |ξ₁| |v̂|² ≤ ‖v‖²_{Z_0}.

Combined with Kato–Herbst (C_H² = Γ(1/4)²/(2Γ(3/4)²) = 4.3769, evaluated):

  ∫ |v₂|²/|x| ≤ 4.377 ‖v‖²_{Z_0}.

The same bound fails for v₁, because at ξ = (0, η) the symbol is |m| = νη² ≪ |ξ|. This is exactly the wake.

**(Z4) Parabolic Sobolev embedding.** Z_0 ⊂ L^{6,2}(R²), with a finite constant S.

Proof. The sublevel set {|m_0| < s} lies inside {|ξ₁| < s, |ξ₂| < (s/ν)^{1/2}}, so |{|m_0| < s}| ≤ 4 s^{3/2} ν^{-1/2}. Therefore

  ‖|m_0|^{-1/2}‖_{L^{3,∞}} ≤ (4/√ν)^{1/3}.

Write v̂ = |m_0|^{-1/2} g with ‖g‖₂ = ‖v‖_Z. O'Neil's inequality gives v̂ ∈ L^{6/5,2}. The Lorentz form of Hausdorff–Young (real interpolation of L¹→L^∞ and L²→L²) then gives v ∈ L^{6,2}. ∎

S is finite but has **not** been evaluated: the interpolation constants are not explicit. It is at most (4/√ν)^{1/3} times the product of the O'Neil and Hausdorff–Young–Lorentz constants.

For k ≠ 0 the embedding is stronger: |m_k| ≥ c_k := min(|k|Ω/2, νk²Ω²/4) (MID_DTN_TRANSFER). So ‖v‖²_{L²} ≤ ‖v‖²_{Z_k} / c_k.

## 2. The perturbation bound on r > R (PROVED, conditional on the profiles)

Let B v = 1_{r>R}[(w·∇)v + (v·∇)w]. For φ ∈ Z, Lorentz–Hölder together with (Z2) and (Z4) gives

  |⟨Bv, φ⟩| ≤ η(R) ‖v‖_Z ‖φ‖_Z,

where

  η(R) ≤ c_H [ S ν^{-1/2} ‖w 1_{r>R}‖_{L^{3,∞}} + S² ‖∇w 1_{r>R}‖_{L^{3/2,∞}} ].

Distribution-function computations (exact, by hand):

| piece | ‖w 1_{r>R}‖_{L^{3,∞}} | ‖∇w 1_{r>R}‖_{L^{3/2,∞}} |
|---|---|---|
| potential | ≤ π^{1/3} C_p R^{-1/3} | ≤ π^{2/3} C_p R^{-2/3} |
| wake | ≍ A ν^{1/6} | ≍ A ν^{-1/6} |

The potential entries **decay** in R. The wake entries are **R-independent**.

**Theorem F (k = 0 exterior tail, conditional).** Suppose η_wk + O(R^{-1/3}) < 1, where η_wk = c_H(S A ν^{-1/3} + S² A ν^{-1/6}) × (profile constants). Then the whole-plane far-field operator O_0 + B is invertible Z_0' → Z_0 with norm ≤ 1/(1−η). By (Z2), the T'→T norm is ≤ 1/(ν(1−η)).

**Theorem F_k (k ≠ 0).** Use ‖v‖_{L²} ≤ c_k^{-1/2}‖v‖_Z in place of (Z4). Then

  η_k(R) ≤ c_k^{-1} A ν^{-1/2} R^{-1} + ν^{-1/2} c_k^{-1/2} (A R^{-1/2} + C_p R^{-1}),

which is O(R^{-1/2}). This matches the rate in D3_EXTERIOR and the frozen-U measurement in D3-q.

## 3. Obstruction at k = 0 (PROVED for this bound; sharpness PLAUSIBLE)

The dominant Oseen terms ν∂₂² and ∂₁ are invariant under the parabolic dilation x₁ → λ²x₁, x₂ → λx₂. The wake profile (A r^{-1/2}, lateral width √(νr)) is invariant under the same dilation. That is why the wake norms in §2 do not depend on R.

Consequences:
- **No choice of R makes the k = 0 far-field perturbation small.** The smallness parameter is the wake amplitude, A/√ν. Using the Oseen drag profile A = F/(2√(πν)) with F = C_D/2 ≈ 0.7 gives A ≈ 0.99 and **A/√ν ≈ 4.9** (INDICATIVE: C_D ≈ 1.4 is assumed, not certified). This is not small.
- The same scaling explains the k = 0 findings of D3-q, where the error does not decay and b(R) is log-divergent. It also explains the failure of the mid_coerx §3 quadratic form.

Sharpness, meaning that the true operator norm of B, and not only this bound, stays O(1): PLAUSIBLE. It is supported by the dilated-test-function heuristic and by the D3-q numbers. It is not proved.

## 4. Gluing annulus ↔ exterior (NEGATIVE result, PROVED for isotropic cutoffs)

Take a smooth cutoff χ with transition on [R, 2R] and |∇χ| ≤ 1.5/R. Its commutator with O_0 contains (∂₁χ)v and 2ν∇χ·∇v.

In Z_0 → Z_0', by Lorentz–Hölder (Z4):
- ‖∂₁χ‖_{L^{3/2}} = (1.5/R)(3πR²)^{2/3} ∝ R^{1/3}.
- The ν-term is ∝ ν^{1/2} R^{1/3}.

Both grow with R. So a partition-of-unity parametrix does not close the annulus-to-exterior gap at k = 0. The gluing must be done by an exact interface operator, i.e. the steady Oseen DtN or a force split, as in D3_EXTERIOR round 2.

For k ≠ 0, the L² control removes the growth: the commutator is ≤ 1.5 R^{-1}(c_k^{-1/2} + ν^{1/2} c_k^{-1/2}). It decays.

## 5. Status

**PROVED (math):**
- (Z1)–(Z4).
- The Kato constant 4.377 (evaluated with mpmath).
- The explicit ‖|m_0|^{-1/2}‖_{L^{3,∞}} ≤ (4/√ν)^{1/3}.
- The R-rates of all pieces.
- Theorems F and F_k, conditional on the profile bounds (C_p, A).
- The k = 0 obstruction for this bound.
- The negative gluing result for isotropic cutoffs.

**What this gives N5.4:**
- For **k ≠ 0**: an exterior tail estimate compatible with T that decays as R^{-1/2}. This complements mid_coerx X1, which remains the better constant at moderate R. Example (INDICATIVE, Ω ≈ 0.75): c₁ = 0.0056, so the leading term of F_k is ≈ 875/R, which is useless below R ~ 10³.
- For **k = 0**: the gap is **reduced, not closed**. What remains is exactly one structural object: the critical wake linearisation w_wk. It must be put into the principal operator, via an exact steady Oseen DtN or v = F·𝔈 + ṽ. It cannot be treated as a perturbation, for any R.

**ESTIMATED / INDICATIVE:** A, A/√ν ≈ 4.9, c₁, the 875/R figure.

**MISSING:**
- The numerical value of S.
- Certified profile constants C_p and A from the steady certificate.
- The k = 0 exact interface.

No computation was run. No MORNING_RUNS entry was made: no small run is certain to close a gap here. Standing direction for all 15 agents: hand over computation only when absolutely sure, with referee agreement, that the small run will close the gap.
