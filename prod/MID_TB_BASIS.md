# MID_TB_BASIS — basis-sup lemma and the Ỹ2 divergence potential (mid-ty-basis, prefix mid_tb_)
This closes caveats (i) and (ii) of the mid-trunc-yweight referee note. The work is pure mathematics. The only check run is mid_tb_basis_check.py (sympy, about 3 s, all True).

## 1. Basis-sup lemma [PROVED]
Setting (spec_core): ξ = L(1−x)/2 with x ∈ [−1,1] and L = ln R; φ ∈ [0,2π); τ ∈ [0,2π).
The wake map is θ = φ − a(ξ) sin φ, with 0 < a < 1.
Basis: b_{k,n,m} = e^{ikτ} T_n(x) e^{imφ}, or the real cos/sin variant.
Norm: ‖g‖_{ℓ¹_ρ} = Σ |c_{knm}| ρ_t^{|k|} ρ^n ρ_φ^{|m|}, with every ρ ≥ 1.

(a) Each basis function has |b| ≤ 1 on the whole domain.
- x ↦ ξ is an affine bijection [−1,1] → [0,L], so sup over ξ ∈ [0,L] equals sup over x ∈ [−1,1].
- |T_n(x)| = |cos(n arccos x)| ≤ 1.
- |e^{imφ}| = |e^{ikτ}| = 1, and |cos|, |sin| ≤ 1.

(b) The physical domain is covered exactly once, so the sup can be taken in (ξ,φ).
- (ξ,φ) ↦ (r,θ) = (e^ξ, φ − a sin φ) is a bijection of [0,L] × S¹ onto the annulus 1 ≤ r ≤ R.
- ∂θ/∂φ = Th = 1 − a cos φ ≥ 1 − a = δ > 0, and θ(φ+2π) = θ(φ) + 2π.
- Therefore sup over the annulus of |g| equals sup over (ξ,φ) of |g|, for every function. No Jacobian enters a sup norm.

(c) Consequence: sup|g_k| ≤ Σ|c| ≤ ‖g_k‖_{ℓ¹_ρ}.
- For a function of τ, this holds for sup over τ, and also per time mode k.
- Real form: with a_m cos mφ + b_m sin mφ, use |a_m| + |b_m| per m.
- Complex form: count m and −m separately. If both of these conventions are applied to the same coefficients, the bound is double-counted. That is safe, but loose.

(d) CAVEATS. These are required for the bound to be valid as used.
1. **Ultraspherical storage.** If the certificate stores residual rows in C^{(2)} coefficients (the tau/ultraspherical Galerkin form of MID_TRUNCATION §3 and MID_TRUNC_BDRY), the lemma does NOT hold with weight ρ^n.
   - sup_{[−1,1]} |C^{(2)}_n| = C^{(2)}_n(1) = C(n+3,3) = (n+1)(n+2)(n+3)/6. This is Gegenbauer's inequality for λ > 0; the equality is sympy-checked for n ≤ 7.
   - Correct bound: sup|Σ c_n C2_n| ≤ Σ |c_n| C(n+3,3).
   - Alternatively, convert the coefficients to T_n first. Conversion is exact, but it is NOT an ℓ¹ contraction.
   - Either way, the residual script must state which basis it sums.
2. **Non-polynomial coefficients.** g̃ = F̃(x̄) is not a finite polynomial when the residual contains the following terms:
   - a(ξ) = 1 − ¼e^{−ξ/2} and a′ (which enter Th, c and σ);
   - e^{2ξ} (the G row);
   - 1/Th (unless it is cleared).

   The lemma applies to a rigorous Chebyshev enclosure p + ε: a finite series plus a sup-error ball. Then sup|g| ≤ ‖p‖_{ℓ¹_ρ} + ε. Products are handled by the algebra constant 1 (MID_TRUNCATION Lemma 0.1).

   Or skip coefficients and bound sup with cell-wise interval arithmetic (MID_TRUNC_YWEIGHT §5, last bullet).

   Collocation values or plain DCT coefficients of the nodal interpolant bound only the interpolant, not g̃. Aliasing error must be enclosed separately.
3. The lemma gives only ℓ¹_ρ → sup. The reverse direction (E_ts/E_st) remains MISSING, and is unchanged.

## 2. Divergence potential G for the Ỹ2 row [PROVED identity; recipe specified]
F₀ is the τ-mean of the UNSCALED vorticity row: F₀ = ⟨F⟩_τ. The term −Ω∂_τω has zero mean. Operators: D_ξ = ∂_ξ + c∂_φ and D_θ = Th⁻¹∂_φ, as in spec_core.

(i) Commutation. D_ξ and D_θ are the coordinate fields of the (ξ,θ) chart, so [D_ξ, D_θ] = 0 exactly (sympy).

(ii) Hence J := D_θψ D_ξω − D_ξψ D_θω = D_ξ(ω D_θψ) − D_θ(ω D_ξψ), and

  r²F₀ = D_ξ H_ξ + D_θ H_θ,
  H_ξ = ⟨ν D_ξω − ω D_θψ⟩_τ,  H_θ = ⟨ν D_θω + ω D_ξψ⟩_τ   (sympy: True).

The τ-mean of a product is Σ_j ω_j ψ_{−j}, so all cross-mode terms are included automatically. The 3/2-padded dealiased products are exact for this.

(iii) Log-polar divergence: ∇·G = r⁻²[∂_ξ(r G_r) + ∂_θ(r G_θ)]. So

  **G = r⁻¹ (H_ξ ê_r + H_θ ê_θ)** satisfies ∇·G = F₀ exactly on 1 ≤ r ≤ R, with |G| = r⁻¹ |H|.

Equivalent (ξ,φ) chart form (sympy: True), for evaluation without D_θ:

  D_ξH_ξ + D_θH_θ = Th⁻¹[∂_ξ(Th H_ξ) + ∂_φ(a′ sin φ H_ξ + H_θ)].

(iv) Mass of F₀ over the annulus, as a flux:

  mass = ∮_{ξ=L} H_ξ dθ − ∮_{ξ=0} H_ξ dθ,  with dθ = Th dφ.

At the wall, ψ = 0 gives D_θψ = 0, so H_ξ = ν⟨D_ξω⟩. If x̄ does not satisfy ψ = 0 exactly, keep the full expression.

(v) Recipe for the residual script:
1. Build H from the coefficients of x̄ (ψ, ω) with the exact spectral derivatives.
2. Do NOT build it from g̃₀ = σF₀. σ⁻¹ = r⁻²Th⁻³ is non-polynomial, and g̃ = σ∇·G is not a divergence (MID_TRUNC_YWEIGHT §2).
3. Bound Ỹ2 ≤ sup_{cells} Ŵ² r⁻¹ |H| + |mass|, with interval enclosures of a, a′, Th⁻¹ and e^{±ξ} on each cell. Alternatively use §1 with an enclosure: sup Ŵ²|G| ≤ sup(Ŵ²/r)·(‖H_ξ‖ + ‖H_θ‖)_{ℓ¹_ρ,enclosed}.
4. The inf in Ỹ2 is over all admissible G, so this particular G gives a rigorous upper bound.

Scope: this covers the annulus r ≤ R. The exterior r > R and the mass/δ bookkeeping of ASM §9.2 (the placement of μ·δ_mass) are unchanged. The outer-BC rows are not part of F₀.

## Status
- PROVED: §1 (a)–(c), and the §2 identities (i)–(iv).
- Specified, not run: the §2 (v) recipe.
- No numbers are produced.
- No MORNING_RUNS entry. Implementing the recipe is a build item for the forward/residual owner, not a small run certain to close a gap.
