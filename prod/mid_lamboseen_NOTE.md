# mid-lamboseen-asm: the Lamb–Oseen representation at k=0 vs the ASM exterior ansatz

Setting: r > R, L = νΔ − ∂₁, a = 1/(2ν). Homogeneous exterior Oseen: νΔu − ∂₁u = ∇p, div u = 0, u → 0 and p → 0 at infinity.
Basis: F_m = K_m(ar)e^{imθ}; g_m = e^{ax₁}F_m/κ_m with κ_m = K_m(aR). Ladder: D±F_m = −aF_{m±1} (D± = ∂₁ ± i∂₂).
In coefficients, ∂₁ acts on e^{ax₁}(·) with symbol a(1 − cos φ) and ∂₂ with symbol −a sin φ (ĉ(φ) = Σ c_n e^{inφ}).

## 1. Completeness theorem (PROVED)
Theorem LO. Let (u,p) be as above. Then:
(a) p is harmonic, and ∮∂_n p = −∮∂₁u·n, which is independent of ρ and tends to 0. So p = Re Σ_{m≥1} p_m z^{-m}, with no log term.
   Put φ := −Re∫P. Then φ is harmonic, ∇φ is single-valued, and φ contains (Γ/2π)θ and (Q/2π)log r terms. We have ∂₁φ = −p.
(b) w := u − ∇φ is a zero-pressure field: Lw = 0 and div w = 0.
   Each component lies in the K-class: e^{-ax₁}w_i = Σ(A_n K_n + B_n I_n)e^{inθ}, and |B_n| I_n(aρ) ≤ o(1)·I_0(aρ) + O(K_n) gives B_n = 0.
(c) AUTOMATIC IDENTITY: w₂ = νω for every such w.
   Proof: div gives (1−cos φ)ĉ = sin φ·d̂. Also (w₂ − νω)^ = ½[(1+cos φ)d̂ − sin φ·ĉ].
   Multiplying by sin φ gives (1+cos φ)[sin φ·d̂ − (1−cos φ)ĉ] = 0. The generating functions are Laurent-entire, so the identity holds everywhere.
   Hence curl(e^{−2ax₁}w) = e^{−2ax₁}(ω − w₂/ν) = 0.
(d) Since e^{−2ax₁}w/ν = ∇h, we get χ = e^{2ax₁}h, Lχ = 0 (equivalently L*h = 0), and w = ν∇χ − χe₁.
   χ is single-valued iff C_w := ∮ e^{−2ax₁} w·τ ds = 0. C_w is conserved, i.e. independent of the loop.
   If χ is not single-valued, its jump is C_w e^{2ax₁}. This is the only jump J that satisfies ν∇J − Je₁ = 0.
**So u = ∇φ + ν∇χ − χe₁ is complete provided χ may carry the jump C e^{2ax₁}.** Cut χ along the UPSTREAM axis; there the jump is e^{−2a|x₁|}.
With a single-valued K-series χ = Σβ_m g_m (the mid_cylcorrgrad §3 ansatz), the representation is INCOMPLETE by exactly one real dimension.
- Missing mode (explicit): w* = e^{ax₁}(2K₁ sin θ, 2K₀ − 2K₁ cos θ), p = 0, ω* = 4a e^{ax₁}(K₀ − K₁ cos θ).
- Coefficient criterion: d̂ must vanish at φ = 0 (from div). K-series χ fields also force d̂(π) = 0, i.e. Σ(−1)^n α_n/κ_n = 0 for the ω-coefficients. w* has d̂(π) = 4.
- VERIFIED (mid_lamboseen_check.py, float, seconds, a = 1): div w* = 0, Lw* = 0, w₂* − νω* = 0 to 1e-7..1e-13; C_w = −12.5663706144 = −4π at ρ = 1, 2, 4 (conserved).
- Physical form: C_w/ν = F₂ = −(1/ν)∮e^{−2ax₁}[(p+u₁)n₂ − νωn₁]ds, the adjoint-weighted lift (p + u₁ = w₁ in Lamb gauge). It is a genuine datum of the orbit. Nothing forces it to be 0.
Fix: add one real unknown μ with χ = Σβ_m g_m + μχ*.

## 2. Two conservation laws that constrain the ASM α-ansatz (PROVED)
For every L*-solution ψ*, F[ψ*] = ∮[ν(ψ*∂_nω − ω∂_nψ*) − ψ*ωn₁]ds is independent of ρ.
- ψ* = 1: F₁ = ∮(ν∂_nω − ωn₁) = ∮∂_τ(p + u₁) = 0 for ANY single-valued (u,p). This uses ν∂_nω = ∂_τp + ∂₁u·τ and ∂₁u·τ − ωn₁ = ∂_τu₁.
  On ω = e^{ax₁}Σa_nF_n, F₁ = −(π/a)Σ a_n. So **Σ_n α_n/κ_n = 0 is necessary** for the α-ansatz to come from a velocity with single-valued pressure.
  Otherwise ∫_{r=ρ}ω grows, Γ(ρ) ~ (π/a)ρΣa_n, and sup|∇ψ₀| = ∞.
  So for the full exterior ω₀ = ω_P[g,D] + ω_c[α], the α-row must satisfy one real linear constraint jointly with (g, D).
  ACTION for asm_: check that the ASM ℝ(mass)/D row encodes F₁ = 0 (likely the same functional, since the circulation growth is the mass). If it does not, the square count is off by one.
- ψ* = e^{−2ax₁}: F₂ = C_w/ν as in §1. It is free (not a constraint on α). It is the obstruction to β.

## 3. The α → β map (PROVED)
From ω = ∂₂χ: a_n = (ia/2)(b_{n−1} − b_{n+1}). Normalized: α_n = (ia/2)[(κ_n/κ_{n−1})β_{n−1} − (κ_n/κ_{n+1})β_{n+1}].
Inverse: it exists iff Σ_{n even} a_n = Σ_{n odd} a_n = 0 (i.e. F₁ = 0 and F₂-part = 0). Then
  β_m = −(2i/a) Σ_{j≥0} (κ_m/κ_{m+2j+1}) α_{m+2j+1}  (m ≥ 0),  and the mirror sum toward −∞ for m < 0.
Bound: |κ_m/κ_n| ≤ 1 for |m| ≤ |n| (K increasing in order). So ‖β‖_{ℓ¹} ≤ (2/a) Σ_n ⌈|n|/2⌉ |α_n| (plus the μ-mode when F₂ ≠ 0).
The map is UNBOUNDED on ℓ¹ because it loses one power of |m|. It is the ∂₂⁻¹ with symbol −a sin φ, which vanishes at φ = 0 and φ = π. At aR = 312.5 (ν = 0.04, R = 25) and |m| ≤ 24, κ_m/κ_n ≥ e^{−(n²−m²)/(2aR)} ≳ 0.4, so the loss |m|/a is real and not compensated. Forward direction: ‖α‖ ≤ (a/2)·max(κ_{n}/κ_{n±1})·2‖β‖, with ratio ≤ 1 + (2|n|+1)/(aR); this is bounded.

## 4. Decision: DROP the k=0 W|∇ψ| row
1. ASM_THEOREM §12 (R1, definitive) already has a₀ = |∇ψ₀|_{C^α} with weight 1. The W|∇ψ₀| row is not in the adopted norm.
2. The W|∇ψ₀| row cannot be delivered: it is FALSE for the particular part ω_P from sup W²|g| data (N57V, accepted, log 832; asm_k0 log 1287). A Lamb–Oseen treatment of the homogeneous part cannot repair that.
   So adding (β, γ, Γ, Q, μ) unknowns buys nothing for the one place W|∇ψ₀| would be used, the j=0 k=0 monomial W²|ω₀∇ψ₀| ≤ e·a₀. That monomial stays OPEN/BLOCKING and needs flux form, a slice-mean split or V-a.
3. For the weight-1 a₀, the homogeneous exterior velocity comes from the ψ-row inverse (C_u 29.22/26.69), not from α. No β is needed.
   If a direct homogeneous bound is ever wanted, the mid_cylcorrgrad(fix) Lamb–Oseen bound, restricted to weight 1, is valid ONLY after adding the μ-mode of §1.
4. β-coordinates are strictly worse than α: they are defined only on a subspace, lose |m| (§3), and need an extra mode. They inherit the e^{2aρ} ill-conditioning of mid_gcyl.
   Recommendation: do not introduce β. Record §2 (F₁ constraint) as the one actionable item for ASM.

## Status
PROVED: Theorem LO (completeness with an upstream-cut multivalued χ; incompleteness by one real mode in the single-valued K-series class), F₁ ≡ 0, the α ↔ β formulas and the loss of |m|.
VERIFIED (float): w* checks and C_w = −4π at a = 1.
ESTIMATED: none.
OPEN: whether the ASM mass/D row equals F₁ = 0 (for asm_); k ≠ 0 analogue (ψ* = e^{λ x₁}-type adjoint solutions give the analogous functionals); the F₂ value for the actual orbit (not needed if the row is dropped).
No MORNING_RUNS entry.
