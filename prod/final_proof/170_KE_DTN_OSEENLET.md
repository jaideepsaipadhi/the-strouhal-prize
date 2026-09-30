# 170 — Theorem 1 (K_E) with the exact Oseen DtN edge; k = 0 quadratic Oseenlet data (item 9, v28 → v29)

## A. Theorem 1 with the exact exterior coupling at R₂ — CLOSED (continuum); gal row A flagged
**Form of the theorem being transferred.** 108 Thm 1-D₂ / 85 Thm 1 is a VELOCITY energy estimate on D₂ = {1<r<R₂}
(Leray H, v = 0 on ∂D₂); its proof uses (i) Fredholm on bounded D, (ii) v|∂D = 0 so ∮(Ū·n)|v|² and the traction term
vanish, (iii) div Ū = 0, (iv) P contraction, (v) Dirichlet-Stokes H² regularity (c_A). 108 §2.2 therefore restricted
the DtN edge to |k| < K_E. This section removes that restriction. (v28 text proved a vorticity identity instead; the
velocity form below supersedes it; the vorticity numerics are kept only as a sign check.)

**Edge condition (E).** For |k| ≥ K_E the r = R₂ condition is the exact exterior Oseen(e₁) coupling of the proof
pipeline (ASM_LIPSCHITZ §4: ω-row Λ₀, ψ-row Λ^Lap + M₀ω, m = 0/D column): by mid_tauR Lemma T1 these rows state
exactly that the interior Cauchy data (ψ, ψ_r, ω, ω_r) on S_R are those of a decaying exterior solution v_ext of
ikΩv + ∂₁v − νΔv + ∇p = 0 on r > R₂. Hence v_glued is C¹ across S_R, BUT the pressure jumps (referee 170): ∂_θ[p]/R = −e_θ·((Ū−e₁)·∇v + (v·∇)Ū) on S_R,
so under (E) the identity below carries an extra edge term ∮[p]v̄_r, which needs a ∇v trace (H², c_A).
**Edge condition (E′) — adopted for |k| ≥ K_E.** Impose the interior pseudo-traction T(v) := ν∂_r v − p e_r = Λ_k v on S_R,
with Λ_k the exact exterior Oseen(e₁) velocity-to-pseudo-traction map (v_ext := the decaying exterior solution with trace v).
This is a well-posed BC, exact to the same order as (E) (both drop the exterior Ū − e₁), and it has no [p] term. The
exterior extension enters only through Λ_k, so gluing is not needed. The pipeline needs (E′) rows for |k| ≥ K_E
(NEW implementation item). Under (E), the same result holds only modulo ∮[p]v̄_r, which is of size w_R.

**Lemma 170-1 (exterior identity, velocity).** For such v_ext (∇v, p decaying; in the wake |v|² ∫dy ~ x^{-1/2}·e^{-κ_k x}
for k ≠ 0),
  Re∮_{S_R} T(v)·v̄ = ½∮cosθ|v|² − ν‖∇v‖²_{L²(r>R)},     Im∮_{S_R} T(v)·v̄ = −kΩ‖v‖²_{ext} − Im∫_{r>R}∂₁v·v̄.
Proof: multiply by v̄, integrate over r>R; ∫∂₁v·v̄ has real part ½∮n₁|v|² = −½∮cosθ|v|² (exterior normal −e_r);
−ν∫Δv·v̄ = ν‖∇v‖² + ν∮∂_r v·v̄; ∫∇p·v̄ = −∮p v̄_r (div v = 0); fluxes at infinity vanish. □

**Theorem 170-2.** With (E′) at R₂ and |k| ≥ K_E, adding 85's interior identities to Lemma 170-1:
  Re: ν‖∇v‖²_{D} + ν‖∇v‖²_{ext} + Re⟨(v·∇)Ū, v⟩_D + ½∮_{S_R}((Ū − e₁)·e_r)|v|² = Re⟨f, v⟩_D,
  Im: kΩ(‖v‖²_D + ‖v‖²_ext) + Im⟨(Ū·∇)v + (v·∇)Ū, v⟩_D + Im⟨∂₁v, v⟩_ext = Im⟨f, v⟩_D.
This is 85's identity on the glued domain {r > 1} for the coefficient Ū_g := Ū on D, e₁ outside, with the ∇Ū terms
only on D, plus the single edge term. Every inequality of 85's proof uses only sup|Ū_g| = max(C̄, 1) = C̄ (C̄ > 1 for
x̄_G: near-body speed-up), sups of ∇Ū over D, and Cauchy–Schwarz — all unchanged. Hence Lemmas 2, 3, 3L and Thm 1 hold
with the SAME ρ₀, ρ₁, θ, τ₀, β (so K_E unchanged), in the glued norms (which dominate the D-norms), provided the edge
term is absorbed (Caveat A1). Solvability: the D₂-problem with (E′) is an elliptic BVP whose boundary operator has the
Stokes-DtN principal symbol (Oseen DtN = Stokes DtN + lower order); it is Fredholm of index 0 by homotopy to the
coercive Stokes-DtN problem [cited: Agmon–Douglis–Nirenberg / Lopatinskii–Shapiro for Stokes with a traction-type pseudo-differential BC, e.g. Grubb's calculus for pseudo-differential boundary problems; not re-derived],
so the injectivity from the estimate gives invertibility. □

**Caveat A1 (U ≠ e₁ at R₂) — booked, sizes the edge.** |½∮((Ū−e₁)·e_r)|v|²| ≤ ½w_R∮|v|², w_R := sup_{S_R}|(Ū−e₁)·e_r|.
Trace inequality on the shell R−d<r<R: ∮|v|² ≤ η‖∇v‖²_{sh} + (1/d + 1/(R−d) + 1/η)‖v‖²_{sh} (R ≥ 2d). With η = εν/w_R, a fraction ε/2 of the interior dissipation is
consumed (85's ν-budget must carry it), and the cost is +(w_R/2)(1/d + 1/(R−d) + w_R/(εν)) in the ρ₀-type slot of 85.
Plug-in w_R = 0.2 (130 §2: DNS–Oseen mismatch 0.058 at r = 95 is the relevant size, so 0.2 is conservative), ν = 2/65,
d = 10, ε = 1: +0.67 (ε = ½: +1.32). Certified w_R from x̄ is item #15. (Mean flow only: the k ≠ 0 harmonics of x̄ enter B, not the edge.)
**Caveat A2 (implementation ≠ (E)).** (a) gal_bc row A is the Laplace ψ-DtN WITHOUT the M₀ω Biot–Savart term (its
docstring: "exact for any decaying harmonic exterior"); at k ≠ 0 the exterior vorticity is non-zero in the wake at R, so
the gal edge is not (E) or (E′); the defect is a τ_R-type term (mid_tauR) to be bounded or row A upgraded. (b) exact_dtn is
exact only on the visible trace subspace (rank ≈ 53–86); invisible upstream traces are mapped to ω_r = 0, which is not
(E′). Both go to items #7/#15. Theorem 170-2 is about the continuum operator the proof certifies, not about gal.
**Caveat A3 (c_A).** 108 (v) needs the H² constant c_A for the D₂-problem with (E) instead of Dirichlet (enters Z₂ only,
not θ): OPEN, same status as 108's Dirichlet c_A (cheap).

Sign check (vorticity analogue, v28 numerics, visible subspace, M = 350, Ω = 0.4365432): min eig Herm(−νX + ½C) =
+0.276 / +0.276 / +0.283 at k = 0 / 1 / 16; Herm(−νX − ½C) negative definite.

## B. k = 0 quadratic Oseenlet data — CLOSED as REDUCTION to H_σ (no profile span needed); constants IND
Setting: 154 §1.5, X₀ = span{E_d, E_ℓ} ⊕ H_σ, H_σ = (L²∩Ḣ¹)_σ, reference S_A (Oseen-e₁, whole plane), products taken on
the exterior slot r > R₁ (130's convention χ_{r>R₁}). Scripts: scripts/k0q_fields.py, k0q_lemma.py, k0q_direct.py,
k0q_cross.py (outputs k0q_R30_{1e4,1e5,1e6}.json, k0q_direct.jsonl, k0q_cross.jsonl).

**Exact Oseenlets.** λ = 1/(2ν), χ̃ = e^{λx}K₀(λr), ψ = (1/2π)(log r + χ̃), g_O = (λ/π)χ̃:
  E_d = (g_O − ∂₁ψ, −∂₂ψ),  E_ℓ = ∇^⊥ψ.   Split E = a + w: a_d = −(1/2π)x/r² (source), a_ℓ = (1/2π)(−y,x)/r² (vortex),
  w_d = (λ/2π)(χ̃ + e^{λx}(x/r)K₁, e^{λx}(y/r)K₁),  w_ℓ = (λ/2π)(e^{λx}(y/r)K₁, χ̃ − e^{λx}(x/r)K₁).
Derivation: E_{·j} = e_j g_O − ∇∂_j h with h = L⁻¹G_Lap, ∂₁h = ψ, Δh = g_O. Checks (k0q_fields): ∫w_d1dy = 1.0000000,
div ≈ 1e-10, vorticity-equation residual 3e-7 relative to |ω| = 0.1 (FD). a_d, a_ℓ are curl- and div-free on r > 0;
w is exponentially confined to the wake (e^{−λ(r−x)}).

**Lemma R⁺ (column-split Lemma R) [PROVED].** For G ∈ L² with S_A∇·G = ũ, D = iξ₁ + ν|ξ|²:
  ‖ũ‖₂ ≤ ‖G_{·1}‖₂ + ( (2π)^{-2}(π/ν)∫_{|ξ₂|<1} A(ξ₂)² dξ₂ + ν⁻²‖G_{·2}‖₂² )^{½},   ‖∇ũ‖₂ ≤ ν⁻¹‖G‖₂,
  G_{·1} = (G₁₁, G₂₁), G_{·2} = (G₁₂, G₂₂), A(ξ₂) := ∫dx |F_y G_{·2}(x,·)(ξ₂)|.
Proof. û = P(iξ_jĜ_{·j})/D, |P| ≤ 1. |ξ₁|/|D| ≤ 1 gives the first term (Plancherel). For the ξ₂ column, |Ĝ_{·2}(ξ)|
≤ A(ξ₂) for every ξ₁, and ∫dξ₁ ξ₂²/|D|² ≤ ∫dξ₁ ξ₂²/(ξ₁² + ν²ξ₂⁴) = π/ν; on |ξ₂| ≥ 1, |ξ₂|/|D| ≤ 1/ν; the two
frequency pieces are disjoint (Pythagoras). Gradient: |ξ||ξ·Ĝ|/|D| ≤ |ξ|²|Ĝ|/(ν|ξ|²). □
Consistency: A ≤ ‖G_{·2}‖₁ reproduces Lemma R's c_ν = (2πν)^{-½} = 2.274 on the ξ₂ column only. What Lemma R⁺ buys:
the ξ₁ column needs only L², and the ξ₂ column only an x-integrated slice transform, not L¹.

**Bernoulli removal [PROVED].** For curl- and div-free a, b on r > R₁: ∇·(a⊗b + b⊗a) = ∇(a·b). So
with sym = ½(·+·ᵀ): ∇·(χ(a_i⊗a_j)_sym) = ½∇(χ a_i·a_j) + μ_ij, where χ = 1_{r>R₁}, μ_ij = −(T e_r)δ_{r=R₁}, and T = (a_i⊗a_j)_sym − ½(a_i·a_j)I (signs do not affect any norm).
dd, ℓℓ: μ is radial, so μ = c∇1_{r<R₁} and Pμ = 0. dℓ (unsymmetrised pair a_d⊗a_ℓ + a_ℓ⊗a_d, as it appears in u⊗u): μ = ±(4π²R₁²)^{-1}e_θδ_{R₁}: zero net force (∮e_θ = 0),
solenoidal, compact. So the potential×potential products produce no Oseenlet amplitude and no non-L¹ data; only the
dℓ torque ring survives. ‖S_Aμ_dℓ‖₂ = (2π(cR₁)²/ν ∫J₁(R₁ρ)²ρ⁻²(1+ν²ρ²)^{-½}dρ)^{½} = 0.043 at R₁ = 30.

**Theorem 170-B1 (quadratic data in H_σ) [PROVED qualitatively].** Q_ij := S_A P∇·(χ E_i⊗E_j)_sym ∈ H_σ for
ij ∈ {dd, dℓ, ℓℓ}. Proof: after Bernoulli removal, G_ij = χ[(E_i⊗E_j) − (a_i⊗a_j)]_sym = χ sym(a⊗w + w⊗a + w⊗w).
Wake degrees (x counts 2, y counts 1): w_d1 −1, w_d2 −2, w_ℓ1 −2, w_ℓ2 −3; a in the wake: a_d1 −2, a_d2 −3, a_ℓ1 −3, a_ℓ2 −2.
(i) G ∈ L²: worst term w_d1² ~ x^{-1}·Gauss, ∫x^{-2}√x dx < ∞. (ii) ξ₂ column: every G₁₂, G₂₂ term is O(x^{-2}) in
the wake (L¹, slice transforms bounded) except w_d1w_d2 (dd, O(x^{-3/2}), odd in y ⇒ F_yG(x,0) = 0 and |F_yG| ≤
Cx^{-1}(ξ₂√x)e^{-cνxξ₂²}) and w_d1a_ℓ2 (dℓ, O(x^{-3/2}), even, slice transform ≤ Cx^{-1}e^{-νxξ₂²}). In both cases
A(ξ₂) ≤ C(1 + E₁(νξ₂²)) (exponential integral: log singularity), which is in L²(|ξ₂|<1). Lemma R⁺ gives the claim. □
This corrects 130 §6 / 154 I7: E⊗E is NOT generic W⁻² flux data. Its only W⁻² entry is G₁₁, which enters with ∂₁.
The quadratic responses are L², so **relative to S_A, the explicit profile span of 154 I7 is unnecessary for the Oseenlet×Oseenlet data**. The cross terms
close only conditionally on the K_rr-class (Stein–Weiss) input, and the S_P version is OPEN.

**Constants (IND: float quadrature, slices x ≤ X, R₁ = 30).**
| ij | ‖G_{·1}‖₂ | ∫A² | ‖Q̃‖₂ bound, X = 1e4 / 1e5 / 1e6 | extrapolated | direct FFT, window 120 / 480 | ∇ bound |
|---|---|---|---|---|---|---|
| dd | 0.851 | 0.0515 | 1.210 / 1.244 / 1.255 | **1.26** (X^{-½}) | 0.52 / 0.63 | 27.7 (crude) |
| dℓ | 0.0076 | 0.0788 | 0.447 / 0.479 / 0.492 | **0.51** (observed ratio 0.41 → 0.501; 0.51 conservative) | 0.16 / 0.26 | 0.30 |
| ℓℓ | 1.5e-4 | 1.1e-5 | 0.00695 / 0.00696 / 0.00696 | **0.007** | 0.0035 / 0.0043 | 0.007 |
The bound dominates the direct window values, with room for the tail. The dd gradient bound is crude: ν⁻¹ acts on
the whole spectrum of G₁₁, but G₁₁ is smooth on the wake-width scale, so the lever is a frequency split. It enters
H_σ only through β₀⁻¹.

**Cross term [REDUCED to the K_rr class].** a_i·S_A∇·(χ(E_i⊗ũ + ũ⊗E_i)) =: a_i K_{E_i}ũ is NOT covered by Lemma R⁺:
E_d1 ∉ L² and E₂ ∉ L² (log), so the ξ₂ column is not controlled. It is the operator of 130 §3 with coefficient E_i in
place of w̄. E_i satisfies the same majorant |E| ≤ N/W, so boundedness follows by the same qualitative proof (parabolic
Stein–Weiss, literature input, as for K_rr).
Numbers (k0b_ops, div class, IND):
- ‖K_{E_d}‖ = 1.705 / 1.742 (R₁ = 30, windows 120 / 240) and 1.315 (R₁ = 100, window 200);
- ‖K_{E_ℓ}‖ = 0.115 / 0.121 / 0.056 in the same order.
Consistency: ‖K_rr‖(Gauss, F = 1.466)/1.466 = 2.55/1.466 = 1.74 at R₁ = 30.
It enters as a Z₂ bilinear term with a small coefficient |a_d|, so boundedness is all it needs; no contraction is
required.

**ũ⊗ũ [PROVED].** ‖ũ⊗ũ‖₁ ≤ ‖ũ‖₂² and ‖ũ⊗ũ‖₂ ≤ √2‖ũ‖₂‖∇ũ‖₂ (Ladyzhenskaya applied to |ũ|). By Lemma R:
  ‖S∇·(ũ⊗ũ)‖₂ ≤ √2ν⁻¹‖ũ‖‖∇ũ‖ + 2.274‖ũ‖²,   ‖∇·‖ ≤ √2ν⁻¹‖ũ‖‖∇ũ‖.

**Closure statement (k = 0 Z₂ row).** For u = a_dE_d + a_ℓE_ℓ + ũ, modulo gradients:
  ‖S P∇·(χu⊗u)‖_{L²} ≤ 1.26a_d² + 1.06|a_da_ℓ| + 0.007a_ℓ² + (1.74|a_d| + 0.12|a_ℓ|)‖ũ‖ + (√2ν⁻¹β₀/2 + 2.274)‖ũ‖²_H,
where 1.06 = 2·0.51 + 0.043 (ring). The K_E coefficient is 1 (Kop's T already contains both E⊗ũ and ũ⊗E; referee resolved). Oseenlet amplitudes are
not generated (all data are divergence form; the dℓ ring has zero net force).

## Status
| item | status | evidence |
|---|---|---|
| Thm 1 with the traction DtN (E′) at R₂, all \|k\| ≥ K_E, same constants | **CLOSED** (continuum) | Lemma 170-1, Thm 170-2 |
| same with the pipeline coupling (E) | modulo the [p] edge term (size w_R; needs c_A) | referee 170 |
| (E′) rows in the pipeline for \|k\| ≥ K_E | SUSPENDED (171): use Dirichlet for \|k\| ≥ K_E (c_A = 5.26) until (E′)'s c_A closes | §A, 171 |
| edge mismatch Ū ≠ e₁ at R₂ | BOOKED, +0.67 plug-in | A1 → #15 |
| gal edge ≠ (E): row A lacks M₀ω; invisible subspace | OPEN → #7/#15 | A2 |
| c_A for the DtN BC | OPEN (cheap) | A3 |
| Lemma R⁺, Bernoulli removal, Q_ij ∈ H_σ (qualitative) | **PROVED** | §B |
| 154 I7 profile span | unnecessary for E⊗E, relative to S_A | Thm 170-B1 |
| Q_ij constants 1.26 / 0.51 / 0.007, ring 0.043 | IND | k0q_R30_*.json |
| cross term K_E bounded; 1.74 / 0.12 at R₁ = 30 | REDUCED to the K_rr class (qualitative PROVED; numbers IND) | k0q_cross.jsonl |
| everything in §B is relative to S_A; 154 specs S_P, whose L² bound is OPEN | carried | 154 §1.5 |

## Referee (general-purpose referee, v29)
(2) Oseenlets ACCEPT; (3) Lemma R⁺ ACCEPT.
(1) AMEND: pressure jump under (E); fixed by adopting (E′), trace constant, and ε-budget.
(4) AMEND: sym convention and sign; applied.
(5) AMEND: a_ℓ degrees corrected; I7 claim softened. No missed non-L¹ term (the referee enumerated all).
(6) ACCEPT: dℓ ratio corrected; K_E factor 2 removed.
(7) Overclaims removed. All amendments applied.
