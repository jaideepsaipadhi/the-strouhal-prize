# 61 — Level-1 (and level-2) Poincaré inequality for the actual energy tail

Answers REFEREE_LOG "2026-09-28 referee of 47" **C4** (L1 was proved only for u ⟂ P_N, not for the ψ-bubble tail) and uses **C1** ((1−ξ²)³ bubbles; ψ = ψ′ = ψ″ = 0 at r = 100). 02_LEAF_LEDGER.md is not edited; the proposed ledger line is in §7.

Scripts (in `scripts/`):
- `poinc_bubble.py` → `poinc_bubble.log`, `poinc_bubble.json`. This is the rigorous 1-D certificate. It uses exact fmpq matrices and an arb positive-definiteness test. Runtime is 160 s.
- `poinc_check.py` → `poinc_check.log`. Float sanity checks only, not part of the proof.

## 0. Status

| # | Statement | Status |
|---|---|---|
| P1 | 1-D bubble constant σ_e(p) := sup ∫ψ²r dr / ∫ψ_r²r dr over the (1−s²)³-bubble tail of degree > p on element e. Certified bound σ_e(p) ≤ λ_e(p)·h_e² (table §4). Every element of the 33(a1) layout and p ∈ {8,12,16,24,32,48,64}. For other p, monotone in p (§3.4) | **COMPUTED-RIGOROUS** |
| P2 | Radial tail (\|m\| ≤ M, bubbles), element-local: ‖u‖_e ≤ ‖∇u‖_e/Λ_{r,e} and ‖∇u‖_e ≤ ‖Δu‖_e/Λ_{r,e}, with Λ_{r,e} = 1/(h_e√λ_e(p)) ≥ p/(C_P(p)·h_e) | **PROVED** (given P1) |
| P3 | Angular tail (\|m\| > M), element-local level 1: ‖u‖_e ≤ (b_e/M)‖∇u‖_e for any H¹ profile, with no boundary or interface condition | **PROVED** |
| P4 | Whole tail, global: ‖u‖ ≤ ‖∇u‖/Λ and ‖∇u‖ ≤ ‖Δu‖/Λ, with Λ = min_e min(M_e/b_e, Λ_{r,e}). Uses no-slip at r = 1 and ψ = ψ′ = 0 at r = 100 | **PROVED** |
| P5 | Element-local level 2 for the ANGULAR tail | **FALSE** (counterexample §5). 47 §2.1's "element-local, no cutoff" holds for level 1 and for the bubble part only. The replacement is the weighted identity L-W (§5), PROVED; its sizing is OPEN |
| P6 | The tail space is T_B = (bubbles of degree > p per element, \|m\| ≤ M) ⊕ (all \|m\| > M). The inequalities are for T_B. For the energy-orthogonal complement J^⊥ of the core, they are NOT implied (J^⊥ ≠ T_B) | scope note; P_T must be the projection onto T_B (§6) |

Headline constants, maxed over all 15 elements:

| p | 8 | 12 | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|---|---|
| C_P(p) | 1.3991 | 1.1475 | 1.0686 | 1.0114 | 0.9906 | 0.9759 | 0.9716 |

So **Λ_{r,e} ≥ p/(C_P h_e)**, with C_P ≤ 1.40 for p ≥ 8, C_P ≤ 1.07 for p ≥ 16 and C_P ≤ 0.99 for p ≥ 32. Here h_e is the half-width. The angular constant is exactly **Λ_{θ,e} = M/b_e**, with C = 1.

## 1. Setting

- D = {1 ≤ r ≤ 100}, with plain L²(D) = L²(r dr dθ).
- u = ∇^⊥ψ, and ψ = Σ_m ψ_m(r)e^{imθ}.
- Elements e = [a, b] with r = c + hs, s ∈ [−1, 1], c = (a+b)/2, h = (b−a)/2, ρ = c/h > 1.
- The layout is 33(a1): 1, 1.5, 2.5, 4, 12, 20, …, 100.
- The layout is in r. The old e^ξ (ξ = log r) map is not used by the tail. If ξ-elements return, the weight becomes e^{2ξ} instead of linear, and P1 must be rerun with that Gram matrix (§8, R4).

**Tail space T_B.**
- For |m| ≤ M, on each element: ψ_m|_e ∈ 𝔅_e^{>p} := closure span{(1−s²)³P_n^{(3,3)}(s) : n + 6 > p}.
- For |m| > M: ψ_m is arbitrary in H³, with ψ = ψ′ = 0 at r = 1 and ψ = ψ′ = ψ″ = 0 at r = 100 (C1(b)).

Bubbles vanish to second order at the element ends. So radial-tail ψ are C² and piecewise polynomial, hence in H³ (C1(a)). Every tail ψ is in H²₀(D), so u ∈ H¹₀(D) ∩ H².

**Identities used.**
- ‖u‖ = ‖∇ψ‖.
- ‖∇u‖ = ‖D²ψ‖ = ‖Δψ‖ on H²₀ of any annulus on whose boundary ψ and ∇ψ vanish.
- ‖Δu‖ = ‖∇Δψ‖.
- In polar components, every one of these quadratic forms is a sum over ψ-modes m with no cross terms. The polar components of u, ∇u and Δu for one ψ-mode all carry e^{imθ}.

## 2. Bubble structure (the C4 route: Poincaré on antiderivatives)

Let A be the antiderivative from −1: (Af)(s) = ∫_{−1}^s f. For j ≥ 1, A P_j = (P_{j+1} − P_{j−1})/(2j+1).

Rodrigues: (1−s²)³P_n^{(3,3)} ∝ dⁿ[(1−s²)^{n+3}]. Hence d³/ds³ of it is ∝ P_{n+3}, and the bubble is ∝ A³P_{n+3}.

Conversely, let g ⟂ P_0, P_1, P_2. Then A³g vanishes to order 3 at ±1:
- ψ″(1) = ∫g = 0;
- ψ′(1) = ∫(1−t)g = 0;
- ψ(1) = ½∫(1−t)²g = 0.

Therefore:

  𝔅_e^{>p} = { ψ = A³g : g ∈ closure span{P_j : j ≥ p − 2} }.

Equivalently, the tail is the ∫(ψ‴)²ds-orthogonal complement of the core bubbles of degree ≤ p (hierarchical orthogonality).

**Relaxation.** v := ψ_s = A²g lies in V_K := closure span{P_j : j ≥ K}, K = p − 4, because A shifts the Legendre index by ±1. Also ψ = Av. We bound the sup over all v ∈ V_K. That set is larger than the tail, so the bound stays valid. A float comparison of exact and relaxed at w = 1 shows the relaxation costs ≤ 0.3% in C_P (1.3851 vs 1.3881 at p = 8, 0.97004 vs 0.97014 at p = 64).

## 3. Rigorous 1-D constant (P1)

### 3.1 Reduction to a weighted 1-D problem

With r = h(ρ + s):

  ∫ψ²r dr / ∫ψ_r²r dr = h²·N(v)/D(v),  N(v) = ∫(Av)²w ds,  D(v) = ∫v²w ds,  w = ρ + s ∈ [ρ−1, ρ+1].

The r-weight is kept exactly, with no a/b loss.

We certify λ_e(p) ≥ sup_{V_K} N/D, i.e. Q_λ := λD − N ⪰ 0 on V_K.

### 3.2 Low/high split

Write v = v_L + v_H, where v_L ∈ span{P_K … P_{K′−1}} and v_H ∈ V_{K′}, with K′ = K + L and L = 2p + 24. y denotes the orthonormal-Legendre coordinates of v_H.

**High block.** u = Av_H ∈ V_{K′−1}. Legendre gives

  ‖u′‖² ≥ ∫(1−s²)u′² = Σ n(n+1)|c_n|²‖P_n‖² ≥ (K′−1)K′‖u‖².

Hence N(v_H) ≤ (ρ+1)‖y‖²/((K′−1)K′) and D(v_H) ≥ (ρ−1)‖y‖², so Q_λ(v_H) ≥ δ_H‖y‖² with δ_H = λ(ρ−1) − (ρ+1)/((K′−1)K′). The script asserts δ_H > 0.

**Cross terms.** Multiplication by s is tridiagonal and A is bidiagonal. So the cross form B(v_L, v_H) = λ∫v_Lv_Hw − ∫(Av_L)(Av_H)w involves only y_j with K′ ≤ j ≤ K′+3. The script asserts exactly (in fmpq) that the columns j = K′+4 … K′+7 are zero.

**Schur complement.** Q_λ(v) ≥ xᵀQ_Lx − 2|xᵀCy| + δ_H|y|² ≥ xᵀ(Q_L − CCᵀ/δ_H)x.

### 3.3 Certificate

- S := Q_L − CCᵀ/δ_H is formed in exact rationals (fmpq_mat). λ is the rational just above the float sup·(1+10⁻³).
- The positive-definiteness test is arb and uses a congruence. Take X = (float Cholesky of S)⁻¹, taken as exact binary64 numbers. Compute M = X S Xᵀ in arb at 256 bits, and check every Gershgorin row margin M_ii − Σ_{k≠i}|M_ik| > 0. X is invertible, so S ≻ 0.
- The minimum certified row margin is ≈ 1.0 in every case.
- **All 7 (w = 1) + 105 (element) cases certified** (`poinc_bubble.log`: "all certified: True").

### 3.4 Untabulated p

The tails are nested: 𝔅^{>p′} ⊂ 𝔅^{>p} for p′ ≥ p. So λ_e(p′) ≤ λ_e(p_tab) for the largest tabulated p_tab ≤ p′. Use that value; it is rigorous but conservative.

## 4. Certified per-element values

Λ_{r,e} = 1/(h_e√λ_e) (full table in the json):

| element [a,b] | ρ | p=8 | p=16 | p=32 | p=64 | max C_P (p=8) |
|---|---|---|---|---|---|---|
| [1, 1.5] | 5 | 23.02 | 60.07 | 129.4 | 263.7 | 1.3902 |
| [1.5, 2.5] | 4 | 11.50 | 30.03 | 64.70 | 131.8 | 1.3911 |
| [2.5, 4] | 4.33 | 7.670 | 20.02 | 43.14 | 87.90 | 1.3907 |
| [4, 12] | 2 | 1.4295 | 3.743 | 8.076 | 16.469 | **1.3991** (worst, largest b/a) |
| [12, 20] … [92, 100] | 4 … 24 | 1.438–1.440 | 3.753–3.756 | 8.087–8.091 | 16.48 | 1.389–1.391 |
| w = 1 reference | ∞ | — | — | — | — | 1.3888 (p=8), 0.9706 (p=64) |

Two things follow. First, the r-weight costs < 0.8%, against the √(b/a) ≤ √3 of the crude bound. Second, C_P → ≈ 0.97, so the sharp asymptotic rate is Λ ≈ 1.03p/h.

Comparison with 47 §2.2's √((N+1)(N+2))/a, which was proved for a different space: at p = 16 on [4, 12], 47 gives 17.5/4 = 4.4; the actual tail gives 3.74, i.e. 15% smaller. **Sizing that used 47's value must use Λ_{r,e} from this table.**

## 5. Proofs of P2–P5

**P2 (bubble part, local).** ψ, ψ′ and ψ″ vanish at both element ends. So u and ∇u vanish on ∂(annulus_e), all integrations by parts are local, and ‖∇u‖_e = ‖Δψ‖_e.

- **Level 1.** ‖u‖²_e = ‖∇ψ‖²_e = ⟨−Δψ, ψ⟩_e ≤ ‖Δψ‖_e‖ψ‖_e. By P1, ‖ψ‖_e ≤ ‖∂_rψ‖_e/Λ_{r,e} ≤ ‖∇ψ‖_e/Λ_{r,e}. The per-mode sums use the same constant, since the r-problem is m-independent. Dividing gives ‖u‖_e ≤ ‖∇u‖_e/Λ_{r,e}.
- **Level 2.** ‖∇u‖²_e = −⟨Δu, u⟩_e ≤ ‖Δu‖_e‖u‖_e ≤ ‖Δu‖_e‖∇u‖_e/Λ_{r,e}.

The m²ψ/r² terms only help, so polar coupling costs nothing.

**P3 (angular part, local).** The Cartesian components u_x, u_y of a mode-m ψ carry modes m ± 1. So for all ψ-modes |m| ≥ M+1, every component f has only modes |m′| ≥ M. Then

  ∫_e|∇f|² ≥ ∫_e|∂_θf|²/r² ≥ (M/b)²∫_e|f|².

Summing over the two components gives ‖u‖_e ≤ (b_e/M)‖∇u‖_e. No radial structure, BC or C¹ condition is used.

**P4 (global).**
- Level 1. In polar components the bubble and angular parts are orthogonal in ‖u‖²_e and ‖∇u‖²_e (disjoint ψ-modes). So ‖u‖² = Σ_e(‖u_B‖²_e + ‖u_A‖²_e) ≤ Σ_e Λ_e⁻²‖∇u‖²_e ≤ Λ⁻²‖∇u‖².
- Level 2. u ∈ H¹₀(D) needs ψ = ψ′ = 0 at r = 1 and r = 100 (the C1(b) outer condition is used here). Then ‖∇u‖² = −⟨Δu, u⟩ ≤ ‖Δu‖‖∇u‖/Λ.

The level-2 constant equals the level-1 constant, which is consistent with 47's float ratio 0.86–1.03.

**P5 (counterexample to element-local level 2, angular).**
- Take an interior element and ψ = χ(r)r^m e^{imθ}, with χ ∈ C^∞_c(1, 100) and χ ≡ 1 on e.
- On e, ψ is harmonic. Then Δu = ∇^⊥Δψ = 0 but ∇u ≠ 0, so no inequality ‖∇u‖_e ≤ C‖Δu‖_e holds.
- `poinc_check.py` (c) confirms Δψ = 0 to 4e-16.
- The coercivity step Σ_e G_e‖∇u‖²_e ≤ Σ_e (G_e/Λ_e²)‖Δu‖²_e (47 §2.1) is therefore **unproved as written** for the angular tail.

**Replacement L-W (PROVED).** Take radial g ≥ 0, g ∈ C^{1,1}, and u ∈ H¹₀ ∩ H². Then

  ∫g|∇u|² = −∫g u·Δu + ½∫(Δg)|u|²,

so ∫g|∇u|² ≤ (∫g|u|²)^{½}(∫g|Δu|²)^{½} + ½∫(Δg)₊|u|². Combined with local level 1 (P2/P3) this gives the weighted level-2 bound, with a price ½ sup(Δg)₊/Λ² for a smoothed G-profile. Sizing it is left to D1-b (OPEN).

## 6. Scope: which tail?

The brief says "orthogonal complement of the core in the energy norm". J^⊥ w.r.t. ⟨∇Δψ, ∇Δφ⟩ is not element-local and is not T_B. A J^⊥-function restricted to an element has low-degree components. Everything here is for **T_B** (47 §1's direct-sum tail). That is correct if **P_T is the ⟨·,−Δ·⟩-orthogonal projection ONTO T_B**, which is 47 §1's definition. The price is that J and T_B are not orthogonal, so the core-tail coupling −L_tt⁻¹L_tc must stay in A (RC-28 C8, already required).

## 7. Proposed ledger line (for the ledger owner; 02 not edited)

> 61 Poincaré: C4 CLOSED for T_B. Λ_{r,e} ≥ p/(C_P h_e), with C_P ≤ 1.40 (p ≥ 8), ≤ 1.07 (p ≥ 16) and ≤ 0.99 (p ≥ 32), COMPUTED-RIGOROUS per element. Λ_θ,e = M/b_e PROVED. Global L1 and L2 with Λ = min_e PROVED (needs C1(b)). Element-local L2 is FALSE for the angular tail: 47 §2.1 needs weighted L-W, sizing OPEN. 47's radial Λ is 15% optimistic at p = 16.

## 8. Self-referee

- **R1. Is the relaxation valid in direction?** Yes. We take the sup over V_K ⊇ tail, which is an upper bound on σ. Cost ≤ 0.3%.
- **R2. Is the high-block bound right?** u = Av_H with v_H ∈ V_{K′} ⇒ u ∈ V_{K′−1}. The Legendre inequality with index K′−1 gives (K′−1)K′. The w-bounds are ρ ± 1 ≥ 0 because ρ > 1.
- **R3. Is the cross band checked, not assumed?** Yes: exact zero test on 4 further columns. Columns beyond K′+7 vanish by the degree count: v_L has degree ≤ K′−1, so Av_L·w has degree ≤ K′+1, and ⟨·, A P_j⟩ needs j−1 ≤ K′+1.
- **R4. Coordinate map.** The certificate is for linear weight r (r-elements). A ξ = log r element needs a new Gram matrix. It is not certified here.
- **R5. Only tabulated p are certified.** Other p use the nested monotonicity of §3.4.
- **R6. Is the float Cholesky only a preconditioner?** Yes. The PD proof is the arb Gershgorin test on X S Xᵀ, and invertibility of X is automatic because it is triangular with nonzero diagonal. Gershgorin margins are ≈ 1 against arb radii ≪ 10⁻⁶⁰.
- **R7. Not covered here:** c_E (C3), the time tail, and G_full (C2). L2 for the angular part relies on the global Dirichlet condition. If the outer condition at r = 100 is dropped, P4-level-2 fails.
- **R8. Sanity.** `poinc_check.py` gives, on random tails at m ∈ {0, 1, 3, 7}, observed ratios 0.89 (L1) and 0.76 (L2) ≤ 1. For the angular part, 0.94 ≤ 1.2.
