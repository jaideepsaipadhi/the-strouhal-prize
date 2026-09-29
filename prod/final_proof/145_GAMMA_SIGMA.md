# 145 — γ_Σ: rigorous certificate of the viscous Schur factor sin²_min on the doc-80 layout (round v27, item B)

2026-09-28. Inputs read: ROUND_V27_CONTEXT, 62 (§4, Schur-coercivity gluing), 75 (g convention), 80 (§2–§3.5, float sin²_min = 0.738, g = 94.6), REFEREE_LOG "referee of 80–81", 97 (tail alternatives, −PΔ identity), gal/BASIS_SPEC, `gal_basis.from_layout('doc80')`. **02_LEAF_LEDGER.md, scripts/gal/*.py and the earlier unrun `gsig_*.py` (B7b/100 draft) were not edited.** Owned: this file, `scripts/gsc_*.py`, `cert/gsc/`.

Labels: PROVED, CERT (computer-assisted, rigorous), IND (float, indicative), OPEN.

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | Quantity | s_* := min_m sin²_a(J_m, T_m), where a = ‖Δu‖²/2π per ψ-mode (the −Δ pairing), J = CORE of gal_basis doc80 (C² quintic-Hermite vertex functions, wall ψ″(1), bubbles n ≤ p_e−6, and the m = 0 flux dof), T = T_B (bubbles n ≥ p_e−5 on every element, including the lift element), global M = 603. This is the viscous factor of 62's Σ, per 80 §3.5 | definition |
| 2 | **Reduction (Lemma 1)** | Exact at global M: the energy splits over m, and for each m every T function is an element bubble. So "sin²_m ≥ λ" ⟺ each element's interior block is PD and one global nodal Schur matrix (≤ 88×88) is PSD. The per-element blocks are generalized eigenproblems of size ≤ 107 | PROVED |
| 3 | **No purely element-local bound exists (Lemma 1′)** | For every element and every m, the local angle sin²_{a_e}(P_{p_e}, T_e) = 0, because of the kernel functions r^{±m} (ln r at m = 0). So the nodal coupling is essential. This is why only the condensation form is exact | PROVED |
| 4 | Polynomial weight (Lemma 2) | a_e = h c⁻⁵∫(1+ξ/γ)⁻⁵[…]dξ is replaced by its Taylor weight τ₂₄. We have (1−η)a ≤ ã ≤ (1+η)a with η ≤ 2.9e-21, and every ã integral is then exact by arb Gauss–Legendre | PROVED |
| 5 | Infinite tail T_∞ (Lemma 3) | ã(y, t_∞)² ≤ R(y) ã(t_∞), with R element-local and computable exactly (the cross terms vanish beyond degree K+J, proved by integration by parts). One PSD test covers J, T_N and T_∞. Its effect is < 1e-5 at N = 48 | PROVED |
| 6 | **Certificate, all m = 0 … 603** (604 modes, N = 48, J = 24) | **604/604 CERT. s_* ≥ 0.7387·(1−η)/(1+η) ≥ 0.73869, binder m = 603.** m ≤ 597: ≥ 0.7447. m ≤ 403: ≥ 0.915. For m > 603, J_m = {0}, so sin² = 1 | **CERT** |
| 7 | Upper side | Global float value 0.73882 (m = 603). Per-element bubble-only angle on element 27 = [94.79, 99.99]: 0.73897. That angle is an upper bound on s_* (IND, float). **So s_* ∈ [0.7387, 0.7390].** 80's 0.738 is confirmed. The nodal coupling costs only 1.5e-4 | CERT / IND |
| 8 | Independent cross-check | gal_basis's own Jacobi bubbles and Hermite code, with a direct r-formula for a (no θ-calculus, no Taylor weight) and a dense Schur complement: 0.738822 vs 0.738822 (m = 603), 0.966938 vs 0.966937 (m = 302), 0.997563 vs 0.997562 (m = 0, 1). Nodal blocks agree to 5e-13 | IND (validation) |
| 9 | **g** (75's convention) | g = ‖T‖/s_* = 69.8/0.7387 = **94.5**. 80's 94.6 is confirmed; ‖T‖ = 69.8 is 54's value and is not re-certified here | CERT (factor) |
| 10 | Alternatives | −PΔ pairing: sampled 11 modes CERT, identical to −Δ at every sample (0.7385 at m = 603). LIFT in J: 0.73877 (IND; near-null free end, §4). Energy-orthogonal tail T⊥: 1 by construction (97). Jacobi vs integrated-Legendre bubbles: identical spans, so the certified number is basis-independent (PROVED) | see §4 |
| 11 | Still OPEN (not this item) | 62's full γ_Σ in form (b), γ_T − λ₊(sym L_tc C L_ct), with the convective coupling: it needs certinv's λ_max(sym P). LIFT-in-J rigorously. The full −PΔ sweep (command in §5). ‖T‖ = 69.8 | OPEN |

**Headline.** The viscous Schur factor on the 80 §3.4 layout is **rigorously ≥ 0.7387** over all 604 ψ-modes. The float value 0.738 was right to 3 digits, and g = 94.5. The reduction to per-(m, element) problems is exact **only** as static condensation (interior eigenproblems plus a ≤ 88-dim nodal matrix per m). A purely element-local bound is provably impossible (Lemma 1′).

## 1. Setting and the reduction

### 1.1 Per-mode energy [PROVED]
For ψ = φ(r)e^{imθ}, ‖Δu‖² = 2π·a(φ) with a(φ) = ∫[(Lφ)′² r + m²(Lφ)²/r] dr and L = ∂² + ∂/r − m²/r². This is 80 §2.1 and 61 P4.

On element e = [c−h, c+h], let r = c + hξ, γ = c/h, u = γ + ξ, and θ = r∂_r = u∂_ξ. Then L = r⁻²(θ² − m²) and ∂_r(r⁻²q) = r⁻³(θ−2)q, so

  a_e(x,y) = h c⁻⁵ ∫₋₁¹ (1+ξ/γ)⁻⁵ [((θ−2)q_x)((θ−2)q_y) + m² q_x q_y] dξ,  q = (θ² − m²)x.

θ preserves polynomial degree, so the bracket is a polynomial. Expanding in m² gives a_e = A₀ + m²A₁ + m⁴A₂ + m⁶A₃ with T₀ = u³D³ + u²D² − uD, T₁ = uD − 2, T₂ = u²D² + uD (`gsc_elem.py` docstring). The independent check (#8) uses the raw r-formula instead.

### 1.2 Lemma 1 (exact reduction at global M) [PROVED]
With M_e ≡ M = 603:
- (i) J = ⊕_m J_m and T = ⊕_m T_m are a-orthogonal across m, so sin²(J, T) = min_m sin²(J_m, T_m). For |m| > M, J_m = {0}.
- (ii) For |m| ≤ M, T_m = ⊕_e T_e with T_e = cl span{B_{e,n} : n ≥ p_e−5} = {t ∈ H₀³(e) : t ⊥_{L²} P_{p_e−6}}. This set does not depend on the bubble family: for Jacobi (1−ξ²)³P⁽³'³⁾ and for I³P_{n+3}, ∫t‴π = −∫tπ‴.
- (iii) Every T function is interior to one element, and a is a sum of element integrals. So for X = J ⊕ T_N the form M(λ) = ã_X − R − λE_Jã E_J is a sum of element forms coupled only through the vertex dofs.
- (iv) Consequently, M(λ) ⪰ 0 ⟺ every element interior block (J-bubbles ⊕ T bubbles, size K_e−5 ≤ 107) is PD **and** Σ_e S_e(λ) ⪰ 0, where S_e is the Schur complement onto the element's ≤ 6 vertex dofs. The global nodal matrix is ≤ 88×88.

This is static condensation, and it is exact. **Why global M matters:** with an M-jump, the vertex functions at the jump node belong to T for some m (54 rule). T is then not interior, and the λ-shift and the T_∞ bound act on shared dofs, so (iii) fails. That is the structural reason behind 80 §2.3's collapse.

### 1.3 Lemma 1′ (no element-local bound) [PROVED]
Fix e and m ≥ 1. Take the (p_e+2)-dimensional space P_{p_e}(e) ⊕ span{r^{−m}}. Membership in T_e imposes p_e+1 linear conditions (6 for H₀³ and p_e−5 for ⊥P_{p_e−6}). So some t = j + βr^{−m} ∈ T_e exists with β ≠ 0, since P_{p_e} ∩ T_e = {0}. Because L r^{−m} = 0, a_e(t − j) = 0, and hence sin²_{a_e}(P_{p_e}, T_e) = 0. At m = 0, use ln r.

Every element-local relaxation of J (J|_e ⊂ P_{p_e}) therefore gives 0. Any valid reduction must keep the C² vertex coupling, as Lemma 1 does. The same kernel functions are what make the free-end (LIFT) variant near-singular numerically (§4).

## 2. The certificate

### 2.1 Lemma 2 (polynomial weight) [PROVED]
w = (1+ξ/γ)⁻⁵ and τ_J = Σ_{k≤J} C(k+4,4)(−ξ/γ)^k. Then |w − τ_J| ≤ η w on [−1, 1], with η = (1+1/γ)⁵ C(J+5,4)γ^{−J−1}/(1 − (J+6)/((J+2)γ)), computed in exact rationals.

The bracket is ≥ 0 on the diagonal, so (1−η)a ≤ ã ≤ (1+η)a on any space. With γ ≥ 10.15 and J = 24, η ≤ 2.9e-21.

All ã entries are polynomial integrals of degree ≤ 2K+2J+6. Gauss–Legendre with Q = K+J+4 arb nodes (`arb.legendre_p_root`, prec 256) is exact for them, so only arb radii remain (≤ 1e-56 relative).

### 2.2 Lemma 3 (the infinite tail) [PROVED]
Split T_e = T_N,e ⊕ T_∞,e at bubble index K−5, with K = p_e + N. For y ∈ X|_e and t ∈ T_∞,e ⊂ H₀³, integration by parts (all boundary terms carry t, t′ or t″ at ±1) gives ã_e(y, t) = ∫ g̃_y t dξ with g̃_y ∈ P_{K+J}.

Writing t‴ = Σ_{n≥K−2} c_n P̃_n:
- ã_e(y, I³P̃_n) = √((2n+1)/2)·ã_e(y, B_{n−3}), and this vanishes for n−3 > K+J.
- So |ã_e(y,t)| ≤ ‖r_e(y)‖‖t‖‖‖_{L²}, where r_e(y)_n = √((2n+7)/2)·ã_e(y, B_n) for n = K−5 … K+J. These are the stored C blocks.

Lower bound on the tail energy:
- ã_e(t) ≥ (1−η) h c⁻⁵ ∫ w(Θt)², with Θ = (θ−2)(θ²−m²) = u³D³ + u²D² − (1+m²)uD + 2m².
- w u⁶ = γ⁵u, and θ_j bounds the Legendre-tail Poincaré constants: θ₂ = ab(K−2), θ₁ = θ₂ab(K−3), θ₀ = θ₁ab(K−4).
- Together these give ã_e(t) ≥ K_e⁻¹‖t‖‖², with K_e⁻¹ = (1−η)h⁻⁴(γ−1)(1−ε′)² and ε′ = θ₂/(γ−1) + (1+m²)θ₁/(γ−1)² + 2m²θ₀/(γ−1)³. Here ε′ ≤ 0.36 at N = 48.

Cauchy–Schwarz over elements then gives |ã(y,t_∞)|² ≤ R(y)ã(t_∞), with R = Σ_e K_e r_eᵀr_e.

**One test.** Suppose M(λ) = ã_X − R − λE_JãE_J ⪰ 0. Then for all j ∈ J, t_N ∈ T_N and t_∞ ∈ T_∞:

  ã(j+t_N+t_∞) ≥ ã(y) − 2√(R(y)ã(t_∞)) + ã(t_∞) ≥ ã(y) − R(y) ≥ λã(j),  with y = j+t_N.

So dist²_ã(j, T) ≥ λã(j), and **sin²_a(J_m, T_m) ≥ λ(1−η)/(1+η).** This avoids the product loss λ(1−c_∞) of the gsig draft.

### 2.3 Verified PSD by condensation [PROVED + CERT]
The element matrices are formed in double precision from the arb data, with the entrywise bound Σ_k m^{2k}(rad_k + γ₈|A_k|). They are scaled by exact powers of 4.

For each element, with a shift σ on the interior only:
- L = chol(B − σI), W = L⁻¹M_in, S = M_nn − WᵀW.
- The identity M_e − σE_int = F diag(I, S*) Fᵀ + Δ_e is exact.
- |Δ_e| ≤ E_e + γ_{k+1}|L||Lᵀ| + γ_k|L||W| (Higham Thm 10.3 and Thm 8.5; the bound holds for any summation order, so blocked BLAS/LAPACK is covered).

Globally: zᵀMz ≥ z_Nᵀ(ΣP̂ᵀS*P̂)z_N + (σ − max‖Δ_e‖_F·λ_max(ΣQ_eᵀQ_e))‖z‖². The nodal matrix is then shown ⪰ σI by a second verified Cholesky, with the scatter and accumulation errors included.

**U basis at m = 0.** The flux dof on the 1/128-wide lift element plus constants forms a near-null direction (scaled eigenvalue ~1e-16), which float arithmetic cannot certify. At m = 0 the vertex value functions are replaced by the cumulative U_i = Σ_{k≥i}(k,0), which equal 1 on [x_i, 100]. This is a triangular change of basis, so it spans the same J. The local constant row is formed in arb (exactly 0 at m = 0, radius 1e-56). With this, m = 0 certifies with λ_G = 61 and σ = 2.6e-11.

Typical run: σ ≈ 8e-13, max‖Δ_e‖ ≈ 1.4e-13, nodal error ≈ 1e-13.

## 3. Results (`cert/gsc/cert_D_core_*.log`, `cert_D_core_tight_598_603.log`, `local_diag.log`)

| m | certified λ | float est. | min_e bubble-only s_e (upper, IND) and binder element |
|---|---|---|---|
| 0, 1, 2 | 0.9972 | 0.99756 | 0.99756, e19 [34.1, 41.6] |
| 100 | 0.9966 | 0.99696 | 0.99698, e19 |
| 201 | 0.9895 | 0.98982 | — |
| 302 | 0.9666 | 0.96693 | 0.96694, e25 [81.6, 89.6] |
| 403 | 0.9151 | 0.91542 | — |
| 452 | 0.8797 | 0.88002 | 0.88002, e27 [94.8, 100] |
| 503 | 0.8366 | 0.83691 | — |
| 597 | 0.7447 | 0.74506 | — |
| 600 | 0.7419 | 0.74194 | — |
| **603** | **0.7387** | **0.73882** | **0.73897, e27** |

- λ is monotone decreasing in m over the whole run, and all 604 modes were run (no interpolation).
- Convergence: T_N-only values at N = 16 and N = 48 agree to 1e-6 (0.738822). With R the change is < 1e-5. The certification margin was 3e-4 on the sweep and 3e-5 on m ≥ 598.
- Runtime: stage A 592 cpu-s (29 elements, arb). Stage B 604 modes took ≈ 36 min wall on the 2 local cores, in 6 chunks of 7–12 min. One chunk ran 12 min, over the 10-min rule; noted. No pod run was needed.

## 4. Alternatives ("tail choice", J choice, pairing)

| variant | result | label |
|---|---|---|
| T_B, −Δ pairing (the certificate) | **≥ 0.7387** | CERT |
| T_B, **−PΔ pairing** (72). a_P = a − E(f₁, f₁₀₀), where E is the exact annulus Neumann-to-Dirichlet form (m coth(m ln 100)|ψ″(1)|² for the wall function, 97 §1.3; general 2×2 closed form in `gsc_cert.ntd_form`). T has ω = 0 at both walls, so only J rows change. Note sin²_P ≤ sin²_D in general, so the D certificate does not imply P | m ∈ {1, 2, 5, 20, 100, 200, 302, 400, 500, 550, 603}: all CERT, **identical to D** (0.7385 at 603). The binder sits at r ≈ 95–100, far from the wall term. Full sweep: command in §5 | CERT (sampled) |
| J = CORE ∪ LIFT (node r = 100, q = 0, 1, 2 in J at every m) | 0.997563 / 0.966938 / **0.738772** at m = 1 / 302 / 603 (dense, near-null dropped). LIFT costs 5e-5 and stays above the certified 0.7387. Not certified: the free end admits near-kernel functions (αr^m + βr^{−m} continued to the wall; Lemma 1′'s mechanism), with scaled eigenvalue ~1e-16. A rigorous version needs a kernel-adapted end basis (as the U basis does for m = 0) | IND |
| Energy-orthogonal tail T⊥ (97) | sin² = 1 by construction (g = 69.8). Its per-mode Poincaré is OPEN (97 #8), so this is not an alternative certificate for the Galerkin tail | PROVED (def.) |
| Bubble family (Jacobi vs I³P) | identical T_B spans (Lemma 1 (ii)), so the same number. This answers 80 S9 for the builders' basis | PROVED |
| Truncation of T (80 used Lt = 16) | N = 16 vs 48: same to 1e-6. So 80's truncated-T values were already converged, and the T_∞ correction is < 1e-5 | CERT |
| Layout μ* = 1.3 (80's fallback, float 0.551) | not run (would need a new element table in gal_basis; ~45 min). The pipeline takes any `RadialBasis` layout | — |

## 5. Reproduction

```
cd /root/cyl/prod/final_proof/scripts
seq 28 -1 0 | xargs -P 2 -I{} env OMP_NUM_THREADS=1 python3 gsc_elem.py {} 48 24          # stage A (arb), ~5 min on 2 cores
for r in 0:100 101:201 202:302 303:403 404:503 504:603; do OMP_NUM_THREADS=1 python3 gsc_cert.py ../cert/gsc 48 24 cert $r core D; done
OMP_NUM_THREADS=1 python3 gsc_cert.py ../cert/gsc 48 24 cert 598:603 core D 3e-5          # tight binder
python3 gsc_check.py ../cert/gsc 48 24 0,603 core ; python3 gsc_local.py ../cert/gsc 48 24 0,302,603
```

Pod (≤ 32 cores, < 2 GB), for the full −PΔ sweep:

```
cd /root/cyl/prod/final_proof/scripts && python3 -c "print('\n'.join(f'{a}:{min(a+18,603)}' for a in range(0,604,19)))" | xargs -P 32 -I{} sh -c 'OMP_NUM_THREADS=1 python3 gsc_cert.py ../cert/gsc 48 24 cert {} core P > ../cert/gsc/cert_P_$(echo {} | tr : _).log 2>&1'
```

Expected ~3 min. It needs `cert/gsc/elem_*_N48_J24.npz` (21 MB) copied, or stage A rerun with `-P 29`.

## 6. Self-referee (adversarial)

- **S1. Scope.** This certifies the *viscous factor* s_* of 80 §3.5, i.e. the J/T_B angle in ‖Δ·‖. It is **not** 62's full γ_Σ in form (b), γ_T − λ₊(sym L_tc C L_ct) with the convective coupling. That needs certinv's λ_max(sym P) (D1-c) and is the minimal missing input for "γ_Σ certified". The link "viscous part of Σ ≥ ν·s_*‖Δt‖²" is 80 S1's argument, accepted by the 80–81 referee and not re-proved here.
- **S2. Which J.**
  - J is gal_basis doc80's core: bubbles n ≤ p_e−6, the ψ″(1) wall function (CORE since M_w = M), and the m = 0 flux dof.
  - BASIS_SPEC §1 still lists n₀,e from "54/71" as PROVISIONAL. If the builders' core degree differs from 80 §3.4's p_e, the certificate must be rerun (~45 min; the code takes p from gal_basis).
  - Including the flux dof makes J larger, which is conservative.
  - LIFT in J is IND only (§4).
- **S3. Direction of every approximation.**
  - Taylor weight: a two-sided (1±η) factor.
  - T_∞: a proven upper bound R.
  - Float: a priori backward errors plus input radii, with σ verified ≥ the needed value on every mode.
  - The float estimate only picks λ; it is never used as a bound.
- **S4. Lemma 3 closure.** T_∞ is infinite-dimensional. The functional ã_e(y, ·) is H³-continuous, and the Legendre expansion of t‴ converges in L², so the finite sum (n ≤ K+J+3) is exact, not truncated. ε′ < 1 is checked per (e, m) (max 0.36).
- **S5. Lemma 1′ vs 80's "per-element binder".** 80 computed a global J against element T, which is not a local problem. The per-element *upper* bounds in §3 (bubble-only) are valid because J_b,e ⊂ J. They show the nodal coupling costs 1.5e-4 at the binder.
- **S6. m = 0 conditioning.** Without the U basis, the certified value at m = 0 would be 0.034 (spurious: a near-null direction from the thin lift element's flux function plus constants). The U basis is a basis change within J, not a relaxation.
- **S7. η uses γ ≥ 10.15 on the geometric elements.** The lift element has γ = 25 599 and η = 1.5e-106. The global max, 2.9e-21, is used.
- **S8. Reuse of earlier code.** The unrun `gsig_*.py` draft (B7b/100) had the same product-form tail bound λ(1−c_∞), the vertex basis at m = 0 (which fails; S6), and Gauss plus Taylor-remainder quadrature on the rational weight. 145 replaces all three (Lemma 2, the one-test Lemma 3, the U basis). gsig was not edited; the ledger owner may delete it.
- **S9. Independent validation** (#8) shares only the definition of a. It uses different bubbles, Hermite code, formula for a, quadrature (numpy leggauss, 40 extra nodes on the true rational weight) and linear algebra (dense Schur plus eigh). The agreement to 1e-6 shows the same subspaces and form were certified.
- **S10. Time harmonics.** The viscous Gram is k-independent (80 S11), so the certificate covers every k. Fix(S) (m = 0 only at odd k) only removes cases.

## 7. Proposed ledger line (for the ledger owner; 02 not edited)

> 145 γ_Σ (viscous factor, B7b): CERT. Exact reduction at global M = per-(m, element) interior eigenproblems + one ≤ 88-dim nodal Schur matrix per m (Lemma 1). A purely element-local bound is impossible (kernel r^{±m}; Lemma 1′). Polynomial weight (η ≤ 2.9e-21), infinite tail via one R-shifted test, verified condensed Cholesky, U basis at m = 0. **All 604 modes: sin²_min ≥ 0.7387 (m = 603; float 0.73882, local upper bound 0.73897) ⇒ g = 69.8/0.7387 = 94.5 (80's 94.6 confirmed).** −PΔ: sampled 11 modes, identical (full sweep = pod command in 145 §5, ~3 min). LIFT in J: IND 0.73877. T⊥: 1 by definition. Bubble family irrelevant (same T_B). OPEN: 62 form (b) convective term (certinv λ_max(sym P)), LIFT rigorous, ‖T‖ = 69.8.
