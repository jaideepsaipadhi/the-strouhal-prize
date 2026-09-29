# nkp_NORM — an NK norm X satisfying (H-X) (item nk-pointwise-norm, prefix nkp)
Pure mathematics. The only computation was a <1 s evaluation of the lattice sums in §2. No MORNING_RUNS entry: no computation closes the remaining gaps.
Inputs: dre_DR.md §2, NIGHT_LOG "dR-enclosure", ASM_NORM_RB §1-2, ASM_WNORM §1, nconv_NORM, ROUTE_B_RESIDUAL items 9-10, ASM_THEOREM §2.2/R4, ASSEMBLY_LOG l.1287 (asm-rbw-optA).

(H-X): ‖·‖_X is l^1 in the time harmonics and sup_{t,θ} √(1+R)|w(R,θ,t)| ≤ ‖w‖_X, where w is the velocity perturbation. Target: R = 100, √101 = 10.05.

## 0. Diagnosis [P]
- The finite (P) part of X is ASM_NORM_RB with ρ = 1. It carries a0 = sup Ŵ|∇ψ0| and a1 = Σ_{j≠0} sup Ŵ²V|∇ψ_j| (V = (1+r)^σ). That part is l^1 in k and pointwise.
- Weight on the circle [P]: Ŵ_h² = (1+r)(1+s_h(r−x1)) with s_h ≥ 0, so Ŵ_h(R,θ) ≥ √(1+R) for every θ. Equality holds only on the wake ray θ = 0 (ASM_WNORM §1). So the wake ray is not a problem for the weight.
- The violation comes only from the tail Q (k ≥ K = 36, or m > M), which ROUTE_B_RESIDUAL item 9 and ASM_THEOREM §2.2 carry in κ‖Qv‖_{H¹}. Two reasons it fails:
  (i) velocity-H¹ has an H^{1/2}(S_R) trace, and H^{1/2}(S¹) is not in L^∞. The constant Σ_n (1+n²)^{-1/2} diverges logarithmically.
  (ii) An l² sum in k does not dominate Σ_k sup|u_k|.
- Parabolic scaling obstruction [P, scaling argument]: L² data in (t,x) give u in the parabolic H^{2,1} space. In 2+1 dimensions (parabolic dimension 4) this is exactly the borderline for embedding into C. Concretely, (ikΩ−νΔ)^{-1}: L²→H^{1+ε} costs |k|^{-(1-ε)/2}, and Σ_k |k|^{-(1-ε)/2}‖g_k‖ with (‖g_k‖) ∈ l² needs Σ|k|^{-(1-ε)} < ∞, which fails. **So no unweighted Hilbert tail with L² data can deliver (H-X).** Some extra time regularity ⟨k⟩^s (s > 0) must be put into Y_tail and X_tail.

## 1. Two designs
**Design I (all-sup).** X = ASM_NORM_RB on all k and all spatial content, with no Hilbert tail. P/Q is then only an operator splitting.
(H-X) [P]: √(1+R)|w(R,θ,t)| ≤ Ŵ|u0| + Σ_{j≠0} Ŵ²V|u_j|·(Ŵ V)^{-1}√(1+R) ≤ a0 + a1(1+R)^{-1/2-σ} ≤ ‖w‖_X. The constant is 1.
Cost: every Hilbert tail lemma has to be redone in weighted C^α (list in §4). The new core lemma would be a weighted-sup resolvent bound for ikΩ + Oseen, |k| ≥ K. Its whole-plane kernel is (1/2π)K0(√(ikΩ/ν)|x|), with L¹ norm (1/(|k|Ω))∫_0^∞|K0(e^{iπ/4}s)|s ds < ∞. So an O(1/|k|) bound is structurally available [P structure, whole plane]. The weights, the wall and the DtN are [open].

**Design II (hybrid, RECOMMENDED).** Keep the Hilbert tail lemmas and add a time weight and a trace seminorm:
  ‖v‖_X = ‖Pv‖_{ASM_NORM_RB} + max( κ‖Qv‖_{H¹,s}, λ·N_T(Qv) ),
  ‖Qv‖²_{H¹,s} := Σ_k ⟨k⟩^{2s}‖(Qv)_k‖²_{H¹} (the old norm times ⟨k⟩^s; 0 < s ≤ 1, recommend s = 1/4),
  N_T(Qv) := Σ_k √(1+R)·‖u_k(R,·)‖_{H^{1/2+ε}(S¹)}, with ‖f‖²_{H^{1/2+ε}} = Σ_n (1+n²)^{1/2+ε}|f̂_n|² (n = angular mode in θ, independent of R), and λ := C_ε.
Y_tail changes the same way: it gets the weight ⟨k⟩^s.

## 2. Embedding constants [P]
(E1) Circle trace. For vector-valued f on S¹, sup_θ|f| ≤ Σ_n|f̂_n| ≤ C_ε‖f‖_{H^{1/2+ε}} by Cauchy-Schwarz, with C_ε² = Σ_{n∈Z}(1+n²)^{-1/2-ε} ≤ 3 + 1/ε.
  Values: ε = 1/2 gives C = √(π coth π) = 1.7758 (closed form). ε = 1/4 gives 2.291 (bound 2.646). ε = 0.1 gives 3.283 (bound 3.606). The sums were evaluated by float in <1 s; the closed-form upper bound √(3+1/ε) is [P].
(E2) Time. sup_t|Σ_k u_k e^{ikΩt}| ≤ Σ_k|u_k| holds pointwise [P]. So sup_{t,θ}√(1+R)|Qu(R)| ≤ C_ε·N_T(Qv) = λN_T ≤ ‖v‖_X.
(E3) Combined with §1-I for the P part: sup_{t,θ}√(1+R)|w(R)| ≤ a0 + a1(1+R)^{-1/2-σ} + λN_T ≤ ‖w‖_X. So **(H-X) holds with constant 1 [P]**, and dre_DR §2 gives sup|w| ≤ r*/√101 = 0.0995 r* unconditionally, given the definitions.
(E4) Optional variant. If N_T is replaced by the Hilbert version N_T2 = (Σ⟨k⟩^{2s'}·(1+R)‖u_k(R)‖²_{H^{1/2+ε}})^{1/2} with s' > 1/2, then N_T ≤ (Σ_{|k|≥K}|k|^{-2s'})^{1/2}N_T2 ≤ (2/((2s'-1)(K-1)^{2s'-1}))^{1/2}N_T2. At s' = 1, K = 36 this is √(2/35) = 0.239, so the total factor is 1.7758·0.239 = 0.4245 [P]. The cost is that delivery then needs s' > 1/2 in Y_tail, which is harder. The l¹ version above is preferred.

## 3. Delivery lemma needed (the one new analytic item) [OPEN, sketch E]
Lemma D. For h in Y_tail (⟨k⟩^s-weighted), N_T(𝒟^{-1}h) ≤ C_D‖h‖_{Y_tail,s}.
Sketch: the parabolic resolvent gives ‖u_k‖_{H^{1+ε}(annulus at R)} ≲ (|k|Ω)^{-(1-ε)/2}ν^{-(1+ε)/2}‖g_k‖ (interpolating the L² and H² bounds). The trace theorem then gives H^{1/2+ε}(S_R), and Cauchy-Schwarz in k gives C_D ≲ (Σ_{|k|≥K}|k|^{-(1-ε)-2s})^{1/2}·(...). This is finite iff 2s > ε, so take ε < 2s (for example s = 1/4, ε = 1/4 gives exponent 3/2, sum ≈ 2·2/√35 = 0.68).
Missing pieces [open]:
- H² regularity up to r = R under the DtN boundary condition (the tangential DtN symbol ~ √(ikΩ/ν + n²/R²) suggests it, but this is unproved);
- the wall-term defect (NIGHT_LOG l.120) at H² level;
- R-dependent trace constants from the annulus to S_R;
- the m > M, k < K spatial tail (finitely many k, so no summation issue; spatial H^{1+ε} is enough).
All constants are [E].

## 4. Which existing lemmas stay valid
Design II:
- VALID unchanged: the whole finite block, meaning ASM_NORM_RB §1-4 monomials, the ASM_WNORM consistency rule, the nconv_NORM Young bound C_h = 1, the D_X/D_Y certificate weights, and dre_DR §2-3.
- VALID up to a bandwidth factor [P]: Lemma 1 / round 6 / weighted-tail-lemma / the item-9 Schur bounds ‖𝒟^{-1}‖ ≤ 1/μ, ‖ℬ‖, ‖𝒞‖, and the H_DtN-Im numerical-range tail. For ⟨k⟩^s-weighted norms, 𝒟 couples k only within the orbit bandwidth N_x̄ (the diagonal part commutes with ⟨k⟩^s). Off-diagonal entries pick up ⟨k⟩^s/⟨k'⟩^s ≤ (1+N_x̄/K)^s, so the off-diagonal part of 1/μ, ‖ℬ‖ and ‖𝒞‖ is multiplied by at most (1+N_x̄/K)^s. REDO the arithmetic, not the proofs.
- MUST BE REDONE / NEW: Lemma D (§3). The ‖A‖ rows get a new T-row: ‖A‖_{Y→X} ≤ ‖A‖_old + λ·C_D·(tail share). The Z0/Z1 bookkeeping gains the same row. The ASM_THEOREM R4 embedding (X_tail → sup-weighted, used on the nonlinear term) is partly supplied: at r = R only, by λN_T. In the interior it is still missing, as before.
- k = 0 CAVEAT (asm-rbw-optA, ASSEMBLY_LOG l.1287): a0 = sup Ŵ|∇ψ0| over the whole plane is undeliverable (‖A‖ = ∞). (H-X) only needs a0 on r ≤ R (the NK domain; the exterior enters only through the DtN). Use a0^int = sup_{r≤R}Ŵ|∇ψ0|. The quoted cost is ≤ 14.2 (R=200) / 7.1 (R=50) [E; R=100 not computed, and presumably in between]. **(H-X) at k = 0 is [P] for the norm, but deliverability is conditional on this interior-only a0 row.**
Design I: all Hilbert tail lemmas above must be redone in weighted C^α, together with the resolvent lemma of §1. Not recommended unless Lemma D fails.

## 5. Nonlinear (Lipschitz) bound
- Enlarging X while Y is fixed cannot increase Lip: ‖F(x)−F(y)‖_Y ≤ Lip‖x−y‖_{X_old} ≤ Lip‖x−y‖_{X_new} [P]. So adding N_T changes nothing on the finite block (Lip_int = 2, nconv).
- The time weight ⟨k⟩^s in Y_tail: for 0 < s ≤ 1, ⟨j+l⟩^s ≤ ⟨j⟩^s + ⟨l⟩^s [P]. So each product term u_j·∇ω_l splits into two terms, each with the weight on one factor. The X_fin weight (1+|k|) ≥ ⟨k⟩^s dominates, and X_tail carries ⟨k⟩^s. Hence Lip_tail(new) ≤ 2·Lip_tail(old) [P, structural]. The mixed sup/H¹ product constant (G1, R4) is still open, exactly as before.
- Z2 = Lip(DF) inherits the same factor ≤ 2 on the tail rows.

## Status summary
[P]: the diagnosis (§0); Ŵ ≥ √(1+R) on the whole circle; C_ε (1.7758 at ε = 1/2); (H-X) with constant 1 in both designs, by definition of the norm; the bandwidth factor; Lip ≤ 2× on the tail.
[E]: C_D; the cost of the interior-only a0; all R-dependent trace constants.
[OPEN]: Lemma D (H² up to the DtN boundary); the Design-I weighted resolvent; the interior R4 embedding; G1.
