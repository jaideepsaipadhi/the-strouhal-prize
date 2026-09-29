# mid_etam1b_LEMMA — (k=1,m=+1) p=1 term in non-divergence form; decay in R (mid-etacoup-m1-min, round 1, awaiting referee)
Pure math. No computation run. No MORNING_RUNS entry. Corrects mid_etam1_LEMMA §4 (rejected headline, MIDDLE_LOG l.1759ff).
Setting: ASM_ETACOUP §1-2 (line 27 option), ν=0.04, Ω=0.3825, λ_1=iΩ, c_1=5.845e-3 (1/c_1≈171), W=√(1+r)√(1+s), s=r−x₁.

## 1. The term, both forms (PROVED)
Row k=1, column j=0: T h = (v̄_1·∇)h_{ω,0}. X weights on column 0: W|h_ω0|, W²|∇h_ω0| (and div v̄_1=0).
 (D) divergence form: W³|v̄_1 h_ω0| ≤ W²|v̄_1|·W|h_ω0|  → contribution ≤ (M1_1+S_1)·B_D(R), B_D := sup_{r≥R} W²|v̄_1|.
 (N) non-divergence:  W³|v̄_1·∇h_ω0| ≤ W|v̄_1|·W²|∇h_ω0| → via ASM_ETACOUP steps (i),(iii) (no surface term, no ∇K):
     contribution ≤ M0_1·B_N(R), B_N := sup_{r≥R} W|v̄_1|.
 Hence the (1,+1) entry of η_coup,1 is ≤ 2ρ·min{(M1_1+S_1)B_D, M0_1 B_N}. Both bounds are valid simultaneously, so the min is valid. ∎
Remark: since W ≥ √(1+R) on r≥R, B_N ≤ B_D/√(1+R); so (N) wins whenever M0_1 < √(1+R)(M1_1+S_1), e.g. always at R=100,200
(909 < 10.05·786; 490 < 14.2·580, floating constants). Form (N) is the one to use.

## 2. Circulation lemma (PROVED, given x̄ ∈ X and the harmonic equations)
Γ_k(r) := ∮_{|x|=r} v_k·dl. For k≠0: ikΩ Γ_k(r) = −∮_{|x|=r} [(u ω)_k·n − ν∂_nω_k] dl (circulation balance of the k-th
harmonic; pressure is single valued). With W³|ω_k|, W²|∇ω_k| bounded and ∮_{|x|=r} W^{−3} dl ≤ r(1+r)^{−3/2}·∫(1+rσ)^{−3/2}dθ
≤ 4√2·r^{−1}(1+o(1)) (σ≈θ²/2, ∫(1+t²)^{−3/2}dt=2), and ∮W^{−2}dl = O(r^{-1/2}·log-free) → 0, one gets Γ_k(r) = O(r^{−1/2}) → 0,
in particular Γ_k(∞)=0 for every k≠0 (the nonlinear flux (uω)_k is a finite sum of products bounded the same way, u bounded).
Consequence: the far field of v̄_1 has NO monopole (point-vortex, 1/r) term. This is what the rejected §4 implicitly needed.

## 3. Decay theorem (PROVED under hypothesis H_mom)
H_mom: ∫_{r>R0} (1+|x|)^{2+ε}|ω̄_1| dx < ∞ for some ε>0 (and the same for the finite cylinder/inner part, trivially).
Claim: sup_{r≥R} W|v̄_1| = O(1/R) as R→∞ (uniformly in angle: upstream, lateral AND wake).
Proof. Extend ω̄_1 by the (bounded, compactly supported) Biot–Savart-equivalent inner distribution; v̄_1 = ∇^⊥Δ^{−1}ω̄_1 on r>R0 up to a
harmonic field decaying at least like r^{−2} (Γ_1(∞)=0 kills the r^{−1} harmonic mode). By H_mom, ω̂ ∈ C^{2}; ω̂(0) = Γ_1(∞)=0 by §2.
So v̂(ξ) = iξ^⊥(ξ·∇ω̂(0))/|ξ|² + iξ^⊥ O(|ξ|²)/|ξ|²: the first is the Fourier transform of an exact dipole field D·∇∇^⊥log r/2π
(|·| ≤ |D|/(2π r²)·2), the second is a kernel with remainder o(r^{−2}) by the standard multipole expansion with 2+ε moments.
Thus |v̄_1(x)| ≤ (|D|/π + o(1)) r^{−2}, D = ∫ x ω̄_1 (complex 2-vector), and W ≤ √(1+r)√(1+2r) ≤ √2(1+r) gives
W|v̄_1| ≤ √2(1+r)(|D|/π+o(1))/r² = O(1/R). ∎
Also B_D = sup W²|v̄_1| → 2|D|/π·(1+o(1)) upstream: O(1), non-decaying — this is exactly the §4 artefact, now isolated to form (D).
Status of H_mom: NOT proved here. It is expected: for k≠0 the k-row symbol (λ_1+ν|ξ|²+iξ₁)^{−1} is smooth at ξ=0 (λ_1≠0), and the
linear wake of ω̄_1 decays like e^{−c_1 x}. The only algebraic source is (v̄_1·∇)ω̄_0 + (v̄_0·∇)ω̄_1, which is a product of an
exponentially-decaying-in-x factor... only if v̄_1 already decays — a bootstrap, not closed here. Without H_mom, the X norm alone
gives only B_N ≤ ‖x̄‖ (bounded, no decay proved).

## 4. Sector picture at feasible R (ESTIMATE, not measured on x̄)
The multipole regime needs R ≫ 1/c_1 = 171 and ≫ wake width; R=100–200 is NOT in it. Model ω̄_1 in the wake as a vortex
sheet with density γ(x) = γ̃ e^{(iΩ−c_1)x} (Gaussian width √(2νx) ≈ 4 at x=200 ≪ 1/Ω=2.6? comparable — a smeared sheet):
 - wake (s ≲ 1, W ≈ √(1+r)): |v̄_1| ≈ |γ|/2 ⇒ W|v̄_1| ≈ ½|γ̃|√(1+R)e^{−c_1R}; max of √r e^{−c_1 r} at r=1/(2c_1)≈86.
   At R=200: ½|γ̃|·14.2·0.311 = 2.2|γ̃|; at R=100: 1.1·... = ½|γ̃|·10.05·0.557 = 2.8|γ̃|. Decays only for R>86, e-fold length 171.
 - lateral (|y| ≲ few/Ω beside the sheet): |v̄_1| ≈ ½|γ|e^{−Ω|y|}, W ≤ √(1+r)(1+|y|/√(2r)) ⇒ ≤ wake value ×(1+o(1)): wake dominates.
 - upstream/far lateral (s ≳ r): dipole, W|v̄_1| ≈ √2|D|/(πR): at R=200, 2.3e-3|D| — negligible.
 So at R=200: (1,+1) term ≈ 2ρ·M0_1·2.2|γ̃| ≈ 2.2e3·|γ̃| (form N), vs form D: 2ρ·580·max(201·0.311·|γ̃|/2, 2|D|/π) ≈ 7.3e4|γ̃| + O(|D|).
 γ̃ (wake k=1 sheet strength, extrapolated to x=0) is NOT known; it needs forward-team data (∫ω̄_1 dy across the wake at 2–3 x-stations).

## 5. Correction to mid_etam1_LEMMA §4
REPLACE "A_1^{(1)} = sup W²|v̄_1| is O(1) and does not decay in R ... even R→∞ cannot make row k=1 small" BY:
"In form (D) the p=1 (1,+1) term is O(1) (non-decaying) upstream. ASM_ETACOUP l.27 allows form (N), whose datum
sup_{r≥R}W|v̄_1| decays: O(1/R) under H_mom (proved, §3; Γ_1(∞)=0 proved, §2), and at feasible R≈100–200 it is dominated by the wake
sector, ≈ ½|γ̃|√(1+R)e^{−c_1R} (estimate). The (1,+1) term is therefore NOT a structural obstruction; it is small only if
M0_1·|γ̃|·√R e^{−c_1R} is small, which at R=200 needs |γ̃| ≲ 1e-4 per unit of target η — an unmeasured, likely failing, size."
The global verdict (sup-weight Neumann step does not close at feasible R) remains inherited from ASM_ETACOUP (M0_1=490 ~ 1/c_1).

## 6. Status
| piece | status |
|---|---|
| min{(M1+S)B_D, M0 B_N} valid; form N wins for R≥100 | PROVED (constants floating) |
| Γ_k(∞)=0 for k≠0 (no monopole) | PROVED (flux O(r^{-1/2}) from X weights; referee check of the nonlinear flux bound welcome) |
| sup W|v̄_1| = O(1/R) | PROVED conditional on H_mom (2+ε moments of ω̄_1); H_mom OPEN (bootstrap) |
| rejected non-decay claim | CORRECTED (artefact of form D) |
| wake-sector size ½|γ̃|√(1+R)e^{−c_1R}, numbers 2.2|γ̃| (R=200) | ESTIMATE (vortex-sheet model); γ̃ unmeasured |
