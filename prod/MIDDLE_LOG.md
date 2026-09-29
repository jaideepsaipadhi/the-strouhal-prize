
## mid-lemma1-t (mid_l1_) -- MID_LEMMA1.md -- awaiting referee
- PROVED (math, no compute): time-dependent Lemma 1 on Schur tail QLQ, |k|>=k0, exterior domain D, spaces
  X_Q = Q[H1_per(H) ∩ L2(D(A))], Y_Q = Q L2(H). ||D^-1||_{L2->L2} <= C_f/(k0*Om - Y0),
  Y0 = a*sqrt(G_s/nu) + G, C_f = 1 + a/(2 sqrt(nu G_s)); a,G,G_s = sup over (t,x). Existence by continuity method.
- Correction: prefactor C_f (~2.7) is not 1 (ASM N5.3 form); norms are L2->H1, NOT H^-1->H1 (RESIDUAL r7).
- DtN: proved via equivalence with the cutoff flow U_R = e1 + curl(chi_R psibar), NOT by testing on D_R; this needs the
  k-dependent DtN symbol gamma_k; the transfer FAILS with the steady symbol (DTN_HARMONIC).
- Numbers all INDICATIVE (Y0 ~12.8, k0 ~34-36); rigorous sup_t a,G,G_s of the orbit = INPUT (tail_). No MORNING_RUNS entry.

## mid-norms (mid_norm_) -- MID_NORMS.md -- awaiting referee
- PROVED (math only): weighted sup spaces are Banach algebras, constant 1 (Wiener algebra in time only for rho>=1); J: X x X -> Y row by row, constant 1;
  the k=0 divergence flux carries zero mass (flux ~ rho^-1/2); C_BS = inf ALSO for k!=0 (log-mass counterexample), so grad-psi in X is necessary;
  sup|psi_k|/r <= (sqrt2-1) sup W|grad psi_k| in Fix(S); Fix(S) equivariance of every row incl. the Oseen DtN (by uniqueness, not a multiplier), phase and D;
  Christoffel/Bernstein constants; int_D W^-4 <= 2pi/sqrt3 (so sup W^2 -> L2 constant <= 1.905).
- GAP found: in the r7 max-norm split, the coupling B: tail(H1/H2) -> sup-weighted P rows is UNBOUNDED (grad omega_h not in L^inf).
  Remedy: div-form P data + H2 subset L^inf (R^2 constant 1/(2 sqrt pi)) + extension constant E (MISSING). Split P/Q in time only.
- Check for spec_/nk_ (code reading): discrete DtN must satisfy P Lam P = Lam. No MORNING_RUNS entry.

## mid-coercive (mid_coer_) -- MID_COERCIVE.md -- awaiting referee
- PROVED (math; sympy check of IBP identity only): velocity-energy (psi-tested) coercivity on physical-angle projector
  Q_n0 (|n|>=n0 in theta), clamped wall exact, far field via MID_LEMMA1 T1-T3 (needs gamma_k DtN).
  Re<-Lv,v> >= nu(1 - beta/(n0^2-4))||grad v||^2, beta = sup r^2 s/nu, r^2 s = 2|(d_zeta^2-d_zeta)Psibar| (log-polar, closed form).
  Radial completion via pencil projector -> finite-codim tail W, ||D^-1||_{W'->H1} <= 1/mu, mu = nu(1-max(beta/(n0^2-4),1/Lambda)).
- CORRECTION to round 6/ASM N5.4: vorticity-L2 form unprovable at wall (no BC on zeta); M*~20-30 unsupported:
  far-wake strain gives r^2 s/nu ~ 53r -> n0 ~ 37 (R=25) .. 73 (R=100) physical modes (INDICATIVE), ~2 n0 phi-modes.
- Remains: beta from spectral orbit; pencil eigen-solve for Chebyshev transfer; tail interface with Lemma 1 across k0. No MORNING_RUNS entry.

## mid-trunc (mid_tr_) -- MID_TRUNCATION.md -- awaiting referee
- PROVED (math; sympy check of the clearing identity, closed-form numbers only): l1_rho is a Banach algebra with constant 1, and interpolation I_N is a contraction.
- PROVED: the harmonic-truncation residual R_K is FINITE (harmonics K<|k|<=2K) and exact. 3/2 padding makes the P_K products alias-free.
- PROVED: after multiplying rows by Th^3 (e^{2xi}Th^3 for the omega row), the phi-bandwidth is exactly 3 for the linear part and M̄+3 for DF.
  Uncleared, 1/Th has Fourier decay beta=0.798 at r=100, which needs ~112 modes to reach 1e-10.
- PROVED: the time bandwidth is exactly K. In xi, the entire coefficients have a Chebyshev tail <=1.1e-17 at n=30.
- PROVED: in the ultraspherical T->C2 Galerkin form, the blocks B and C are FINITE band matrices. So b, c and g_B are computable rigorously, replacing the indicative 2.4.
- PROVED: Theorem T4 turns a finite certificate plus eps_c, eta_ext and d into the ASM_SCHUR master bound.
- MISSING: the tail lemmas for the cleared operator (mixed scaling); the norm-transfer constants E_ts and E_st; the actual numbers, which need a new coefficient-space build.
- No MORNING_RUNS entry.

## mid-lemma1-t — ACCEPTED_WITH_CAVEATS (referee)
Checked line by line (math only; numbers re-evaluated in a 1-line python check).
VERIFIED:
- Steps 1-6: identities (a)-(d) correct (complex case: take real parts; Re conj(v)^T gradU v = x^T S x + y^T S y >= -G_s|v|^2). sqrt(a+b) step gives (ii) exactly. (2.1) legitimate since v, d_t v in Ran Q. Parseval tail Poincare and closing inequality correct: k0*Om*s <= C_f*phi + Y0*s.
- Wall facts: U=0, div U=0 => gradU = omega tau(x)n, |.|_op=|omega|, eig S = +-|omega|/2. Correct.
- Existence: continuity method valid. NOTE: the appeal to Remark 4.2 for tau*G_s -> 0 is unnecessary and would WORSEN Y0 (a*sqrt(2G_s/nu)); simply bound tau*G_s <= G_s in (2.2) -- the tau=1 constants hold uniformly. Cosmetic fix.
- Numbers reproduced: G_s=2.83 (at nu=0.0431), C_f=2.69, k0=34 (12.8/0.3825=33.5), ||D^-1||=2.77 @36, 1.08 @40. All INDICATIVE as stated.
CAVEATS / ERRORS:
1. Inconsistent nu in table: G_s derived at nu=0.0431 but rest at nu=0.04. With same G_s at nu=0.04: Y0=13.1, k0>=35, C_f=2.75. Already "not guaranteed" -- fine but table should say so.
2. Typo (d): "|<(v.grad)U,v>| can be written" -- it is a one-sided lower bound, not an absolute value.
3. §5.3 T2 is NOT proved to the standard claimed: solvability of the exterior time-harmonic Oseen Dirichlet problem in L^2, definition of the (velocity+pressure/traction) DtN Lambda_k, and the equivalence truncated<->exterior are asserted ("-type constants"). Downgrade T1-T3 to PLAUSIBLE until written out. T4 (fails with steady gamma_0) accepted.
4. The §7 "correction" (H^-1 -> H^1 does not follow) is true only for THIS argument. Referee sketch: pairing with the time Hilbert transform Hv (H d_t = |d_t|) gives Re<d_t v,Hv> = || |d_t|^{1/2} v||^2 >= k0*Om*||v||^2, Re<nu Av,Hv>=0 (H skew, commutes with A), |<Bv,Hv>| <= (a||grad v||+G||v||)||v||, and <f,Hv> <= ||f||_{H^-1}||grad v|| (H isometric). Together with (2.2) this plausibly yields an H^-1 -> H^1 tail bound (and needs no D(A) regularity). Round-7 claim thus NOT refuted; needs a follow-up before ASM N5.3/N5.5 are rewritten.
No MORNING_RUNS entries were proposed by this item; none to approve. Reminder to all workers (user rule): hand over computation only when absolutely sure, with referee agreement, that the small run closes a gap.

## mid-exterior (mid_ext_) -- MID_EXTERIOR.md -- awaiting referee
- PROVED (math): Lemma A recast in NK norms as an OPERATOR bound (old "K_ext A1^2 b_in" is not one; the coupling is linear in A1):
  K_A(R) = rho^-1 (1+R)^-1 max(sup_{r>R} W^3|om1bar|, sup_{r>R} W|grad psi1bar|), flux-cut in div-form Y0 (zero mass; E1 not triggered).
  General exterior coupling K_B(R) for all j!=0 (closes ASM_SCHUR eta_coup for j!=0); residual A-res (the A1^2 term) in Y.
  Mean flow cannot be cut: sup_{r>R} W|grad psi0bar| = O(1), so T_R must keep U outside R.
- REDUCED: exterior seminorms via exact modes e^{x1/2nu}K_m(beta_j r): Bessel monotonicity lemma (proved), closed-form maximiser F_j,
  closed-form Biot-Savart mass bound. Needs exterior coefficients a_m as primary unknowns (flag F1: e^{+-312} conditioning).
- Lemma C psi-row: exact companion C_n = R^{|n|-1} int_R^inf s^{1-|n|} om_n ds (PROVED); |C_n| <= (pi/2) A_om sqrt(nu/(pi R))/c_j,
  c_1 = 0.00585 -> ~6x trace amplitude at R=25: NOT small. Recommend including C_n exactly (zero error). omega-row spectral DtN:
  conjugated Debye structure proved, remainder OPEN; FD E_m bound does not transfer.
- INDICATIVE: sup of W^3|om1| beyond 25 sits at r ~ 170; K_A(25) ~ 2.7/rho => b*K_A >> 1: exterior harmonic coupling NOT perturbative
  at R=25; needs R ~ 1e3, or keep xbar_{+-1} exactly in the exterior operator (lever c). No MORNING_RUNS entry.

## mid-norms — ACCEPTED_WITH_CAVEATS (referee)
Re-checked by hand + one 1-second python eval: (int W^-4)^(1/2) <= sqrt(2pi/sqrt3)=1.905; W_max^3=2.89e6 at R=100; H^2(R^2)->L^inf const 1/(2 sqrt pi) (int (1+|xi|^2)^-2 = pi); theta-integral 2pi(1+r)/(1+2r)^{3/2} (quadrature match at r=7); flux-circle integral 2pi rho/((1+rho)sqrt(1+2rho)); max_r 2(sqrt(1+r)-sqrt2)/r = sqrt2-1 at r=2+2sqrt2 (grid scan agrees). rho^{|k|} submultiplicative iff rho>=1: correct. Bilinear const 1 correct GIVEN W^2|grad omega| in X (N4a option); without it N2 does not hold.
VERIFIED: N1, N2 (with grad-omega option), N3(c), N5 constants, P/Q time-only split recommendation, the new tail->P-row coupling GAP (genuine: grad omega_h not in L^inf for H^1/H^2 tail).
ERRORS / CAVEATS:
1. INTERNAL CONTRADICTION N3(b) vs N4: N3(b) says "in Fix(S) every psi_k is odd in theta"; N4 (correctly) says psi_k is EVEN in theta for odd k. The conclusion psi_k=0 on r=1 must instead come from the wall row psi=0 being imposed for ALL elements of X (i.e. X must be defined with psi|_{r=1}=0, or the NK ball includes the constraint). Fix the justification; bound (sqrt2-1) then holds.
2. N3(a) counterexample (positive wake-supported omega) lies in Fix(S) only for ODD k (even-in-theta). For even k (incl. k=0) Fix(S) forces odd-in-theta omega, zero mass; the log-divergence argument does not apply there (dipole). Statement "C_BS=inf for k!=0" is correct for odd k on Fix(S); for even k!=0 on Fix(S) it is UNPROVED either way. Conclusion (carry grad psi in X) unaffected.
3. N4 DtN equivariance via uniqueness: relies on existence/uniqueness of the exterior time-harmonic Oseen problem, which the mid-lemma1-t review already marked PLAUSIBLE (not written out). Inherit that status: N4 DtN row = PLAUSIBLE pending that lemma.
4. N5 Chebyshev constant stated vs Legendre L^2(dxi); ensure the tail H^1 norm is in physical measure — the conversion carries the Jacobian factor (~8e5), which must appear explicitly in E_ts/E_st.
5. Tail->P coupling fix (div form + H^2 embedding) needs an extension constant from {r>=1} to R^2: MISSING.
MORNING_RUNS: no entries proposed by this item; none to approve. Reminder to all workers (user rule): hand over computation only when absolutely sure, with referee agreement, that the small run closes a gap.

## mid-lemma1-hilbert (mid_l1h_) -- MID_L1H.md -- awaiting referee
- PROVED (math; 1-line python for closed-form numbers only): H^-1 -> H^1 tail Lemma 1 via time Hilbert pairing + energy (2.2), same Y0 and k0 condition.
  ||v|| <= C_s||f||_{-1}, C_s=(b+sqrt(b^2+4m/nu))/(2m), b=sqrt(G_s/nu)+a/nu, m=k0*Om-Y0; ||grad v|| <= K_grad||f||_{-1}, K_grad=1/nu+sqrt(G_s/nu)C_s. Existence by continuity in W_Q (no D(A) needed); div-form ||Bv||_{-1}<=2a||v||.
- PROVED lower bound ||D^-1||_{H^-1->H^1} >= 1/nu = 25 (Stokes spectrum [0,inf) on exterior) => round-7 "1/mu" (~1.03 @k0=36) is FALSE; MID_LEMMA1 §7 "H^-1->H^1 does not follow" also wrong (it holds, with K_grad).
- INDICATIVE: k0=36: C_s=39.4, K_grad=344 (vs L2 data: C_f/m=2.91, grad 25.1); k0=40: 15.7 / 152.
- ASM N5.3: export both forms; N5.5 chooses (H^-1 lets C be measured in div form, no Bernstein; costs ~14x in D^-1). No MORNING_RUNS entry.

## mid-lemma1-fix (mid_l1f_) — submitted for referee
MID_LEMMA1_v2.md: (d) made one-sided; §3 uses tau*G_s<=G_s directly (no Rem 4.2); §6 table at single nu=0.04 (Y0~13.1, C_f~2.75, k0>=35, ||D^-1|| ~4.3 @k0=36, ~1.27 @k0=40, all INDICATIVE); §5.3 T1-T3 marked PLAUSIBLE pending mid-dtn-transfer. No computation run, no MORNING_RUNS entry.

## mid-coercive — ACCEPTED_WITH_CAVEATS (referee)
Re-checked: (2.3) integration-by-parts identity (sympy, Euler-Lagrange of difference = 0, i.e. an exact derivative; boundary terms vanish for clamped f), and by hand: (2.1)/(2.2) conformal log-polar forms, (2.4) for |n|>=2, Lemma C proof chain (int sigma|v|^2 dx = int r^2 sigma e^{-2xi}(|f'|^2+n^2|f|^2) dxi dtheta), strain s = 2|d_z^2 Psi| for real Psi (Wirtinger), (1.4) d_z^2 = e^{-2zeta}(d_zeta^2 - d_zeta), potential flow r^2 s = 2/r, wall r^2 s = |omega|/2.
VERIFIED: energy inequality (1.1); Lemma C with n0^2 > 4+beta, mu_C = nu(1-beta/(n0^2-4)); Lemma C' orthogonal splitting (sigma radial => theta-Parseval diagonal; pencil a/b-orthogonality); section 3 transfer inequality (structure); refutation of the round-6 vorticity-L^2 version at the wall (no omega BC) — correct and important; beta ~ R scaling (indicative only).
ERRORS / CAVEATS:
1. CONFLICT WITH MID_EXTERIOR §1(iii) (PROVED there): the mean flow cannot be cut, T_R must keep U outside R. Lemma C/C' use the cut flow U_R (s=0 for r>R) to make beta finite. With the uncut mean flow the item's own asymptotics r^2 s/nu ~ 53 r give beta = +inf on the exterior: Lemma C as stated gives NOTHING on {r>R}. On the truncated annulus (clamped at r=R) it holds verbatim, but that is a different problem from the exact-DtN one. Must be reconciled: either (a) weighted version (beta(r) finite per ring; handle far wake by the Oseen part e1.grad being the dominant term, i.e. exterior coercivity from MID_LEMMA1 k>=k0 / Oseen structure, not from nu|n|^2), or (b) prove the cut is admissible in the weaker tail norm.
2. ‖D^{-1}‖ <= 1/mu is for the COMPRESSED operator P_W L P_W only (Lax-Milgram on W). L does not preserve W (U couples theta-modes and pencil modes). Using it as the tail inverse needs the V_Lambda <-> W off-diagonal blocks in a Schur step; this is not in item (c) (which is only the time-harmonic coupling). State explicitly.
3. Norm bookkeeping: the tail norm here is ||grad v|| = ||zeta||_{L2} with data in the dual of H^1_0-velocity, and projector orthogonality is in the a (=||grad v||) inner product. This matches mid-lemma1-hilbert (H^-1 -> H^1) but NOT the vorticity-L2 norm of round 6/ASM N5.4; ASM N5.4 must be re-stated in this norm (also mid-norms caveat 4: Jacobian factor in physical measure).
4. Existence on exterior leans on MID_LEMMA1 T2 (PLAUSIBLE) and GALDI_B for k=0 — inherits PLAUSIBLE.
5. All numbers (beta, n0, dim V_Lambda ~1e3-5e3) INDICATIVE; beta at wall uses G_s from nu=0.0431 mean flow.
MORNING_RUNS: no entries proposed; none to approve. Reminder to all workers (user direction): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-dtn-transfer (mid_dtn_) -- MID_DTN_TRANSFER.md -- awaiting referee
- PROVED: MID_LEMMA1 §5.3 T1-T3 written out. Exterior k!=0 Oseen Dirichlet problem uniquely solvable in H^1 ∩ L^2 via the coercivity bound |a_k(z,z)| >= (nu/2)(|grad z|^2 + k^2 Om^2 |z|^2)/(1+nu|k|Om). The closure fact H^1_{0,sigma} is CITED (Galdi III.4). Whole-plane symbol bound: |m_k| >= min(|k|Om/2, nu k^2 Om^2/4), with exact constants.
- PROVED: the velocity/pseudo-traction DtN Lambda_k is well defined on ZERO-FLUX traces, independent of the extension and of the pressure constant. The zero-flux condition is necessary for L^2 solvability; admissible traces satisfy it automatically. Fix(S) equivariance holds, which upgrades MID_NORMS N4.
- PROVED: equivalence (a): the restriction of D_R^-1 f to D_R solves the truncated problem with Lambda = ⊕Lambda_k, for f supported in D_R. Converse (b): proved in the class Ev ∈ X_Q, which is automatic for finite K; the general class is OPEN. Q and the pressure: every statement uses divergence-free tests; Q is time-only and commutes with gluing; the pressure constant pairs to zero with zero-flux traces.
- PROVED bounds: a(U_R) <= a(U) + (3/2l)Psi_A; G and G_s bounds are explicit in l and in chi'' (cubic smoothstep); the perturbation terms delta_a and delta_G for U - U_R are explicit.
- CORRECTIONS: (C1) gamma_k = sqrt(xi1^2 + 2i lam xi1 + 2 lam i k Om). The prose of DTN_HARMONIC.md and MID_LEMMA1 T2 is missing the factor 2 lam = 1/nu; the code omdtn_e.py has it right. (C2) The zero-flux condition was missing. (C3) Psi_A (the oscillation of psibar on the annulus) ~ C_D/2 does NOT decay in R, so the MID_LEMMA1 claim "O(|psibar|/l), small at R ~ 25-100" is wrong; the correction is O(C_D/l), so take l ∝ R [size INDICATIVE].
- No MORNING_RUNS entry: no small computation is certain to close a gap here.

## mid-extension (mid_ext2_) -- MID_EXT2.md -- awaiting referee
- PROVED (math; sympy check of one Laplacian identity only): explicit H^2 extension E u = chi(r)[3u(x/|x|^2) - 2u(x/|x|^3)] on r<1
  (C^1 match at r=1, cutoff smoothstep on [1/2,1], uses u on 1<r<4). ||(1-Delta)Eu||_{L2(R2)} <= 167.2 ||u||_{H2(D)};
  hence ||u||_{L^inf(D)} <= 47.2 ||u||_{H2(D)} (crude, rigorous). Key identity: Delta(u o phi_p) = rho^{2+2/p}[p^2 H_rr + H_tt + (p^2-1)u_rho/rho].
- Tail->P coupling: div form F = U omega_h + u_h Omega, no-slip kills boundary term, tested P rows see only F -> bounded by C_inf*K_P*||tail||_{H2}.
  CAVEATS: needs omega_h in H^2 (one more derivative than MID_LEMMA1); recommended H^1/L^4 variant (Ladyzhenskaya + H^1 extension const 19.6);
  gap PERSISTS for pointwise-collocation or W^2-sup-weighted P rows (need Galerkin/tested rows with decaying test functions). K_P = input. No MORNING_RUNS entry.

## mid-fixs-wall (mid_fixs_wall.md) — SUBMITTED FOR REFEREE
- Item 1 FIX: X₀ = X ∩ {ψ_k|_{r=1} = 0 for all k}.
  - For odd k the wall constant is a gauge. It commutes with S, and F is unchanged.
  - NK: x̄ is gauged into X₀, and the ball ∩ X₀ is invariant provided A maps Y → X₀. This is free if A_N keeps the Dirichlet wall row, so that the output trace equals the input wall entry. Otherwise use Pψ = ψ − η·trace, which costs 1 + C_η in Z. Which case holds is an OPEN check on the forward team's A_N.
  - The √2−1 bound is restated for ALL k with no parity use. It is PROVED.
- Item 2: for EVEN k on Fix(S) (ω odd in θ, weight W³), C_BS is FINITE [PROVED, constant not explicit].
  - Method: dipole kernel via the inversion identity; the wake dipole moment grows like √R, so the field is R^{−3/2}; a three-region split plus an odd wall correction.
  - For odd k, C_BS = ∞ still stands (N3(a)). For k = 0 with the weaker W¹ weight, the question is not settled.
  - The conclusion "carry ∇ψ in X" is unchanged.
- No computation was run. No MORNING_RUNS entry was made.

## mid-trunc — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_tr_check.py (few s): sympy check of the cleared operators (denominator 1, trig-polynomial) reproduced. The beta/alpha table (beta=0.7977 at r=100, 112 modes) and the Chebyshev tail bounds (1.1e-17 at n=30) reproduced.
No MORNING_RUNS entries were added by this item, so there is nothing to approve. Standing direction to all workers: propose a computation only if you are absolutely sure, with referee agreement, that the small computation closes the gap.
VERIFIED:
- L0.1: l1_rho algebra constant 1.
- L0.2/0.3: interpolation is a contraction; aliasing error <= 2x tail.
- T1: R_K is finite in harmonics (up to 2K); the 3/2 padding claim holds.
- T2: closed-form 1/Th series; cleared phi-bandwidth 3.
- T3: time bandwidth exactly K.
- T4 algebra: holds as a conditional statement.
ERRORS / GAPS:
1. T3.3 xi-bandwidth: stated as max(Nbar,n_c)+2, but it must be Nbar+n_c+2, because a multiplier is a product of an x̄-dependent factor (degree Nbar) and a coefficient (degree n_c). §4's residual degree 2Nbar+n_c+2 is consistent with the sum form. Fix the statement.
2. Boundary rows are NOT banded. In the ultraspherical/tau form the Dirichlet, wall and DtN rows are functionals sum_n c_n T_n(+-1), which are dense across all n. So P DF Q is not a finite band matrix: b gets an extra dense piece, with norm sup_{n>N} of (row weight)/(rho_x^n * graph weight). This can be bounded, but it is missing from T3/T4. "B is a finite matrix" is false as stated.
3. Norm mismatch in T2: Lip(DF~) <= (1+a rho_phi)^3 leaves out the e^{2xi} factor on the omega row (||e^{2xi}|| up to R^2 = 1e4 in l1_rho). "Already in the Y weight" is asserted, not proved. The Y weight must be fixed explicitly and checked against the ASM Y norm.
4. T1's R_K bound uses ||J(psi_j,omega_l)|| <= ||grad psi|| ||grad omega||. In the uncleared form J carries a 1/Th metric, so R_K is finite in harmonics but NOT in phi. R_K is finite only for the cleared F~. State this.
5. The symbol "a" is reused for both the map a(xi) and the T4 inverse bound. Cosmetic.
6. The cleared-tail d and the norm transfers E_ts/E_st are still MISSING, as the worker honestly reported. So T4 is conditional.
Not verified: any numerical value of b, c, g_B, R_K, eps_c (none exist yet).

## mid-coer-exterior (mid_coerx_EXTERIOR.md) — SUBMITTED FOR REFEREE
- PROVED:
  - X1: for every k != 0, the uncut mean-flow block on the whole exterior satisfies |<D_k v,v>| >= nu*|k|Om/sqrt(k^2Om^2+G_s^2) * ||grad v||^2.
    Existence is by rotated Lax-Milgram, with no DtN and no cut. The optimisation step was checked in sympy.
  - X2: the ring-weighted Lemma C' uses beta_R (r <= R only). The outer strain sigma_R is absorbed by ik*Om, at a loss factor sqrt(1+(sigma_R/kOm)^2) (INDICATIVE: 1.024 at R=25, k=1).
  - This reconciles MID_COERCIVE with MID_EXTERIOR (iii): for k != 0 the cut is unnecessary, and R is a free choice.
  - k=0: energy/angular coercivity with the full U0 is impossible at any n0 (r^2 s0 ~ 53 nu r). This is the remaining gap; it needs steady exterior Oseen theory.
- ESTIMATED: the cut is not a small H^-1->H^1 perturbation (~3.2 at R=25). All numbers are INDICATIVE (G_s is from the mean flow, not from the orbit).
- No MORNING_RUNS entry. Standing direction acknowledged: propose a computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-divform-cert (mid_divcert_) -- MID_DIVCERT.md -- awaiting referee
- PROVED: ultraspherical C^(2) rows are tested rows whose test functions vanish at both ends (w=(1-xi^2)^{3/2}), so div-form data enters with no boundary terms. Rodrigues (sympy-checked): (wC_n)' = -((n+1)(n+3)/2) sin((n+2)t), which gives beta_n <= 8/pi uniformly in n (numerically 1.62-1.70). Row constant beta_hat_{n,m} = (2/L)beta_n + gamma_n kappa_m, gamma_n <= sqrt(3/((n+1)(n+3))).
- PROVED: g_B^div <= max_o sum_band |o(A^-1 e_i)| beta_hat_i. These are the same LU band columns as g_B, so there are zero extra solves. Exact Green-row form given. With a time-only split, B hits only band interior rows and only the xbar harmonics l != 0.
- PROVED obstruction: div(L^inf) -> grad omega is unbounded (Riesz/log). So the ASM N5.7 target W^2|grad omega_0| from div data is FALSE, and g_B^div with b in the output grows with N (log N, INDICATIVE).
- PROVED fix: div-form Y' for all omega rows and X' = a+c+d+e (b dropped) keep Lip <= 1. Schur closure theta' = g_B^div b_div d c', with explicit b_div (L^inf route C_inf=47.2; L^4 route via curl-div + Ladyzhenskaya sqrt2, matching MID_L1H) and c' <= 2 sum_l ||W^-1 Ubar_l||_2 a_P. Values need xbar (MISSING).
- Collocation band rows NOT covered. No MORNING_RUNS entry: no small run is certain to close a gap (user rule: hand over computation only when absolutely sure, with referee agreement).

## mid-coer-asm-norm (mid_coern_N54.md) — SUBMITTED FOR REFEREE
- PROVED:
  - N5.4 restated in the tail norm ‖∇v‖ = ‖ζ‖_{L²(dx)} with clamped ψ.
  - Jacobian: ‖∇v‖² = ∫|e^{−ξ}Δ_{ξθ}ψ|² Θ_φ dξdφ, with the equivalence δ ≤ Θ_φ ≤ Θ_max.
  - Coercivity μ = ν(1 − max(β/(n₀²−4), 1/Λ)) and ‖𝒟_W⁻¹‖ ≤ 1/μ.
  - Data bounds: div-form ‖f‖_{T′} ≤ ‖rF‖/√(n₀²−4), which is R-free. The vorticity-row form carries r³.
- WITHDRAWN: the vorticity-L² wall version, M* ≈ 20–30, and the √N_fin Bernstein factor.
- OPEN: β (MISSING), the X↔T transfer, and the k=0 exterior existence.
- No computation was run and no MORNING_RUNS entry was made. Standing direction acknowledged: hand over a computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-trunc-bdry (mid_tb_) -- MID_TRUNC_BDRY.md -- awaiting referee
Fixes referee errors 1, 2 and 5 on mid-trunc.
- PROVED: the xi-bandwidth is Nbar+n_c+2 past the cut, for both B and C. Checked in sympy (mid_tb_check.py, 2 s): T_n->C2 has support {n,n-2,n-4}, and D2 T_n = 2n C2_{n-2}.
- PROVED (B1): B = P_b B_band + P_bd B_bdry, with the closed form ||B_bdry|| <= max{(L0/(N+2)^2 + (2/L)L1) rho_x^-(N+1), L0off + (2/L)L1off} for g_n = (1+n)^2. It is O(1) when rho_x = 1 and does not shrink with N.
- PROVED (B2): the xi- and time-parts of C_bdry are exactly 0. Its phi-part and the D column are finite.
- PROVED: T4' with G = g_b(b_band+eps_c) + g_bd(b_bdry+eta_Lam).
- PROVED (necessary condition): rho_phi < e^alpha(R) = 1.381 (R=25), 1.254 (R=100).
- RECOMMENDED: clear the outer F row by Th^3.
- MISSING: the Lam enclosure constants; the xi-tail inverse d_xi; the check of the (1+m^2) weight.
- No MORNING_RUNS entry. Standing direction acknowledged: hand over computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-exterior — ACCEPTED_WITH_CAVEATS (referee)
Re-checked (mpmath, seconds): c_j = 0.00568/0.0226/0.0506/0.138/0.514 with Ω=2π·0.06, ν=0.04 (document's 0.00585… correspond to Ω≈0.382, i.e. St≈0.1216; state the Ω used explicitly). Λ_m(312.5) = 1.2528, 1.2548, 1.4698, 3.1427, 49.34 for m=0,1,10,24,48: CONFIRMED. The F_1 maximiser is at r≈169.4, ratio 2.769: CONFIRMED. The table value √(ν/πR)/c_1 = 3.86 and the ×π/2 ≈ 6.1: CONFIRMED.
Math: the ψ-DtN companion 𝒞_n (Green-function derivation) is correct. Lemma 3.1 (monotonicity of √x eˣK_m) is standard (Ismail/Baricz) and correct. The reframing of Lemma A as an operator bound linear in A₁, with A₁² only in the residual, is correct, and I accept it. The claim that the mean flow cannot be cut is accepted.
Caveats: (1) K_A(25)≈2.7/ρ and "b·K_A≫1" are INDICATIVE only (old FD A₁, guessed ‖A‖). They must not be quoted as a failure proof. (2) Check that the weight exponent in F_j matches the NK W (the doc uses (1+r)^{3/2}, i.e. W=(1+r)^{1/2}); this must be confirmed against ASM norms. (3) The |𝒞_n| bound drops the angular Gaussian factor rigorously only through the crude M/(2πR) bound; this is fine but loose. (4) The ω-row Debye remainder is OPEN. (5) F1 (a_m as primary unknowns) is a forward-team change, not yet made.
MORNING_RUNS: this item added no entries, and none are needed now. Nothing is approved.

## mid-coer-schur (mid_coers_) -- MID_COER_SCHUR.md -- awaiting referee
- PROVED:
  - The block structure:
    - nu*A has no off-diagonal blocks.
    - Only U~ (l!=0) couples across k0.
    - NEW: d_t DOES couple V and W (a-orthogonal is not L2-orthogonal). MID_COERCIVE omitted this.
  - Exterior Hardy inequality ||t/(r(1+ln r))|| <= 2||grad t||.
  - Div-form bound ||Bv||_{H'} <= sqrt2 ||Uv||.
- PROVED negative result: a plain Schur step W|Q across k0 needs 8*a~*a~_rho*C_s < mu (~0.02). This fails by 1e3-1e4 (INDICATIVE).
- PROVED Theorem J: joint tail inf-sup on T = W (+) Q, with test v + lam*Hilbert(q) and no Schur loss.
  - Condition: k0*Om > Y0^T = G + e(a~+e)/mu + 2 sqrt((G_s+e^2/mu)((a~+e)^2/(4mu)+a^2/(4nu))), with e = sqrt(kappa_W G~).
  - Y0^T reduces to Y0 of MID_LEMMA1 when a~ = e = 0.
  - Bound: ||D_T^-1||_{T'->T} <= sqrt(1+lam^2)/c_*. The L2 bound on the Q part is explicit.
- PROVED outer Schur for V vs T: q = delta_V*eta_VT*gamma_TV < 1, where eta_VT and gamma_TV are finite Gram sups on V. An explicit ||D^-1|| formula follows (l2 combination of the 2x2 block norms).
  - RISK: q < 1 needs eps_W small, so dim V_Lambda will be larger than the MID_COERCIVE sec.4 estimate.
- CONDITIONAL on:
  - (H_W) at k=0 on the uncut exterior (OPEN);
  - T1-T3 (PLAUSIBLE);
  - V supported in r<=R.
- INDICATIVE: Y0^T ~ 16-23, so k0 ~ 42-61 (vs 35). The inputs a~ and G~ are guesses.
- No MORNING_RUNS entry: no small run is certain to close a gap here. User direction acknowledged: hand over a computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-trunc-yweight (mid_ty_) -- MID_TRUNC_YWEIGHT.md -- awaiting referee
Fixes referee error 3 on mid-trunc.
- PROVED: F̃ = S F, where S = diag(σ, σ, 1, ...) and σ = e^{2ξ}Th³ = r²Th³ for BOTH cleared rows; the BC, DtN and scalar rows are unscaled. σ is x- and Ω-independent, with sharp bounds σ_min = 1/64 and σ_max = R²(2−¼R^{-1/2})³ = 7.70e4 (R = 100).
- DEFINED: Ỹ := ‖S⁻¹·‖_Y, with interior weight Ŵ³r⁻²Th⁻³. Then ‖F̃(x̄)‖_Ỹ = ‖F(x̄)‖_Y and Lip_Ỹ(DF̃) = Lip_Y(DF) (the ASM_YNORM §0 value). All NK quantities are invariant under Ã = A S⁻¹. The (1+aρ_φ)³ claim is withdrawn: in ℓ¹ at ρ_x = 1, ‖e^{2ξ}‖ = R² exactly.
- PROVED: the equivalence Y vs Ỹ on sup rows is [1/σ_max, 64] (a spread of 4.9e6 at R = 100), so the ASM Y must not be used on F̃. The k = 0 div-form row is not equivalent, and does not need to be.
- PROVED: the coefficient → Ỹ constants are C₃ ≤ 18374 (grid value 6496), C₂ ≤ 1293, C₁ ≤ 128 (grid value 90.5) at R = 100. The reverse direction is unbounded. E_ts/E_st remain MISSING.
- Run: mid_ty_check.py (2 s, closed-form grid). No MORNING_RUNS entry. Standing direction acknowledged: hand over computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-mixed-scaling (mid_ms_) -- MID_MIXED_SCALING.md -- awaiting referee
- PROVED:
  - Mixed map F^# = P M F + Q F = S F, with M = Th^3 (x e^{2xi} on the omega row).
  - S = [[PMP, PMQ], [0, I]] is invertible, because PMP > 0 in the H0 inner product where P is orthogonal. So F^# = 0 <=> F = 0.
  - Block form of S DF:
    - A^# and B^# are the cleared T4/T4' objects, unchanged;
    - C = Q DF P is original;
    - D = Q DF Q is ORIGINAL, so d comes directly from MID_LEMMA1_v2 / L1H / COERCIVE / COER_SCHUR with no Th^3 loss (the naive loss is up to 64 R^{3/2} = 6.4e4).
  - T4'' uses the ASM_SCHUR master bound with (a, g_B, b', c^#, d); DF^{-1} = DF^{#-1} S. The NK map is identical, and ||S|| enters only Z2.
- Interface on the P/Q cut:
  - exact Th^3 Laurent coefficients (-(3a/2 + 3a^3/8), 3a^2/4, -a^3/8), giving a finite band of phi-width 3;
  - iota_phi = Σ|ĉ_j| rho^-j <= 2.75, which is O(1), NOT small;
  - ||S|| <= (1 + a rho)^3 <= 8 at rho = 1;
  - the e^{2xi} factor gives iota_xi up to R^2, so recommend M = Th^3 only, with r^2 built into F_omega on both P and Q.
- C in original rows: c^# <= band part + h_tail(w)||C~||, with a rigorous closed-form tail of 1/Th^3 (beta rho < 1 needed). INDICATIVE FFT: lag w ~ 30-60 is enough for c^#; the Q F(xbar) residual term needs w ~ 100-150.
- MISSING: the numbers (forward build), E_ts/E_st, the k = 0 exterior tail, and convention sign-off.
- No MORNING_RUNS entry. User direction acknowledged: hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-lemma1-hilbert — ACCEPTED_WITH_CAVEATS (referee)
Verified by re-deriving the proof line by line, plus a closed-form recomputation of the table (k0 = 35/36/38/40/45 gives C_s = 64.7/39.4/22.3/15.7/9.1 and K_grad = 549/344/206/152/99; all match).
- VERIFIED (math):
  - (E): nu g^2 <= phi g + G_s s^2.
  - (H):
    - Re<d_t v, Hv> = sum |k| Om ||v_k||^2.
    - The nu A term is purely imaginary per harmonic.
    - |<Bv,Hv>| <= (a g + G s) s, with the pointwise sup in t.
    - |<f,Hv>| <= phi g.
  - Algebra: b = sqrt(G_s/nu) + a/nu, and the quadratic gives C_s.
  - Divergence form: ||Bv||_{-1} <= 2a s needs div U = div v = 0 and v in H^1_0. OK.
  - Continuity method: the D_0 bound sqrt(mu)/|ic + nu mu| <= 1/sqrt(2 nu c). OK.
  - Lower bound >= 1/nu: correct. It needs only an unbounded Stokes spectrum, so it also holds on the truncated/DtN domain. The refutation of round 7's "||D^-1||_{H^-1->H^1} <= 1/mu" therefore stands however the spatial part of mu is defined.
  - MID_LEMMA1 §7 pessimism is correctly overturned.
- CAVEATS:
  1. The "~14x worse" comparison (344 vs 25) is not like for like: the data norms differ (H^-1 vs L2). N5.5 must compare ||D^-1|| * ||C|| products, as the author says, not the two ||D^-1|| alone.
  2. The homogeneous H^-1 data requirement is real. Any coupling term that is not in divergence form (e.g. pressure/BC traces, DtN rows) needs its own bound.
  3. Truncated-domain transfer: inherits T1-T3 (PLAUSIBLE only).
  4. All numbers are INDICATIVE (a, G, G_s not orbit sups).
- ASM N5.3 must be rewritten: drop "1/mu" (ROUTE_B_RESIDUAL line 206) and "1/(k Om - Y0(1+delta))" as an H^-1->H^1 claim. Export both the L2 form and the H^-1 form (C_s, K_grad, (iii)).
- MORNING_RUNS: no entries were proposed; none to review. The standing direction is reaffirmed: hand over computation only when absolutely sure, with referee agreement, that the small run closes a specific gap.

## mid-normtransfer (mid_nt_) -- MID_NORMTRANSFER.md -- awaiting referee
- PROVED: cleared P-row functionals are physical pairings with Phi_nm = kappa_n Th^2 C2_n (1-x^2)^{3/2} e^{-im phi} (vanish at r=1,R);
  ||Phi|| <= (R/pi)sqrt(63/(L p_n)), ||grad Phi|| <= (2sqrt2/(pi sqrt L))sqrt(126/L^2 + c_m/p_n) (R-free). Identities sympy-checked.
- PROVED: b_hat = ||B||_{W_Q -> l1_rho} <= 2K rho_t^{k0-1}(A_u+A_om) S_grad (only j!=0 harmonics cross the cut; no extension constant).
  c_hat = ||C||_{l1_rho -> V'} <= 2A_u rho_t^{-(k0-K)}(3.30 N^2 + 11.6 M) (R=100, rho=1) on D_R; r>R continuation MISSING.
  k=0 W-hat sup <-> l1 constants (9, 4/L, 81.8 at R=100; Bernstein reverse on finite span).
- INDICATIVE: b_hat*c_hat ~ 6e8 A_u(A_u+A_om) vs matched b*c=5.76: mixed l1/L2 Schur fails structurally; remedy = direct finite
  column bound for G or Hilbert P-norm (math, not done).
- Run: mid_nt_check.py (3 s). No MORNING_RUNS entry. Standing direction acknowledged: hand over computation only when absolutely
  sure, with referee agreement, that it closes the gap.

## mid-ext-debye (mid_extdebye_) -- MID_EXT_DEBYE.md -- awaiting referee
- PROVED: a ratio enclosure for μ_m = βK_m'/K_m, using Olver/DLMF 10.40.10 Hankel bounds (constant to be confirmed by the referee).
- VERIFIED (mid_extdebye_bound.py, <5 s, closed forms at 40 digits): with 3 Debye terms (m⁰, m², m⁴), |ρ₃(m)| ≤ 1.60e-5 for m ≤ 24 and j = 0..5. The Hankel part is ≤ 6e-9. mpmath agrees to 2e-10.
- PROVED: this closes the ω-row remainder only for rows posed in the scaled variable v = e^{-z cosθ}ω / a_m (flag F1). In physical traces the conjugation costs e^{2z}, and ρ₃ is unbounded in m, so that route is structurally closed.
- CONFIRMED: the F_j exponent 3/2 is the radial half of W³ (ASM §8.4). The wake half is absorbed because 1/(2ν) = 12.5 > 3/2. This resolves mid-exterior caveat 2.
- No MORNING_RUNS entry. Standing direction acknowledged: hand over computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-lemma1-fix — ACCEPTED_WITH_CAVEATS (referee)
Verified (diff of MID_LEMMA1.md vs MID_LEMMA1_v2.md + few-second arithmetic re-run):
- (1) Step 1(d) now one-sided ∫vᵀSv ≥ −G_s‖v‖²; correct, and only this sign enters (2.2). OK.
- (2) §3 continuation: τG_s ≤ G_s, τa ≤ a, τG ≤ G for τ∈[0,1] gives uniform (i)-(iv) with τ=1 constants incl. τ=0 (G_s>0 needed only so C_f finite). Correct; Remark 4.2 correctly no longer needed there (still referenced line 27 for the G_s=0 case of the theorem — harmless).
- (3) §6 at ν=0.04, a=1.18, G=3.2, G_s=2.83, Ω=0.3825: re-run gives √(G_s/ν)=8.411, Y₀=13.125, C_f=2.754, Y₀/Ω=34.31 (k₀≥35), ‖𝒟⁻¹‖≤4.27 (k₀=36), 1.27 (k₀=40). All match.
- (4) §5.3 T1-T3 marked [PLAUSIBLE]; T4 unchanged. OK.
Caveats (not errors in the fix): all §6 numbers INDICATIVE only; G=3.2 was back-derived in v1 from a Y₀ at mixed ν (G itself is ν-independent, so fine as an indicative value, but must come from tail_ rigorously). Header line "nothing was run" slightly inaccurate (an arithmetic check was run) — cosmetic. Margin at k₀=36 is thin (36Ω−Y₀≈0.64): a ~5% rise in Y₀ from orbit sup-in-t inputs breaks k₀=36; plan for k₀≈40.
MORNING_RUNS: no PROPOSED entries from this item; nothing to approve.

## mid-n53-rewrite (mid_n53_) -- mid_n53_LEAF.md -- awaiting referee
- Drafted the replacement ASM N5.3 leaf (ASM_THEOREM.md is not edited). It removes '1/mu' (false: lower bound 1/nu) and '1/(k Om - Y0(1+delta))' (unproved) as H^-1->H^1 claims.
- Exports N5.3-L2 (data L2_T L2_sigma: C_f/m plus (ii)-(iv)) and N5.3-H^-1 (data homogeneous ||A^-1/2 P f||: C_s, K_grad, d_t bound (iii)). N5.5 must choose by the product ||D^-1|| ||C||.
- INDICATIVE, consistent nu=0.04 (Y0=13.125): k0=36 gives C_f/m=4.27, C_s=59.5, K_grad=525; k0=40 gives 1.27/18.1/177. The L1H table used the old Y0=12.8.
- Only a closed-form evaluation was run. No MORNING_RUNS entry. Standing direction noted: hand over computation only when absolutely sure, with referee agreement, that the small run closes a gap.

## mid-ext-pm1 (mid_extpm1_) -- MID_EXTPM1.md -- awaiting referee
- PROVED:
  - Split DF = T_R^(1) + K_{>=2}, where T_R^(1) keeps xbar_{+-1} everywhere.
  - Prop D': ||DF^-1|| <= b1/(1 - eta - b1 K_B^{>=2}).
  - K_B^{>=2}(R) = max(S^psi, S^grad) + (1+R)^-1 M0, with S^psi = sum_{|j|>=2} rho^|j| E^psi_j, S^grad = sum_{|j|>=2} rho^|j| E^grad_j, and M0 = max_{|j|>=2} rho^-|j| max(E^om_j, E^psi_j/|j|). This refines MID_EXTERIOR (ii).
- PROVED (+-1 exterior block):
  - Lemma 3.1: k != 0 diagonal in N_k = (nu|grad|^2 + |k|Om|.|^2)^1/2 has delta_k = sqrt(1+(1+sigma_R/|k|Om)^2).
  - Lemma 3.2: coupling bounds via u_R = sup|U1| and log-Hardy h_R = sup r ln(r/R)|grad U1|.
  - Thm 3.3: Schur-test q < 1 implies invertibility and the coupled DtN. CONDITIONAL on delta0, the k=0 exterior Oseen bound (OPEN).
- VERIFIED closed form (seconds):
  - c_j = .00585/.0233/.0521/.0919/.142 (Om = .3825).
  - F-sup ratios at R=25: 2.771 (j=1), 1.104 (j=2), 1 (j>=3).
- INDICATIVE:
  - The k=0 part of K_B^{>=2}(25) is ~0.13/rho^2, versus K_A ~ 2.7/rho. S^psi and S^grad are MISSING.
  - q ~ 6.4 at R=25 (criterion FAILS), so lever (c) at R=25 is not closable by perturbation.
  - Rigorous form: a two-radius scheme. Thm 3.3 applies beyond R* ~ 180, and xbar_{+-1} goes inside the certified operator for 25 < r < R* (forward-team change).
- No MORNING_RUNS entry. User direction acknowledged: hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-coupling-divform (mid_cdf_) -- mid_cdf_COUPLING.md -- awaiting referee
- PROVED:
  - C = Q Btilde P only (d_t, nu A and B_0 are harmonic-diagonal).
  - Pressure (div-free tests), wall terms (phi = U = v = 0) and DtN rows (Lambda_k diagonal in k) add ZERO. C must be measured on the full exterior D: the D_R boundary term is the r>R volume part, and dropping Utilde in r>R is a Z-defect, not C.
  - With k0 > K, only positive l reach k >= k0, and the Schur bound is sum over l=1..K.
- PROVED: div-form constant 1: |<Btilde_l v,phi>| <= || |U_l||v| || ||grad phi||. This uses traceless M' (|M'|_F = sqrt2|v||U|) and ||D phi|| = ||grad phi||/sqrt2. It improves MID_COER_SCHUR F5 (sqrt2) and F6 (4 -> 2 with Hardy).
- Constants:
  - ||C||_{H1->H'} <= alpha (L2 part), or 2 alpha_rho (homogeneous).
  - ||C||_{H1->L2} <= alpha + gamma, with alpha = sum_{l=1}^K ||U_l||_inf and gamma = sum ||grad U_l||_inf.
  - The vorticity-row form needs no wall BC.
- Decision rule: the H^-1 route wins iff gamma/alpha > ~13 (C_s/(C_f/m) = 13.9 @k0=36, 14.3 @40; K_grad/(ii) = 14.0/14.6).
- ESTIMATED: gamma/alpha ~ 2-6 on the old FD orbit, so the L2 route wins by about 3-5x.
- MISSING: rigorous alpha, gamma and alpha_rho over all of D (orbit plus exterior).
- No computation run, no MORNING_RUNS entry. Standing direction to all 15 workers (user): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-dtn-transfer — ACCEPTED_WITH_CAVEATS (referee)
Checked (tiny evals, nu=2/Re=0.04, Omega=0.3825): beta_1=nu*Omega^2/4=1.46e-3 OK; beta_35=1.79 OK; crossover |k|=2/(nu*Omega)=130.7 OK; C1 decay Re sqrt(i*k*Omega/nu)=2.19 OK. Symbol-bound case split (|xi1|<=kOmega/2 vs not) verified by hand. Smoothstep constants 3/(2l), 6/l^2 verified. Coercivity: Re a_k = nu||grad z||^2, Im a_k = kOmega||z||^2 + Im(convective), convective bounded by ||grad z|| ||z|| -> stated bound follows; OK. C2 (zero net flux for L^2 when k!=0; flux part ~ grad log r / r not in L^2) correct.
Verified: T1, T2 (weak DtN, pressure-constant independence, Fix(S) equivariance), T3 forward direction, C1, C2, U_R constant bounds.
Not verified / caveats: (i) T3 converse only for finitely many harmonics / X_Q-glued solutions; (ii) Galdi III.4 density cited not proved; (iii) Psi_A ~ C_D/2 ~ 0.7 is INDICATIVE only - the non-decay claim (C3) forces l ∝ R, which must be propagated into MID_LEMMA1 and every doc quoting "O(|psibar|/l) small"; (iv) lifting constant / ||Lambda_k|| not explicit - needed later if any quantitative NK constant uses Lambda.
MORNING_RUNS: no PROPOSED entry added by this item; nothing to approve. Standing direction to all 15 workers repeated: hand over a computation only when absolutely sure, with referee agreement, that the small run closes the gap; otherwise keep attacking mathematically.

## mid-lemma1-inputs (MID_L1IN_INPUTS.md) — PENDING REFEREE
- Specified the inputs the forward team must supply: upper bounds on sup_t,x of a, G and G_s (one-sided) for U_R at nu=0.04, and a lower bound Om_lo. Evaluate C_f with a lower bound on G_s.
- PROVED: ||D^-1||<=2 at k0 iff Y0 + C_f/2 <= k0 Om_lo; Y0_max(40) = 40 Om_lo - C_f/2.
- INDICATIVE: Y0_max(40)=13.925 vs Y0=13.125 (margin 0.80, 6%). This tolerates about 4% uniform inflation of a, G and G_s. a is the most sensitive input (dY0/da=8.4). Otherwise raise k0 (about 0.38 of Y0 per unit of k0). No MORNING_RUNS entry.

## mid-extension — ACCEPTED_WITH_CAVEATS (referee)
VERIFIED (re-derived by hand, re-checked (L1) in sympy at p=1,2, residual ~1e-14):
- C^1 trace matching at r=1 (value 3-2=1; d_r: -3+4=1): correct, so Eu is in H^2(R^2). Jacobian J_p=p^{-1}rho^{-2-2/p}; the bounds ||v_p||<=p^{-1/2}||u||, ||grad v_p||<=sqrt(p)||grad u||, and ||Delta v_1||<=4||Delta u||, ||Delta v_2||<=4sqrt2(sqrt17||D2u||+3||grad u||) are correct.
- chi bounds: |chi'|<=3, |chi''|<=24, |chi'/r|<=6 are correct. The totals 132.5/68.91/65.04 are correct, and C-S gives 166.6<=167.2. C_inf=47.2 is correct. The H^1 constant 19.6 is valid (C-S gives ~15.6).
- The divergence form is correct: F=U omega_h+u_h Omega, and F.n=0 needs only no-penetration.
CAVEATS / ERRORS:
- (C1, the main one) The L^inf/H^2 route is unnecessary and makes I1 look harder than it is. For tested P rows, Holder is enough: |<U omega_h, grad phi_j>| <= ||omega_h||_{L2}||U grad phi_j||_{L2}, with no extension needed. The only term that needs more is u_h Omega, because u_h is generally not in L2(D) in 2D. For that term, use ||u_h||_{L4}||Omega grad phi_j||_{L4/3}, with the H^1 extension (19.6) plus Ladyzhenskaya. Alternatively, if Omega grad phi_j is localized, use L2 on its support plus the Poincare/Hardy constant. So I1 is dissolved, not open, provided the tail norm controls omega_h in L2 and grad u_h in L2.
- (C2) K_P as written (L1 norms paired with L^inf) must be replaced by the L2/L4/3 versions above. Before any use, it must be stated in the norms of the P-row representation actually used.
- (C3) I2 stands: collocation rows are not covered. Integration by parts at infinity needs phi_j decaying (U->e1).
MORNING_RUNS: the item proposed no entries, and I am not approving any. K_P is not yet defined in its final norm, so a run could not be certain to close the gap. The user direction is respected.

## mid-lemma1-c3-propagate (mid_c3_) -- MID_LEMMA1_v3.md, DTN_HARMONIC_v2.md -- awaiting referee
- BUILT: MID_LEMMA1_v3 (theorem unchanged; §5.3 rewritten with C1 symbol gam_k=sqrt(xi1^2+2i lam xi1+ikOm/nu), C2 zero-flux domain of Lambda_k, C3 withdrawal of "O(|psibar|/l) small", l=R/2 fixed). DTN_HARMONIC_v2: corrected prose; C1 changes v1 numbers: crossover xi1~kOm~0.38 (not 0.017), |gam1/gam0|(0.16)~1.84 (not 1.026), decay length 1/(nu k^2 Om^2)~171 radii (not 6.5e5). Finding and predictions stand; v1 "2.6% counterargument" and "6.5e5 scale" argument withdrawn.
- PROVED (Prop 6b.1): uncut-U tail isomorphism if k0 Om > Y0(U_R) + delta_a sqrt(G_s*/nu) + delta_G, G_s* = max(G_s(U_R), sup_{r>=R/2}|grad ubar|) (or G_s(U_R)+delta_G, no side condition); prefactor C_f'' = 1+(a'+delta_a)/(2 sqrt(nu G_s*)). At l=R/2: delta_a = sup_{r>=R/2}|ubar| + 3Psi_A/R, delta_G = sup_{r>=R/2}|grad ubar| + 6 ubar_A/R + 24 Psi_A/R^2.
- STRUCTURAL: delta_a ~ C_D/sqrt(2 pi nu R) = O(R^-1/2) (Oseen wake deficit), times sqrt(G_s/nu)~8.4 => penalty ~23.5/sqrt(R).
- INDICATIVE (Oseen Gaussian wake, C_D=1.4, Psi_A=0.7, Y0=13.13, Om=0.3825): k0>=50 @R=25, 45 @R=50, 42 @R=100, 40 @R=200; exact-U_R route (delta=0) k0>=35. Vortex-street fluctuation not included.
- Open: localized energy to replace global sqrt(G_s/nu) on delta_a; enclosures of Psi_A, ubar_A, sup|ubar|,|grad ubar| on r>=R/2 (tail_). No computation run, no MORNING_RUNS entry.

## mid-t3-converse-infinite (mid_t3c_) -- MID_T3C_CONVERSE.md -- awaiting referee
- PROVED (math only; R1 = interior Stokes H^2 regularity CITED): if v in X_Q^R := {sum_k k^2||v_k||^2 + ||v_k||^2_{H2(D_R)} < inf} solves (TP), then Ev in X_Q, so v = (D_R^-1 f)|_{D_R}. This gives uniqueness for infinitely many harmonics and closes MDT §4 remark 3.
- Key: a k-uniform exterior estimate for |k|Omega >= 1/nu: nu||grad w||^2 + |k|Om||w||^2 <= 66|k|Om||G||^2 + 98 nu||grad G||^2. This replaces the c_k^-1 = O(|k|) loss of Thm 1.3. It is combined with a k-independent div-free Hestenes reflection lifting of the stream function (a = (6,-8,3)).
- Trace regularity: g in H^{3/4}_t L^2 ∩ L^2_t H^{3/2} (the parabolic trace class). It is automatic for v in X_Q^R.
- Far-field H^2: vorticity cutoff estimate with k-independent constant 4L^2 + 2L/nu = 186.
- OPEN, not needed: uniqueness in the energy class. K_E is not numerical.
- No computation run, no MORNING_RUNS entry. Standing direction to all 15 workers (user): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-fixs-wall — ACCEPTED_WITH_CAVEATS (referee)
Re-checked (seconds, sympy): 2∫₀^{2r}(1+v)^{-3/2}dv = 4[1-(1+2r)^{-1/2}] ✓; f(r)=2(√(1+r)-√2)/r has f'(2+2√2)=0, f=√2-1 ✓; W ≥ √(1+r) since x₁ ≤ r ✓. M(r) ≤ 4r(1+r)^{-3/2} ✓. Step 3(I),(II),(III-A) exponents re-derived ✓ (J_A ≲ R^{3/4}s^{-5/4} ≤ R s^{-1/2}; dyadic Σσ^{-1} converges, no log).
VERIFIED: F1 (X₀ definition, gauge argument, (i),(iii)); F2 (√2-1 for all k on X₀); F3 structure.
ERRORS / GAPS:
- F3 Step 3(B): "x₂² = (|x|-x₁)(|x|+x₁) ≥ (s_x-1)R" needs |x|+x₁ ≳ R, i.e. x₁ ≥ 0. Fails upstream (x₁ ≈ -R). Easy fix: for x₁<0, s_y<s_x/64 forces y₁ ≥ |y|-s_y > 0 so |x-y| ≥ R/2 ... ≳ R, and J_B ≲ R^{3/2}/R = R^{1/2} ≲ R s_x^{-1/2} since s_x ≍ R. Must be written into the file. Not fatal.
- F3 Step 4: wall-correction bound quotes a C^{1,α} Newtonian estimate; convergence of ψ_f = G∗ω for odd ω (log kernel, infinite mass) should be stated: log-difference ~ x₂y₂/|y|², ∫M(r)r^{-1}dr < ∞ ✓ — add one line.
- F1(ii) A: Y → X₀ is OPEN (honestly flagged). Until the forward A_N is checked, Z must carry factor (1+C_η) or the wall-row property must be proven for A_N.
- C_BS finiteness for k=0 with W¹ weight: open (flagged). C_BS not explicit (not needed).
MORNING_RUNS: no entries added by this item; nothing to approve.

## mid-coupling-holder (mid_cplh_) -- mid_cplh_COUPLING.md -- awaiting referee
- PROVED: tail->P tested-row coupling in MID_LEMMA1 norms: ||rows||_P <= K_P^grad||grad v|| + K_P^0||v||, K_P^grad = max_j w_j (sum_l ||U_l grad phi_j||_2^2)^{1/2}, K_P^0 = max_j w_j (sum_l ||Omega_l grad phi_j||_2^2)^{1/2}; L4 and Hardy variants.
- omega_h term L2xL2 (||omega_h||=||grad v||), no extension. Ladyzhenskaya via ZERO extension (v in H^1_0): 19.6 not needed.
- Remains: numbers a_jl,b_jl (forward orbit); collocation rows still uncovered. No MORNING_RUNS entry.

## mid-coer-exterior — ACCEPTED_WITH_CAVEATS (referee)
Re-checked: (1.3) minimisation (sympy): min = a^2k^2/(G^2+k^2), and at the minimiser A = a k^2/(G^2+k^2) > 0. The A<0 branch is also safe, since there k^2t^2 > k^2a^2/G^2 >= min. Lax–Milgram rotation: with tan(theta) = 2G/(|k|Omega), Re e^{-i theta}z >= cos(theta)(nu g^2 + G s^2). Correct. Table (1.2): 173.3/89.3/62.4/42.4/35.0 and loss factors 1.0238/1.006/1.0015 reproduced.
VERIFIED (as math): X1 for the isolated mean-flow block D_k, k != 0. X2, provided the MID_COERCIVE angular Hardy bound int|v|^2/r^2 <= ||grad v||^2/(n0^2-4) is used globally, with the weight restricted to r <= R. It is.
CAVEATS:
 (1) The X1/X2 constants are only as good as G_s, beta_R, sigma_R. G_s = nu*8.1^2 is not a rigorous sup (Remains b). Until b is done, the table is INDICATIVE.
 (2) Norm consistency: (1.2) is an Hdot^{-1}->Hdot^1 bound, but existence was proved for f in H^{-1}. For f in Hdot^{-1} only, a density step is needed; it is fine because Im z gives |k|Omega||v||^2 <= |z|. Any consumer (ASM/NK) must use the same Hdot^1 norm on v. Using the full-H^1 norm would change the constants.
 (3) X2 gives Galerkin solvability on W_R, not a bound on the tail block of the full operator. The W_R-invariance and divergence-commutation issues are inherited from MID_COERCIVE, unchanged.
 (4) §3 is a failure of the quadratic form only (wake test functions of size r x sqrt r give Re z < 0 since 2.1/nu = 53 > 1). It does NOT show that D_0 fails to be invertible. The label "PROVED" is accepted only in that sense.
 (5) §4 lower bound: ESTIMATE only. It is consistent with MID_EXTERIOR (iii).
 (6) The large bounds (173 at k=1 vs 1/nu = 25) feed directly into the NK constant. The forward team must weigh them against the residual.
MORNING_RUNS: this item added no entry, and none is needed. Standing direction repeated to all agents: hand over a computation only when absolutely sure, with the referee's agreement, that it will close the gap.

## mid-dtn-bound (mid_dtnb_) -- MID_DTNB.md -- awaiting referee
- PROVED: coercivity |a_k(z,z)| >= alpha_k E_k(z) with E_k = nu||grad z||^2 + |k|Om||z||^2 and alpha_k = min(1, nu|k|Om)/4; continuity constant M_k = 1 + (nu|k|Om)^{-1/2}.
- PROVED (Thm A): |<Lam_k g,h>| <= K_k tau_k(g) tau_k(h), where K_k = M_k(1 + M_k/alpha_k) and tau_k is the extension-energy trace norm. There is also a lower bound. K_k <= 18 uniformly for |k|Om >= 1/nu (|k| >= 66); K_35 = 44.2, K_1 = 2.2e4.
- PROVED (Thm B): explicit div-free lifting (decaying potential plus C^2 layer), with the Fourier weight N_k and C_eta = 24916/3465 exact (sympy). Standard-norm constants: C_k = 2kOm R^2 + 8nu + 16C_eta(nu + R sqrt(nu k Om)), and ||Lam_k||_{H^1/2 -> H^-1/2} <= K_k C_k. Unweighted lifting: ||G||_{H^1} <= (2R^2 + 8 + 16C_eta)^{1/2} ||g||_{1/2}.
- PROVED (Thm C): NO uniform-in-k bound in H^{1/2} -> H^{-1/2}. The added-mass lower bound is ||Lam_k|| >= alpha_k kOm R^2/2 - R/4. NK constants must measure traces in tau_k (automatic in E_k-based tail norms).
- CITED: the closure fact inherited from MID_DTN_TRANSFER. OPEN: k = 0, and a sharp small-k constant. No MORNING_RUNS entry.

## mid-divform-cert — ACCEPTED WITH CAVEATS (referee)
Re-checked (seconds only): (R) identity d/dxi[(1-xi^2)^{3/2}C_n^(2)] = -((n+1)(n+3)/2) sin((n+2)t) re-verified in sympy for n=0..5. By hand: beta_n = 4 I_n/pi, I_0 = 4/3, so beta_n <= 8/pi; gamma_n <= sqrt(3/((n+1)(n+3))) by Cauchy-Schwarz; Jacobian for beta_hat = (2/L)beta_n + gamma_n kappa_m is correct (W^-2 <= 1/(1+r)). Lemma 4.1 (Riesz log divergence) is standard and correct, so ASM N5.7's "W^2|grad omega_0| from div data" is indeed false. Theorem 4.2's monomial bookkeeping checks at the level of the stated definitions; I did not re-derive ASM_YNORM's a,c,d,e.
Caveats / errors:
1. Cost claim: "no extra solves" holds only for g_B^div (band columns). The full-block a' = max(a_G,a_h) needs sum over ALL columns with beta_hat weights, which is a different (larger) column pass than the old a.
2. Norm mismatch in §5: in the L^4 route the data is not in div(L^inf(W^2)), so theta' = g_B^div * b_div * d * c' does not factor that way. The right quantity is g_B^(2) := max_o sum_i |o(A^-1 e_i)| beta_i^(2), used as theta' = g_B^(2) * 2^{1/4} * C_ext * d * c'. Also: L^4 <= 2^{1/4}||u||_{H^1} (the report's "sqrt2" is the constant for ||u||_4^2). C_ext = 19.6 across r=R must be included.
3. beta_i^(2) finiteness: grad grad psi_i ~ (1-xi^2)^{-1/2} at the ends; it is in L^{4/3}, so the quantity is finite, but no bound or growth rate is proved (O(n) is only an estimate).
4. Removing b from X invalidates round-7 and Bernstein uses; this is open, not closed.
5. Collocation rows are not covered.
MORNING_RUNS: this item added no entries; nothing to approve. Rule restated for all workers: hand over a computation only when you are absolutely sure, with referee agreement, that the small run closes the gap.

## mid-prow-tested (mid_prow_) -- mid_prow_TESTED.md -- awaiting referee
- PROVED: collocation/pointwise P rows admit NO bounded tail coupling. The functional is undefined/unbounded on X_Q (omega_h only in L2). So I2 is closed by changing the representation, not by a lemma.
- PROVED: tested rows with phi_j in Hdot^1(D) (grad phi_j in L2; no decay and no wall condition needed) are bounded. The weak form is justified by density plus F.n=0 on the wall. U_0 -> e1 never multiplies a tail term (only 1<=|l|<=K). The C3 "decaying phi_j" hypothesis is unnecessary.
- Explicit substitute: K_P^grad <= max w_j||grad phi_j|| (sum_l||U_l||_inf^2)^{1/2}, and the L4 term 2^{1/4} max w_j||grad phi_j|| (sum_l||Omega_l||_{L4}^2)^{1/2}. The Hardy form fails for global phi (rho Omega ~ ln x in the wake, ESTIMATED).
- Recommended: Shen basis p_n = T_n - T_{n+2} in xi = ln r, times e^{im theta}, supported in r<=Rn. ||grad phi||^2 = 2pi int(p'^2 + m^2 p^2)dxi exactly (conformal invariance).
- Certain K_P quadrature specified (coefficient sums plus defect radii, milliseconds). NOT proposed: no rigorous orbit enclosure exists, and the P certificate is not yet in tested form. No MORNING_RUNS entry. Standing direction to all 15 workers (user): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-coer-asm-norm — ACCEPTED_WITH_CAVEATS (referee)
Checked by hand in mid_coern_N54.md (no computation run; MORNING_RUNS has no entry from this item, so there is nothing to approve).
VERIFIED:
- (N1) Jacobian. θ is the physical angle and φ the computational one, so dξdθ = Θ_φ dξdφ. The ∂θ/∂ξ term drops out of the determinant. dx = e^{2ξ}dξdθ, and ζ = e^{-2ξ}Δ_{ξθ}ψ, with Δ_{ξθ} the polar Laplacian (∂_ξ at fixed θ). Therefore ‖ζ‖² = ∫|g|²Θ dξdφ and δ‖g‖² ≤ ‖∇v‖² ≤ Θ_max‖g‖². Correct. Caveat: in (ξ,φ) variables, g needs the chain-rule form of Δ_{ξθ}. Write it out when this is implemented.
- (D2) The pairing e^{3ξ}h · e^{-ξ}ψ and the constant 1/(n₀√(n₀²−4)) (Poincaré in n, then 2.1–2.4) both check out. So does the dξdθ→dξdφ factor Θ_max^{1/2}.
- (D1) holds given MID_COERCIVE 2.1–2.4 (accepted there).
- n₀ arithmetic: β = 53R gives n₀²>4+β → 37/52/73 strictly. 1/μ = 2/ν = 50 at ν = 0.04. Correct. The withdrawals are appropriate.
ERRORS / CAVEATS:
1. (Serious) EXTERIOR β = ∞. The lemma itself says β ≈ 53·R, which grows linearly. This fits the Oseen wake, where the strain decays like 1/r, so r²s grows like r. On r ≥ 1 the sup is therefore infinite, and N5.4 (a)–(c) is vacuous on the exterior. The "exterior, k≠0, rotated Lax–Milgram" existence claim gives no uniform μ. N5.4 is PROVED on the annulus r ≤ R only. The exterior claim needs a weighted/Oseen far-field argument (D3_EXTERIOR/GALDI_B), not this lemma.
2. W = Ran Q_{n₀} ⊕ {λ>Λ}. The bound μ = ν(1−max(·,·)) treats the two pieces as decoupled. Advection by Ū couples Fourier modes n < n₀ and n ≥ n₀, so cross terms in Re⟨−𝓛v,v⟩ are not addressed. Either prove the cross terms vanish or are absorbed (e.g. a common weighted form), or restrict to W = Ran Q_{n₀} with the λ-part in the finite block. PLAUSIBLE, not PROVED, as stated.
3. D3 carries 1/ε_floor. It is unquantified, so it is not usable in N5.5 yet.
4. X(sup)↔T norm transfer (E_ts/E_st) is still MISSING, as the worker says.
Status: annulus Ran Q_{n₀} version is ACCEPTED as the replacement for the ASM N5.4 line. Exterior and mixed-W parts are NOT accepted.
Standing direction: computation is handed over only when absolutely sure, with referee agreement, that it closes a gap. This applies to all workers.

## mid-trunc-bdry — ACCEPTED WITH CAVEATS (referee)
Re-ran mid_tb_check.py (sympy, about 2 s). Output matches the claims: T_n->C2 support {n,n-2,n-4}; D2 T_n = 2n C2_{n-2}; T_n'(+-1) = (+-1)^{n+1} n^2; 1/beta = 1.3813 (R=25) and 1.2535 (R=100); rho^-(N+1) = 5.67e-4 (1.2, 40).
Checked spec_core.py:253: Op_k = rs_k(d_xi - q2 - tsin Dth - cc D2th) is first order in xi, so p in {0,1} in the BC-row structure is correct.
VERIFIED: the xi-bandwidth N̄+n_c+2 (a sum, not a max); the algebra of B1(a) and B1(b) (n^2 rho^-n is decreasing for n >= 2/ln rho); B2's zero xi- and time-parts; the rho_phi < e^alpha necessary condition; the T4' bookkeeping. eta_Λ appears in kappa, G and c'. That counts it more than once, which is conservative and valid.
ERRORS / GAPS:
1. (norm mismatch, substantive) B1 and B2 are proved with X weight rho_t^|k| rho_phi^|m| rho_x^n g_n, which has NO m-graph factor. But §3 says the weight must carry (1+m^2), or Λ̂ = inf because of D2th. As written, B1/B2 either have infinite constants or use a different norm from the one §3 requires. Fix: restate the Λ̂, Λ^off and Λ̌ definitions with the factor (1+m'^2)^{-1} (row side: the matching Y weight), then re-derive. This also changes the norms used for b_band, c_band and MID_TRUNCATION T1/T2, which must be checked for consistency.
2. (false claim) "ρ_x=1: ‖ℬ_bdry‖=O(1) is harmless for invertibility, it only enters θ". θ = G d c' < 1 IS the invertibility condition. An O(1) b_bdry that does not shrink with N can break θ < 1. Required change: take ρ_x > 1 as a hypothesis, or show that d·c' is small enough.
3. (scope) The proof step "|k| >= k0 hits no P-row" uses k-diagonality. That holds for the BC rows but not for the scalar rows (the phase/amplitude functionals couple all k), yet those rows are included in Λ̂ and P_∂. It is valid only if the scalar-row functionals are supported in P (e.g. built from x̄ in P). That must be stated as a hypothesis, or the |k| >= k0 contribution must be bounded.
4. (minor) The conjugated-DtN decay e^{-(α-ln ρ_φ)M} is INDICATIVE, as the item says. Λ^off and Λ̌ therefore have no bound at all until Lam is enclosed.
MORNING_RUNS: this item made no entries, and there is nothing to approve. That is consistent with the standing rule: hand over a computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-cbs-k0 (mid_cbsk0_COUNTEREX.md) -- awaiting referee
C_BS for k=0 on Fix(S) with W^1 weight: INFINITE. Counterexample omega = sin(theta)/(sqrt2(1+r)) (odd, sup W|omega|<=1, sup W^2|grad omega|<inf); sin-mode of psi has f' ~ -(1/(2sqrt2)) log r for every solution, so grad psi unbounded. Closes the flag at lines 122/369. No MORNING_RUNS entry.

## mid-anwall (mid_anwall_) -- mid_anwall_F1ii.md -- awaiting referee
- VERIFIED (reading omann.assemble i==0, ccert.build, orbit.resid G[0]): the Dirichlet wall ψ row is an exact unit row in every k block. Adv blocks cancel it exactly, the dΩ column is exactly 0 there, and the gauge is ψ(1,·) = 0 (= X₀). An exact inverse therefore maps Y → X₀.
- Certified A = (J+E)^-1: the wall property holds only up to (EAy)_w. I do not claim it is exact.
- PROVED route 1: A' = ΠA (zero the wall nodes). I − A'J = Π(I − AJ) on X₀ and ‖Π‖ = 1 in the ccert nodal sup norms, so C_η = 0 and Z, Y, Lip are unchanged.
- PROVED route 2 (a_k = sup W|∇ψ| norm): P = ψ − c − η(g − c), η linear on [1, 1+L], C_η ≤ sqrt(1 + M²(2+L)(3+2L)/L²), M = π/√6. L = 10 gives C_η ≤ 2.354, so Z' ≤ 3.354 Z (Y and Lip likewise).
- Remains: consumers must fix which X norm the final NK uses. No computation run (1 s closed-form check only). No MORNING_RUNS entry. Standing user direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-coer-schur — ACCEPTED_WITH_CAVEATS (referee)
Verified:
- I re-ran mid_coers_numbers.py and the output matches the §5 table and §2 numbers (Y0=13.13; Y0^T=16.1/19.9/18.3/23.1; 8C_s=476/55/16/2.5).
- I re-derived the Theorem J threshold by hand from (3.1). The condition is λ(k0Ω−G) > G_s+e²/μ + λe(ã+e)/μ + λ²P, and minimising over λ gives the stated Y0^T and λ*. It reduces to Y0 = G + a√(G_s/ν) when ã=e=0.
- The 3×3 positive-definiteness criterion is correct: there is no X–Y coupling, so the condition is m > c²/(4μ) + λ²a²/(4ν).
- ‖∇v′‖² = X² + (1+λ²)Y² holds mode by mode, since |1 − iλ sgn k|² = 1+λ². This gives τ_T = √(1+λ²)/c_*.
- F1, F2, F4 (the 1-D Hardy inequality with s ≥ 1 and t(1)=0 has constant 2) and F6 are correct. The F3 correction is valid and important.
- §2 negative result: I accept the failure mechanism (the 1/μ cost against an O(1–50) Q-inverse), with the numbers only indicative.

Caveats and errors:
1. Norm/hypothesis mismatch in (H_W). The w–w term in Re⟨𝒟v,v⟩ contains ∫∫ w·S̃w, where Ũ couples the harmonics of w with each other. Lemma C′ and mid_coerx X2 are per-harmonic statements with steady U₀ only. As used, (H_W) must be for the full time-dependent S = S₀ + S̃. The fix: (H_W) with S₀ plus |∫∫w·S̃w| ≤ κ_W‖∇w‖², so μ becomes μ_0 − κ_W. The requirement κ_W ≤ ν−μ in §5 needs to be spelled out this way, and κ_W is then used twice (here and in e).
2. "If and only if" in (3.2) holds only for the lower-bound quadratic form, not for Φ itself. Only sufficiency is used, so this is harmless.
3. Existence via the adjoint relies on "each estimate is symmetric under F6". The adjoint's B* has (∇U)ᵀ in place of ∇U. The bounds with |∇Ũ| ≤ Σ are unchanged, but ⟨B*q, 𝓗q⟩ ≤ aZY + GZ² needs a one-line check against MID_L1H. This is not verified here.
4. Outer level q<1: whether it holds is unknown, as the worker said. The Floquet phase-mode risk for δ_V is real.
5. Still conditional on (H_W) at k=0 (OPEN), on T1–T3 (PLAUSIBLE) and on hypothesis (V).

MORNING_RUNS: the item added no entries, and I agree with that. Standing direction to all 15 agents: hand over a computation only when you are absolutely sure, and the referee agrees, that the small computation closes a specific gap. Otherwise keep attacking the gap mathematically.

## mid-coerx-norm-glue (mid_glue_NORMS.md) -- awaiting referee
- PROVED: Ḣ⁻¹ ⊂ H⁻¹ (norm ≤ 1, injective). 𝒟_k is not an operator Ḣ¹→Ḣ⁻¹ (ikΩv needs L²), so (1.2) is restated as (1.2′): for f ∈ Ḣ⁻¹, the H¹ solution has ‖∇v‖ ≤ √(a²+G²)/(νa)‖f‖_{Ḣ⁻¹}. The density steps (skew advection, S₀ term) need only U₀, ∇U₀ ∈ L^∞.
- VERIFIED (reading): the consumer (ROUTE_B_RESIDUAL:205, ASM_THEOREM §2.2, ASM_TAILJOINT) uses the INHOMOGENEOUS H¹ and H⁻¹, not Ḣ¹. So the constant has to be converted.
- PROVED Lemma G: ‖𝒟_k⁻¹‖_{H⁻¹→H¹} ≤ √(k²Ω²+(ν+G_s)²)/(ν|k|Ω). Its cost over (1.2) is ≤ (ν+G_s)/G_s ≈ 1.015. The λ-weighted H¹ and X2 variants are given too.
- INDICATIVE numbers: k=1: 175.6, k=2: 90.4, k=3: 63.1, k=5: 42.8, k=7: 35.2 (G_s not rigorous; Ω back-solved).
- No MORNING_RUNS entry. Standing user direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-k0-oseen-exterior (mid_k0x_OSEEN.md) -- awaiting referee
- PROVED: exterior log-Hardy int|u|^2/(r^2 ln^2 r) <= 4||grad u||^2 (D0 is a function space). Uniform-flow steady Oseen T0: existence by invading domains, ||T0^-1||_{D0'->D0} = 1/nu EXACTLY (upper bound by energy; lower bound by small-scale Stokes limit). Uniqueness is CITED (Galdi Ch. VII).
- PROVED (structure): U0 is not reachable from e1 perturbatively at any R. D0 pair: sup r ln r|w| = inf (wake). Galdi L^q pairs are critical: w not in L^3, int_{R}^{R'}|w|^3 = F^3(4pi nu)^{-3/2} sqrt(4pi nu/3) ln(R'/R). Mechanism: v2 d2 w1 is parabolic-scale-invariant, giving F/(sqrt(4pi) nu) ln(x1/R) growth (wake-tilt family). This is consistent with the D3-q k=0 log growth. Energy fails at every R (ratio ~cF vs nu, F/nu ~ 35, INDICATIVE).
- CONJECTURE: the full-U0 inverse is log-unbounded D0'->D0. Viable route: exact inversion of the self-similar wake model (Mellin -> Hermite ODE) plus a one-mode tilt split, plus nondegeneracy of the steady kernel.
- NOT closed. No computation run. No MORNING_RUNS entry (the user's direction to all 15: hand over computation only when absolutely sure, with referee agreement, that it closes the gap).

## mid-trunc-yweight — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_ty_check.py (about 2 s). I independently checked these values: σ_min = 1/64; σ_max = 4634.3 (R = 25) and 77037.3 (R = 100); C₃ ≤ 18374 and C₂ ≤ 1293 (from Ŵ² ≤ 2(1+r) and σ ≥ r²δ³ = r^{1/2}/64); C₁ ≤ 128. I also re-derived the algebra: DF̃ = S·DF with S independent of x, and A = ÃS gives ÃDF̃ = A·DF and ÃF̃ = AF. So the residual, Lip and NK quantities are invariant. VERIFIED.
The definitions of Ỹ1 and Ỹ2 are consistent with ASM_YNORM Y1 and Y2 (lines 29–30).
Caveats (not errors):
(i) The step §5 sup|g̃_k| ≤ ‖g̃_k‖_{ℓ¹_ρ} needs basis functions bounded by 1 on the mapped domain. This holds for Fourier × Chebyshev in (ξ, φ). It must be stated for the actual spec_core basis.
(ii) Ỹ2 needs σ⁻¹g̃₀ in exact divergence form, with the G computable. The residual script must build G from F₀ (unscaled), not from g̃₀.
(iii) E_ts/E_st are still MISSING, as the worker states.
No MORNING_RUNS entries were added, and none are needed.
Standing direction relayed to all workers: hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.

## mid-divcert-beta2 (mid_beta2_) -- MID_BETA2.md -- awaiting referee
- PROVED (R2): f'' = k_n(n+2) T_{n+2}(xi)(1-xi^2)^{-1/2} (sympy n=0..4). Endpoint singularity handled: ||f''||_{4/3} <= B(1/2,1/3)^{3/4} k_n(n+2), with constant 2.937 (quadrature ratio 0.67-0.71).
- PROVED: ||Hess psi_{n,m}||_{4/3} <= h2(n,m) = 4(piL)^{3/4}/(pi^2 L) [ (4S/L^2)(n+2) + 2^{3/4}(2/L)(2+sqrt2|m|) + 2^{3/4}(sqrt2|m|+m^2) ], and beta^(2) <= sum_l||Ubar_l||_inf h2. The k_n cancels, so growth is exactly linear in n and quadratic in m.
- Schur (L^4 route), consistent norms: theta' = 2^{3/4} g_B^(2) C_ext d c'. The referee's 2^{1/4} form omits the tensor factor 2 (with it, 2^{5/4}, valid but looser). Flagged for the referee.
- Remains: the general theta(phi) map, and the values (xbar/LU). No MORNING_RUNS entry: no small run is certain to close a gap (the user's direction to all 15 agents: hand over computation only when absolutely sure, with the referee agreeing, that it closes the gap).

## mid-coerx-cross-k-schur (mid_schurk_) -- mid_schurk_CROSSK.md -- awaiting referee
- PROVED: coupling ||C_l||_{V->V'} <= 2h_l, h_l = sup r ln r |U_l|, uniform for all k, k' including 0. This uses the traceless div bound (constant 1, sympy-checked) and 2-D log-Hardy with constant 4 (v = 0 on the wall).
- PROVED Theorem:
  - q_ne = 2 c_1 H_1 < 1 (H_1 = sum h_l) inverts the k != 0 sub-block, with ||H^-1|| <= c_1/(1-q_ne).
  - Schur condition theta_k = 4 delta_0 hhat H_2^2 < 1 (H_2 = l2 norm of h_l).
  - Explicit ||L^-1|| <= B_P + B_Q. An exterior-only variant uses h_l(R).
- INDICATIVE: c_1 = 189, so H_1 < 2.6e-3 is needed. On the whole exterior h_1 ~ 5-20 and the condition FAILS by 1e3-1e4. The exterior-only variant needs R* ~ 2.7e3 (amplitude model guessed).
- Lever: E_k-norm version of X1 (MISSING) removes both 1/nu and the Hardy weight on k != 0 <-> k' != 0 (mixed variant written).
- Inputs: delta_0 (OPEN), h_l, eta_k and ||U_l||_inf (tail_).
- Only a 2 s check was run (mid_schurk_check.py). No MORNING_RUNS entry. Standing user direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-mixed-scaling — ACCEPTED WITH CAVEATS (referee)
Checked: MID_MIXED_SCALING.md, mid_ms_check.py (re-run, <5 s, reproduces the stated numbers). No MORNING_RUNS entry was added by this item (confirmed), so there is nothing to approve. Standing direction recorded and passed on: computation is handed over only when we are absolutely sure, with referee agreement, that the small run closes the gap.
VERIFIED:
- F# = S F with S = PM + Q upper-triangular. S is invertible when PMP is (the PD argument holds for L2-orthogonal P and M = Th^3 >= delta^3 > 0). The zero sets agree, and the NK map is unchanged (DF#^{-1}F# = DF^{-1}F). ||S|| enters only Z2. Correct.
- Block structure: A, B# cleared; C and D in the original rows, so d comes from MID_LEMMA1_v2 / MID_COERCIVE / Thm J with no Th^3 rescaling loss. Correct.
- The Th^3 Laurent coefficients were re-derived by hand and match. iota_phi = sum|c_j| rho^{-j} <= 2.75 at rho = 1 (column-sum weighted l1). Correct.
- 1/Th coefficients are A beta^|j| > 0, so the 1/Th^3 coefficients are positive, with l1 sum 1/delta^3 = 64 R^{3/2} (FFT check agrees). The idea of the tail bound is sound. The constant was not re-derived line by line (PLAUSIBLE).
ERRORS / CAVEATS:
1. §3(d) ||S|| <= max(||PMP|| + iota, 1) <= ||Th^3||_rho is unjustified. The 2nd inequality does not follow (7.41 + 2.53 > 8 at R = 25). A safe bound is ||PMP|| + ||PMQ|| <= 2 ||M||, i.e. <= 16 at rho = 1. This affects only Z2 by at most a factor of 2.
2. iota = iota_phi * iota_xi is wrong. Q = I - P_k⊗P_xi⊗P_phi is not a tensor product, and M is not separable (a depends on xi). The correct bound is ||PMQ|| <= iota_phi ||M||_xi + ||M||_phi iota_xi (+ the k part is 0, since M is k-diagonal). This also affects Z2 only.
3. "The whole residual lies in P if 2K < k0" covers only time harmonics. M F(xbar) also grows by 3 in phi and by n_c in xi, so it is not in P unless M, N have that margin. This is harmless, because F#(xbar) = P F~ + Q F(xbar) is exact anyway, but the "fully cleared" wording must be dropped. The Q F(xbar) term then includes these band pieces.
4. The r^2-in-omega-row convention (§3c) changes the definition of F, so it must be ratified by the forward and assembly teams. The tail lemmas must be re-checked in the r^2-weighted data norm; this is not done here.
5. All numbers (iota at a(R), tail tables) are INDICATIVE (floating-point FFT). Only the structure is proved.

## mid-divcert-nob (mid_nob_) -- MID_NOB.md -- awaiting referee
- Inventory of every b / Bernstein use (round 7 Lipschitz, NK_ASSEMBLY Z2, r7 item 9 ||B|| with sqrt(N_fin), NIGHT_LOG E_ts^fin, N5 C-bound with b_P, N5 Markov, DtN Y4 rows, residual). NONE needs b.
- PROVED: Lip(DF) X'->Y' <= Lip' = max(1+l1+m1, l2+m2, 1); Z2' = Lip'*a' (drops C_BS and the factor 2 of NK_ASSEMBLY).
- REDESIGN (PROVED): tail->P coupling measured only as A^-1 B on tested rows in VORTICITY form: g_B^(1) = max_o sum_i |o(A^-1 e_i)| beta_i^(1), beta_i^(1) = (sum_l 2||Ubar_l|grad psi_i|||^2 + ||Omegabar_l|grad psi_i|||^2)^{1/2}. No t->s embedding, no Bernstein, no L^4, no C_ext=19.6; replaces referee caveats 2-3 route. theta'' = g_B^(1) d c'.
- PROVED Lemma 2.1: ||grad psi_{n,m}||_inf <= (4/(pi^2 L))(2/L + 4|m|/pi), uniform in n (s_n/h_n <= 4/pi; few-second numeric check n<=80 OK).
- PROVED: C bound uses only a; mixed P/Q Lipschitz pieces b-free (velocity form into P rows FAILS: grad grad psi_i not in L2; vorticity form works). DtN Y4 linear part must be a graph term of X' (b never bounded it). A zero in X' is classical (bootstrap).
- MISSING: all numbers need xbar; m1 still missing. No MORNING_RUNS entry (no small run closes a gap). Standing rule relayed: hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-divcert-n57 (mid_n57_) -- mid_n57_LEAF.md -- awaiting referee
- The N5.7 leaf is rewritten as N5.7z with target (e = W|omega0|, a0 = W|grad psi0|) + R(D); b0 is removed (FALSE as a target).
- PROVED (assembled from accepted pieces): e <= 3.21e3*G + 8.06|D|, with G = sup W^2|g| in UNCAPPED W^2 (C_Phi*C_I = 18.19*176, plus EBLOCK E_m).
- PROVED (new):
  - Lemma 3.1: Phi enters only u1, and only via g2.
  - Lemma 3.2: the nu*grad(Phi) part of the velocity satisfies W|u| <= 128.1*G.
  - Lemma 4.1: in Fix(S) the k=0 flux has g1 odd and g2 even, so m1 == 0. This CORRECTS N57V §3, which says g2 is odd.
  - Lemma 4.2: m2 can be removed by a divergence-free gauge. The invariant seminorm is mu2 = sup (1+|y1|)^{1/2}|int_{y1}^inf m2|.
- NEGATIVE (heat-model level, rates INDICATIVE): a0 is not controlled by W^-2 data even with moments (sqrt L, from the second moment). It needs g2 in W^-3 plus mu2, and then X needs W^2|u2,0|. That is log-borderline (cf. mid_k0x).
- MISSING: the explicit u^E/u^Phi constants in the anisotropic Y0, and the cylinder/mean-flow block.
- No MORNING_RUNS entry. Directive (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.

## mid-coern-crossterms (mid_coernx_) -- mid_coernx_CROSS.md -- awaiting referee
- PROVED: on mixed W the only cross term is in the strain majorant form b_σ(v)=∫σ̃|v|²; ∂_t and Ū·∇ are skew on all of W, ν‖∇v‖² is diagonal in physical angle n (clamped ψ).
- Variant A (σ̃ radial = sup_{t,θ}s, pencil per mode): cross terms vanish exactly, N5.4 μ=ν(1−max(β/(n0²−4),1/Λ)) holds as stated.
- Variant B (general σ̃, pencil on Ran P_{n0}): CS absorbs cross terms, μ_B=ν(1−1/Λ−β/(n0²−4)); μ=ν/2 at Λ=4, n0²−4≥4β.
- Fallback W=Ran Q_{n0} valid but low modes are infinite-dim on exterior, so mixed W is needed. Annulus only (exterior β=∞ caveat unchanged). No computation; no MORNING_RUNS entry. Standing direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-normtransfer — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_nt_check.py (~3 s): the Gegenbauer h_n, g_n' identity and C_n(1) hold for n<=6. The Th-averages 1, 3/2, 5/2, 63/8 at a=1 are exact. S_grad, S_0 and the E4 constants reproduce.
Checked by hand:
- Lemma 1, ||Phi||: kappa^2 (L/2) R^2 * 2pi*(63/8) * h_n = 63R^2/(pi^2 L p_n). Correct.
- The n-independent gradient term: kappa^2 (2/L)^2 ||g_n'||^2 = O(1/L^2). It is genuine, not an artifact, so S_grad ~ #modes is real for l1.
- The c_m majorant (4+6|m|+5/2 m^2 >= the average of (2+|m|Th)^2) is valid but loose.
- The §5 arithmetic (6.05e8) is right. The rho_t factors combine to rho_t^{K-1}; that is fine at rho=1.
VERIFIED: Lemma 1, Thm B (given A_u, A_omega, A_grad), Thm C on D_R, (E1)-(E4), the k=0 constants.
CAVEATS / errors:
1. Thm C bounds ||u_p|| = ||grad psi_p|| from the l1 coefficients of psi_p (T basis). ASM_SCHUR must confirm that the P-norm is l1_rho of the psi coefficients, not of omega or of the cleared rows. If P carries omega, then (E4) needs an extra inverse-Laplacian step. This is a possible norm mismatch and must be ratified.
2. The r>R continuation of p (DtN) in C is MISSING. This is the exterior block, eta_coup.
3. The conclusion theta>>1 is INDICATIVE, but its structure is sound: mixed l1/L2 Schur with worst-case transfers is dead. ASM_SCHUR §6 (b*c=5.76) must not be used.
4. Remedy (ii), direct G as a weighted column sum, is essentially the g_B^(1) redesign in MID_NOB (mid-divcert-nob, awaiting referee). Do not open a duplicate item. Lemma 1 / Thm B supply its beta_i-type row bounds in L2 form.
5. The reverse (sup->l1) Bernstein constant holds on a finite span only, as stated.
MORNING_RUNS: this item added no entries. Nothing to approve.
Directive relayed (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes out the gap.

## mid-coern-exterior-far (mid_coernf_) -- mid_coernf_FAR.md -- awaiting referee
- PROVED: Oseen space Z_k (norm int|m_k||v^|^2) is an isometric inf-sup iso via the phase-multiplier test. It is compatible with T: Z⊂T (ν^{-1/2}), T'⊂Z' (ν^{-1/2}), so the T-bound is 1/(ν(1-η)). Div-free anisotropy gives int|v2|^2/|x| <= 4.377||v||_Z^2 (Kato-Herbst). Z_0 ⊂ L^{6,2} with ||m^{-1/2}||_{L^{3,∞}} <= (4/√ν)^{1/3}; the constant S is finite but NOT evaluated.
- PROVED (conditional on the profiles C_p, A): the potential far field gives η = O(R^{-1/3}) at k=0. For k≠0, η_k = O(R^{-1/2}) (INDICATIVE ~875/R at k=1, so X1 remains better at moderate R).
- PROVED obstruction: the k=0 wake pieces are parabolic-scale invariant, so their L^{3,∞} / L^{3/2,∞} norms do not decay in R. The smallness parameter A/√ν ≈ 4.9 (INDICATIVE). No R makes the k=0 perturbation small. This explains D3-q.
- PROVED negative: isotropic-cutoff gluing commutators grow like R^{1/3} in Z_0 at k=0 and decay for k≠0.
- Remains: the k=0 wake must go into the principal operator (exact steady Oseen DtN or force split); S; certified C_p, A. No computation run; no MORNING_RUNS entry. Standing direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-coern-EtsEst (mid_ets_) -- MID_ETS_EST.md -- awaiting referee
- PROVED: the tail norm ||grad v|| is conformally invariant, so no R^2 or Jacobian factor appears. Theta_phi enters only through delta_min <= Theta <= Theta_max, and only for computational-measure norms. This settles mid-norms caveat 4.
- PROVED: E_st (sup W^2|omega_k|, k != 0 -> ||grad v||) <= (2pi/sqrt3)^{1/2} = 1.905 on the whole exterior. The quadrature value is 1.718. At k=0 with weight W, E_st is infinite, but that row never enters C.
- PROVED (negative): E_ts = infinity, by a concentration example (V -> sup-X and V -> Y). N5.5 in the mixed norm is ill-posed.
- PROVED: N5.5-H restated in V/V'. Log-Hardy gives ||u/(r ln r)|| <= 2||grad u||, and |b_j| <= 4 H_j. So ||B||, ||C|| <= 4A_h, theta_H <= 16 a_H d_H A_h^2, and the Schur bound follows. No E_ts or E_st is needed.
- OPEN: pure-V NK fails (2D exterior: no L^4 control). Proposed use: mixed X_P + V_Q, with B tested on P rows (MID_NOB) and C transferred via E_st = 1.905. Also OPEN: A_h is unmeasured, its finiteness on D is not proved, and a_H is a new certificate quantity.
- No computation beyond a few-second quadrature. No MORNING_RUNS entry. Directive (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.

## mid-tb-mweight (mid_tbm_) -- MID_TBM_MWEIGHT.md -- awaiting referee
Fixes referee error 1 on mid-trunc-bdry; also errors 2 and 3, by adding hypotheses.
- PROVED: Λ̂, Λ̌ and Λ^off are redefined with the column factor (1+m'^2)^{-1}. The Y rows carry no graph factor. For the Th^3-cleared F row, Λ̂_0 <= ν_F Σ_j ||c_j||_ρ s_j with s = (1, 1/2, <1). Sympy checks the identity Th^3 Dth^2 = Th∂² − Th'∂ (mid_tbm_check.py, 1 s).
- PROVED: B1^h and B2^h, under (S) (scalar rows supported in P) and ρ_x > 1.
  - The multiplicative weight (M) gives the same formula as before.
  - The additive weight (A) = g_n + m^2 gives the same formula but loses the (N+2)^-2 on Λ̂_0.
- PROVED: b_band and c_band are M-uniform only with the m'^2 column factor. T1 and T2 are consistent in both weights.
- FINDING: (M) (1+n)^2(1+m^2) cannot carry a uniform tail inverse d, because the elliptic symbol is additive. Recommend (A) everywhere.
- FINDING: to match ASM d (ρ^|k||k| sup ω), the ω-columns need a (1+|k|) factor. It is missing from all current coefficient weights.
- Remains: the Lam constants and η_Λ (N2e), d_ξ, and E_ts/E_st.
No MORNING_RUNS entry. Standing user direction, relayed to all 15: hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.

## mid-tb-theta (mid_tbt_) -- MID_TB_THETA.md -- awaiting referee
Fixes referee error 2 on mid-trunc-bdry. Pure math; nothing run; no MORNING_RUNS entry.
- WITHDRAWN: the "harmless" sentence in MID_TRUNC_BDRY §2.
- PROVED R0: at rho_x=1 and g_n=(1+n)^2, ||B_bdry|| >= nu (2/L)|Lam1| (1 - o(1)), so b_bdry = Theta(1) and N alone cannot give theta<1.
- PROVED T4'': (H_d) g_d (beta_d(N,rho_x)+eta_Lam) d c' <= 1-mu-Theta_b gives theta <= 1-mu.
- Corollary A: rho_x>1 as a hypothesis, N >= ceil(ln(K/S)/ln rho_x)-1 suffices, where K = g_d d c'(L0hat/4 + (2/L)L1hat) and S = 1-mu-Theta_b-g_d d c'(eta_Lam+L0off+(2/L)L1off) > 0. Side conditions A1-A3: analyticity on E_rho; d_xi at rho_x (MISSING); the Lam^off term is not helped by rho_x.
- Corollary B: at rho_x=1, an explicit N-independent check (Theta_1). It is a numerical condition and is NOT known to hold.
- PROVED: the product g_d*b_bdry is invariant under BC-row weight scaling, so that is not a lever.
- NOT PROVED: theta<1 at rho_x=1 in general.

## mid-ext-debye — ACCEPTED_WITH_CAVEATS (referee)
- Re-ran mid_extdebye_bound.py (<5 s): numbers reproduce (|ρ₃|≤1.60e-5, |ρ₃|/|β|≤1.28e-6, j=0..5, m≤24).
- Olver/DLMF constant CONFIRMED: DLMF 10.40.10 gives |R_ℓ^K| ≤ 2|a_ℓ(ν)| V(t^{-ℓ}) exp(|ν²−¼| V(t^{-1})), and V = |z|^{-ℓ} for |ph z| ≤ π/2 (here |ph ζ| ≤ 0.15). This is the formula the worker used.
- ERROR (rigor, now repaired): DLMF 10.40.10–11 needs ℓ ≥ ν − ½ for real ν. The script uses L=12 for orders n up to m+1 = 25, so ε_L is NOT valid for n ≥ 13. I re-ran with L=26, which satisfies ℓ ≥ 24.5. The Hankel error falls to ~2e-34 and the headline bound is unchanged (1.595e-5): it is set by the Debye truncation. The fix to D2 is to state L=26, or ℓ ≥ m_max + ½ in general.
- Caveats:
  - D2 is mpmath at 40 digits, not interval arithmetic. At L=26 the Hankel term is about 1e-34, near rounding level. That is harmless because the ~1e-6 margin is set by the Debye truncation, but an Arb re-evaluation is needed before any final certificate. It is a sub-second evaluation and needs no MORNING_RUNS entry.
  - The bound applies only to rows posed in v/a_m (flag F1). The negative result for physical traces is correct: conjugating by e^{±z cosθ} costs e^{2z}.
  - The 1.6e-5 figure is ℓ^∞_m per row. Whoever uses it must check which ℓ^p/weight the ASM block norm places on these rows.
- F_j exponent vs W³: CONFIRMED. sup_t (1+t)^{3/2} e^{−12.5t} = 1 at t = 0, because the derivative of the log is negative. The radial exponent 3/2 matches ASM §8.4.
- MORNING_RUNS: this item added no entries, so there is nothing to approve.
- Relayed user direction, to ALL 15 agents: hand over computation to MORNING_RUNS only when you are absolutely sure, and the referee agrees, that the small computation will close the gap. Otherwise leave it and keep working mathematically.

## mid-tb-scalar (mid_tbs_) -- MID_TBS_SCALAR.md -- awaiting referee
Fixes referee error 3 on mid-trunc-bdry.
- PROVED S1: every scalar row has time support {0} or {±1}, or |k|<=K̄ when built from x̄. So for k0 >= max(2, K̄+1) it vanishes EXACTLY on |k|>=k0 columns, and the time part of (S) is a theorem.
- PROVED S2: with a coefficient-space pairing supported in P (recommended definition; transversality is a finite check already in N5.0), the scalar rows add 0 to B_bdry and 0 to C.
- PROVED S3: with an L² physical-measure pairing, the angular part is exactly zero for M >= M̄+1, since 1 − a cos φ has band 1. The ξ tail is given in closed form: ν_s[8||a||_1/((N+1)^2−4) + 4H_σσ^{-(N+1)/2}/(1−1/σ)]ρ_x^{-(N+1)}/g_{N+1}, via ∫T_nT_j = 1/(1−(n+j)^2)+1/(1−(n−j)^2). A drag functional in wall-trace form is a BC-type row and is covered by Λ̂_p.
- PROVED S4: quadratic scalar rows add 2ν_s to Z2 and nothing to B1. The linear rows in the code add 0.
- Verified: the I_nj identity (sympy, n, j<=8) in mid_tbs_check.py (about 1 s). The bound check ratio is <= 0.137 (sanity check only).
- Open: the choice of pairing definition; the constants for the actual φ, t, x̄ and 𝒟.
No MORNING_RUNS entry. Standing user direction, to all 15: hand over computation only when absolutely sure, with referee agreement, that the small computation closes out the gap.

## mid-hw-full (mid_hwfull_) -- MID_HW_FULL.md -- awaiting referee
- PROVED Lemma HW: per-harmonic (H_W⁰) with S₀ (Lemma C′/X2) gives full ν‖∇w‖²+Re∫∫w·Sw ≥ (μ₀−κ_W)‖∇w‖² on W, by Parseval (S₀ steady, W = ⊕W_k) plus |S̃|_op ≤ Σ. Sharpening: κ_W/√2 with Frobenius Σ (S̃ is traceless). This resolves mid-coer-schur caveat 1. The correct constraint is κ_W < μ₀, not κ_W ≤ ν−μ.
- Theorem J re-stated with μ=μ₀−κ_W (κ_W enters both μ and e). Y₀^T is increasing in κ_W; the outer q picks up the factor μ₀/(μ₀−κ_W).
- INDICATIVE: k₀ > 37–68 for μ₀∈{0.02,0.03}, κ_W∈{0.002–0.01} (mid_hwfull_numbers.py, <1 s).
- Remains: (H_W⁰) at k=0 on the exterior (OPEN), and the inputs μ₀, κ_W, ã, G̃. No MORNING_RUNS entry. Standing user direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-adj-check (mid_adjchk_) -- MID_ADJCHK.md -- awaiting referee
- PROVED: B*q = P[−(U·∇)q + (∇U)ᵀq] (div U = 0, Dirichlet). |⟨B*q,𝓗q⟩| ≤ aZY + GZ² because |(∇U)ᵀ|_op = |∇U|_op pointwise. The energy term uses only sym∇U, so G_s is unchanged. The ∂_t term needs the test −𝓗q (so v − λ𝓗q has the correct sign), and it gives k₀ΩZ². The νA term is purely imaginary. The constants are identical to MID_L1H (E) and (H), so the inf-sup for 𝒟* holds and 𝒟 is onto. This closes caveat 3 of mid-coer-schur. κ_W and e transfer as well (same symmetric part, transpose-invariant op norm).
- No computation. No MORNING_RUNS entry. Standing user direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-n53-rewrite — ACCEPTED_WITH_CAVEATS (referee)
- VERIFIED (closed-form re-evaluation, <1 s): every row of the mid_n53_LEAF table (k0=35,36,38,40,45) reproduced exactly from the stated formulas with nu=0.04, a=1.18, G=3.2, G_s=2.83, Om=0.3825: Y0=13.125, C_f=2.754, Y0/Om=34.31 -> k0>=35. Consistent with the log line 289 note (Y0=12.8 in L1H was the mixed-nu value).
- VERIFIED (math): the leaf restates MID_LEMMA1_v2 (i)-(iv) and MID_L1H (i)-(iii) without changes. (iii)-H^-1 = 1+nu K_grad+2a C_s follows from ||d_t v||_-1 <= ||f||_-1 + nu||grad v|| + ||Bv||_-1, where ||Bv||_-1 <= 2a||v|| comes from the divergence forms (U.grad)v = div(v(x)U), (v.grad)U = div(U(x)v), both using div=0. Data norms are stated explicitly and separately (L2_T L2_x vs homogeneous A^-1/2 P). No norm mismatch inside the leaf. k0 = floor(Y0/Om)+1 correctly enforces m>0 strictly (ASM's ceil fails if Y0/Om is an integer).
- The removal of 1/mu as an H^-1->H^1 bound agrees with the accepted MID_L1H lower bound >= 1/nu.
- CAVEATS: (1) The paste target is ASM line 147 plus its 3 continuation lines (147-150); confirmed. (2) N5.5 (ASM ~line 154) still defines mu = min(k0 Om - Y0, ...) and uses ||D^-1|| through it. The N5.3 rewrite alone leaves N5.5 inconsistent until N5.5 is rewritten in product form. (3) Table inputs are not orbit sups; all numbers are INDICATIVE. (4) DtN transfer is still PLAUSIBLE.
- No MORNING_RUNS entry was added by this item; nothing to approve. Standing direction (hand over computation only when absolutely sure, with referee agreement, that the small run closes a specific gap) re-affirmed.

## mid-dxi-tail (mid_dxi_) -- MID_DXI_TAIL.md -- awaiting referee
Pure math. Runs: mid_dxi_check2.py (sympy identities, <5 s, all true) and mid_dxi_check.py (indicative multiplier norms). No MORNING_RUNS entry.
- PROVED D0: with the MID_TBM Y weight v_j = ρ^j and g_n = (1+n)², d_ξ = ∞, because D² gains only n in ℓ¹(C^(2)). Fix: interior Y weight ρ^j(j+2). FLAG for MID_TBM §0 and MID_TB_THETA.
- PROVED D1: cleared P-rows plus uncleared Q-rows form an equivalent system, since the P-Galerkin matrix of Th³ > 0 is positive definite. The uncleared rows have ξξ coefficient exactly 1 or −ν.
- PROVED D2: d_ξ ≤ d̂ max(1, 1/ν)/(1−q), with d̂ = ρ²(L/2)²(N+2)²/(2(N+1)²), s₁ ≤ (2/L)(ρ⁻¹+ρ⁻³)/(N+2), s₀ = O(N⁻²), and multiplier bound μ ≤ Σ‖f̂_k‖σ^k.
- ESTIMATED D3: q ≈ 6e3/N (outer Péclet R/ν) + 1e7/N² (wake-map anisotropy). The Neumann route fails at N ~ 50 by about 100×. d_ξ is NOT established. Needs a non-perturbative principal part (energy/coercive plus transfer, or a design change).
Standing user direction, relayed to all 15: hand over computation only when absolutely sure, with referee agreement, that the small computation will close the gap.

## mid-phase-VV (mid_phasevv_) -- MID_PHASE_VV.md -- awaiting referee
- PROVED Prop 1: without a border, delta_V >= ||P_V dsU||/(||d_sF(xbar)||_{H'} + ||D_VT|| ||P_T dsU||), which goes to infinity as the residual goes to 0. At an exact orbit q<1 is impossible.
- PROVED bordered block M_B = [[M_VV, b_V],[l_V, 0]], with b = d_sUbar and phase row l = a(phi,.), phi in V:
  - eta is unchanged (l_T = 0);
  - gamma^ <= sqrt(gamma^2 + beta_b^2/w_Om^2), where beta_b <= sqrt(nu eps_W) Phi_b and b_Q = 0 exactly;
  - Theorem B: q_B = delta_B eta gamma^ < 1 gives D_B invertible;
  - Fredholm index 0 in the H setting, given (H_W).
- PROVED Theorem U: delta_B <= beta*/(1 - beta* p), where beta* = ||D_B^-1|| is the continuum value and does not depend on the residual. q_B < 1 is guaranteed if beta* eta gamma^ < 1/2.
- Design rule: eps_W <= 1/(8 beta* Phi* Phihat), i.e. Lambda >= 8 beta* Phi* Phihat and n0^2 >= 4 + 8 beta beta* Phi* Phihat. The (R1) Q-cross term is controlled by k0.
- FINDING: a point-evaluation phase row (spec_orbit phiref) is not bounded on H. Use a(phi,.).
- INDICATIVE: Lambda ~ 7e2 and n0 ~ 1e2-2e2. RISK: the d_t part of Phi_V may be O(1e2-1e3) if the weight decays.
- Toy check only: mid_phasevv_check.py, under 1 s. No MORNING_RUNS entry. Standing user direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-ty-transfer (mid_tt_) -- MID_TY_TRANSFER.md -- awaiting referee
- PROVED: Ỹ → ℓ¹_ρ(P rows) is bounded on the finite row span, via the physical row functionals Φ_nm.
  - E_P1 ≤ (√3/2π)·5πR²(1+R)^{-3/2}·Σ_n ρ_x^n p_n^{-1/2}·Σ_m ρ_φ^{|m|}. Values: 8.96e3 (R = 100, N = 40, M = 30) and 3.24e3 (R = 25, N = 32, M = 24).
  - E_P2 (k = 0, div part) ≤ ‖Ŵ^{-2}‖_{L²}·S_∇ = 1.78e4 (R = 100, N = 40, M = 30).
- PROVED: Ỹ1 → L²(Q) gives E_Q = ‖Ŵ^{-3}‖_{L²(D_R)} = 1.515 (R = 100) when the tail is taken in ORIGINAL rows. The cleared-row tail costs ‖σŴ^{-3}‖ ≈ 5.4e3 (quadrature), so recommend the original rows.
- PROVED (reuse): E_ts into Ỹ is ∞. ℬ must land in ℓ¹_ρ(P) (b̂), and Ỹ enters only at the entry to Ã. That gives ‖Ã‖_{Ỹ→X} ≤ ‖Schur inv‖·max(E_P, E_Q).
- OPEN:
  - the Ỹ2 mass-profile definition;
  - the Ỹ3 ψ graph rows;
  - W_Q → X sup (not this item).
  - The E_P sizes are large (the ℓ¹ penalty ~(2M+1)ln N). Recommend applying the finite P-block to exact row functionals, so that E_P is used only in Z₂.
- Run: mid_tt_check.py (<1 s, closed form). No MORNING_RUNS entry. Directive to all 15 acknowledged: hand over computation only when absolutely sure, with the referee's agreement, that a small computation closes the gap. None does here.

## mid-ext-pm1 — ACCEPTED_WITH_CAVEATS (referee)
Verified by hand/seconds-check:
- Lemma 3.1: |z| >= cos(phi)Re z + sin(phi)|Im z| with tan(phi)=1+tau_k gives cos(phi)*N_k^2; delta_k=sqrt(1+(1+tau_k)^2). Correct.
- Lemma 3.2: both integrations by parts correct (div w=0, zero trace); log-Hardy checked: with s=ln(r/R), int|w|^2/(r ln)^2 r dr = int|w|^2/s^2 ds <= 4 int|w_s|^2 ds = 4 int|w_r|^2 r dr. Correct per angle. Dual-norm constants u_R(1/sqrt(nu|k|Omega)+1/sqrt(nu|l|Omega)) etc. follow.
- Thm 2.1 k=0 weighting rho^{-|j|}, 1/|j| on d-term, max over j: correct given MID_EXTERIOR seminorm definitions (W^2 >= 1+R since 1+r-x1 >= 1).
- Indicative numbers reproduced: sqrt(nu Omega)=0.1237, delta_1=1.577, k=+-1 row 4.05, q~6.4, threshold u_R~0.029. Schur test stated correctly (geometric mean of row/col maxima).
Caveats / errors:
1. NORM MISMATCH (main): Thm 3.3 gives invertibility of E^(1) in energy spaces H^1_0 (N_k norms), but Prop. D' needs b1=||A1||_{Y->X} in weighted-sup NK norms. No transfer lemma (energy -> W-weighted sup for the coupled exterior DtN) is given. Invertibility in H^1 does not by itself give b1.
2. Thm 3.3 is conditional on delta_0 (open); negative conclusion (q>1 at R=25, R*~180) is INDICATIVE only (old FD u_R, h_R neglected, sigma_R guessed). h_R neglect is not conservative: q only grows.
3. S^psi, S^nabla for |j|>=2 unestimated, so "|j|>=2 perturbative at R=25" is not established.
MORNING_RUNS: item added no entries; nothing to approve. Per user direction, computation is handed over only when certain to close a gap with referee agreement; none qualifies here.

## mid-ty-basis (mid_tb_) -- MID_TB_BASIS.md -- awaiting referee
- PROVED: basis-sup lemma. |e^{ikτ} T_n(x(ξ)) e^{imφ}| ≤ 1. (ξ,φ) → (r,θ) is a bijection onto the annulus (∂_φθ = Th ≥ δ > 0), so sup|g_k| ≤ ‖g_k‖_{ℓ¹_ρ} (ρ ≥ 1). This closes caveat (i) of mid-trunc-yweight, with two CAVEATS:
  - (1) C^(2) storage has sup C2_n = C(n+3,3), so weight by it or convert to T first.
  - (2) Non-polynomial factors (a(ξ), e^{2ξ}, 1/Th) need Chebyshev + error-ball enclosure or cell interval arithmetic. Interpolant coefficients alone are not rigorous.
- PROVED (sympy, 3 s, mid_tb_basis_check.py): [D_ξ, D_θ] = 0, and r²F₀ = D_ξH_ξ + D_θH_θ with H_ξ = ⟨νD_ξω − ωD_θψ⟩, H_θ = ⟨νD_θω + ωD_ξψ⟩. So G = r⁻¹(H_ξ, H_θ) and |G| = |H|/r. Mass = ∮_L H_ξ dθ − ∮_0 H_ξ dθ. The (ξ,φ) chart form is given. The recipe builds G from x̄ (unscaled F₀), never from g̃₀. This closes caveat (ii).
- No MORNING_RUNS entry. Standing user direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation will close out the gap.

## mid-ms-fix-S-norm (mid_msfix_) -- mid_msfix_SNORM.md -- awaiting referee
- This entry corrects MID_MIXED_SCALING §3(d), in response to referee caveats 1-3. PROVED:
  - ||S|| <= max(||PMP|| + ||PMQ||, 1);
  - ||PMQ|| <= iota_phi + iota_xi (it is max(...) if Y_Q is column-l1);
  - iota_phi <= Σ_{j=1..3} C_j(beta) rho^-j;
  - iota_xi <= T_0 + 2 Σ_j T_j(beta) rho^j.
- The xi-dependence of a is handled through a = 1 - b and beta = ||b||_xi, with constants removed via P_x const Q_x = 0.
- Numbers (rho = 1, beta = 1/4 exact in Chebyshev-l1 at rho_x = 1):
  - ||PMP|| <= 11.39;
  - iota_phi <= 4.02;
  - iota_xi <= 3.39;
  - ||S|| <= 18.80 (15.41 if column-l1).
  The old value "8" is withdrawn. The change affects Z2 only.
- The "residual fully cleared" wording is dropped. The Q F(xbar) term now includes the phi band (+3) and the xi band (+n_c).
- MISSING:
  - beta in the C^(2) basis, and for rho_x > 1;
  - ratification of the r^2 convention (without it, ||S|| = O(R^2)).
- No MORNING_RUNS entry. Directive relayed (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.

## mid-r2-omega-row (mid_r2_) -- MID_R2_OMEGA_ROW.md, mid_r2_CONVENTION_NOTE.md -- awaiting referee
- PROVED: the pairing identity <h,psi>_dx = <r^2 h, psi>_{dxi dtheta}. The tail operators of MID_LEMMA1_v2/MID_L1H, MID_COERCIVE (Lemma C/C', N5.4) and Thm J are variational, so D^b = R D is the same map T -> T'. So d and all tail constants (mu, Y0, Y0^T, tau_T, tau_Q, C_f) are UNCHANGED, with factor exactly 1, when the Q omega-row norm is the dual norm T'_b.
- PROVED: A^#, B^# are numerically identical (e^{2xi} moves from M into F). c^#, the Q-residual and Q-Lip are unchanged in T'_b. S is still invertible (m_- = delta^3). iota_xi loses the R^2 factor (Z2 only).
- PROVED: coordinate form (D2 rewritten): ||h^b||_{T'_b} <= Th_max^{1/2}||e^{xi}h^b||_{L2(dxi dphi)}/(n0 sqrt(n0^2-4)). An unweighted flat norm on Q omega rows has no finite exterior constant, so it must not be used. E_st is unchanged.
- The convention note has been drafted for FORWARD/ASSEMBLY ratification (it needs a check of which row weight the code applies).
- Nothing was run. No MORNING_RUNS entry. Standing direction (all 15): computation is handed over only when we are absolutely sure, with referee agreement, that the small run closes the gap.

## mid-coupling-divform — ACCEPTED_WITH_CAVEATS
Referee check of mid_cdf_COUPLING.md, done pen-and-paper plus one 2x2 numeric identity check, a few seconds long.
- VERIFIED:
  - (D3) The traceless M' has |M'|_F = sqrt2|v||U|. I checked this numerically: the eigenvalues are v.U +/- |v||U|, so it holds in 2D.
  - (D4) ||D phi|| = ||grad phi||/sqrt2 for divergence-free phi in H^1_0, by integrating by parts.
  - So the constant-1 div-form bound is correct. It improves F5 and F6.
  - S1-S3 are correct: pressure and wall terms vanish, and d_t, A and B_0 are harmonic-diagonal.
  - S4 is correct as a logical reduction: the Lambda_k are built about U_0, so they are block-diagonal. The r>R defect is correctly assigned to Z.
  - S5 is correct: one-signed harmonic selection when k0>K, with the Schur sum over l=1..K.
  - C-L2 is correct. It uses P_Leray and Q as L2 contractions, and |(v.grad)U| <= |v||grad U|_F.
  - The decision-rule algebra C_s a < (C_f/m)(a+g) <=> g/a > r-1 is correct.
- ERRORS AND CAVEATS:
  1. The estimate "gamma/alpha ~ 2-6" is logically unsupported. It uses lower bounds on both gamma (via |omega|) and alpha, and two lower bounds cannot bound a ratio. The L2-route verdict stays ESTIMATED. It needs an upper bound on gamma, or rigorous values of both.
  2. There is a norm mismatch risk. C-L2 uses gamma||v||, and C-H' uses alpha||v||, and both need the L2 part of the finite-mode norm. On the 2D exterior there is no Poincare inequality. If N5.5 uses the homogeneous finite norm ||grad v||, the only available constants are the Hardy/rho versions 2alpha_rho and alpha+2gamma_rho. N5.5 must use the same finite-side norm as MID_NORMTRANSFER.
  3. alpha_rho < infinity is PLAUSIBLE only. The Oseen dipole decays like 1/r, so rho|U_l| ~ ln r grows in the non-wake directions unless the decay is faster. For l != 0 the time-periodic Oseen kernel decays exponentially (Re gamma_l > 0), so the claim is likely true, but it is unproved. This must be proved before the homogeneous H' route is used.
- MORNING_RUNS: this item added no entries, so there is nothing to approve.
- The user's rule is restated to all workers: hand over computation only when you are absolutely sure, with referee agreement, that a small run will close a specific gap.

## mid-htail-proof (mid_ht_) -- MID_HT_TAIL.md -- awaiting referee
- PROVED:
  - Lemma 2: the closed-form tail h_tail(w) <= 6A^3 q^{floor(w/3)+1}(1+q)^2/(1-q)^3, line by line. The constant 6 = 3 (index choice) x 2 (sign) is correct. Correction: q = beta*max(rho,1), because the stated "beta rho" is valid only for rho >= 1. The bound is uniform in xi by monotonicity in a.
  - Lemma 3 (sharp, EXACT): h_j = (A^3 beta^|j|/2)(j^2 + 3A|j| + C), with C = 2(1+4b^2+b^4)/(1-b^2)^2. This gives the tail in closed form: A^3(S2 + 3A S1 + C S0). It was obtained by a residue computation (sympy, mid_ht_exact.py), and it matches FFT to about 1e-13.
- w(R, tau) is given explicitly, as crude and sharp values at rho = 1:
  - R = 25: relative 1e-2 needs 54/22; relative 1e-10 needs 86 sharp;
  - R = 100: 75/31 and 123 sharp.
  The sharp values confirm MID_MIXED_SCALING's w ~ 30-60 / 100-150; the crude bound is about 2.5-3x worse. rho_phi must stay below 1/beta: 1.381 at R = 25, 1.254 at R = 100.
- Remaining: interval evaluation in the certificate code.
- No MORNING_RUNS entry. Directive (user, all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap; none is needed here.

## mid-nt-pnorm-ratify (MID_NTP.md) — awaiting referee
- VERIFIED from spec_core.pack / ASM_SCHUR: P-norm is ℓ¹_ρ on BOTH ψ and ω coefficients (sum norm). Theorem C (E4) applies as stated.
- PROVED Theorem C′: ‖∇ψ_k‖_{L²(D_R)} ≤ min(√(2π)I_R, C_P√(π(R²−1)))‖ω_k‖_{ℓ¹} + C_P‖g_k‖ under wall ψ=0, Λ≥0, Poisson defect g; 2.53e4 (R=100), 1.28e3 (R=25). ω-route wins at R=25, ψ-route at R=100.
- Open: link of Poisson defect g to the X graph norm; Λ ≥ 0 of implemented Lam.
- No MORNING_RUNS entry. Directive (user, all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap; none is needed here.

## mid-nt-hilbertP (mid_nth_) -- MID_NTH_HILBERTP.md -- awaiting referee
- PROVED: Gram-dual P data norm c^H Gamma^-1 c (Gamma = Gram of grad test functions on D_R) realises V'_P on the span with Bessel constant exactly 1 -> no N*M row-count factor. Diagonal weighted-l2 variant costs lambda_max(normalised Gram), size unknown (not banded in n).
- PROVED: b_hat_H <= sum_{1<=|j|<=K} (||ubar_j||_inf,D_R + 2 H^om_j), H^om_j = sup_{D_R} r ln r |ombar_j| (vorticity-flux form, log-Hardy; D_R only, no exterior decay, no extension constant).
- PROVED on D_R: c_hat_H <= 4 sum_j H^u_j (finite-interval Hardy) against X_P = ||grad u_p||_{D_R}; exterior continuation (eta_coup) MISSING.
- PROVED: a_H, g_B^H = ||R_K A^-1 L P_b||_2 <= sqrt(||.||_1 ||.||_inf): l1 only inside the finite LU; kappa_b = 1 for time-only split.
- theta_H <= g_B^H d_H [sum(||ubar_j|| + 2H^om_j)] [4 sum H^u_j + eta_coup]. Value UNDECIDED (needs xbar, LU, d_H). Risk: r ln r weight (<=460 at R=100). Fork vs MID_NOB g_B^(1) (sup-type X'); V-type Lip/Z2 not written.
- Nothing run. No MORNING_RUNS entry. Standing direction (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes out the gap.

## mid-nt-exterior-c (mid_ntx_) -- mid_ntx_EXTERIOR.md -- awaiting referee
- PROVED (Cut convention, T_R with Utilde=e1 on r>R): the exterior part of C is 0 exactly. The cross-cut r>R terms belong to eta_ext (Delta_R) and must be counted there once.
- PROVED Thm X (Keep convention, harmonic psi-DtN continuation, which is the implemented row):
  - ||u_p,k||_{L2(r>R)} <= sqrt(2pi) (delta_R(2-delta_R))^{-1/8} (sum|psi|)^{1/2} (sum|m||psi|)^{1/2}, from the exact energy 2pi sum|m||a_m|^2 plus the theta->phi change at r=R.
  - c_E <= 2 A_u^E rho_t^{-(k0-K)} C_E.
  - A_u^E <= A_u by the maximum principle (|grad harmonic| is subharmonic).
  - C_E = 20.0 (R=100,M=30), 16.4 (R=25,M=24). This is <0.4% of the interior 3.30N^2+11.6M.
- PROVED reduction for a vortical continuation: extra 2||r ln(r/R) omega_p||_{L2(r>R)} via log-Hardy. Its trace bound is MISSING (Kato gives only sup; the modal route has e^{R/2nu}).
- 1 s closed-form eval only. No MORNING_RUNS entry. Directive (user, all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.

## mid-dtn-transfer — ACCEPTED_WITH_CAVEATS (referee, re-dispatch; no change)
Re-dispatch of an item already refereed at line 325. The worker correctly did no new work. I confirmed that the line-325 verdict exists and that /root/cyl/prod/MID_DTN_TRANSFER.md is the file it covers. Nothing new to verify. The earlier verdict stands unchanged.
Caveat status: (iii) C3 is picked up by MID_LEMMA1_v3 (item mid-lemma1-c3-propagate, which sets l=R/2; the size is still INDICATIVE). (iv) Lambda_k and the lifting constant are picked up by MID_DTNB.md (mid-dtn-bound, awaiting referee). Not yet assigned: (i) the T3 converse for the full harmonic series, and (ii) a proof of the Galdi III.4 density result.
MORNING_RUNS: this item added no entries, so there is nothing to approve. Direction to all 15 workers, repeated: hand over a computation only when you are absolutely sure, with the referee's agreement, that the small run will close the gap. Otherwise keep working on it mathematically.

## mid-ext-debye-fix (mid_extdebye2_) -- mid_extdebye2_D2.md -- awaiting referee
- PROVED/RESTATED: Theorem D2 with Hankel order L=26 (>= m_max+3/2). This meets DLMF 10.40.10's l >= nu-1/2 for all orders n <= 25.
- VERIFIED (Arb ball arithmetic, mid_extdebye2_arb.py, 0.15 s): |rho3|/|beta| <= 1.2759e-6 and |rho3| <= 1.5949e-5 for m<=24, j=0..5. The Hankel part is <= 1.86e-34. The headline numbers are unchanged.
- No MORNING_RUNS entry.

## mid-n55-product-rewrite (mid_n55_) -- mid_n55_LEAF.md -- awaiting referee
- DRAFT leaf to paste over ASM_THEOREM lines 154-155. It removes mu=min(k0 Om-Y0,...), ||B||<=||grad xbar||_inf sqrt(N_fin), and the unnormed ||C||.
- PROVED (standard): 3-factor closure theta = ||A^-1 B||_{X_Q->X'} * ||D^-1||_{Y_Q->X_Q} * ||C||_{X'->Y_Q} < 1, with B_P=(a+gd)/(1-theta) and B_Q=d(1+c B_P). X_Q = ||grad u|| is the same in both forms, so g = g_B^(1) (MID_NOB) is common.
- L2 form: d_L2 = sqrt(Gs/nu) C_f/m + 1/(2 sqrt(nu Gs)). c_L2 <= sum_l (||Ubar_l||_inf beta_grad + ||W^-1 grad Ubar_l||_L2), where beta_grad = the reverse-Bernstein factor of span P (value MISSING).
- H^-1 form: d = K_grad; c' = 2 sum ||W^-1 Ubar_l||_L2 (div form). Caveat: the non-divergence Q-rows need their own ||.||_-1 bounds (MISSING).
- Choice rule: L2 wins iff c_L2/c' < K_grad/d_L2 = 14.0 (k0=36), 14.6 (k0=40), 15.4 (k0=48). INDICATIVE, closed-form eval <1 s. H^-1 is the expected winner (ESTIMATE).
- No MORNING_RUNS entry. Standing user direction, relayed to all 15: hand over computation only when absolutely sure, with referee agreement, that the small computation closes out the gap; otherwise leave it and keep working mathematically.

## mid-ext-debye-norm (mid_extdebyenorm_) -- mid_extdebyenorm_LEMMA.md -- awaiting referee
- PROVED N1: E_z = e^{z(cosθ−1)} has multiplier norm exactly 1 on A(S¹) (coefficients e^{−z}I_n(z) >= 0, sum 1), and also on sup and L². With an angular weight ρ_θ^{|n|} it costs e^{z(ρ_θ+1/ρ_θ−2)/2}, so the rows need ρ_θ = 1.
- PROVED N2, given the Arb-verified D2 (rhohat = 1.5949e-5, |m|<=24, |k|<=5). Norm of the Debye-remainder block in the Wiener X→Y norms:
  - α unknowns in ℓ¹_m: 1.59e-5;
  - ℓ²/L²: 1.59e-5;
  - ℓ^∞_m: 7.8e-4 (factor 49; avoid);
  - raw a_m with Λ*_m weights: 9.0e-7.
- F1 interface (I1–I4): unknowns α_{k,m} = e^z K_m(ζ_k) a_m; physical-angle matching rows with E_z applied via e^{−z}I_n(z); preferably exact Arb μ_m (the remainder then vanishes to interval width); ℓ¹_m on α.
- NOT covered: |k| > 5. OPEN: the |K_m(ζ)| lower bound needed for α → S_j.
- No MORNING_RUNS entry. Directive (user, all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap; none is needed here.

## mid-lemma1-inputs — ACCEPTED_WITH_CAVEATS (referee)
Verified: I re-ran the closed-form arithmetic in a few seconds. Y0=13.129, C_f=2.751, Y0_max(40)=13.925, ||D^-1||=1.267. Uniform inflation s=1.04 gives 1.93, s=1.042 gives 1.98 and s=1.05 gives 2.22, all matching the report. The condition Y0+C_f/2 <= k0*Om_lo is correct algebra on C_f/(k0 Om - Y0) <= 2, and the monotonicity claims are correct. Norms are consistent: this is the L2_T->L2_T bound of MID_LEMMA1_v2 (i), and G is the operator 2-norm, as the Step 3 bound |(v.grad)U| <= G|v| requires.
Caveat / correction: the "G_s,lo lower bound" requirement is unnecessary and should be dropped. The proof only uses <(v.grad)U,v> >= -G_s||v||^2, which holds for ANY upper bound Ĝ_s >= the true one-sided sup, with Ĝ_s > 0. The lemma therefore holds with Ĝ_s in BOTH Y0 and C_f, and the forward team needs to supply only upper bounds (a, G, Ĝ_s) and Om_lo. The uniform-inflation test already evaluates C_f at the inflated G_s, which is consistent with this correction.
Caveat: all numbers are INDICATIVE. The margin is thin (4% on a, G, G_s), so fallback k0 = 42..45 should be planned now. a is dominant (dY0/da = 8.41).
MORNING_RUNS: this item added no entry, and none is needed.

## mid-lemma1-c3-propagate — ACCEPTED_WITH_CAVEATS (referee)
Verified (tiny closed-form rechecks, seconds):
- C1 symbol γ_k=√(ξ₁²+2iλξ₁+ikΩ/ν), λ=1/(2ν): |γ₁/γ₀| at ξ₁=0.16 recomputed = 1.841 (claim ≈1.84). Crossover ξ₁≈kΩ follows from 2λξ₁=kΩ/ν. 1/(νΩ²)=171 OK.
- Prop 6b.1 algebra: perturbation L_U=L_{U_R}+P(B_U−B_{U_R}) rerun of Steps 1–5 is correct; the G_s^* = max{G_s', sup_{r≥R/2}|∇ū|} step is valid pointwise (−λ_min(S) ≤ |∇U|_op, and ∇U=∇ū there); fallback G_s'+δ_G correct. ℓ=R/2 coefficients 3/R, 6/R, 24/R² correct.
- Indicative table recomputed from the stated Oseen-Gaussian model: k₀ ≥ 49.8/44.5/41.2/39.0 for R=25/50/100/200 — matches. Penalty coefficient 8.41·1.4/√(2π·0.04)=23.5 OK.
Caveats / not verified:
- All numbers INDICATIVE (steady Oseen wake; vortex-street fluctuation omitted, would raise k₀). ū_A was taken ≈ sup_{r≥R/2}|ū| in the table.
- Y₀'=Y₀ requires wall-dominance of a,G,G_s over the annulus: an unenclosed hypothesis (tail_ input).
- Proposition is conditional on rigorous tail_ enclosures of Ψ_A, ū_A, sup|ū|, sup|∇ū| on r≥R/2.
- Uncut-U route cannot reach k₀≈35 for R≤100; the exact-U_R route still collides with MID_EXTERIOR (mean flow cannot be cut) — open.
MORNING_RUNS: no entries added by this item; nothing to approve.

## mid-t3-converse-infinite — ACCEPTED_WITH_CAVEATS (referee)
Read MID_T3C_CONVERSE.md in full, and MID_DTN_TRANSFER §4 (TP, (a), (b)).
Verified by hand, with a tiny check:
- Hestenes a=(6,-8,3): Σa_j(-j)^m = 1,1,1 for m=0,1,2 (python). OK.
- Lemma 1 chain: Re a = νX², |Im a| ≥ |k|ΩY² − XY, XY ≤ νX²/2 + Y²/(2ν). Young with ε=|k|Ω/2 gives E(z) ≤ 16α²/(|k|Ω) + 16νβ². With α² ≤ 2k²Ω²‖G‖² + 2‖∇G‖² and 1/(|k|Ω) ≤ ν this is ≤ 32|k|Ω‖G‖² + 48ν‖∇G‖². Then E(w) ≤ 2E(z) + 2E(G) gives 66 and 98. OK. Threshold 1/(νΩ) = 65.36, so |k| ≥ 66. OK.
- Far-field constant 4L² + 2L/ν = 36 + 150 = 186 with L = 3 (the maximum slope of smoothstep over a width of 1/2 is 1.5·2 = 3). OK.
- Corollary: |k|Ω‖v‖²_{H¹} ≤ ½(k²Ω²‖v‖² + ‖v‖²_{H²}), so the constant 98 ≤ 100 holds. Trace exponents in §3 check out.
- Lemma 2: zero flux (from v = 0 on the wall and div v = 0) makes ψ single-valued. K_E is k-independent because the reflection is a fixed operator in space. OK.
Caveats (not errors):
1. The theorem genuinely rests on R1 (interior Stokes H², cited) and on the MDT §4(b) weak-gluing identity. The DtN condition in (TP) is what supplies the traction match across Γ_R, so §4(b) is legitimate.
2. K_E, C_T and C_S are existence-only. That is fine for uniqueness, which needs no numbers, but the "quantitative bound" is not numerical.
3. The §3 Lions–Magenes converse and the H^{3/4} characterization are not used in the proof, because Lemma 2 lifts from v directly. They are informational and CITED only.
4. §4(b) sums over k: Σ‖F_k‖² < ∞ requires B_R Ev ∈ L²L², with harmonic coupling through the periodic base flow. This is fine given the bounded coefficients a and G of MDT, but it is implicit in the write-up.
No norm mismatch found between Lemma 1 (exterior energy), Lemma 2 (D_R H¹/L²) and X_Q^R.
MDT §4 remark 3 ("general class OPEN") may now be read as CLOSED for the class X_Q^R. The energy class remains OPEN and is not needed.
MORNING_RUNS: this item added no entries, so there was nothing to approve or reject.
User direction relayed to all 15 workers: hand over a computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-coupling-holder — ACCEPTED_WITH_CAVEATS (referee)
Checked by hand from /root/cyl/prod/mid_cplh_COUPLING.md; no computation needed or run. There are no MORNING_RUNS entries to review, and I approved none.
VERIFIED:
- The divergence form is right: U.grad w = div(U w), because div U = 0. The wall flux vanishes because U = v = 0 on r = 1.
- ||curl v|| = ||grad v|| holds for H^1_0 div-free fields.
- The (H1) and (H2a) pairings are correct.
- Ladyzhenskaya via the zero extension is correct. Kato gives |grad|v|| <= |grad v|. The constant 2 is valid and conservative; the sharp constant is smaller.
- The sum over harmonics is correct: sum_m ||v_m||_4^2 <= sqrt2 ||v|| ||grad v||, by Cauchy-Schwarz.
- The Cauchy-Schwarz step over l that gives A_j ||grad v|| + B_j ||v|| is correct, because the m = k-l are distinct.
- The Hardy weight is fine: 1+ln r >= ln r, so it follows from the log-Hardy inequality (F4).
- I1 is closed for tested rows. The 19.6 extension constant is not needed.
ERRORS / CAVEATS:
E1 (sign, harmless): sec. 1 says "l has the sign of k". The sign is actually opposite. For 0 < k < k0, the condition |k-l| >= k0 forces k-l >= k0, so l <= -k0 + k < 0. The bound is unaffected because |U_{-l}| = |U_l| (U_{-l} = conj U_l). Correct the text.
E2 (scope): only the linear term is bounded. The quadratic tail-tail term P[v.grad omega_h] and the Q->P contributions from the phase/period unknown are not in K_P. They must be listed separately in ASM_THEOREM, and they have the same form, with v in place of U.
E3 (minor): the X-norm remark ||grad v|| <= ||v||_X/sqrt2 assumes ||v||_X^2 = ||Av||^2 + ||v||^2. State this explicitly against MID_LEMMA1_v3.
E4 (open): collocation P rows are not covered. The a_jl and b_jl values are still missing. For phi_j that are not compactly supported, a_jl needs U_l in the far field, and U_l decays only like r^{-1/2} in the wake.
new_items: the conversion lemma from collocation rows to tested rows, the quadratic P-coupling term, and a far-field bound on a_jl.

## mid-dtn-bound — ACCEPTED_WITH_CAVEATS (referee)
Rechecked by hand or by a sympy check of a few seconds:
- Lemma 1 (alpha_k = min(1,nu kappa)/4, M_k = 1+(nu kappa)^{-1/2}): each step verified. The step (d_1 z,z) purely imaginary with modulus <= XY holds for z in H^1_0.
- Thm A: upper bound and lower bound verified. In the lower bound, the boundary term Re(d_1 w,w) is correctly bounded by 1/2||g||^2_Gamma.
- K_k table: recomputed k=1 (2.16e4), k=35 (44.2) and k=66 (nu kappa = 1.0098, K <= 18). All correct.
- Thm B: sympy confirms I0 = 52/3465, I1 = 8/35, I2 = 192/35, and q(0)=0, q'(0)=1, q=q'=q''=0 at s=1. C_eta = I2+7I1+7I0 = 24916/3465, correct.
  - Polar Hessian bound checked. kappa*ell <= nu*rho holds because rho >= sqrt(kappa/nu).
  - The potential part is exact.
  - The layer coefficient 32pi is conservative: the algebra gives 16pi. This is harmless.
  - The corollary comparison of weights, and C_k, are verified.
- Lower companion and Thm C: verified. The lower bound is alpha_k kappa R^2/2 - R/4, which grows linearly in |k|.
ERROR (minor, fixable): the unweighted lifting constant (2R^2+8+16C_eta)^{1/2} is not proved as stated when R > 1. The project has R = 25 or 100.
  - With kappa = nu = 1, the L^2 layer term 4pi R ell (I1+I0) is absorbed into rho' = max(1,|m|)/R only if ell <= rho', that is R^2 <= max(1,|m|)^2. This fails for |m| < R.
  - Fix: bound that term by ell <= R. This adds 16pi R^2 (I1+I0) |g_m|^2 per mode, so the constant becomes roughly (2R^2 + 8 + 16C_eta + 8R^2(I1+I0))^{1/2}. The weighted C_k is unaffected, because there rho_m >= sqrt(kappa/nu) is exactly what is needed.
Still CITED: Galdi III.4 closure, inherited from MDT.
Still OPEN: k=0, and a sharp small-k constant (K_k ~ 4(nu kappa)^{-2}).
MORNING_RUNS: this item added no entries, so there was nothing to approve.
Downstream note: any NK tail constant must pair Lambda_k with tau_k (or E_k) traces. Fixed H^{±1/2} norms cost a factor |k|R^2 (Thm C).

## mid-prow-tested — ACCEPTED_WITH_CAVEATS (referee)
Verified (re-derived / tiny check): (1) Hoelder chains in sec 3: int|omega||U_l||grad phi| <= ||omega||_2 ||U_l grad phi||_2; int|v||Omega_l||grad phi| <= ||v||_4 ||Omega_l grad phi||_{4/3} <= 2^{1/4}||v||^{1/2}||grad v||^{1/2}||Omega_l||_4||grad phi||_2 (Ladyzhenskaya, zero extension, v=0 on wall) -- correct. (2) l=0 never couples P to Q -- correct, so U->e1 is irrelevant to K_P. (3) Weak form: F.n=0 on r=1 since u=0; density of C_c^inf(closure D) in Hdot^1 mod constants in 2D -- standard, correct. (4) Shen p_n=T_n-T_{n+2} vanishes at s=+-1 (sympy, n=3); 2D Dirichlet integral conformally invariant in (ln r, theta) -- correct. (5) No MORNING_RUNS entry added; none to review. Correctly withheld (no rigorous orbit enclosure, no fixed w_j).
Caveats / errors: (a) Sec 0 counterexample is sloppy (a |ln|x||^{1/3} singularity placed in omega "in H^1" conflates omega and v); the conclusion (point evaluation not continuous on H^{-1}, hence no collocation K_P) is nonetheless true. (b) The l-sum uses Cauchy-Schwarz Sum_l ||U_l|| ||omega_{k-l}|| <= (Sum||U_l||^2)^{1/2}(Sum_l||omega_{k-l}||^2)^{1/2} and then Sum_l||omega_{k-l}||^2 <= ||grad v||^2: this needs the time-Parseval normalisation of X_Q (MID_LEMMA1_v3) to match; not written out -- must be stated. (c) Omega_l in L4 far-field is ESTIMATED only; irrelevant if the compact family of sec 4 is used (recommended). (d) Sec 1 wall term nu int d_n omega_k phi_j lives in P but must be included by the forward P certificate unless phi_j=0 on r=1 (sec 4 family satisfies this; use it).
Status: I2 closed mathematically CONDITIONAL on forward P certificate being restated in tested-row norm. Standing direction repeated to all 15: hand over a computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-nondiv-hm1 (mid_ndh_) -- mid_ndh_NONDIV.md -- awaiting referee
- PROVED (census, under H1: xbar harmonics <= K < k0; H2: linear rows t-independent; H3: Lambda_k about U_0): the Q x P blocks of the Poisson, no-slip, wall-vorticity, linear pressure-trace, DtN, phase, Omega-column and D-column rows are all exactly 0. Only the transport row remains.
- PROVED T1: implemented vorticity rows measured with clamped tests chi (chi = d_n chi = 0 on Gamma) have norm ||.||_* equal to the velocity ||.||_{-1}. Via curl[(U.grad)v+(v.grad)U] = (U.grad)w_v+(v.grad)w_U (sympy), ||Cp||_* <= sum_{l>=1} |||U_l||u_p||| with constant 1. Pressure and wall traces contribute 0, and p needs no wall condition.
- The Poisson-defect terms are removed exactly by a unit block-triangular row operation, or bounded by Hardy on D_R: 2||rho U_l||_inf ||e_p|| and 2||rho ebar_l||_inf ||u_p||.
- CORRECTION to mid_cdf (D6): the wall flux (u_p.n)Omt is not 0 for general p in X_P. Its mean mode is unbounded on scalar Hdot^1(D). D6 needs a wall-consistent basis or the T1 norm.
- PROVED Lemma TR (needed only if H3 is dropped): trace on C_R with wall-vanishing tests has weights e_0 = 1/ln R and e_m = |m|(1+coth(|m| ln R)); energies checked by sympy.
- VERDICT: no row forces the L2 form in N5.5, provided H1-H3 hold and no pressure-Poisson Neumann rows are used. Listed failure modes F1-F4.
- Only mid_ndh_check.py was run (sympy, seconds). No MORNING_RUNS entry. Directive (user, all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap. None is needed here.

## mid-fixs-upstream — ACCEPTED_WITH_CAVEATS (referee, pure math, nothing run)
File: mid_fixs2_upstream.md (mid_fixs_wall.md untouched). MORNING_RUNS: no entries added by this item; nothing to approve.
Verified by referee (by hand):
- Gap diagnosis correct: old (B) used R+x1 >= R, valid only for x1>=0.
- (B-): y1 = |y|+1-s_y > R/2 - (1+2R)/64 > R/3 for R>=4 (even the cruder R/2 - R/32 works). |x-y| >= y1-x1 > R/3. Shell area <= C R^{3/2} sigma^{1/2} (parabolic strip |y2| <~ sqrt(R sigma), length ~R) holds for all sigma. Sum 3R^{1/2} Sum 2^{-j}: geometric, no log. R^{1/2} <= sqrt2 R s_x^{-1/2} since s_x <= 1+2R <= 9R/4. Correct.
- (I),(II),(A) do not use sign of x1: checked against mid_fixs_wall.md lines 51-55. OK.
- Identity |x-y*|^2-|x-y|^2 = 4 x2 y2: correct. Far-part integral constant (2/pi) Int M/r and Int_1^inf 4 r^{-3/2} = 8: correct.
Caveat (minor rigor slip, fix is one line): the far bound |L| <= 2|x2|y2/|x-y|^2 via log(1+t) <= t is valid only for t>=0 (x2>0). For x2<0, t in (-1,0) and |log(1+t)| can exceed |t|. Fix: |L| = (1/2)|log(|x-y*|^2/|x-y|^2)| <= 2|x2|y2/min(|x-y|,|x-y*|)^2, and for |y|>2|x| both distances >= |y|/2, so the stated 8|x|y2/|y|^2 bound survives. Alternatively use oddness L(x*,y)=-L(x,y) and prove only x2>=0.
Not verified / estimated: C_area, C_BS numeric values (finite only). Parts (b)-(d) of P3 are standard potential theory, sketched, accepted.
Norm consistency: target (R s_x)^{-1/2} = W^{-1} matches F3; M(r) as in line 47. No mismatch found.
Still OPEN (unchanged): whether forward A_N maps into X0.

## mid-cbs-k0 — ACCEPTED (referee)
- Re-ran the sympy check myself (under 1 s): f_p solves f''+f'/r-f/r^2=-c/(1+r) exactly (residual 0), f_p(1)=0, and lim f_p'/log r = -sqrt2/4 = -c/2. VERIFIED.
- Hand checks: W<=sqrt2(1+r) (N1(a)) gives sup W|omega|<=1 ✓. omega is odd in theta, so it is in Fix(S) ✓. |grad omega|=O(r^-2) and W^2<=2(1+r)^2 give b_0<inf ✓. As an independent check of the asymptotics, the ansatz f=A r log r gives 2A/r=-c/r, so A=-c/2 ✓. alpha*r+beta/r adds only the constant alpha to f', which cannot cancel log r ✓. The step |f'|<=(1/pi)∫|d_r psi||sin| <= (4/pi) sup|grad psi| is valid; the file's "2" is a looser but correct constant ✓. The divergence holds for every C^1 solution, with no condition at infinity. This is a genuine counterexample.
- Norm consistency: the d_0 = sup W|omega_0| weight matches MID_NORMS line 9 ✓. The conclusion (carry a_0 in X, bound it via the k=0 inverse N5.7) agrees with N3 and ASM §9.1.
- Minor: the file writes the constant as ">= |f'(r)|/..." (elided). This is cosmetic; the constant 4/pi works.
- This closes the k=0/W^1 open flag in mid-fixs-wall.
- MORNING_RUNS: no entries were added by this item, so there is nothing to approve. The direction to all 15 was respected.

## mid-anwall — ACCEPTED_WITH_CAVEATS (referee)
- VERIFIED (I re-read the code myself): omann.py L153-154, the i==0 branch is the unit row `A(P(0,j),P(0,j),1.0)` and does not depend on U/Om0/lam_e, so it cancels in Adv(x_m). ccert.py L98-103: the X norm is a diagonally weighted sup (SX = 1/r on ψ; on ω it is W for k=0 and W² for k≠0). So ‖Π‖=1 holds and Route 1 (C_eta = 0) is valid. I recomputed C_eta(L=10, M=π/√6) = 2.3537 by hand and it matches.
- Minor error: section C says the ω weight is "W²" for all k, but for k=0 the code uses W. This does not affect the argument.
- Gap (small, and mathematical): Route 1 bounds Z/Y/Lip for A'=ΠA, but NK also needs A' to be injective, or some other argument that A'F(x*)=0 ⇒ F(x*)=0. ΠA has a kernel on wall-supported vectors, so this is not automatic. Sketch of a fix: if ΠAF=0 then v:=AF is wall-supported, and F=(J+E)v. For x*∈X₀, F's wall rows are ψ_wall=0, which gives v_w = −(Ev)_w. That forces v=0 once ‖E restricted to the wall block‖<1, which follows from the certified |E| ≤ g|L||U| bound. This needs to be written down explicitly.
- The route-2 figure 3.354 is only relevant if the NK norm is the a_k norm. The ccert norm is nodal, so route 1 is the default.
- No MORNING_RUNS entries were added, and I approve none. Standing direction repeated to all 15 workers: propose a computation only if you are absolutely sure, with the referee's agreement, that the small run closes the gap; otherwise keep attacking the gap mathematically.

## mid-coerx-norm-glue — REJECTED (referee; §1(a)-(c) and §2 salvageable, Lemma G and §1(d) not)
Files read: mid_glue_NORMS.md, mid_coerx_EXTERIOR.md §1. Nothing run. No MORNING_RUNS entry by this item, so nothing to approve.
- VERIFIED: §1(a) Ḣ⁻¹ ↪ H⁻¹ injective, norm ≤ 1 (V dense in its ‖∇·‖ completion). §1(b) 𝒟_k is not Ḣ¹→Ḣ⁻¹ in 2D exterior (ikΩv needs L²); the restatement (1.2′) is the right reading. §1(c) Re b(v,v)=0 by density with U₀ ∈ L^∞ is correct.
- VERIFIED by reading: §2 consumer (ROUTE_B_RESIDUAL:205-206, ASM §2.2) uses inhomogeneous κ‖Qv‖_{H¹} and ‖𝒟⁻¹‖_{H⁻¹→H¹}; so conversion is indeed needed.
- ERROR (fatal to Lemma G, §1(d), and inherited from mid_coerx (1.1)-(1.3)): "Im z = kΩ‖v‖²" is false for complex v. With 𝒟_k = ikΩ − νΔ + (U₀·∇) + (·∇)U₀ + ∇p:
  (i) b(v,v)=∫(U₀·∇)v·v̄ is PURELY IMAGINARY but NOT zero — mid_coerx line 23 itself says so, then drops it from Im z. |Im b| ≤ ‖U₀‖_∞ ‖∇v‖‖v‖.
  (ii) ∫ v̄·(∇U₀)v with ∇U₀ = S₀ + A₀ (A₀ antisymmetric, |A₀| = |ω₀|/2): for v = x+iy the A₀ part gives i·2∫x·A₀y ≠ 0; only S₀ contributes to Re. |Im| ≤ ½‖ω₀‖_∞‖v‖².
  So Im z = kΩs² + O(U∞ g s) + O(ω∞ s²/2), and the rotation argument does not give c* = νa/√(a²+(ν+G)²). Redoing it: Re(e^{-iθ}z) ≥ (ν cosθ − ε sinθ)g² + (sinθ(a − ω∞/2 − U∞²/(4ε)) − G cosθ)s² requires a > ω∞/2 + U∞²/(4ε) with ε < ν cotθ; with U∞ ≳ 1, ν = 0.04, a = 0.38 (k=1) this fails by an order of magnitude. The table (175.6, …) and the 1.015 ratio are therefore unsupported; X1 for small |k| is OPEN again.
- The weighted and X2 variants inherit the same error.
- Standing direction repeated to all 15: hand over a computation only when absolutely sure, with referee agreement, that a small run closes a specific gap; otherwise keep attacking mathematically.

## mid-k0-oseen-exterior — ACCEPTED_WITH_CAVEATS (partial; item NOT closed)
Referee checks (pure math, plus one sympy check of a few seconds; nothing added to MORNING_RUNS, so there was nothing to approve or reject):
- A1 Hardy-log: VERIFIED. Substituting t = ln r gives ∫|∂_r u|² r dr = ∫|g_t|² dt. The 1-D Hardy inequality with g(0)=0 (u=0 on r=1) then gives constant 4.
- A2 existence with ‖∇v‖ ≤ ‖f‖_{-1}/ν: VERIFIED. The invading-domains argument is standard, and ⟨∂1v,v⟩=0.
- A3 uniqueness: CITED (Galdi 2011, Ch. VII); the theorem number is unchecked. Caveat: this is a dependency and must be pinned to a theorem before ASM uses it.
- A4 ‖T0^{-1}‖ = 1/ν exactly: VERIFIED. ‖∂1v_ε‖_{-1} ≤ ‖v_ε‖_{L2} = ε‖φ‖, and ‖∇v_ε‖ is scale-invariant in 2-D. Consumers must budget 25 at ν=0.04.
- B1: VERIFIED, with a correction. sup r ln r|w| = ∞ even off the wake, because |w| ~ 1/r gives r ln r|w| ~ ln r. The obstruction is therefore worse than stated.
- B2 L³ log-divergence: VERIFIED by sympy. ∫e^{-3x2²/(4νx1)}dx2 = 2√(πνx1/3) = √(4πνx1/3), so the integrand scales like 1/x1 and the constant is as stated. The normalisation F = C_D holds for radius 1 (deficit flux = C_D·d/2 with d=2). F ≈ 1.4 remains INDICATIVE.
- B3: FORMAL ONLY, and there is a minor inconsistency. The tilt generator −x1∂2w is O(F/(√(4π)ν)) = O(1) and does NOT grow like a log. The log growth comes from integrating v2∂2w1 against a bounded v2. But a bounded, non-decaying v2 is not in D0, so B3 does not show unboundedness D0'→D0. Also, the mean lift at k=0 is 0 by symmetry, so the "tilt mode" is a candidate kernel direction, not an established one. It is correctly labelled a CONJECTURE.
- B4: INDICATIVE (the constant c is not computed). It is still a sound reason why the energy method fails.
Norm compatibility: D0 is the Ḣ¹ closure, which matches X1. The upper bound 1/ν holds for e1 only, and there is NO proven bound for U0.
Errors: none fatal. Two corrections: B1 (the obstruction is not wake-specific) and B3 (O(1) versus log). The item's headline "not closed" is honest.

## mid-divcert-beta2 — ACCEPTED_WITH_CAVEATS (referee)
Re-checked (few seconds of sympy/mpmath, nothing else run):
- (R2) f'' = k_n(n+2)T_{n+2}(xi)(1-xi^2)^{-1/2}: sympy gives a zero difference for n=0..4. VERIFIED.
- S = B(1/2,1/3)^{3/4} = 2.93727. VERIFIED. The f' bound (∫|sin|^{4/3} sin <= 2) and the f bound (sup|f| <= k_n from f(±1)=0 and ∫|f'|<=2k_n) were checked by hand. VERIFIED.
- Log-polar Hessian entries: a = psi_ss-psi_s, b = psi_sθ-psi_θ, c = psi_s+psi_θθ, then Frobenius <= |a|+√2|b|+|c|. The coefficient collection (2/L)(2+√2|m|) and (√2|m|+m^2) was re-derived. VERIFIED. The r^{-2/3} <= 1 step, the (πL)^{3/4} factor, h_n = π k_n/4 and A k_n = 4/(π^2 L) were all re-derived. VERIFIED.
- Ladyzhenskaya for vector fields (Minkowski on |v_i|^2, then Cauchy-Schwarz) gives ||v||_4 <= 2^{-1/4}||v||_{H^1}. VERIFIED. theta' = 2^{3/4} g_B^(2) C_ext d c' is ACCEPTED as the canonical form. The earlier "2^{1/4}" form is withdrawn; it was missing the tensor factor 2. The factor 2 inside c' stays separate.
ERROR FOUND: the R=100 numeric prefactor is wrong and NON-conservative. 4(πL)^{3/4}/(π^2 L) = 0.65285 at L = ln 100, not 0.2626, so the stated numbers underestimate by 2.49x. Corrected: h2 <= 0.6529[0.554(n+2) + 0.7302(2+1.414|m|) + 1.682(1.414|m|+m^2)]. The symbolic (B2) is unaffected.
Not verified / open: the general theta(phi) map; all numerical values (need xbar/LU); the m-borderline column absorption (ESTIMATED only).
MORNING_RUNS: this item made no entries, so there was nothing to approve. The referee also proposes no run.
Direction (user, for all 15 agents): hand over a computation only when you are absolutely sure, with the referee agreeing in MORNING_RUNS.md, that the small computation will close out the gap. Otherwise keep working mathematically.

## mid-coerx-cross-k-schur — ACCEPTED_WITH_CAVEATS (referee; abstract Schur theorem conditional only, constant corrected, c_k input invalid)
Files read: mid_schurk_CROSSK.md, mid_schurk_check.py (re-run, <2 s). No MORNING_RUNS entry by this item, so nothing to approve.
- VERIFIED: the real sympy identity |M|_F² = 2|U|²|v|² holds, and M is traceless. The integration by parts in (C1) is correct: the pairing is −∫(U⊗v+v⊗U):∇φ̄, symmetric, and ‖Dφ‖ = ‖∇φ‖/√2 for div-free φ ∈ V. The log-Hardy inequality (C2) with constant 4 is correct (s = ln r, 1-D Hardy, f(0)=0). The Schur-test algebra in §2(a)-(c) is consistent with ASM_SCHUR §1.
- ERROR 1 (constant, fixable): harmonics U_l and v_k are COMPLEX, and the identity is only proved for real vectors. Counterexample U = v = (1,i): |M|_F² = 16 but 2|U|²|v|² = 8 (checked numerically). The correct complex bound is |M|_F ≤ 2|U||v| (for M = [[a,b],[b,−a]] one has |a|,|b| ≤ |U||v|). So ‖C_l‖ ≤ 2√2 h_l, not 2h_l, and all thresholds tighten by √2 (q_≠ ≤ 2√2 c_1H_1, θ_k gets a factor 8 in place of 4). mid_cdf's constant needs the same re-check if it was used with complex fields.
- ERROR 2 (script labelling): the check prints 2*c*2*h = 4c_1h_1 under the label "2c1h1". With the corrected constant 2√2, the right quantity is 2√2 c_1 h_1, so the §3 R values are off by a factor √2 (R* only shifts slightly, ~2.6e3). They are indicative anyway.
- ERROR 3 (input invalidated): c_k = √(k²Ω²+(ν+G_s)²)/(νkΩ) comes from Lemma G of mid_glue, which this log REJECTED (the Im z error). For small |k|, X1 is OPEN. So c_1 ≈ 189 and every §3 number has no rigorous basis. Only the conditional structure survives: "if S_k is bounded by c_k and S_0 by δ_0, then …".
- Remark 2's weight-free γ bound (‖v‖ ≤ ‖v‖_{E_k}/√(|k|Ω), combined with (C1)) also needs the complex constant fix (factor √2).
- Net verdict: the theorem stays as a conditional lemma with the corrected constant. Its smallness conditions are not shown to hold, and the indicative numbers suggest they fail badly on the whole exterior. None of this closes a leaf.
- Standing direction repeated to all 15: hand over a computation only when absolutely sure, with referee agreement, that a small run closes a specific gap; otherwise keep attacking mathematically.

## mid-divcert-nob — ACCEPTED_WITH_CAVEATS (referee)
Checked: I read MID_NOB.md in full. I re-ran the Lemma 2.1 ratio s_n/h_n (numpy/scipy, under 1 s, 4e5-point grid). It matches all seven quoted values (0.8488, 0.4135, 0.1810, 0.1068, 0.0580, 0.0303, 0.0155), and all are below 4/pi. The item added no MORNING_RUNS entry, which is correct: every open number needs xbar. Standing rule restated: hand over a computation only when we are absolutely sure, with referee agreement, that the small run closes the gap. Otherwise keep working mathematically.
Verified (math):
- S1/S2. With the SUM norm ||x|| = a+c+d+e, we have a_h d_x + a_x d_h <= ||h|| ||x||, so the constant 1 for the symmetrized B is correct.
- S3 tested-row coupling and the Cauchy-Schwarz bound for beta^(1).
- Lemma 2.1: proof sketch plus numerics.
- S4 c' with a only; the vorticity alternative is also fine.
- S7 graph-term observation.
- The O(sqrt R) growth of ||W^-1||_{L2(D_R)}.
- The trap that the velocity form needs grad grad psi_i.
- S9 bootstrap. This is standard: the equation is in divergence form, the drift is bounded, and u.grad w = div(u w).
Caveats / errors:
1. NORM MISMATCH. §1 gets Lip constant 1 only because X' carries the SUM norm. §4 uses ||x|| = max(||Px||_{X'}, kappa||Qx||_t). Across the P/Q split the symmetrized-sum argument therefore gives a factor up to 2, plus kappa-dependent cross factors. Lip' on the full mixed space has not been assembled. The "factor 2 removed" claim holds only on the P block.
2. §2: "the |m| growth is compensated by the A^-1 columns" is asserted but not proved. Since the band is finite, g_B^(1) is still finite and computable, so this is harmless for rigor. Do not rely on it for uniformity.
3. The Lemma 2.1 proof relies on (R) and on the normalization psi = mu w C_n/h_n from MID_DIVCERT §1. I checked the ratio numerically, not the normalization. The claim I actually verified is s_n/h_n <= 4/pi.
4. (Q,Q)->tail still needs an explicit extension or Gagliardo-Nirenberg constant on D_R. This is MISSING, not proved.
5. l1 is an ESTIMATE and m1 is MISSING (carried over, as stated honestly).

## mid-divcert-n57 — ACCEPTED WITH CAVEATS (referee)
Checked by hand and arithmetic only. Nothing was run and nothing was added to MORNING_RUNS.md; I agree that no small computation closes this gap. The user's direction, repeated here for all 15 teams: hand over computation only when you are absolutely sure, with the referee agreeing, that a small computation will close the gap.

VERIFIED
- (z-i): 18.19·176 = 3201.4, so E_g ≤ 3.21e3 PROVED, but only for uncapped-W² data (N57B §1). E_m ≤ 8.06 is the ρ₀ = 1 value (7.05 for ρ₀ = 1/2); the ρ₀ must match EBLOCK's. EBLOCK line 32 still lists E_g as INDICATIVE ≈ 96 and should cite 3.21e3 PROVED.
- Lemma 3.1: I re-derived it from N57V §1. With M(p,q) = [[p,q],[q,−p]] and ΔΨ = Φ, we get ∂₂∂₂Ψ = Φ − ∂₁E − ν∂₁Φ. So Φ appears only in u₁, and only through g₂. CORRECT.
- Lemma 3.2: ν·C_Φ = 4.573·12.5/π/25 = 0.72780, and 0.7278·176 = 128.09. CORRECT.
- Lemma 4.1: from ω_j(−y₂) = −(−1)^j ω_j, the parities are ψ_j same as ω_j, u_{j,1} = ∂₂ψ_j with (−1)^j, and u_{j,2} with −(−1)^j. So g₁ = ω_{−j}u_{j,1} is odd and g₂ = ω_{−j}u_{j,2} is even. CORRECT, and the correction to N57V §3 (which says g₂ is odd) stands.
- §5 (a₀ from W⁻² data grows like √L even with m₂ = 0): I checked the scaling. W² ~ y₂² for √s ≪ |y₂| < s, and W(L,0) ~ √L. The claim is labeled heat-model/INDICATIVE, which is correct, and is accepted at that level only. It is not proved, because u^E could in principle cancel.

ERRORS / GAPS
1. Lemma 4.2 handles only y₁ > 0. Upstream (y₁ → −∞), M₂ → −∫_ℝ m₂. Unless the total flux ∫∫g₂ = 0 and m₂ has enough upstream decay, the gauge part ∇^⊥χ ~ |y₁|^{−1} is not O(W⁻²), because W² ~ y₁² upstream. The missing hypotheses must be stated, and the total-flux condition proved (for example from the Fix(S)/mass structure) or added to Y₀.
2. In Lemma 4.2, ∂₁χ contains the term m₂ℓ^{−1}η₀. This is bounded by C·G, not by μ₂, so the bound should read G′ ≤ (1 + C_η)G + C′μ₂. η₀ also needs decay faster than |y₂|^{−3} (compact support works), otherwise the strip bound W² ≲ 1 + |y₁| fails.
3. N5.7z(z-ii) remains unproved. The leaf is a correct design plus a negative result, not a closed leaf.

## mid-coern-crossterms — ACCEPTED WITH CAVEATS (annulus only)
Referee check (pure math; no computation run; no MORNING_RUNS entry was added by this item, so there was nothing to approve or reject). Standing direction repeated to all 15 agents: hand over a computation only when you are absolutely sure, and the referee agrees, that the small run closes a specific gap. Otherwise keep working on the gap mathematically.
Verified line by line:
- §1: ∂_t is skew over the period. Ū·∇ is skew (div Ū=0, v=0 on the boundary). ‖∇v‖² splits over the modes n by Parseval, with the clamped-ψ null Lagrangian coming from MID_COERCIVE. For the strain with complex v: v̄ᵀS̄v is real and at most s|v|², and v̄ᵀΩ̄v is purely imaginary. The sup over t is taken pointwise in physical time, so the time dependence of Ū is harmless. The only cross term is 2Re b_σ(v_lo,v_hi). OK.
- §2 Variant A: if σ̃ = σ̃(r), then b_σ is diagonal in (k,n). Generalized eigenvectors are both a- and b_σ-orthogonal, which gives b_σ(v_lo) ≤ (ν/Λ)‖∇v_lo‖². The Hardy step is the accepted MID_COERCIVE per-mode bound. μ = ν(1−max(b,1/Λ)). OK.
- §3 Variant B: b_σ(v) ≤ ν(√a x+√b y)² ≤ ν(a+b)(x²+y²), and x²+y² = ‖∇v‖² by a-orthogonality of P/Q. μ_B = ν(1−1/Λ−b). OK. Lax–Milgram on W for the compressed form does not need W to be invariant. OK.
Norms: a is ⟨∇·,∇·⟩_dx, which equals the accepted tail norm ‖ζ‖_{L²(dx)}. No mismatch.
Errors/caveats:
1. (Wording, §4) The reason given for rejecting the fallback is wrong. The low-mode space Ran P_{n0} is infinite-dimensional in r on the ANNULUS as well, not only on the exterior. Either way, the fallback needs a radial truncation or the pencil. The conclusion that the mixed W is the right choice still stands. However, "needed because of the exterior" is moot, because β=∞ there makes the mixed W vacuous as well.
2. The pencil's definition in ASM/N5.3 must be restated as posed on Ran P_{n0} (Variant B) or with radial σ̃ (Variant A). Until it is, the finite-block count and the choice of Λ are not tied to W.
3. Exterior: β=∞ is unchanged. ε_floor is unchanged. β has to come from the certified orbit. The β and n0 numbers are INDICATIVE.
Status: ACCEPTED for the annulus. The replacement N5.4 line of §4 is accepted, with §4's exterior sentence struck.

## mid-coern-exterior-far — ACCEPTED_WITH_CAVEATS
Referee checks (re-derived by hand, plus a few seconds of mpmath):
- (Z1) Phase-rotated test: ⟨O_k v, w⟩ = ∫ m·v̂·conj(m v̂/|m|) = ‖v‖²_Z, and ‖w‖_Z = ‖v‖_Z. VERIFIED. The multiplier is scalar, so div-free is kept; at k=0, m(-ξ) = conj m(ξ), so w is real.
- (Z2) ν^{-1/2} embeddings and the resulting M/ν. VERIFIED.
- (Z3) The Herbst constant 2^{-1/2}Γ(1/4)/Γ(3/4), squared, is 4.37688. VERIFIED by re-evaluation. Z3 is not used in §2–4, so it is informational only.
- (Z4) Sublevel area ≤ 4 s^{3/2} ν^{-1/2}, giving an L^{3,∞} bound of (4/√ν)^{1/3}; O'Neil gives L^{3,∞}·L² ⊂ L^{6/5,2}; Hausdorff–Young–Lorentz gives L^{6,2}. VERIFIED. S is not evaluated.
- §2 Hölder exponents: 1/2 + 1/3 + 1/6 = 1 and 1/6 + 2/3 + 1/6 = 1. Wake distribution functions: ‖w_wk‖_{3,∞} ~ Aν^{1/6} and ‖∇w_wk‖_{3/2,∞} ~ Aν^{-1/6}, both R-independent. VERIFIED.
- F_k: the bound |m_k| ≥ min(|k|Ω/2, νk²Ω²/4) VERIFIED. c₁ = 0.005625 and A = 0.987 (A/√ν = 4.94) re-evaluated; the leading term is ≈ 878/R, consistent with the stated 875/R. These stay INDICATIVE because C_D and Ω are not certified.
Errors and caveats:
1. Theorem F / F_k are WHOLE-PLANE statements, with w cut off to r > R. They are not estimates on the exterior domain {r > R} with an interface. Joining them to the annulus needs exactly the gluing that §4 shows fails at k=0 by the cutoff route. So at k=0 Theorem F is doubly non-closing: its hypothesis η < 1 is implausible (A/√ν ≈ 5), and it has no interface. At k≠0 the gluing commutator decays, so F_k plus a cutoff is legitimate, but with a poor constant (R ≳ 10³).
2. F_k leaves out the potential ∇w term c_k^{-1} C_p R^{-2}. It is harmless (higher order), but it must appear in the final bound.
3. §4 "NEGATIVE result, PROVED": only the Lorentz–Hölder UPPER BOUND grows like R^{1/3}. This does not prove the commutator is not small. Relabel it "this bound fails; sharpness PLAUSIBLE", in line with §3. The §3 obstruction is correctly labelled as holding for this bound only.
4. The η_wk smallness parameter is c_H·S·A·ν^{-1/3}(1 + S ν^{1/6}). "A/√ν" is its scaling heuristic, since S ∝ ν^{-1/6} by dimension. This is not an identity.
5. S, C_p and A are MISSING, so every numeric η is indicative.
MORNING_RUNS: this item added no PROPOSED entries, so there is nothing to approve. Standing direction to all 15 agents: hand over a computation only when absolutely sure, with referee agreement, that the small run will close a specific gap. Otherwise keep attacking the gap mathematically.
Status: ACCEPTED as mathematics for (Z1)–(Z4), for F_k at k≠0 (as whole-plane + cutoff with a decaying commutator), and for the k=0 reduction ("wake must enter the principal operator"). NOT accepted: any claim that the k=0 exterior is closed, and the word "PROVED" on §4's negativity.

## mid-coern-EtsEst — ACCEPTED_WITH_CAVEATS (referee)
Re-checked the headline claims:
- **§2 E₂:** the quadrature was re-run and gives 1.71818. The closed-form bound sqrt(2π/√3) = 1.90463 is correct, and the θ-integral identity was checked by hand. VERIFIED. Caveat: ‖∇v_k‖ = ‖ω_k‖ needs v_k ∈ V (no-slip, decay). A sup-weighted ω_k does not give that by itself; its Biot-Savart velocity must be shown to lie in V. That is currently ASSUMED in Lemma 2.1.
- **§1 conformal invariance, §3 E_ts = ∞ (scaling example), Lemma 4.1 log-Hardy:** checked by hand. Measure: |u|²/(r²ln²r)·r²dξdθ = |u|²ξ⁻², and the 1-D Hardy constant is 4. VERIFIED.
- **ERROR in Lemma 4.2 / Theorem 4.3 (A_h):** the "min(H_j, sup h²|∇ū_j|)" alternative applies only to the term ⟨(u·∇)ū_j, w⟩. The term ⟨(ū_j·∇)u, w⟩ always needs H_j. The correct form is |b_j| ≤ (2H_j + min(2H_j, 4S_j))‖∇u‖‖∇w‖, with S_j = sup h²|∇ū_j|. So A_h must be redefined as Σ_j (H_j + min(H_j, 2S_j))/2·… or simply Σ_j (2H_j + min(2H_j, 4S_j)), with 4A_h replaced by that sum. The structure of N5.5-H survives, but the constant as written is not proved.
- **Not verified / open, as the worker states:** the NK Z₂ in pure V fails; the X_P ⊕ V_Q route is not written; A_h is finite on the exterior only under an unproved decay input; a_H is unmeasured.
- **MORNING_RUNS:** this item added no entries, and none are needed. Directive to all teams restated: hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap. Otherwise keep working mathematically.

## mid-tb-mweight — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_tbm_check.py (~1 s): all four sympy checks print True (Th³D_θ² = Th∂²_φ − Th'∂_φ, Th³D_θ = Th²∂_φ, sup|m|/(1+m²)=1/2, weight ordering). Then re-derived §§1–5 by hand.
VERIFIED:
- §1–2: the redefined Λ̂/Λ̌/Λ^off (column factor (1+m'²)^{-1}, Y rows carry no graph factor) give a finite cleared-F-row bound ν_F Σ_j‖c_j‖_ρ s_j. Referee error 1 of MID_TRUNC_BDRY is resolved. Hypotheses (S) and ρ_x>1 are correctly added (errors 2 and 3).
- B1^h under (M): for n ≥ N+1, g_n ≥ (N+2)², n²/g_n < 1 and ρ_x^{-n} ≤ ρ_x^{-(N+1)}. The bound is correct as stated.
- B2^h: the ξ- and time-parts are zero by k-diagonality and (S). c_D^h = c_D since w_D = 1. Correct.
- b_band/c_band must use the same (w,v). Without the m'² column factor they grow like M². Correct.
- Finding 2 (the ω-columns need (1+|k|) to match the ρ^{|k|}|k| in ASM d): correct and necessary. The ikΩ entries then give ≤ Ω per column.
ERRORS / CAVEATS:
1. B1^h (A): the proof works only if Λ̂₁ (and Λ^off₁) are defined WITHOUT the column factor. With the factor, Y/(g_n+m'²) ≤ Y/(1+m'²) leaves an uncancelled n², so the displayed bound fails. "May be defined with or without" is therefore not acceptable. Fix: under (A), Λ̂₁ and Λ^off₁ are unweighted, and their finiteness for the G (Lam) row p=1 part must be proved separately. It is MISSING along with the other Lam constants.
2. §5.4 "(M) is incompatible with a uniform d, PROVED obstruction": this is a symbol-count heuristic, not a proof. The worker's own report says as much. Relabel it PLAUSIBLE. The adoption of (A) is ACCEPTED as the working choice, because (A) is the weaker norm and B1/B2/T1/T2 all hold in it. It is not accepted as a proven necessity.
3. §5.3 T2: "w ≥ n|m| covers mixed derivatives" uses the wrong measure. A Chebyshev ξ-derivative is not diagonal, and its sup bound needs n² (sup|T_n'| = n²). So a sup of ∂_ξ∂_φ u would need n²|m|, which (A) does NOT dominate. This is harmless only because J(ψ,ω) = ψ_ξω_φ − ψ_φω_ξ uses first derivatives of each factor (ω is an independent unknown). T2 must say "first derivatives only (sup|∂_ξ u| ≤ Σ n²|u_n|, sup|∂_φ u| ≤ Σ|m||u_m|)". Remove the claim that ∂_ξ∂_φ is needed and covered.
4. §5.5: the Ŵ weights and the e^{−ξ} Jacobian are not in w, so the transfer constants E_ts/E_st into ASM's X remain MISSING, as stated.
MORNING_RUNS: this item added no entries, so there is nothing to approve or reject. Standing direction to all 15 agents: hand over a computation (and leave it) only when absolutely sure, with referee agreement, that the small run will close a specific gap. Otherwise keep attacking the gap mathematically.
Status: ACCEPTED for §1–2, B1^h(M), B2^h, band consistency, and the (1+|k|) requirement. B1^h(A) is accepted once caveat 1's definition is fixed. §5.4 is downgraded to PLAUSIBLE, and T2 is to be restated per caveat 3.

## mid-tb-theta — ACCEPTED_WITH_CAVEATS (referee)
Checked (MID_TB_THETA.md):
- Retraction of the "harmless" sentence: correct and needed; theta<1 is the invertibility condition.
- R0: VERIFIED by hand. The column e_{knm'} with n>N meets row l in Lam0*T_n(+-1)+Lam1*(2/L)*T_n'(+-1), where |T_n'(+-1)|=n^2. Dividing by the weight (1+n)^2 gives a positive limit. This holds for the weighted column-sum (l1-type) operator norm used in B1(a). In another norm it would need re-deriving.
- T4'' and (H_bd): the proof is a one-line substitution. Correct.
- Corollary A: the logic is VERIFIED (each entry of the max is handled separately, and S<=1-mu-Theta_b-g*dc'*eta). N_* values re-computed: 25, 48, 50. They match, but remain illustrative.
- Corollary B: correct, and it is honestly labelled as an unverified numerical condition.
- Section 3 scaling: plausible and accepted as a structural remark. It depends on B2 (C_bdry has no P-BC rows or columns in d, c') and on how g_bd is defined as a column sum over BC columns. PLAUSIBLE, not re-derived line by line.
Caveats:
1. Corollary A is circular in rho_x, because K and S depend on d and c' at rho_x (A2). Its closing condition must use a fixed rho_x chosen first, with every constant recomputed at it. It must not be stated as "for rho_x large".
2. A2 says c' can grow by up to rho_x^{b_xi}. That is not bounded yet, so S>0 at rho_x>1 is unproved.
3. Referee caveat 3 (scalar rows supported in P) is still open. It is carried as a hypothesis.
MORNING_RUNS: the item proposed no entries, which is correct because no small run is certain to close this gap. Nothing to approve.

## mid-tb-scalar — ACCEPTED_WITH_CAVEATS
Referee re-ran mid_tbs_check.py (~1 s): I_nj identity OK for n,j<=8, and the sanity ratio is 0.1367.
Checked by hand:
- S1 (time support by harmonic orthogonality): correct. k0 >= max(2, K̄+1) closes referee error 3 of mid-trunc-bdry for the time direction.
- S2 (coefficient pairing gives 0 on Q): correct, trivially.
- S3(b) bound: correct. For j <= n/2, |I_nj| <= 2/((n/2)²−1) = 8/(n²−4). For j > n/2, |I_nj| <= 2. The Bernstein coefficient bound |a_j| <= 2H σ^{-j} is standard. The geometric sum is conservative.
- S3(c): valid only if the endpoint derivative uses the bound |T_n^{(p)}(±1)| = ∏_{i<p}(n²−i²)/(2i+1) <= n^{2p}. That bound holds.
Caveats (not errors):
1. S3 assumes the ξ-domain is a finite interval mapped affinely, and it uses an unweighted ds pairing. If the certificate pairs with the Chebyshev weight (1−s²)^{-1/2}, then I_nj changes to (π/2)δ, and the tail is then exactly 0 for n > N̄. The design choice must be recorded.
2. S3(c) holds only if 𝒟 is a pure wall trace. A pressure/force formula that involves a domain integral goes through S3(b) instead. 𝒟 is still unspecified in ASM.
3. S4 "adds 2ν_s to Z2" assumes q has unit diagonal coefficient weights. If the pairing carries Parseval/quadrature weights c_q, the constant is ν_s·max|c_q| times the Dℓ-difference constant 2. This is minor.
4. Hypothesis (S) of MID_TBM can now be discharged under definition (i). The caveat is removed once nk_/asm_ adopt coefficient pairings.
MORNING_RUNS: no entry was proposed, which is correct. Nothing to approve. The user's direction to all 15 is restated: hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-hw-full — ACCEPTED (referee)
- Re-ran mid_hwfull_numbers.py (<1 s): table values reproduce (k0 > 36–68; sqrt(1+lam^2) in 1.11–1.18). Extra row mu0=0.03, kW=0.002 (k0>36–40) is printed by the script but left out of the table. Harmless.
- Lemma HW checked line by line. Parseval in t is valid because S0 is steady and W = ⊕_k W_k. The pointwise bound |w̄·S̃w| ≤ |S̃|_op|w|² holds for complex w because S̃ is real symmetric. The traceless 2x2 fact |S̃|_op = |S̃|_F/√2 is correct, and so is |sym M|_F ≤ |M|_F. The note that only harmonics |l| ≤ 2(k0−1) enter is correct (time averaging kills the rest). The truncated Σ must still be taken as a sup over t of the truncated field. Correct as written.
- Theorem J restatement: Y0^T is increasing in e and in 1/μ term by term, so monotonicity in κ_W holds and the blow-up as κ_W → μ0 holds. The correction of the old condition "κ_W ≤ ν−μ" to κ_W < μ0 is right, and it closes caveat 1 of mid-coer-schur.
- Verified: algebra and formula evaluation. NOT verified: every numeric input (μ0, κ_W, ã, G̃ are guesses); (H_W⁰) at k=0 (open, mid_coerx); T1–T3; (V); caveat 3 (adjoint B*) is still open.
- MORNING_RUNS: this item added no entry, which is correct. Nothing to approve.
- User direction relayed: hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-adj-check — ACCEPTED_WITH_CAVEATS (referee)
Verified by hand (no computation needed):
- B*q = P[−(U·∇)q + (∇U)ᵀq]: correct (integration by parts with div U=0, Dirichlet; transpose term correct index-wise).
- Sign: with the MID_L1H pairing convention (conjugate-linear in 2nd slot), −ikΩ·conj(−i sgn k) = |k|Ω > 0, so test −𝓗q is right. The middle expression printed in MID_ADJCHK §2 "(−ikΩ)(−i sgn k)" drops the conjugate and gives −|k|Ω; the conclusion (use −𝓗q) is still right. Editorial fix only.
- |(∇U)ᵀ|_op = |∇U|_op pointwise; (H) bound aZY+GZ² and (E) with same G_s: VERIFIED. νA term purely imaginary: VERIFIED.
- κ_W (symmetric part only) and cross term e (op-norm) transfer: VERIFIED at the level stated.
Caveats:
1. "No ‖B*q‖₋₁ bound needed" is imprecise: to apply the a priori estimate to a q in ker 𝒟* (q ∈ QL²V a priori) one needs ∂_t q ∈ L²V', obtained from the distributional equation, which uses ‖B*q‖₋₁ ≤ (a + G C_P)‖∇q‖-type bound (trivial: |∫ w·(U·∇)q| ≤ a‖∇q‖‖w‖, |∫w·(∇U)ᵀq| ≤ G‖q‖‖w‖). Easy; should be written in.
2. Injectivity only needs φ=0 in (E)+(H): m Z² ≤ 0. Fine. Existence of Theorem J remains conditional on (H_W) at k=0 (OPEN), T1–T3 (PLAUSIBLE), (V).
3. The complex/real setting: pairings with Re taken; the (H) nonlinear bound holds for complex q too. OK.
MORNING_RUNS: no entry added; none to review. Standing direction to all 15 reaffirmed: hand over a computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-dxi-tail — ACCEPTED_WITH_CAVEATS (partial: D0/D1/D2 accepted; d_ξ at operating point NOT established)
Referee re-ran mid_dxi_check2.py (4 C^(2) identities, n=4..11: True) and mid_dxi_check.py (indicative multiplier norms ≤1.56 for k≤5, rho≤1.1): reproduced.
- D0 VERIFIED by hand: T_n column → D² gives 2n C_{n-2}; ratio 2n ρ^{-2}/(1+n)^2 → 0 so d_ξ=∞ in weights v_j=ρ^j. With v_j=ρ^j(j+2), D² column norm → 2ρ^{-2}, and d̂ = max_j ρ²(j+3)²/(2(j+2)²) at j=N−1 matches the stated formula. Because D² is a pure shift n→n−2 in these bases, Q-compression is exact. ACCEPTED. The weight change affects c_band and residual weights in MID_TBM §0 and MID_TB_THETA. Those items must be re-audited (new item below).
- D1 ACCEPTED with a caveat. The proof uses C^(2) orthogonality under w=(1−x²)^{3/2} (correct for λ=2) and Th>0. CAVEAT: the argument needs Q_int to be the full complement of P_int, including (k,m)∉P, so that Q_int F=0 puts F in the P×{j≤N−2} span. The file does not state this explicitly. Also, lemma T2 (banded) and the 𝒞/φ-tail blocks were derived for cleared rows. The uncleared Q-rows move the 1/Th β^{|m|} tails into 𝒞 and the φ-tail block, and nobody has bounded them yet.
- D2 ACCEPTED as a conditional lemma. The multiplier bound μ ≤ Σ‖f̂_k‖σ^k is crude but valid. I did not independently re-derive the s₀/s₁ constants beyond checking their leading order (O(1/N), O(1/N²)), which is consistent with the identities.
- D3 is ESTIMATE ONLY and is plausible: the cell Péclet R/ν ≈ 2.5e3 and the anisotropy Th⁻²M² terms make q ≫ 1 at N~50. Neumann route for d_ξ: FAILS at the operating point.
- MORNING_RUNS: no entries added by this item. Nothing to approve. Agree that none is warranted (option A, N₂~10³, is not a certain small run).
- OPEN: d_ξ remains MISSING in MID_TRUNC_BDRY §6.4.
Direction relayed to all 15 teams: hand over a computation only when absolutely sure, with referee agreement, that the small run closes the gap. Otherwise keep working mathematically.

## mid-phase-VV — ACCEPTED_WITH_CAVEATS (referee)
- Re-ran mid_phasevv_check.py (<1 s). The output matches the claims: δ_V is between 1.7e2 and 1.0e3 and sits above its lower bound, δ_B ≤ β*/(1−β*p) holds in all 3 instances, and q_B < 1. This is a toy check only, not a certificate.
- VERIFIED by hand:
  - Prop 1(b) lower bound. It follows from M_VV Π_V v̄ = Π_V′𝒟v̄ − D_VT Π_T v̄ and the identity 𝒟v̄ = ∂_s F.
  - η̂ = η. Under (P) the row ℓ vanishes on T by a-orthogonality.
  - The γ̂ bound, by Cauchy–Schwarz on Ĉ_TV(v,s).
  - b_Q = 0, given that ∂_s Ū has harmonics |k| ≤ K̄ < k₀.
  - Theorem B, the Fredholm corollary (conditional on (H_W)), and Theorem U (i), (ii), (iv).
  - The finding that point evaluation of ω is not bounded on H. This is correct and important.
- ERRORS / caveats:
  1. Theorem U(ii) states "q_B ≤ β*p/(1−β*p)". That is wrong as written: q_B uses η_VT·γ̂ and p ≤ ηγ̂, so the inequality points the other way. The correct statement is q_B ≤ β*ηγ̂/(1−β*p) ≤ β*ηγ̂/(1−β*ηγ̂). Conclusion (iii) is unaffected.
  2. b = ∂_s Ū is used "as an H′ functional". The pairing (L², i.e. ⟨∂_sŪ,·⟩) should be named explicitly. It should also be stated that β_b is measured in the same T′ norm as γ_TV. There is no mismatch, but the pairing is implicit.
  3. The §4 numbers are INDICATIVE only. All inputs (β*, τ_A, Φ_V, Φ*_V, Φ_b, A_V, Ψ_V) are uncomputed, and the ∂_t risk to Φ_V is real and open.
  4. The ASM X-norm phase row (point evaluation) is now inconsistent with the H framework. The assembly team must pick one phase row, or prove that the two borders are equivalent.
- MORNING_RUNS: this item made no entries, and I agree with that. Standing direction to all 15 agents: hand over a computation only when you are absolutely sure, with referee agreement, that the small run closes a specific gap. Otherwise keep working the gap mathematically.

## mid-ty-transfer — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_tt_check.py (<1 s, closed form, no orbit data). It reproduces s_max, Σp_n^{-1/2}, E_P1, ‖Ŵ⁻²‖, ‖Ŵ⁻³‖ and ‖σŴ⁻³‖ exactly as reported.
Verified by hand:
- TT1 constant: κ_n = h_n⁻¹/(2π) with h_n = πp_n/8. The weighted Cauchy–Schwarz uses ∫g_n²(1−x²)^{-3/2} = ∫C_n²(1−x²)^{3/2} = h_n and ∫(1−x²)^{3/2} = 3π/8. Together these give √3/(2π√p_n) exactly. σ⁻¹ cancels r²Th³ in the Jacobian, as claimed. Ỹ1 = Σ_k ρ^{|k|} sup(...) per harmonic (MID_TRUNC_YWEIGHT l.22), so the harmonic-by-harmonic transfer is legitimate. r²(1+r)^{-3/2} is increasing, so s_max is at r = R. ⟨Th³⟩ ≤ 5/2 is reused from MID_NORMTRANSFER.
- ‖Ŵ⁻²‖² = 2π∫_1^R r(1+r)^{-2}dr and ‖Ŵ⁻³‖² = 2π∫_1^R r(1+r)^{-3}dr: both antiderivatives check. E_P2 = ‖Ŵ⁻²‖·S_∇ with S_∇ = 3840/7920/3607 from MID_NORMTRANSFER gives 1.78e4/3.68e4/1.31e4 ✓.
- TT3: L²(τ) ≤ ℓ¹_ρ over k, and ‖QF‖ ≤ ‖F‖ ✓. The tail must be taken in original rows ✓.
- The reverse direction being infinite, with ℬ measured into ℓ¹_ρ(P) via b̂, is consistent with ASM_L2P and MID_NORMTRANSFER ✓.
Caveats (none of them fatal):
1. §5 "max(E_P1+E_P2, E_Q)" is correct only if the Schur input space ℓ¹_ρ(P)⊕L²(Q) carries the MAX norm. With the sum norm (the ℓ¹-consistent choice), the constant is E_P+E_Q. The direct-sum norm must be fixed in the same place as the Schur inverse bound. Either way the numbers change negligibly.
2. TT1 bounds ∫dφ by its sup over r (factor loose by ~R^{1/2}). It is valid but crude. E_P1 ~ 9e3 is an upper bound, not a sharp estimate.
3. ‖σŴ⁻³‖ (cleared-row tail) is a midpoint quadrature, not enclosed. It is only used to motivate a recommendation, so no rigor is lost.
4. Open leaves, correctly flagged: the Ỹ2 mass profile χ (ASM §9.2), Ỹ3 (the §8.2 ψ graph norm is not written out), Ỹ4–6 boundary rows, and the W_Q → X sup output.
5. The E_P ≈ 2.7e4 entering Z₂ is large. The proposed "finite P block on exact row functionals" route for Y₀/Z is correct in principle, but it is not yet written as a lemma.
MORNING_RUNS: this item made no entries, and I agree none is warranted. Standing direction to all 15 agents: hand over a computation only when absolutely sure, with referee agreement, that the small run closes a specific gap. Otherwise keep working the gap mathematically.

## mid-ty-basis — ACCEPTED_WITH_CAVEATS (referee)
- Re-ran mid_tb_basis_check.py (~3 s). All 5 checks are True: [D_ξ,D_θ]=0, the Jacobian divergence form, r²F₀ = D_ξH_ξ + D_θH_θ, the (ξ,φ) chart form, and C2_n(1)=C(n+3,3) for n≤7. The definitions in the script match spec_core.py l.7-9, 23, 53-57 (a=1−δ, δ=¼e^{−ξ/2}, a′=δ/2, Th=1−a cosφ, c=a′sinφ/Th).
- VERIFIED by hand:
  - §1(a)-(c). T_n is bounded, the affine map is exact, and the Fourier modulus is 1.
  - The bijection argument: Th ≥ 1−a(0) = 0.25 > 0 and θ is 2π-equivariant.
  - A sup norm needs no Jacobian.
  - The sup of Gegenbauer C^(λ), λ>0, is attained at x=1. This is a classical result (Szegő 7.33.1), so the claim holds for all n, not only n≤7.
  - §2(iii). The log-polar divergence r⁻²[∂_ξ(rG_r)+∂_θ(rG_θ)] with G = H/r gives r⁻²(D_ξH_ξ+D_θH_θ) = F₀ ✓. The flux formula follows from Gauss in the (ξ,θ) chart ✓. The wall simplification needs ψ=0 there, and the file says so ✓.
- Caveats (not fatal):
  1. spec_core has an outer ring with constant a=a(L) (l.67). The lemma still applies there (a′=0, c=0). The residual script must use a′=0 in that ring and must not extrapolate the formula for a(ξ).
  2. The "+|mass|" term in the Ỹ2 recipe is only correct for the ASM §9.2 convention of placing μ·δ_mass. The mass profile χ is still MISSING. Until χ is fixed, the recipe gives Ỹ2 only modulo that bookkeeping, and the exact constant multiplying |mass| (it is ‖Ŵ²G_χ‖ for the chosen χ) is not yet specified.
  3. Condition 2 (non-polynomial coefficients) means the bound is not usable until someone writes the enclosure lemma: a Chebyshev series in ξ for a, a′, e^{±ξ}, Th⁻¹, with explicit ρ-weighted remainder. Th⁻¹ is analytic, with its nearest singularity where a cosφ = 1, so a Bernstein-ellipse bound is available. That is a mathematical item.
  4. Real versus complex double counting (§1c) is safe but should be fixed to a single convention in the residual script, matching the convention of MID_TRUNCATION Lemma 0.1.
- MORNING_RUNS: this item made no entries, and I agree with that. The recipe is a build, not a small run certain to close a gap. Standing direction to all 15 agents: hand over a computation only when you are absolutely sure, with referee agreement, that the small computation will close out the gap. Otherwise keep attacking the gap mathematically.

## mid-ms-fix-S-norm — ACCEPTED_WITH_CAVEATS (referee)
Verified (re-ran in <1 s): C_j, T_j at beta=1/4 match (3.3438,2.6074,1.1719,0.2441)/(0.8438,0.7324,0.4219,0.1191); ||M||<=11.3906=2.25^3; iota_phi<=4.0234; iota_xi<=3.3906; sum 18.80. Block bound §1 correct (upper-triangular S, max-split). Constants are xi-diagonal so P_x c Q_x=0: correct. Chebyshev-l1 beta=1/4 at rho_x=1: correct (abs-sum of coefs of e^{-c(1+x)} = e^{-c}e^{c}=1), norm is a Banach algebra so ||b^p||<=beta^p holds.
Not independently re-verified: the Laurent coefficients c_j(b) of Th^3 (Th's definition not re-derived here; only sanity-checked that the b=0 z=1 sum is 1). The "factor 1 not 2" in iota_phi is valid for column-sum (l1-type) operator norms only; for other weighted norms use 2*Sum C_j rho^-j (=8.05 -> ||S||<=22.83, still <= fallback 22.78+eps; use fallback 2||M||=22.78 if norm type unconfirmed).
Caveats: beta in C^(2) basis / rho_x>1 open; r^2 convention unratified (else O(R^2)); Y_Q column-l1 undecided. MORNING_RUNS: no entries added by this item; nothing to approve. Direction to hand over computation only when certain with referee agreement noted; this referee cannot relay it to the other agents either — orchestrator must.

## mid-r2-omega-row — ACCEPTED_WITH_CAVEATS (referee)
Verified (re-derived by hand + sympy identity check, seconds): pairing identity (1.1) h psi e^{2xi} = (r^2 h) psi; D2 weight split (e^{3xi}h)(e^{-xi}psi) old = (e^{xi}h^b)(e^{-xi}psi) new, and dtheta = Th dphi gives the Th_max^{1/2} factor. Theorem R2 (D^b = R D is the same functional T -> T' under the dxi dtheta pairing, so d, mu, Y0, tau, C_f unchanged; R commutes with Q_{k0}, Q_{n0}) is correct. A^#, B^# identity P(Th^3)(e^{2xi}F) = P(e^{2xi}Th^3)F: correct.
Caveats / errors:
1. Wording: §3 is titled "constants that DO change", but the D2 constant is shown to be the SAME. Only the norm's coordinate weight changes (r^3 on h becomes r on h^b). Please correct the heading.
2. The convention note item 2 says M_psi = Th^3, but the proof file (§4) says the psi row is not rescaled and does not address M_psi. Either cite its source (MID_MIXED_SCALING) or drop it from the note.
3. The Z2 gain "up to 1e4" is an upper-bound statement about iota_xi only. It is not verified against the actual ||PMQ||, so treat it as INDICATIVE.
4. The note is still a DRAFT and is binding only after forward and assembly ratify it. Until then, a code using the old omega row with a flat Q norm would violate item 4.
MORNING_RUNS: this item made no entries, so there was nothing to approve.
Standing direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.

## mid-htail-proof — ACCEPTED_WITH_CAVEATS (referee)
Verified by referee (seconds, float only):
- Lemma 1 factorisation (1-beta z)(1-beta/z)/(1+beta^2) = 1 - a cos phi and A=(1+b^2)/(1-b^2) checked by hand. Correct.
- Lemma 2 line by line: steps 1-6 correct (union bound over long index, 2 signs, m0>=1). The q = beta*max(rho,1) correction is right and needed for rho<1. Constant 6 confirmed.
- Lemma 3: independent FFT (N=4096, a=0.975) matches h_j = A^3 b^j/2 (j^2+3A j+C) at j=0,3,40 to 1e-14 relative; closed-form tail with rho=1.1, w=50 matches a direct sum to 1e-15. Re-ran mid_ht_check.py; the w table reproduces exactly (22/86/115, 31/123/175, 44/175/262 sharp; 54/225/306 etc. crude).
- Monotonicity in a: correct, because h_j = A^3 * sum of b^(...) with A and b increasing in a. Makes the bound uniform in xi.
- w_crude formula: ceil/floor bookkeeping is correct.
Caveats (not errors in the proof):
1. The "relative" targets use tot = 1/delta^3 = sum_j h_j at rho=1. For rho>1 the normaliser differs; state the target as an absolute tau in the certificate.
2. Norm match not checked here: h_tail uses the weighted ell^1 weight rho^{|j|} in phi. The consumer (MID_MIXED_SCALING section 4 / the certificate norm) must use the same weighted ell^1 (not ell^2 or a sup) in phi, with the same rho_phi < 1/beta(a_max).
3. The mid_ht_check "w=-1 ratio" printout double-counts h_0. It is only a cosmetic sanity line, not used in any claim.
4. Interval-arithmetic evaluation is still pending (straightforward: all terms positive).
No MORNING_RUNS entries were added and none are needed. Directive repeated for all 15 teams: hand over computation only when absolutely sure, with the referee's agreement, that the small computation will close out the gap; otherwise keep working mathematically.

## mid-nt-pnorm-ratify — ACCEPTED_WITH_CAVEATS
Referee checks (mpmath, <1 s): C_P = 143.27 / 29.15, √(2π)I_R = 2.534e4 / 1.284e3, C_P√(π(R²−1)) = 2.539e4 / 1.291e3 (R=100/25) — match MID_NTP.
Source check: spec_core.py pack(psi, om, D, Om, Re) (l.149) confirms both ψ and ω are unknowns. VERIFIED.
Math re-derived: Cauchy–Schwarz radial Poincaré |ψ|² ≤ ln r ∫ψ_s² s ds ⇒ C_P² = ∫_1^R r ln r dr = R²L/2 − (R²−1)/4 correct; (b) via ∫dφ C–S correct; energy identity sign with Λ ≥ 0 correct (use conj for complex ψ_k). E4 constants quoted match MID_NORMTRANSFER l.41; crossover N ≈ 87 consistent.
Verified: P-norm on (ψ,ω) ℓ¹_ρ, Theorem C (E4) applies per unit ‖ψ_p‖ ≤ ‖p‖_P. Theorem C′ proved under (H).
Caveats/errors:
1. The "min(ψ-route, ω-route)" for ĉ is valid ONLY with g = 0; for generic p ∈ P (tail modes) the Poisson rows are not satisfied, so the ω-route (and the R=25 claim that ω wins) is not usable until the g-link is proved. Use ψ-route (E4) as the operative bound.
2. sup|ω_k| ≤ ‖ω_k‖_{ℓ¹} requires basis functions bounded by 1 on D_R (E1) — holds for Chebyshev×Fourier; fine.
3. Λ ≥ 0 for implemented Lam matrix unchecked (irrelevant to closure).
No MORNING_RUNS entries were proposed by this item; none to review. Directive repeated for all 15: hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap; otherwise keep working mathematically.

## mid-nt-hilbertP — ACCEPTED_WITH_CAVEATS (referee)
Checked (by hand plus one trivial evaluation, R ln R = 460.5 at R=100):
- Lemma 1 (Gram-dual, Bessel 1): correct. sup_y |y^T c|^2 / y^H Γ y = c^H Γ^{-1} c. Φ_nm vanish at r=1 and r=R (MID_NORMTRANSFER §1), so integration by parts is legal.
- Thm B_H: vorticity divergence form correct. ‖ω_q‖_{D_R} ≤ ‖ω_q‖_D = ‖∇u_q‖_D holds for u_q ∈ V (tail is velocity based, ω_q := curl u_q). Log-Hardy is applied to u_q on D, restricted to D_R: fine. Young ℓ¹*ℓ² in time: fine.
- Thm C_H: finite-interval Hardy with t = ln r, g(0)=0 gives ∫u²/(r ln r)² ≤ 4∫|∂_r u|². It holds with no condition at r=R. Two tensor terms each ≤ 2H^u give 4H^u. Correct.
- §4: M = R_K 𝒜^{-1} L and √(‖M‖₁‖M‖_∞) are correct. The time-only split with k-diagonal Γ gives κ_b = 1: correct.
Caveats (errors of omission, none fatal):
C1 (norm mismatch). X_P = ‖∇u_p‖_{D_R} norms only the stream part of P. P also carries ω_p coefficients (the Poisson rows are not satisfied for generic p; see the mid-normtransfer caveat 1), plus the wall, DtN, Ω and phase unknowns. θ_H is unaffected because ĉ_H uses only u_p = ∇^⊥ψ_p. But a_H and B_P as written do not control the full P unknown, so the NK closure needs X_P = ‖∇u_p‖ ⊕ graph/weighted norms of the remaining unknowns, and a_H must be computed for that full norm. Not stated.
C2. Y_P "omits" the non-Galerkin rows. The full Y_P must be the product norm, and the finite LU needs the matching column/row scalings. Fine in principle but unstated.
C3. Computing g_B^H rigorously needs interval Cholesky factors L of Γ and R_K of K, not float factors. Unstated.
C4. The H^ω and H^u values are unmeasured. The crude 460 factor makes θ_H<1 doubtful unless the wake harmonics decay by r~10. The estimate is labelled honestly.
C5. As the worker says, η_coup and the V-type Lip/Z2 for this fork are MISSING.
Verified vs not: every formula is proved (checked above). No number is verified. θ_H<1 is UNDECIDED.
MORNING_RUNS.md: this item added no entries, so there is nothing to approve. The directive has been restated to all 15: hand over computation only when absolutely sure, with referee agreement, that the small computation closes out the gap. Otherwise keep attacking the gap mathematically.

## mid-nt-exterior-c — ACCEPTED_WITH_CAVEATS (referee)
Re-checked (seconds, symbolic/closed form): (a) energy identity ∫_E|∇(a(R/r)^m e^{imθ})|² = 2π m|a|² — sympy confirms. (b) CS+Parseval gives 2πΣ|m||a|² ≤ ‖f‖‖f_θ‖ — correct. (c) ∫dφ/(1−a cosφ) = 2π/√(1−a²), 1−a² = δ(2−δ) — numerically confirmed; exponent −1/8 after two square roots correct. (d) T_n(1)=1 trace bound fine. C_E = 20.0/23.1/16.4 reproduced. (e) |∇h| = |holomorphic derivative| is subharmonic, decays when no m=0 log mode (j≠0) — max principle valid.
Caveats: (1) Cut vs Keep is an unresolved assembly convention; under Cut the P↔Q r>R entries of Δ_R must be shown to be in η_ext exactly once — not yet checked against ASM_ETACOUP. (2) Thm X holds only under (H_ψ) (harmonic row); vortical continuation trace bound MISSING. (3) A_u^E under Keep unmeasured. (4) V-norm assumed ‖∇w‖_{L²(D)}; consistent with Thm C. No MORNING_RUNS entries added; none to review. Directive restated to all 15 workers: hand over computation only when absolutely sure, with referee agreement, that the small run closes a specific gap.

## mid-ext-debye-fix — ACCEPTED
Referee re-ran mid_extdebye2_arb.py (python-flint, 200 bits, <1 s). It reproduces all six per-j values exactly: global |rho3|/|beta| <= 1.2759e-6, |rho3| <= 1.5949e-5, Hankel part <= 1.86e-34.
Checks passed:
- The DLMF 10.40.10-11 bound matches the code. It is 2|a_l(nu)| V exp(|nu^2-1/4| V) with V = 1/|z| on |ph z| <= pi/2, and l = L = 26 terms (k < L), so the remainder is R_L. The condition l >= nu - 1/2 holds for n <= 25 and is asserted. The a_k(nu) formula is correct.
- Re z > 0 and |S0| > e0 are asserted as certain Arb comparisons. The inputs are balls, and upper() endpoints are used throughout.
- The ratio-error lemma is elementary and correct. The Debye poly g0/g1/g2 is unchanged from the accepted mid-ext-debye.
- No norm mismatch: the quantity is the same pointwise DtN symbol error as before.
Not changed (scope): m <= 24 only, and only rows posed in v / a_m (F1). The physical-trace remainder is still open. The forward team has not yet adopted F1.
MORNING_RUNS: this item added no entries, and none are needed.

## mid-n55-product-rewrite — ACCEPTED_WITH_CAVEATS (referee)
Checked. I read mid_n55_LEAF.md in full.
- Closure algebra VERIFIED by hand. The B_P = (a+gd)/(1-theta) formula actually comes from the P-side Schur complement: x_P = (I - A^-1 B D^-1 C)^-1 A^-1 (y_P - B D^-1 y_Q), and ||A^-1 B D^-1 C|| <= theta. B_Q = d(1 + c B_P) then follows from x_Q = D^-1(y_Q - C x_P). §1 motivates the result with the Q-side operator I - D^-1 C A^-1 B, which gives invertibility, not these constants. Both are valid when theta < 1. FIX: in the leaf, state the P-side derivation next to the constants.
- Table VERIFIED. I recomputed d_L2 = sqrt(Gs/nu) Cf/m + 1/(2 sqrt(nu Gs)) with Cf = 2.75, which matches 89.8/37.4/12.1/5.91. The K_nabla values are consistent with C_s·m ≈ 38-41, as the n53 formula predicts. The ratios 13.9-15.4 are correct. All numbers remain INDICATIVE (non-orbit inputs).
- c_-1 bound (div form, ||div F||_-1 <= ||F||_L2, factor 2) is correct for Leray-projected homogeneous H^-1, and it matches K_nabla's data norm. OK.
- Caveats / errors:
  (1) The beta_nabla definition uses ||grad u_p||_{L2(D_R)}, but the coefficient bound uses ||Ubar_l||_inf over D. Either P-span functions are supported in D_R (state this), or beta_nabla must be taken over D. The mismatch is minor but must be closed.
  (2) The sum over 1<=|l|<=K excludes l=0. This is correct ONLY for the time-only split, where the mean-flow coupling is block-diagonal. Say so explicitly; for kappa_b != 1 the l=0 term re-enters C.
  (3) Sizing warning (arithmetic, not an error): even at k0=48, H^-1 closure needs g_B^(1)·c' < 1/91 ≈ 0.011, and at k0=36 it needs < 0.0019. This is a demanding target. It should be flagged in the leaf so the forward team knows the required g, c' magnitude before building x̄/LU.
  (4) "Per unit a-seminorm" presumes sup W|u_p| <= ||p||_X'. Cite the X' seminorm that gives this.
- No MORNING_RUNS entry was added, and none was needed. Standing direction to all agents: hand over a computation only when we are absolutely sure, with referee agreement, that the small run closes the specific gap. Otherwise leave it and keep working mathematically.

## mid-ext-debye-norm — ACCEPTED_WITH_CAVEATS (referee)
Re-checked (<1 s, float): sum_n e^{-z}I_n(z)=1.000 at z=312.5 (N1 correct: coefficients >=0, Wiener multiplier norm 1); ERROR FOUND in the ρ_θ formula: e^{z(ρ+1/ρ-2)/2} (=1.016/1.45/4.14) is Σρ^n c_n, NOT the weighted norm Σρ^{|n|}c_n. Direct sum of e^{-z}I_n(z)ρ^{|n|} gives 1.157 (ρ=1.01), 2.34 (1.05), 7.90 (1.1); so even ρ_θ=1.01 costs 16%, not 1.6% — only ρ_θ=1 is acceptable; correct bound is 2e^{z(ρ+1/ρ-2)/2}-1. Conclusion "use ρ_θ=1" is unchanged and strengthened; the lemma's numbers must be corrected. 49·rhohat=7.8e-4, rhohat/√312.5=9.0e-7, 75·rhohat=1.2e-3 all correct.
VERIFIED: N1; N2(a),(b),(c) are elementary (diagonal-in-k, Wiener/Parseval/Hölder) given the Arb D2 input 1.5949e-5.
CAVEATS / not verified:
1. N2(d) relies on MID_EXTERIOR Lemma 3.1 (|K_m(ζ)|<=K_m(Reζ)) and on Λ*_m >= Λ_m and c_k := b_k-1/2ν >= 0; the constant absorbs √(π/2) conventions — not re-derived here; treat 9.0e-7 as conditional.
2. N2 requires v_k = w_k (same per-k weight on α-unknowns and border rows); ASM §9.1 must be checked to allow this (Y has no (1+|k|), fine, but the X weight on α must be exactly ρ^{|k|}, no extra factor).
3. The sup_θ variant is NOT fine for truncated rows (projection norm >1 in sup); only A(S¹)/L² versions are certified.
4. |k|>5 uncovered; I1-I4 not yet adopted by forward team (flag F1 stays open until they do).
5. Residual-budget warning (1.6e-5·‖ᾱ‖ vs 4e-5) stands; preferred fix is I2 exact-μ_m Arb enclosure.
MORNING_RUNS: no entries added by this item; none to approve. Consistent with user direction to all 15: computation only when absolutely sure, with referee agreement, that it closes the gap.

## mid-nondiv-hm1 — ACCEPTED_WITH_CAVEATS (referee)
Files: mid_ndh_NONDIV.md, mid_ndh_check.py. MORNING_RUNS.md: no mid_ndh entry, so there is nothing to approve. Standing direction relayed again to all 15 workers: hand over a computation only when you are absolutely sure, with the referee's agreement, that the small run will close the gap. Otherwise leave it and keep working mathematically.
VERIFIED (referee re-ran mid_ndh_check.py, a few seconds):
- Identity (I) returned True.
- E_in, E_out and E_0 residuals are 0 at m=3, R=5.
- Referee checked by hand that the dual-norm assembly in Lemma TR is consistent with the Fourier normalisation (energy 2*pi*e_m*|a_m|^2 per mode).
- The constant 1 in T1(c) is legitimate. It rests on mid_cdf (D3)+(D4) (pressure shift M' = M - (v.U)I and ||D phi|| = ||grad phi||/sqrt2). That argument needs divergence-free tests, and T1 supplies exactly those.
- §3 correction to D6 is correct. The 2D disk has zero capacity, so the mean mode of the wall flux is unbounded for scalar Hdot^1 tests.
- Row census §1 is correct under H1–H3.
CAVEATS / GAPS:
1. T1(a) proof. For phi in H^1_{0,sigma} of the exterior domain, chi is single-valued because the flux through Gamma is zero. But chi can grow at infinity (chi ~ r^{1/2}-type, or log growth). So <r,chi> is defined only for rows that decay: compact support, or rho-weighted L1-type. The sup should be taken over the closure of C_c^inf stream functions in ||Lap chi||, and that closure has to be stated. The identity ||grad phi|| = ||Lap chi|| holds by density. OK once the space is fixed.
2. §2(d). The Hardy weight rho and its constant 2 are cited from mid_cdf D5. The note does not restate them. rho = r(1+ln r) versus r ln r must match the domain D = {r>1}.
3. H1–H3 and "no PPE rows" are hypotheses. They have not been checked against the forward team's implemented rows. The verdict "none force L2" is conditional on them.
4. Lemma TR: only m=3, R=5 was checked symbolically. The general-m formula is the standard harmonic extension and is accepted as a proof.
5. If the row operation is adopted, the residual has to be redefined as y_Q - T y_Poisson. That is not yet done, and ||T|| has no value.
No estimated quantity is new. Every constant still needs xbar.

## mid-k0-gradout (mid_k0grad_) -- mid_k0grad_GRADOUT.md -- awaiting referee
- The targets as posed are FALSE:
  - W^2|grad om| from sup W^2|g| (N57 §3).
  - NEW: W|grad psi| from sup W^2|g| grows like sqrt L, and from sup W^3|g| like log L. Cause: the Oseen velocity kernel D^2 Psi has a potential-source tail z_j/(2pi|z|^2), since a net force is present. The N57 §4 "(1+|z|)^-2" is wrong.
- Correct data norms: F = sup W^3|div g| for grad omega; V = sup (1+r)W^2|g| <= sup W^4|g| <= 2 a1 ||h|| for grad psi.
- PROVED, closed form (whole plane, rho >= R):
  - sup W^2|grad om| <= K_F F + (4pi C_Phi + J_N) G = 650 F + 6708 G at R=200 (655F + 7077G at R=50).
  - sup W|grad psi| <= C_psi V, with C_psi = 396.8 at R=200.
  - The Hessian bound ||D^2 Phi|| <= C2 e^{-ad/2}|z|^{-3/2} gives C2 = 81.6 (grid sup 20.2).
  - The new geometric inequality d(x) <= (4|y|/rho) d(y) + 6 d(z) for |y| <= rho/2 removes the inner-region log.
  - Hand bound for the K0F integral: I(T) <= sqrt T (2sqrt2 + 4 - 2 ln T + 2T/3).
- Float sanity only: Hessian checked by finite differences; C2 about 4x loose; I_hand 6.14 vs quadrature 4.48.
- Side finding: ASM_K0F §2 claims the ratio (1+rho)/(1+2^{j-1}rho) <= 2^{1-j}. This is false for j >= 2 (a factor (1+1/rho), i.e. 1.005 at R=200). Negligible.
- OPEN: asm_ must supply F (W-weighted grad omega_k in the k!=0 X). No cylinder. No MORNING_RUNS entry.

## mid-lemmaA-geom (mid_lemA_) -- mid_lemA_R2.md -- awaiting referee
- CHECK: no asm_ item closed R2. The forward team's FFA_LEMMA_A §2 Lemma A0 (ff3-lemmaA, ACCEPTED_WITH_CAVEATS; middle zone accepted in ff3-lemmaA-fix) already bounds sup over all x in R^2. That closes R2; no duplicate derivation here.
- PROVED-by-reference with a hand re-check: near disc |x-y|<1 (integrable singularities), rearrangement h*(rho)=h(sqrt(rho^2+R0^2)) for 1/|z| (uniform in x), and the wake zones use only |y|>R0. Shrinking to R0/2 is rejected (it leaves 12.5<r<25 uncovered).
- NEW CONSTANTS (nu=0.04; double precision, not interval): K(2,25)=0.9067, K_Gamma(25)=2.683 (0.2247/1.318 at R0=100). K_ext=2.4 and ROUTE_B 1.21/0.85/0.70 are WITHDRAWN. b_in, eta_in and the DtN constants are unchanged.
- No MORNING_RUNS entry.

## mid-k0-cylcorr (mid_cylcorr_) -- mid_cylcorr_LEMMA.md -- awaiting referee
- PROVED Lemma S₀: (1+d)^{-1/2} is an explicit Oseen supersolution. L S₀ = (1+d)^{-5/2}(2r)^{-1}[d²+(1−2ν)d+ν] > 0, and it equals 1/W·√(1+R) on r=R.
- PROVED Lemma B (Dirichlet trace to exterior, k=0): sup W|v| ≤ C_B·sup_θ W(R,θ)|v(R,θ)|. The proof uses the maximum principle with min(S₀-barrier, single-layer barrier), a new far-field inequality 1+d(x) ≤ (1+2d(z))(1+R²/|z|), and local-source mass κ ≥ 1−1/(2aR). C_B = 18.10, 20.53, 23.31, 26.59 for R = 25, 50, 100, 200.
- PROVED Theorem C: e(ω) ≤ (1+C_B)[C_ΦC_tot G + E_m|D|] + C_B sup W|h|, so c_cyl = C_B. The E_m cylinder-overlap caveat is resolved (ρ₀ ≤ 1 < R, so Φ*m is homogeneous in r>R).
- PROVED Lemma H (α coordinates, k=0, termwise via K_m/K₀ decreasing [CITED]): sup W|ω_α| ≤ √(1+R)/(1−1/(8aR))·‖α‖_ℓ¹, i.e. 5.10 at R=25 and 14.18 at R=200. RECOMMENDED: carry the homogeneous part in α, which turns the ×(1+C_B) into an additive C_H coupling to the α-row.
- ESTIMATED: the barrier floor is 17.4–23.5, so C_B cannot be much improved by this method. OPEN: Ŵ redo (S₀ survives), gradient outputs, k≠0 version of Lemma H.
- <5 s closed-form eval only. No MORNING_RUNS entry.

## mid-vort-trace (mid_vtrace_) -- mid_vtrace_TRACE.md -- awaiting referee
- PROVED Lemma D: ‖∇ψ_ω‖_{L²(E)} ≤ (|k|Ω)⁻¹(ν‖∇ω‖+‖ω‖). The Oseen equation writes ω as a divergence, so the r ln(r/R) log-Hardy weight is gone.
- PROVED Lemma E: the lifting ℓ=χ(r)g plus the Im part of the energy (τ=|k|Ω) gives unweighted H¹(E) bounds on ω in terms of the trace (L2(dθ) of g, g_θ). There is no e^{R/2ν}. The cost γ/τ ~ 1/(ντ²) is the wake length.
- Thm V: ĉ_E gains 2A_u^E C_ω ρ_t^{-(k0-K)}. C_ω is decreasing in |k|: 7.05 (R=100,M=30,|k|=30), 5.22 (|k|=36), 3.55 (R=25,|k|=30). It is useless at |k|=1 (1.4e4). The values are a floating closed-form eval (mid_vtrace_consts.py, <1 s). Hypothesis (H_ω): continuation ∈ H¹(E).
- Caveat (1) CHECKED: ASM_SCHUR §4 applies Δ_R only to the P-block Neumann, so under Cut the P↔Q r>R entries are counted ZERO times, not twice. Fix: (Cut′) full-DF Neumann with η_ext = sup_k η_coup,k (ETACOUP_TR Thm A), or (Keep) keep them in 𝒞 (Thm X+V) and B. The B-side mirror bound is MISSING.
- NEW FLAG: ASM_ETACOUP's T_m uses m∈{0,±2}. The k←k∓1 entries through v̄_{±1} are absent.
- No MORNING_RUNS entry.

## mid-k0-gradout — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_k0grad_consts.py (<5 s): reproduced every headline number (C2=81.57/126.75, J_N=6479, K_F=650.1, K_B=228.65, C_psi=396.8/402.7/651.6, I(T) hand 6.139 vs quad 4.479, Hessian vs FD agreement ~1e-6).
Verified by hand:
- The geometric inequality d(x) <= (4|y|/rho)d(y) + 6d(z) for x1>=0, |y|<=rho/2: each step checks (d(x)=x2^2/(rho+x1), y2^2<=2|y|d(y), z2^2<=2|z|d(z), |z|<=3rho/2).
- The (4|y|/rho)d(y)W(y)^-2 <= 4/rho absorption, and the rho-power bookkeeping in J_N: (1+rho)(4/rho) rho^{-3/2}*rho^{3/2} is O(1).
- The x2-lateral counterexample (net-force potential source ~1/|z|, W(x)~L), which makes W|grad psi| from W^2|g| false (sqrt L) and from W^3|g| false (log L). The correction to ASM_N57 §4 stands.
- V <= sup W^4|g| since 1+|y| <= W^2.
- The ASM_K0F §2 side finding (2^{1-j}(1+1/rho)) is correct.
Caveats / errors:
1. RIGOR (sanity-check claim not reproduced): the C2 grid check in mid_k0grad_consts.py prints "true sup nan", because exp(a*d/2) overflows. The "true sup 20.2 / 23.3" numbers in GRADOUT §1 are therefore NOT reproduced by the shipped script. C2 itself is a hand proof, so no theorem changes, but the §1/§4 sentence must be withdrawn or the check redone in log space.
2. Everything is float, with no interval evaluation. It is whole-plane only (no cylinder/DtN, no mean-flow Neumann series), as the worker states.
3. Interface: X_0 closure now depends on F = sup W^3|div g|, which is NOT yet in the k!=0 X norm. This is a real open dependency, not closed.
4. The W|grad psi| row has no 1/(1+R) gain (C_psi*2a1 ~ 794*a1). The contraction budget must be rechecked by asm_ with this row included.
MORNING_RUNS: no entries were added, so there is nothing to approve.

## mid-k0-Fnorm (mid_k0F_) -- mid_k0F_FNORM.md -- awaiting referee
- PROVED Lemma 1 (§8.4 uncapped k≠0 weights). Because div v̄ = div h = 0, we get div g = v̄·∇ω_h + h·∇ω̄₁. The weights match exactly (W·W² = W³), so F ≤ 2(ā₁ b(h) + a(h) b̄₁) ≤ 2max(ā₁,b̄₁)‖h‖_X. The orbit numbers ā₁ and b̄₁ are MISSING.
- PROVED Lemma 2 (whole plane, k=±1 resolvent): sup W²|∇ω_k| ≤ C_grad·sup W³|f|. The ingredients:
  - Φ_k = (2πν)^-1 e^{az1}K0(β|z|), with δ = Reβ − a = 5.845e-3 and |β−a| = 0.3824.
  - |K_m(ζ)| ≤ K_m(Reζ).
  - Explicit bounds for K0, K1−K0 and K1.
  - A cancellation-preserving split of ∂1Φ_k.
  - Two-region weight splitting. The L-brackets are rigorous by monotonicity.
- NUMBERS (float, not interval): C_grad ≤ 467. The worst case is at |x| ≈ 205, about one decay length. The hand bound is 2–6× above the exact kve kernel, so true C_grad ≈ 150 [ESTIMATED]. The scale ~1/δ is intrinsic to sup norms (the unweighted L∞ norm is ∫|Φ_k| ≈ 171).
- PROVED (R-b): under Ŵ²V, controlling F requires σ ≥ 1/2, because W³/(Ŵ⁴V²) ~ r^{1−2σ} upstream. At σ = 1/4 the norm does NOT control F. R-a still needs a k≠0 derivative/Hölder output from the same kernel, so it is not cheaper.
- Coupling into W²|∇ω0| is 1300·max(ā₁,b̄₁) (R=200), which belongs in A, not in Z0.
- Files: mid_k0F_FNORM.md, mid_k0F_consts.py, mid_k0F_sanity.py (each runs in a few seconds). No MORNING_RUNS entry.

## mid-lemmaA-geom — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File: mid_lemA_R2.md. This is a mapping onto the forward team's accepted result, not a new theorem.
- VERIFIED: no asm_ item closes R2. ASSEMBLY_LOG's "R2 constant" belongs to asm_norm_rb's option pair.
- VERIFIED by hand: FFA Lemma A0 is uniform in x ∈ R², so R0/2 < |x| < R0 is covered.
  - Near disc: the singularities r^-1 and r^-3/2 are integrable.
  - Rearrangement: {h>t} is the annulus R0<|y|<s, of area π(s²−R0²), so h*(ρ) = (1+√(ρ²+R0²))^-q. The bound therefore uses no distance hypothesis.
  - Wake zones use only |y| > R0. The middle zone was already accepted in ff3-lemmaA-fix.
  - Rejecting the "shrink to R0/2" option is correct.
- VERIFIED (seconds): recomputed K(2,R0) from the closed form. It gives 0.9067/0.4508/0.2247/0.1122, matching the file. K_Γ matches the numbers the ff3-lemmaA-fix referee re-checked.
- Caveats/errors:
  - (1) The headline "sup|u| ≤ 2a1d1K(2,R0) + a1²K_Γ(R0)" is incomplete as stated. Unless D-ext is proved, the a1² coefficient must be K_Γ(R0)+K_Γ(R) (4.00 at 25/100). The file mentions this only as an aside, and ASM_THEOREM §7 must state the corrected form.
  - (2) The factor 2 and q=2 rest on |v||ω| ≤ a1d1Ŵ^-4 ≤ a1d1(1+r)^-2. This is valid only on R0<r<R, i.e. D-in; it is inherited, and the file's wording glosses over it.
  - (3) Withdrawing K_ext=2.4 and "≲0.02" was already demanded by ff3-lemmaA. This item adds no new closure beyond recording R2 → A0 in ASM terms.
  - (4) The constants are double-precision values, not intervals, and there are no Re=50 values of a1, d1.
- R2 status: CLOSED modulo the D-ext caveat on the outer layer. b_in, η_in and the DtN constants are unchanged. No MORNING_RUNS entries were added, so there is nothing to approve.

## mid-k0grad-fix (mid_k0gradfix_) — C2 sanity grid redone in log-space
- Defect confirmed: mid_k0grad_consts.py H() forms exp(-a d) (underflows to 0) times exp(a d/2) (overflows) -> 0*inf = NaN; it printed "true sup nan". The 20.2/23.3 figures in mid_k0grad_GRADOUT.md §1/§4 were thus NOT backed by the shipped script.
- Fix: mid_k0gradfix_grid.py combines the exponent to exp(-a d/2) (k0e/k1e scaled Bessels already carry e^{-a|z|}). 0 NaNs. Output (float, NOT interval; grid r in [r0,1e5] geomspace 400, theta 4002 pts refined near 0):
  r0=0.5: sup 23.344 (at r=0.5, th=0.90, ad=2.38) vs C2=126.75
  r0=1  : sup 21.798 vs C2=110.65
  r0=100: sup 20.222 (at r=100, th=0.063, ad=2.5) vs C2=81.57
- Verdict: numbers 20.2/23.3 REINSTATED as float grid sanity (now reproducible); still ESTIMATE, not a proof; the rigorous content remains the hand bound C2 (unaffected). Looseness factor ~4-5.4x. Hessian formula cross-checked by finite differences in old script (H11, H12 agree to ~1e-6 rel).

## mid-T2-regularity (mid_T2reg_) -- mid_T2reg_LEMMA.md -- awaiting referee
- PROVED (pure math, no compute): Lemma T2. An NK zero x* in the R-b X (rho=1) gives a classical solution: u,p in C^inf(Dbar x R), u real-analytic in t, pointwise NS, single-valued p, no-slip, and |u-e1| <= (a0+a1)(1+r)^{-1/2}.
- Time regularity: F without the phase row commutes with the shift S_tau, and DF(x*) is invertible (A injective, p(r)<0). The analytic IFT then puts S_tau x* on an analytic curve parametrised by the phase functional, which is a trig polynomial in tau. So tau -> S_tau x* is analytic into X, which gives exponential decay of the harmonics (a posteriori rho>1). No global parabolic time-regularity is needed.
- Pressure: de Rham on 𝒟. The circulation obstruction c_k vanishes: for even k (including 0) by Fix(S) parity, for odd k by decay (c_k = O(rho^-sigma)). This needs sigma>0 and the weight Ŵ²V on v_{k≠0}.
- Space: Stokes/GT local bootstrap per harmonic up to the wall, with k-uniform constants and polynomial k-weights.
- Norm facts used: Wiener l1 structure plus shift isometry; a0, a1 (continuity up to the wall, decay); sup bounds from e and d; F bounded quadratic; the phase row uses only k=±1. b, the graph term and all constants are unused.
- FLAGS: (H0) the DtN must encode the full nonlinear exterior; a linear Oseen closure for r>R makes T2 FALSE. The uncapped §8.4 k≠0 weights (W|grad psi_k|) do not exclude odd-k circulation. ASM_THEOREM §2.1 has the omega_k x2-parity swapped (typo). Galdi Ch. IV theorem numbers still to be pinned.
- No MORNING_RUNS entry.

## mid-k0-cylcorr — ACCEPTED_WITH_CAVEATS (referee)
Checked by hand (not interval arithmetic):
- Lemma S0: I recomputed L(1+d)^{-1/2} = (1/r)[-f'(d+ν) - 2νd f''] = (1+d)^{-5/2}(2r)^{-1}[d²+(1-2ν)d+ν]. Correct. On r=R, (1+R)^{-1/2}S0 = 1/W exactly.
- Lemma B, lower bound: I checked the pairing z1(ψ)+z1(-ψ) = 2R cosθ(1-cosψ) ≥ -Rψ², the chord bound |z| ≤ Rψ, the substitution u = aRψ (R dψ = 2ν du, which gives the prefactor 2/π), and κ. Correct.
- Lemma B, upper bound: I checked the far-field inequality d(x) ≤ 2d(z)+R²/|z| (via the sqrt expansion and AM-GM), the Φ bound (4πν|z|)^{-1/2}e^{-ad}, √(1+2d)e^{-ad} ≤ 1 for a=12.5, and D(φ). Correct. The crossing argument is valid: f0 is increasing, and g is decreasing because its d/dt log is negative.
- Lemma H: I checked that e^{ax1}K_m(ar)e^{imθ} solves Lω=0 (because 2aν=1). K_m/K0 is decreasing, as the classical result says. The α normalization matches mid_extdebyenorm §1 at k=0 (ζ0 = aR = z). C_H is correct.
- Theorem C: follows by the triangle inequality, because e(ω0) already includes r=R.
- Re-ran the table (mpmath, <1 s). All entries for κ, K0, Q, t*, C_B, floor and C_H reproduce. The analytic Q is confirmed as an upper bound on the quadrature value (50.5/77.2/117.8/179.0).
Caveats and errors:
1. The headline quotes R=200, but the adopted DtN radius in mid_extdebyenorm is R=25. The operative values are therefore C_B=18.10 and C_H=5.10. The quoted 3.41e4 must be recomputed with C_Φ C_tot evaluated at the actual R. It is not established that 1234.4 is the R=25 value.
2. Notation clash in §4: "d = sup W³|ω₀|" reuses both d and ω₀ with different meanings. The bound W|h| ≤ W³|h|/(1+R) itself is fine.
3. Lemma H is k=0 only, and it bounds W|ω| only. Output rows W²|∇ω| and W|∇ψ| are not covered. The Ŵ-cap redo of Q is open.
4. Floating-point constants: the margins are large (κ ≈ 1), so rounding is harmless. Still not interval-certified.
5. Existence and continuity of ω_c up to r=R are assumed as standard (Finn/Galdi). This is acceptable as a citation, but the citation should be pinned.
Recommendation: adopt the α route (Lemma H). The Dirichlet route (Theorem C) stays a proven fallback.
MORNING_RUNS: this item added no entries, so there was nothing to review.

## mid-asm7-R2-patch (mid_asm7_) — awaiting referee
File: mid_asm7_LEMMA_A_LEAF.md. Replacement leaf for ASM_THEOREM §7 R2 / N5.6 Lemma A.
- PROVED: two-layer form sup|u| ≤ 2a1d1K(2,R0) + a1²(K_Γ(R0)+K_Γ(R)) under D-in on the CLOSED annulus R0≤r≤R, f cut to R0<|y|<R (second layer at |y|=R from the sharp cut; drops only under D-ext).
- PROVED: Z0 derivative form has a factor 2 missing in FFA §4: 2[K(2,R0)(a1 d_h + a_h d1) + (K_Γ(R0)+K_Γ(R)) a1 a_h].
- "× b_in" is valid only once τ_R (sup u -> Y-norm DtN-row defect) is proved; flagged OPEN, not claimed.
- Numbers (double): K_Γ sum 4.001 (25/100), 3.606 (25/200), 2.240 (100/200). Consumers listed in the file §4 (ASM_THEOREM N5.6 + §5 I1/I2, ASM_K0 K0-Y/K0-Z/K0-Z2, ASM_LIPSCHITZ §6, MID_EXTERIOR A-op/A-res, R6).
- No MORNING_RUNS entry.

## mid-k0-budget (mid_k0bud_) -- mid_k0bud_BUDGET.md -- awaiting referee
- Couplings k=±1 -> 0 at R=200 (whole plane): e 24.57a1 (with the (1+R)^-1 gain), a0 793.6a1 (no gain), b0 1300max(ā1,b̄1)+66.7a1 (no gain on the F part). C_psi is flat in R, so R does not help.
- PROVED Lemma P (Perron-Frobenius): rescaling the X_0 rows cannot reduce the 0<->±1 loop gain below rho(Γ) >= Γ_aa ≈ 2e5·ō1 [INDICATIVE]. So the Z_0 (perturbative) route FAILS at R=200 for every choice of weights. The coupling must go into A (compulsory).
- PROVED (bump construction L_j=4^j, rho=L^1/2, amplitude L^-3/2): the k=0 quadratic om0·grad psi0 has infinite V-norm Lipschitz constant on X_0 (grows like L^{s-1/2} for a (1+r)^s weight). So the V-fed a0 row does not close at ANY R.
- PROPOSED fix: feed the psi row from the Lamb/velocity-flux form f = curl div T, with Y norm sup W^2|T|. Then the quadratic term is <= a0^2 and the coupling is <= 2a1·a(h). A new constant C_T is MISSING.
- ESTIMATE: NK cap ~1e-8 with no cylinder factor (closes at the 1e-10 target). If the gradient rows carry (1+C_B) = 27.6, the cap is ~1.5e-11 (fails by about 1 decade).
- No MORNING_RUNS entry.

## mid-lemA-interval (mid_lemA_int_) -- mid_lemA_int_BOUNDS.md -- awaiting referee
- PROVED (hand, directed rounding; pi<=355/113, squared-check sqrt majorants, atanh-series ln bounds with tail): N_k<=7.2627, P_2<=1.5707965, wake<=20.828762 (=6.63pi), K(2,25)<=0.906727<=0.9068, K_G(25)<=2.683262, K_G(100)<=1.318059, sum<=4.001321<=4.01.
- NOTE: true sum is 4.0013 > 4.00; cite 4.01 (or 4.0014), not "4.00".
- Cross-check: mid_lemA_int_check.py (exact Fractions, ms), asserts both targets. Formulas inherited from FFA Lemma A0 with its caveats. No MORNING_RUNS entry.

## mid-vort-trace — ACCEPTED WITH CAVEATS (referee)
Verified by the referee (by hand):
- Lemma D: ikΩω = div(ν∇ω − e₁ω), tested against φ ∈ D^{1,2}_0(E), gives ‖∇ψ_ω‖ ≤ τ⁻¹(ν‖∇ω‖+‖ω‖). Correct.
- Lemma E: the real part gives νb² ≤ N. The imaginary part plus Young gives a² ≤ 2γN/τ with γ = 1+1/(2ντ). N ≤ αa+βb with α = τ‖ℓ‖+‖∇ℓ‖ and β = ν‖∇ℓ‖. Hence √N ≤ S. Correct.
- Lifting integrals: ‖ℓ‖² = G0²(RL/3+L²/12) is exact. ‖∇ℓ‖² ≤ G0²(R/L+1/2)+G1²L/(3R) is correct, using χ²/r ≤ χ²/R.
- Re-ran mid_vtrace_consts.py (<1 s). It reproduces the table exactly. The optimal L (0.16–2) is inside the scanned grid.
- Cut/Keep: confirmed against ASM_SCHUR §4 (lines 84–100). Δ_R enters only a and g_B via 1/(1−a_Rη_ext). ASM_ETACOUP line 10 has T_m with m ∈ {0,±2} only. The zero-count finding and the new m = ±1 flag are both correct.
- Norms: ψ and ω are both X-unknowns (ASM_THEOREM §8.2, line 301). So bounding by ‖ω_{p,k}‖_{ℓ¹_ρ} is legitimate, and Thm V is stated in the same V-norm ‖∇w‖_{L²(D)} as Thm C/X.
Caveats:
1. "C_ω decreasing in |k| since every factor decreases in τ" is FALSE as stated: α = τ‖ℓ‖+‖∇ℓ‖ increases in τ. After dividing by τ (and minimising over L), C_ω is observed to decrease on the tabulated k, but this is not proved. Fix: take the sup over |k| ∈ [k₀−K, k₀) explicitly (at most K values), or prove monotonicity at fixed L. For fixed L, C_ω/…: w/τ and ν·gw/τ are each O(τ^{-1/2}) plus decreasing terms. That is easy, but it is not written.
2. The ĉ_E sum ‖ψ_p‖+‖ω_p‖ must match how ‖p‖_P combines the ψ and ω blocks. If P uses a max, a factor 2 may appear. Check against ASM_THEOREM §8.2.
3. (H_ω), and the model that the exterior ω solves the constant-coefficient Oseen equation, are part of the ansatz definition (mid_ntx). They are not a property of the true nonlinear orbit. The x̄-perturbation lives in Δ_R, consistent with Keep/Cut′.
4. The C_ω values are floating-point, not interval. The G1 constant is inherited from mid_ntx §2(d).
5. The B-side mirror (P←Q, r>R) under Keep is MISSING. Until it is written, only Cut′ is complete, and Cut′ inherits the failing η_coup.
No MORNING_RUNS entries were added; none to review.

## mid-cylcorr-R25 (mid_cylcorr25_) -- mid_cylcorr25_R25.md -- awaiting referee
- Fixes caveat 1: C_Phi*C_tot at R=25 is 1242.15 (C_N(25)=25.249, T=0.54167), not 1234.4 (that is R=200). R=50 value 1237.8 reproduced as a check.
- PROVED Theorem C @R=25: e <= 19.10[1242.15 G + 8.06|D|] + 18.10 sup W|h| <= 2.3725e4 G + 153.95|D| + 0.6962 d_int.
- PROVED Theorem C-alpha @R=25 (Lemma H, C_H=5.1011): e <= 1242.15 G + 8.06|D| + 5.1011||alpha||_l1. Convention: alpha are the I1 coordinates of the homogeneous remainder omega_0 - omega_P, not of the whole field.
- A-block: the k=0 e-row gains +5.1011*(alpha-row of A) additively, and the (1+C_B) factor is deleted. The alpha-column carries 5.1011 w_e/w_alpha into the e-row; w_alpha >= 5.1011 w_e makes it <= 1.
- Fixes caveat 2 (notation): omega_P = whole-plane potential, omega_0 = k=0 harmonic, d_int = sup_{r<=R} W^3|omega_0|, D = mass.
- Float only (1 s mpmath eval of the accepted ASM_K0F formula). OPEN: gradient rows, k!=0 Lemma H, W-hat-cap redo, numeric alpha-row norm. No MORNING_RUNS entry.

## mid-cylcorr-cap (mid_cylcorrcap_) -- mid_cylcorrcap_LEMMA.md -- awaiting referee
- PROVED: under the cap (hard min(d,h) or smooth h·tanh, h=1), barrier (i) f₀, κ and K₀ are unchanged. The capped S barrier is 1/Ŵ exactly on r=R (hard cap: min of supersolutions; smooth cap: explicit L S_h>0).
- PROVED: Q changes to Q̂ ≤ 2ℓ+2Rβ+(2πR−2ℓ−2Rβ)/√(1+ŝ(h)). Ĉ_B = 32.63 (hard) / 34.39 (smooth) at R=25, against 18.10 uncapped; it grows like √R (90.8/96.3 at R=200). The Lemma B constant is NOT unchanged.
- PROVED: Lemma H C_H is UNCHANGED (Ŵ ≤ W) and sharp to 4e-4 (the wake-axis point gives √(1+R)): 5.1011 at R=25. The α route is unaffected.
- Float evaluation only (script <2 s). No MORNING_RUNS entry.

## mid-cylcorr-grad (mid_cylcorrgrad_) -- mid_cylcorrgrad_LEMMA.md -- awaiting referee
- PROVED Lemma HG (k=0, alpha route, termwise ladder D±=∂1±i∂2, convexity of K_nu in nu, Segura K_{m+1}/K_m bound [CITED]): sup W²|∇ω_c| <= Σ|α_m|(A_|m| + B q_|m|(aR)). At R=25: B=11.62, A_m=(1+1/R)[(m+½)+(m+½)²/(2aR)]/c8, total 12.16 (m=0), 39.06 (m=24). Grid check: 11.54 and 25.00.
- NOT uniform in m (the growth ~|m| is real): the gradient row needs weighted ℓ¹ (w_m ≈ 12.2+1.08|m|); the tail must control Σ|m||α_m|.
- W|∇ψ|: the alpha coordinates cannot give it (harmonic part plus a non-invertible ∂1). PROVED in Lamb-Oseen coordinates u=∇φ+ν∇χ−χe1: W|w| <= C_H·½√((1+q)²+q²)·‖β‖ (5.71–5.98 at R=25), harmonic 36.41Σ|γ_m| + 0.2318|Γ|. Design decision needed.
- Float only; check script mid_cylcorrgrad_check.py (~10 s). No MORNING_RUNS entry.

## mid-cylcorr-kne0 (mid_cylcorrk_) -- mid_cylcorrk_LEMMA.md -- awaiting referee
- PROVED Lemma HK: for |k|≤5, 1≤|m|≤24, r≥R=25, 0≤Ω≤0.40: |K_m(β_kr)/K_m(β_kR)| ≤ 1.0607·|K_0(β_kr)/K_0(β_kR)|, via the Gamma-mean representation K_m(ζ)=√(π/2ζ)e^{-ζ}E(1+U/2ζ)^{m-1/2}, with explicit upper and lower bounds on F_m. This also gives a lower bound on |K_m(ζ_k)| (≥0.975√(π/2|ζ|)e^{-Reζ}·...), which closes the OPEN item in mid_extdebyenorm I4.
- Constants: closed forms evaluated in mpmath (mid_cylcorrk_const.py, <1 s), not Arb. OPEN: sup-W of the K_0 envelope at k≠0; gradient rows. No MORNING_RUNS entry.

## mid-vtrace-mono (mid_vtmono_) -- mid_vtmono_LEMMA.md -- awaiting referee
- PROVED Lemma M: at fixed L, C_ω(k,L) = (S/τ)(√ν+q)+(νD+L0)/τ with q=√(2/τ+1/(ντ²)) and S/τ=(L0+D/τ)q+√ν D/τ, so it is strictly decreasing in τ. Hence inf_L C_ω is nonincreasing and the sup over [k0−K,k0) is attained at k0−K. This fixes caveat 1 of mid-vort-trace.
- VERIFIED (mpmath.iv, directed rounding, <2 s, mid_vtmono_interval.py): at |k|=30, C_ω ≤ 7.0517 for (R,M)=(100,30) and ≤ 3.5526 for (25,24). The table also covers |k|=25..36. k0−K=30 is assumed; the script re-runs for other values.
- No MORNING_RUNS entry.

## mid-k0-Fnorm — ACCEPTED_WITH_CAVEATS (referee)
Checked by referee:
- Re-derived the kernel. With ω = e^{az1}φ and a − νa² = νa² (a = 1/2ν), β² = a² + iκ/ν. Correct.
- The subadditivity d(y+z) ≤ d(y)+d(z) gives (1+d(x)) ≤ (1+d(y))(1+d(z)). Correct. The Region A/B ratios follow from it.
- Bessel monotone bounds: |K_m(ζ)| ≤ K_m(Re ζ), and the K1−K0 integrand is ≥ 0. Correct.
- The split of ∂1 cancels the O(a) term. Correct.
- Re-ran mid_k0F_consts.py and mid_k0F_sanity.py. They reproduce C_grad ≤ 466.7 (at L~205), tail ≤ 3.93, M1 = 340 hand / ~110 true, and hand/true ratios of 2.0–6.2 (always above the true value).
- Lemma 1 is correct. Its weights match (W·W² = W³).
- The R-b statement (σ ≥ 1/2) is correct as a failure of the norm inequality.
Caveats / not verified:
- C1: C_grad, M1 and the tail are float quadrature, not interval arithmetic. S(ℓ) takes its sup over d on a float grid, not rigorously. The whole C_grad bound is therefore NOT yet rigorous.
- C2: Lemma 1 keeps only the j = ±1 harmonics of v̄. If the orbit has |j| ≥ 2 content, then F needs Σ_j ρ^{-|j|}-weighted orbit numbers ā_j, b̄_j. The stated inequality is then incomplete. This must be stated explicitly: either ρ-summed orbit norms, or a proof that the truncation is exact for the ansatz.
- C3: whole plane only. Lemma 2 uses the whole-plane Φ_k, but F lives on r ≥ R. The cylinder/DtN correction for the k≠0 exterior problem is MISSING.
- C4: the ESTIMATED true value C ≈ 150 must not be used anywhere. The budget must use 467 until an interval bound replaces it.
- C5: |k| ≥ 2 constants are only asserted to be smaller (δ larger). This is plausible but not tabulated.
No MORNING_RUNS entries were added, so there was nothing to approve.

## mid-etacoup-m1 (mid_etam1_) -- mid_etam1_LEMMA.md -- awaiting referee
- PROVED: the ASM_ETACOUP §2 proof does not depend on m (it uses only div v̄_m = 0). So the m=±1 terms add w·[(M1+S)A_{±1}+M0 G_{±1}], with weight factors 2ρ (m=+1) and ρ⁻¹ (m=−1). The row (k,m)=(1,1) hits column 0 and needs A_1^{(1)} = sup W²|v̄_1|.
- Corrected at ρ=1, k=1: η ≤ (M1+S)(A0+2A1^{(1)}+A1+4A2) + M0(G0+3G1+4G2), with M0=490 and M1+S=580 at R=200.
- REFUTED "vanish or absorbed": the terms are nonzero, and k←k∓1 is Floquet coupling, which a k-diagonal DtN cannot absorb. |m|≥3 is also absent from ASM_ETACOUP (flagged).
- ESTIMATE: the dipole tail makes A_1^{(1)} ~ 2D_1 = O(1), and it does NOT decay in R. G_1(200) is comparable to G_0 (indicative). The correction only worsens the existing failing verdict.
- No computation run. No MORNING_RUNS entry.

## mid-vtrace-Pnorm (mid_pnorm_) -- mid_pnorm_CE.md -- awaiting referee
- VERIFIED (source): ASM_THEOREM §8.2 is additive and leaves the P-block choice open. MID_NTP ratifies the SUM norm ‖p‖_P = ‖ψ_p‖+‖ω_p‖ (ℓ¹_ρ), consistent with ASM_SCHUR §5.1.
- PROVED: in the sum norm, a‖ψ‖+b‖ω‖ ≤ max(a,b)‖p‖_P, and this is sharp. So ĉ_E = 2A_u^E ρ_t^{−(k₀−K)}·max(C_E, C_ω(k₀−K)). The band sup is at k₀−K by Lemma M. Thm V's C_E+C_ω is valid but loose (it is sharp only for a max norm). "2·max" is never sharp.
- Numbers: max = C_E = 20.0 (R=100,M=30) and 16.4 (R=25,M=24), vs 27.05 and 19.95 before. C_ω is interval-bounded; C_E is floating.
- No computation, no MORNING_RUNS entry.

## mid-k0grad-fix — ACCEPTED_WITH_CAVEATS (referee)
Verified (re-run, seconds): mid_k0gradfix_grid.py gives nan=0 and sup 23.344 (r0=0.5), 21.798 (r0=1), 20.222 (r0=100), each attained on the inner circle |z|=r0 at ad~2.4-2.5; hand C2 = 126.75/110.65/81.57, so C2 dominates the grid (looseness 4-5.4x). Algebra of fix (e^{-ad}e^{ad/2}=e^{-ad/2} with k0e/k1e absorbing e^{-a|z|}) is correct. Independent referee check: finite-difference Hessian of Phi=(a/pi)e^{a z1}K0(a|z|) at z=(0.3,0.6) gives the same weighted op-norm as Hs (15.6888 vs 15.6888 after the a/pi normalization, matching CPhi=4.573a/pi in the old script) -> no norm/normalization mismatch.
Caveats: float grid only, capped at r=1e5, theta grid finite; rigorous content remains the hand bound C2 only. mid_k0grad_GRADOUT.md §1/§4 still cites the NaN-producing script; must cite mid_k0gradfix_grid.py. No MORNING_RUNS entries added (none to review).

## mid-vtrace-Bmirror (mid_bmir_) -- mid_bmir_MIRROR.md -- awaiting referee
- PROVED Lemma E_f: L_kω^f = ∇·F with zero trace gives ‖∇ω^f‖ <= ‖F‖/ν and ‖ω^f‖ <= s‖F‖, where s = √(2γ/(τν)) and γ = 1+1/(2ντ).
- PROVED Lemma D_f: ‖u^f‖_{L²(E)} = ‖∇ψ^f‖ <= C_ψ‖F‖, where C_ψ = (2+s)/τ. There is no weight and no e^{R/2ν}.
- PROVED Thm M: the DtN-row defects Φ and Ψ are weak conormal functionals, independent of the lifting. They satisfy |Φ| <= ‖F‖(K_ω⁰G0+K_ω¹G1) and |Ψ| <= ‖F‖(K_ψ⁰G0+K_ψ¹G1). Also ‖F_k‖ <= (A_u^E+A_ω^E)‖q‖_W, using the tail in L² only.
- Keep bookkeeping: each r>R entry is counted exactly once. P×P goes to Δ_R, Q<-P to ĉ_E (Thm X+V), P<-Q to b̂_E (Thm M). Q×Q is in d.
- Numbers (float, band |k|=29..35, sup at 29): C_ψ = 0.460 and s = 3.10. K_ω⁰ = 201 and K_ψ⁰ = 18.1 at R=100. K_ω⁰ = 101 and K_ψ⁰ = 9.1 at R=25.
- ASSUMED: the implemented DtN rows are the weak-conormal transmission rows. This needs checking against ff_/ccert_.
- mid_bmir_consts.py ran in <1 s. No MORNING_RUNS entry.

## mid-k0F-harmonics (mid_k0Fh_) -- mid_k0Fh_HARMONICS.md -- awaiting referee
- Addresses caveat C2 of mid-k0-Fnorm.
- PROVED (Lemma 1', all harmonics j∈J, ρ≥1), with â=max_j ρ^{-|j|}ā_j and b̂ likewise:
  - F_0 ≤ â·b + a·b̂ ≤ abar·b + a·bbar.
  - Σ_k ρ^{|k|}F_k ≤ abar·b + a·bbar (Young on ℓ¹, ρ^{|k|} ≤ ρ^{|j|}ρ^{|k-j|}).
- The old bound 2(ā1 b + a b̄1) is correct but a factor 2 loose.
- The Ω-term vanishes at k=0.
- GRADOUT consumes the pointwise k=0 scalar F_0, not the ρ-summed Y norm. Its coefficient is 650·max(â, b̂).
- FLAG: if j=0 (u_s−e1) is not absorbed into the k=0 operator, then ā_0 and b̄_0 = O(1) dominate. This is asm_'s call.
- No computation run. No MORNING_RUNS entry.

## mid-T2-regularity — ACCEPTED_WITH_CAVEATS (referee)

Referee checked every step of mid_T2reg_LEMMA.md by hand. Nothing was run, and nothing was needed. No MORNING_RUNS entry was added, so there was nothing to approve or reject.

VERIFIED (the mathematics is correct under (H0)–(H3)):
- Step 1 (time analyticity via the analytic IFT).
  - DF(x*) is an isomorphism: A·DF is invertible by the Neumann series, so DF is injective; A injective then gives DF surjective.
  - F̃ commutes with S_τ: the rows are k-diagonal or convolutions, and D sees only k = 0.
  - ℓ is linear and sees only k = ±1. ASM_THEOREM:77 has F_phase = Im⟨ω₁, ω̄₁⟩ with ω̄₁ a fixed reference, so it is linear. Hence g(τ) is a trigonometric polynomial.
  - The group property plus the isometry give a uniform strip.
  - In the Wiener norm with ρ = 1, ‖∂_τⁿ S_τx*|₀‖_X = Σ|k|ⁿN(x*_k) exactly. So the Cauchy estimates give exponential decay in k. Correct.
- Step 2 (pressure). Rechecked the parity computation: c_k = −(−1)^k c_k, which forces c_k = 0 for even k and gives no information for odd k, as stated.
  - Odd-k decay: every term of ⟨G_k, ηe_θ⟩ is O((1+r)^{−1−σ}), so c_k = O(ρ^{−σ}).
  - This uses Ŵ ≥ (1+r)^{1/2}. Consistent with ASM_NORM_RB (a₁ in Ŵ²V; e in Ŵ).
  - The de Rham single-valuedness criterion is correct for the doubly connected 𝒟. Minor: Step 2 cites Step 3 for the W^{-1,q} regularity of G_k, but distributional de Rham does not need it, so this is not circular.
- Step 3: the per-harmonic local Stokes bootstrap has k-independent constants (ikΩu_k is treated as data), and the induction on (m, s) is sound.
- The flags are correct: the uncapped §8.4 option allows Γ_k/r velocities; ASSEMBLY_LOG line 89 is circular; the §2.1 parity typo.

CAVEATS (these block calling T2 PROVED in the theorem file):
1. (H0) IS CURRENTLY FALSE AS WRITTEN. ASM_THEOREM §2.3 (line 76) says "far-field closure: exact Oseen DtN at r = R". That is the linear closure the lemma says makes T2 false. There is also a domain/norm mismatch. N5.6 says the certificate lives on 1 < r < R with DtN. Then X consists of fields on the annulus, not on 𝒟. But the lemma's (X2) decay, part (c), and the odd-k circulation argument (annuli A_ρ with ρ → ∞) all need X on all of 𝒟. So T2 as proved applies to a formulation posed on all of 𝒟 with weighted norms (the R-b norms are weighted by Ŵ to infinity, which suggests this). Otherwise it needs an extra exterior lemma: the exterior NS problem in r > R with the Dirichlet trace from x*, solved including the nonlinear term, glued C^∞ across r = R. Precisely one of these must be fixed in ASM_THEOREM.
2. The Galdi Ch. IV theorem numbers are unpinned (cosmetic).
3. (H2) and (H3) are imported from other leaves (the Fix(S) construction and the Ω enclosure). That is fine, but they must be listed as dependencies of T2 in the tree.

## mid-k0F-interval (mid_k0Fi_) -- mid_k0Fi_INTERVAL.md -- awaiting referee
- PROVED: analytic replacements for every float step of mid_k0F Lemma 2: Lemma S (sup over d attained on [0,1]; log-derivative < 0 for d>=1; rigorous cell max), Lemma E0 (rho<1e-6: P<=Cs rho^{-1/2}), Lemma T (rho>2.5e4: P<=Kt e^{-delta rho}, truncation <= 4.2e-62*w), Lemma N (upper sums), Lemma TA (L>6e4 tail, A decreasing for L>700). All rho/N integrals are upper Darboux sums with factor-wise monotone majorants.
- FLOAT PREVIEW of the same code (not rigorous): C_grad(+-1) <= 404.0 (300 L-brackets; worst L~210), M1 <= 343.04, tail B <= 3.961, A <= 3e-71.
- Rigorous iv run PROPOSED in MORNING_RUNS (mid_k0Fi_cert, ~5 min); only a 3-s coarse iv smoke test was run.
- Remains: Omega as certified interval (one-line change); whole plane only; |k|>=2; C2.
- Files: mid_k0Fi_INTERVAL.md, mid_k0Fi_cert.py.

## mid-k0F-exterior (mid_k0Fx_) -- mid_k0Fx_EXTERIOR.md -- awaiting referee
- Addresses caveat C3 of mid-k0-Fnorm.
- PROVED the Green representation on Ω = {r > R−1}. The overlap circle lies inside the certificate annulus, so |x−y| ≥ 1 for r ≥ R. The circle at infinity drops out because δ > 0 for k ≠ 0.
- PROVED a new cancellation-preserving Hessian bound: 2πν|∇²Φ_k| ≤ (κ'+a√(2d/ρ))²K₀ + 2a|β|(K₁−K₀) + 2|β|K₁/ρ.
- PROVED the weight transfer W²(x) ≤ W²(y)(1+|z|/R)(1+d(z)).
- THEOREM: sup_{r≥R} W²|∇ω_k| ≤ C_grad·sup_{r>R−1}W³|f| + T_A·D0 + νT_B·D1, where D0 and D1 are sup W²|ω| and sup W²|∂_rω| on r = R−1.
- NUMBERS (float): at R=200, k=1: T_A = 19.89, νT_B = 0.680. At k=2: 18.40 and 0.626. At R=100, k=1: 19.41 and 0.654. The maximiser is on the wall at θ ≈ 80°. The correction is O(20), well below C_grad = 467, and it does not decay in R.
- DEPENDS: the certificate annulus must reach R−1 and contain W²|∇ω| (D1). Without the overlap, the strip R ≤ r < R+1 needs a boundary Schauder bound, which is not provided.
- Files: mid_k0Fx_EXTERIOR.md, mid_k0Fx_consts.py, mid_k0Fx_refine.py (each runs in seconds). No MORNING_RUNS entry.

## mid-asm7-R2-patch — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
- VERIFIED (1 s): recomputed K_Γ(25), K_Γ(100), K_Γ(200) = 2.6833, 1.3181, 0.9223. The sums 4.001, 3.606 and 2.240 are correct. K(2,R0) values match the mid-lemmaA-geom check.
- Proof re-read:
  - Lamb split: fine.
  - E∗∇ = 0 applied to 1_A φ: fine. 1_A φ is compactly supported BV, and the identity holds distributionally.
  - The two single layers with |φ| ≤ a_a a_b/(1+ρ): fine.
  - The layer bound needs only ρ ≥ 2: fine.
- NOT NEW: (A-bil)/(A-quad) with K_Γ(R0)+K_Γ(R) is exactly FFA2_LEMMA_A §1 (ff3-lemmaA-fix, ACCEPTED). This item only repackages it as an ASM leaf. That is legitimate, and the file cites the source.
- NEW and ACCEPTED:
  - The factor 2 in (A-Z0). DF of B(v1, conj v1) is B(h1, v̄₋₁) + B(v̄1, h₋₁), which gives two terms. FFA §4 / FFA2 §1 print only one.
  - The consumer list in §4, including the warning against double-counting with MID_EXTERIOR A-op.
- CAVEATS:
  - (1) The Z0 line replaces (a1 d_h + a_h d1) by (a1 + d1)‖h‖_X. This assumes the X-norm dominates both seminorms a_h and d_h with weight 1. No X-norm definition was cited for this, so it must be checked against the X weights in ASM_THEOREM, especially if X uses κ_W-type scalings.
  - (2) B_in = 29.3 is the old-norm value with the wrong norm pair (ASM_K0 M5). No numeric Z0 is implied, and the file honestly says so.
  - (3) τ_R is the real open gap, so "× b_in" is not yet valid. I agree with the file.
  - (4) The claim "the r = R log gap is closed by A0 uniformity" covers sup|u| only. It does not cover ∂_r u at r = R, which τ_R needs.
- Errors: none found in the math.

## mid-k0F-k2 (mid_k0F2_) -- mid_k0F2_KMONO.md -- awaiting referee
- FOUND: the pointwise hand bound (ii) is NOT monotone in k. At rho=1, d=0 the ratio k2/k1 is 1.41, because kappa' and |beta| grow with k. So "C_grad(|k|>=2) <= C_grad(1) by monotonicity" is false as a proof route.
- PROVED (Lemma U): for all k >= 8, C_grad(k) <= D(k) = max(2M1b, 1.089M1b + Ab). This is a closed form, decreasing in k, and valid for all L (no separate tail). Float values: D(40) = 461, D(64) = 142, D(k) -> 0.
- FLOAT table (mid_k0Fi majorant with k substituted, k = 1..40): 404.0, 261.6, 206.1, 202.5, ..., 50.8. It is strictly decreasing.
- Net: sup_{|k|>=2} C_grad <= 461 (k>=40 by Lemma U, k<=39 by the table <= 261.6), which is <= 467. The rigor of the table for general k requires rechecking mid_k0Fi Lemmas S and TA at k <= 40.
- Files: mid_k0F2_KMONO.md, mid_k0F2_uniform.py, mid_k0F2_table.py. Total run time about 10 s. No MORNING_RUNS entry.

## mid-k0-budget — ACCEPTED WITH CAVEATS (referee)
Rechecked (float, <1 s): 2·396.8 = 793.6; 6708·2/201 = 66.75, so the G-part of the b0 row matches a (1+R)^-1 gain; 1300 = 2·650 matches F <= 2max(ā1,b̄1); 1/(2·7e3^2) = 1.02e-8; 7e3·27.6 = 1.93e5, which gives a cap of 1.34e-11 (the file says 1.5e-11; the conclusion is unchanged).
VERIFIED by hand:
- §3 bump construction. With W ~ L lateral: W|om| ~ L^-1/2, W^2|grad om| ~ 1, and W|grad psi| ~ 1 (zero-mean dipole, so psi ~ Aρ^2). The cross-bump tails satisfy W|grad psi_j| <= L_j^{1/2}/d, which is summable. The quadratic term has V ~ L·L^2·A^2ρ = L^{1/2}, which diverges. Verdict 2 holds, but only as a statement about the V data norm, not about the operator.
- §2 Lemma P. inf_D ||DΓD^-1||_∞ = ρ(Γ) >= max Γ_ii. This is correct as an infimum; equality needs irreducibility, which is not needed here. CAVEAT: the lemma shows that this bounding scheme with the stated row majorants fails. It does not show that the true loop operator has norm >= 1. Γ_aa ≈ 2e5·ō1 is INDICATIVE, because c_{n0}^{(a)} was not derived. Conclusion ("DE into A" is compulsory) accepted, consistent with NIGHT_LOG l.127 and ASM_K0CYL §5.
- §4 identity. om v^perp = div(v⊗v) − grad|v|^2/2 when div v = 0. The Lamb form is correct up to sign convention. The quadratic term <= a0^2 and the coupling <= 2a1·a(h) are correct.
NOT verified / errors:
- E1 (naming): "C_T" clashes with the assembly A2 C_T (ASSEMBLY_LOG M8) and with MIDDLE_LOG l.829. Rename it C_Lamb.
- E2: the kernel sketch for C_Lamb (the Farwig pairing, the L^-1/2 lateral test) is an ESTIMATE, and the wake-direction test was not done. The ~1e2–1e3 figure is an analogy only. C_Lamb may dominate B_0, so the "closes at 1e-10" branch of §5 is conditional on C_Lamb <= ~7e3.
- E3: §5 treats B_0 as the max row constant. In fact ||A|| is at least that, and the Lipschitz constant of the quadratic term in the new norms (G: e·a0, F: a0·b0, T: a0^2) was not multiplied in. It is an order-of-magnitude figure only.
- The claim that the drag wake gives V ~ r^{1/2} is an estimate, as the worker said.
MORNING_RUNS: no entries added by this item; nothing to mark.

## mid-k0grad-sup-on-circle (mid_k0gradcirc_) -- mid_k0gradcirc_LEMMA.md -- awaiting referee
- PROVED (hand, Hankel/Watson remainder bounds DLMF 10.40(ii)): uniform bound ||D2Phi|| |z|^{3/2} e^{ad/2} <= B(a|z|) = 17.631[1.14602 + sqrt(2/zeta)(2.676+0.569/zeta) + 8.07/zeta] for all z. B is decreasing, so there is NO r cap. The exact limsup as |z|->inf is 17.631*4e^{-5/4} = 20.2054.
- Values of B: r0=0.5 -> 70.57, 1 -> 50.78, 25 -> 24.44, 100 -> 22.21, 200 -> 21.60 (old hand C2: 126.75 / 110.65 / - / 81.57).
- Ray monotonicity: NOT proved, and not needed.
- Float check (mid_k0gradcirc_consts.py, <5 s): max exact/B = 0.9999 over r in [0.5, 1e8].
- No MORNING_RUNS entry.

## mid-T2-circulation-alt (mid_T2circ_) -- mid_T2circ_LEMMA.md -- awaiting referee
- PROVED (negative): the uncapped §8.4 weights (W|grad psi_k|) do NOT force Gamma_k = 0. psi = a log r is admissible, and a time-harmonic Oseen field v_a driven by a grad(theta) gives a kernel direction of DF per odd k (existence of v_a is standard; its exponential vorticity decay is PLAUSIBLE). So a row is NECESSARY in the all-D uncapped formulation.
- PROVED: row G_k = nu \oint_{r=1} d_r omega_k dtheta = 0 (odd k only; even k vanish by x2-parity). The de Rham obstruction equals -G_k exactly (u=0 on the wall), so T2's pressure step needs no decay and no sigma.
- Weight mu = 1/(2 pi nu) = 3.979 gives ||G|| <= 1. The row is linear, so Z2 is unchanged. It adds no column (index +1 PLAUSIBLE). In the finite block, pair it with a log-mode basis direction or use a log-free basis without the row.
- With an exact single-valued-pressure DtN, the row is implied by the closure (tied to H0).
- No MORNING_RUNS entry.

## mid-lemA-interval — ACCEPTED_WITH_CAVEATS (referee)
Verified (re-done in exact Fractions by referee): closed forms from FFA_LEMMA_A l.43-44/93 at k=25/2 (N_k=1+(53/15)sqrt(pi); 4sqrt(pi k/2)=10sqrt(pi); ln 625=4ln5, ln 2500=2ln2+4ln5); all square-root majorants (by squaring); ln bounds (atanh tail); N_k<=7.2627, P_2<=1.5707965, wake<=20.828762, K(2,25)<=0.010744+0.895983=0.906727<=0.9068. Final K_G(25)<=2.683262, K_G(100)<=1.318059, sum<=4.001321<=4.01 are TRUE upper bounds.
ERROR (directed rounding, cosmetic but a rigor slip): the intermediate products are stated rounded DOWN: 10*1.77246*7.07107 = 125.3318873 (doc says "<=125.33186") and 10*1.77246*14.14214 = 250.6637746 (doc says "<=250.66372"). With the correct values the numerators are 139.529608 and 266.247791; 139.529608/52 = 2.6832617 <= 2.683262 and 266.247791/202 = 1.3180584 <= 1.318059, so the headline bounds survive, but mid_lemA_int_BOUNDS.md must be corrected (use 125.33189, 250.66378).
Not in scope / inherited: Lemma A0 validity (D-in only; D-ext outer layer open); a1,d1 at Re=50 absent. Use 4.01 (not 4.00) downstream. No MORNING_RUNS entries to review.

## mid-T2-cite (mid_T2cite_) — round 1 (awaiting referee) — mid_T2cite_NOTE.md (write-up only, no runs)
- Nečas (bounded Lipschitz, 1<q<∞) and Cattabriga/ADN global W^{m+2,q} Stokes (bounded C^{m+2} domain, 1<q<∞) stated with hypotheses; all SATISFIED by annuli, q∈(2,∞), k-independent constants.
- PROVED: cutoff+annulus reduction makes Step 3 rest on the global bounded-domain theorem only; small correction: RHS term ‖u_k‖_{W^{1,q}} → ‖u_k‖_{W^{m+1,q}} (supplied by H(m+1)).
- Exact theorem numbers (Galdi 2011 III.3.1, IV.4–IV.6.1; ADN II Thm 10.5; Nečas 1967 Ch.3 Lemma 7.1) are best recollection, marked VERIFY-NUMBER — not checked against the books.
- Proposed ASM_THEOREM §2.1 patch: even k ⇒ ω_k, ψ_k odd in x₂; odd k ⇒ even. Not applied (assembly file). No MORNING_RUNS entry.

## mid-T2-exterior (mid_T2ext_) -- mid_T2ext_LEMMA.md -- awaiting referee
- DECISION: option (b), reading G. F is posed on all of D = {r>1} with the R-b weights. F has NO rows at r=R. The Oseen DtN appears only in T_R = L_Utilde, i.e. inside A (D3, K0 M1, ASM_T2REG 3.1).
- PROVED:
  - Prop A: route (a) (nonlinear exterior + C^inf glue) requires the identity (Lambda^NS - Lambda^Oseen)(trace) = 0, which cannot be checked from the certificate. Otherwise the glued field has a vortex sheet. Dropped.
  - Lemma E1: Y embeds injectively in D'.
  - Thm E2: (H0) holds under reading G. T2 then applies verbatim, and the decay and odd-k circulation inputs hold on all of D.
  - Prop E3: the DtN is exact for L_Utilde (uses ASM_T2REG Lemma 3.2).
- PROVED (requirements on xbar):
  - Lemma E4: a jump in d_r omega_k at R is fatal in Y1 (k != 0). It is admissible in Y0 (k=0) at cost <= 4 nu R |J|. There is a C^1 corrector.
  - Lemma E5: closed-form zero-circulation trace row (Z_k): ikOm \oint v.e_th R + R\oint(om cos th - nu d_r om) = 0 for odd k. It is needed for xbar in X.
- ERROR FOUND: ASM_T2REG Prop 3.3's reason ("single layer not in sup Y") fails at k=0 under the flux-form Y0.
- Corrected text for ASM_THEOREM §2.3, N5.6 and NORM_RB (Y4)/(Y5) is in §5 of the file.
- ESTIMATE (float): local weight Ŵ^3V at r=R+1 is 2.85e3 (R=50) and 3.06e4 (R=200); the corrector costs ~1e-8 if |J| ~ 1e-12.
- MISSING: the interval J (N2e); forward confirmation of the (Z_k) closure and of the r>R residual; C_chi.
- No MORNING_RUNS entry.

## mid-cylcorr-R25 — ACCEPTED_WITH_CAVEATS
Referee re-checks (mpmath, <1 s, formula from ASM_K0F §3): T=0.54167, C_N(25)=25.2492, C_Φ·C_tot(25)=1242.12 (file's 1242.15 is slightly larger, so conservative); (1+C_B)·1242.15=2.3725e4, 19.10·8.06=153.95, 18.10/26=0.6962; C_H=√26/(1−1/2500)=5.1011 (a=12.5). All match.
Math: Theorem C (Dirichlet) proof is correct: at r=R, W|τ| ≤ W|h| + e(ω_P), and W²(R,θ) ≥ 1+R gives W|h| ≤ d_int/(1+R). Theorem Cα is a triangle inequality plus Lemma H (uniform in m, so the tail is covered). The d/ω₀ notation clash is resolved (ω_P, ω₀, d_int, D are now distinct). Caveats 1 and 2 of mid-k0-cylcorr are closed.
Caveats (not errors): (a) the §4 A-block entries are well defined only if X carries NO independent exterior k=0 vorticity unknown; the exterior field must be the derived quantity ω_P[g,D]+ω_c[α]. This must be stated as a convention in ASM_THEOREM, otherwise the rows are double-counted. (b) "w_α ≥ 5.1011 w_e costs nothing in Z₂" is not shown. Raising w_α rescales the I2 matching rows and the α-columns of Z₀/Z₁, and that trade-off has to be checked once the A_α block is known. (c) The numbers are floating-point, not interval arithmetic. (d) Inherited open items: the gradient rows, k≠0, the Ŵ-cap, and the Finn/Galdi citation. These are listed honestly in the file and are items in progress elsewhere (cap/grad/kne0).
No MORNING_RUNS entry was added, so there is nothing to approve.

## mid-asm7-Xweights (mid_asm7x_) — awaiting referee
File: mid_asm7x_XWEIGHTS.md. This answers caveat (1) of mid-asm7-R2-patch.
- PROVED: in the adopted X (R-b k≠0 weights, ρ ≥ 1), a_h ≤ α‖h‖_X and d_h ≤ δ‖h‖_X on r ≥ R0.
  - α = (2ρ)⁻¹(1+R0)^{−1/2−σ} and δ = (2ρ)⁻¹(1+R0)^{−σ}. The 1/2 needs real h; otherwise drop it.
  - So weight 1 is valid but loose, and no κ_W factor belongs at this point (κ_W goes into τ_R).
- Restated Z0^A ≤ B_in τ_R·2·max{α(K d1 + KΓ a1), δ K a1}.
  - At R0 = 25, σ = 1/4: α = 0.0434, δ = 0.221 (VERIFIED eval).
- OPEN: τ_R, B_in, a1, d1 (unchanged).

## mid-tauR (mid_tauR_) -- mid_tauR_DTN_DEFECT.md -- awaiting referee
- PROVED (hand): for u = E∗f (sharp cut at R, f ∈ L^∞), u and ∇u are continuous across r=R (no gradient single layer; the Lamb normal layer is a pure pressure jump). ψ-row defect = 0; ω Dirichlet trace continuous; only [ν∂_rω] = ±G_θ(R,θ), G = (a·∇)b+(b·∇)a.
- PROVED: exterior exactness (Graf addition for K0): if supp f ⊂ B_{R1}, R1≤R, ∂_rω⁺ = Λ0ω. So ω-DtN defect = −[∂_rω].
- RESULT: Y4 defect ≤ (1/ν) sup Ŵ|G_θ| ≤ 50·a1·g1 (Y0), 50(a1 g_h + a_h g1) (Z0), g = sup_{r=R}|∇v|. τ_R is additive, not a multiplier on sup|u|; "× b_in" on (A-quad) is wrong for the DtN block.
- Alternative: margin/smooth cut ⇒ τ_R = 0 exactly, strip source moves to interior rows (needs b-seminorms).
- OPEN: D-column/circulation (m=0) match; g1 from x̄; g_h control by X; inner-limit convention. No MORNING_RUNS entry.

## mid-cylcorr-cap — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_cylcorrcap_consts.py (<2 s). Output matches the table. Hand-checked the closed-form Q̂ at R=25: β=arccos(0.96)=0.2838, giving 116.40 for the hard cap and 122.83 for the smooth cap. Both confirmed.
VERIFIED:
- §1(h) smooth-cap barrier. Recomputed r·Lf by hand. The bracket is ½(d+ν)(1+t) − 2νd·t(1+t) − (3/2)νd·sech²d. It is ≥ d(0.5 − 0.06) + ½ν(1+t) > 0 for ν = 0.04. Correct, so the classical supersolution holds.
- f₀ unchanged, and κ and K₀ unchanged, both via Ŵ ≤ √(1+ρ)√(1+d).
- The Q̂ closed-form bound: monotonicity in |φ| holds on [ℓ/R+β, π].
- Lemma H: C_H is unchanged, via Ŵ ≤ W.
- The √R growth of Ĉ_B (a real degradation, reported honestly).
ERROR:
- §1(c) hard cap. S_c = (1+min(d,h))^{-1/2} is max(S₀, (1+h)^{-1/2}), not min. When d ≥ h, the capped value (1+h)^{-1/2} is ≥ S₀. A max of supersolutions is not a supersolution in general, so the cited min-comparison argument does not apply. The hard-cap f₀ claim is therefore UNPROVED as written.
- Repair: use the smooth cap, which is what ASM_WNORM uses. For the hard cap, go through the comparison Ŵ_c ≤ √(max_d (1+min(d,1))/(1+tanh d)) · Ŵ_h, where the factor is about √1.135 at d = 1. The ratio's maximum must be proved.
Rigor: the constants are floating-point (mpmath) values, not interval arithmetic. The margins are large.
Norm check: the downstream consumer (ASM_WNORM) uses the smooth cap. The binding proved value is therefore Ĉ_B = 34.39 at R=25 (smooth, analytic), not 32.63.
MORNING_RUNS: this item added no entries.
Repair is immediate from ASM_WNORM (i), which gives Ŵ_c ≤ Ŵ_h/√(tanh 1) = 1.1459·Ŵ_h. So the hard-cap barrier holds with f₀ multiplied by 1.1459, via the smooth barrier. The earlier max(d)-ratio route is not needed.

## mid-k0-lip (mid_k0lip_) -- mid_k0lip_LIP.md -- awaiting referee
- Closes referee E3 on mid-k0-budget. Norms as in mid_k0bud §4: X_0 = (e, a0, b0) in the uncapped W, k≠0 in R-b, and Y0 = max(G, F, T).
- PROVED: the k=0 row receives only the (j,−j) pairs; the 0×(±1) products land in the k=±1 rows.
  - G coefficient: 1.
  - T coefficient: 2 (the a0·a0 diagonal, sharp).
  - F coefficient: c_F = sup W³/(Ŵ⁴V²).
- PROVED NEGATIVE: c_F = ∞ for σ < 1/2. The F (b0) row at the (±1,∓1) pair grows like (1+r)^{1/2−2σ} upstream. **So at σ = 1/4, L_quad = ∞.** mid_k0bud checked only (0,0).
- PROVED: c_F ≤ 1 at σ = 1/2. Then L_quad ≤ 2 + 1 + θ_H L_q = 4.666 (θ_H = 1) and 3.167 (θ_H = 0.1). This requires e and a0 to carry Ŵ-weighted Hölder parts; with W-Hölder the bound is 1 + 3.93θ_H.
- ESTIMATE, cap 1/(2B²Lip):
  - no cylinder factor (B = 7e3): 2.19e-9 / 3.22e-9. Passes 1e-10 with 1.3–1.5 decades, conditional on C_Lamb.
  - (1+C_B), C_B = 26.59: 2.87e-12 / 4.23e-12. FAILS 1e-10 by about 1.5 decades.
  - Ĉ_B = 34.39: 1.75e-12.
- Cost of σ = 1/2: the k≠0 residual weight at R = 200 is ×14.2.
- Inherited caveat: a0 in W (N57V).
- Float only (mid_k0lip_consts.py, <2 s). No MORNING_RUNS entry.

## mid-lamb-const (mid_lamb_) -- mid_lamb_CONST.md -- awaiting referee
- PROVED (whole plane, rho>=R=200): sup W|v| <= C_Lamb sup W^2|T|, v = grad^perp(-Delta)^-1 Phi*curl div T, C_Lamb = 800 (bound 793.8).
- Kernel |grad^3 Psi|_F <= 1/(pi|z|^2) + e^{-ad/2}(7.690|z|^-1 + 26.70|z|^-3/2) for a|z|>=1 (C2(zeta0=1)=236.0 from the k0grad formula; C2=81.6 valid only |z|>=100); near int_{|z|<1/a}|K| <= 131.4 (series of K0/I0, cancellation of logs explicit).
- Pieces at 200: near 10.8, Laplace 11.8, wake |y|>=rho/2 432.0, wake |y|<rho/2 339.2. Lateral and wake directions both covered; no counterexample (the extra derivative makes the net-force tail |z|^-2).
- Key tool: d subadditive => W(x)W(y)^-2 e^{-ad/2} <= sqrt(1+rho)(1+|y|)^-1(1+d(y))^-1/2 e^{-a d(z)/4}.
- Float eval only: mid_lamb_consts.py (<1 s). No MORNING_RUNS entry.

## mid-cylcorr-grad — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_cylcorrgrad_check.py (~10 s): constants reproduce (R=25: B=11.620, A0+Bq0=12.159, A24+Bq24=39.056; R=50: 16.637/42.242; harm 36.414/0.2318); grid sups 11.545 (m=0), 11.557 (m=1), 25.003 (m=24), all below the bound; Segura violations 0.
Math checked by hand: the ladder identities (D+ -> K_{m+1}, D- -> K_{m-1} via K'±(m/x)K = -K_{m∓1}); |∇f|^2 = ½(|D+f|^2+|D-f|^2); the convexity step for the minus bracket; δ_m(ar) ≤ δ_m(aR); the T6 direction (K_n/K_0 decreases in x); A_m at r=R using sup(1+d)e^{-ad}=1; the B algebra (1+r)√(2d/r)√(R/r) = √(2R)(1+r)/r·√d; the Lamb–Oseen identities (div w=0, curl w=∂2χ, w_m = νe^{ax1}(∇F − aFe1)); the termwise |w_m| bound. **Lemma HG (W²|∇ω| row, k=0, α route) ACCEPTED given the citations (Segura 2011, K_m/K_0 monotone, DLMF 10.40(ii)). Needs weighted ℓ¹ with w_m ≈ 12.2+1.08|m| (R=25).** Float only; M_a not bracketed.
ERRORS / caveats in §3 (the W|∇ψ| row):
 (E1) Missing flux term. u·n=0 on the body gives zero TOTAL flux, but the vortical part w carries net flux in general (the m=0 wake term). So φ needs a (Q/2π)log r term with Q = −flux(w) on r=R, fixed by β. The harmonic bound omits it. It is fixable: |∇| = |Q|/(2πr), which gives the same 0.2318 constant times |Q|, and |Q| is linear in β.
 (E2) Factor √2. For φ_m = c r^{-|m|}e^{imθ}, |∇φ_m| = √2|m||c|r^{-|m|-1}, not |m||c|R^{-|m|-1}. The 36.41 is correct only if γ_m is DEFINED as sup_{r=R}|∇φ_m| (as the prose says). If γ_m = |m||c_m|R^{-|m|-1} (the formula), the constant is 51.50. Pick the sup definition and delete the formula.
 (E3) §3 covers the homogeneous part only; the mid_k0grad obstruction for the particular part stands, as the worker stated. Lamb–Oseen completeness is cited, not checked against the ASM ansatz.
§3 is NOT accepted as a closed row: it is a proposed coordinate change (β, γ, Γ, Q) and a design decision. No MORNING_RUNS entries were added, so none were reviewed.

## mid-grad-cylfac (mid_gcyl_) -- mid_gcyl_VERDICT.md -- awaiting referee
- PROVED (Lemma 1, exact): on r=R, sum alpha_m g_m = e^{-aR(1-cos th)} p(th) with |p| <= ||alpha||_1, so ||alpha||_1 >= e^{aR(1-cos th)}|omega(R,th)|. Graf source example: ||alpha||_1 / sup|field| ~ e^{2a rho}, i.e. 2.7e5 (rho=0.5) and 7.5e10 (rho=1) (mpmath). The alpha/beta route is therefore exponentially ill-conditioned. It cannot give O(1) gradient (or e) rows. The accepted "additive 5.1011" e-row fix needs ||A_alpha|| bounded, which fails.
- PROVED reduction: d_j commutes with L, so Lemma B gives sup W|grad omega_c| <= C_B sup W(R)|grad omega_c(R)|. Still OPEN: the W^2 (b0) barrier, and the normal-derivative trace from the DtN.
- THRESHOLD: 1e-10 closes iff the gradient-row factor is <= ~4.7 (Lip 4.666) or ~5.7 (Lip 3.167). 27.6 FAILS.
- ESTIMATED (float grid, exact homogeneous fields, lower bounds only): true trace-extension ratios are 1.37 (W) and 1.81 (W^2 grad). C_B = 18 looks like a method artifact. Scripts: mid_gcyl_ratio.py, mid_gcyl_ratio_grad.py (<20 s).
- VERDICT: undecided by proof. Decided target: a sharp trace lemma with constant <= 4.7. No MORNING_RUNS entry.

## mid-lemA-outer (mid_lemA_outer_) -- mid_lemA_outer_LEMMA.md -- awaiting referee
- PROVED (math): Lemma A split. (i) Unconditional, for sources in R0<r<R: 2a1d1K(2,R0)+a1^2[K_G(R0)+K_G(R)] (restates FFA2 §1).
  (ii) Conditional on G7-ext (|v1|<=alpha1 W^-1, |om1|<=delta1 W^-3 for r>=R, v1 continuous at R): the outer layer cancels exactly;
  the term at infinity is <= alpha1^2 K_G(L) -> 0; the r>R source adds only 2 alpha1 delta1 K(2,R). Coupling form given (linear in h via G7).
- Constant: K(2,100) <= 0.2248 (rational majorants). At R0=25, R=100: 1.8136 a1d1 + 2.6833 a1^2 + 0.4496 alpha1 delta1.
- NOT done: the weighted exterior Green bound (the alpha1, delta1 themselves = G7); weighted sup W|u|. No MORNING_RUNS entry.

## mid-cylcorr-kne0 — ACCEPTED WITH CAVEATS (constant corrected: C_HK = 1.064, not 1.0607)
Referee re-derivation (by hand) + re-run of mid_cylcorrk_const.py (<1 s) + corner check.
- VERIFIED: (1) the representation K_m(ζ)=√(π/2ζ)e^{-ζ}E[(1+U/2ζ)^{|m|-1/2}], U~Gamma(|m|+½) (DLMF 10.32.8), Re ζ>0. (2) The upper bound chain |F_m(sζ)| ≤ F_m(X) ≤ (1−q)^{-n}. (3) |w| ≥ 1+t cosφ, |arg w| ≤ t sinφ, E[U²e^{qU}] = n(n+1)(1−q)^{-(n+2)}, Jensen for p≥1, the trivial bound ≥1 for m=1. (4) The K_0 bounds: Re w^{-1/2} ≥ cos(φ/2)(1+t)^{-1/2}, convex Jensen gives (1+1/(4sX))^{-1/2}, and |F_0(ζ)| ≤ 1 because |w| ≥ 1. Negative k gives conj β and |φ| is symmetric. Script output reproduces: C_S(5,24)=1.0570, c_0=0.99662, max=1.06062. Sanity ratios 0.99/0.74/0.50 reproduce.
- Remark: cos x ≥ 1−x²/2 holds for all x, so the u* split and the Chernoff tail are unnecessary. This is harmless because the tail is ≤1e-50.
- ERROR (minor, constant): §(5) claims "worst case at Ω=0.40". C_S increases as X decreases and as φ increases. Lowering Ω lowers φ but also lowers X, so the monotonicity in Ω is NOT established. The script evaluates only Ω=0.40. The proved uniform bounds are X ≥ 312.5 and |φ| ≤ 0.15485. At that corner (m=24), referee evaluation gives C_HK = 1.06334. **Use C_HK := 1.064 for all Ω∈[0,0.40]**, or restrict the statement to an Ω-enclosure evaluated at its own endpoints. The same issue applies to the 0.975 lower bound. At the corner it is still ≥0.97, and should be quoted as 0.97.
- The consequence for I4 (α-coordinate pointwise bound = C_HK × K_0 envelope; no Λ_m blow-up for |m|≤24) is VERIFIED with 1.064.
- NOT verified / open (as the worker reported): Ω certified in [0,0.40] (the lemma depends on it); the sup-W constant of the K_0 envelope at k≠0; gradient rows; |k|>5; |m|>24. Constants are mpmath evaluations, not Arb, and the margins are fine.
- MORNING_RUNS: this item added no PROPOSED entries, so there was nothing to approve.

## mid-asm-k0-convention (mid_k0conv_) -- mid_k0conv_NOTE.md -- awaiting referee
- Convention K0-CONV: exterior k=0 vorticity is derived, omega0_ext = omega_P[g,D] + omega_c[alpha]. e is a derived seminorm. The exterior k=0 PDE is not a residual row (it holds identically). The I2 matching rows REPLACE the k=0 omega-DtN row. The equation count stays square.
- PROVED Lemma U: the decomposition is unique (K_m(aR)>0). Elimination = Schur complement of the exterior L-block, so the zero sets correspond.
- No double count: g -> 1242.15 (K0F/E1), D -> 8.06 (E2), alpha -> 5.1011 (Lemma H), each used once. The following must be DELETED: the C_B/d_int columns, the K0CYL (1+C_D) factor, and the Lambda_0 DtN row. The D-row gains an alpha column (alpha_0 is Phi-like). Its value is MISSING because the functional in F_D is not defined.
- Exact ASM_THEOREM leaf changes are listed in §3 (2.2 X k=0, 2.3 closure, F_D, 10.2-R1 e-row, 10.4/10.5, K0CYL off path, YNORM_K0DTN relabel). j=0 monomial unchanged/OPEN. Pure math, no MORNING_RUNS entry.

## mid-walpha-tradeoff (mid_walpha_) -- mid_walpha_LEMMA.md -- awaiting referee
- PROVED (W1, weighted column sums): with λ=w_α/w_e, Y0=y_r+λy_α; Z=max(max_j(z_j+λζ_j), ζ_αα+ξ/λ); Z2 ≤ L(a_r+λa_α)max(1,C_H/λ).
- PROVED: I2 matching rows (if affine, H2) never enter Z2; their Y-weight μ cancels everywhere. They act only via y_α, ζ_j, ξ.
- PROVED (W2): Z2 bound minimised exactly at λ=C_H: Z2*=L(a_r+C_H a_α). Optimal λ ∈ [C_H, max(C_H,λ_eq)], λ_eq balances the α-column. Referee caveat (b) resolved: the cost at λ=C_H is L·C_H·a_α, not zero.
- PROVED: explicit admissible window [λ_lo, λ_hi] (§3) with margin δ; necessary λ-free condition 2L(y_r+C_H y_α)(a_r+C_H a_α)<1.
- Consequence (with mid_gcyl Lemma 1): a_α ~ e^{2aρ} makes the window empty for every λ; w_α cannot rescue the α route.
- Nothing computed; no MORNING_RUNS entry. OPEN: forward-team numbers for a_α,y_α,ζ_j,ξ; confirm H2 against ASM_THEOREM I2 rows.

## mid-cylcorrcap-fix (mid_cylcorrcapfix_) -- mid_cylcorrcapfix_LEMMA.md -- awaiting referee
- RETRACTED §1(c) of mid_cylcorrcap: S_c = max(S0,(1+h)^{-1/2}), not min. The hard-cap barrier is not proved directly, and the old hard-cap Ĉ_B (32.63, ...) is withdrawn.
- PROVED Lemma W (tanh concavity): Ŵ_h ≤ Ŵ_c ≤ Ŵ_h/√tanh1 = 1.1459·Ŵ_h. Hard-cap barrier: Ŵ_c|v| ≤ 1.1459 T̂_c f0. Hard-cap Lemma B constant ≤ 1.1459·Ĉ_B,h = 39.41 (R=25). Lemma H is unchanged (5.1011).
- BINDING: Ĉ_B = 34.39 (R=25, smooth cap, analytic) everywhere downstream; 48.47/68.31/96.31 at R=50/100/200.
- Pure math; no MORNING_RUNS entry.

## mid-vtrace-mono — ACCEPTED WITH CAVEATS (referee)
Verified:
- Lemma M algebra checked by hand. S=(τL0+D)q+√ν D, so S/τ=(L0+D/τ)q+√νD/τ. Also ν·gw+w=S(√ν+q)+νD+L0, which gives C_ω(k,L)=(S/τ)(√ν+q)+(νD+L0)/τ. L0, D, G0, G1 are k-independent. q=√(2/τ+1/(ντ²)) is strictly decreasing, and every piece is positive and decreasing. So C_ω(·,L) is strictly decreasing, and the inf over L is nonincreasing. Correct. This closes mid-vort-trace caveat 1.
- The formula in mid_vtmono_interval.py matches mid_vtrace_consts.py line by line (G0, G1, L0, D, S, w, gw). Re-ran it (<2 s) and got exactly the stated values: (100,30,|k|=30) 7.05169981857 at L=0.1799, and (25,24,30) 3.55254027353 at L=0.1718. The interval widths are negligible. The iv inputs are exact decimal parses ('0.04', '0.3825'), iv.pi, and the exact exponent -0.25. Using a fixed L gives an upper bound on inf_L, so the bound is rigorous. This closes caveat 4 (float→interval) for C_ω itself.
Caveats:
1. The rigor holds only if ν=0.04 and Ω=0.3825 are the exact values used in the theorem. If Ω is a certified enclosure of the orbit frequency, the bound must use its lower endpoint. Lemma M makes this safe: C_ω decreases in τ, so evaluating at Ω_lo is an upper bound.
2. k0−K=30 is not pinned in ASM_THEOREM. By monotonicity, the |k|=25 column is a safe bound for any k0−K≥25.
3. Inherited and still open: the G1 constant (mid_ntx §2(d)), (H_ω), and the ψ/ω combination factor (handled separately by mid-vtrace-Pnorm).
MORNING_RUNS: this item added no entries, so there was nothing to review.

## mid-cylcorr-cap-propagate (mid_cbprop_) -- mid_cbprop_PROP.md -- awaiting referee
- PROVED (R1 mix): capped Theorem C gives e_Ŵ ≤ 4.396e4·G + 285.3|D| + 34.39·T̂. Capped Theorem Cα gives e_Ŵ ≤ 1242.15G + 8.06|D| + 5.1011‖α‖, so Ĉ_B does not enter the α route.
- Budget (cap 1/(2B²·4.666), B a lower bound → ESTIMATE): α route 2.19e-9 (closes). Dirichlet with Ĉ_B on the e-row: 5.5e-11 (FAILS ×1.8). With Ĉ_B also on b₀: 1.75e-12 (FAILS 1.8 decades).
- Needed for the Dirichlet route to close at 1e-10: Ĉ_B ≤ 25.3 (R ≲ 13.6 by √R scaling, ESTIMATE), or 1+Ĉ ≤ 4.88 if b₀ carries it (below the barrier floor). At a 1e-9 target it fails in every variant. Recommend α route only.
- No MORNING_RUNS entry.

## mid-cylcorr-grad-fix (mid_cylcorrgradfix_) -- mid_cylcorrgradfix_LEMMA.md -- awaiting referee
- E1 FIXED (PROVED, exact): flux of w_m through r=R is −π/(a e^{aR}K_m(aR)) (Bessel integral + Wronskian). Q=(π/a)Σβ_m/(e^{aR}K_m), |Q| ≤ 3.5464Σ|β_m| (uniform in m, incl. tail); adds 0.2318|Q| ≤ 0.8222Σ|β| to the W|∇ψ| row. Per-β constant becomes 6.53 (m=0)…6.81 (m=24).
- E2 FIXED: γ_m := sup_{r=R}|∇φ_m| (=√2|m||c_m|R^{-|m|-1}); constant 36.414 (51.50 for the non-√2 variant). Formula removed.
- M_a BRACKETED by hand: d*=(√584−22)/50∈[0.04332,0.04333], M_{12.5}∈[0.12635,0.12638]; parent's M≤0.1264 valid (its d*≈0.0414 was a typo).
- E3 untouched (particular part). Tiny mpmath cross-checks only. No MORNING_RUNS entry.

## mid-tail-mweight (mid_tailmw_) -- mid_tailmw_LEMMA.md -- awaiting referee
- PROVED (given Segura, as Lemma HG): the exact HG weight is w_m=(1+1/R)xσ_m/c8+B(1+σ_m), σ_m=(p+√(p²+x²))/x−1, and w_m ≤ 11.624+2.1552(|m|+½) for all m. The "12.2+1.08|m|" form is NOT a majorant (it fails from m=5; w24=39.06 > 38.12).
- PROVED conversions Σ_{|m|>24}w_m|α_m| ≤ C‖α‖_T: T=Σ(1+|m|)|α| C=2.561 (rigorous; float sup 2.155); T=‖∂θ²f‖_{L²} C=0.426 float/0.769 rigorous; T=Σ|μ_m||α_m| (DtN, Segura lower bound cited) C=53.9; ρ_θ-geometric: 50.65 at ρ_θ=1.01 (larger ρ_θ is barred by mid_extdebyenorm N1).
- FINDING: no forward/ASM bound controls Σ|m||α_m|. The α-tail "exact tail block" has no norm or inverse. The forward tail is H¹-velocity (ω∈L², no trace). The physical-trace route costs e^{2aR}. Missing leaf (L-αw), written for ASM N5.4: α-tail in ℓ¹_w, matching rows in the conjugated variable ω̃=e^{a(R−x1)}ω (diagonal there), with Y_tail controlling Σ|∂_rω̃_m(R)|.
- Float only (mid_tailmw_consts.py, <1 s). No MORNING_RUNS entry.

## mid-cylcorrk-fix (mid_cylcorrk2_) -- mid_cylcorrk2_LEMMA.md -- awaiting referee
- Chernoff/u* split dropped (cos y ≥ 1−y²/2 globally). PROVED monotonicity of U/L, S/L (d/dx>2/x−np>0 since np<1250), c_0 in (x=1/2X, |φ|), so the worst case is the uniform corner X=312.5, φ=0.154851 for all Ω∈[0,0.40]; no curve argument needed.
- Corner values (mpmath, <1 s): C_S/c_0 = 1.063340 (m=24) ⇒ C_HK=1.064. Re F_m ≥ 1−0.029239 = 0.97076 ⇒ lower bound 0.97. No MORNING_RUNS entry.

## mid-etacoup-m1 — ACCEPTED_WITH_CAVEATS (referee)
Verified (by hand, against ASM_ETACOUP §1-2 lines 5-43):
- Lemma M1: the §2 proof is m-independent (uses only div v̄_m=0 and sup data norms). ACCEPTED.
- Weight factors with ν_k=ρ^{|k|}(1+|k|): m=+1, k=1,j=0 gives 2ρ; k≥2 gives ρ(k+1)/k ≤ 1.5ρ; m=−1 gives ρ^{-1}(k+1)/(k+2) ≤ ρ^{-1}. m=±2 gives 3ρ² and ρ^{-2}. At ρ=1 the coefficients 1+2+1+4 and 1+3+4 are correct. The p=1 special case (k,m)=(1,+1) is correctly identified, and it is missing from ASM_ETACOUP line 17 ("only k=2,m=2"). ACCEPTED.
- Corrected η_coup formula (§3): ACCEPTED as an upper bound. Constants M0_1=490 and M1_1+S_1=580 are FLOATING, not interval.
- "Not vanishing / not absorbable": ACCEPTED (v̄_1≠0; the coupling is k←k∓1, off-diagonal).
ERROR / REJECTED:
- The headline claim "A_1^{(1)} is O(1) and does not decay in R, so row k=1 cannot be small even as R→∞" is REJECTED as stated. ASM_ETACOUP line 27 explicitly allows the p=1 column to use the non-divergence form with sup W|v̄_m| and M0, taking the min. With the worker's own dipole model, W|v̄_1| ~ √2·D_1/R upstream, which DOES decay. The obstruction is an artifact of choosing the divergence form. It must be redone as min{(M1+S)·sup W²|v̄_1|, M0·sup W|v̄_1|}. Caveat: the wake-sector behaviour of v̄_1 is not a dipole (it is induced by the ω̄_1 wake), and it is unmeasured.
- All sizes in §4 (D_1, a_1, G_1≈2.5a_1) are INDICATIVE only. The |m|≥3 tail is unbounded (not evaluated).
- The overall verdict "the sup-weight Neumann step does not close at feasible R" is inherited from ASM_ETACOUP. This item gives no new independent support for it.
MORNING_RUNS: no entries added; nothing to review.

## mid-k0env-sup-kne0 (mid_k0envk_) -- mid_k0envk_LEMMA.md -- awaiting referee
- PROVED Lemma HE: for |k|<=5, Omega in [0,0.40], r>=R=25: W e^{a x1-z}|K_0(beta_k r)|/|K_0(zeta_k)| <= sqrt(1+R)/c_0, c_0=cos(phi0/2)(1+1/(4X0))^{-1/2}=0.996606 -> C_E=5.1164 (k=0 Lemma H: 5.1011).
  Proof uses only |F_0|<=1, the accepted Re F_0 lower bound, Re beta_k >= a (drops e^{-(b-a)(r-R)}), (1+r)R/r decreasing, sqrt(1+d)e^{-ad}<=1.
- With HK' (C_HK=1.064): sup_{r>=R} W|omega_k| <= 5.444 ‖α_k‖_ℓ¹ in I1 coordinates, for all |k|<=5 uniformly.
- Flag: mid_cylcorrk2 writes phi0=½atan(0.8); the correct value is ½atan(0.32)=0.154851, and that is the number it used. Typo only.
- Float sanity (not proof): grid sup = sqrt(26)=5.0990 at k=1,5. mpmath closed forms <1 s (mid_k0envk_consts.py). OPEN: certified Omega; gradient rows; |k|>5. No MORNING_RUNS entry.

## mid-cylcorrk-grad (mid_cylcorrkg_) -- mid_cylcorrkg_LEMMA.md -- awaiting referee
- PROVED Lemma HKG: for r≥R, |m|≤25, |k|≤5, Ω∈[0,0.40]: |β_k K_m'(β_kr)|/|K_m(ζ_k)| ≤ C_D|β_k|E(r), |m K_m(β_kr)/r|/|K_m(ζ_k)| ≤ C_A|β_k|E(r), E = K_0 envelope ratio; C_D ≤ 1.103, C_A ≤ 0.088, full gradient G ≤ 1.106 (1.095 for |m|≤24).
- Method: K_m'=−(K_{m−1}+K_{m+1})/2 + Gamma representation; upper U_j at x0, lower Λ_m = L(x1,cosφ0) − S(x0,φ0) (endpoint-separated, avoids the false-in-general monotonicity of U_{m−1}/L_m). X1=320.21 used for the L lower bound.
- Constants: mid_cylcorrkg_const.py (mpmath closed forms, <1 s, executed). Sanity vs true Bessel values consistent. No MORNING_RUNS entry. OPEN: sup-W of K_0 envelope at k≠0.

## mid-lamboseen-asm (mid_lamboseen_) -- mid_lamboseen_NOTE.md -- awaiting referee
- PROVED (Thm LO): every decaying homogeneous exterior k=0 Oseen field is u = ∇φ + ν∇χ − χe₁. Here p has no log term, φ = −Re∫P, and w₂ = νω holds automatically (symbol identity). χ = e^{2ax₁}h with jump C_w e^{2ax₁}, C_w = ∮e^{−2ax₁}w·τ (conserved).
  The single-valued K-series χ = Σβ_m g_m (mid_cylcorrgrad §3) is INCOMPLETE by exactly one real mode: w* = e^{ax₁}(2K₁ sinθ, 2K₀ − 2K₁ cosθ), p = 0.
- PROVED: F₁ = ∮(ν∂_nω − ωn₁) ≡ 0 for any single-valued (u,p). So Σα_n/κ_n = 0 is a NECESSARY constraint on the exterior ω₀ (otherwise Γ(ρ) grows linearly and sup|∇ψ₀| = ∞). asm_ should confirm that the mass/D row encodes it.
- PROVED α→β: β_m = −(2i/a)Σ_j (κ_m/κ_{m+2j+1})α_{m+2j+1}. It is defined only when both parity sums vanish, and ‖β‖ ≤ (2/a)Σ⌈|n|/2⌉|α_n|, which is unbounded on ℓ¹ (it loses |m|).
- DECISION: DROP the k=0 W|∇ψ| row. It is already absent under R1 (a₀ has weight 1), and it is false for the particular part (N57V). Do not add β/γ/Γ/Q/μ unknowns. The j=0 k=0 monomial stays OPEN as before.
- VERIFIED (float, mid_lamboseen_check.py, <5 s): div w* = 0, Lw* = 0, w₂* = νω*; C_w = −4π conserved at a = 1. No MORNING_RUNS entry.

## mid-vtrace-kpin (mid_kpin_) -- mid_kpin_PIN.md -- awaiting referee
- PINNED from ASM_THEOREM: K = 8 (N1), k0 = 36 (N5.1), so k0-K = 28 (not the 30 assumed in mid_vtmono). The 7.0517 value is not a valid bound under the current convention.
- Omega_lo := Omega_bar - r_Omega (the NK ball; N3 still MISSING). PROVED: Thm V holds with C_omega* = C_omega(tau=(k0-K)Omega_lo) for all |k| >= k0-K and Omega >= Omega_lo, by Lemma M (C_omega depends only on tau and decreases in it).
- VERIFIED (mpmath.iv, <5 s, mid_kpin_eval.py): C_omega* <= 7.9258 (R=100,M=30) and 3.9960 (25,24) at Omega_lo=0.3825; <= 8.3900 / 4.2318 at the recommended safe floor Omega_lo=0.37. Fallback k0 = 40/45/52/60 values are tabulated.
- No MORNING_RUNS entry.

## mid-vtrace-Pnorm — ACCEPTED_WITH_CAVEATS (referee)
Verified (against source):
- ASM_THEOREM §8.2 (l.226-235) defines only the additive graph norm; it does not fix sum vs max for P. The convention comes from MID_NTP l.10, ‖p‖_P = ‖ψ_p‖ + ‖ω_p‖ (SUM). CONFIRMED.
- Lemma: a‖ψ‖+b‖ω‖ ≤ max(a,b)(‖ψ‖+‖ω‖), and equality is attained on a single block, so the constant is sharp. Under a max norm the sharp constant would be a+b. CONFIRMED (elementary).
- Band sup: ρ_t≥1 and Lemma M (C_ω decreasing in τ=|k|Ω) put the worst case at |k|=k₀−K. CONFIRMED.
- ĉ_E = 2A_u^E ρ_t^{−(k₀−K)} max(C_E, C_ω(k₀−K)) is ACCEPTED as a valid (and sharper) replacement for the C_E+C_ω of mid_vtrace Thm V l.37. The factor 2 is the pre-existing Thm C prefactor. CONFIRMED.
ERRORS / caveats:
- NORM/PARAMETER MISMATCH: the table uses k₀−K=30. mid-vtrace-kpin pins k₀−K=28 (K=8, k₀=36) and Ω_lo≈0.37-0.3825, giving C_ω* ≤ 7.93/8.39 (R=100) and 4.00/4.23 (R=25). The table values 7.0517 and 3.5526 are therefore NOT valid bounds. The conclusion survives: max = C_E (20.0 / 16.4) in all cases, because C_ω* < C_E. The corrected statement is ĉ_E = 2A_u^E ρ_t^{−28}·C_E at both parameter sets, conditional on kpin being accepted.
- C_E is floating, not interval-certified. It is also the dominant term, so certifying it is the one number ĉ_E actually depends on.
- (H_ω) and the B-side mirror bound caveats are inherited unchanged.
- Minor: MID_NTP l.29 already allows min(ψ-route, ω-route). If a ψ-only route bounds ∇ψ_{p,k} by C_E‖ψ_p‖ alone, the ω block could be dropped entirely. That is not needed here, since max already equals C_E.
MORNING_RUNS: this item added no entries, so there is nothing to review.

## mid-cylcorrk-tailm (mid_cylcorrkm_) -- mid_cylcorrkm_LEMMA.md -- awaiting referee
- PROVED Lemma HK∞: |K_ν(sζ)|/|K_ν(ζ)| ≤ |K_0(sζ)|/|K_0(ζ)| for ALL real ν≥0 (all m), s≥1, |arg ζ|<π/4 (hence all k, all Ω≥0). C_HK=1 (improves 1.064). Proof: Macdonald product formula (DLMF 10.32.18) with x=sζ,y=sζ̄ gives |K_ν(sζ)|²=½∫e^{−s²τ/2}g_ν(τ)dτ, g_ν>0; ratio = Laplace-type expectation; π_ν ≥_lr π_0 since K_ν/K_0 decreasing (proved inline via integral rep + stochastic order).
- Also K_m(|ζ|) ≤ |K_m(ζ)| ≤ K_m(Reζ), all m (lower bound loose by e^{X(1−cosφ)}≤~46 at k=5).
- NK need: tail |m|>24 is an exact tail block, so all m are needed; now covered. OPEN: gradient rows |m|>25. Sanity only (mpmath, seconds). No MORNING_RUNS entry.

## mid-ntx-G1 (mid_ntxG1_) -- mid_ntxG1_LEMMA.md -- awaiting referee
- PROVED Lemma G1: ‖∂_θ g‖_{L²(dθ)} ≤ √(2π)(δ_R(2−δ_R))^{−1/4}·Σ|m||ω_{knm}| ≤ √(2π)(δ_R(2−δ_R))^{−1/4}·M_ρ‖ω_k‖_{ℓ¹_ρ}, δ_R=¼R^{−1/2}. Also G0 ≤ √(2π)Σ|ω_{knm}|.
  Steps: Θ=φ−a sinφ is a circle diffeomorphism (Th ≥ δ_R > 0); ∫|g'|²dθ = ∫|G'|²/Th dφ; ∫dφ/(1−a cosφ) = 2π/√(1−a²) exactly (residues), 1−a² = δ(2−δ); T_n(1)=1 gives the trace sup bound.
- Formula is identical to mid_vtrace_consts.py line 6, so the interval C_ω (mid_vtmono) now rests on a proved G1. Closes vtrace-mono caveat 3 (G1 part only).
- Values: factor 1.78957/1.94789/2.12140/2.31127 at R=25/50/100/200; G1 per unit ℓ¹ = 159.5 (R100,M30), 212.7 (R100,M40), 107.66 (R25,M24).
- Only check: 1 s mpmath quadrature of the exact integral. No MORNING_RUNS entry. Still open: (H_ω), ψ/ω combination factor.

## mid-etacoup-tail (mid_etatail_) -- mid_etatail_LEMMA.md -- awaiting referee
- PROVED (Lemma T): sum_{|m|>=3} w_{k,m}[(M1+S)A_m+M0 G_m] <= C_k(R)·T_3(xbar), C_k = max{M0_k,(M1_k+S_k)/sqrt(1+R)}, T_3 = sum_{|m|>=3} nu_m(sup W|vbar_m| + sup W^2|grad omegabar_m|) (the |m|>=3 part of ||xbar||_X). Uses w_{k,m} <= nu_m, A_m^{(3)} <= a_m/sqrt(1+R), and the non-divergence form (M0) for the j=0 column m=k (A^{(1)} not X-controlled).
- Numbers (from ASM_ETACOUP floats): C_1(200)=490, C_2=61.5, C_3=23.4, C_1(100)=909. Budget eps=0.01 at R=200 needs T_3 <= 2e-5. T_3 unmeasured.
- Caveats: W-convention only (Ŵ convention breaks step (4)); column-sum norm gives sup_k C_k (k-uniformity inherited MISSING); whole-plane scope. Nothing run; no MORNING_RUNS entry.

## mid-etacoup-m1-min (mid_etam1b_) -- mid_etam1b_LEMMA.md -- awaiting referee
- PROVED: (1,+1) p=1 entry ≤ 2ρ·min{(M1_1+S_1) sup W²|v̄_1|, M0_1 sup W|v̄_1|}; form N wins at R=100,200 since B_N ≤ B_D/√(1+R).
- PROVED: Γ_k(∞)=0 for k≠0 (circulation balance ikΩΓ_k = −vorticity flux, flux → 0 from X weights): no 1/r monopole in v̄_1.
- PROVED conditional on H_mom (∫(1+|x|)^{2+ε}|ω̄_1|<∞, OPEN): sup_{r≥R} W|v̄_1| = O(1/R), all sectors (dipole, |D|/π r^{-2}).
- CORRECTS mid_etam1_LEMMA §4: non-decay is an artefact of the divergence form. ESTIMATE at feasible R: wake sector dominates,
  W|v̄_1| ≈ ½|γ̃|√(1+R)e^{-c_1R} (2.2|γ̃| at R=200), term ≈ 2.2e3|γ̃|; γ̃ (k=1 wake sheet strength) unmeasured. No computation, no MORNING_RUNS entry.

## mid-vtrace-Bmirror — ACCEPTED_WITH_CAVEATS (referee)
Re-checked by hand and a 1-line eval: s(29)=3.096, C_psi=0.4595, K_w0 min over L = 100.7 (R=25) and 201.2 (R=100). These match mid_bmir_consts.py.
Verified (math):
- Lemma E_f: Re part gives nu b^2 <= |F| b. Im part gives tau a^2 <= |F| b + a b. Young then gives s = sqrt(2 gamma/(tau nu)). Correct.
- Existence (firmed up by referee): for B(w,w) = i k Omega a^2 + nu b^2 + i Im(d1 w, w) we have |B(w,w)| >= c(a^2+b^2). Case b <= tau a/2: |Im| >= tau a^2/2. Otherwise nu b^2 >= nu tau^2 a^2/4. So complex Lax–Milgram applies on H^1_0(E). Uniqueness also holds.
- Lemma D_f: correct. The functional phi -> int w phi = -(ik Omega)^-1 int flux.grad phi is bounded on D^{1,2}_0(E) by exactly this estimate. That settles the 2D-exterior worry (w in L^2 alone would not give psi in D^{1,2}_0): Riesz gives psi^f.
- Theorem M: independence from the lifting holds (difference in H^1_0, with compact support for Psi). The Phi and Psi bounds follow term by term.
- Keep block count: logic is sound. A_w^E = 0 under harmonic continuation holds trivially.
NOT verified / caveats:
1. It is ASSUMED, not verified, that the implemented DtN rows are the weak-conormal rows. Theorem M bounds the defect as a functional on H^1(dtheta) traces (G0, G1). The certified P-row residual norm is coefficient-based. So the conversion factor (2M+1)K^0 in row-l1 is a real NORM MISMATCH. It is not a mere bookkeeping remark: in row-l1, b_E ~ 2.8e3 per mode is comparable to S_grad = 3840, and it is not negligible.
2. All numbers are floating-point, not interval. A_u^E is unmeasured.
3. The Oseen-exterior ansatz caveat carries over. The m = ±1 eta_coup gap is untouched.
MORNING_RUNS: this item added no entries, so there was nothing to approve.

## mid-pnorm-fix28 (mid_pnorm28_) -- mid_pnorm28_FIX.md -- awaiting referee
- Patched mid_pnorm_CE.md §4 to k₀−K=28 with the mid_kpin interval C_ω* (7.93/8.39 at R=100; 4.00/4.23 at R=25; Ω_lo=0.3825/0.37). Superseded the 7.05/3.55 values.
- ĉ_E = 2A_u^E ρ_t^{−28} C_E at both (R,M) (max = C_E; margins ≥ 11.6).
- Patched mid_vtrace_TRACE.md l.37: C_E+C_ω becomes max(C_E, sup C_ω). l.45 is updated. Backups are mid_pnorm28_*_prepatch.bak.md.
- C_E is still floating. Depends on kpin being accepted. No computation run and no MORNING_RUNS entry.

## mid-CE-interval (prefix mid_ceiv_) — SUBMITTED for referee
Formula (mid_ntx_EXTERIOR l.30, ρ_φ=1 so M_ρ=M): C_E = sqrt(2πM)·(δ_R(2−δ_R))^{−1/8}, δ_R = 1/(4√R).
mpmath.iv (dps 30, outward rounding, <1 s; script mid_ceiv_check.py):
- (R=100,M=30): C_E ∈ [19.99687689290765, 19.99687689290766] → **C_E ≤ 20.0** (valid upper bound).
- (R=25,M=24):  C_E ∈ [16.42744334511724, 16.42744334511725] → **C_E ≤ 16.43**. NOTE: the logged "16.4" is a ROUNDED-DOWN value and is NOT an upper bound; use 16.43 (or 16.428).
- (R=100,M=40): C_E ≤ 23.10 (23.0905).
Hand check: R=100: δ(2−δ)=0.049375, ^(−1/8)=1.45648, sqrt(60π)=13.7298 → 19.997. R=25: 0.0975^(−1/8)=1.33777, sqrt(48π)=12.2799 → 16.427.
Consequence: ĉ_E = 2A_u^E ρ_t^{−28}·C_E with C_E ≤ 20.0 / 16.43; max(C_E,C_ω*) unchanged (16.43 > 4.23).

## mid-k0F-harmonics — ACCEPTED_WITH_CAVEATS (referee)
Re-derived by hand (no runs, no MORNING_RUNS entries added by this item; none to review).
VERIFIED:
- Harmonic formula (div g)_k = Σ_{j∈J}[v̄_j·∇ω_{h,k−j} + h_{k−j}·∇ω̄_j] (bilinear, s-projections commute with div). OK.
- (i) F₀ ≤ Σ_j (ρ^{-|j|}ā_j)(ρ^{|j|}β_{−j}) + ... ≤ â·b + a·b̂. OK; ≤ max(abar,bbar)(a+b) requires ‖h‖_X ≥ a(h)+b(h) — must match ASM §9.1 exactly (if ‖h‖_X = max(a,b,...) the constant doubles).
- (ii) Young on ℓ¹ with ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|}. OK. (iii) trivial from (ii). OK.
- Factor-2 sharpening vs old Lemma 1: correct (β₁+β₋₁ ≤ b).
- k=0 Ω-terms: h_Ω(∂_s ω̄)_0 = 0 and Ω̄(∂_s ω_h)_0 = 0. OK.
CAVEATS / ERRORS:
- C1 (J is k-dependent): the lemma uses one J for all rows. Under (J-b) the steady part must be absorbed in EVERY row's operator (Oseen about u_s at each k), else for k≠0 j=0 re-enters abar/bbar with O(1) numbers. Then C_grad(k), K_F=650 (computed for Oseen about e₁) are no longer the right constants — (J-b) invalidates the GRADOUT/Lemma-2 constants as currently computed. This is the real open decision, not a cosmetic one.
- C2: under (J-a), ā₀=sup W|u_s−e₁| is O(1) only as a heuristic (wake: W~r^{1/2}, |u_s−e₁|~r^{-1/2}); not bounded rigorously; b̄₀ decay W²|∇ω_s| in wake (∇ω_s ~ r^{-3/2}·(transverse derivative gains r^{-1/2})) likewise unproved. Keep as ESTIMATED.
- C3: norm-matching of ‖h‖_X (sum vs max of a,b) not checked against ASM §9.1 in the file.
- Whole-plane only (FNORM C3), C_grad(|k|≥2) untabulated (FNORM C5), C_grad(±1) float — all carried over, correctly flagged.

## mid-bmir-dtnrow (mid_bmirrow_) -- mid_bmirrow_ROWS.md -- awaiting referee
- VERDICT: the implemented rows (spec_core l.242-266) are NOT the weak-conormal rows. They are strong collocation Robin rows. No ff_ DtN rows exist, and ccert_fill.py has none.
- PROVED Prop. R: R^impl_{ω;k,m} = −(1/(2πν))[Φ(g_{k,m}) + R∮F_{k,r} ḡ dθ], with ḡ = rs_k e^{−imφ(θ)}/Th. For ψ, R^impl_{ψ;m} = −Ψ(g^ψ_m)/(2π) (no correction term).
  CORRECTION C_{k,m} = −(R/2πν)∮F_{k,r} rs_k e^{−imφ}Th^{−1}dθ. It is generically nonzero (trace of q ≠ 0).
- Lemma F: |C| ≤ R sup|rs_k| ν^{-1} η^{-1/4}(2π)^{-1/2}‖F_r‖_{L²(Γ)}. The prefactor is ≈1.9 (R=25) / 2.2 (R=100) at k=29 (floating). It needs a Γ-trace bound on q (OPEN).
- Test norms: G0 gains η^{-1/4}·sup|rs|, and G1 involves I3^{1/2} = 55.4/130.8 (exact formula π(3/η−1)η^{-3/2}). sup|rs_k|/ν ≤ 0.106 (R25) / 0.026 (R100) in the P band, so the ω-row K⁰ penalty shrinks. OPEN: aliasing of collocation vs Fourier rows.
- Runs: mid_bmirrow_rs.py, mid_bmirrow_jac.py (<1 s). No MORNING_RUNS entry.

## mid-bmir-hilbertnorm (mid_bmirH_) -- mid_bmirH_HILBERT.md -- awaiting referee
- PROVED Lemma H1: |Phi(g)| <= C_Phi(a)||F|| N_a(l), |Psi(g)| <= C_Psi(a)||F|| N_a(l), with N_a^2 = a^2||l||^2 + ||grad l||^2, C_Phi = sqrt((tau s/a)^2+(2+s)^2), C_Psi = sqrt((s/a)^2+C_psi^2). This is sharp Cauchy–Schwarz, lifting-free.
- PROVED explicit diagonal trace norm (chi-lifting, exact orthogonal split): ||g||_H^2 = [a^2(RL/3+L^2/12)+R/L+1/2]G0^2 + (L/3R)G1^2.
- PROVED Thm MH: Gram-dual row norm d^H Gamma^-1 d <= C_Phi^2||F_k||^2, M-free and R-free, via Bessel 1 (MID_NTH Lemma 1). b_E^H <= (A_u^E+A_w^E) sum_k rho_t^|k| max(C_Phi,C_Psi).
- Float: k=29: C_Phi = 34.7/12.5/6.15 and C_Psi = 3.13/1.13/0.55 at a = 1/3/10. k=35 is larger for a <= 3 (not monotone). Old row-l1 cost ~3.1e4/k (R=100, M=30).
- HONEST: the penalty moves into Gamma (the P-block A/g_B must be measured in the Gamma^-1 row norm; choose a, L by the Theorem R criterion). Only the (2M+1) mode count is removed. A row-l1 sqrt(2M+1) lower bound is only conditional. The implemented-row = weak-conormal caveat is inherited.
- Nothing run beyond a <1 s inline float eval. No MORNING_RUNS entry.

## mid-k0F-interval — ACCEPTED_WITH_CAVEATS (referee)
Verified (referee re-derivation + reruns):
- Float preview rerun (1.2 s): M1<=343.0372, C_grad(+-1) bracket sup 404.03 at L in [208.1,214.5], tail B 3.961, tail A 2.9e-71. Matches worker.
- Referee ran the iv (outward rounding, prec 60) path with 3000 rho-cells and 3 geometric brackets (7 s): M1 <= 343.03715612002 , head 0.02686, rho>Rc 4.2e-62, tail B <= 3.96102, tail A <= 2.9e-71 are therefore ALREADY RIGOROUS (for Omega exact). Only the fine-bracket C_grad sup (404) awaits the morning run.
- Lemma E0 re-derived term by term (rho*br with Ang<=2pi(2rho)^p is a sum of products of increasing nonnegative terms): OK. Lemma T: OK. Lemma S: (log g)' <= -a+1/(1+d)+1/d+1/(2d) via (x+y)/(X+Y+Z)<=x/Y+y/Z, a=12.5: OK; cell majorant e^{-a d_j}(increasing factors at d_{j+1}): OK. Lemma N: N(l)<=4pi(sqrt(1+l)-1) and cumulative upper sums: OK (grid reaches 1e5 > 3e4). Lemma TA: (1+L)(1+L/2)^{-3/2} <= 2^{3/2}(1+L)^{-1/2}: OK.
- Bracket monotonicity in code: U uses L1 in both places (correct direction), B uses max(1+L0/2,1+r-L1), A uses S(L0/2)N(L1/2): all correct directions. iv edges are shared point intervals, cells contiguous on [eps,Rc].
MORNING_RUNS mid_k0Fi_cert: APPROVED. Runtime from timing: about 0.45 s/bracket, so about 2-4 min total.
Caveats: (i) Omega=0.38249 exact. The bound must be re-run with Omega in the certified orbit interval (delta ~ Omega^2 is small, 5.8e-3, and the numbers are sensitive to it through e^{-delta rho}: the rho>Rc tail and M1 depend on delta roughly like 1/delta^{1/2}). (ii) Whole plane only (C3); |k|>=2 (C5) and harmonic truncation (C2) are still open. (iii) P_hand formula taken from mid_k0F_FNORM as accepted, not re-derived here.
No math or code errors found.

## mid-k0F-jconv (mid_k0Fj_) -- mid_k0Fj_JCONV.md -- awaiting referee
- PROVED:
  - F₀ ≤ max(â,b̂)‖h‖_X (X is a sum norm, so C3 of mid-k0F-harmonics is closed).
  - Neumann criterion for (J-b): q_k=(C_a(k)+C_grad(k))max(ā₀,b̄₀) < 1, which gives K_F^s = K_F/(1−q₀) and C_grad^s = C_grad/(1−q_k).
  - (J-a) and (J-b) need the same smallness.
  - Model wake: ā₀ ≥ A = D/√(4πν) at every R (scale-invariant on the axis).
- ESTIMATED: ā₀≈1.97 (C_D=1.4), and b̄₀≈A/(2ν√R) = 1.74 (R=200) / 3.48 (R=50). F₀ coefficient ≈ 1.28e3 (R=200) / 2.28e3 (R=50); q_1 ≈ 920.
- VERDICT: j=0 is NOT perturbative under either convention at any R. BLOCKING. It needs a non-perturbative Oseen-about-ū₀ exterior inverse, or a new norm (OPEN, asm_).
- No runs. No MORNING_RUNS entry.

## mid-k0F-Xnorm-match (mid_k0Fx_) -- mid_k0Fx_XNORM.md -- awaiting referee
- PROVED: the ASM ‖x‖_X (l.229, §9.1, §10.2) is a SUM of seminorms, so a(h)+b(h) ≤ ‖h‖_X and abar·b + a·bbar ≤ 1·max(abar,bbar)‖h‖_X (k=0 row: max(â,b̂)). c=1 is optimal. A max-of-seminorms X would need c=2, but that is not the ASM choice, so C3 is closed. Condition: this holds with the §9.1 weights. Under R-b/KW a weight ratio multiplies it (open, asm_).
- PROVED: the tail in κH¹ (max norm, RESIDUAL l.205) cannot feed the W³-sup form of Lemma 1' (c=∞, by a scaling/translation counterexample). So the ASM l.70 option "X_tail ↪ sup" is FALSE and the Schur/H⁻¹ route is the one to use.
- PROVED: the tail coupling in divergence form gives ‖·‖_{ℓ²_ρH⁻¹} ≤ 2·abar₀·‖Qh‖_{H¹} ≤ (2abar/κ)‖h‖_X, with abar₀ = Σρ^{|j|}sup|v̄_j|. bbar does not enter.
- PROVED: the P→tail cross term on a bounded annulus is ≤ 2abar₀√(π(R²−1)). On the unbounded exterior it fails (log divergence of ‖W⁻¹‖_{L²}).
- Nothing run. No MORNING_RUNS entry.

## mid-k0F-exterior — ACCEPTED_WITH_CAVEATS (referee)
Files: mid_k0Fx_EXTERIOR.md, mid_k0Fx_consts.py, mid_k0Fx_refine.py. No MORNING_RUNS entries added (checked); nothing to approve or reject.
Checked by hand:
- Green identity. The adjoint of L_k is L*_y = -d_{y1}+iκ-νΔ_y, and L*_y Φ(x-y) = δ_x holds. Integrating by parts gives omega = Φ*f - ∮[n1 Φ ω - ν Φ ∂_nω + ν ω ∂_{n_y}Φ], with n = -ŷ. The signs match §2. ∇_x ∂_{n_y}Φ(x-y) = -∇²Φ(z)n is correct. |z| ≥ 1, so the kernels are never singular.
- Hessian formula. Recomputed from ∇²K0(βρ) = β²K0 ẑẑ + (β/ρ)K1(2ẑẑ-I): the square plus aβ(K0-K1)·sym plus (β/ρ)K1(2ẑẑ-I) is exact. The operator norms (≤1 for the square factor, 2 for sym, 1 for 2ẑẑ-I) and |e1-ẑ| = √(2d/ρ) give g2 as stated. Correct.
- Weight transfer. 1+|x| ≤ R(1+|z|/R), and d is subadditive. Correct.
- The theorem's assembly and the definitions of T_A and T_B are consistent with the representation, including the ν on the single layer.
- Reran mid_k0Fx_refine.py and reproduced the report: R=200 gives T_A=19.886 and T_B=17.010 at (r=R, θ=1.395), and NY=8e4 agrees to 1e-6. R=100 gives 19.411 and 16.348.
Caveats (not verified):
- C1. T_A and T_B are float values. The sup over x is sampled: in consts.py, r runs up to R+6000 on a coarse grid, and there is no analytic bound for r > R+6000 or between grid points. The safety values T_A ≤ 20.5 and νT_B ≤ 0.70 are not rigorous.
- C2. The Bessel bounds are inherited from FNORM (i)/(ii) with complex argument, including |K1(βρ)-K0(βρ)| ≤ (K1-K0)(bρ)-type bounds with E = √(π/2bρ)e^{-bρ}. They are valid only as far as the FNORM acceptance covers the complex argument, and the |a(K1-K0)| use in g2 needs the same bound.
- C3. Hypothesis (H) is unconfirmed: the certificate annulus must reach R-1, and X must hold W²|∇ω_k| (D1) and W³|f| on R-1<r<R (F' includes the interior forcing on the strip). This is a norm-row requirement for the assembly.
- C4. |k| ≥ 3 is not tabulated. k=2 was checked only on the coarse grid.
- C5. C_grad=467 is float only (see mid_k0Fi interval item).
No mathematical errors were found.

## mid-k0Fi-omega (mid_k0Fo_) -- mid_k0Fo_OMEGA.md -- awaiting referee
- PROVED closed forms: delta=t^2/(4b^2(b+a)) and kappa'=t/sqrt(2b(b+a)), with t=kOmega/nu. The quantities b, delta, kappa', |beta| all increase in Omega, while kappa'/Omega and |beta|/Omega^{1/2} decrease.
- PROVED Theorem: M1, C_grad(+-1), tail B and tail A at any Omega in [O-,O+] are <= (O+/O-) x (the value at the point O-). The reason: every majorant is nonincreasing in b and delta and has degree <= 1 in (kappa', |beta|).
- FLOAT: at O-=0.380: M1 345.10, C_grad 405.60, B 3.985. The budget 467 then allows O+ <= 0.437. Numerically the bounds decrease in Omega (not proved).
- BUILT: mid_k0Fo_cert.py (Omega from env; point or iv). Direct iv-in-Omega is valid but loose, so it is not recommended.
- PROPOSED MORNING_RUNS mid_k0Fo_cert (point run at 0.380, about 3 min). Not run.
- Remains: the certified r_Omega must give Obar-r >= 0.380.

## mid-k0grad-cite — ACCEPTED
Referee re-ran both scripts (seconds):
- mid_k0gradfix_grid.py: nan=0; sups 23.3444 (r0=0.5), 21.7984 (r0=1), 20.2215 (r0=100); C2 printed 126.75 / 110.65 / 81.57 — matches GRADOUT §1 figures 20.2, 23.3 and table C2. VERIFIED (float).
- mid_k0grad_consts.py: prints "true sup nan" for r0=0.5 and 100 (0*inf RuntimeWarning); its FD Hessian check (H11, H12 agree to ~1e-6 rel) is still fine. NaN claim VERIFIED.
- Cap r≤1e5: VERIFIED (line 16). Worker's "open" concern is weaker than stated: in all three runs the argmax sits at the inner radius r=r0 (ad≈2.4–2.5), not near the cap, so the cap is not the binding issue; the figures remain float estimates only (no interval, no proof of decay beyond 1e5). Not load-bearing for any proved bound.
- Norm check: table uses ζ₀=aR/2 with R=200 ⇒ |z|≥100, grid uses M2(a·r0) with r0=100 ⇒ same ζ₀=1250. Consistent.
- Minor residual: §4 first bullet still says constants reproducible with mid_k0grad_consts.py; true for C2 evaluation, but its sanity-sup lines are void. Covered by the new provenance bullet; no fix required.
No MORNING_RUNS entries added; none to review.

## mid-k0F-k2 — ACCEPTED WITH CAVEATS
Referee checks (all < 2 s):
- §0 non-monotonicity: the bracket numbers were not recomputed, but the argument holds structurally, because kappa' and |beta| grow with k while the prefactor shrinks. The conclusion is ACCEPTED: pointwise monotonicity cannot give C_grad(|k|>=2) <= C_grad(1).
- Lemma U facts checked by hand:
  - kappa' = |beta - a| <= |beta| holds because Re beta = b >= a.
  - |beta| <= sqrt2 b is correct.
  - The elementary sups are correct: e^{-ad}d(1+d) peaks at about 0.0318 (claimed <= 0.033), and e^{-ad}sqrt d(1+d) peaks at about 0.126 (claimed <= 0.131).
  - (1+l)^{3/2}l^{-1/2} at l = 1/2 equals 2.598. Its decreasing property on l >= 1/2 needs delta >= max(1.5/(1+l) - 1/(2l)) = 2 - sqrt3 = 0.26795, which I verified numerically. delta(8) = 0.3495, so this holds.
  - The factor-wise monotonicity of M1b and Ab is correct.
- Re-ran mid_k0F2_uniform.py. D(40) = 461.09, D(39) = 489 (> 467, so the threshold 40 is tight for the 467 claim), D(63) = 148.
- NOT re-run: the per-k table.
- Referee correction (this makes the worker's rigour gap smaller): the worker says Lemmas S and TA are k=1-specific. Both actually hold for every k >= 1.
  - Lemma S's d >= 1 argument uses only a = 12.5, which does not depend on k.
  - Lemma TA needs delta/2 > 1/(1+L) + 1/(2+L) at L >= 6e4. Since delta >= delta(1) = 0.0058 > 7e-5, this holds.
  - So the only remaining gap for k in 2..39 is float versus interval evaluation of the mid_k0Fi_cert majorant.
- Caveats:
  - The table and all D values are FLOAT.
  - The scope is whole-plane only, same as FNORM.
  - The k=1 constant 467 is itself FLOAT.
  - The statement sup_{|k|>=2} <= 461 <= 467 is therefore float-level until the interval run over k = 2..39 (or 2..63) is done.
- MORNING_RUNS: the item added no entries, so there was nothing to review.

## mid-k-ge2 (mid_kge2_) -- mid_kge2_BLOCK.md -- awaiting referee
- PROVED (Block Lemma): C_grad depends on (k, Omega) only through kappa = |k|Omega, via b, delta, kappa' and |beta|, all of which increase in kappa. Each parameter enters the mid_k0Fi arithmetic monotonically. So evaluating with b and delta at kap_min and kappa', |beta| at kap_max bounds a whole block of k and Omega at once.
- PROVED: mid_k0Fi Lemmas E0, T, N, S and TA hold for every k != 0. For S and TA this uses only a = 12.5 and delta >= delta(1). This closes the open "recheck for general k" in mid_k0F2 §3.
- FLOAT PREVIEW: 9 blocks cover 2 <= k <= 80, with Omega in [0.380, 0.437]. The largest block bound is 284.8 (k=2); the Omega-exact value is 261.6. This is against 441.4 for k=1 on the same interval (404.0 with Omega exact). Lemma U covers k >= 81 with D <= 89.3. So sup_{|k|>=2} C_grad < C_grad(1) bound, and C5 is closed modulo the iv run.
- Depends on mid_k0F2 Lemma U (awaiting referee). C2 and C3 are unchanged.
- Files: mid_kge2_BLOCK.md, mid_kge2_block.py. MORNING_RUNS: PROPOSED mid_kge2_blocks (iv, about 20-40 min).

## mid-k0grad-sup-on-circle — ACCEPTED (referee)
- Re-derived by hand every entry of mid_k0gradcirc_LEMMA.md §Proof. I expanded h22, h11 and h12 from the brackets in mid_k0gradcirc_consts.py/Hs. All three match, including the identity ζ(ε1−ε0) = ½+ε_δ.
- Watson/DLMF 10.40(ii) conditions checked. For K0 and K1 truncated at ℓ=1 we need ℓ ≥ |ν|−½, which holds. The second-order terms a2(0)=9/128 and a2(1)=−15/128 are correct and give ε_δ ∈ [−3/(16ζ), 0].
- Constants rechecked: E22 → t²+4.25t+0.375 and h11 → t²+7t+0.75 (both use s², c² ∈ [0,1] and η ≤ 2). h12 → t+2.5+0.9375/ζ. The weight sups give 8.067 ≤ 8.07, 2.6757 ≤ 2.676 and 0.5686 ≤ 0.569. The h22 remainder of 5.67 is dominated by 8.07.
- The bound holds for every ζ > 0, so there is no small-ζ restriction. The limsup lower bound (t=5/2, ζ→∞) is valid.
- Norm consistency: the lemma and Hs use the spectral norm, and GRADOUT's C2 is an operator-norm bound. No mismatch.
- Re-ran mid_k0gradcirc_consts.py (<5 s). It reproduces the B table and gives a max ratio exact/B of 0.99990. This is float only, and the proof does not rely on it.
- Caveat: B is evaluated in float. The margins are adequate and the constants are rounded upward, but an interval re-evaluation of B(a·R) at the R actually used downstream is cosmetic. Monotonicity along rays is not proved and is not needed.
- Not yet done: C2 → B(aR) has not been propagated into mid_k0grad §2–3 / mid_k0bud. No MORNING_RUNS entries to review.

## mid-k0Fx-kall (mid_k0Fxk_) -- mid_k0Fxk_KALL.md -- awaiting referee
- FOUND: the crude ratio bound using only ρ≥1 fails (it reaches 50.7 at k=9). The κ'K₁ long-wake piece needs δ(k) to be kept inside the integral.
- PROVED: the exact identity κ'²=2bδ.
- PROVED Lemma B: the T_A and T_B integrands increase in κ' and |β| and decrease in b and δ. So a κ-block (which also covers the Ω-interval) is majorised by one evaluation.
- PROVED Lemma L: a closed-form tail Ψ(k)=b^{-1/2}e^{-δ/2}·quadratic(b)·J_w for k≥K, and Ψ is nonincreasing (d lnΨ/db<0 since b≥12.5).
- FLOAT (x-sup sampled):
  - Ω exact: T_A(1)=19.87 and νT_B(1)=0.680. For blocks k=2..39 the maxima are 18.38 and 0.625 (at k=2). Ψ(40) gives 0.65 and 0.013.
  - Ω∈[0.380,0.437]: k=1 gives 20.82 and 0.715. Blocks give 19.68 and 0.674. Ψ(40) gives 0.71 and 0.014.
  - So the k=±1 constants dominate all |k|≥2, with a 7% margin.
- Remains: interval, Lipschitz-in-x sup (same as mid_k0Fx C1). No MORNING_RUNS entry.
- Files: mid_k0Fxk_KALL.md, mid_k0Fxk_block.py, mid_k0Fxk_table.py, mid_k0Fxk_pieces.py.

## mid-T2-circulation-alt — ACCEPTED_WITH_CAVEATS (referee)
Checked (pure math plus one arithmetic check, no runs, no MORNING_RUNS entries to review):
- §2 core identity VERIFIED. At r=1, u≡0 for all t (total velocity, no-slip), so the ikΩu, (ωu^⊥)_k and ∇(|u|²/2) terms have zero tangential loop integral. The viscous term gives −ν∮∂_rω_k dθ under the stated convention ∇^⊥f·e_θ=∂_r f. curl M_k = vorticity row = 0 plus Stokes on the annulus gives ρ-independence. H¹_dR(D)=ℝ, so the single-valued pressure holds iff G_k=0. This is correct and uses only the wall trace, so T2's pressure step no longer depends on σ.
- μ = 1/(2π·0.04) = 3.97887 VERIFIED. The bound |G_k| ≤ 2πν·(per-k summand of b) holds: b = Σρ^{|k|} sup W_ω∇W|∇ω_k| (ASM l.303), and the sup reaches the wall when the weights are ≥1 at r=1, which is TRUE for the §8.4 weights (W≥1). The row is linear, so Lip(DF) and Z₂ are unchanged; only Y and Z₁ must include the new rows.
- §1 negative result: logic sound (ψ = a log r is admissible under uncapped W|∇ψ|, and U∂₁∇θ = ∇(U∂₁θ) is a single-valued gradient, so the Oseen far field is ∝ e_θ/r). The kernel of DF(x̄) itself (not Oseen) is PLAUSIBLE only, via a Fredholm perturbation. The worker's "PROVED modulo" label should read PLAUSIBLE.
- §3 squareness (row paired with a χ log r column in the finite block) is correct. The index +1 claim is PLAUSIBLE, not proved.
Caveats / errors:
1. Even-k automatic vanishing needs the spatio-temporal symmetry class to be IMPOSED in X (not merely true of the orbit). Otherwise the even-k rows are also needed. ASM l.48-49 still carry the swapped parity. The worker's parity is correct physically: ω(x₁,−x₂,t+T/2) = −ω gives odd k even in x₂ and even k odd in x₂. ASM must be fixed.
2. Notation clash: the worker's "b_k" is the per-harmonic summand of ASM's b, not ASM's b_h/b_k (vector labels, l.311).
3. §2 corollary (G_k=0 ⟺ Γ_k(∞)=0) stays PLAUSIBLE; T2 does not need it.

## mid-T2-cite — ACCEPTED_WITH_CAVEATS (referee)
Checked mid_T2cite_NOTE.md against mid_T2reg_LEMMA Step 3 (l.96-117) and ASM_THEOREM §2.1 (l.45-54). No runs; MORNING_RUNS has no entry from this item (nothing to approve).
VERIFIED (by hand):
- Parity algebra: e^{ikΩ·T/2}=(−1)^k with ΩT=2π, so ω_k(x₁,−x₂)=−(−1)^kω_k: even k odd in x₂, odd k even. Agrees with lemma l.79 (G_k(Rx)=(−1)^k R G_k) and l.126. ASM §2.1 l.47-48 are indeed swapped. The l.54 flag is correct and more serious than a typo: under Fix(S) the instantaneous lift/circulation is NOT identically 0; only the even-k parts vanish. Odd-k Γ_k is killed by the decay argument (lemma l.81-90), not by symmetry. Patch text OK; assembly team must apply it.
- Cutoff reduction §3: F and g are correct (Δ(χu)=χΔu+2∇χ·∇u+(Δχ)u; ∇(χπ₀)=χ∇p+π₀∇χ). v=0 on both boundary circles, and ∫g=0. The needed g∈W^{m+1,q} and F∈W^{m,q} use only u_k∈W^{m+1,q}(𝒪'), which H(m+1) supplies. The global theorem's hypotheses (bounded C^∞ annulus, n=2, 1<q<∞) hold. C is k-independent.
- Bibliographic data: Cattabriga 1961 (Padova 31, 308-340) and ADN II (CPAM 17, 1964, 35-92) are correct. Theorem numbers remain VERIFY-NUMBER, as the worker said. Once §3 is adopted this is harmless, since only the hypotheses of (A) are used.
CAVEATS / GAPS (not errors in the result, but the write-up needs them):
1. Pressure in the induction. For m≥1, F contains (p_k−p̄_k)∇χ ∈ W^{m,q}, which needs a weighted k-sum Σ(1+|k|)^s‖p_k−p̄_k‖_{W^{m,q}(𝒪')}<∞. H(m,s) as defined (l.97) is only about u. So the induction hypothesis must be strengthened to H'(m,s): the u-bound plus Σ(1+|k|)^s‖∇p_k‖_{W^{m−2,q}}. For m=1 the base comes from the m=0 step via Nečas (whose right side has |k|‖u_k‖, handled by H(0,s+1)). The note's "slightly larger annulus" phrase gestures at this but does not state it.
2. Regularity vs a priori. (A) is quoted as an estimate for (u,p)∈W^{1,q}×L^q. One sentence is needed saying that Cattabriga/Galdi give existence of the W^{m+2,q} solution and uniqueness in W^{1,q}×L^q/ℝ, so (v,π) IS that regular solution. It is standard, but it must be said.
3. Near-boundary part is fine; interior terms need nothing more (A' contains everything up to r<R').
No norm mismatch found beyond caveat 1. The W^{1,q}→W^{m+1,q} correction to mid_T2reg_LEMMA l.110 is endorsed.

## mid-T2-exterior — ACCEPTED WITH CAVEATS (referee)
Verified by hand/tiny checks:
- Decision (b)/reading G is consistent with D3, ASM_K0 M1 and ASM_NORM_RB (domain r ≥ 1, line 4). The contradictions at ASM_THEOREM §2.3 l.76 and N5.6 l.156 are confirmed by reading those lines. The §5 replacement text is acceptable. It has not been applied to ASM_THEOREM; that is the assembly team's job.
- Prop A: correct as a statement about what can be checked, not a falsity claim. Accepted.
- Lemma E1 and Thm E2: the argument is correct, conditional on the ASM_NORM_RB seminorm definitions. The E2(3) ω-decay exponent was not re-derived.
- E4(ii): I rechecked the sign and support. With G = νJ(R/r)1_{1<r<R}e_r we have div G = 0 inside, and −∫G·∇φ = −νR∮Jφ(R) because φ(1) = 0. This matches the distributional −νΔω layer. The cost ν·2(2+R) = 4.16|J| at R = 50 is below the stated 8|J|. Correct.
- E4(i): correct. A single layer lies in B^{-1}_{∞,∞}, not in C^{α−1}, so it is not f + div G with G in C^α.
- E5: I rechecked the divergence-theorem signs (n = −e_r at r = R), and (Z_k) matches. The k ≠ 0 Oseen kernel decays exponentially: Re√(1/4ν² + ikΩ/ν) > 1/(2ν). Correct.
- The ASM_T2REG Prop 3.3 "single layer not in Y" reason fails at k = 0. The error is confirmed; it is harmless for x*.
Errors and caveats:
1. E4(iii): C_χ is mis-defined. The ∂_r² term of Δ[(r−R)χ(r−R)J] is (sχ)''·J, not s(sχ)''. So C_χ must include sup|(sχ)''| = sup|2χ'+sχ''|, which is O(1/width²·width) and is not small. The 1e-8 estimate survives only up to this O(10) factor.
2. E4(iii): the weight "sup_{R<r<R+1}" was evaluated at r = R: 2847 against 2945 at r = R+1 (R = 50). Only the float estimate is affected, by 3%.
3. E5 assumes ω̄_ext is a homogeneous Oseen solution. Under the adopted §2.3, x̄_ext = Oseen extension + u_E (K0-Y). If u_E has k ≠ 0 odd content, (Z_k) must add ∫_{r>R}ω_E,k. As stated, (Z_k) holds only if u_E is k = 0 (mean) only; that needs confirming.
4. Prop E3 and the Corollary depend on ASM_T2REG Lemma 3.2 (unrefereed), so they are PROVED-CONDITIONAL.
MORNING_RUNS: no entries added by this item; nothing to review.

## mid-asm7-Xweights — ACCEPTED_WITH_CAVEATS (referee)
Checked mid_asm7x_XWEIGHTS.md against mid_asm7_LEMMA_A_LEAF (A-Z0, l.29-34), ASM_THEOREM §10.2-KW, §9.2-R1 (Ŵ² = (1+r)(1+s(d)), s ≥ 0).
- VERIFIED: Ŵ|h_1| = (ŴV)^{-1}·Ŵ²V|∇ψ_1| with ŴV ≥ (1+r)^{1/2+σ}; d case uses V^{-1} ≤ (1+R0)^{-σ}. Lemma correct on r ≥ R0.
- VERIFIED: realness factor 1/2 is consistent. In (A-Z0) a_h, d_h are sups of a SINGLE harmonic and the leading 2 already counts the ±1 terms, while a_X, d_X each contain both equal k=±1 terms. No double-counting.
- VERIFIED (re-evaluated): α = 0.0435/0.0157 and δ = 0.2214/0.1577 at R0 = 25/100 (σ = 1/4, ρ = 1).
- VERIFIED: the max form is valid, since Z0 ≤ c1 a_h + c2 d_h ≤ max(c1α, c2δ)(a_X + d_X).
- Correct: κ_W does not belong here. The original weight-1 Z0 line was valid but loose, and there was no error.
Caveats: (i) the result depends on §10.2-KW (R-b, still pending). Under the §9.1 uncapped fallback only α, δ ≤ (2ρ)^{-1} holds. (ii) a1 and d1 remain in the Lemma-A amplitude convention (leaf §4 item 6). Whoever evaluates this must not mix it with the 2|v̂1| convention. (iii) τ_R, B_in in the (Y0 = W² flux) norm pair, and a1, d1 at Re=50 are still OPEN.
MORNING_RUNS: this item added no entries, so there is nothing to approve.

## mid-tauR — ACCEPTED WITH CAVEATS (referee)
Checked by hand against mid_tauR_DTN_DEFECT.md, ASM_LIPSCHITZ §4, ASM_YNORM_K0DTN.
- VERIFIED: T2. f = −1_A G is in L^∞ with compact support, so by Oseen ellipticity u ∈ W^{2,p}_loc and u, ∇u, ω, ψ, ∂_rψ are continuous at r=R. In distributions curl(1_A G) = 1_A curl G + ∇1_A×G, with ∇1_A = −e_r δ(r−R) at the outer edge and e_r×G = G_θ. So ν[∂_rω] = ±G_θ, there is no δ′, and [ω]=0. The feared gradient jump in u does not occur. Confirmed.
- VERIFIED: T1. The curl of the Oseen tensor kills the harmonic part, which leaves derivatives of e^{kx1}K0(k|x|). Graf's theorem gives the decaying K_m expansion on r>R1, so ∂_rω⁺ = Λ0ω exactly. The m=0 term of the ψ-row is still open, as the worker says.
- VERIFIED: the bound (1/ν)(a_a g_b + a_b g_a) and 2/ν = 50 at ν=0.04 (arithmetic). The consequence also holds: τ_R adds a separate term to the DtN rows and is not a multiplier "× b_in" on (A-quad). The mid_asm7 Y0/Z0 lines must be reworded.
- NORM MISMATCH FOUND (not the worker's error, but it must be fixed before this bound is used): the files disagree on what the k=0 ω-DtN row is.
  - ASM_LIPSCHITZ §4 defines it as ∂_rω − Λ_kω. The worker used this, and it is the right definition.
  - ASM_YNORM_K0DTN §1 writes it as the trace row g₀ = ω₀ − Λ₀ω₀ and justifies the weight Ŵ from "a trace condition carries the X-weight of ω₀".
  - ASM_LIPSCHITZ line 98 recommends W² for the ∂_r ω rows instead.
  - For a ∂_r-row, the Ŵ choice in ASM_YNORM_K0DTN rests on a misstatement, so the weight of the row where τ_R lands is not settled. The τ_R bound scales linearly with that weight: Ŵ ∈ [10.05, 14.21] versus W² on r=R.
- NOT VERIFIED: g1 and g_h (these need data); whether the interior rows use the limit from inside at r=R; the m=0 D-column match; whether X controls sup_{r=R}|∇h| (the ∂_rω row is controlled only through b₀, which is dropped under R-b; see ASM_YNORM_K0DTN §2(b)). If X does not control it, the Z0 part of τ_R cannot be bounded in X, and the margin-cut route has to be used for Z0.
- The g1-tiny remark is only an indication, and the worker says so.
MORNING_RUNS: this item added no entries, so there is nothing to approve.

## mid-k0-lip — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_k0lip_consts.py (<2 s): cG=0.25/0.177, cF=7071 (σ=1/4, r=1e8) / 0.7071 (σ=1/2), cT=0.354/0.25; all six cap values reproduce. No MORNING_RUNS entries added (none to review).
VERIFIED (hand): G, T, F monomials; Wiener Σ_j x_j y_{-j} ≤ (Σx)(Σy); sum-norm ⇒ coefficient = max ordered-pair coeff; Y=Y0+Y1 ⇒ L_quad = L0+L1; c_F ≤ 1 at σ=1/2 (both t≥1 → 0.912 and t<1 cases); NK cap 1/(2B²Lip) and the decade margins (1.34/1.51 pass; 1.54/1.76 fail).
ERROR (non-fatal, must fix in LIP.md §1 F-row/§3): c_F quotient is misstated. Correct: W³/(Ŵ⁴V²) = (1+t)^{3/2}(1+r)^{-1/2-2σ}/(1+s)² = [(1+t)/(1+r)]^{3/2}(1+r)^{1-2σ}/(1+s)², NOT (1+r)^{1/2-2σ}. Upstream growth is r^{1-2σ} (r^{1/2} at σ=1/4, as the 7071 ≈ 2^{3/2}·1e4/4 float actually shows), not r^{1/2-2σ} / "(1+r)^{1/4}" — the written exponent would give NO blowup at σ=1/4, contradicting the file's own number. Threshold σ=1/2 and both conclusions (∞ for σ<1/2, ≤1 at σ=1/2) are unchanged since the σ=1/2 bound used the correct form.
NOT VERIFIED / caveats: bump construction showing c_F=∞ is sharp (not an artefact) is ESTIMATE only; all caps optimistic (B lower bound, C_Lamb MISSING); Lip excludes DtN/wall rows and L_mix; conditional on a0=sup W|v0| which §10.2-R1 flags false (N57V); σ=1/2 costs 14.2× in the k≠0 residual weight at R=200 — not yet fed into forward residual budget.

## mid-k0Fx-supx (mid_k0Fxs_) -- mid_k0Fxs_SUPX.md -- awaiting referee
- Closes C1 of mid-k0F-exterior: the sup over x was sampled.
- PROVED §0: T(k)=T(-k), and theta-reflection symmetry.
- PROVED §1: closed-form far field for r>=R+L. It uses m_j = sup(1+d)d^j e^{-ad} (m0=1, m_1/2=0.126355, m1=0.031876) and the monotonicity of (1+rho/R)rho^{-1/2}e^{-delta rho} for rho>R. At k=+-1, L=1000 it gives T_A<=5.43 and nuT_B<=0.139; at k=+-2, L=500 it gives 0.0144.
- PROVED §2-3: a monotone enclosure of the majorant integrand and of its a.e. gradient, and the cell lemma: sup_cell T <= sum_j |A_j|[H(xc-y_j)+(ex+e_j)Gt]. rho_min = sqrt(r0^2-ex^2)-R_b.
- BUILT: mid_k0Fxs_cert.py (adaptive bisection), mid_k0Fxs_lib.py.
- CERTIFIED (float, 1e-9 safety): the argmax patch k=1 T_A [1.3,1.5]x[200,201] <= 20.49997, 0 failures (79 s; over the few-seconds rule, noted). Also [2,pi]x[200,201] and [0,pi]x[600,1200].
- PROPOSED MORNING_RUNS mid_k0Fxs_cert: 4 lines, full box. Not run.
- Open: directed rounding; an Omega interval (the monotone structure allows it; not implemented); |k|>=3.

## mid-lamb-const — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_lamb_consts.py (<1 s): output matches the claims exactly (M(1)=16.776, C2=236.0, c1=7.690, c2=26.70, N_near=131.43, S1=8.160, S2=36.01, A=230.95, total 793.8). No MORNING_RUNS entry was added, so there is nothing to approve.
Checked by hand:
- Kernel: v = grad^perp of Psi * curl div T puts 3 derivatives on Psi. The (2,2,2) component d2Phi - h12 - nu Phi12 is correct because d2^2 Psi = Phi - d1^2 Psi. The Laplace Frobenius sum h11^2+3h12^2+3h22^2+h12^2 = 4(h11^2+h12^2) gives 1/(pi|z|^2), which is correct. For the nu Phi_pq block, Phi11^2+4Phi12^2+3Phi22^2 <= 3|D^2Phi|_F^2, so a factor of 2nu is enough (conservative).
- Near kernel: nu*Phi = g/(2pi) because nu*a = 1/2, so the logs do cancel. The prefactor a^2/pi is 2x conservative (the true value is a^2/2pi). Rescaling dz = dw/a^2 is handled correctly, and int_{|w|<1}|ln r| = pi/2 is correct.
- (W1)/(W2) derivation is correct. The II_2a bound (1+d(x) <= 1+d(y)+2|z|) gives 2 ln(a rho/2) + 4 sqrt(rho), which matches.
- III shells: the angular Gaussian integral gives the S1 (sqrt L) and S2 (log L/r0) structures, and the shell ratio inequality holds.
- III |y|<rho/2: the file calls it "Gaussian in y2", but the Gaussian is in z2 = x2-y2, i.e. centred at x2. This is harmless, because the bound uses sup m(s) for the Gaussian part and drops the Gaussian for the ln+ part. The 8 sqrt(1+rho/2) term checks out (int ln+(K/(1+s^2/4)) ds ~ 8 sqrt K). The regions cover everything: |y|<rho/2 forces |z|>rho/2.
Caveats (not errors):
- C1: This is a whole-plane result that takes sup W^2|T| over all of R^2. The assembly team must extend the Lamb data T across the cylinder, e.g. with a cutoff, and charge the extension to the norm. Where a cylinder is present, the exterior-domain correction (Stokes-layer/boundary term) is NOT covered.
- C2: The m(s) sub-bounds (6.13, 3(1+s)^-1/2) and the near-kernel constants G'(1), G''(1), GQ were not re-derived line by line. They are plausible and slack enters only through small pieces I and IIIb, but IIIb (339) depends linearly on 6.13.
- C3: E3 (the ||A|| factor and the quadratic Lipschitz factor) is still open, so the "closes at 1e-10" branch is unblocked only as far as C_Lamb is concerned.
Verified: C_Lamb(200) = 800 for the whole-plane model. Estimated only: the true constant is about 1e2.

## mid-lemA-int-fix — ACCEPTED
Referee re-check (exact Fractions, <1 s): 10*1.77246*7.07107 = 125.3318873 <= 125.33189; 10*1.77246*14.14214 = 250.6637746 <= 250.66378 (both now rounded UP, fixing the directed-rounding violation).
Numerators: 139.52961 (exact) and 266.247796 <= 266.24780. Quotients 139.52961/52 = 2.68326173 <= 2.683262; 266.24780/202 = 1.31805842 <= 1.318059. Sum 4.001321 <= 4.01 (target met).
Also re-verified inputs used: 3*1.25332 = 3.75996; 4*1.60944 = 6.43776; 2*0.693148+6.43776 = 7.824056; ln(625)=4ln5, ln(2500)=2ln2+4ln5; divisors 2(1+R0) = 52, 202; sqrt(2R0) = sqrt50, sqrt200. No norm/formula mismatch.
Not re-derived here: validity of the closed forms (inherited from FFA Lemma A0, ACCEPTED_WITH_CAVEATS incl. D-in / D-ext caveats). No MORNING_RUNS entries added; none to review.

## mid-lemA-outer — ACCEPTED_WITH_CAVEATS (referee)
Verified (re-checked): K(2,100)=N_k/101²+(π/2+6.63π)/100 = 0.224708 (double) ≤ 0.224712 hand (355/113>π, upward) ≤ 0.2248; 2K(2,25)=1.8136; K_Γ(25)+K_Γ(100)=4.0013 ≤ 4.01; 2·0.2248=0.4496. (i) is only a restatement of accepted FFA2 §1 — no new credit. (ii) proof logic sound: Lamb split, layer at r=R cancels (orientation −y/R vs +y/R correct) given φ=a·b continuous; Ŵ⁻⁴ ≤ (1+r)⁻² since Ŵ² ≥ 1+r; A0 with q=2 applied at R≥2.
Caveats: (1) (ii) is CONDITIONAL on G7-ext (α₁,δ₁ unproved) — it moves, does not close, the gap. (2) Coupling form needs h (both h₁,h₋₁) continuous across r=R too, not just v̄; must be stated as a property of the X-space / extension map. (3) E∗f_out must be read as the L→∞ limit over annuli (f_out itself is only |∇φ|~Ŵ⁻³-ish, not absolutely A0-integrable without the Lamb split); state that definition explicitly. (4) Output still unweighted sup|u| — norm mismatch with X (Ŵ-weighted) remains (FFA §6.2). No MORNING_RUNS entries added; nothing to approve.

## mid-grad-cylfac — ACCEPTED_WITH_CAVEATS (referee)
Re-ran: mid_gcyl_ratio.py (<10 s) reproduces the max ratio 1.3729 (rho=24, theta=pi). I rebuilt the Graf table independently (mpmath 120 digits, |m|<=80, 401 angles): with alpha_m = e^{a rho}e^{aR}K_m(aR)I_m(a rho)(-1)^m (a source at (-rho,0)), ||alpha||_1/sup_{r=R}|field| = 2.738e5, 7.494e10, 5.617e21 at rho = 0.5, 1, 2. This matches the claims. Without the (-1)^m the ratio is exactly 1. The whole effect comes from upstream placement plus alternating cancellation, as the worker says.
- VERIFIED (hand): Lemma 1. g_m(R,theta) = e^{aR cos theta}/e^{aR} e^{im theta}, so |sum alpha_m g_m| <= e^{-aR(1-cos theta)}||alpha||_1. This is exact. The Y-trace weight W(R,theta) varies by less than a factor of about 7 around r=R, so it cannot offset e^{2a rho}. So ||A_alpha||_{Y->l1} is at least about 1e5 for data supported near the body, far above the ~658 the b0 row can afford. The conclusion holds: the alpha-route removal of 1+C_B fails.
- VERIFIED: the gradient reduction. L has constant coefficients, and d_j omega_c is homogeneous and decaying, so Lemma B applies to it. The tangential trace identity d_T omega_c = d_T omega_P on r=R is correct. The normal trace is not controlled, and this is correctly flagged.
- VERIFIED (arithmetic): 3.27e4/7e3 = 4.67. Caveat: this treats B as (factor)x B_P and inherits every mid_k0lip caveat (C_Lamb, Lip excluding DtN/wall rows). "<= 4.7" is a threshold under that model, not a hard constant.
- ESTIMATED ONLY: the O(1) true constants (1.37, 1.81). These come from single-source lower bounds on a float grid and are correctly labelled.
- CONSEQUENCE, now binding: the accepted e-row "+5.1011·||A_alpha||" fix and the beta (Lamb-Oseen) coordinates for a0 are only valid if ||A_alpha|| is bounded, and it is not. Both are downgraded to REQUALIFY: they need the trace norm in place of l1 alpha.
- Not decided (the item's question): whether the factor is 27.6 or O(1). The honest answer is "open". 27.6 is the only proved value, and it fails the 1e-10 budget.
MORNING_RUNS: this item added no entries, so there is nothing to approve.

## mid-asm-k0-convention — ACCEPTED_WITH_CAVEATS (referee)
Files: mid_k0conv_NOTE.md. No MORNING_RUNS entries added (checked); nothing to approve.
VERIFIED (referee): constants match mid_cylcorr25_R25.md lines 19-22/34/42 (1242.15, 8.06, 5.1011); C_H = √26/(1−1/(8aR)) re-evaluated with a=12.5, R=25 → 5.1011. Lemma U correct (e^{-ax₁} conjugation gives (Δ−a²)φ=0; I_m branch excluded since e^{ax₁}I_m(ar) grows downstream; K_m(aR)>0). Items 1,2,3,5 of the double-count audit correct: g, D, α each bounded once, provided the C_B/d_int, (1+C_D)/P_ee, C_D-caveat columns are deleted. Item 6 (α₀ ∝ Φ enters D-row; data slot vs unknown, not a double count) correct; numeric value MISSING as stated.
ERRORS / CAVEATS:
1. [SUBSTANTIVE] Item 4 row count is wrong as written. Old: unknowns ω₀^ext + exterior-equation rows (square block) + one DtN row/mode, which is the interior k=0 boundary condition at Γ. New: that block is eliminated, α_m (one unknown per mode) is added, and the DtN row is replaced by a VALUE-matching row h = ω_P|_Γ + ω_c[α]|_Γ. Net result: +1 unknown per mode, 0 rows, and the interior k=0 vorticity problem loses its boundary condition at Γ. Squareness needs TWO matching rows per mode (value AND ∂_r, i.e. C¹ matching; ∂_r of e^{ax₁}K_m(ar) mixes modes m±1 through e^{ax₁}), or else keep Λ₀ as the interior BC and make α a derived function of h (then α is not an X unknown either). Before §3's table is used, the note must say which. Lemma H's use is unaffected.
2. [RIGOR] "Holds identically by construction" is only true at a fixed point: g contains ω₀·u terms on Ω_R, so ω₀^ext = ω_P[g(ω₀^ext,…)] + ω_c is implicit. That is the j=0 monomial the note already marks open, but the Schur-complement "equivalence" is for the linearization only. Say so.
3. Status stays conditional on mid_cylcorr25 (still awaiting referee).

## mid-walpha-tradeoff — ACCEPTED WITH CAVEATS
Referee checks (sympy, <1 s): the §3 (R3) root formula solves 2L(y_r+λy_α)(a_r+λa_α)=δ² identically (residual simplifies to 0). C_H=√26/(1−1/2500)=5.1011 re-evaluated.
VERIFIED: W1 scaling (row α ×λ, column α ×1/λ, diagonal invariant; e ≤ N_r+(C_H/λ)·λ‖α‖ ⇒ factor max(1,C_H/λ)); A-norm ≤ a_r+λa_α is a valid (sum-of-maxima) upper bound; μ-cancellation under H2; Z2-bound minimised at λ=C_H; window [λ_lo,λ_hi] is sufficient (Z≤1−δ and 2Y0Z2≤δ²≤(1−Z)²); λ-free necessary condition 2L(y_r+C_H y_α)(a_r+C_H a_α)<1 is necessary for λ≥C_H.
CAVEATS / ERRORS:
1. W2 "optimal λ lies in [C_H, max(C_H,λ_eq)]" is overstated. "Optimal" is multi-objective. For λ<C_H, Y0 and the j≠α columns of Z DEcrease as λ decreases, and the Y0·Z2 product L·C_H(y_r+λy_α)(a_r/λ+a_α) is not monotone (its minimum is at λ=√(y_r a_r/(y_α a_α)) when that is <C_H). So admissible λ<C_H can exist when y_α≫y_r or a j≠α column binds. Statement to use: the window of §3 is SUFFICIENT; λ_lo≥C_H is a design choice, not a necessity. The lemma itself flags the y_α-dominant case in §3; W2 must carry the same restriction.
2. §4 is an upper-bound statement only. "Z2 ≥ L·C_H·a_α" bounds this estimate from below, not the true Lipschitz constant. It is also conditional on mid_gcyl Lemma 1, which is unrefereed. The step from "‖α‖ ≥ e^{aR(1−cosθ)}|ω|" to "the α-row of A has a_α ≳ e^{2aρ}" is not proved: it requires the residual space Y_r to contain fields with sources at distance ρ beyond R, which depends on the chosen Y-norm and domain. Treat §4 as a HEURISTIC warning, not a theorem.
3. H2 (affine I2 rows) is unchecked against ASM_THEOREM, as the worker stated.
No MORNING_RUNS entries were added, and none are needed.

## mid-cylcorrcap-fix — ACCEPTED
Referee check of mid_cylcorrcapfix_LEMMA.md.
- §0 diagnosis is correct. (1+t)^{-1/2} is decreasing, so (1+min(d,1))^{-1/2} = max(S0,(1+h)^{-1/2}). A max of supersolutions is a subsolution-type object, so the comparison argument does not apply. The retraction of 32.63/45.84/64.47/90.78 stands, and the parent line 35 citing "comparison for min of supersolutions" is void for §1(c).
- Lemma W VERIFIED by hand. Concavity of tanh on [0,∞) gives tanh d ≥ d·tanh1 on [0,1], and monotonicity handles d≥1. The step 1+x/t ≤ (1+x)/t holds because t=tanh1<1. Recomputed 1/√tanh1 = 1.1458775 ≤ 1.1459.
- §2(a,b) chain VERIFIED: Ŵ_c ≤ 1.1459 Ŵ_h and T̂_h ≤ T̂_c. Products recomputed: 39.4075, 55.5418, 78.2764, 110.3616. The stated 39.41/55.55/78.28/110.36 are valid upper bounds (55.55 is loose but still valid).
- §2(c) Lemma H: consistent with parent §3, which uses only Ŵ ≤ W. Ŵ_c ≤ W holds because min(d,1) ≤ 1 = the uncapped weight factor bound. C_H = 5.1011 stands.
- §3 designation: Ĉ_B = 34.39 (R=25), smooth cap, binding downstream. Accepted.
- Caveat (inherited, not new): 34.39 is a float value, not an interval enclosure, and the √R growth and gradient rows remain open. No MORNING_RUNS entries were added, so there is nothing to approve.

## mid-cylcorr-cap-propagate — ACCEPTED_WITH_CAVEATS
Referee re-ran all §3/§4 arithmetic (<1 s): 35.39·1242.15=4.396e4, 35.39·8.06=285.2; caps 2.187e-9 (B=7e3), 5.55e-11 (4.40e4), 1.90e-10 (19.10·1242.15), 1.75e-12 (35.39·7e3); B_max(1e-10)=3.27e4, B_max(1e-9)=1.04e4; 1+Ĉ ≤ 26.33 (e-row), ≤ 4.87 (b₀ row). All reproduce.
VERIFIED: §1 capped Theorem C is a valid substitution (only uses Ŵ≤W on data side and the capped barrier on output); §2 capped Cα follows since Lemma H constant is norm-monotone. Conclusion "Ĉ_B never enters α route" correct.
Caveats: (1) all caps are ESTIMATES (B lower bounds; C_Lamb missing) — correctly labelled. (2) R ≲ 13.6 uses a pure √R model 34.39·√(R/25); this conflicts with the stated barrier floor 17.4 (model is not affine-with-floor) and the quoted Ĉ_B(200)=96.3 vs model 97.3 — the R threshold is heuristic only, and smaller R also degrades C_ΦC_tot/far-field constants not re-checked. (3) Norm-consistency note is right: under mid_k0lip X_0 (uncapped W) the operative constant is C_B=18.10; the Dirichlet uncapped margin of 1.9× is thin and itself an estimate. (4) 34.39 float-only.
MORNING_RUNS: none added; nothing to approve.

## mid-cylcorr-grad-fix — ACCEPTED_WITH_CAVEATS (referee)
Re-checked (hand + seconds of mpmath):
- Lemma Q: re-derived. w·e_r = (−½cosθ + ½K_m'/K_m)g_m on r=R (νa=½). The Bessel angular integrals and the two Wronskians (at m and at m−1) sum to 2/x, giving F_m = −π/(a e^x K_m(x)). VERIFIED. Mode values reproduced: 3.546324 (m=0), 3.540663 (m=1), 1.413726 (m=24).
- κ = √(4π)/(1−1/2500) = 3.546326 ≥ the m=0 value 3.546324. The bound is valid but has almost no slack (2.5e-6). It relies on K_0 ≥ √(π/2x)e^{−x}(1−1/(8x)): for ν=0 the remainder after the first term has the sign of the next term (+9/128x²), so the bound is OK. The constant 0.23183 = √1326/(50π) = 0.231821 is VERIFIED, and 0.23183·3.5464 ≤ 0.8222 is VERIFIED.
- E2: |∂_rφ_m| = |r^{-1}∂_θφ_m|, so |∇φ_m| = √2|m||c_m|r^{-|m|-1}. The weight is monotone for |m|≥1, so √1326 = 36.4143 holds. VERIFIED. The alternative constant 51.50 is also correct.
- M_a: p(0.04332) = −4.444e-5 and p(0.04333) = +1.972e-4 (exact). Upper bound 0.126371 ≤ 0.12638; value at d=0.0433 is 0.126355 ≥ 0.12635. VERIFIED. The parent's M ≤ 0.1264 and B = 11.620 stand.
Caveats (not errors in this item):
- C_w(m) (5.709–5.983) is still a float carried over from the parent. The per-β constants 6.53–6.81 are therefore only as rigorous as C_H.
- The bound is in ℓ¹(β) (Σ|β_m|). The assembly's β-norm must be checked to be ℓ¹, or a conversion (e.g. a weighted ℓ²→ℓ¹ step with mode count) must be added. This is a possible norm mismatch.
- E3 (particular part ω_P) is still open. Lamb–Oseen completeness is still unchecked against the ASM ansatz.
- Q is now an extra unknown next to Γ. The mass-flux compatibility of the full ansatz (is Q forced to 0 by the far-field/uniform-flow conditions?) is not addressed.
MORNING_RUNS: this item added no entries, so there is nothing to approve.

## mid-tail-mweight — ACCEPTED_WITH_CAVEATS (referee)
Re-ran mid_tailmw_consts.py (<1 s): B=11.6238, w0=12.163, w24=39.0587 (HG table form 39.0603), 12.2+1.08m first fails at m=5, C1 float 2.1536 (limit 2.1552), C2 float 0.4259, C3 ratios increase to 53.87 (limit 53.88), C4 50.65/11.88/3.71. All match the file.
Hand checks:
- σ_m ≤ p/x + p²/(2x²) (from √(p²+x²) ≤ x+p²/2x), so w_m ≤ the accepted HG A_m+B q_m form, and it is linear in p for p≫x. The sharper weight is valid and needs only the same Segura upper bound (T5) as HG. VERIFIED.
- w_m ≤ 11.624+2.1552p: (1+1/R)·2p/c8 = 2.0808p and B·2p/x = 0.0744p. VERIFIED. C1: w/(1+m) ≤ 2.1552+10.546/(1+m) ≤ 2.561 for m≥25. VERIFIED.
- C2 rigorous: Σ_{m≥25}(1+m)²/m⁴ ≤ 1.0816/24, and 2.561·1.04·√(2/24) = 0.769. VERIFIED. The 0.426 value is float with an ad hoc tail term (FLOAT).
- C3: q_m > (m+√(m²+x²))/x gives |μ_m| ≥ √(m²+x²)/R for m ≥ 0. For m < 0 the claim relies on q_m depending on |m| and on the sign convention of μ_m; not written out, but the bound only gets larger. The script samples m only at 5 points. I closed the sup analytically: (c+bm)/√(m²+x²) ≤ √(b²+c²/x²) with b=2.1552 and c=12.7, giving ≤ 2.1556, times R = 53.89 ≤ 53.9. VERIFIED (given the lower-bound citation, which is a SECOND Segura inequality not yet listed among the HG citations; it must be added).
- Finding "no existing bound controls Σ|m||α_m|": consistent with ASM_THEOREM §2.2, where the tail is κ‖Qv‖_{H¹}. ACCEPTED as a finding.
Caveats / errors:
1. The item's goal (a proof of the tail estimate) is NOT achieved. It ends in the MISSING leaf (L-αw). That is an honest outcome.
2. The accepted Lemma HG log line "w_m ≈ 12.2+1.08|m|" is now superseded; downstream items must use w_m or 11.624+2.1552(|m|+½).
3. (L-αw) as stated also needs the |m|≤24 / |m|>24 split to be consistent with M* ≈ 20–30 in N5.4 (with M=24 fixed); not checked.
4. Everything is float-only; no interval verification.
MORNING_RUNS: no entries were added by this item; nothing to mark.

## mid-cylcorrk-fix — ACCEPTED_WITH_CAVEATS (referee)
Verified (by hand + <1 s mpmath re-evaluation of the closed forms over m=1..24 at the corner):
- (3') no-split lower bound: cos y ≥ 1−y²/2; 1+tc ≤ |w| ≤ 1+t; |arg w| ≤ tan|arg w| ≤ t sinφ (c>0); (1+Ux)^p ≤ e^{qU}; Gamma-moment E[U²e^{qU}] = n(n+1)(1−q)^{-(n+2)}. Correct. Chernoff split correctly removed.
- (5') monotonicity: g'(x) = np/(1−px) − npc/(1+ncx) ≥ 0; d/dx ln(S/L) > 2/x − np > 0 (np ≤ 575.75 < 1250 ≤ 2/x); c_0 decreasing. Both U/L and S/L increase, so (U/L)/(1−S/L) increases in x and |φ|. The rectangle argument (X ≥ 312.5, |φ| ≤ φ0) is valid; no curve argument is needed. Negative k is handled by conjugation.
- Numbers reproduced exactly: C_S/c_0 = 1.00461 (m=1), 1.01129 (m=12), 1.0633404 (m=24, the max over m) ⇒ C_HK = 1.064 holds. S(24) = 0.0292388, so Re F_m ≥ 0.970761 ≥ 0.97.
Caveats / errors:
- TYPO: the header of the lemma file says φ0 = ½atan(0.8). The correct value is ½atan(4·0.04·5·0.40) = ½atan(0.32) = 0.154851, and that is the value used (also flagged in mid-k0envk). The file text should be corrected.
- "S increasing in m" is asserted without proof. It is harmless, because the m-max was taken by explicit evaluation over all 24 m (re-checked here).
- Constants are float mpmath (30 digits), not Arb. The relative margin is 6.6e-4, so the rounding risk is nil, but they are not interval-certified.
- Still OPEN: certified Ω ∈ [0, 0.40]; |k| > 5; |m| > 24 (items mid_cylcorrkm_ and mid_cylcorrkg_ are pending).
MORNING_RUNS: no entries added; nothing to review.

## mid-k0env-sup-kne0 — ACCEPTED_WITH_CAVEATS (referee)
Verified (re-derived by hand): (iii) exponent identity a x1 - aR - b(r-R) = -a d - (b-a)(r-R) correct; b=Re beta_k >= a since Re sqrt(1+iy)>=1; |beta| cancels in sqrt ratio -> sqrt(R/r); (iv) (1+r)R/r decreasing, sqrt(1+d)e^{-ad} decreasing (a=12.5 > 1/(2(1+d))); d>=0 always (x1<=r). phi0 = ½atan(4·0.04·5·0.40)=½atan(0.32)=0.154851 correct, X_k>=312.5 correct, negative k symmetric. Re-ran mid_k0envk_consts.py: c0=0.996606, C_E=5.116387, 1.064·C_E=5.443836, k=0 Lemma H 5.10106; grid sanity sup=sqrt(26)=5.0990 (attained at r=R, theta=0; bound slack only 1/c0). Envelope step (v) uses HK' exactly as accepted (same I1 alpha coordinates, same K_m(beta r)/K_m(zeta) normalisation) — no norm mismatch.
Caveats: constants are mpmath closed forms, not Arb (margin ~6e-4 rel is ample for a monotone closed form; acceptable). Relies on accepted F_0 lower bound being monotone in |phi|, X (stated in that lemma). Omega in [0,0.40] still uncertified. Typo flag in mid_cylcorrk2_LEMMA.md (½atan(0.8) -> ½atan(0.32)) confirmed as typo only. If mid_cylcorrkm (C_HK=1) is accepted, constant improves to 5.117.
Not covered: gradient rows, |k|>5, |m|>24. No MORNING_RUNS entries added; none to review.

## mid-cylcorrk-grad — ACCEPTED_WITH_CAVEATS (referee)
Checked adversarially mid_cylcorrkg_LEMMA.md + re-ran mid_cylcorrkg_const.py (<1 s): numbers reproduce exactly (G_max=1.10586 at m=25, C_D 1.10238, C_A 0.08774, c0=0.996606, X1=320.210, φ0=0.154851).
Verified: (i) |1+U/2sζ|≤1+U/(2sX) and E e^{pxU}=(1−px)^{−n} correct for p>0; j=0 bound |F_0|≤1 correct since Re ζ>0. (ii) Λ_m = L(x1)−S(x0) takes each piece at its own worst end — valid without the (indeed failing) ratio monotonicity. (iii) envelope lower bound reuses accepted step (4). (iv) DLMF 10.29.1 with K_{-1}=K_1, chain rule ∂_r=β K_m'; common prefactor √(π/2sζ)e^{−sζ} cancels correctly against E/c0. (v) 1/r=|β_k|/(sX)≤2x0|β_k| correct. (vi) |∇(f e^{imθ})|²=|f'|²+m²|f|²/r² ⇒ G=√(C_D²+C_A²) correct. Normalization by |K_m(ζ)| matches HK; no norm mismatch. Sanity (true Bessel) 1.0048 ≤ 1.1024 consistent.
Caveats/errors: (a) typo in LEMMA header "X1=X0(1+0.64²)^{1/4}" — should be (1+0.32²)^{1/4} (4νkΩ=0.32); code and value 320.210 are correct. (b) formula evaluation, not Arb (margins ≫ rounding; acceptable). (c) sup-W of K_0 envelope at k≠0, |m|>25, |k|>5, Ω>0.40 not covered; ∇ of e^{x₁/2ν} factor still to be assembled with these rows. No MORNING_RUNS entries to review.

## mid-lamboseen-asm — ACCEPTED_WITH_CAVEATS (referee)
Verified independently (own scratch script, ~2 s, a=1, ν=1/2): div w* ≈ 1e-9, w₂*−νω* ≈ 1e-9 at two points; C_w = −12.566370614 = −4π at ρ=1,2,4 (conserved). w₂=νω identity is consistent with the w=ν∇χ−χe₁ form (ω=∂₂χ=w₂/ν). Decision "drop k=0 W|∇ψ₀| row" agrees with ASM_THEOREM §12/line 477 (a₀ weight 1) and line 401 (j=0 k=0 monomial OPEN/BLOCKING); no ASM change needed beyond what is already adopted.
Caveats:
1. mid_lamboseen_check.py did NOT finish in 20 s on this machine (the report says <5 s); the float claims rest on the referee's independent re-check, not on that script.
2. Theorem LO(b) step "B_n=0" (exclusion of I_n growth) is only sketched ("o(1)·I₀ + O(K_n)"); it is standard under u→0 but should be written with the decay rate used. The Laurent-entire argument in (c) needs the coefficient sequences to have convergent generating functions on |z|=1, not stated.
3. §2 F₁ vs ASM ℝ(mass): NOT verified. ASM "mass" (§9.2, lines 321-337) is the slice mass of ω₀ paired with drag D; F₁ is the ρ-flux of vorticity (ν∂_nω−ωn₁). They are plausibly the same functional after adding ∫f over the annulus, but this is unproved; the square-count concern stays open.
4. α→β map: unboundedness claim (loss of |m|) accepted; it is moot since β is not adopted.
No MORNING_RUNS entries were added; none to review.

## mid-vtrace-kpin — ACCEPTED_WITH_CAVEATS (referee)
- Re-checked: ASM_THEOREM N1 K=8 (l.113), band "9 <= k <= 35, k >= 36" (l.79) => k0=36, k0-K=28. Finding that mid_vtmono's |k|=30 value 7.0517 is invalid under current convention: CONFIRMED.
- Re-ran mid_kpin_eval.py (<5 s): table reproduces (28, 0.3825/0.37: 7.9258/8.3900 @ (100,30); 3.9960/4.2318 @ (25,24)).
- Rigor: formula matches mid_vtmono_interval; inputs are string/iv intervals, upper endpoint .b reported; L fixed (float-chosen, then treated exactly) -> valid upper bound. Reduction: at fixed L every term of C_omega (L0*q, D*q/tau, sqrt(nu)D(..)/tau, (nu D+L0)/tau) is decreasing in tau, so the fixed-L bound at tau0=(k0-K)Omega_lo covers all tau>=tau0 — reduction sound independent of inf_L.
- Caveats: (1) Omega_lo=0.37 floor is conditional on N3 delivering Omega_bar>=0.3825-ish with r_Omega<=0.0125; "0.004 in St" holds only with D=2 (radius-1) St convention (0.002 if St=Omega/2pi) — cosmetic. (2) All values conditional on Thm V formula and G1 (mid_ntx) and (H_omega). (3) If K changes to 9, rerun needed.
- No MORNING_RUNS entries added; none to review.

## mid-cylcorrk-tailm — ACCEPTED_WITH_CAVEATS (referee)
Verified by hand:
- (1) Macdonald product formula DLMF 10.32.18 with x=sζ, y=sζ̄: x+y=2s·Reζ>0 so the condition |ph(x+y)|<π/4 holds. Substituting t=s²τ gives exactly |K_ν(sζ)|²=½∫e^{-s²τ/2}e^{-X²cos2φ/τ}K_ν(X²/τ)dτ/τ. The integrand is positive and converges at τ→0 because cos2φ>-1.
- (2) The squared ratio is E_{π_ν}[e^{-(s²-1)τ/2}], and the integrand is nonincreasing in τ for s≥1.
- (3) K_ν/K_0 decreases in y=X²/τ, so the density ratio dπ_ν/dπ_0 increases in τ. That puts π_ν above π_0 in likelihood-ratio order, hence stochastic order, so E_ν of a decreasing function is ≤ E_0. The direction of the inequality is correct. The cosh(νu)/cosh(μu) TP2 argument is standard.
- Bracket: the upper bound follows from the integral representation. The lower bound follows from (1) at s=1 with cos2φ≤1. Correct.
- Spot check (mpmath, <1 s): X≈3, k=5, Ω=0.4, m∈{0,30,200}, s∈{1.01,3}. The ratio inequality and the bracket held in every case.
Caveats and open items:
- The bound is an estimate for vorticity/value rows only. The gradient (HKG, |m|>25) and angular rows are NOT covered. The angular row needs a |m|-weighted tail norm. As it stands, the tail block in ℓ¹_w must use a weight that is at least |m| once gradients enter. Check that this matches the weight in L-αw / ASM_THEOREM.
- The sum over all m of |α_{k,m}| requires α ∈ ℓ¹ with the same boundary normalisation α_{k,m}K_m(ζ). The normalisation must match the S_j conversion. The lower bracket loses a factor of up to about 46 in that conversion.
- The worker's own run timed out for k=20, m>100. That does not matter because the proof is analytic.
- No MORNING_RUNS entries were added, so there is nothing to approve.

## mid-ntx-G1 — ACCEPTED (referee)
Verified (re-derived by hand + <1 s closed-form check):
- Steps 1-5 of mid_ntxG1_LEMMA.md are correct: Θ'=1−a cosφ ≥ δ_R>0 (circle diffeo); ∫|g'|²dθ = ∫|G'|²/Th dφ; ∫dφ/(1−a cosφ)=2π/√(1−a²) (residue at z₋ checked); 1−a²=δ_R(2−δ_R); T_n(1)=1 so r=R ⇔ x=1 trace gives ‖G'‖_∞ ≤ T1. G0 step uses mean(Th)=1, correct.
- Factors re-evaluated: F = 1.78957/1.94789/2.12140/2.31127 (R=25/50/100/200); G1/unit = 159.527, 212.702, 107.659 — match report.
- Formula identical to mid_vtrace_consts.py line 6 and to mid_vtrace_TRACE lines 29-30 (G1 defined in L²(dθ), same normalisation the lifting ‖∇ℓ‖² ≤ … + G1² L/(3R) consumes). No norm mismatch found.
- ℓ¹_ρ step needs ρ_ξ ≥ 1 (true for the weights used); M_ρ ≤ M holds for ρ_φ ≥ 1.
Worker's open assumption (which angle map production uses) — resolved as harmless: ∫dφ/(1−a cosφ) = 2π/√(1−a²) is increasing in a∈[0,1), so the stated constant is a valid upper bound for ANY map θ=φ−a sinφ with 0 ≤ a ≤ 1−δ_R, including the legacy a=0.35 (rescheck.py/NOTES.md), where it is merely conservative (true factor 1.034). Only requirement: the certified coefficients are Fourier-in-φ of such a Kepler-type map (a ≥ 0); a map with a > 1−δ_R at r=R would break it. Consumer must still confirm the orbit files use this map family.
Errors: none. MORNING_RUNS: no entries added; nothing to approve.
Status: G1 part of vtrace-mono caveat 3 CLOSED. Remaining: (H_ω), mid-vtrace-Pnorm, B-side P←Q mirror under Keep.

## mid-etacoup-tail — ACCEPTED_WITH_CAVEATS (referee)
Verified (by hand, re-derived):
- (1) w_{k,m}=ν_k/ν_{k−m} ≤ ν_m: ρ^{|k|} ≤ ρ^{|k−m|}ρ^{|m|} (ρ≥1) and 1+|k| ≤ (1+|k−m|)(1+|m|). Correct.
- (2) p=3 data A_m=sup_{r≥R}|v̄_m| ≤ a_m/√(1+R) since W≥√(1+r). Correct (ASM_ETACOUP line 17: A^{(3)} carries W^0).
- (3) column j=0 (m=k≥3, which ASM_ETACOUP never met since it only had |m|≤2): W³|v̄_m||∇h_{ω,0}| ≤ (W|v̄_m|)(W²|∇h_{ω,0}|), and W²|∇ω₀| IS an X-weight for k=0 (ASM_ETACOUP line 6). So M0_k·a_m is legitimate; the non-divergence form is indeed mandatory. Correct.
- (4),(5) and the table: M1+S = 330+250=580, 97.5+118=215.5, 59.4+72=131.4, 43.9+52=95.9, 23.1+24.9=48.0, 569+217=786 match ASM_ETACOUP §3; /√201=14.177, /√101=10.05 arithmetic correct; C_8=3.39 > M0_8=3.06 correct. Budget 0.01/490=2.04e-5 correct.
Caveats / errors found:
- (minor, stale caveat) Uniformity in k: ASM_ETACOUP_TR (a) already proves M0_k, S_k nonincreasing exactly, so sup_k of the M0 branch = M0_1; only M1_k remains non-uniform. The worker's "uniformity not proved" is partly outdated.
- (gap in the column-sum variant) sup_j Σ_m C_{j+m}... ranges over rows k=j+m that include k=0 and k<0. k<0 is conjugate symmetry; k=0 row (mean-flow row, different X weights W|ω₀|, Oseen kernel with c_0=0) is NOT covered by any C_k — M0_0 is not finite with this c_k-decay. The ℓ¹ column-sum tail bound is therefore incomplete until the k=0 row's tail coupling is bounded separately.
- Constants are floating quadrature (inherited); whole-plane model scope (inherited); W vs Ŵ convention unresolved (worker correctly flagged: step 4 fails in Ŵ).
- T₃(x̄) unmeasured; with C_1=490 the required T₃≤2e-5 is a strong demand on |m|≥3 harmonics — UNDECIDED.
MORNING_RUNS: no entries added; nothing to approve.
Status: row-sum Lemma T PROVED (W-convention, given ASM_ETACOUP constants).

## mid-etacoup-m1-min — ACCEPTED_WITH_CAVEATS (referee)
Checked mid_etam1b_LEMMA.md against ASM_ETACOUP §2 (l.27 explicitly permits non-div p=1 form with M0 and takes the min). No MORNING_RUNS entry added (confirmed); nothing to approve.
VERIFIED:
- §1 min bound: W³|v̄_1·∇h| ≤ W|v̄_1|·W²|∇h| with steps (i),(iii) only — correct; B_N ≤ B_D/√(1+R) correct. Constants floating (as stated).
- §2 Γ_k(∞)=0, k≠0: rechecked ∮W^{-2}dl ~ ∫dθ/((1+r)(1+rθ²/2))·r = O(r^{-1/2}), ∮W^{-3}dl = O(r^{-1}); nonlinear flux (uω)_k = finite sum of bounded u × W^{-3}-weighted ω_j → O(1/r). Holds. No monopole in v̄_1: accepted.
- §3 conditional theorem (H_mom ⇒ W|v̄_1|=O(1/R) in all sectors): standard multipole argument, accepted AS CONDITIONAL. Confirmed H_mom is NOT implied by X: in the wake W³|ω|bounded allows ω~r^{-3/2} on width √r, and ∫r^{2+ε}·r^{-3/2}·√r dr diverges. So H_mom is genuinely open.
- §4 arithmetic (re-run): ½√(1+R)e^{-c_1R} = 2.80 (R=100), 2.21 (R=200); form N at R=200 ≈ 2ρ·490·2.21 ≈ 2.2e3ρ|γ̃| ✓.
ERRORS / CAVEATS:
- §4 form-D figure 7.3e4|γ̃| is off by ~2x (with W²≈(1+R) at s≲1: 2ρ·580·201·0.311/2 ≈ 3.6e4ρ|γ̃|; 7.3e4 only if (1+s)=2). Immaterial to the conclusion.
- §5 threshold "|γ̃| ≲ 1e-4 per unit η" should read ≲ ~4.5e-4·η/ρ. Minor.
- §4 is a vortex-sheet MODEL; wake width √(2νx)≈4 vs 1/Ω≈2.6 is comparable, so the sheet-limit |v|≈|γ|/2 is an upper-ish heuristic, not a bound. ESTIMATE only.
- Correction of mid_etam1_LEMMA §4 accepted: non-decay was an artefact of form D; overall non-closure verdict at feasible R stands on M0_1~1/c_1 (ASM_ETACOUP), not on this term.

## mid-pnorm-fix28 — ACCEPTED_WITH_CAVEATS (referee)
Checked (no computation; file diffs + source tables):
- mid_pnorm_CE §4 C_ω* entries 7.9258/8.3900 (R=100) and 3.9960/4.2318 (R=25) match mid_kpin §3 (kk=28, Ω_lo=0.3825/0.37) exactly. CONFIRMED.
- ρ_t bookkeeping: mid_pnorm §2 has b_k = C_ω(k)ρ_t^{−|k|} (ω_{p,k} carries the same ρ_t^{−|k|} as ψ), so factoring ρ_t^{−(k₀−K)} out of max(C_E, C_ω) is legitimate. Adversarial check: had C_ω NOT carried ρ_t, the max would be max(C_E ρ_t^{−28}, C_ω*), and for ρ_t>1.04 C_ω* would dominate. At the adopted ρ=1 it is moot; for ρ_t>1 the §2 claim ‖ω_{p,k}‖ ≤ ρ_t^{−|k|}‖ω_p‖_{ℓ¹_ρ} is what keeps this valid. It holds because ω_p is in the same weighted ℓ¹_ρ.
- Theorem V l.37 diff vs backup: this is the only change besides l.45. The new formula equals mid_pnorm §3. Margins 20.0−8.39 = 11.6 and 16.4−4.23 = 12.2 are correct.
- k₀=36 (ASM_THEOREM N5.1 l.140) and K=8 (N1 l.113) are CONFIRMED in source.
Errors/caveats:
- (minor, stale) The report says mid-vtrace-kpin is "awaiting referee". It was ACCEPTED_WITH_CAVEATS (MIDDLE_LOG l.2208), so the C_ω* are accepted interval bounds, with fixed L as an upper bound on inf_L.
- C_E is still floating. The max=C_E conclusion is robust, but the value of ĉ_E is not certified. Ω_lo ≥ 0.37 is conditional on N3. (H_ω) and the B-side mirror bound (MISSING) are inherited.
- If k₀ rises (NIGHT_LOG: 40–60) with K=8, C_ω* only decreases, so the result stands. Only K≥9 needs a recheck.
No MORNING_RUNS entries were added by this item; none reviewed.

## mid-CE-interval — ACCEPTED
Referee check. I re-ran mpmath.iv at 30 digits, independently of mid_ceiv_check.py. Result: C_E(100,30) ∈ [19.99687689290765, 19.99687689290766] ≤ 20.0; C_E(25,24) ∈ [16.42744334511724, 16.42744334511725] ≤ 16.43; C_E(100,40) ≤ 23.10. These match the worker's intervals exactly.
Formula re-derived by hand from mid_ntx_EXTERIOR.md §2(a)–(d):
- ∫Th⁻¹dφ = 2π/√(1−a²), and 1−a² = δ_R(2−δ_R).
- Parseval gives ‖f‖‖f_θ‖ ≤ 2π(δ(2−δ))^{−1/4}·sup|f|·sup|f_φ|. Taking the square root gives the exponent −1/8 and the factor √(2π).
- Σ|m||ψ| ≤ M_ρ Σ|ψ|, which gives the factor √M.
No norm mismatch: both sides use the same ℓ¹_ρ norm with ρ_φ = 1.
Error confirmed: "16.4" at R=25 is NOT an upper bound. Use 16.43. The value 20.0 at R=100 is valid, with a margin of 3e-3.
Open item (not part of this acceptance): the quoted "16.4" in mid_ntx_EXTERIOR.md, mid_pnorm_CE.md and mid_vtrace_TRACE.md still has to be patched to 16.43. No MORNING_RUNS entries were proposed, so there is nothing to review there.

## mid-bmir-dtnrow — ACCEPTED WITH CAVEATS (referee)
Checked: spec_core.py l.242-266 matches the transcription. ψ row = one-sided 3-pt FD ψ_ξ + Λψ − Rn·ss. ω row = rs_k(ω_ξ − q2ω − tsin DθL ω − cc D2θL ω), assembled per t-harmonic via Fi·diag·Ft. There are no ff_*.py files, and ccert_fill.py has no DtN row. Confirmed.
Verified by hand: dθ = Th dφ (θ = φ − a sinφ, Th = 1 − a cosφ). ∮Th^{-1} = 2π η^{-1/2}. I3 = π(2+a²)(1−a²)^{-5/2} = π(3/η−1)η^{-3/2}, which is correct. The IBP sign uses outward normal −e_r and arclength R dθ, which gives −R∮(ν∂_rω+F_r)ḡ; correct, conditional on the Theorem-M sign convention Lω^f = ∇·F. I re-ran mid_bmirrow_rs.py and the sup|rs_k|/ν values reproduce (0.1055 and 0.0264 at k=29). The zero-trace argument kills the D_θ, q2, and Λ terms. Prop R, the ψ identity, and Lemma F (Cauchy–Schwarz) are accepted as continuum statements.
Caveats and errors:
1. Prop R describes the CONTINUUM Robin row. The code uses the one-sided 3-point FD derivative `wo` for ∂_ξ, applied to both the ψ and ω rows. The implemented rows are therefore R^impl + an FD truncation defect of O(h_ξ²)·∂_ξ³. This defect is not in the report and it is not aliasing. It needs its own bound, or else the certificate must use the continuum row.
2. Lemma F is small only in the P band. At k=0, sup|rs|/ν = 25 (R=100). At k=1 it is 0.65. So for low k the prefactor R·sup|rs|/ν·η^{-1/4}/√2π is about 2e3 and 50, not about 2. The headline "≈1.9–2.2" is valid only for k≥29. The low-k rows must be handled separately (they may be Galerkin rows, not Theorem-M rows; this needs checking).
3. Norm mismatch: Lemma F is stated in an L²(Γ) trace of q (and needs sup_Γ of ū_j, ω̄_j), while Theorem M works in ‖q‖_W. No trace constant is provided. This is OPEN, as the report says.
4. The G1 constants I5s^{1/2} and sup|∂_φ rs_k| are floating-point only. sup|∂_φ rs| is not reported numerically.
5. Local H² near Γ is not written out. The aliasing remainder is open.
No MORNING_RUNS entries were added by this item, so there is nothing to approve.

## mid-bmir-hilbertnorm — ACCEPTED_WITH_CAVEATS
Referee (adversarial) re-check. File mid_bmirH_HILBERT.md.
VERIFIED:
- Lemma H1: the term bounds combine correctly: τa‖ℓ‖ = (τs/α)‖F‖·α‖ℓ‖, and νb+a+‖F‖ <= (2+s)‖F‖. Cauchy–Schwarz in R² is valid. Ψ is the same (s/α, C_ψ).
- §3 cutoff-lifting integrals, rechecked with sympy: ∫χ²(R+t) = L(L+4R)/12 = RL/3+L²/12, and ∫(R+t)/L² = R/L+1/2. ∫χ²/r <= L/(3R). The radial and angular gradient pieces are pointwise orthogonal. The norm dominates N_α(χg). CORRECT.
- Theorem MH: the dual-norm identity plus the linearity of Φ over the span gives |d|_Γ <= C_Φ‖F_k‖, which is M-free and R-free. CORRECT, apart from the caveat below.
- The float table was re-run and every entry matches (k=29: 34.72/3.13/12.53/1.13/6.15/0.554; k=35: 36.28/2.71/12.88/0.962/5.91/0.441). The non-monotone sup is confirmed. The limit 2+s <= 5.10 holds on a band with |k| >= 29, because s decreases in τ.
CAVEATS / ERRORS:
1. (minor, convention) Φ is ANTILINEAR in ℓ, since ℓ̄ appears. So Σ y_m d_m = Φ(Σ ȳ_m g_m), and the dual form is d^T Γ^{-1} d̄ = d^H Γ̄^{-1} d, i.e. Γ^{-T} and not Γ^{-1}. The size is unchanged. The implementation must use the conjugate/transpose Gram consistently with the P-block row norm, or the Loewner comparisons for a non-diagonal Γ can go wrong.
2. The penalty is MOVED and not removed, as the worker states honestly. The claim "(2M+1)K^0 removed" holds only for the defect side. The end-to-end NK gain is UNPROVEN until ‖A‖ and Z are measured in the mixed ℓ¹_ρ(k; Γ_k^{-1}) row norm. Large α is not free, because w_0 ~ α²RL/3.
3. Γ for the actual φ-collocated rows has not been computed. The weak-conormal identification of the rows is inherited as an ASSUMPTION.
4. The lower bound is conditional (range of the defect map) and vacuous as stated. It is not credited.
5. The constants are float only and not interval.
No MORNING_RUNS entries were added, so there is nothing to approve.

## mid-k0F-jconv — ACCEPTED_WITH_CAVEATS (referee, middle team)
Re-checked by hand plus a one-line eval:
- Wake model: ∫A x^{-1/2}e^{-η²}dy = A√(4πν), so A = D/√(4πν) = 1.975 (C_D = 1.4). This is correct.
- On the axis, d = 0 and W = √(1+x), so W|u−e₁| = A√((1+x)/x) ↓ A. Therefore ā₀ ≥ A for every R. VERIFIED (model algebra).
- ∂_yy e^{-η²} = (4η²−2)e^{-η²}/(4νx) and d ≈ y²/2x = 2νη². So W²|∇ω| ≈ A/(2ν√x) at η=0, which gives b̄₀ = 1.75 (R=200) and 3.49 (R=50). VERIFIED.
- The coefficients 650·1.975 ≈ 1.28e3 and 655·3.49 ≈ 2.29e3 match the report. q₁ ≈ 922 also matches.
- Neumann criterion and the sum-norm remark (no factor 2): VERIFIED as abstract algebra. The no-go direction is sound: the pointwise lower bound on the ā₀-term shows that the *sufficient* Neumann condition fails by roughly 3 orders of magnitude. It does not prove that L^s is non-invertible, and the file should not be read as saying so.
Caveats / errors:
- C1 (norm mismatch, minor): in P h = … + h·∇ω̄₀, h is the velocity perturbation. Its W-weighted sup therefore needs the Biot–Savart constant C_BS (N4c, MISSING). So the bound should read ā₀ b(h) + C_BS a(h) b̄₀. This only strengthens the no-go, and it does not change the verdict.
- C2: the claim that the leading asymptotic of the time-mean of the periodic orbit is the Oseen wake with deficit D is ESTIMATED. The claim is plausible because k≠0 harmonics decay exponentially along the wake (ASM §8.4), so the Reynolds-stress flux is integrable. It is still unproved.
- C3: the "D ≲ 1e-3" threshold uses the float C_grad value, so it is indicative only.
There were no MORNING_RUNS entries to review (none were added). Consequence: GRADOUT/N5.6 is BLOCKED in the current X. The k=0 exterior block must be inverted non-perturbatively about ū₀, or else X must be redesigned.

## mid-k0F-Xnorm-match — ACCEPTED WITH CAVEATS (referee)
Checked by hand against mid_k0Fx_XNORM.md, ASM_THEOREM §2.2 (l.~70), §8.2 (l.229), §9.1 (l.300-306), §10.4b (l.428) and ROUTE_B_RESIDUAL l.205. Nothing was run. The item adds no MORNING_RUNS entry, so there is nothing to approve.
VERIFIED:
- §1 c=1, **under the §9.1 norm**. §9.1 l.306 does say "Take the SUM", so a+b ≤ ‖h‖_X and max(abar,bbar)(a+b) is elementary. The optimality remark and the c=2 remark for a max-norm are both correct.
- §2 counterexample. The scaling is correct: ‖∇^⊥ψ_δ‖_{H¹} ~ δ^{-1} while sup|∇³ψ_δ| ~ δ^{-3}, and the translation growth ~W(x₀)^p is also correct. The ASM §2.2 option "X_tail ↪ sup" is therefore false for an H¹ tail. Striking it is correct.
- §3 divergence-form bound. ‖div G‖_{H⁻¹} ≤ ‖G‖_{L²}, |a⊗b| = |a||b|, and Young ℓ¹*ℓ²_ρ with ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|} all check. The constant is 2·abar₀. The log divergence of ‖W⁻¹‖_{L²(exterior)} also checks: 1/(1+d) averaged in angle is ~log r / r, so the integral goes like ∫ log r / r dr = ∞.
CAVEATS / ERRORS:
- (E1, material) The headline "c=1" uses the §9.1 norm, which §10.4b (R-b) SUPERSEDES on the proof path. R-b DROPS b₀, the k=0 ∇ω seminorm. So a(h)+b(h) ≤ ‖h‖_X FAILS for the k=0 part of b, because that term is not in X at all. The same applies to the k=0 output F₀ ≤ max(â,b̂)‖h‖_X. c=1 on the actual proof path is therefore NOT established. Lemma 1' must be restated with e = sup Ŵ|ω₀| (plus a C^α part or the flux form) in place of b₀, or X must carry b₀ again. The note's weight-ratio "≤1" example is not derived for this case and I do not accept it.
- (E2, minor) Which quantity carries the tail H¹ norm is ambiguous. ROUTE_B_RESIDUAL writes κ‖Qv‖_{H¹} with v the unknown (ψ,ω). §3 needs ‖h_velocity‖_{L²} ≤ ‖Qv‖_{H¹}, which holds only if the tail norm is on the velocity ∇^⊥ψ, or if ψ is controlled in H¹ with the velocity in L². This must be fixed explicitly. Otherwise a Poincaré or elliptic constant enters. On the bounded annulus with ψ=0 at r=1 that constant is finite but it is not 1.
- (E3, minor) The constant is domain-free only if the tail rows are posed where H⁻¹ is the dual of H¹₀ on the same domain as 𝒟. Combined with the P→Q result, the whole Schur block lives on the annulus 1≤r≤R. The exterior r>R must then be handled by the DtN closure, not by the H¹ tail. This is consistent with D3_EXTERIOR, but ASM does not yet state it.
Net: §2 and §3 are accepted. §1 is accepted only for the superseded §9.1 norm.

## mid-k0Fi-omega — ACCEPTED (referee)
Verified:
- P1 checked by algebra. b^2-a^2 = (|w|-a^2)/2 = Y^2/(4b^2), so kp^2 = dl^2 + im^2 = dl(dl+b+a) = 2b*dl. kp/t = (2b(b+a))^{-1/2} decreases. |beta|^2/t = sqrt(a^4/t^2+1) decreases. The factors lambda and sqrt(lambda) are correct.
- P2 checked line by line against mid_k0Fi_cert.py.
  - Omega enters only through b, dl, kp and mb.
  - pref ~ b^{-1/2}, c, a/(2bu), e^{-dl u} and tailP = Kt e^{-dl Rc}/dl are all nonincreasing in b and dl.
  - kp and mb appear linearly in br, Cs_small, Kt and S_up(al0, al2).
  - N_up, the Ang terms and e^{-a d} are Omega-free.
  - min(U, B+A) and max over brackets preserve the lambda bound.
  - The Lemma S/TA hypotheses are Omega-monotone in the right direction.
- The Theorem Q(Omega) <= (O+/O-) Q(O-) holds.
- Diff of mid_k0Fo_cert.py vs mid_k0Fi_cert.py: only the Omega line changed.
- I reran the float preview at 0.380. It reproduced exactly: M1 = 345.0994, C_grad = 405.5993 (bracket [208.1, 214.5]), tailB = 3.98483, tailA = 2.76e-70. The float budget 467*0.380/405.60 = 0.4375 is confirmed.
Not verified: the rigorous iv values, pending the APPROVED morning run mid_k0Fo_cert. That the Q values are monotone decreasing in Omega (float observation only, not used).
Errors: none. Minor: the O+ <= 0.437 threshold must be recomputed from the rigorous C_grad(0.380) upper endpoint.
MORNING_RUNS mid_k0Fo_cert: APPROVED.

## mid-k0F-exterior (re-dispatch) — ACCEPTED_WITH_CAVEATS (no change; duplicate dispatch)
Referee check: the worker produced no new work, which is correct. This item already has a verdict at "## mid-k0F-exterior — ACCEPTED_WITH_CAVEATS (referee)". I checked that its files exist: mid_k0Fx_EXTERIOR.md, mid_k0Fx_consts.py, mid_k0Fx_refine.py. The worker's summary matches the earlier verdict and caveats C1-C4. This dispatch added no MORNING_RUNS entry. Caveat C1 is already being handled by item mid-k0Fx-supx; its run entry mid_k0Fxs_cert is still PROPOSED and gets its own referee. Caveat C4 is already being handled by item mid-k0Fx-kall. The earlier caveats all still stand. Nothing new was verified or found wrong. Only open work: the assembly team must confirm hypothesis (H) (caveat C3, the annulus reaching R-1), and the X-norm carrying the strip R-1<r<R. That check is outside the scope of mid-k0Fx_XNORM.

## mid-k-ge2 — ACCEPTED WITH CAVEATS
Referee checks (all < 3 s):
- Code audit of mid_kge2_block.py: the injection is inserted directly after `mb = sq(modw)` (cert line 35), before `pref` (line 42). So pref, b, dl and im come from (k1, OM_LO), while kp and mb come from (k2, OM_HI). This matches the Block Lemma. The source is otherwise unmodified; the asserts guard the anchor.
- Re-ran the float preview: [2,2] on Omega [0.380, 0.437] gives C_grad 284.790, M1 194.34, tailB 2.244. [1,1] gives 441.362 on the interval and 404.028 at Omega = 0.38249. All match the table.
- Block Lemma, checked by hand:
  - m = |beta| is increasing in kappa. So b = sqrt((m^2 + a^2)/2), delta = b - a, im^2 = (m^2 - a^2)/2 and kp = sqrt(delta^2 + im^2) are all increasing. im enters the cert only through kp.
  - Every occurrence in the cert (E0, T, S, TA and the cell sums) has b and delta only in decreasing factors, and kp and mb only as nonnegative multipliers. VERIFIED.
  - Mixed parameters preserve the rho-monotonicity used in Lemmas E0, T, N and S (only signs and a = 12.5 are used). TA only needs delta >= 5.8e-3. VERIFIED. This is consistent with the referee correction in mid-k0F-k2.
- Worker's report correction: Lemma U is NOT unrefereed. It was ACCEPTED WITH CAVEATS under mid-k0F-k2. Its restatement in kappa is valid: D involves only b and delta, after the bounds kp <= |beta| <= sqrt2 b, and needs delta >= 0.268, which holds for kappa >= 3.06. The value D(30.78) = 89.3 is FLOAT, consistent with D(64 at Omega 0.38249) = 142. NOT independently re-run.
- MORNING_RUNS mid_kge2_blocks: APPROVED. It is the same approved arithmetic with a parameter injection, and the iv smoke run passed.
  - I made the PASS threshold explicit: every block upper bound must be < 404.03, the rigorous k=1 value at Omega = 0.38249 from mid_k0Fi. It must also be below the budget 467.
  - The margin is about 30%, far larger than iv-vs-float drift (about 1e-10).
- Caveats:
  - (a) Everything numeric is FLOAT until mid_kge2_blocks runs. D(30.78) stays float; it is a closed form and could be evaluated in iv in under a second as a trivial add-on.
  - (b) A strict comparison against "the k=1 bound on the Omega interval" (441.4) has no iv value yet. The approved mid_k0Fo run certifies the point Omega = 0.380 only, with scaling up to 467. The safe statement is: sup_{|k|>=2} C_grad <= 284.8 < 404 <= C_grad(1)-bound <= 467.
  - (c) C2 and C3 are unchanged.
- Net: C5 is closed modulo one approved interval run and the iv evaluation of D(30.78).

## mid-k0Fx-kall — ACCEPTED_WITH_CAVEATS (referee)
Re-checked:
- §1 identity κ'²=2bδ. Re-derived by hand: Re(2aw+w²)=0 gives (Im w)²=δ(2a+δ), so |w|²=2δ(a+δ)=2bδ. Float residuals are 1e-14 or smaller for t in [1, 1e5]. VERIFIED.
- Lemma B (block majorant). The monotonicity structure of each factor is correct: nonnegative polynomial in (κ',|β|), b^{-1/2}(1+1/(2bρ)) nonincreasing, e^{-δρ} nonincreasing. VERIFIED as mathematics.
- Lemma L split. e^{-δρ} ≤ e^{-δ/2}e^{-δ_Kρ/2} holds for ρ≥1 and δ≥δ_K. VERIFIED.
- Ψ monotone. d lnΨ/db₋ ≤ −1/(2b₋) − 1/2 + 2c²/b₊ ≤ −0.29. VERIFIED.
- Re-ran mid_k0Fxk_table.py and reproduced T_A(1..32) and νT_B exactly: 19.870, 18.382, 15.121, ...
Not verified / caveats:
- (a) Every number is float with a sampled x-sup, as in mid_k0Fx C1. The k=1 and k=2 argmax sits at r=R exactly (the grid edge dr=0, θ≈1.4). The 7% margin k=1 vs k=2 is therefore a comparison of two sampled sups: plausible, not a certified dominance. A certified statement needs upper brackets for k≥2 and only a lower value for k=1, or a direct certified bound for every k.
- (b) J_w are also sampled sups, so "PROVED given J" is conditional on sampled constants.
- (c) There is no analytic sup for r>R+40, at any k.
- (d) Lemma B relies on the monotonicity of b, δ, κ', |β| in κ, cited from mid_k0Fo. It holds, but only b and δ are shown in the exact-Ω grid.
No MORNING_RUNS entry was added, so there is nothing to approve.
Norm consistency: the pieces use the same Γ, ds, R-1 circle and 1/(2πν) normalisation as mid_k0Fx. No mismatch found.

## mid-k0Fx-supx — ACCEPTED_WITH_CAVEATS (referee)
Re-checked:
- Far field §1: recomputed the closed form. k=1: T_A 5.426, νT_B 0.1395. k=2: T_A 0.01441, νT_B 3.78e-4. All match the report.
  - Every bound in Q was checked by hand: d/ρ≤d, s≤√(2d), (κ'+as)² expanded, q≤1/2b.
  - Φ decreasing on ρ≥R: the SUPX reason is wrong. For ρ>R, 1/(R+ρ) > 1/(2ρ). The claim is still true: 1/(R+ρ)−1/(2ρ) = (ρ−R)/(2ρ(R+ρ)) ≤ 0.0858/R = 4.3e-4 < δ(k=1) = 5.85e-3. Please correct the text.
- Gradient enclosure §3: checked term by term against the code (dR, dD, the s·a·T exponential term, and the (1+d) term via |−a+1/(1+d)|≤a).
  - |∇d| = s and s∂_d s = 1/ρ are correct.
  - The cell lemma's segment argument (ρ ≥ √(r0²−ex²)−R_b) is correct.
  - Arcs that are not refined still carry their H + e·G term, so there is no leak.
- Re-ran the cheapest T_B check: k=1, C=0 on [1.38,1.41]×[200,200.1] CERTIFIED. Worst scaled value 0.699996, 0 failures, 3873 cells, 27 s. The margin to 0.70 is about 1%, so bisection has to go deep.
- Norms: same H, circle R−1 and 1/(2πν) as mid_k0Fx. No mismatch.
Not verified (caveats):
- (1) The full box [0,π]×[R,R+L] has NOT been run, so C1 is still open.
- (2) Rounding is round-to-nearest with a 1e-9 factor, and there is no written error lemma.
- (3) Ω is taken as exact.
- (4) FNORM C2 and |k|≥3 are inherited.
MORNING_RUNS mid_k0Fxs_cert: REJECTED. Reasons:
- (i) The runtime is not predictable. A 0.003 rad²-sized T_B patch alone took 3.9e3 cells and 27 s. The full wall strip at a 1% margin, run 4 times, can exceed 30 min by a large factor (timeout 3600×4).
- (ii) Without a rounding lemma the output is not a proof, so even a PASS would not close C1 with certainty.
Follow-up:
- Write the Higham-type rounding lemma. It needs positive sums, ≤60 flops per term and faithfully-rounded exp/sqrt/hypot, which gives relative error ≤ (n+60)u ≪ 1e-9.
- Cut the domain by hand. Away from θ∈[1.2,1.6], r≤202, a single coarse cell per sector already passes, so only the thin wall patch needs bisection.
- Re-propose per-patch runs with measured pilot timings.
