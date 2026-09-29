
## coupled-cert — REJECTED (no certificate; useful negative diagnosis)
Verified: ccert.py builds the coupled k0=4 system (N=28674, nnz 7.2e5, 27 s); Jacobian agrees with orbit.resid directional derivative (6e-8 / 1.8e3). Caveat: F is quadratic so the central-difference check only proves J is consistent with ccert's own resid, not that resid is the correct discretization.
NOT verified: any LU, defect, ||A||, delta, or ||DF^-1|| bound at any k0; no timings; no growth law. k1/k2 logs empty.
Estimate only: comparison-matrix bound blows up (cell Peclet >> 1, not an H-matrix); based on a 2D model (5.5e32 vs 3.8), not on the real operator. Plausible, not proven.
Open issue: old FD orbit residual max 5.22e1 under resid(a,X,eps=0.0,...) — about 3% of the 1.8e3 scale. Likely cause: the orbit was converged for a different eps/operator (corb continuation vs. omann rows) than the one evaluated here. Must be resolved before the orbit is used as an NK center.
MORNING_RUNS: ccert k1/k2 entry REJECTED (closes no gap). Nothing APPROVED.

## spectral-orbit — ACCEPTED_WITH_CAVEATS (infrastructure only; no orbit)
Deliverable NOT produced: no spec_orbit_Re50.npy and no spectral St, residual, decay rates or A1(25). All of those numbers are plan estimates only. The worker withdrew the 60-min run under the standing rule, and the referee REJECTED it in MORNING_RUNS.md (risks: Hopf threshold at Re0=47, seed not from the Hopf eigenvector, K=7 LU memory).
Verified (referee re-ran spec_mms.py, a few seconds): the interior residual matches the manufactured solution. |dF| goes 3.6e-5 -> 1.5e-12 over N=16..48, which is exponential. |dG| sits at a floor of 5e-12..1.6e-11, and its slow rise with N is consistent with O(N^2 eps) round-off from Chebyshev differentiation, so it is benign. psi_xi matches at all nodes to 2e-13. The outer DtN symbols, Lam and s_src equal omann to 0.0.
Caveats (limits of rigor):
(1) The MMS checks only INTERIOR rows. The wall BCs, the Oseen DtN outer rows and the border (D, Om, phase) rows are not exercised inside resid.
(2) The "identical to omann" result is a same-formula consistency check. It does not validate the DtN independently.
(3) The dealias test is weak. It uses A*A with A=cos(3phi)cos(t), which is far inside the band; B is built but never used. So near-band-edge aliasing is not tested.
(4) The MMS uses K=2 and a single Om. The spectral prolongation and Newton-GMRES with the FD preconditioner are untested.
No mathematical errors were found in the code that was reviewed.

## nk-assembly — ACCEPTED_WITH_CAVEATS
Referee checks (by hand + 1-line arithmetic): radii polynomial p(r)=Y0-(1-Z0)r+Z2 r^2/2 has a positive root iff (1-Z0)^2>2 Z2 Y0; with Z2=2(C_BS+1)||A|| this is the factor-4 condition, so ASM §8.5's 8 is only conservative (G8 correct). Schur-complement scaling b~=b/kappa, c~=kappa c, theta=abcd kappa-invariant: correct. 36*0.38249=13.7696, margin 0.97 correct. Need for X to carry grad(omega) (fixed-point form alone costs a Bernstein factor ~N): agreed.
ERROR (minor): the residual target ||F||_Y<~2.2e-6 uses ||A||=a=75, but the doc's own bound is ||A||~||DF^-1||~2a/(1-theta)~150, giving ||F||_Y<~5.6e-7 (Z0<=0.5, C_BS=4). Use the 150 figure.
Not verified / open: C_BS (weighted Biot-Savart), the k=0 W^3->W inverse, G1 (mixed tail-norm H1 vs sup W^3, b possibly ~1e6 sqrt N — a real threat to theta<1 unless the tail norm is weighted), G2, G7 (DtN rows in the W^3 weight), and every numerical input (Y0, a, delta_fin, c) that needs the withdrawn spectral orbit. Lip 2(C_BS+1) is only PROVED conditional on C_BS. No MORNING_RUNS entries were added; none to review.

## audit — ACCEPTED_WITH_CAVEATS
- Verified by referee: symmetry.py encodes c_{k,-m}=(-1)^{k+1}c_{k,m}, i.e. omega_k(x1,-x2)=(-1)^{k+1}omega_k (k=0 odd), matching audit N1. The Reynolds-stress arithmetic K_ext*A1^2 = 1.09*0.12^2 = 1.57e-2 re-checked.
- Estimated, not verified: the F1 sizes (exterior nonlinearity, Reynolds stress, and the k=0 psi row with error ~17 inherited from D3-q) and the F2 order-1 time-cut coupling via |omega_1|~1.25. Both are dimensional estimates. The direction is convincing, but the numbers are not proofs.
- Worker error: it said NIGHT_LOG.md did not exist. It does (it has coupled-cert, spectral-orbit and nk-assembly entries). The audit did not cross-check them. The coupled-cert REJECTED entry supports N7.
- MORNING_RUNS: the audit added no entries, so there was nothing to approve.
- Consequence: Route B is blocked until the exterior (r>R) is treated rigorously and the time-cut Schur closure is rewritten. No residual run should be proposed before an R-dependent exterior budget exists on paper.

## ff-constants — ACCEPTED_WITH_CAVEATS
Referee checks (seconds): Y0 = 1.18*sqrt(2.84/0.04)+6.35/2 = 13.118 (reproduced); tail resolvent bound (1+|U|^2/(4 eps nu))/(mu-eps), c=8.70, Omega=0.38249 reproduces 85.5/34.6/8.22/2.54 at k=36/37/40/45. Derivation re-derived by hand and is correct (sqrt subadditivity + Young); valid only for steady U, Leray-projected L2 velocity norm.
Verified: structural error in ||L0^-1|| <~ 52+70A1^2 (A1 coupling belongs in Z0, not L0); Lemma C tail ratio misuse (0.71 vs measured 0.82/0.77 -> b_in/(1-eta) ~105 not 52); omega-row eps_omega <= 1.3e-4 at R=200; b_in/eta_in computed post-Lambda-fix but at Re_c (nu=0.0431), not Re=50.
Not verified / open: eps_psi; Lemma A (only |x|<=12.5, missing sup|grad v1|, assumed Oseen decay, unproved kernel bounds); G_s,|U|,|omega| are grid maxima of Re_c mean flow; time-dependent Lemma 1; L2-velocity -> psi-omega X-norm conversion. All other numbers remain floating-point estimates.
Consequence: k0 must rise to ~40-45 (old 1/(kOmega-Y0) understated tail resolvent ~55x); Y0 margin 0.65 at k0=36 is moot.
MORNING_RUNS: no entries proposed by this item; none to review. Worker correctly declined a d3q13 rerun.

## phase-border — ACCEPTED_WITH_CAVEATS
Referee checked PHASE_BORDER.md, phase_jac.py and phase_jac.log. Log numbers match the report.
- Verified: the algebra of the bordered map. The phase row Im<phi,om_1> is coded as (conj(phi).om_1 - phi.om_{-1})/(2i) on the doubled +-k ladder, so it is linear there. p'(d_t x) = Im<phi, i om_1> = Re<phi,om_1> is correct for an inner product that is conjugate-linear in its first slot. The (<=) direction of the theorem is correct. The Fix(S) argument (phi in the k=1 symmetric sector, S commutes with T_s) is sound. The defects were measured to round-off.
- Sloppy but fixable: the (=>) direction mixes "no z with A z = v" and "<w*, M v> != 0". The right notion of simplicity comes from the pencil (ik Om M + L + DB). Algebraic simplicity of multiplier 1 is exactly <w*, M v> != 0, so it must be stated that way. The Floquet-Fourier equivalence of multiplicities in the exterior domain (with the Oseen DtN boundary) is asserted, not proved, and needs a reference or proof in the unbounded Fredholm setting.
- Overclaim in section 4: bordered sigma_min = 5.07e-8 is BELOW the unbordered second value 1.84e-7. Bordering created a new smallest singular value; it did not recover the "cluster". The "x44" factor and "cond ~1e11" are unscaled and depend on scaling. They are not evidence of good conditioning. The border row and column (|phi|, |b|) are not scaled against the operator.
- Not verified: any bound on ||DG^-1||. Simplicity of multiplier 1 is not proved. All results are on an orbit with |F| = 52, so the whole of section 4 is qualitative.
- MORNING_RUNS: this item made no entries. Nothing to approve.

## grad-norm — ACCEPTED_WITH_CAVEATS (analysis only, no files, no MORNING_RUNS entry)
Referee checks. (1) The b23sweep48.log numbers match: k=0 18.17, k=5 44.97, k=10 56.21, k=20 76.07, k=35 100.83 (worst). The run was at Re_c, not Re=50. (2) The grid factor is correct: dxi=ln100/63=0.0731, dth=2pi/48=0.1309, sum of inverses = 21.32. (3) The NK arithmetic is correct: L<1/(2 beta^2 eta) gives about 990 for beta=2250 and about 3470 for beta=1200.
Caveats. The "1+21.3" bound is FD-only and mesh-dependent. It also assumes the weight ratio between neighbouring nodes is about 1, which was stated but not checked. The factors 5 and 12 from the smoothing argument are heuristic and uncertified. The bilinear bound is also heuristic, because C_BS in these norms is not bounded. The real finding is the weight mismatch: u.grad(omega) decays like W^-3, but the data norm requires W^-4, so the loss is a factor of sup W, which grows with R. This is a genuine structural gap, and adding grad(omega) to X is not yet well posed.
I agree with not proposing a run. The per-k grad sweep closes nothing while the coupled-beta problem (theta about 40-100), the residual (5.22e1) and Re=Re_c instead of 50 remain open.

## spec-crosscheck — ACCEPTED_WITH_CAVEATS
Referee re-ran spec2_localize.py (seconds): reproduced all numbers (psi=0 G agree 1.5e-10..6.5e-10; F diff 4.8e-2/1.7e-3/6e-5; single-mode G error 2.4e3/1.2e2/1.8e-1/1.9e-7 at Np=33/65/129/257, concentrated at outer boundary, wall 1e-10 by Np=129). Checked rho=(1-sqrt(1-a^2))/a=0.798 at a=0.975 — consistent with observed decay (~rho^Np with map-factor powers).
Verified: spec2_ interior residual passes MMS (independent of map); no sign/formula bug found in either code; spec_ discrepancy is phi-under-resolution of the sine-map metric at the outer boundary, not a formula error.
Caveats: (1) the "exact" spec2_ evaluation is exact only for the single-phi-mode test; for general fields it also needs truncation of 1/(1-a cos phi) and is not a rigorous enclosure. (2) Interior rows only; wall/outer/drag rows and 3/2-dealiased full-K path unchecked. (3) MMS floor 1e-10 is fitting error. (4) Consequence for NK: any residual bound at the current map needs Np>~250 or a weaker outer map (a<~0.9) — a rigorous tail bound on the metric Fourier series is required, not just convergence evidence.
No MORNING_RUNS.md entries proposed; none to review.

## laptop-bundle — ACCEPTED (correct refusal; no bundle built, nothing run)
Verified by referee: laptop_bundle/ does not exist; no laptop_* files; no new MORNING_RUNS entries. The worker's cited facts match this log (coupled-cert REJECTED; N=28674, nnz 7.2e5, 27 s; J-consistency 6e-8/1.8e3 with the quadratic-F caveat) and MORNING_RUNS (ccert k1/k2 REJECTED; k0=4 ~5 min). Reasoning is sound: a 36-harmonic laptop run of a comparison-matrix bound that is predicted to blow up (the Jacobian is not an H-matrix at cell Pe>>1; the 2D model gave 5.5e32 vs a true 3.8) cannot be certain to close any gap. The k0=4 end-to-end test would also break the few-seconds rule. Not verified: the failure of the bound on the real operator is still a prediction. No errors found. Standing direction reaffirmed to all workers: hand over computation only when absolutely sure, with the referee's APPROVED mark, that a small run closes a specific gap.

## tail-numbers — ACCEPTED_WITH_CAVEATS
Referee re-ran tail_fieldsups.py (a few seconds) and it reproduces every table number: a=1.381, sup|ω_wall|=6.82, G_s(grid)=3.10, sup|∇ω|=30.9 at the wall, M*(r) rows, harmonic ratios ~0.12, and the off-diagonal sums 0.418/0.262. I recomputed the Lemma 1 arithmetic independently: Y0=19.57, k0=52, C_f=2.87, and the resolvent bounds 9.0/1.95/0.85 at k0=52/55/60 all check.
Verified math:
- At a no-slip wall ∇U is rank-one with norm |ω|, so G ≥ |ω_wall| and G_s ≥ ½|ω_wall|. These are correct lower bounds, not upper bounds.
- The time Bernstein bound √(2k0−1) (Cauchy-Schwarz) and the Chebyshev bound √((2N+1)/π) are both correct.
- The correction to the old Y0=12.8 is right: the lemma uses the full G.
Caveats (NOT verified):
- All sups are FD grid values of a K=3 float orbit. The wall is under-resolved, so G and G_s are really lower bounds used as if they were sups. k0≈60 is a recommendation, not a certificate.
- The ~1e-50 core-to-tail coupling is extrapolated from only 3 harmonics.
- No uniform angular M* exists (it grows to 75 at r=100). The far-wake high-mode threshold is an open mathematical gap.
- γ_k in the operator's boundary condition (MID_LEMMA1 T4) is still unchecked.
- No MORNING_RUNS entries were proposed. That is correct under the standing rule.

## orbit-resid-audit — ACCEPTED_WITH_CAVEATS
Referee re-ran oresid_blocks.py (seconds): reproduced exactly. Current omann: max|F|=5.224e1, all in k=0 outer psi (Oseen DtN) row; k=1 outer psi 1.26e-3; every other block <=3e-12. With the pre-03:18 quadrature Lam (omann_prelam.py.bak) restored: max|F|=3.04e-12. Orbit file (00:09) predates the Lam change (03:18). <phi,om1>=1.10046, so amp row is 0 at eps=1.10046, 1.10 at eps=0.
VERIFIED: the cause is the Lam swap alone. Drag, wall, interior and outer-omega rows agree.
CAVEATS: (1) "old Lam is O(1) wrong for a!=0" is supported by psirow.py (pure-mode test), not re-proved here. (2) The quoted "scale 1.8e3" does not match the script's max|X|=96, so the relative size is about 0.5, not 3%. The orbit is NOT a near-converged center for the current operator. (3) Whether Newton converges from it is an estimate; the worker correctly proposed no morning run. The worker added no MORNING_RUNS entry, so there was nothing to approve.
NK center = current omann resid (exact Lam), eps = <phi,om1> of the center. ccert.build must stop using eps=0.

## block-recursion-bound — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
- Verified: §1 algebra (Re/Im pairing + Young) gives alpha_k <= (1+U0^2/(4 eta nu))/(k Om - Y0 - eta), Y0=G0+U0 sqrt(G0/nu); beta_k bound follows. Referee re-ran theta(k) table (8 s python, same inputs U0=1.18,G0=2.62,Sum|u_m|=0.41,g=0.33): 7.08/4.21/2.25/1.18/0.66/0.39 — matches.
- Main finding accepted: first-order block Neumann about the mean flow closes only k1~90-100, worse than time-dependent Lemma 1 (k0~32-36), because it throws away skew-symmetry of u_m.grad (1/sqrt(nu) loss). Block recursion is NOT a route to low k by itself.
- Rigor gaps (not flagged by worker): (a) the vorticity energy identity nu||grad v||^2 drops the wall term nu∫_Γ v ∂_n v; in psi-omega form wall vorticity is set nonlocally, so this term is unsigned — §1 as stated is not proved for the actual BCs (needs velocity formulation or a wall-term bound). (b) G0 and g_m both rest on L2-boundedness of Biot–Savart K* on the exterior domain, false without weights — "conditional on constants" hides a functional-setting issue. (c) Schur §3 rho_k uses ||C_1||_{X->Y}, which is not small (derivative); the "rho~1.1/k^2" optimism is unsupported, as worker admits.
- Numbers all ESTIMATED (old FD orbit, crude gradients, c_BS=1). No verified a_k exist.

## spec-hopf-path — ACCEPTED_WITH_CAVEATS (honest "not closed"; no MORNING_RUNS entry, correctly)
- No files produced; no PROPOSED entry in MORNING_RUNS.md (checked). Nothing to approve.
- Verified by referee: units (spec_core nu=2/Re, radius 1 => St=Om/pi), so Om_c ~ pi*0.1175 ~ 0.369-0.371 matches; free -g = 7 GB total/6 free; LU fill arithmetic 3*Nx*m^2*12B with m=2*Np*(2K+1): 0.96/1.8/4.5/8.3 GB reproduced.
- Accepted reasoning: in mode 'eps' Re is an unknown, so the Re0 "margin" question is misposed; the correct issue is the O(eps*sigma') singular value of the unscaled Jacobian (||J^-1|| ~ 1/eps), which forbids an a priori NK h<1/2 bound; fix = rescaled Hopf unknowns x = U_s(Re)+eps(q+w) with phase/amplitude normalization via adjoint mode.
- Caveats: Re_c bracket [45.5,48] and all memory numbers are ESTIMATES (splu COLAMD ordering, time-major storage make the fill model non-rigorous). Stuart-Landau calibration to one FD orbit is heuristic.
- Status: all three gaps (a),(b),(c) remain OPEN. Per standing rule, computation stays deferred until a referee-approved step is certain to close a gap.

## spec-rows-mms — ACCEPTED_WITH_CAVEATS
Referee re-ran specrow_mms.py (~5 s). Every table number reproduces: wall psi row exact; wall psi_xi and outer G converge spectrally to about 1e-11; D column 1.4e-14; drag, Om/Re, amp and Re-mode rows match to round-off; the band-edge dealiasing test is exact to round-off (<=7e-14). The worker proposed no MORNING_RUNS entries, so there was nothing to approve.
Caveats: (1) The claim that "ω is linear in ξ, so ξ is exact" is false as stated. At N=16 the outer-F error has an N-dependent floor of about 8e-6 at Np=127 (k=1,m=1 and k=2,m=1). It drops to 1.1e-7 / 5.6e-8 only at N>=32; the referee checked N=16/32/48. The likely cause is that θ=θ(ξ,φ) makes the field non-polynomial in ξ. The default script prints N=16, and the report's N>=32 numbers come from a separate run. (2) The DtN symbol accuracy (1e-11 to 1e-9) is measured, not derived. (3) Main finding, VERIFIED as a discretisation fact and ESTIMATED for the real orbit: the outer Oseen row is φ-resolution limited. The error is about 1e-4 at Np=79 and 5e-4 at Np=95 for an m=2, k=0 mode, which is above the η0<=5e-5 budget. The Np/ring-map plan must be revisited before NK.
No coding errors were found in the spec_core residual rows.

## weighted-biot-savart — ACCEPTED_WITH_CAVEATS
Referee re-derived by hand every §1–§2 and §3a constant in WBS.md. All reproduce:
- ∫r(1+r)^{-3/2} = 16.30 and ∫r(1+r)^{-1/2} = 657.9.
- 2√t + 46.1 → 66.2, and t^{3/2} + 1861 → 2876.
- Boundary values 17.3 / 0.46 / 659 / 20.1.
- 2.60e3 and 9.96e4.
- W_max = 142.48, and the ratio √201 = 14.18 (numerically checked).
- max ∂_θ log W = ½/√(a²−1) = 3.527, with a = (1+R)/R.
The maximum-principle step is valid on the annulus even with circulation: u − u_f is curl-free and div-free, and |u − u_f| is the modulus of an analytic function, so it is subharmonic.
No MORNING_RUNS entries were proposed, so there was nothing to approve.

Caveats:
(1) C_BS is NOT closed. τ_R = max_{r=R}|u| is a norm of the unknown itself, so "C_BS ≤ 2.6e3 + 142·τ_R/N" is a reduction, not a bound, until the Λ-row gives τ_R ≤ c·N.
(2) The §1 statement "the t^{3/2} term is real" is overstated. It comes from the region-A estimate. The genuine obstruction is the total vorticity mass (u ~ M/2πr, with M up to O(R^{3/2})·N₁). Conclusion unchanged: the k = 0 case needs the mass split (N5.7).
(3) All §3b G7 numbers are floating-point ESTIMATES on the 64×32 grid.
(4) The k ≠ 0 convention λ_e = ikΩ was not checked against corb.py.
(5) The "2.12 via the ∇ω row" figure ignores how the W³ weight conjugates the gradient row. It is only an estimate.
Main value: this independently confirms the ASM §9.1 decision (∇ψ in X, Lip ≤ 1). The C_BS route is dead for NK closure.

## weighted-tail-lemma — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
- Referee re-ran wtl_consts.py (~1 s): I6=0.49092, Wmax^3=2.8925e6 (=(101*201)^{3/2}), sup|grad log W^3|=2.5 and the whole r_- table (Y0w, k0, E_st, Wmax3/Wc3) reproduce. MORNING_RUNS.md has no wtl_ entry, so there was nothing to approve.
- Re-derived by hand and correct: |grad W/W| <= g(r) (max over s at s=1); the capped weight V (Lipschitz, grad V=0 where W<Wc, V>=W^3); Step 2 quadratic, Y <= Lam X + F/(2 nu sigma) (via sqrt(a+b)<=sqrt a + b/(2 sqrt a)); Step 3 combination into Y0w and d_X; E_st = ||V/W^3||_L2 <= (area + Wc^6 I6)^{1/2}; E_ts^fin chain (W_max^3 * sqrt(N)/sqrt(lambda_min) / Wc^3, which assumes basis sup-norm <= 1: true for Chebyshev x Fourier). The t->s non-embedding (H^1 not in L^inf in 2D) is correct and important.
- G9 is ACCEPTED as a real structural finding: C is not super-geometrically small across the HARMONIC cut (coupling l=k0-1 -> k0 through xbar_1, O(|u_1|)). The scalar Schur theta=a*b*c*d cannot close. The band-inverse remedy theta <= a_B*b*c*d with a_B=||P_B A^{-1} P_B|| in L2_V is the right direction, but it is NOT done.
- ERROR / rigor gap (not flagged by the worker): the switch to psi-omega form brings back the unsigned WALL term nu*∫_Gamma V^2 omega d_n omega (the wall vorticity is set nonlocally by psi=d_n psi=0). This is the same defect already logged under block-recursion-bound (a). "At the cylinder V is constant, so the terms are identical to the unweighted Lemma 1" does not help: unweighted Lemma 1 was in velocity form, where this term is absent. So weighted Lemma 1 is PROVED only modulo (B) at r=R AND a wall-term bound (B') at r=0.5. The same wall term appears in Step 1 (pairing with V^2 d_t omega).
- Other caveats: kappa_K=||V K V^{-1}|| is undetermined (weighted Biot-Savart on the capped weight; WBS.md shows C_BS is not yet closed). The table calibrates with the velocity-form Gamma0, so every Y0w/k0 number is INDICATIVE only. The capped tail norm V != W^3 near the cylinder, so the task's "same weight as the finite block" is met only in the far field; the a_B remedy requires the finite certificate to be re-normed in L2_V. The ν ambiguity (8.1 vs 11.9) is real and must be resolved in the ROUTE docs. Step 4 mixes rows of different scaling (fine as a bound, but d must be recomputed consistently once the norm weights are fixed).
- Status: G1/G2/G4 reduced to explicit formulas modulo kappa_K, (B), (B'), lambda_min(G_M); G9 is open and blocks theta<1.

## ext-budget — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, which is correct)
- Verified: I re-ran extb_numbers.py (<1 s). Every table value and threshold in EXT_BUDGET.md reproduces: (a) W4 0.99 at R=100; W2 needs R≈1.56e4, or 1960 with the 2nd-order wake; (b) R≈970–1090 without u_E and 710–840 with it; (c) 0.098 at R=100, needs R~4e10, or 3.9e5 with the 2nd-order wake. I checked the scaling |u'·∇ω'| ~ w²/(δr) by hand; it is consistent. The (c) bound ½w²√(2πνR) matches D²/(8π)·√(2π/(νR)).
- Errors/caveats (minor): the text says ∫w²dy = 0.22 at x=100, but the formula gives 0.195. The (H_ext) threshold "R ≳ 2.5e6" should read about 1.4e6 with w=D/√(4πνR) and ‖A‖=150. The order of magnitude and the conclusion are unchanged. Every constant (C_a, C_O, A1(25), G1, D) is estimated. The "no R fits" conclusion for (c) assumes a sup-type ψ norm on the row; the doc itself leaves open a norm that sees only ∇ψ in the wake. So the claim "exterior-as-residual cannot close" is proved only for that norm choice.
- Main result, which I accept: term (c), the k=0 ψ far-field row, blocks any finite practical R. The exterior must either enter the NK unknowns (Farwig/Galdi spaces with Q free, needing the constant C_O) or the ψ-row norm must be redesigned.
- MORNING_RUNS: no entries were proposed, and none are needed.

## ff2-epspsi — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
- VERIFIED by referee (by hand): Lemma P. The sine coefficient is (I_{|m-n|}-I_{m+n})K_n, and |cos aθ-cos bθ| ≤ 2mnθ² holds. Jordan plus the Gaussian integral gives exactly mn π^{5/2} e^x/(4√2 x^{3/2}). The step √x e^x K_n nonincreasing (n ≥ 1/2) is correct. The s-integral gives C_ψ n z^{-3/2} with C_ψ = 3.093. The referee re-ran ffp_check.py: true/bound = 0.225 at n = 24, m ≤ 24, and it falls off for m > 50. The arithmetic ε_ψ(i..iv) = 7.42e-3, 5.94e-4, 1.42e-2, 0.178 is correct.
- CAVEATS: (1) The ψ defect is normalized by R²A_n, while ω uses A_n. So the claim that ψ dominates ω by 60× and the claim that the conventions match both depend on the Y-norm row scaling of T_R, which is not fixed yet. The η_in values are only as good as the assumption that b_in is measured in that same scaling. (2) Hypothesis H is stated, not proved: decay of the ψ-companion for m ≥ 1. It is standard. (3) Every η_in value uses b_in = 29.3 (float, Re_c, ad hoc norms), so all of them are ESTIMATES. Convention (iv) fails (η = 5.2). (4) s_src enclosure and the E_m-norm check are still open.
- No errors were found in the mathematics or the code. The quad in ffp_check stops at 50R; that is fine for a sanity check and is not part of the proof.
- User directive, relayed to all agents: hand over a computation (a MORNING_RUNS PROPOSED entry) only when you are absolutely sure, with the referee's agreement, that the small computation closes the gap. Otherwise keep working mathematically.

## schur-timecut — ACCEPTED_WITH_CAVEATS
Referee checks (SCHUR_TIMECUT.md, prefix stc_; no MORNING_RUNS entries were added, so none needed marking):
- VERIFIED by hand: band structure (B = E B_J, C = C_J E^T, half-ladders decouple for k0 > 8), which confirms that AUDIT F2 is correct and the Round-7 "C tiny" closure is withdrawn. Tail lemma derivation (i)-(iii): the energy identity on the full exterior domain has no boundary term, the dt-pairing kills the A-term harmonic by harmonic, and the Young step gives exactly t0 = (1+a^2/(4 eps nu))/(k0 Om - Y0 - eps) and t1 = sqrt((G_s t0^2+t0)/nu). Surjectivity by the method of continuity is correct: the constants are monotone in sigma, and D_0 is inverted by the spectral theorem. Schur identity S = D(I - D^-1 C_J G B_J). The LU corner identity E^T(LU)^-1 E = U_JJ^-1 L_JJ^-1 is correct for a triangular factorisation with J ordered last. Embeddings: sigma_4 <= 0.128 and beta ~ 6.9e9 (Legendre-kernel bound valid for the polynomial x Fourier span).
- RE-RUN (seconds): Y0 = 13.118, and the theta table reproduced (k0 = 36: 7.0e4; 45: 66.9; 80: 0.79; 140: 0.125 at a_c = 0.2).
- CAVEATS / errors:
  (1) The LU corner identity FAILS under ordinary partial pivoting. Row swaps that move J rows out of the trailing block change the corner. The identity needs pivoting confined to the trailing block (static/block-restricted pivoting), or the permutation must be carried explicitly: corner = (U^-1 L^-1 P)_{J,J}. The doc does not state this.
  (2) Every theta value rests on the assumption g_i ~ t_i for the corner of the finite inverse. That assumption is unsupported, so "closure at k0 ~ 100-140" is a heuristic, not an estimate with any rigor. The constants are mean-flow grid maxima, not sup_t.
  (3) theta mixes the truncated finite block A (r <= R) with exterior-domain tail operators. Without the MISSING extension-norm bound, the closure criterion is not yet a theorem about DF.
  (4) Positive and honest: the conclusion that the round-7 plan does not close at k0 ~ 35 with the current t1 stands, and not proposing a morning run was correct.

## ff4-tailnorm — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
Referee checks (FFT_TAIL.md):
- Theorem T re-derived by hand. The ∂_t-pairing is fine: Re⟨Sv,∂_t v⟩ = −½⟨∂_tS v,v⟩ over a period, and the viscous term integrates to 0. The energy pairing gives νg² ≤ G_s s² + φs. Squaring W s − φ ≤ a g gives (Wr−1)² ≤ b(G_s r² + r), and r₊ is its larger root. Correct. The Ws < φ case is trivial (r < 1/W ≤ r₊).
- The wall argument is correct: at a no-slip wall ∇U = ω τ⊗n, so |∇U|_op = |ω_wall| and MID_LEMMA1_v2 §6's G ≈ 3.2 is an under-estimate. The same argument shows G_s ≥ ½ sup_wall|ω|, so the INDICATIVE G_s = 2.84 is inconsistent. Treat C2/C3, not C1, as the planning numbers.
- Recomputed r₊ and the L²→H¹ bound for C1/C2/C3 at k₀ = 36–50: they match the table to within rounding (C2 at k₀ = 36: 2690 vs 2705, a near-singular point). Steady FF inputs at k = 36 give 4.17 (claimed 4.2). OK.
- ‖ω‖ = ‖∇v‖ on H¹₀ ∩ div-free: correct. The curl-free L² ⇒ gradient argument on the exterior of the disk is correct.
- NOT checked: the ‖W⁻³‖ = 0.584 and ‖W⁻²‖ = 1.72 quadratures (depend on the exact W). They are floating values anyway.
Not verified / open: the ℬ tail→finite coupling is unbounded in the current norms, so θ is undefined and the Schur closure has no definition yet. This is the critical-path blocker. Also open: the Stokes-pressure constant for ‖∇ω‖, rigorous ‖W⁻ᵖ‖ bounds, the DtN transfer, and all sup_{t,x} orbit inputs.
Planning value: k₀ ≈ 42–46 for r₊ ≲ 1; about 46–50 if the H¹ norm must be ≤ 10.

## phase-border-fix — ACCEPTED_WITH_CAVEATS
Referee checked PHASE_BORDER2.md by hand (it has no code or numbers to re-run). No MORNING_RUNS entry was proposed, so there was nothing to approve. The directive has been restated: hand over a computation only when you are absolutely sure, with the referee agreeing, that the small run closes the gap.
- VERIFIED by hand: (S1)-(S3) <=> no length-2 Jordan chain. Theorem 2 in both directions, assuming (S1). The chain algebra in Lemma 1. The exact identity b = D_Om F = M v.
- VERIFIED by hand: the §3 block bound at an EXACT orbit. The solve is s=<w*,f>/<w*,b>, x1=A_perp^-1(I-Q)f, x=(g/l(v))v+x1. It gives ||DG^-1|| <= ||A_perp^-1||(1+1/tau_A) + 1/(tau_A||b||) + 1/(tau_p||l||). The complement change carries a factor (1+1/tau_p) and is correct. Minor fix: the correct identity is A_{X1}^-1 = (I-P) A_{X1'}^-1, not "A|X1 = A|X1' o (I-P)". The bound is unaffected.
- NOT VERIFIED: the near-orbit Neumann correction in §3. It is stated without derivation. At an approximate orbit, v and w* are not an exact kernel and cokernel. The eta formula needs a real proof, or the NK certificate should bound DG^-1 directly at Ubar. Until then, do not use it.
- OPEN: (M1) Fredholm index 0 of the k=0 steady Oseen block in the weighted space X, and the k=0 DtN defect (errors 17-33). These are only needed to interpret the result as "simple multiplier"; the NK existence proof does not depend on them. The worker's statement of this point is correct.
- CONFIRMED: the old PHASE_BORDER.md §4 numbers are unscaled and unusable for any bound.
- No errors found that invalidate the result.

## ff3-lemmaA — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
File FFA_LEMMA_A.md. Referee checks (by hand, seconds): E is symmetric (scalar·I + scalar·M), so ∂_jE_ij=0 gives E∗∇p=0, and the Lamb reduction is valid. Recomputed K(2,100)=0.225, K(3/2,100)=3.31 and K(5/4,100)=17.2, which give 2·19.6·17.2=674. N_k=7.26 and P_q are correct. The Bessel bounds via DLMF 10.32.9 and the sharp kernel bound (K) are correct. The weight bookkeeping Ŵ⁻⁴≤(1+r)⁻² is correct. Withdrawing K_ext=2.4/0.82 and "≲0.02" is correct and must propagate.
Errors/caveats: (1) The Lamb step integrates ∇(a·b) by parts over R0<r<R but keeps only the inner layer at |y|=R0. Under D-in the support also ends at r=R, so an outer single layer ∮_{|y|=R} E n (a·b) of size ~a1²·K_Γ(R) is missing. Otherwise the contribution from r>R must be included, which is the open decay item. The bound must add this term. (2) The middle wake zone (|x|/2<ρ<2|x|) of Lemma A0 is only a sketch: it exchanges the φ and ρ integrations with φ-dependent |y|. Plausible, but not checked line by line. (3) Lemma A3 relies on "Ŵ varies ≤2× on B" for ρ≤(1+|x|)/2. This is not proved near the wake edge r−x1≈1. (4) No numbers for a1, b1, d1, so the coupling size is unknown. Open items: decay beyond R (G7/H1), weighted sup Ŵ|u| and ∂_r u at R, mean-flow linearization, and the k≥1 couplings.

## weight-consistency — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
Verified (re-checked by referee): Lemma W, meaning L=(sqrt2+sqrt6)/2 is a valid bound (grid max 1.443). Lemma BS constants: sharp harmonic gradient 4/(pi rho), volume integral 2rho/3, 4/(pi theta)=4.92, 8theta/3=0.690. Lemma B weight count: all four cases are <=1, so ||B||_{XxX->Y}<=1 independent of R. The sup-W gap is closed at the continuum level.
Not verified / errors and omissions found:
(a) The residual must now be measured in Y, i.e. g = div F with sup W^2|F|. The file never says how F is built from the FD defect: div F = g is non-unique and nonlocal, and for k=0 it needs a compatibility and decay argument. Without this, the NK "delta" is undefined in the new pair. This gap is not listed in the file.
(b) Lemmas O1 and O0 use whole-space convolution kernels. The exterior problem adds boundary/DtN potentials that are not bounded in the new norms. The claimed "Lipschitz weight on segments" also needs segments that cross the cylinder (harmless, since W is smooth there, but unstated).
(c) Lemma O0 (k=0, W^2 flux -> W^1) is exponent-level only with zero margin, so it is the critical open item. M_k for k>=1 (~1e6 to 1e9) cannot be used directly.
(d) Lemma BS near the body is open. The D3 truncation rates are void for W^2 data. Discrete conservativity of omann.py convection is unchecked.
MORNING_RUNS: this item added nothing; there is nothing to approve.

## coupled-beta — ACCEPTED_WITH_CAVEATS (negative result; the gap size is overstated)
Referee re-checked cb_BETA.md by hand.
- VERIFIED: the Schur theorem. ||S^-1|| <= alpha/(1-kappa); the four block norms sum to sigma(1+beta delta)(1+gamma delta)+delta. kappa does not change when X_T is rescaled.
- VERIFIED: b_k matches b23sweep48.log (100.83 at k=35). K0=40 arithmetic: delta0=0.40, delta1^2=30.5.
- VERIFIED given its model: the negative result of sec. 1. No harmonic-wise Neumann tail works when c1=O(1) and b_k>=18 grows with k.
- ERROR in (II), norm bookkeeping: the first-order coupling gains smoothing only once per factor, so the delta1^2 double-counts. The correct form is kappa <= ||C A^-1||·||B D^-1|| <= (1.25 u1)^2 · alpha_1 · delta1, where alpha_1 = ||grad A^-1||_{L2->L2}; alpha in L2->L2 is not enough. Corrected requirement at K0=40: alpha_1 < 0.46–1.3, not alpha < 0.08–0.23. Existing numbers (18–100, and not in this norm) miss it by about 1.5–2 decades, not 2.5–3. The conclusion (NOT closed) still holds.
- UNVERIFIED: (I) delta0 = 1/(K0*Om - Y0). A resolvent bound from |Im| needs the numerical range of the tail operator (including the u1 coupling that sits inside D) to be controlled. It does not follow from Om*K0 alone. Also open: Y0, G, u1, q, and b_k being computed at Re_c rather than 50.
- MORNING_RUNS: the item added no entry, and the referee agrees that none is warranted.
- DIRECTIVE relayed to ALL 15 workers: hand over computation only when you are absolutely sure, with the referee's agreement in MORNING_RUNS.md, that a small computation closes a specific gap. Otherwise keep working mathematically.

## metric-tail-bound — ACCEPTED_WITH_CAVEATS
Referee re-check (seconds): closed-form Fourier coefficients of (1-a cos phi)^-p, p=1,2,3, match FFT at a=0.9, 0.975 to <=1e-12 (roundoff); recomputed p=3 relative-tail thresholds N*=59 (a=0.9) and N*=123 (a=0.975), which agree with the table. The coefficient identities and tail sums S0/S1/S2 are correct. Metric-term shift bound T_p(N-d) and the aliasing bound 2T_p(Np/2-M-d)||u||_A are standard and acceptable.
Caveats: (1) "relative" means relative to ||g||_A||u||_A, not the true residual; (2) M=48 is assumed, not proved; the orbit's phi-bandwidth or tail must be bounded separately (this is the real open gap); (3) no Chebyshev xi-tail; (4) the Theta^3 recommendation removes the phi-tail, but an NK proof of the rescaled system needs the inverse-scaling factor ||Theta^-3|| <= (1-a)^-3 (about 6.4e4 at a=0.975) accounted for in the Y/Z bounds; the worker did not state this. The outer-profile (a_outer=0.9) trade-off against wake resolution is unverified.
No MORNING_RUNS entries were added and none are needed. The direction (hand computation over only when absolutely sure, with referee APPROVED) stands for all 15 workers.

## blockrec-bound — ACCEPTED_WITH_CAVEATS
Referee re-check (seconds): Y0 = a*sqrt(G_s/nu)+G = 19.571 and c_k by the eps-minimization reproduce the table exactly (c_52=476.0, c_60=4.751, c_70=1.180, c_150=0.0772). Structure accepted: ikOm contributes only to Im<A_k v,v>, so the bound is a numerical-range bound in which convection's imaginary part is controlled by the viscous gradient via Young. That is correct and gives kOm*c_k -> 1. The space-time skew argument on the one-sided tail P_T (3b) is sound: the +k and -k tails do not couple for k0 > 2K.
Caveats: (1) everything depends on H1 (DtN accretivity at r=R), which is unproven and is now the key analytic gap; (2) a, G_s, G are grid sups of an unconverged orbit, not enclosures; (3) c_52=476 is useless in the Schur interface; realistic k0 is about 60-70, so the core has about 130+ harmonics that need verified inverses (heavy, and not yet justified); (4) the low bordered block (k=0,+-1,+-2) is not addressed; (5) L2 to X-norm conversion is missing. The residual diagnosis (52.2, located entirely in the k=0 outer DtN psi rows, orbit predates the Lambda-fix) is accepted as a localization; the cause is plausible but not proven.
No MORNING_RUNS entries. The standing direction applies to all 15 workers: hand over computation only when absolutely sure, with referee APPROVED, that the small run closes the gap.

## farwake-threshold — ACCEPTED_WITH_CAVEATS
- Checked (referee): H1 (angular Hardy, M-1 shift), H2 (|grad v|^2-omega^2 = div(v.grad v) for div-free v, weight r^-2, c_M=(1-2/(M-1))^-1/2), H3 all correct. (★) arithmetic re-run: M=10: 900 vs 882 (just); M=11 margin; theta=1/2 -> M=13 (1014 vs 882). §1 scaling r^3|grad wbar|/(nu M^3) is correct: no uniform M* from angular dissipation alone.
- Numbers T(3)=31.1, A(3)~5 are [I] (FD grid sups), not enclosures.
- Caveats found by referee: (i) the enstrophy estimate for omega on {r>1} with no-slip has a wall flux term nu*∫_{r=1} omega d_r omega that FWTHR does not treat (omega is not zero at the wall); it must be handled (e.g. do the estimate in the velocity/streamfunction energy, or cite the TAIL framework that controls it). (ii) (★) controls only high->high self-interaction; the low->high coupling P_M s(v_low) must be accounted for in the Schur/off-diagonal bookkeeping (state where). (iii) The far field for low time harmonics k<k0 remains OPEN (depends on D3 exterior bound); Oseen DtN sign on high modes unproved.
- No MORNING_RUNS entry proposed; referee agrees none is warranted.

## spec-boundary-crosscheck — ACCEPTED_WITH_CAVEATS
Referee reran spec3_lamloc.py (a few seconds). It reproduces the Spec.Lam error at a(L)=0.975: 7.2e-4 for m=1 and 0.76 for m=16. The theta-FFT error drops about 1.6e3 from Nf=4096 to 8192, which matches the predicted e^{sigma*2048} with sigma=0.00373. So the diagnosis holds: Spec.Lam (Mf=4096) is badly inaccurate at a=0.975 and its operator error is larger than the norm of Lambda itself. Any NK residual or Jacobian bound that goes through the outer psi row is invalid until this is replaced.
Verified by the worker, and the numbers are consistent: wall, Oseen-omega, drag and amplitude rows match Spec.resid to roundoff (the Oseen rows are consistent only to MMS accuracy, m<=4). The full-K dealiased time path is correct. The remaining 9.8e-6 is xi-collocation aliasing of c(xi)*f_phi; it decays with N and is not a bug.
Caveats: s_src was not checked independently. Oseen accuracy is tested only for m<=4. lam_matrix has no rigorous quadrature bound. The effect on the real orbit residual is unmeasured. The xi-aliasing needs a Chebyshev tail bound.
MORNING_RUNS: this item made no entries. Directive to all agents: hand over computation only when you are absolutely sure, with referee agreement, that the small computation closes a specific gap.

## gammak-bc-check — ACCEPTED_WITH_CAVEATS
- VERIFIED (referee re-read): omann.mu_of gives mu^2 = lam^2 + 2 lam lam_e, with lam = 1/(2nu). Orbit.py:60 and ladjac.py:105 set lam_e = i k Om for each harmonic. This equals the exact separated Oseen symbol lam^2 + ikOm/nu, so the code carries gamma_k in the vorticity far-field row. T4's claimed failure does not occur on the corb path (corb imports orbit and ladjac). The gamma_0 defect in DTN_HARMONIC applies only to the oseen_rows/omdtn path.
- VERIFIED: MID_LEMMA1 and DTN_HARMONIC write gamma_k with ikOm where it should be ikOm/nu. This is a typo in the doc; the code is correct. Lemma 1's lower bound on the symbol must be restated.
- NOT VERIFIED: M1 (error of the truncated K'_m/K_m expansion, "~3e-5") is only an estimate. The referee checked the arithmetic: nu = 0.04 gives lam = 12.5, so |z| = lam R is about 1250 and m^4/|z|^3 is about 3.4e-5. The arithmetic is consistent, but a rigorous Olver-type bound is still needed. M2 (psi row exact only if the exterior vorticity vanishes) is open at every k and needs eta(R) from D3_EXTERIOR.
- The perturbation-transfer lemma (Neumann series: bound C/(1 - C||B_k||)) is standard and correct, conditional on T1-T3 (item mid-dtn-transfer).
- MORNING_RUNS: no entries were proposed. The referee agrees none is warranted.

## ccert-eps-fix — ACCEPTED_WITH_CAVEATS
- Referee re-ran `python ccfix_ccert.py` (<60 s): eps* = 1.10045599 - 2.1e-17i; |F|_inf = 5.224e1 for both eps=0 and eps*; amp rows go from (1.10046, -2.1e-17) to (0, 0); field and drag rows are bitwise identical. Confirmed.
- Lemma checked against orbit.py:85: eps appears only as an additive constant in amp, so DF does not depend on eps. Lam is set once in omann.Ann.__init__ (line 93, _lam_exact); symbol()/border() do not reassign it. Correct.
- Caveat 1 (bookkeeping): orbit.resid returns n_field+3 rows (drag, Re amp, Im amp), but ccert's unknowns are fields+D+Om (Re fixed). The square NK map is therefore resid with the Re(amp) row DROPPED (fixing eps*=<phi,om_1>(center) makes that row 0 at the center, but it is not part of the NK system). Any NK code must use F[:-2] plus F[-1], not all of F. This was stated loosely in the report ("replaced by fixing Re").
- Caveat 2: J was not re-evaluated numerically through the wrapper. The mathematical proof suffices for the eps question.
- Caveat 3: the Om column is a central difference (h=1e-4). It is exact for a quadratic F only up to rounding, and a rigorous certificate needs an analytic Om column or an interval bound on that rounding.
- Open gap (unchanged): |F|=52 is dominated by the field rows. The old FD orbit is not a near-zero of the exact-Lam operator, so no NK step is meaningful until it is re-converged. No MORNING_RUNS entry was added, which is correct.

## k0-dtn-mismatch-analysis — ACCEPTED_WITH_CAVEATS
Referee re-check (few-second, no heavy runs):
- VERIFIED qualitatively: old quadrature Lam (omann_prelam.py.bak) is ~100% wrong vs exact Lam and does not annihilate constants. With default Ann(64,32,100,nu) I get ||Lo-Le||_2=122.11 vs ||Le||_2=122.10 and |Lo*1|_max=4.46 (Le*1 ~ 7e-13). The worker reported 53.19/53.20/0.63, which I could NOT reproduce. Most likely a different constructor/map setup, but it is unexplained, so treat the per-mode numbers (0.63,1.39,...,16.7; the 0.63*2.45e-3 k=1 match) as unverified.
- Structural argument accepted: the Lam swap touches only the linear psi rows; a linear psi solve with omega fixed removes the whole k=0/k=1 mismatch exactly. Correct observation: Re=50 and eps fixed together over-constrain the system (Re is an unknown), so use secant in eps as corb.py does.
- NOT verified: correction sizes (D ~1%, Om, psi_0 ~5 in the outer layer) are estimates; no Kantorovich bound (||J^-1|| unknown). Newton convergence after the psi step is plausible but unproven.
- Code caveat: ladjac.analytic_J calls a.symbol() internally (ladjac.py ~l.148), which resets a.Lam=_lam_exact(). k0dtn_reconv.py's homotopy patch only survives if it monkeypatches Ann.symbol, which it appears to do (sym_t); check before use. Not run, no MORNING_RUNS entry (correct: this is not certain to close the gap).
- Also flagged: the old orbit's outer trace is a grid-scale sawtooth (m up to Nt/2), so it is doubtful that 64x32 resolves the exact-Lam far field.

## wall-term-energy — ACCEPTED_WITH_CAVEATS
Checked by the referee: wall_LEMMA1_FIX.md, velocity formulation with no-slip.
- Lemma 1' derivation re-derived by hand. Real part: nu||grad v||^2 <= sigma0||v||^2 + ||f|| ||v||. Imaginary part: kΩ||v|| <= ||f|| + ½W0||v|| + U0||grad v||, because <U·grad v, v> is imaginary with modulus <= U0||v|| ||grad v|| and the antisymmetric part of grad U contributes ½W0. Then sqrt(a+b) <= sqrt(a) + b/(2 sqrt(a)) gives exactly Y_v = ½W0 + U0 sqrt(sigma0/nu) and c_α = 1 + U0/(2 sqrt(sigma0 nu)). CORRECT.
- Arithmetic re-run (nu = 0.04): Y_v = 13.53, c_α = 2.49, Y_v/Ω = 35.9, so k >= 36. CONFIRMED.
- Hardy inequality: set s = log r; since r dr / r^2 = ds, ||v/(r log r)|| <= 2||∂_r v|| <= 2||grad v||. This needs radius 1, so r >= 1 on D. CORRECT. ||grad v|| = ||ζ|| holds for div-free fields in H^1_0. CORRECT.
- Residual weight 2r(1+log r): correct up to the gauge psi = 0 on Γ (Hardy applied to psi).
Not verified (all estimates): the sups sigma0, W0, U0, G, U_∞ are grid values, not certificates. The Lemma is proved on the exterior domain D, not on the truncated annulus with the Oseen boundary condition, where the inflow boundary term has no sign. θ<1 needs k1 ≈ 85–90 (estimate). No MORNING_RUNS entries were proposed, none are pending, and none were approved.

## hopf-rescaled-nk — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
File: hopfnk_math.md. Referee re-derived the main steps by hand.
Verified:
- (1) The exact rescaling identity G = -Omega d_tau v + L(Re)v + eps B(v,v) holds with no remainder, because F is quadratic and U_s is an exact equilibrium.
- §2 The J0 harmonic decoupling is correct. The 2x2 system dRe*sigma' - i*dOm = <q*,r_1> has real matrix [[Re s',0],[Im s',-1]] with determinant -Re sigma'. So transversality is exactly the invertibility condition.
- §3 The component bounds |dRe| <= Q/s, |dOm| <= Q(1+t/s) and ||w_1|| <= (1/gamma_1)[1+Q(1+t/s)+ell*Q/s] are correct.
ERRORS found (these must be fixed before any number is plugged in):
- E1 (§5, factor 2M). The claim was h = beta*K*eta <= 2MK*||G||. Since eta <= beta*||G||, the correct bound is h <= beta^2*K*||G|| <= 4M^2*K*||G||. This affects (a), (b) and (c): the trivial-seed threshold becomes eps < 1/(8 M^2 K b ||v0||^2), and the seed error enters as 4M^2*K*||J0||*delta. With the guessed M ~ 1e2, this is about 200x worse than stated.
- E2 (§3, eq. 2). The scalar part Q(1+(1+t)/s) was put inside the max together with 1/gamma_off. The off-harmonic w-part and the scalars add in the product norm, so the correct bound is M <= max{1/gamma_off, W1} + Q(1+(1+t)/s). This is minor.
Not verified / caveats:
- H2 (k=0 invertibility) fails in unweighted L2 on the exterior domain. The worker flagged this honestly, and all bounds are conditional on it.
- (3) is stated as "standard", but it needs mu2 != 0 and it needs A_0^{-1} (again H2).
- §6: monotonicity of eps -> Re(eps) at eps = O(1) cannot come from the small-eps expansion 2*mu2*eps. It needs a certified derivative from the implicit function theorem using the certified J^{-1} at each eps (and mu2 > 0).
- At Re = 50, eps is O(1), so the uniform small-eps regime (4) is very likely not reachable. The practical content is therefore: use the rescaled J at the actual Re = 50 seed, which has O(1) conditioning.
- No constant has a certified value. The guess M ~ 1e2 is not evidence.
MORNING_RUNS: the item added no entry, which is correct. The relayed user direction (hand over a computation only when absolutely sure, with referee agreement, that it closes the gap) has been recorded here for all agents. The orchestrator must forward it to all 15 agents.

## lu-ordering-bound — ACCEPTED_WITH_CAVEATS
- Re-ran `python3 luord_precond.py` (a few seconds). Tiny grid (m=30, Nx=6): stored entries 14400 = (3Nx-2)m^2; solve residual 2.7e-16, bordered 2.8e-16; a wider stencil is rejected. Verified.
- Checked the memory figures by hand: m=2Np(2K+1). Low res: K=5 is 0.624 GB, K=7 is 1.161 GB. Full res (Nx=41, Np=79): K=5 is 2.924 GB, K=6 is 4.084 GB, K=7 is 5.437 GB, so K=7 does NOT fit in 5 GB. The fill theorem (block-tridiagonal LU has no fill outside the tridiagonal pattern; pivoting stays inside each layer) is standard and correct.
- Caveats: (i) The report's "about 4.15 GB" for K=6 is the 3Nx·m² bound. The exact stored value is 4.08 GB. (ii) The memory counts exclude the assembled sparse Jacobian and the Krylov vectors. (iii) The boundary rows use a 2-point first derivative, which is O(h). The FD-in-xi approximation of the Chebyshev operator has no quality guarantee, and GMRES iteration counts have not been measured. (iv) If Np goes to 95, K=7 needs 7.9 GB and does not fit.
- MORNING_RUNS: this item added no entries, so there was nothing to approve. Standing rule re-issued: hand over computation only when absolutely sure, with referee agreement, that it closes a gap.

## ring-map-phi — ACCEPTED_WITH_CAVEATS
- Referee re-ran ringmap_tail.py (a few seconds). All tables reproduce exactly: FFT tails, the strip bound values (4.4e-3/4.5e-4/4.1e-5 at Np=63/79/95 for a=0.975) and the derivative-weighted tails.
- Verified (numerically, not rigorous): the j=0 trace tail is already below 5e-5 at Np=79 for a=0.975. The θ-derivative rows (j=1: 7e-4, j=2: 7e-2) are what is φ-limited. With a_L=0.85 at Np=79 the tails are j0=1e-6, j1=8e-6, j2=1e-4, and a_L=0.8 gives j2=3e-5.
- NOT proven: the "rigorous" Cauchy strip bound. M(y) is a sup over a 20001-point grid, and the run shows overflow and NaN warnings at large y, so the bound is at best "modulo grid sup". For a=0.975 at Np=79 the bound (4.5e-4) does not even meet the budget, so part (a) does not certify anything.
- Error in the heuristic: the worker says the near-flat map limits the strip, but also gives y*≈1/((1−a)√λR), which grows as a→1 (1.1 for a=0.975 against 0.19 for a=0.85). These two statements contradict each other, and the y* heuristic has not been derived. The strip values arccosh(1/a) are correct but irrelevant, because g is entire.
- Open: the interior effect of a ring-only a(ξ) has not been checked. The specrow_mms error that grows with Np is correctly flagged as not being a truncation tail and is still unexplained.
- MORNING_RUNS: no entries were proposed and none were reviewed.

## dtn-symbol-order — ACCEPTED_WITH_CAVEATS
- Verified by the referee:
  - By hand: the Hankel log-derivative is zK'/K = -z - 1/2 - (A-1)/(8z) + (A-1)/(8z^2) + O(z^-3), with A = 4m^2. This uses 2a2 - a1^2 = -(A-1)/8. The model j2(1-A)/(8z) with j2 = 1 - 1/z matches it exactly through z^-2, so the truncation order is p = 3.
  - With mpmath I recomputed eps_m at z = 1250 for m = 1, 2, 63: 2.52e-10, 5.4e-10, -1.0e-3. These match the leading term -(A-1)(A-25)/(128 z^3).
  - I re-ran dtnord_eval.py and got the same output as the worker reported.
  - The three specrow_mms residuals are explained as symbol truncation, not discretisation error.
- NOT rigorous:
  - The Olver bound was evaluated in floating point.
  - The pi/2 variation constant for complex z was not checked against DLMF 10.40.10.
  - There is no valid bound for m >= ~40. The bound is useless above m ~ 16, and m goes up to 63.
- Consequence for the NK operator-defect term: it must carry the ~m^4/(8 z^3) model error on high theta-modes. Alternatively, cap the outer-row resolution.
- No MORNING_RUNS entries. No errors found.

## dtn-trace-tauR — ACCEPTED_WITH_CAVEATS
Referee checks (tiny, no runs): code line refs confirmed by grep: orbit.py:60/68/83, ladjac.py:105/148/166, omann.py:18-19/47/61-71, so λ_e = ikΩ with ω = Σ ω_k e^{ikΩt} holds. Arithmetic checked: 2√2/(R(R-1)) = 2.857e-4, 0.0049 N₃ and 0.188 N₁. Weight integrals by quadrature: ∫_1^100 r(1+r)^{-3/2}dr = 16.06 ≤ 16.30 and ∫ r(1+r)^{-1/2}dr = 657.5 ≤ 657.9, which gives 0.163 N₃ and 6.58 N₁. The Fourier argument for m≠0 is correct: |ĝ_m| ≤ max|∂_θψ_f|/|m| ≤ max_{r=1}|u_f|/|m|.
Verified: τ_R is not needed on the §9.1 route, since ∇ψ is in X and τ_R ≤ ρ^{-|k|}·a. The explicit bounds τ_R ≤ 0.628 N₃ (k≠0) and 26.9 N₁ (k=0) hold, conditional on the WBS §1–§2 free-space constants (0.46, 20.1, 17.3, 659 N), which the referee did not re-derive here.
Caveats: (1) The m=0 term is conservative. The DtN condition makes the total ∂_rψ̂_0(R)=0, so the radial m=0 contributions cancel. The bound is valid but not sharp. (2) The tail-lemma (Z₁) caveat stays open: any Poisson reconstruction of ∇ψ from ω brings a trace constant back. (3) C_BS ≈ 6.4e3 confirms that Lemma 2′ is abandoned. No MORNING_RUNS entries were added and none are needed.

## k0-mass-split — ACCEPTED_WITH_CAVEATS
Referee checks (<1 s quadrature, no runs): M_W: the stated 73.81 is the integral ∫_0^100. The true ∫_D over 1<r<100 is 72.50, so 73.81 is a valid over-bound but it is mislabeled as "∫_D". The hand bound 88.9 holds. sup W|u_f|: 175.63 N reproduced. Region A/B split re-derived and correct: Region A gives N, Region B gives N·M_W/(πt). Boundary values 12.75N at r=1 and 1.23N at r=R check. The WBS max-principle correction gives 142.48·(14.0N + τ_R), and the total is 2.17e3 N + 142.5 τ_R. sup W|u(φ₀)|: the true value is 0.39, so the claimed ≤0.46 holds. φ₀ has mass 1 and the u_θ formula is exact.
Verified: M = ∫ω₀ ≡ 0 on Fix(S). This follows because the time-average of ω(x₁,−x₂,t+T/2) = −ω gives ω₀ odd in x₂, so the split is trivial on the NK space. No X-norm change is needed (ASM §9.1 plus Fix(S)). The mean-zero dipole gain gives nothing at R=100, and this is stated honestly.
Caveats: (1) The constant is conditional on τ_R for W²-weighted data. dtn-trace-tauR bounded τ_R only for N₁/N₃ data, but W² data is dominated by the N₁ case (W² ≥ W), so τ_R ≤ 26.9·N follows as a corollary [referee, by inclusion]. That gives C ≤ 2.17e3 + 142.5·26.9 ≈ 6.0e3, which is not sharp. (2) The result is off the critical path, since ∇ψ ∈ X. No MORNING_RUNS entries were added and none are needed. Rule relayed again to all agents: propose a computation only when the agent and the referee are both absolutely sure it closes a gap.

## g9-band-schur — ACCEPTED_WITH_CAVEATS (referee)
Files: G9B.md, g9b_consts.py. Verdict: G9 REDUCED, NOT CLOSED.
- Verified (re-run g9b_consts.py, <1 s): every k1 in the G9B §5 table matches the stated closed form, e.g. r-=10, t_B=1 gives mu*=66.1 and k1>=214. The inputs are the WTL calibration, so these numbers are INDICATIVE only.
- Checked the reduction theta <= ||C P_B A^-1 P_B B D^-1||. It is sound: it uses the similarity I-XY <-> I-YX and has no sup norms, so E_st and E_ts^fin do leave the loop.
- Checked the Schur-level recursion t_p <= e/(1-e t_{p-1}) and the "buffer is useless" claim. Both are consistent: any buffer level needs e(k)*t_B<1 anyway, so a buffer never beats moving the cut.
- Caveat 1 (overclaim): G9B says WTL's constant floor 1/(2 nu sigma) "can NEVER close". That is too strong. The floor only makes the tail term at least about beta_u/(2 nu sigma) ~ 0.85 (per unit t_B), so closure fails only when t_B >~ 1.2. The sharpened d_Y is still a genuine improvement.
- Caveat 2: the result rests on hypotheses that are not yet proved: kappa_j, (B), (B'), and the new hypothesis of an L2_V-orthogonal spatial truncation. None is verified, and t_B has no certified value.
- Caveat 3: the conclusion changes the critical path. WTL's k1 ~ 45-60 is refuted (as an estimate). Band-Schur needs k1 ~ 200 even with t_B = O(1), and it is impractical with the crude t_B ~ 30. The cause is a (nu mu)^{-1/2} loss from the u_j.grad term.
- MORNING_RUNS: no entry was proposed, which is correct. The user's rule stands for all agents: hand over computation only when absolutely sure, with referee agreement, that a small run closes a specific gap.

## psi-row-norm — ACCEPTED_WITH_CAVEATS (negative result; math only; no MORNING_RUNS entry, correctly)
- The referee re-ran psirn_numbers.py (<1 s). It reproduces every table value: a=1.9548; modQ 1.04e-2 / 1.04e-3 at R=1e2 / 1e4; grad 8.1e-4 / 1.2e-6; Wgrad 0.116 / 1.65e-2; the unweighted-grad R_min is 4278 (5e-6) and 18061 (5.6e-7), and "none" holds for modQ and Wgrad under both A1 values.
- VERIFIED by hand: the m=1 interior-harmonic coefficient (1/2π)∫_R^∞ (a/2)s^{-3/2}(R/s) ds = (a/6π)R^{-1/2}. This coefficient grows inward, so it cannot be absorbed by the DtN exterior multipoles. The R^{-1/2} floor for ψ mod (const, Q-jump) therefore stands, given the Q(x) law.
- VERIFIED (form): mass cannot fix Q because the net flux is 0. Q is fixed by the time-averaged momentum balance Q − D − Φ_nl(R)=0, which is quadratic and so smooth in NK. This is a genuine fix of the AUDIT N2 D-row/DtN inconsistency and should be adopted in any bordered formulation.
- CAVEATS:
  - (1) The bound in (iii) uses sup W ≈ √(2R), which is the upstream value. Near the wake axis θ≈0, where the source-line defect concentrates, s=r−x1≈0 and W≈√(1+R). The honest constant is therefore about √2 smaller. The conclusion is unchanged, since the ~R^{-1/2}log R rate is what kills it.
  - (2) The "gain is illusory" argument in §4 is a scaling heuristic, not a proof that no admissible Y-row norm exists. A trace space weaker than sup (e.g. H^{-1/2}-type on r=R) was not examined.
  - (3) Every threshold is ESTIMATED (D, δ-cutoff, C_a, A1).
- No errors found in the arithmetic or code. Net result: residual-type treatment of the k=0 exterior is dead under the §8.4 X/Y pair. The exterior must become an unknown (Farwig/Galdi space, Q bordered by the momentum equation).

## wall-term-vorticity — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
Checked by the referee: WTV.md. There is no wtv_ code and no MORNING_RUNS entry, which is correct under the standing rule.
- §1 negative result (Stokes-layer family). Re-derived by hand: ∂_nω = λω on Γ, so J = πνW_c⁶·a and Y² = πW_c⁶·a(1+O(1/a)). J/(νY²) → 1, which forces C ≥ (1−θ)kΩ. CORRECT. Route (a) is dead.
- §2 hybrid lemma. Re-derived by hand:
  - (E1)/(T1) are the ψ- and ∂_tψ-pairings. Green's formula kills the Γ terms because φ = ∂_nφ = 0 there. The identity curl(U·∇u + u·∇U) = U·∇ω + u·∇Ω holds in 2D. This gives Y₀^vel = U∞√(G_s/ν) + s and c₁ = 1/(2√(G_sν)). CORRECT.
  - (E2) and the Hilbert-transform pairing (H2): the Λ quadratic, the substitution, and the coefficient sum Y₀^η = U∞(Λ+γ) + 4νγΛ are all CORRECT.
  - The triangular structure (velocity level first, then η level) is valid.
- Arithmetic re-run: Y₀^vel = 17.236 (k₀ = 46) at ν = 0.02 and 13.118 (k₀ = 35) at ν = 0.04. Y₀^η for γ = 2.5/0.72/0.47/0.31 matches the table exactly. CONFIRMED.
- Caveats:
  1. Every outer-boundary term at r = R is deferred to (B). This covers the flux of U·∇u, the pressure/curl integration by parts, and U·n|ηω|² at R.
  2. The claim sup_Γ W ≤ √3 < W_c (so that η vanishes near Γ) is asserted, not checked.
  3. k_η = sup η|∇Ω| is assumed finite in the far wake. This needs the decay of |∇Ω| against the growth of W³.
  4. s = sup|∇U| is cruder than the ½W0 + U0√(σ0/ν) of wall-term-energy. The two Y₀ values (13.118 vs 13.53) come from different constant sets, and one convention must be fixed.
  5. The near-wall norm change (velocity H¹ plus graph norm) is not yet propagated into WTL §5 (a_B, embeddings) = G9.
  6. The κ_K bound and C_P ≈ 160 are indicative only, and κ_K is no longer needed.
- ν convention (0.02 vs 0.04) is still unresolved.

## oseen-CO — ACCEPTED_WITH_CAVEATS
Referee check of OSEEN_CO.md (no runs, no MORNING_RUNS entries; none needed — correct, the gap is structural).
Verified: (1) scaling x=νy gives C_O=C*(R/ν)/ν (checked by hand). (2) parabolic invariance of sup(√X+|Y|)|u| under (λ²X,λY,u/λ) ⇒ model constant independent of X₀. (3) centreline bound 2.28 = 1.596 (near, ‖∂_YG‖₁·M²/X′) + 0.684 (far, ‖∂_YG‖∞·‖u²‖₁) re-derived exactly. (4) Core conclusion: w(R)~R^{-1/2} is cancelled by the R^{1/2} weight, so the linearization around the wake has R-independent norm O(D/ν) and (H_ext) 4·C_O·w·‖A‖<1 cannot hold at any R — sound in the Burgers wake model.
Errors/caveats: the wake norm "= 0.524·D/ν" is a sum of separate sups, only an UPPER bound; the true sup of (1+|η|)e^{-η²/4}/√(4π) is 0.439 (0.377 with the |Y|/√2 weight), i.e. ‖ū‖≈13–15, not 18.3. Does not change the verdict. No explicit lower bound on K is proved (only K↛0 by dilation); failure for the full Oseen problem (Oseen→heat reduction, DtN boundary term) is ESTIMATED. Consequence: the perturb-around-wake exterior route (H_ext) is dead; next step is inverting 𝓛_O+B(ū,·) with the nonlinear wake in x̄.

## ff3-ssrc-enclosure — ACCEPTED_WITH_CAVEATS
Referee check of FSS_SSRC.md (fss_). No MORNING_RUNS entry was proposed, and none is needed.
- VERIFIED (I re-derived these): (U1) the Hankel two-term upper bound (DLMF 10.40(ii), l=2 >= nu-1/2, first neglected term -15/(128x^2)); (L1) from DLMF 10.32.8; (U2) given the cited fact that I_nu decreases in nu; the I_0-I_m bound in (L2) (the Jordan step and the Gaussian moment give exactly pi^3 m^2/(16x)); the integration to [L_m,U_m]; the tail error bound; and Hypothesis H (variation of parameters, a=0 argument). It is fine that the lower bound goes negative at large m.
- Few-second check (scipy, rel 1e-12): V_m lies inside [L_m,U_m] for m=1,2,5,10,16,24,40. The relative widths in §2 are correct.
- ERROR 1 (numbers): the table of radii rho_m=(m/(2 pi nu))(U_m-L_m)/2 in §4 and in the report is wrong from m>=2 on, by up to a factor of about 24. The correct values are m=1: 1.84e-7, m=2: 8.6e-7, m=5: 6.5e-6, m=10: 2.8e-5, m=16: 7.4e-5, m=24: 1.7e-4, m=40: 4.8e-4. At m=24 the enclosure is +-21% of |s_m| (about 7.96e-4). Any budget work must use these corrected radii.
- RIGOR GAP 2 (minor): the justification for I_0(x) >= e^x/sqrt(2 pi x) is wrong. DLMF 10.32.8 is about K, and e^{-x} sqrt(x) I_0 is not monotone on (0,inf). The inequality itself is true for x >= 2500. A fix: write I_0 = (e^x/pi) int_0^2 e^{-xs}(s(2-s))^{-1/2} ds and bound (2-s)^{-1/2} >= 2^{-1/2}(1+s/4). The O(x^{-3/2}) gain beats the e^{-2x} tail loss.
- OPEN: the sharper high-m enclosure, and the rho*R*|D| versus eta budget comparison. With the corrected radii (about 1e-4 at m ~ 20) this comparison is now the more pressing of the two.

## ff3-ynorm-fix — ACCEPTED_WITH_CAVEATS (referee)
File FYN_YNORM.md. No MORNING_RUNS entries were added, and none were needed.
- Re-checked: eps_omega^(i) = max_m|res_m| = 5.368e-6 (z=2500) and 6.72e-6 (z=2320). C_psi = pi^{5/2}/(4 sqrt2) = 3.0924. eps_psi = 7.422e-3 (z=2500) and 8.302e-3 (z=2320). The sum is 7.43e-3, so b_in < 134.6 is needed for eta_in < 1, and b_in = 29.3 gives 0.218. The front-of-cylinder weight e^{lambda(r-x)} = e^{12.5} = 2.68e5 is correct. FF's eps_omega = 1.3e-4 is the (iv)/crude value and is valid but pessimistic by about 24x in (i).
- Verified: the explicit X/Y norm is convention (i), with the a_n / weighted-trace point stated correctly. q2 <= 0 gives |rs| <= 1. The omega defect is diagonal in the weighted trace. The conjugated free Oseen kernel is <= 1 by the triangle inequality.
- NOT verified: b_in in this norm. The worker's own sketch (not a proof) says b_in >~ 1e5 via the u(psi).grad(omega0) coupling. If so, eta_in fails in every amplitude convention (i)-(iv). Section 6(c) (no re-centred weight helps) is a sketch only. Lemma P/H, the s_src enclosure, and the aliasing / one-sided d_xi terms stay conditional.
- No errors found. Net: the norm bookkeeping is closed, but the k=0 inner-loop closure is now blocked on a source-based Lemma P.

## tail-sharp-t1 — ACCEPTED_WITH_CAVEATS
Referee re-ran the closed-form checks (a few seconds). Lemma 1 r+ and t1, the Lemma 3 lower bounds 1/m(K) and sup xi/m, and the theta table all reproduce: k0=45 gives t0=0.624, t1=6.58, lower bounds 0.129/1.65, theta 4.85/14.8; k0=60 gives theta 0.95/3.14; k0=80 gives 0.35/1.22. Lemma 1 (quadratic in x/phi) checked and correct. Its optimality claim is correct in the sense that the scalar system (E)+(T) is attained with equality. Caveats:
(1) Lemma 3 is a proof SKETCH. The o(1) commutator claims (cutoff, P_L, oscillating harmonics of u-bar) and the decay hypothesis still need to be written out. Treat it as PLAUSIBLE, not PROVED.
(2) The lower bound applies to GLOBAL norms of D^-1 only. It does NOT bound the true loop gain of B_J D^-1 C_J, because C_J and B_J are localised. So "theta >= 0.26 at k0=45" is a limit of the product-of-norms method, not an obstruction to closure. The worker says this in section 5.
(3) Lemma 2 needs G_far, which is MISSING. All inputs are GIVEN from FF_CONSTANTS (Re_c mean-flow grid maxima), not sup_t over the orbit. All theta values are ESTIMATES that rely on SCHUR_TIMECUT's assumption that the corner scales like the tail.
MORNING_RUNS: the worker added no entries, and none are pending review. Standing rule (all agents): hand over a computation only when you are absolutely sure, with the referee's APPROVED mark, that the small run closes the gap.
Next: a weighted/localised tail estimate for chi D^-1 chi near the body and wake (prefix wtl_).

## ff5-bcoupling — ACCEPTED_WITH_CAVEATS (referee; negative result; math only; no MORNING_RUNS entry, correctly)
File: FBC_COUPLING.md. Route (ii), a weighted-L2 flux component in the finite Y'.
- VERIFIED (re-derived by referee): curl[(u.grad)q+(q.grad)u] = div(u w_q + q w_u) for divergence-free 2-D fields, so P is not needed. The pointwise bound |W F_k| <= sum n_{k-m}(|w_q|+W^-2|q|) holds. The constant b = 2 N2 is right: sqrt2 from (|w|,|q|) -> H1, and a second sqrt2 because j = k-m runs over both signs (n_{-j} = n_j). The infimal-sum Y' leaves delta and Z2 unchanged, kappa2 cancels, and theta = a2 b c d. a2 <= a*eta follows from Cauchy-Schwarz on cells.
- VERIFIED correction: d in theta must be ||D^-1||_{L2->H1}, not r+.
- CAVEATS: every number is INDICATIVE (N2, c, eta, d). a2 and rho2 are MISSING and a = 150 is only a stand-in. c still relies on an unverified C_grad step. The inequality a2 <= a*eta holds only for a discrete block with a cell-average restriction, not for the spectral block.
- RESULT: the product-of-norms Schur closure fails at k0 = 42-50 by 3.5-5 decades. It would need a2 <~ 0.02. This agrees with coupled-beta and schur-timecut. It is the third independent negative result, so the product-of-norms tail/finite Schur route should be treated as dead. Only a structured estimate of B D^-1 C near the cut (the u1 band), or a different splitting, can help.
- Errors found: none material. The item added no MORNING_RUNS entry, which is correct.

## corner-extension — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
- CORNER_EXT.md. Re-evaluated §1.5 table independently (eta_k, alpha_k by phi-scan, C_k, all four coefficients) for k=17,27,45: all reproduce exactly.
- Verified by reading: rotated-coercivity inequality, M_k=1+2eta_k, Cea step, two-point reflection lift (trace + normal-derivative match), pivoted corner formula G = Q_JJ U_JJ^-1 L_JJ^-1 (P_JJ - L_JK L_KK^-1 P_KJ), H_piv <=> P_KJ=0, S_J identity. Task 2 is fine.
- ERROR (non-fatal, favourable): "coercivity fails for k<=16 / alpha_k>0 needs eta_k<1" is wrong. The 2x2 matrix [[cos,-eta sin],[-eta sin,sin]] is PD whenever tan(phi) < 1/eta^2, so alpha_k>0 for EVERY k>=1; it only degrades. Checked: alpha_16=0.184, alpha_5=0.070 (C=66.6), alpha_1=0.015 (C=604; ||grad v_ext|| coeff ~8.8e4). The lemma therefore covers all of J for any k0>=9; the "k0-8>=17" restriction in Theorem C can be dropped.
- Not verified: L0=45, L1=12.82, L1'=730 lifting constants (hand audit only, not re-derived here). a_c^>, s_c^> ~1e-12 is ESTIMATED (orbit not known beyond R). H_DtN assumed.
- OPEN, unchanged: delta_P (k=0 wake ~R^-1/2 against 1e4 constants) = D3 problem. Directive to all 15 workers (hand over computation only when absolutely sure, with referee APPROVED in MORNING_RUNS.md, that it closes the gap) re-confirmed.

## near-orbit-border — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
- NEAR_ORBIT_BORDER.md re-derived line by line. VERIFIED: E = A - (I-Q~)A(I-P') = AP' + Q~A(I-P'); Lemma 1 bound eps = eta_v/tau_p' + (eta_w/tau_A~)(1+1/tau_p') (uses <w~*,Ay> = <A*w~*,y> and ||I-P'|| <= 1+1/tau_p'); Lemma 2 N0 (s from w~*, x1' from R', c from l(x)=g; uniqueness ok; A0 v=0 used correctly); Theorem via Neumann on the full bordered block with sum/max product norms. Stated PHASE_BORDER2 §3 eta formula correctly identified as unproven/optimistic; the replacement N0/(1-N0 eps) is the one to use.
- A tiny random-matrix sanity script (l1/linf norms) never reached N0*eps<1, so it was inconclusive, not a counterexample. The acceptance rests on the hand check.
- CAVEATS: (i) (H1) with a rigorous R' in the exterior/ladder setting (certified tail + exact k=0 DtN row) is still OPEN; it is the same as (M1). (ii) Getting R' rigorously for (I-Q~)A on ker l' is about as hard as a verified bordered inverse. The lemma is useful mainly because it moves the approximate-orbit error into eps. (iii) No numbers. eta_v needs a re-converged orbit (old FD residual 52). (iv) Dual norms must be the exact duals of the scaled weights (H2).
- Directive re-confirmed to all 15 workers: hand over a computation only when you are absolutely sure, with the referee marking it APPROVED in MORNING_RUNS.md, that it closes the gap. Otherwise keep working mathematically.

## ff6-stokes-pressure — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
- Re-checked: §1 ‖∇p_m‖²=2πk|w_m|² (the r^{-k} harmonic, the norm 2πk); §3 duality constant: 4π|w|≤‖f‖√(2πN1) with N1=2/(k−2) (sympy, k=5 gives 2/3), so C_m=√(k/(2(k−2))) is correct. §4: the counterexample/nonexistence argument for |m|=1,2 is sound, and the Stokes-paradox obstruction is standard. So the homogeneous step in FFT_TAIL §2.1 is FALSE; this is a real correction.
- §6 closed forms confirmed by independent 1D mpmath quadrature: ‖W^{-2}‖=1.7181786, ‖W^{-3}‖=0.5842133 (both match the closed form to 1e-9). The bounds 1.7182 and 0.5843 are safe.
- §5 constants reproduced: k=1 gives (0.697, 1.060) and k=2 gives (1.281, 2.183). The combination ‖∇p_S‖≤1.29‖Av‖+2.19‖∇v‖ follows from per-mode ‖ω_m‖=‖∇v_m‖ plus Minkowski. CAVEAT: these are floats until the exponential-integral closed forms are written and outward-rounded. The duality identity was not tested on a field (low risk; the algebra checks out).
- No MORNING_RUNS entry was proposed, and none was needed. The standing rule for all agents stays in force: propose a computation only when absolutely sure it closes a gap, and only with referee APPROVAL.

## ff3-lemmaA-fix — ACCEPTED_WITH_CAVEATS
Referee (FFA2_LEMMA_A.md). I re-checked the numbers. K_Γ(ρ)=G(ρ)/(1+ρ) with k=12.5 reproduces 2.683/1.884/1.318/0.922/0.646 at ρ=25..400, and 8√3=13.86 and 8√6=19.60 are correct. The worker was right to reject the requested (1+R0)/(1+R) factor: the 1/(1+R) weight is already inside K_Γ(R), so that factor would count it twice. The correct coefficient is K_Γ(R0)+K_Γ(R) (=4.00 at R0=25, R=100).
- Middle zone of A0: the Tonelli exchange and the replacement of the ρ-dependent Gaussian by the ρ-free one (valid for ρ>|x|/2) are sound. The constant 4q/(q−1) holds.
- Ŵ ratio: [1/4,3] for Ŵ² gives a two-sided ratio of √6, and one-sided Ŵ(y)≥Ŵ(x)/2 holds everywhere, including at the wake edge. A3 needs only the one-sided bound, so this is fine.
- Caveats: (a) the outer layer cancels only under D-ext (open), and A1′ near r=R also needs D-ext. (b) There are no Re=50 values of a1, b1, d1 yet, so condition (i) a1/b1 ≤ ~94 and the actual bound size are unchecked. (c) The factor √2 between 8√3 (per component) and 8√6 (Frobenius) is asserted rather than displayed. It should be written out.
- MORNING_RUNS: no entries were proposed and none are needed. All 15 workers keep the standing rule: hand over a computation only when you are absolutely sure, with referee agreement, that the small computation closes the gap.

## m1-steady-oseen-fredholm — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File: M1_FREDHOLM.md. There were no PROPOSED runs to review.
Checked and verified:
- The symbol bound |ikΩ+ν|ξ|²+iξ1| ≥ min(|k|Ω/2, νk²Ω²/4) is correct.
- The (ν|k|Ω)^{-1/2} law is correct: ||∇G_k||_{L1} = (2π/(νa))∫K1(t)t dt with a = √(|k|Ω/ν), and ∫K1(t)t dt = π/2, checked with quad.
- K0 = ceil(4C*²||WUbar||²/(νΩ)) follows from the Neumann condition.
- The far-wake size 1.4/√(4πν·100) = 0.197 is correct as arithmetic. F_D ≈ 1.4 is consistent with Cd ≈ 1.4 at radius 1.
- §4(ii) is correct: in isotropic X, the term v2∂2w1 is scale-critical (Λ^{-3/2} vs Λ^{-3/2}), so M1(a) as stated is NOT proved by compact perturbation.
- §6 is correct: NK on an exact-DtN truncated problem needs no Fredholm lemma.
Caveats and errors:
(E1, real error in §5) The claim "K: X'→Y is compact" is FALSE as written. Y is the flux form with an isotropic weight W²|F|. The flux component F11 = 2w1v1 has W²|w1v1| ≤ (W|w1|)(W|v1|), and W|w1| does not tend to 0 along the wake (the §4 argument). So K is still not compact into flux-Y. The Y_log variant is worse, because W²log·|w1v1| is unbounded. The scaling argument shows that ∂1(w1v1) is subcritical, but an isotropic flux norm gives no credit for that. The fix needs an anisotropic Y as well: a weaker weight on F11, using that the Oseen part absorbs ∂1 data.
(E2) My kernel count indicates that O^{-1}: Y→X' genuinely loses a log in v2, not just possibly. The near-x wake-strip integral of ∂E_{2·} against W^{-2} data gives log r / r. So (a'1) needs the log-weighted pair, and E1 must be fixed consistently with it.
(C1) §2 is hand-waved in two places: the exterior boundary-layer correction ("finite-rank-like", uniform in k) and the compactness of v ↦ G_k*div(w⊗v). The compactness is plausible, because the Y→X slack W^{-1} decays, but it is not written out.
(C2) §6's estimate of 0.2 relative size inherits E1 and is not validated. C*, C_O and K0 are not computed.
Still valid: part (b), the ladder given (a), and "exact DtN makes M1 unnecessary for truncated-model existence". M1(a) and the exterior transfer remain OPEN.

## k0-oseen-flux — ACCEPTED_WITH_CAVEATS (referee; negative result; math only; no MORNING_RUNS entry, correctly)
- VERIFIED (algebra): the vorticity datum div F equals curl G with G = F^perp = (-F2, F1), since curl G = d1F1 + d2F2. So u_0 = E_0 * F^perp uses the undifferentiated Oseen tensor, not grad E_0 as wc_NORMS.md Lemma O0 assumed. In the wake E_0 ~ Phi ~ |z|^-1/2, so the velocity half of O0 loses a full power of W, not a log. Lemma O0 as stated in wc_NORMS.md is withdrawn. Lemma B's j=k=0 term (and so the W^1/W^2 norm pair for k=0) is broken.
- VERIFIED (numerics, a few seconds): C_b = 2.7806 is the sup over t of sqrt(t)·min(1, sqrt t)·(k0e+k1e)(t), which the referee reproduced. It is grid-based, not interval-certified.
- ESTIMATE ONLY: the non-decay counterexample, u_0(X,0) = O(1), is a heuristic with no rigorous lower bound. The vorticity half having no log in X is an outline; M_w ~ sqrt(k) log k is not proved. The Farwig anisotropic repair triple (b+g >= d, d > 1/2) is unchecked.
- No PROPOSED entries in MORNING_RUNS.md. This was correct: the gap is in the choice of norms, and no computation closes it.

## flux-residual — ACCEPTED_WITH_CAVEATS
Referee check of flr_RESID.md (worker proposed no MORNING_RUNS entry, so there was nothing to approve).
- VERIFIED: Y is a quotient norm, so F has to come from inverting div on the small g, not from the natural order-1 flux (this point is correct and important). Weight lemma: W^2/r = 1/r + a r + 1 + a with a = 1 - cos th. Checked by hand (2f(rho) >= 2+2a+a rho >= f(r) for r <= rho), and a grid check over th and 1 <= r <= rho <= 300 gives a max ratio of 1.993 <= 2. The ray inversion bound sup W^2|F_r| <= 2 N_ray follows. By reading omann.py (around l.185-189), the advection is centered advective products (U d om), not face-flux differences, so it is non-conservative. The viscous term telescopes. The compatibility obstruction M_k (body flux) is real, and sending it to infinity is correctly ruled out (W^2/r ~ 1+s upstream).
- NOT VERIFIED / ESTIMATES: the "18.6 vs 25" commutator sizes (indicator only, not re-run). The (0,0) tail term being O(R^-1/2), about 0.1 C at R=100, is a heuristic wake scaling. The claim that the near-body residual is O(1) is a guess.
- CAVEATS / ERRORS: (1) The 20pi angular constant is loosely derived (it reuses W^2 <= 15 on r <= 2, and the re-routing factor is stated rather than proved). It is fine as an upper bound, but needs a clean one-line proof. (2) Option (i), a Neumann body-flux datum in Y, changes the norm pair in wc_NORMS.md, so O1 and O0 must be re-proved; it is not a free choice. (3) Convection non-conservation only matters through the consistency error of the continuous interpolant; it does not break the construction. (4) The R^-1/2 tail term means an Oseen-about-e1 far field cannot give a small Y residual at R=100. This is a structural gap in the plan and has to be fixed before any orbit refinement is worth doing.
- No computation approved. Standing rule (repeated for all workers): hand over a computation only when you are absolutely sure, with the referee's APPROVED mark, that the small run closes a specific gap.

## ext-weighted-green — ACCEPTED_WITH_CAVEATS
Referee checked EWG_EXTERIOR.md by hand, plus one few-second quadrature.
- VERIFIED: the kernel substitution (L_k = -nu e^{k0x1}(Delta-kappa^2)), |K_j(kappa t)| <= K_j(Re kappa t), and delta_1 = 5.845e-3. Lemma W (g subadditive; the 1+|y+z| step). Circle lemma C1 (4pi sqrt R) and C2 (2pi, via the exterior Poisson kernel). The Bessel constants (e K1(1) = 1.64 < 1.88). C_chi = 20.05 G*, with G* = 1.63 for k=1, which gives 32.7. The Theorem V Poisson estimate: 2R(r+R)/(r-R)^2 <= 6R/r for r >= 3R, and the max of sqrt(2(1+r)) min(1,6R/r) is sqrt(2(1+6R)), which gives 3.45. V_3 recomputed with exact K0: 3804, 334, 111, 34.2, matching the table. These are double-precision numbers, not interval arithmetic.
- CAVEATS: (1) All constants are double precision and still need interval re-evaluation before they enter the NK proof. (2) The Calderón "row-defect" transfer assumes the defect is measured as a weighted sup-norm on the trace. The NK DtN rows are Fourier-truncated, so that defect norm still has to be defined and bounded (item 4). (3) The ∂_r v bound inherits the FFA Lemma A3 caveat. (4) The 6.54 Biot–Savart rearrangement constant was not re-derived. It is plausible, but not checked by the referee.
- OPEN, as the worker says: the k=0 volume term (Lemma O0, zero margin) and the k=0 velocity (Oseen-tensor route, where the near-circle remainder constant is not tracked).
- No MORNING_RUNS entries were proposed, and that is correct. Standing directive, repeated to all 15 workers: hand over a computation only when you are absolutely sure it closes a specific gap, and only once the referee has marked it APPROVED.

## cut-coupling-norms — ACCEPTED_WITH_CAVEATS (bookkeeping fixed; gap NOT closed)
Referee re-ran the delta0/delta1 formula (seconds). It reproduces the ccn_NORMS.md table exactly: delta0 = 940/45.7/8.93/2.11/0.559 and delta1 = 1.17e4/571/113/28.2/8.74 at K0 = 52/55/60/70/90 (a=1.381, G_s=3.10, Y0=19.57, Om=0.38249, nu=0.02).
- VERIFIED: cb_BETA's K0=40 delta0=0.40 is invalid, because mu = 40*Om - Y0 < 0 there, so there is no coercivity. This supersedes the "K0=40 arithmetic VERIFIED" line in coupled-beta, which checked only the arithmetic and not whether the operator is coercive. Also verified: the orthogonal-P numerical-range argument in the velocity formulation, the Young/eps structure of (1.4)-(1.5), and G >= |omega_wall| = 6.82 giving Y0 >= 24.0.
- Accepted: B = -[P,N]Q for a sharp cut, so the "commutator" in route (b) is no smaller than the coupling. The corrected product (S0 alpha1 + T0 alpha)(S0 delta1 + T0 delta0) is accepted. The smooth-cut parametrix condition theta = (1/W)[...] < 1 is plausible but only sketched: the 1/W gain needs a proof that the commutator of the smooth time-frequency cutoff with the multiplication is O(K/W). Treat it as [E] until that is written out.
- Index mismatch (resolved by the referee): the tail-numbers value "9.0 at k0=52" and the blockrec c_52=476 use different normalizations/formulas from ccn's delta0(52)=940. c_k and delta0 differ by a factor of about 2 because of a different eps choice. Before the numbers are used in a Schur check, the whole project must adopt ONE definition, ccn (1.4). Until then, cross-document numbers are not comparable.
- NOT verified: H_DtN accretivity; every number (FD grid sups of the K=3 orbit, |F|=52, Re_c data); T1; the velocity-to-X-norm conversion; alpha and alpha1 on a core of about 130 harmonics.
- MORNING_RUNS: the item added no entry, and the referee agrees, because no tiny run can close a gap that needs a certified core. DIRECTIVE relayed again to ALL 15 workers: hand over computation only when you are absolutely sure, with the referee's APPROVED mark in MORNING_RUNS.md, that a small computation closes a specific gap. Otherwise keep working the gap mathematically.

## exterior-kernels — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File: exk_EXTERIOR.md. Checked by the referee:
- W submultiplicative (W(y+z) <= W(y)W(z)): the proof is correct, since s is subadditive and 1+|y+z| <= (1+|y|)(1+|z|). This validly replaces the Lemma W shift.
- D3 tail for k>=1: W^2|w zeta| <= |w| ||v||_X and W^2|v omega_U| <= W|omega_U| ||v||_X. This gives ||Delta_R|| <= (C_U+C_om)(1+R)^{-1/2}, and the algebra checks. It is CONDITIONAL on the cited decay rates |w| <= C_U W^-1 and |omega_U| <= C_om W^-2 (Oseen-wake scaling is plausible, but no constants are computed) and on T_R using the exact flux-form DtN. The discrete far-field row error (D3-q2) is not covered.
- k=0 non-closure in (X_0,Y): the argument is correct and sharp in the wake. It is a structural obstruction.
- Boundary BS constants: I re-ran the root W* and kappa. Units A: W*=2.7525, kappa=2.2474, constant 0.8714. Units B: W*=3.8781, kappa=2.7422, constant 1.2974. theta=0.2588 (4/(pi theta)=4.92). All reproduced. Zero extension is valid when psi = d_n psi = 0 (wall constant gauged to 0). Still UNCHECKED: whether omann's FD wall rows enforce both conditions.
- Withdrawal of the exponential velocity kernel in Lemma O1: I accept the partial-fraction argument. W|u_k| has no explicit constant [E].
- The M_k table values are non-interval quadratures [E]; the formula is [P modulo Bessel integral representations].
No errors found. Open items: k=0 structural fix; numeric C_U and C_om; certificate for the discrete far-field row; FD wall-row check.

## alpha1-theory — ACCEPTED_WITH_CAVEATS
Referee check: I recomputed the exact g_k = sup_s s/sqrt((kOmega-s)_+^2 + nu^2 s^4) with nu=0.04 and Omega=0.38249 (radius-1 units). Results: k=1: 65.37, k=2: 32.70, k=3: 21.81, k=10: 6.61, k=40: 1.83. These match a1t_ALPHA.md. The asymptotic 1/(nu k Omega) holds for small k and understates g_k at k=40 (1.63 vs 1.83); the doc uses the exact values, so this does not matter. k=0 is unbounded because waves perpendicular to U give 1/(nu s). This is correct.
VERIFIED: the continuous per-k symbol decays like 1/k. So the FD per-k numbers (18–100, growing with k) cannot be the L2 grad-resolvent norm, and they must not enter any certificate. The requirement alpha_1 ~ 0.5–1 is incompatible with any block containing low k.
CAVEATS: (1) The Weyl-sequence lower bound is sketched, not written out. It is standard, but it assumes that "L2" means the velocity (div-free, Leray-projected) formulation. If the Schur bound is stated for psi-omega variables, the norm must be re-identified, since grad A^-1 on vorticity has a different symbol. (2) The weighted estimate ~20/k in alternative (A) is heuristic only. (3) The cause of the FD growth is not identified.
MORNING_RUNS: no entry was added, and none is needed; the obstruction is analytic. Directive to all workers restated: hand over computation only when absolutely sure, with referee agreement in MORNING_RUNS.md, that a small run closes a specific gap; otherwise keep working mathematically.
Consequence: the Schur route with a global alpha_1 is dead. Route B continues via (B), a directly inverted low block in the weighted Y/X pair plus a numerical-range bound on the tail, with (A) as the fallback for the middle range of k.

## orbit-phi-bandwidth-bound — ACCEPTED (logical reframing verified; quantitative question remains open)
Referee: the file is phibw_BOUND.md. No PROPOSED MORNING_RUNS entries were added and no processes were started.
- VERIFIED: the aliasing/metric-truncation bound 2T_p(Np/2-M-d)||u||_A + T_p(N_g)||u||_A is applied to xbar. xbar is a finite trig polynomial of phi-degree M by construction, and ||xbar||_A is a finite computed sum. Caveat (2) of metric-tail-bound ("M=48 assumed") is therefore dissolved as a logical gap.
- VERIFIED: the phi-tail of the true orbit is an NK output (bounded by r_NK), not an input. Truncation enters only through Y (computed) and the Z tail block (round-6 coercivity, M_*~20-30 < 48; that result is inherited, not re-proved here).
- Arithmetic re-checked: Np >= 348 (a=0.975, N*=123) and Np >= 220 (a=0.9, N*=59). The strip values (6δ)^{1/3} = 0.49/0.39 and e^{-23.5} ≈ 6e-11, 7e-9, e^{-12} ≈ 6e-6 are correct.
- ESTIMATE ONLY: the decay e^{-eta_* m}. The binding upstream strip gives about 6e-6 against the 5e-6 budget, so it is marginal. The a-priori Gevrey route fails, and the worker says so honestly. The FD orbits are under-resolved in angle, so no decay rate can be read from them; this is correctly reported.
- OPEN (unchanged): whether Y <= 5e-6 at M=48. Only a spectral xbar can certify it. Minor point: the "sign of the cubic ignored" step is heuristic, which is acceptable for an estimate.

## theta3-residual-scaling — ACCEPTED_WITH_CAVEATS
Referee re-checks (seconds): d_theta^2 = Theta^-2 d_phi^2 - a sin(phi) Theta^-3 d_phi re-derived; (P3)/(V3) and Theta^1 rows correct (Theta^1 nonlinearity is indeed metric-free); Theta^3 trig expansion correct, l1 = (1+a)^p; FFT re-evaluation of the N* table reproduces 49/55/59 and 102/113/123 exactly; (1-a)^-3 = 1e3/6.4e4, kappa = 6.9e3/4.9e5, (1+a)/(1-a) = 19/79, a^25/25! = 4.6e-27/3.4e-26 all confirmed. Affine-covariance argument (Y, Z invariant under constant row scaling with covariant evaluation) is correct and is the main useful result: NEVER split non-covariantly.
Caveats/errors: (1) Jacobi-Anger remainder quoted only for m=1; for theta-harmonic m the argument is z = m a, so the tail is (ma)^n/n! and N must scale with m (still tiny for moderate m, but not as stated). The intermediate inequality line in §1 is garbled. (2) The Theta^1-vs-Theta^3 "decision" compares an additive 1e-10 tail with a multiplicative 19/79 factor — heuristic, not a proved ordering of total NK bounds. At a=0.9 with the assumed M=48 > 24 the premise of the Theta^1 choice fails, so the decision is UNSUPPORTED at a=0.9 and only conditional at 0.975. (3) Variable a(xi) cross terms untreated. No MORNING_RUNS entries added; none to review.
Real gap exposed: a proved phi-bandwidth/analytic-tail bound for the orbit.

## dtn-accretivity-H1 — ACCEPTED_WITH_CAVEATS
Referee re-ran h1acc_check.py (<1 s): reproduces n=1,2,3 agreement (1e-10 rel), incl. exact U_inf flux cancellation, for potential Oseen modes with U=U_inf at r=R.
VERIFIED by referee (hand-checked): energy identity (*) B(v)=nu||grad w||^2_ext + 1/2 int((U-U_inf).e_r)|v|^2 for EXACT exterior Oseen DtN (sign conventions of viscous/pressure/convective boundary terms correct); trace inequality ||v||^2_{r=R} <= ||v||^2+2||v|| ||grad v|| (uses r>=1, v(1)=0); Young step giving Delta_H1 = d_R/2 + d_R^2/(4 eta nu), nu->(1-eta)nu. Space-time version OK (per-k exact-DtN terms each >=0; U(t) enters only through pointwise flux).
NOT verified: vortical (Bessel) modes numerically (proof only; acceptable). omann.py rows = exact DtN (lam_e scaling per block, theta truncation, FD defect) — OPEN. d_R enclosure — OPEN.
CAVEAT (referee estimate): worker's "d_R <~ 0.05" is optimistic. Oseen far-wake deficit ~ F/sqrt(4 pi nu x) with F=Cd*D/2~1.4, nu=0.04, x=100 gives ~0.2, so Delta_H1 ~ 0.1 + 12.5*0.04 ~ 0.6 (eta=1/2), shifting k0 by ~Delta/Om ~ 1.5-2 harmonics. Not fatal but must be carried honestly; optimize eta.
No MORNING_RUNS entries proposed; none to review.

## wake-decay-constants — ACCEPTED_WITH_CAVEATS (referee; negative result for the D3 tail; math only; no MORNING_RUNS entry, correctly)
- Re-checked (nu=0.04, radius 1, F=C_d D/2~1.4): C_U=F/sqrt(4 pi nu)=1.975, C_om=F e^{-1/2}/(nu sqrt(8pi))=4.234; at R=100, deficit 0.196 and W|omega| 0.421, so ||Delta_R||~0.62 [E]. That agrees with ASM_BOUT's 4.2/sqrt(x1). Delta_H1=d/2+d^2/(4 eta nu) gives 1.37 at eta=0.19 and 0.34 at eta->1, matching the report.
- Verdict on D3: linearising the far field about e1 is dead at any practical R, because eta_k=b_k*0.62>>1 and 1e-2 would need R~4e5. The obstruction is structural, since the wake saturates the weights. The far field must be linearised about e1 plus the Oseen wake (ASM_BOUT F1). The exk tail lemma's conditional is resolved as FALSE, not as closed.
- [P] parts accepted as stated but not re-derived line by line: (a) the Green-form bound for the frozen-e1 Oseen field holds only at distance >=1 from r=R, is ~20x lossy, and does not cover the nonlinear field; (b) the mode sums are unusable because of the e^{2 lambda R} amplification; (c) the negative comparison-barrier result; (d) the Delta_H1 formula.
- Caveats: C_d(Re=50)~1.4 is assumed, not certified. The k>=1 vortex-street contribution is unquantified. The eta case depends on where the tail lemma charges the (1-eta)nu loss, which is still unresolved.

## k0-exterior-structural-fix — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File: k0x_FIX.md. The referee re-derived these:
- Weight facts [P verified]:
  - W <= P = (1+r)^{1/2}(1+s) <= W^2.
  - P is submultiplicative.
  - |grad s| = sqrt(2s/r), so |grad log P| <= 3/2.
- Every row of Theorem 1 was checked:
  - w1 zeta0 gives C_U W^-1.
  - w2 zeta0 gives C_2(1+r)^-1/2, since W^2/((1+r)P) = (1+r)^-1/2.
  - The u0 omega_U rows give C_om(1+r)^-1/2 each.
  - The U_j and Omega_j rows give tau_j and sigma_j times W^-1.
- Every row of the Lemma B' table checks, including (1+s)^-1/2 for u_k omega_0. The bilinear constant is 1 and the Lipschitz constant is 2 [P].
- Y_0^new <= Y_0^old [P].
Conclusion: the tail of the k=0 operator norm now decays like (1+R)^-1/2. This is conditional on H1–H4. H2 (|w2| <= C_2/(1+r)) is cited and plausible, but not proved.

Caveats and errors found:
1. The fix does NOT close at R=100, even for b_0 = 1. With the accepted wake-decay-constants values C_U = 1.975 and C_om = 4.234, C_Sigma >= C_U + 2C_om = 10.44 > sqrt(101) = 10.05. The report's "closes iff b_0 C_Sigma < 10.05 at R=100" is correct algebra, but it omits that this condition already fails. Closure needs R >~ 108·b_0^2 (with C_2 and the orbit terms still to be added). This is the same practical R-budget problem that wake-decay-constants found; it is now polynomially decaying rather than O(1). The framework still treats the wake w as a tail perturbation.
2. The new k>=1 tail term tau_k(R) (from U_k zeta_0) decays only exponentially, with a small rate. With my rough estimate (St 0.12 based on diameter 2, so Omega ~ 0.38; c_1 = nu Omega^2 ~ 0.006) I get e^{-c_1 R} ~ 0.56 at R=100, which is not the report's 0.3. Both are [E]. So eta_1 >= b_1·O(0.5): compatibility with k>=1 is formal, not quantitative.
3. The b_0 inverse bound in the new pair is [open]. The u02 <- F1 channel has a log that makes b_0 possibly infinite on the full exterior, and the log-regress analysis is [E]. This is reported honestly.
Nothing was run and no MORNING_RUNS entry was proposed; that is correct, because no small run closes the b_0 gap.

## smooth-cut-commutator — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File scomm_LEMMA.md. Referee checks:
- Lemma C [P] verified line by line. N_m shifts k -> k+m. P_sigma is t-independent with norm 1. Then Parseval, Minkowski in l2_k, and the triangle inequality over m. This gives ||[N,psi]|| <= L(S_1||grad.|| + T_1||.||) in the ccn (1.4) Z-norm, and it holds for the infinite-bandwidth orbit. The geometric-decay bound S_1 <= 2U_1/(1-q)^2 is correct. Remark (c) is correct: at first order, no smooth cutoff beats Lip = 1/W.
- Parametrix supports re-derived: psi_P chi_P = chi_P, psi_T chi_T = chi_T, supp psi_P is |k| <= K0+2W-1, and supp psi_T is |k| >= K0+2-W. psi_P L P1 = psi_P A1 holds because psi_P vanishes for |k| > K1. The identity L R = I + E and the bound theta (P.1) are correct.
- The closed form for delta0 is correct: the derivative gives e^2 + 2be - b mu = 0. Re-ran it and got 8.93/2.11/0.559 and delta1 113/28.2/8.74. The illustration arithmetic W > 11.24 + 5.56 T_1 also checks.
Caveats:
(1) The theta bound gives a right inverse only. Invertibility still rests on Fredholm index 0 of L, which is [O] as flagged.
(2) The worker writes D0 = Q0 L Q0 with the full oscillating N inside the tail. It must be confirmed that the ccn (1.4) delta0 bound covers this whole operator, not only the tail diagonal. The Y0 = G + a sqrt(G_s/nu) term suggests it does, but the referee did not re-derive it.
(3) The H_1side condition Kt > 2N_x has no meaning for an infinite-bandwidth orbit. It must be restated with tail sums.
(4) Every number is [E] from the old FD orbit's grid sups. T_1 (wall gradients) is unknown and could dominate W.
(5) Only the Z = L2-velocity setting is covered. The psi-omega weighted norms (ASM) are still open.
Round-7 item 9 is superseded by (CLOSE). The theorem part is accepted, but the gap closes only once alpha, alpha1 and T_1 are certified.

## lipschitz-X-with-gradomega — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File lipx_Z2.md. Variant (a): sup W^2|grad omega_k| is added to X, together with u_k = grad^perp psi_k (sup W|.|) for all k.
Verified:
- Pointwise product: W^3|u.grad omega| <= (W|u|)(W^2|grad omega|).
- Omega term: a_k = 3 absorbs it, and it vanishes at k = 0.
- Absorption: 2C ab + alpha b + beta a <= 2C(a+alpha)(b+beta), valid since C >= 1/2.
- Weighted-l1 Young: C_h = 1 two-sided. One-sided C_h = 3 is sharp (e^{is} + e^{-is} gives 2 + 1 = 3).
- F_int is exactly quadratic, so Lip_int = 2 holds globally [P].
- Wake consistency at k = 0: W^2|grad omega_0| ~ x^{-1/2}, which is bounded. This holds only because u_0 is the perturbation and the free stream sits in the linear d1 term. That convention must hold in corb/omann.
- Arithmetic rechecked: 4/(pi·0.2588)/2 = 2.460; C_BS fallback 3.757; 7.51 / 22.5; Y0 < 1.67e-4; ||F||_Y < 1.1e-6.
- Rejection of (b) is consistent with the earlier Bernstein and k = 0 flux obstructions.
Not verified / open:
- ||A||_{Y->X} with the new rows W grad psi_k and W^2 grad omega_k. At k = 0 this needs a derivative gain from W^3 data (N5.7).
- The FD grid-to-continuum constant.
- L_Lambda (rigorous bound 5.95e3 vs estimated 2).
- L_ext Omega direction (C_sec global).
- L_mix (C_H, beta_N).
- The C_BS fallback is [C] only: the FD wall rows are unchecked.
- The norm convention (two-sided vs one-sided) is not yet fixed in ASM_NORM.
No mathematical errors found. There is still no rigorous Z2 number.

## wake-linearized-farfield — ACCEPTED_WITH_CAVEATS
Referee checks (arithmetic re-run): d(100)=C_U/sqrt(100)=0.1975; delta'(100)=d(C_U+C_om)/sqrt(101)=0.122 kappa2; a^2/x=0.039, a^2 x^-1/2=0.39; e^{-100/171}=0.557; old R for eta<1 at b=100: 100(0.62 b)^2=3.8e5; new R~12 b_k. All consistent.
Verified [P]: divergence-form tail bound ||Delta_R'||<=sup(|dU|+W|dom|) (exk sec 4 transplanted); circularity of perturbative inversion of T_R' (norm 0.62 again); drag-mismatch term |dF/F|*0.62 and bordering fix.
Not verified [E]: kappa2, kappa2' (identified with each other without justification), all delta' sizes; second-order asymptotics valid only in wake region x>>1 — sup over r>R also covers the lateral/upstream arc where the x^-1 expansion is not the relevant one (potential/Oseen-lateral corrections, formally O(R^-1), unquantified).
Caveat found: the k=0 pair W|dU|~0.39 kappa2 is LARGER than the k>=1 figure 0.12 kappa2 and decays only like R^-1/2; the headline "R~400-1200" applies to k>=1 only; k=0 would need R~100(0.39 b_0)^2. Not a math error in the file (it states it), but the summary verdict understates it.
No MORNING_RUNS entries added; none to review. Critical-path open item: certified inverse/DtN for T_R' (Oseen + wake drift + base-vorticity term), plus k=0 treatment.

## fd-rows-vs-exact — ACCEPTED_WITH_CAVEATS
Referee (wrow_ROWS.md). No MORNING_RUNS entries were proposed.
- VERIFIED by re-reading omann.py lines 153-175: the wall rows are psi_0 = 0 and Woods omega_0 + (1/2)e^{2h} omega_1 + 3 psi_1/h^2 = 0. d_n psi = 0 holds only to O(h^2), through Woods. The fix (subtract g(th)chi(r) and pay ||L[g chi]||_Y) is sound.
- VERIFIED by referee sympy: the lam_e scaling gives Lap phi = (lam^2 + 2 lam lam_e) phi = mu_of^2, with nu = 1/(2 lam). No rescaling is needed.
- PROVED and checked: the exact psi flux condition (R d_r + |m|) psi_{k,m} = R^{|m|} ∫ rho^{1-|m|} omega^ext_{k,m}. omann uses the Laplace DtN (right side 0) for k >= 1 and an Oseenlet model for k = 0. This is a MODEL defect, not an FD defect.
- ESTIMATES only, not rigorous:
  - the omega-row relative defect off the wake cone (0.80 at 31 deg, from a Weyl-calculus leading-order heuristic);
  - |S_k| ~ R/(k Om);
  - the k>=1 wake amplitude A_{k,m} at R, which has not been measured.
- Consequence (accepted): FD rows cannot be carried as an additive defect in Z0. The exact rows must be in DF_N, with FD kept only as a preconditioner. H1 accretivity is to be claimed only for the exact rows. Every FD number so far (b(R), resolvent sweeps, "k=1 outer psi 1.26e-3") refers to the omann closure, not the exact problem.
- Open: the section 6 Calderon-row sign conventions are not fixed, and there is no interval enclosure of the layer kernels.

## nu-loss-placement — ACCEPTED_WITH_CAVEATS (math only; no MORNING_RUNS entry, correctly)
- Referee re-ran the closed-form grid minimisation (<1 s): model A eta*=0.192, Delta=1.36, dY0=2.44, dk0=6.4; model B eta*=0.275, Delta=0.98, dY0=4.58, dk0=11.97. Baseline 2.62+1.18 sqrt(2.62/0.04)=12.17. All reproduce. Without the additive +Delta (Delta only under the sqrt): eta*=0.223, dk0=9.2.
- VERIFIED [P, structural]: Lemma 1' (wall-term-energy entry) spends viscosity only in the real-part gradient bound. That bound feeds U0||grad v|| in the imaginary part. So the (1-eta)nu loss and Delta_H1 both go under the sqrt of Y0. cuom_CONST §5's "eta->1 free" regime (dk0~0.9) and its additive-only formula (dk0~6.4) are both wrong for this lemma. The correction is accepted.
- CAVEATS: (1) The "+Delta outside the sqrt is conservative" claim is NOT proved. The Im part of the exact time-harmonic Oseen DtN form (ikOm != 0) is not bounded by Delta_H1 by anything in the directory. It may have a helpful sign (exterior kOm-mass) or may be O(1)-large. Until it is settled, dk0 lies in [9.2, 12] only if Im B has the helpful sign or is bounded by Delta; otherwise it is unbounded. (2) sigma0 was set to G0 and additive ½W0 to G0 (the model constants of l.80, not Lemma 1' sups). (3) d_R is not enclosed, and C_d~1.4 is assumed. (4) The wall-term/annulus caveats of Lemma 1' are inherited. (5) The sqrt linearisation is not optimised. A direct Young split in the imaginary part, U0||grad v|| <= ..., with eta chosen jointly, may recover a few tenths of a harmonic. That is minor.
- Net: carry k0 shift ~+12 (d_R=0.197) as the working estimate, pending the sign of Im B_DtN.

## far-field-R-budget — ACCEPTED_WITH_CAVEATS
Referee re-checked (seconds of arithmetic): Omega = pi*St = 0.3825 (St=0.1218 from orbit, D=2 radii); c_k closed form gives c_1=0.005845, c_2=0.02330, c_3=0.05213 (matches, ~nu k^2 Omega^2); C_2 = 0.3922 from F=1.4 (leading order only, F assumed); R_0=(b_0 C_Sigma)^2-1 = 116.4 at b_0=1, T->0; shear/damping crossover 4.234/c_1 = 724. All numbers reproduce.
Verified [P given constants]: c_k formula, eta_0 budget R_0 ~ 117 b_0^2, Theorem 1' algebra (eta bounds with C_U, C_2, C_om removed under H1', H4').
Not verified: the joint-R table (the orbit-normalised T_* ~ 5.3 comes from an under-resolved, numerically damped orbit, so it is [E] at best); the Eiter-Kyed r^-2 tau_1 term is [C]; C_d at Re=50 is not certified; H1'/H4' and b^w are fully open.
Caveat: the "cannot close about e1" verdict is robust only because C_Sigma >= 10.8 forces R >= 117 b_0^2 AND the frozen-e1 decay rate is invalid for x<724. Both are sound comparisons, not proofs of impossibility. No MORNING_RUNS entries were added, so there was nothing to review.
Consequence: Route B's far field must use the e1+wake linearisation (Theorem 1'). The critical-path gap is now b^w plus the true decay rate of the k=1 street.

## k0-ls-dipole-oseen — ACCEPTED_WITH_CAVEATS (negative result)
Referee checks: re-derived O_22 = d1^2 Delta^{-1} Gamma = nu d1 Gamma + d1 E (from d1 Gamma - nu Delta Gamma = delta) [P]. Re-checked the counterexample's Y_0 bound (on Q, s <= ~1/2 and P|F1| <= 2 sqrt3) and the scaling (area X * kernel X^{-1/2} * data X^{-1/2} = O(1), weight sqrt X). Re-ran the c0 quadrature: 0.2131775 (the report says 0.2132). The integrand is positive, so c0 > 0.
Verified: in the whole-plane Oseen model the k0x pair has b_0 = infinity, with a local sqrt(X) loss. The earlier "dipole-log" diagnosis in k0x_FIX §5 was wrong. M_2 is undefined on Y_0, and no rank-one Lyapunov-Schmidt step can repair this, so option (a) is dead. The extended NK system needs no extra unknown. Lemma B' row constants of 1 and Lipschitz constant 2 are unchanged [P].
Not verified: the transfer to the exterior T_R [E]. For option (b), the pair with delta = 1/8 and its sharpness hold only inside a hand kernel-count model [E]. The dual certificate (six constraints, weight 1/4 each) is sound arithmetic within that model. b_0 in the (b) pair is still open (it needs Farwig's anisotropic constants).
Practical verdict: option (b) needs R > ~1.4e8 b_0^8, so it is useless. This confirms that the far field must be linearised about e1 + wake. No MORNING_RUNS entries were added.

## tail-D0-full-N — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File: tD0_TAIL.md. Re-derived Steps 0-4 by hand.
VERIFIED [P, conditional]: two-test-function argument (v and S v = v+ - v-) is correct. Within-side couplings (any m) are
bounded by pointwise sups a, G of the full vbar; only the cross terms <Q+ N Q- v-, v+> need m >= 2Kt and are bounded by
sigma, tau (Parseval+Minkowski); the collect step (2.2) via Cauchy-Schwarz in R^2 and ||grad v||^2 = sum of sides is right;
Young closing identical to ccn (1.4); monotonicity in (b, mu) correct; adjoint with -S v is right. H_1side "Kt > 2N_x" is
indeed replaceable by N_x < 2Kt (finite band) or by a' = a+sigma, G' = G+tau (infinite band). Kt*Om vs (Kt-1)Om remark correct.
GAP FOUND (not addressed by worker, also latent in ccn (1.4)): Step 2(a) asserts Im<-nu Lap v+, v+> = 0. With the outer
boundary at r = R carrying the (Oseen) DtN condition, integration by parts leaves the viscous boundary form
-nu int_{r=R} d_r v . conj v, whose IMAGINARY part is generally nonzero (the DtN symbol is complex and depends on k).
H_DtN as stated in ccn line 14 only controls Re b >= 0. So Theorem T needs an extra hypothesis
H_DtN-Im: sign(k) * Im b_k(v_k) >= -c_b ||v_k||^2 (or a bound by eps||grad v_k||^2 + C||v_k||^2) for |k| >= Kt,
and c_b must be added to Y0'. Same for L*. Pressure boundary terms likewise need to be in b. Until settled, Theorem T is
[P given H_DtN + H_DtN-Im]. Everything else stands; numbers remain [E].
Section 4 [P] line (sigma <= C_inf r*_tail) is fine only if the X-norm dominates sum_m U_m (Wiener-type); accepted as stated.

## T1-wall-gradient-bound — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
File t1w_BOUND.md. Verified: polar identity grad u = [[-a,b],[b,a]] + omega e_th(x)e_r (checked d_r u_r=-a, d_r u_th=omega+b), sqrt(a^2+b^2)=|d_th u^cart|/r, wall equality |grad u|=|omega| (consistent with wall-term-vorticity), (W2) commutator, geometric tail formula (numerically rechecked), M_3 tail (j=2 diverges, correct), l1-weighted-in-time structural requirement, interior GT-split bound.
ERROR (fixable): the claim "(W1) applies to each complex harmonic with op norm on C^2" is false. For complex a,b the symmetric trace-free block has ||A||_op^2 = |a|^2+|b|^2+2|Im(conj(a) b)|, up to 2(|a|^2+|b|^2); example a=1,b=i gives ||A||=2 vs sqrt2 (checked). Correct per-harmonic statement: G_m <= Om_m + sqrt2*Th_m (or apply (W1) separately to Re/Im = cos/sin parts). All T_1 bounds (G),(T1),Tail must carry this sqrt2 on the Th term.
Open: no certified numbers; Th_m (new norm) and q/M_3 not certified; cutoff constant near r=R unwritten; T_1~2-5 is a guess only.

## k0-grad-inverse-N57 — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
- Verified by hand [P]: the gradient identity for Phi=(1/2pi)e^{k x1}K0(k|z|): |K0 e1 - K1 zhat|^2 = (K1-K0)^2 + 2K0K1(1-cos phi), with 1-cos phi = s/|z|. The angular integrals (I0, Dawson) are correct. Leading asymptotics re-derived: the sqrt(2(1-cos)) term gives (k/2pi)sqrt(pi/2t)*(2/t) per unit r dr, so Lambda(T) ~ 2 sqrt(2/pi) sqrt(T). With T=rho/(2nu) this is 1.128 sqrt(rho/nu), which matches the file. So the derivative gain is nu^{-1/2}, not nu^{-1}. This settles the kernel part of N5.7.
- Near and far constants (29/74.7, 4/10.3, 2.5e4, 352, 9.96e4) are [P*]: they rest on uncertified float quadratures. I did not re-run them. They are finite but useless for NK (||A|| ≈ 150 or worse).
- Obstruction: the argument is sound, but it is an obstruction only to a pure-kernel Neumann series, not to the k=0 inverse itself. It is the same conclusion as k0f_LEMMA §5. The k=0 rows of lipx_Z2 §6 therefore still need the certified FD block on r<R0.
- Not verified or open: the sharp log R far-field bound (~20-50) [E]; the tau_R row; the wall-gradient constant C* [E]; the sqrt R growth of the psi row (a real wake-deficit effect, which puts the choice of weight on psi_0 in question).

## norm-convention-fix — ACCEPTED_WITH_CAVEATS (referee; nconv_NORM.md; no MORNING_RUNS entry, correctly)
- Checked by hand [P]: two-sided weighted Young with C_h=1. It holds because rho^{|k|} <= rho^{|j|}rho^{|l|} for j+l=k, and the Y weight carries no (1+|k|). The pointwise bound W^3|u_j.grad w_l| <= n_j n_l and D2F <= 2F_hF_g + a F_g + b F_h hold, so Lip_int=2. The p(r) = Y0-(1-Z0)r+(Z2/2)r^2 convention matches Z2 = Lip(DF). The k=1 weight m_1*rho*2 = 4rho gives C_phi/(4rho). The cell factor (1+h)(1+2h) follows because r and r-x1 are 1- and 2-Lipschitz. The mu_X/mu_Y certificate weights are consistent.
- Re-ran the cheap data check: max|psi_0| on the wall is 6.25e-37, and on the outer ring max psi_0 = 95.95. Border values D=1.5195, Om=0.38249, Re=50. The claim that the code's psi_0 is the TOTAL stream function is confirmed. The premise of NIGHT_LOG line 523 is false as coded. The affine shift psi~_0 = psi_0 - r sin(theta) is exact, and Y0, Z0, ||A|| and D2F are invariant under it.
- Caveats: (i) the doc lists edits to ASM_YNORM, ASM_NORM and lipx_Z2 but does not make them, so those docs stay inconsistent until they are patched. (ii) sup W^|u~_0| < inf is only an estimate from Oseen asymptotics and has not been checked on x_bar. (iii) Realified certificates lose up to sqrt2 through |z| <= |Re|+|Im|. This is valid but not optimal. (iv) The square Re-fixed system with a single phase row is still only a specification.
- Still open: l1, m1, m2, L_ext, L_mix, ||A|| including the gradient rows, C_phi on x_bar.

## wake-k0-and-kappa2 — ACCEPTED_WITH_CAVEATS
Deliverable: wk0_K0.md. Referee checks, which I re-ran with sympy in a few seconds:
- **f2 solves the equation [verified].** f2 = ½e^{-2η²} + (√π/2) η erf(η) e^{-η²} satisfies f2''+2ηf2'+4f2 = 2e^{-2η²}. The residual simplifies to exactly 0.
- **Momentum check [verified].** ∫f2 = √(π/2) = ∫f1², with f1 = e^{-η²}.
- **kappa2 = 1/2 [verified on a grid].** The maximum is 0.5 at η=0; I checked a grid of 4e4 points. A one-line monotonicity proof is still needed before this is [P].
- **Sign correction to wkl_FARFIELD.md [accepted].** The corrected sign is the one that conserves momentum, which is consistent with the check above.

Not verified, all [E] or formal:
- the third-order log resonance and β=0.0361;
- the k=0 remainder ≈(0.556 ln R + 0.99|Δx0|)/R;
- C=-0.977 for φ2;
- the dipole d and the arc bound 0.014(|d|+1.2);
- the Reynolds-stress mean correction ≈5e-3;
- b_0·δ_0 ≈ 0.7–1.3 at R=100. This is marginal, not a pass.

The whole wake expansion is formal asymptotics, not an enclosure. No MORNING_RUNS entry was added by this item.
Still blocking Route B: the certified Oseen+wake-drift inverse (wkl open item 1), and b_0 at Re=50.

## wake-exterior-inverse — ACCEPTED_WITH_CAVEATS (no certificate; [E] only for b_k')
Referee checks (wxi_INVERSE.md, wxi_model.py):
- Constants re-derived by hand: a=1.975, beta=a/(2 sqrt nu)=4.94, c R=0.585 k^2 (R/100), 1/(nu k Omega)=65.4/k, ||phi0||_w=(2 sqrt pi)^{1/2}=1.883, 2.5 beta/(1+cR)=7.8. All correct. The Hermite facts (L phi_n=-(n/2)phi_n, <phi_n>=0 for n>=1, B_0^2=0) are correct.
- Re-ran wxi_model.py (R=400, k=1): output 0.240/0.229/0.240/0.234, maxS 0.98, matching the table. The R=400,k=1 row coinciding exactly with R=100,k=2 is not a bug: the model depends on (cR, kt(R), gamma(R)) only, and all three coincide under k->2k, R->R/4... (kOm sqrt(nu x) and kOm a sqrt x are both invariant). Galerkin matrices (P0, B via weighted basis Pw=E*w) were checked and are consistent.
- The drift is correctly identified as skew in L^2(e^{eta^2/4}) and as NOT perturbative in exk's X_k->Y norm (~13/k). This corrects the item's premise and is a useful negative result.
Caveats (all [open]):
- The +6% (b_k'<=1.06 b_k) is a ratio of tau-time model norms. There is no proved link from that norm to exk's sup-W^2 X_k->Y norm (two-region transfer needed).
- The O(d) remainders are uncertified. The harmonic coupling via omega_app,j (~0.56 at R=100) is unanalysed, and could change the conclusion. The near-lateral region x~R is outside the ansatz. k=0 is not covered.
- The NK closure R > 12.9 kappa2 b_k is [E], and it inherits the wkl delta'(R) estimate. At R=100 it does NOT close. The [P] labels in the doc are correct only "for the boundary-layer model".
MORNING_RUNS: none proposed; none to review.

## wake-amp-at-R — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
Deliverable wamp_BOUND.md. Re-checked: delta_k = 0.005845/0.02330/0.05212, |mu_k-lam| = 0.3824/0.7639/1.1439, Lemma-1 prefactor 4.853/1.590/0.958 (k=1,2,3) — reproduced. Grid trace maxima of |omega_k| at r=18.6/38.7/80.3/100 reproduced exactly from the .npy (k=1: 0.177/5.36e-2/2.66e-5/1.64e-6).
Verified math: Lemma 1 (one integration by parts, |f'|<=|nu_m|/R valid incl. m=0; |mu-lam c| >= |mu-lam| since Re(mu-lam c) grows as c decreases and stays >0); Lemma 2(a) (cos t <= 1-2t^2/pi^2 on [0,pi], gives sqrt(pi/8x) e^x); 2(b); 0.6267/sqrt(1250)=0.01773.
Errors/caveats: (i) Lemma 2(d) drops the factor (|mu|/Re mu)^{1/2} from comparing K_n(Re mu rho) with |K_n(mu R)| (<=1.0005, 1.0019, 1.0041 for k=1..3) — must be inserted; harmless numerically. Olver constant cited from DLMF 10.40(iii) not re-derived here. (ii) Lemma 2(e) is useless on grid data (e^{beta(1-c)} weight) — worker says so honestly; E has no computable bound yet. (iii) "Grid artefact" diagnosis (2000x drop vs Oseen ~0.55x, ~2 pts/wavelength at R) is strong evidence, not proof; A_1(R)~5e-2, S_1/R~2.7e-3 and "O(1) exact-row residual" are ESTIMATES. Consequence stands: S_k must be in DF_N (Z level), and the old 64x32 orbit's far k>=1 wake is not trustworthy; a Y bound on it with exact rows is expected to fail.

## exact-far-rows-spec — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
Deliverable xrow_SPEC.md (+ xrow_check.py). Re-ran xrow_check.py (seconds): omega row S_k q = (K_k - I/2) omega matches to 1.7e-13 (Oseenlet at origin) and 9.2e-12 (offset source); the +I/2 sign gives O(1) error, so sign/branch (mu_k = sqrt(lam^2+2i lam k Om), Re mu_k >= lam) is confirmed at one parameter point. Wronskian 1e-15; Bessel bounds hold at n=0,1,5,20 (n=20 K-bound ratio 0.79, not tight). Scipy printed a quad non-convergence warning; the results still agree, but this is a floating-point check, not an enclosure.
Math checked: injectivity of S_k (I_nK_n has no zeros for Re z>0, real order): OK. Moment identity (P*) from harmonic test functions zeta_n: derivation is consistent (L* zeta_n = -n zeta_{n+1} - lam_e zeta_n). k=0 closed form for |m|>=2: OK. Backward recursion remainder: prod_j j/(kOmR) * |Mt_N|, where |Mt_N| <= 2piR^2/(N-2) sup|omega^ext|: OK. Energy identity (§4): the structure is correct. Caveats: (i) "glued psi is C^3" is loosely argued; it should be stated as H^3_loc through elliptic transmission regularity. (ii) The k=0 pressure single-valuedness uses the O(rho^{-1/2}) wake decay, which is cited and not proved here. (iii) Kress/Olver error constants and the strip parameters (sigma, M) are estimated, not enclosed. So the quadrature route is not yet interval-ready.
Open (as the worker stated): the k=0 |m|<=1 psi rows (conditional convergence, needs D-asymptotics with a rigorous tail); the k=1 |m|>~10 psi rows (the recursion bound is too weak); an implementation of an interval-enclosed kernel quadrature.

## dtn-imag-part — ACCEPTED_WITH_CAVEATS (referee; dim_IMAG.md; math only; no MORNING_RUNS entry, correctly)
- Verified [P] (by hand): testing the exterior Oseen problem with conj(w) gives B_k = ikOm||w||_E^2 + nu||grad w||_E^2 + int_E (d_1 w).conj(w). The real part reproduces identity (*) of dtn-accretivity-H1. Im B_k = kOm||w||_E^2 + J_k with |J_k| <= ||d_1 w|| ||w|| <= ||grad w||_E ||w||_E. Absorbing into Lemma 1' on the extended field u = v (on A) or w (on E) is correct: the mass term goes to the LHS, and J_k merges into U0 X Gd by joint Cauchy-Schwarz, since U0 = 1.18 >= 1. The real-part trace step only uses annulus norms, which are bounded by X and Gd. No additive Delta appears in Im.
- w is in H^1(E) for k != 0: the Oseen symbol nu|xi|^2 + i(xi_1 + kOm) has no zero, so the kernel decays exponentially. The harmonic pressure/potential part is fine because v has zero net flux through r=R (div v = 0, v = 0 on r=1), so grad phi = O(r^-2), which is L^2. Worker did not state the zero-flux point; it holds.
- Numbers re-run (closed form, <1 s): eta* = 0.2225, Delta = 1.1885, Y0 = 15.678, baseline 12.170, k0 shift 9.17, Y0/Om = 40.99. These match. Numbers are [E]: d_R is not enclosed, the constants are model/grid values, sigma0 = G0 and 1/2 W0 -> G0 are substitutions.
- Not verified / open: that omann.py DtN rows equal the exact DtN (the result is for exact DtN only); the traction-coupling interface identity is assumed from Lemma 1' structure; the joint Young split is not optimised.
- Net: the nu-loss-placement working estimate of +12 is replaced by +9.2 harmonics (conditional on the above).

## wake-floquet-rate — ACCEPTED_WITH_CAVEATS (referee; wfr_RATE.md; negative result; math only; no MORNING_RUNS entry, correctly)
- Re-checked the arithmetic in closed form (<1 s): nu*Om^2 = 0.005852 (matches c_1 = 0.005845 to leading order); c_1/U_min^3 = 0.01131/0.00840/0.00709 at x = 100/300/1000; alpha*delta = 0.153 sqrt(x) = 1.53 to 4.84; Re_w = 0.4 C_U/nu = 19.75; the rate turns positive at x = 2.117/c_1 = 362; both table columns match to the digits given.
- Verified [P, frozen parallel model]: the spatial branch gives Im alpha = nu Om^2/U^3 + O(nu^2) >= c_1 for 0 < U <= 1, and the shear-built transverse wavenumber adds nu l^2 >= 0. This is a local model statement only, not a bound on the operator.
- Downgraded: the "[P, conditional]" Gronwall bound in x. (a) The time-periodic Oseen problem is elliptic in x, so marching an energy inequality downstream is not a well-posed argument. Upstream and diffusive feedback is ignored. It is heuristic [E], not [P] given H. (b) |sym grad U| <= |omega_U|/2 is exact only for a parallel shear U(y). The d_x U and V terms, O(x^{-3/2}), are dropped. The numbers are useless for closure either way (peak 119 at R=300), so the conclusion does not change.
- Stays [E]: that 2D Gaussian-wake instability bands lie at alpha*delta <~ 1 for Re_w ~ 20. This comes from literature and memory, not cited or certified. The sqrt(R/33) prefactor and T(33) = 5.3 are carried over from frb unchanged, and both are [E].
- Net: no rigorous tau_1/sigma_1 decay for R in [100,1000]. On the estimate, T drops below 1 only for R >~ 600, which agrees with frb. Route B closure via the k=1 wake tail below R ~ 600 is not supported.

## dR-enclosure — ACCEPTED_WITH_CAVEATS (referee)
File: dre_DR.md. Re-checked: Oseen deficit 1.4/sqrt(4*pi*0.04*100)=0.1975, wake half-angle 4/100=0.04, 1/sqrt(101)=0.0995, FD grid term (pi/32)*16=1.57 A_s (all OK). Oseen normalisation consistent (diameter 2, Re=U d/nu=50 so F = C_d).
Verified [P]: splitting d_R <= d_R^app + sup_{r=R}|w| (1-Lipschitz, monotone (.)_+); first-order Lipschitz/grid continuum bound (2) with Higham rounding term; FD orbit unusable for d_R^app (sawtooth + pre-Lam 52.2 residual).
ERROR (minor, fixable): Sec.3(a) claims evaluation in phi "avoids any tail". With theta = phi - a sin phi, u_r = R^{-1} d_theta psi = R^{-1} d_phi psi / (1 - a cos phi), so f is NOT a finite phi-trig polynomial and the b_{k,n} don't exist as stated. Fix: enclose g = d_phi psi (a finite trig polynomial) with bound (2), and multiply by the interval enclosure of 1/(1-a cos phi) in [1/(1+a),1/(1-a)]; the Lipschitz constant of f needs the product rule (L_g*max|1/J| + max|g|*a/(1-a)^2). Harmless if the orbit uses a = 0 at r=R.
Conditional [P|c]: error term r*/sqrt(1+R) needs (H-X) (l^1 in k, pointwise weight >= sqrt(1+R) on the whole circle incl. wake ray). Current H^1 tail norm does not give it: this is a real gap in the NK norm design, correctly flagged.
[E] only: d_R ~ 0.197 (band 0.15-0.30), eta* 0.275, k0 shift +12 +- 8 (model B table not independently re-derived by referee). Sec.7 (integrated deficit ~ F, effective d ~ 0.002) is an idea, unproved. No MORNING_RUNS entry (correct).

## bw-exterior-inverse — ACCEPTED_WITH_CAVEATS
Referee checks (bwi_BOUND.md): re-derived X_k = 2 C_om/c_k -> 1448.8 / 363.4 / 162.5 (matches); R > 4(C_U+C_om)^2 b0^2 = 154.2 b0^2 (matches). The block-inverse bound ||S^{-1}|| <= a/(1-a beta delta gamma) and b^w <= s + s beta delta + delta gamma s + delta + delta gamma s beta delta is the correct triangle-inequality bound on the 2x2 block inverse [P]. The Volterra integral bound ∫_X^x (C/y)e^{-c(x-y)}dy <= C/(cX) is correct.
Caveats: (1) the tail estimate is [P] only for a parabolic/causal MODEL; the real Oseen resolvent has an upstream elliptic part and the nonlocal Biot-Savart u, and the weight ratio W(x)/W(y) was not tracked; the "kernel lemma" is open. (2) c_k, C_U, C_om are [E]. (3) b^w itself stays [open]; the verified near-wake certificate out to x1~1450 (≈46-radius strip, ~10^3 streamwise pts/harmonic) is a large computation, not a morning run. No MORNING_RUNS entries were added; none needed.
Net: a correct reduction plus an honest statement of which gaps remain open. X* ≈ 1.45e3 is [E] and it confirms that the k=1 street is the binding constraint.

## dtn-imag-part (rerun, dIm_DTN.md) — ACCEPTED_WITH_CAVEATS (referee; math only; no MORNING_RUNS entry, correctly)
- Verified [P] by hand: testing the exterior time-harmonic Oseen problem (base U e1) with conj w gives b_k = ikOm||w||_E^2 + nu||grad w||_E^2 + iU Im int_E d1 w.conj w, with no dependence on the angular mode n. The Im bound sign(k) Im b_k >= |k|Om||w||^2 - U||grad w|| ||w|| is correct. The adjoint has the sign flip (reversed stream and time), so the S-test uses -S. The H^1(E) decay sketch is OK: Re kap > 1/(2nu) makes e^{x/2nu}K_n(kap r) decay exponentially; zero flux gives no log term; ikOm Gam = 0 gives no swirl; the potential part is O(r^-2). This agrees with the earlier dim_IMAG.md entry (line ~646).
- ERROR (in Sec. 2, "c_b = 0, Y0' = Y0"): the worker's b_k uses (1/2) int U cos(th)|v|^2. The interior integration by parts produces (1/2) int_{r=R} vbar(R,th,t).n |v|^2 with the ACTUAL orbit at r=R. That flow is not U e1: the wake deficit d_R ~ 0.2 [E], and it is time-periodic, so it couples harmonics. Equivalently, the glued base flow (vbar inside, U e1 outside) has a normal jump across r=R, so it is not divergence-free distributionally. The gluing is therefore NOT exact. A residual surface term remains, (1/2) int_{r=R} (vbar_r - U cos th)|v|^2, which enters Re and is bounded through a trace inequality. This is exactly the additive Delta (about 1.19 [E]) in the accepted dim_IMAG result. So Y0' = Y0 + Delta-type y_b (and delta0' changes accordingly), not Y0' = Y0. The Im part is unaffected by this term, because the term is real for the diagonal harmonic. Its off-diagonal (time-harmonic) pieces, however, enter the cross-harmonic Step 2(b) bound; they are not zero as Sec. 2 claims ("exterior base flow is steady" ignores the jump at r=R).
- Also still [O], as the worker stated: exact DtN versus the omann.py rows (row error e_k) and a pinned reference for the exterior regularity lemma.
- Net: the Im half is confirmed (good sign, c_b = 0 in Im). The claim that nothing is added to Y0 is WRONG. Use the dim_IMAG.md bookkeeping (Delta from the trace of vbar - U e1 at r=R).

## k0-wake-linearised-pair — ACCEPTED_WITH_CAVEATS (referee; k0wl_LEMMA.md; math only; no MORNING_RUNS entry, correctly)
- Re-checked [P] slice kernel sups: sup_x2 |d1E| = 1/(2π|x1|) at x2=0; sup_x2 |d2E| = 1/(4π|x1|) at |x2|=|x1|. Correct.
- C_3: the large-x1 expansion gives (1+x1)^{-3/2} sqrt(2x1) ∫(1+t^2)^{-3/2} = 2√2/x1, so the asymptotic value is [P]. A referee quadrature over x1 in ±[1e-2,1e6] puts the maximum at the largest x1 sampled (2.8285, with a quadrature warning). So "sup = 2√2" is still [E]. It may be approached from above; an analytic monotonicity bound is needed before C_B = 2.83 is used.
- Wake-rectangle bound 1/(2π e m') + 1/(2π) = 0.628 at m=1/8 was re-evaluated and is correct. Box-counterexample ratio (c0/2) X^{-(1/2-3m)} -> 0 is [P-model].
- NOT verified: b_0^{wl} being finite (near-field, lateral pieces and ∇Γ slice L^1 constants are [E]); κ2, κ2' are not enclosed; b^w is [open]. The potential-channel loop gain of about 44 means the Volterra route fails as stated. The about-e1 tail is 5.5 at R=100 and does not close.
- Net: this is a useful negative/structural result. The pair family is capped at m<1/6. The critical gap is now the heat–potential block resolvent (the dipole cancellation in u02). No errors found in the stated arithmetic.

## T1-sqrt2-and-cutoff — ACCEPTED_WITH_CAVEATS (referee; t1c_BOUND.md; math only; no MORNING_RUNS entry, correctly)
Checked by hand:
- Sec. 1 sqrt2 bound: A*A for A=[[-a,b],[b,a]] has eigenvalues |a|^2+|b|^2 +- 2|Im(conj(a)b)|, so ||A|| <= sqrt2 sqrt(|a|^2+|b|^2), with equality at (1,i). Correct. (W1r) is correct by the triangle inequality.
- Quintic cutoff: ||eta'|| = 30/16 = 15/8 and int|eta''| = 15/4 are correct. The scaling gives int|chi'|dr = 1 and int|chi''|dr = 15/(4h). The E2 algebra is correct: (d,h) = (R/4,R/4) gives 8R G^T + 72U^T, and (R/8,R/8) gives 9R G^T + 153U^T. The zero extension is H^2 with no layer potentials (phi = d_r phi = 0 at the wall, and chi, chi' = 0 at b), so full-plane Biot-Savart is exact. E1 = sqrt(2||F||_inf||F||_1/pi) is correct.
- 3e complex GT bound: |grad N| <= M rho, ||D^2 N|| <= L rho + |omega|/2, and ||D^2 h|| <= sqrt2 (2/rho)(V + M rho). Together these give (1/2 + 2sqrt2)M + 2sqrt(2sqrt2 VL). Correct.
- The (T1') and tail formulas follow correctly.
Caveats (not errors):
(a) The inner bound is probably useless at R=100. E2 carries 8R G^T = 800 G^T, and E1 carries the L1 norm of d_th omega_m over the whole wake out to r = b = R. That norm grows with R in the Re=50 wake. Neither term has been checked against any orbit data.
(b) The outer bound needs M, L, V certified out to R + rho*. That requires the H_DtN exterior extension, which is still [O].
(c) The W >= 39/43 numbers are [E]. They use scomm's fixed coefficients, but those coefficients themselves depend on W.
Net: a correct [P] framework. T_1 is still unquantified until the norms N1-N6 are certified.

## k0-psi-weight-decision — ACCEPTED_WITH_CAVEATS (referee; kpw_DECISION.md; math only; no MORNING_RUNS entry, correctly)
- Re-checked (scipy quad, float): L_R(100)=∫|y2|W^-3 = 54.23 and I2(100)=72.50, I2(1e4)=871.2. Both reproduce. The angular closed form 2pi/((1+r)sqrt(1+2r)) is correct.
- Error (minor): the asymptotic is I2 ~ 2pi·sqrt(2R), not pi·sqrt(2R). The value at 1e4 (871 vs 888) confirms this.
- Error (sign): for g = curl f, ∫y2 g = +∫f1 plus a wall term, not −∫f1. This does not matter for the bounds.
- §3, (a) rejected: [P] accepted for the product-norm bound. The mixed k0×l columns give max(2, 1+1/mu) rather than 2/mu, but the conclusion is unchanged.
- MAIN CAVEAT: the report says (b) "removes sqrt R from ||A||", which is misleading. The crude Lip_ell <= 2·I2 ~ 4pi·sqrt(2R) is itself a sqrt R quantity, and the unmerged r=R boundary term is ~pi R, which is worse. So (b) is so far R-uniform only under [E]/[M]: the wake-anisotropic weight and the boundary merge. The accepted content is the bookkeeping: the growth is isolated in a single scalar functional, and the Q-border identification means no new unknown. That is [P, structural].
- Not verified: ||A_perp|| having no sqrt R [E]; ||Psi_D||_X [M]; the r=R term [M]. The "Z2 ~30x, Y0 ~6e-6" figures are indicative only [E].

## norm-consolidate — ACCEPTED_WITH_CAVEATS
Referee check of nspec_ROUTEB.md (124 lines). No MORNING_RUNS entries were added and nothing was run.
Checked by hand:
- The Ŵ³ values on r=R=100 (101^{1.5}=1015, 202^{1.5}=2871, ratio 2^{1.5}) are recomputed and correct. The wall bound Ŵ(1,θ)∈[√2,2] is correct.
- C_h=1: Ŵ|u_j|≤n_j and Ŵ²|∇ω_l|≤n_l give Ŵ³|u_j·∇ω_l|≤n_j n_l. With ρ^{|k|}≤ρ^{|j|}ρ^{|l|} this proves C_h=1. The Y norm carries no (1+|k|), so the Ω-term |k|Ŵ³|ω_k|≤(1+|k|)n_k closes, using a_k=3 for k≠0 (the k=0 term vanishes).
- The max-form Lip follows from comparing coefficients with (F+α)(F+α). Lip_int=2 is sharp.
- The phase bound C_φ/(4ρ) is correct under the two-sided sum (n_1 and n_{-1} both weighted 2ρ).
- The ‖A‖ and Z0 formulas are the correct weighted-ℓ¹ column/row forms, with the max over the three n_k families.
- The shift invariance of F, DF and D²F is correct: the shift is affine in the unknown.
- The leftover-inconsistency lists (Y1–Y6, N1–N3, L1–L6) match nconv §3.
Referee rulings:
- F1: CONFIRMED as the convention. Interior ψ rows use Ŵ^{a_k} and wall rows use plain sup.
- F2: correct. X has no tail block, so any H¹ tail needs an X extension.
- F3: correct (a bookkeeping point).
Caveats (not errors in the spec):
- All numerical constants are still [E] or OPEN: ℓ, m, L_ext, L_mix, ‖A‖ (N5.7), C_φ, H1, and a converged x̄ at fixed Re with a single phase row.
- sup Ŵ|ũ₀|<∞ on x̄ is not checked.
- The indicative Lip≈5 and Z2≈750 are pre-convention and are not a claim.
No mathematical errors found.

## k0-aniso-conv-lemma — ACCEPTED_WITH_CAVEATS
Referee check of kcv_LEMMA.md / kcv_check.py.
- Verified: M3=10.639 and M_{3/2,1/2}=31.115 (independent dblquad); sup rho K=3.806 and sup rho s K=0.2578 (formulas re-evaluated). Weight algebra (a and s subadditive, case split A/B, W(x)>=sqrt2 on r>1 so rho0=0.366) checked by hand: correct. B1/B2 bookkeeping is correct.
- Error (minor, conclusion survives): §1 "radial density <= C_A rho^{-1/2}" is wrong for the A1 part. rho*A1 rho^{-3/2}*c_I sqrt(2pi/(k' rho)) = 0.540 rho^{-1}, not rho^{-1/2}, and this exceeds the claim for rho<1. Corrected Case A: 2^{3/2}[0.540 sup_a a^{-1/2} log(a/(2 rho0)) + 3.383*sqrt2] <= 2^{3/2}[0.540*0.86 + 4.785] ≈ 14.8 <= 15.7. So the stated 15.7 still holds [P*], but the proof line has to be fixed.
- Status: far field <= 258 G [P*] (float constants, not interval-certified). The ~21 figure (log growth along the wake axis) is [E] only. The 20-50 target is NOT met rigorously; the one missing piece is the B1 arc-integral lemma [M].
- MORNING_RUNS: this item added no entries.

## square-system — ACCEPTED_WITH_CAVEATS
Referee check of sqsys.py / sqsys.md. No MORNING_RUNS entries were added.
- Re-ran `python3 sqsys.py` (3 s) and reproduced every number: N=28674 is square; ‖F‖∞=52.238 and ‖F‖₂=151.405 match the old residual; Im of the k=0 rows is exactly 0; the phase row is −2e−17; ε=1.1004560.
- Code: the D-row is taken from r[-3] and the phase row from r[-1]=Im amp. The row indices match orbit.resid's `concatenate(out+[[rd],[amp.real],[amp.imag]])`. The shift r sinθ is applied and undone consistently. orbit.py is unmodified.
- Math checked by hand: (ii) the affine shift leaves DF and D²F invariant. (iv) d/ds Im⟨φ,e^{is}ω₁⟩ at s=0 equals Re⟨φ,ω₁⟩=ε≠0. The s=π copy is also a zero of the phase row, so the uniqueness radius must be < ‖ω̄₁‖-scale (correctly flagged). (v) The iff dim ker G'=1 is correct linear algebra.
- Caveat: (i) is correct only for conjugate-completed input, which the wrapper guarantees by construction.
- Not verified / open: DF(x̄) invertibility (no σ_min, no ‖A‖); x̄ is NOT a near-zero (|F|=52); the phase-row scaling is unset; the continuous Fredholm index is assumed.
- No errors found.

## wake-decay-u0 — ACCEPTED_WITH_CAVEATS
Referee re-check (vectorized grid, r in [1,1e5], 6001 angles, ~5 s): sup Ŵ|E e1| = 1.7893, sup Ŵ|E e2| = 0.3183, and sqrt(Re/8pi) = 1.4105. These match the worker's numbers. I checked the normalization by hand: G_O = e^{k x1} K0(kr)/(2 pi nu) with k = 1/(2nu). On the wake axis, E e1 ~ (4 pi nu r)^{-1/2}, which is consistent with C_U. The two Bessel bounds used, sqrt(2t/pi) e^t K0 <= 1 and sqrt(2t/pi) e^t K1 <= 1 + 1/(2t), are standard and true.
VERIFIED (by proof): Lemma W1, Ŵ|E e_j| <= 2.353 on |x| >= 1. This is a valid but loose bound; the true sup is 1.79. The algebra |f| <= F + |L| + Q_R is also proved.
NOT VERIFIED:
- The remainder has no explicit constants on r >= 2R, and the annulus R <= r <= 2R has no bound at all. So "W^|u~_0| bounded" is a qualitative result, not a certified constant.
- F ≈ 1.4, L = 0 and Q_R ≈ 0.1 are estimates.
- The nonlinear exterior correction is not quantified.
No errors found. The worker added no MORNING_RUNS entry, which is correct.

## wake-k0-rigorous-remainder — ACCEPTED_WITH_CAVEATS
Referee checks on wk1_K0RIG.md (sympy and hand arithmetic, a few seconds each):
- VERIFIED [P] (1): f2' = e^{-eta^2} q with q' = -2 sqrt(pi) eta erf(eta), confirmed by sympy. So sup f2 = 1/2 is proved. The bound |f2'| <= (4/3)eta^3 e^{-eta^2} <= 0.5466 also checks.
- VERIFIED by hand:
  - phi3 = Re B z^{-1}(log z - i pi). w' is right, the axis jump is 2 pi B x^{-2} = |Q3'|, and |grad phi3| = 3.6e-4 at R=100.
  - B = 0.752, C = -0.977, B3 = 0.051 and A2 = 0.099 are all reproduced.
  - The gamma-mode identity g + eta g' = -g''/2 holds, which gives gamma = -x0/(4a^2).
  - Max over sectors, not sum, is correct.
- NOT re-derived: the S3 forcing, taken from wk0. So beta = 1/(16 sqrt 3) and int f3 are only as good as wk0 item 6. The sign of beta is convention-dependent.
- Caveats:
  - Everything in (3) is conditional on hypothesis H (open), so delta0 is [E], not [P].
  - The Option II value b0*delta0 ~ 0.55 rests on three unproved inputs: kappa4 (uncomputed), b0 = 18.2 (taken at Re_c, not Re = 50), and |delta x0|, |delta d| <= 1 (assumed).
  - The Blasius/Bernoulli "blind to d" argument uses the off-wake potential only. That is plausible, but the wake momentum-deficit flux was not treated explicitly. d as a bordered unknown is the right fix anyway.
- Main new finding: wk0's third-order remainder was underestimated by ~4x (0.026 vs 0.099 [E-num]). So Option I fails (b0*delta0 ~ 1.8) and Option II is required.
- No MORNING_RUNS entries from this item.

## oseen-drift-inverse-bound — ACCEPTED_WITH_CAVEATS (referee; odi_INV.md; reduction only, NO bound on b_0; math only; no MORNING_RUNS entry, correctly)
- Re-checked: 2sqrt(2/e)=1.71553 and (4sqrt(pi))^{-1/2}2^{-3/4}B(1/4,1/4)=1.65614 (mpmath). Hermite ladder: with ||d g_k||/||g_k||=sqrt((k+1)/2), L-eigenvalue k/2, k>=1 odd, sup ratios are 2 and sqrt6 at k=1 — correct. Odd-mode gap 1/2 on the symmetric subspace: correct. kappa_v arithmetic 2.76+15.04=17.8, d(100)~0.198 -> drift part 0.816, loose threshold d~0.08 -> R~610: consistent.
- NOT verified / caveats: section 4 is model-level (drops -nu d_xx, BL errors, harmonic parts of U_app, k>=1->k=0 Reynolds stress, true inflow trace). H-b (finiteness of b_0 in the flat pair) is unproved and is the root blocker; b^b at Re=50 has no valid number. Loop does NOT close at R=100 (the working R); R~610 would change the whole interior budget — flag for plan. kappa_v sharpening alone cannot close anything; no-run decision is right.
- Status: b_0 at Re=50 remains OPEN. Useful: symmetric-subspace reduction removes the wake neutral mode; Schur assembly removes wkl's circularity.

## wake-harmonic-coupling — ACCEPTED_WITH_CAVEATS
Referee checks: E_1(x)=e^{-0.005852x} (0.557/0.310/0.096), jt=0.765 at x=100, Q_0=2*beta*E_1*mu_1=4.3 at R=100, 2-cycle gain sqrt(Q0*Q1)=4.0 all recomputed and consistent. Re-ran whc_norms.py (R=400): mu(kt) = 0.376/0.228/0.156/0.117/0.093 for k=2..6 matches section 3 table. No MORNING_RUNS entry was added (correct: it would only give an [E] number).
Verified [P, in the wxi model]: the coupling operator algebra; drift term skew because div w_app=0 (up to an O(d) weight remainder); vorticity coupling is not nilpotent (the 0->1->0 loop entry is nonzero) and not skew, so energy methods fail; the operator-norm bounds 2.51 and 3.54*jt; the Volterra criterion ||S|| <= s/(1-maxQ).
Estimated only: the float Hermite norms (N=24 Galerkin, not certified); s_k interpolated from the wxi table; s_0=2 (the k=0 block is open); theta_1 in [0.5,1.5] from an under-resolved FD orbit; the "damping sign" of the loop is asserted but not shown.
Consequence: with theta_1=1 the harmonic ladder is contractive only at R~400; at R=100 and 200 k=1 fails, via the open 0<->1 link. No errors found. The main risk is the pessimism of a sup-norm Volterra bound.

## phiR-row-assembly — ACCEPTED_WITH_CAVEATS (referee; phir_ROWS.md; math only; no MORNING_RUNS entry, correctly)
Referee checks recomputed: delta_k=0.005845/0.02330/0.05212; C_{k,1}=4.853/1.590/0.958; Olver at n=17 gives 2.18 (so c_17~2.0 from Lemma C, K_k=2/290=6.9e-3, k-independent as claimed); E-only norms 0.0209/0.0053/0.0023; kappa_k match. Lemma C algebra checked (Chebyshev association with f=(1+t/2X)^p e^{-pt/2X} decreasing is correct; the Bernoulli/cos lower bound survives the sign cases).
Minor gaps: Lemma C step (i) monotonicity of w_n and Bernoulli (1-x)^{p/2}>=1-px/2 need p>=2, i.e. n>=3 (n=0,1,2 are covered by Lemma B only; say so). Lemma A's "C_{k,0..1}" column is the |m|=1 value (m=0 gives 0.378).
Substantive caveat (worker flagged it honestly; it is the real result): the one-term kernel G_m leaves an O(1) relative remainder for n>=~17 (c_n~2), so Theorem D is "small" only because the (1+n^2) weight absorbs it; for wake data Σn^2|Phi_n|~beta Σ|Phi_n| and in natural units E~6.1Σ|Phi_n| vs M~0.086Σ|Phi_n| at k=1. The phi_R rows with kernel G_m are NOT usable for Z. Tail |n|>N_gamma unbounded. Next: n-dependent Debye kernel (proposed item phiR-debye-kernel).

## wake-norm-transfer — ACCEPTED_WITH_CAVEATS (referee; wnt_TRANSFER.md; math only; no MORNING_RUNS entry, correctly)
- Re-checked: A_k = 2beta/(k Omega sqrt nu) = 129.1/k (beta=4.9375), and the full q_k(R) table (all 9 entries reproduce to 3 digits, float quadrature). C_phi ~ 1 checked by hand at the endpoints (u->inf, t=0); the sup is only grid-checked, so "[P]" there should read "[P modulo a trivial calculus check]".
- Verified (model-level, [P]): Lemma D (drift domination |U_d f| <= U_0|f|; this correctly removes wxi's 13/k drift obstruction in sup norms), the Mehler facts, the identity S = U_d + S B U_d, the Theorem L absorption, and the norm dictionary kW = 1.428.
- Headline (negative, honest): at R=100 with k=1,2 there is NO transfer constant (q = 7.20 and 1.48). wxi's b_k' <= 1.06 b_k remains unproven in exk norms. A transfer is proved (model) only for (R>=100,k>=3), (R>=400,k>=2) and (R>=1000,k>=1).
- Caveats: (1) Theorem H is labelled "[P formula]", but C_conv contains M_S = max||S||_w <= 1, which is [E] (from the wxi floats). So Theorem H is conditional on both Sigma_k and M_S. (2) The flux loss C_f ~ 7.8 and its share ~10% are [E]. This is the weakest link. (3) Identifying b^lat with the far-wake part of exk's b_k is [E]. wxi 5(b)-(e) and k=0 are untouched. (4) All numbers are float. An interval J_k enclosure is easy but has not been done.
- No MORNING_RUNS entry. That is correct: whether Sigma_k is small is not certain in advance.

## wake-amp-transport — ACCEPTED_WITH_CAVEATS (referee; wtrans_BOUND.md; math only; no MORNING_RUNS entry, correctly)
- Re-checked (a few seconds, scipy): mu = 12.505845+0.382311i, delta_1 = 5.845e-3, wavelength 2pi/Im mu = 16.435. Transport factors are 0.2802, 0.3638 and 0.4454 at r0 = 20, 30, 40. Exact |eta_n| at r0=20 is 4.0e-4, 1.20e-3 and 5.96e-3 for n=0,1,2, and at r0=40 it is 1.5e-4, 4.5e-4 and 2.2e-3. These match the first-Hankel formula |n^2-1/4|(1/r0-1/R)/(2|mu|) to 3 digits, and the Olver bounds (1.9e-3 etc.) are valid and pessimistic. The half-width (2/(lam R))^{1/2} = 0.040 is correct.
- Verified algebra: the resummation phi = e^{-lam r c} omega and (Lap - mu^2) phi = 0 under H0, the main term M(th) with its phase e^{-i Im mu (R-r0)}, and the upper bound |M| <= transport * A(r0) are all correct. The Duhamel kernel bound via K_0(mu z) <= K_0(Re mu z) is fine.
- Radial resolution: an independent check of the discrete dispersion gives delta s ~ s^3 h^2/6 for a centred 2nd-order scheme. Over L = 80 that is about 0.75 h^2, so 1e-3 needs h ~ 0.035, consistent with the worker's 0.033. The resolution table stays [E]: it is a 1D modified-equation estimate, not a 2D discretisation bound.
- CAVEAT 1 (severity is understated): w_n are the Fourier coefficients of e^{lam r0(1-c)} omega(r0). That weight reaches e^{2 lam r0} = e^{500} at r0 = 20. H1 is therefore essentially "omega(r0) is exactly an Oseen wake off-axis". Any off-wake residue (nonlinear, numerical, or 1e-300 noise) makes err astronomically large. As stated, the theorem is not robust. It needs an angularly localised version, e.g. splitting omega(r0) into a wake window |th| < th0 plus the rest, with the rest estimated by the Duhamel/Green bound without the exponential weight.
- CAVEAT 2: the "850x too small" diagnosis of the old orbit is conditional on H0 and H1 and on the r=38.7 max lying on the axis. It is suggestive only; it is not a proven lower bound for A(R).
- Open: H1 / localised version, the nonlinear source in r0<r<R, and a rigorous 2D discretisation error.

## psi-rows-k0-low — ACCEPTED_WITH_CAVEATS
Referee checks: I re-ran xk0_check.py (~10 s).
- M^s: direct and identity agree to 1e-15 in both the point-cut and the hat-cut form.
- I2 = -1 at r = 1, 3, 10.
- Lift M0: agrees to 1e-10.
- C0 = 1.41047 and kappa_U = 28.31, reproduced.

Independent hand checks:
- The hat weight of height 3/pi on [2pi/3, 4pi/3] has unit mass.
- h_w' = 1 - 2pi w gives ĥ_w(m) = i(-1)^m sinc^2(m pi/6)/m. Correct.
- C0 = (2pi nu)^{-1}(pi/2lam)^{1/2}. Correct.
- Lemma W's DLMF-based kernel bounds are consistent. The gradient bound's E^{1/2} d^{-1} term gives O(rho^{-1}) as claimed.

Verified [V]:
- The exact Fix(S) low row (R d_r + 1) b_1 = (R/pi) M^s + 2R, with M^s = -J_w(R) + U_w. It contains no D and has no remainder.
- The invariants Q and I2.
- Lemma W: O(rho^{-1/2}) for omega^ext, with explicit constants. This closes xrow §4 step 3 for the vorticity terms.

Caveats:
- (a) D_code = I2: the sign and normalisation were read off border() and are not re-derived. [E]
- (b) U_w is an exact row term with only a crude bound (28.3 × upstream L1 trace). The claim that it is negligible on the orbit is [E].
- (c) The per-mode bound |omega_m(rho)| <= C(1+|m|) rho^{-3/2} under Q=0 is stated without a written proof.
- (d) The velocity/pressure flux at infinity is CITED to Galdi (Ch. VII), not proved here.
- (e) Non-symmetric k=0 (M_{0,0} limit, the m=0 row) is open. This is irrelevant in Fix(S).

IMPORTANT new gap, accepted as correct:
- xrow/h1acc match pressure across r=R, but the interior operator is linearised about U and the exterior about e1. This leaves a term E_p = ±Re∮ delta_tau conj(psi) ds, which needs a trace of grad v that the H1 energy does not control.
- h1acc's energy identity must be amended. It is sound only with p_ext, plus explicit control of E_p.

MORNING_RUNS: none proposed.

## psi-rows-k1-high — ACCEPTED WITH CAVEATS (math sound, target not certified)
Referee re-ran xk1_check.py (<1 min): reproduced (A)-kernel vs exact radial integral for m=±3 (~2e-12 rel) and m=4 (~3e-11 rel); off-centre m=3,-4 agree with 2D quadrature to ~1e-8 (the quadrature's limit). This confirms the signs, the lam_e convention and the rho branch.
Checked by hand:
- Diagnosis (one free constant per sign; minimal homogeneous solution ~(-lam_e R)^{n-1}/(n-1)!): correct.
- Downward recursion Mt_n = -R^n B_n/lam_e - (n/(lam_e R)) Mt_{n+1}: the amplification is n/38.25 < 1, so it is stable.
- Error budget: 2*pi*100*33*5e-13 ≈ 1.04e-8. It is at the edge, so use delta <= 4e-13.
- The |rho| < 1 lemma and the generating-function step look right.
NOT verified:
- There is no interval enclosure yet (xk1_anchor.py not written).
- The tail algebra of §3 is only sketched. The Hankel-remainder and incomplete-Gamma term counts are estimates.
- The R=100 magnitudes are crude, with no tail.
Caveat (this matters): the 1e-8 target is only meaningful for band-limited traces. M_{±16} depends on trace modes |j| >> 16 (the same holds for the old scheme). An out-of-band truncation bound fed from the trace spectrum decay is required before these rows can enter the NK residual.
MORNING_RUNS: none proposed; nothing to approve.

## dR-enclosure — ACCEPTED_WITH_CAVEATS (referee, rerun / Sec. 9 addendum)
File: dre_DR.md §9. Re-checked:
- 9a Lipschitz fix [P]: d_phi(g/J) = g_phi/J - g J_phi/J^2 with |J_phi| = |a sin phi| <= a, and |d_phi cos theta| <= theta' = J <= 1+a. The bound is correct and needs a < 1. This resolves the earlier referee error.
- 9b trace constant 1 [P]: R|v(R)|^2 = int d_r(r|v|^2) with v(1)=0 and r >= 1. Correct. Young's inequality d||v||·||grad v|| <= eta nu||grad v||^2 + d^2/(4 eta nu)||v||^2 gives Delta = d/2 + d^2/(4 eta nu). Correct, with the boundary form carrying 1/2.
- 9d table recomputed by grid minimisation: d = 0.1 gives k0 shift 4.39, d = 0.197 gives 9.17 (eta* 0.2225, Delta 1.1885, Y0 15.678), d = 0.3 gives 14.76. C_d in [1.3, 1.6] gives d in [0.1834, 0.2257]. All match.
- 9c: C_d via the momentum flux on r=R is standard and correct. The point that C_d is not needed on the rigorous path is correct.
NOT verified / open: d_R has no numerical enclosure because no converged orbit exists, so every k0 number is [E]. The error term r*/sqrt(1+R) is conditional on the NK norm having an l1-in-harmonics pointwise weight on r=R, including the wake ray. The current H1 tail norm does not provide this, and it is a genuine norm-design gap. The 50% vortex-street allowance is a guess.
No MORNING_RUNS entries were added, so there is nothing to approve. Working value: k0 shift +9.2 (band 4-15) [E], which supersedes +12.

## imag-joint-young — ACCEPTED (global-max step upgraded to [P] by referee)
- Re-checked the closed form: eta*=0.2225, Delta=1.1885, Y0=15.6783, k0 shift=(15.678-12.170)/Om=9.17. Matches the worker's numbers. Second-order bracket: -2.62-13.06+3.65, correct.
- Referee upgrade: the global max at t=0 does NOT need the grid. Put A=U0^2/((1-eta)nu)=44.77 and 1/nu=25. Because U0^2 > 1-eta (true for every eta in (0,1), since U0>1), A cos^2+sin^2/nu <= A. So f(t) <= G0 cos^2 t + sqrt(SA) cos t <= f(0). This makes Y0*(eta)=G0+U0 sqrt(S/((1-eta)nu)) an exact supremum [P], given (R),(I).
- Verified [P]: within the Lemma 1' structure (R)+(I), no Young or Cauchy-Schwarz split improves on 9.17. The dim_IMAG Section 5 expectation of a gain of "a few tenths" is refuted.
- Not verified [E]: the model inputs sigma0=G0, the d_R=0.197 enclosure, U0 and G0 as rigorous bounds, and the exact DtN versus the omann.py rows (inherited caveats).
- No errors found. No MORNING_RUNS entries.

## wake-resolvent-weighted — ACCEPTED_WITH_CAVEATS (negative result)
- Re-checked: c_1 = 0.0058454 (root of nu(Om/(1+2nu b))^2 = b + nu b^2), K(0)=1/(nu Om)=65.37, R0(0)=(C_U K)^2=16,666. Matches.
- Grid values for beta>0 differ slightly: referee fine grid gives K=87.15/130.70/261.39, R0=29,623/66,635/266,508 at beta/c1=0.25/0.5/0.75 (worker: 87.5/131.7/264.4). Worker's are about 0.4-1.2% high, so conservative. Conclusion unchanged.
- Verified [P]: a real-part weighted energy identity cannot give coercivity (the iOm term drops out). The conjugated-symbol resolvent bound holds, given |w|<=C_U r^{-1/2}.
- Caveat: absorption uses isotropic sup|xi|/|s| with an L-infinity wake bound. That is crude, since the wake is concentrated in |y|<~sqrt(x) and the true Oseen gain is anisotropic. So R0~1.7e4 is an upper bound for this method, not a sharp obstruction.
- Qualitative claim [P, sketch]: the weighted Biot-Savart operator is unbounded for beta>0, and the potential part gives an algebraic R^{-3/2} tail in sigma_1. Plausible, not checked in detail. The 0.11 R^{-3/2} constant is [E].
- Result: this route cannot reach the NK budget R~130-800. Go to H1' (wake kept in the principal operator). No MORNING_RUNS entries were added.

## layer-quad-enclosure — ACCEPTED_WITH_CAVEATS
Referee checked xquad_SPEC.md by hand and re-ran xquad_check.py (~10 s). The output matches the table exactly (for example, nu=0.04, k=1: 1944 nodes, err<=1.03e-16).
- Verified by hand:
  - Lemma 0: the global Kress split is infeasible, because the log coefficient is forced to be e^{beta(c-c')}I_0(w) and reaches ~e^{4beta}. This is correct and corrects xrow §3.3.
  - Lemma 1 and Theorem 1: the Gauss error bound 2W·2M rho^{1-2n}/(rho-1) holds.
  - Lemma 2: (a) |K_nu(w)|<=K_nu(Re w); (b) the K_0 and K_1 bounds, rederived from the Laplace representation, including the 1+3/(8x) factor.
  - Lemma 3: the exponent algebra is right. Re w >= 2beta sin(x/2) - 2Rq sinh(|y|/2), and the real part 2beta sin(x/2)(sin(t+x/2)-1)<=0.
  - Near-zone split: ln(w/2)=ln|u|+i arg z-ln2+ln sinc. The sign of A_S is correct. The even-in-w functions (I_0 and F) make the |s| versus s branch issue harmless.
  - The panel ellipses (rho=e) have w_min>0, which the code asserts.
- Weak points (not errors):
  - The Lemma 3 numerical check covers only kS, not kK, and only x in [0.05, 2pi-0.05], so the geometric near-diagonal panels are not sampled.
  - The printed "max=0" is the initial value, so it gives no margin information. The proof does not rely on this check.
  - The Bessel checks are floating point. Rigour will come from the ball-arithmetic implementation.
- Not done: delta_quad≲1e-12 is an ESTIMATE, because ||S_h^{-1}|| and ||N_h|| are symbol guesses. The following are also open: delta_trunc (§4.4), the wake-map factor Λ, k=0, and the ball implementation, including log-Gauss nodes or a Chebyshev product rule.
- Observation: at 1e-16 per entry the quadrature is far below double rounding (~1e-13 with n~2000). The tolerance can be relaxed to ~1e-14, which cuts the nodes by roughly 15%.
- Errors found: none. No MORNING_RUNS entry was proposed.

## dR-integrated — ACCEPTED_WITH_CAVEATS
Referee re-checked dri_INT.md by hand, plus a <1 s evaluation.
- Verified [P]: the phi-map Jacobian (u_r = d_phi psi/(R(1-a cos phi)), d_s = d_phi/(RJ), arc measure RJ dphi) and the enclosure rule using the product rule.
- Verified [P]: the circle inequality sup f <= mean f + (1/2) int|f'| with f=|v|^2. It gives B_d <= (F/2)(1/L+1/(2tau))||v||_G^2 + (F tau/4)||d_s v||_G^2, so d_eff = F/(2piR)+F/(2tau). The d_eff column recomputes exactly (0.00223, 0.0092, 0.0256, 0.0722, 0.197), and break-even is tau = 3.59.
- F = 1.4 matches the force when radius = 1 (D = 2, U = 1, C_d = 1.4). That is consistent with nu = 0.04 and Re = 50.
- Caveats:
  - The H^1 no-go (section 2) is a structural argument (H^{1/2} is not in L^inf). It is not a sharp lower bound showing that no weighted estimate can win, so treat it as [P-sketch].
  - The enstrophy cost (F tau)^2/(8nu) uses an exterior trace constant that is unproved ([E]).
  - int d = F ignores pressure and the k>=1 harmonics.
  - d_sup = 0.197 is still unenclosed.
- Net: the working value stays at d = 0.197 and a k0 shift of about +12. A gain needs an H^2 collar lemma. The item added no MORNING_RUNS entry, which is correct.

## nk-pointwise-norm — ACCEPTED_WITH_CAVEATS
Referee re-checks (<1 s): (E1) C_eps^2=sum_n(1+n^2)^{-1/2-eps} <= 3+1/eps [P] confirmed; eps=1/2: sqrt(pi coth pi)=1.7758 confirmed; eps=1/4: 2.2916 confirmed. (E2)/(E3) sup_{t,theta} sqrt(1+R)|w| <= ||w||_X with constant 1: correct by Cauchy-Schwarz + l^1 in k (definitional) [P]. (E4) sum_{|k|>=36}k^-2 <= 2/35, factor 0.239 [P]. Subadditivity <j+l>^s <= <j>^s+<l>^s for 0<s<=1 [P] -> Lip_tail factor <=2.
ERRORS: (a) eps=0.1 value 3.283 is wrong (the truncated sum ignores a large tail); the true value is ~3.366. The bound 3.606 still holds, so no downstream effect. (b) Lemma D sketch: at s=eps=1/4 the k-exponent is (1-eps)+2s = 1.25, NOT 3/2. So sum_{|k|>=36}|k|^{-1.25} ~ 2*35^{-1/4}/0.25 ~ 3.3, not 0.68. C_D [E] is ~5x worse than stated; the finiteness criterion eps<2s is right.
NOT VERIFIED / OPEN: Lemma D (H^2 regularity up to r=R under the DtN BC, wall-term defect at H^2, trace constants), the tail-arithmetic redo for Lemma 1/rd6/weighted-tail/item-9 Schur/H_DtN-Im with factor (1+N/K)^s, interior-only a0 at R=100, R4, G1. The (H-X) design is sound, but the NK is not closed until Lemma D is proved. No MORNING_RUNS entries to review.

## bw-rigorous-wake-consts — ACCEPTED_WITH_CAVEATS
Referee re-checks (a few seconds of arithmetic, nu = 0.04 in radius units):
- **c_k formula re-derived by hand.** c_k = (q-1)/(2nu) = 4nu k²Ω²/((m+1)(q+1)). The values c_1..3 at Ω = 0.38249 reproduce: 0.0058451, 0.023299, 0.052122. The lower bounds at Ω_lo = 0.38 reproduce: 0.0057693, 0.022998, 0.051448.
- **Kernel bound confirmed.** |K0(z)| <= K0(Re z) holds by the integral representation K0(z) = ∫ e^{-z cosh t} dt, and K0(x) <= sqrt(π/2x) e^{-x}. So the frozen-e1 kernel bound e^{-c_k r - s/(2nu)} is [P]. A spot check of |K0| against K0(Re z) at r = 30 agrees.
- **C_om correction confirmed.** g* = 2.23366 at t* = 0.043322 reproduces, and C_om^wake = 4.4107 against the old 4.2345 = F e^{-1/2}/(nu sqrt(8π)). The old accepted value missed the (1+s) factor in W. Adopt 4.411 as the leading-order value.
- **C_U^wake confirmed.** F/sqrt(4π nu) = 1.9747.

Caveats:
1. C_U^0 = 2.290 and C_om^0 = 4.857 are LEADING ORDER ONLY. Section 2 carries (1+O(1/x1)) and (1+O(r^{-1})) factors whose constants are not explicit, so the "[P]" labels there mean "[P] modulo explicit asymptotic remainders". They are not rigorous upper bounds yet.
2. The weighted Oseen constants K_W and K'_W, and the Reynolds-stress bound ρ, are open. The full bounds on C_U and C_om are therefore NOT closed.
3. ρ uses the decay rate about e1 and is valid only where the shear is negligible (x1 above about 1449, 363 and 163 for k = 1, 2, 3). At X ~ 10², the decay rate about e1 + w is open.
4. The zero mean lift is [E] only.

MORNING_RUNS: no entries were added by this item, and none are needed. I agree that the cheap F_hi computation from the unverified orbit closes no gap.

## bw-volterra-lemma — ACCEPTED_WITH_CAVEATS (bvl_LEMMA.md)
Referee re-checks: c_k=(Re beta_k-1)/(2nu)=0.005845/0.02330/0.05212 reproduced; Doppler multiplier |m(-kOmega,0)|=|wbar|kOmega/(nu k^2 Omega^2)=|wbar|/(nu k Omega) verified by hand; C_U/(nu Omega)=129.09, 129.09/sqrt(1449)=3.39, (2*129.09/k)^2=66655/16664/7406 reproduced.
Verified [P]: exact Gamma_k and domination |Gamma_k|<=e^{-c_k r}Gamma_0 (K_n integral rep); P_w gains only W^{-1} in X_k (so bwi 4c's kappa=C_om/y tacitly used |u|~|zeta|); constant-coefficient Doppler lower bound. Conclusion that the bwi 4c lemma q_k<=C_om/(c_k X) is FALSE is accepted: the Doppler term w1 d1 at the street wavenumber is a relative O(C_U/(nu k Omega sqrt x)) perturbation, i.e. rate x^{-1/2}, not x^{-1}.
Caveats: (1) localisation to the real tail is only a sketch; at X=1449 the error ratios are NOT ~0.2: Lx/x0 = 1/(c_k Lx) ~ 0.34 and kOmega*delta ~ 2.4 (transverse error ~0.17), and the packet must sit at x0 ~ X+2Lx; the sharp lower bound at X_1 is O(1)-to-3.4, not 3.39(1-0.2). Asymptotic X^{-1/2} contradiction is solid. (2) Upper bound K_k ~ 406/203/135 is [E] only. (3) Result kills the "perturb off Oseen e1" tail in any practical box; the repair (advection by e1+w in the reference tail operator / WKB conjugation, plus a zeta-only norm) is [open].
MORNING_RUNS: none proposed; agree none needed.

## rb-jump-surface-term — ACCEPTED_WITH_CAVEATS (rbj_SURF.md)
Referee re-checks: trace inequality constant 1 re-derived by hand (R|u(R)|^2 = ∫_1^R d_r(r|u|^2)dr, r>=1), valid per t and for Q± parts. IBP sign of the jump term Σ(u,u) = (1/2)∫∫(vbar_r - cosθ)|u|^2 confirmed (interior gives +vbar_r, exterior -cosθ; exterior has no reaction term). Numbers reproduced exactly: Δ=1.18864, Y0'=15.678, b'=11.193, Ω=0.38249, table δ0'/δ1' at Kt=45..90 (20.31/226, 4.33/49.4, 1.10/13.6, 0.529/7.16, 0.221/3.62).
Verified [P]: pointwise-in-(t,θ) d_R covers all time-harmonic couplings of j in the Re step; the jump contributes 0 to Im on the diagonal; route (i) (whole convective integrals, u in H^1 across Γ) absorbs the surface term in Step 2 with a'=max(a,1)+σ; Y0' formula identical to dim_IMAG Y0(η).
Error (minor): flag (2) arithmetic. With G'=G_s=6.82 the increase in Y0' is 4.20+5.88=10.08 (+26.3 harmonics), not 9.6 (+25).
Caveats: everything is conditional on exact exterior Oseen DtN, H_DtN* [O], closedness of D0 [O-minor], and d_R=0.197, G0, U0 [E]. The ν=0.02 vs 0.04 inconsistency between ccn_NORMS and dim_IMAG is real; ν=0.04 is correct. The table is not a certificate.
MORNING_RUNS: none proposed; agree none needed.

## k0wl-C3-sup-proof — ACCEPTED_WITH_CAVEATS
- C_3 = 2√2 [P], verified by the referee by hand. For x1=a≥0: s=r-a=x2²/(r+a) and r+s=2r-a≥a, which give rs≥x2²/2. So (1+r)(1+s)≥1+|x1|+x2²/2. For x1<0: s≥r. The substitution then gives exactly √2∫(1+v²)^{-3/2}dv = 2√2, and the limit follows by dominated convergence. So sup = 2√2 and it is not attained. The earlier quadrature value >2√2 at x1=1e6 was quadrature error. C_B=2√2 and the Lipschitz constant 4√2 are [P].
- Slice constants of ∇Γ: the referee checked the two Bessel inputs numerically on [1e-3,1e3]. e^x(K1-K0)x^{3/2}/√(π/8) has max 0.99963<1. e^xK0(x)/√(π/2x) has max 0.99999<1. Both are known monotone-envelope facts, but the doc cites no proof of them. Caveat: add a reference or proof, e.g. from the integral representations. The v-cancellation identity was checked: dv=(τ-t)/(2τ^{3/2})dτ is correct. The chain of argument was not re-derived line by line.
- Scope: this covers the whole-plane Oseen model only ([P-model]), not the exterior domain. No MORNING_RUNS entries were added.

## k0-dipole-potential-cancel — ACCEPTED_WITH_CAVEATS
File: k0dp_LEMMA.md (no code, no MORNING_RUNS entries).
Verified by referee (hand + few-second check):
- [P] F1 odd in x2 in Fix(S) => m0=0, F1=d2G, G even. d1d2E slice sup 3√3/(16π t²)=0.1034/t², slice L1 1/(π|t|): rechecked.
- [P-model] obstruction m1=∫w1² dy2 = C_U²√(2πν) x^{-1/2} = 1.955 x^{-1/2}: rechecked. Unconditional (1+|x1|)^{-1/2} gain in k0wl norms is REFUTED; only log coefficient 2→1.
- Cut optimisation rho*=0.230√x, b=-0.94 (leading order): rechecked. Loop-gain table at R=100 (0.40 @m=.05, 0.65 @.10, 0.97 @.125 with b=-0.56) reproduced.
- Correction of k0wl "gain≈44" (missing 1/2π, crude 1/m') is accepted; plain Log channel is ~1.0–2.2 at R=100.
Not verified / caveats:
- All loop-gain numbers are [E]: C_U, C_Om, c_nf not enclosed; S(y)≈S(x), μ(y)≈μ(x) leading order (1.21 factor heuristic); upstream (y1<0, non-wake) part of F1 and the region y1 near body not bounded separately.
- μ1 ≤ c_d√(νx)S relies on each term of F1 carrying a Gaussian wake factor (Ω_w or Gaussian part of w1) with ω, u1 only pointwise-bounded; this must be written as a norm inequality on X0 (sup-norm of ω, u1 per slice), not only for the model.
- Only row F1→u02 treated; full 2x2 potential block and b^w open. H-slab propagation (x1∂1 norm) open.
No errors found in the mathematics.

## T1-thetafourier-constant — ACCEPTED_WITH_CAVEATS (referee; t1f_BOUND.md; math only; no MORNING_RUNS entry, correctly)
Verified [P]: (TF) Th_m <= sup_r (1/r)[sum_n |n|V_{m,n} + Ubar_m] follows from (W2) and the th-independence of |grad^perp(f e^{in th})|; no BC, cutoff or commutator used. Kapteyn/Kepler coefficients c_{n,k}=(k/n)J_{n-k}(na), c_{0,k} re-derived and checked by quadrature (n=7,k=3: 0.1340434927 both). Tail: the two-term bound |n|V <= |n||f'|+n^2|f|/r with |n||c_{n,k}|<=K0 rho0^{|n|-K0} is correct (it over-counts the f' term by a factor (1+n), which is harmless). Referee re-computed Tau: N0=512 gives 1.05e2 and N0=1024 gives rho0=0.97567, Tau=2.26e-5, matching the worker.
Caveats: (1) The "worst k" step (the largest Kapteyn bound is at order nu=|n|-K0) needs |J_nu(x)| bound rho(x/nu)^nu to decrease in nu at fixed x < nu. It is not proved in the file. It is true (d/dnu[nu log rho(x/nu)] = log[(x/nu)/(1+sqrt(1-x^2/nu^2))] <0), and the referee checked it numerically. One line should be added. The negative-n case reduces to the same bound through J_{-p}(-x)=J_p(x) for integer p, which is fine. (2) Sec.4's Wiener seminorm is only sketched. X-control of Th(e_m) remains [O]. (3) All the sec.5 numbers are [E] on the under-resolved K=3 FD orbit. This includes "E1 ~70-125x the direct value" and "R G^T << Om_m". The only structural conclusion is that (TF) beats the cutoff route at R=100, and that is plausible but grid-dependent. (4) The rigorous tail is useless below N0~600 even though the actual series has converged by N0=256. This is a cost, not an error.
Errors found: none substantive.

## lipell-boundary-merge — ACCEPTED_WITH_CAVEATS
- File: lbm_BOUNDARY.md. No MORNING_RUNS entries were added, so none needed review.
- VERIFIED [P]: B(R) = ∮_{r=R}|y2|W^{-2}ds = 2R ln(1+2R)/(1+R). Rederived by hand (substitute u = 1+R-R cosθ) and re-checked by quad: B(50)=9.049, B(100)=10.502, B(1e4)=19.805, all matching. The kpw §4 ~πR bound was an overestimate. The boundary part of Lip_ell is <= 2B(R) ~ 4 ln(2R), which is 21.0 at R=100. For j,l≠0 (W^{-4}) the boundary term is O(1/R), which is better than the lnR/R that was stated. Total Lip_ell <= 166 at R=100. This is [P*] because it inherits kpw's I2=145 and the pointwise inputs |u|,|ω'|<=n/W, which were not re-checked.
- PLAUSIBLE, not independently checked line by line: §2 identifies T as the nonlinear momentum flux in Q_ext using Green's identity with L*y2=0. The structure is correct (∂_r y2 = sinθ, n1 = cosθ), but the signs and the Phi_inf limit are not re-verified. The negative result (no cancellation under the linear-flux DtN) is convincing.
- NOT DONE [M]: the §3 total-flux interface. Its cancellation is algebra only. ||A_⊥^bdry|| is only an [E] O(1) heuristic, and whether the closure is legitimate is open. Option I, which needs no code change, is the adopted path.
- Minor: the report says 2B is 14% of 2I2, while the file says B is 7% of 2I2. Both are arithmetically right, but they compare different quantities. No errors found.

## wake-aniso-weight-lipell — ACCEPTED_WITH_CAVEATS
Referee (wal_WEIGHT.md). Re-ran float quadrature: I2(100)=72.50, I2(1e4)=871.2; M3(100)=10.64 (2M3=21.28), M3(1e4)=23.64 — all match.
Verified [P]: I2 ~ 2π·sqrt(2R) (angular integral 2π/sqrt(1+2r) exact); kpw §2's π·sqrt(2R) is wrong by a factor 2 and should be corrected. Negative result verified: the strip-only W^2 weight leaves ∫_C W^{-2} ~ π·sqrt(2R), so V stays O(sqrt R). M3 ~ 2√2 log R is correct (angular scale sqrt(2/r)). Note 2M3 = 47.3 at R=1e4, so it is log-growing, not a constant.
ERROR / gap in the replacement: "W^2|u2_0| on all of D" ignores the region off the wake. A potential/source part u2 ~ c·y/r^2 (Oseenlet with net deficit flux = drag) gives W^2|u2| ~ r off the wake, so sup ~ R, not log R. The claim "W^2|u2| = O(1) on Psi_D" is false off the wake unless the flux is projected out. The replacement holds only if the ell=0 / A_⊥ projection kills the source (flux) term, leaving a dipole O(r^{-2}). That is NOT proved; it is currently [E] at best. The c_u ~ 5-50 figure is unsupported. KNP lemma and near-field u2 constant: [M].
No MORNING_RUNS entries were added; none to referee.

## psiD-norm — ACCEPTED_WITH_CAVEATS (referee; psd_NORM.md; math only; no MORNING_RUNS entry, correctly)
- Verified [P]: the Watson envelopes (e^zK1 <= S(1+3/8z), S(1-1/8z) <= e^zK0 <= S, so e^z(K1-K0) <= S/2z; the signs check for nu=0,1 with truncation at these orders), the formulas for u and omega, and the unit momentum deficit (pi B/k = 1). ||Psi_D||_X <= 92.5 per unit drag holds uniformly in R. The joint sup of h is 1.9876 (so 70.08), reproduced by the referee [N]. Referee re-sampled: sup W^2|grad omega| = 36.29 and sup W|omega| = 4.445, both at r = 1, which matches.
- ERROR (harmless to the bound): psd §5 says W^2|grad omega| "levels off near 1.8" along the wake, contradicting lipx_Z2 §1. That is false. Referee sup over the circle r = R: 6.15 (R=10), 1.78 (100), 0.558 (1e3), 0.176 (1e4), 0.0558 (1e5). That is exact r^{-1/2} decay, so the lipx_Z2 §1 asymptotics (x^{-1/2}) is CORRECT and should not be edited. The worker read the R=100 value as a plateau.
- Minor: the §3(b) intermediate line carries a spurious sqrt(2) in |omega| (Bk S sqrt(2rs)/r = k^{3/2} sqrt(s)/(sqrt(pi) r)). The final 36.32 uses only one sqrt(2) in total, so 4.50 stands.
- "DtN rows exact by construction" holds for the continuous Oseen DtN only. The discrete DtN rows and the Psi_D grid representation (where the norm lives: r ~ 1, grad omega ~ 36) are NOT verified. The size of the drag column in ||A|| is also NOT verified.

## square-border — ACCEPTED_WITH_CAVEATS (referee; nsq_border.py, nsq_NOTE.md; no MORNING_RUNS entry, correctly)
- Re-ran `python3 nsq_border.py` (~1 s) and reproduced every number: 28674 = 28674 (square); Im of the k=0 rows = 0; ψ-row max 52.2/1.26e-3/2.6e-8/9.8e-9 (k=0..3), ω rows ≤ 8e-15; D-row 0; p = 2.1e-17; Re⟨φ,ω₁⟩ = 1.100456; Ω = 0.38249426.
- Code checked: the ω₁ slice Y[3n:4n] is correct for the [ψ_k, ω_k] layout; p = Im vdot(φ,ω₁) = Im Σ conj(φ_j)ω₁(z_j); F[:-2] drops the old complex amp row, which matches orbit.resid's [rd, amp.re, amp.im] tail. No existing .py file was edited.
- Math checked: the count, the conjugate-pair lemma for real k=0 rows, and D p·(iω₁) = Re⟨φ,ω₁⟩ ≠ 0 are correct. The s=π second zero is correctly noted.
- Caveats: (1) This duplicates the ACCEPTED square-system item (sqsys.py) and adds no new result, only a cleaner wrapper. (2) The "Im k=0 = 0" check is weak evidence for the lemma, because orbit.unpack takes .real of the k=0 fields and D. (3) "Nonsingular iff Re⟨φ,ω₁⟩≠0" is only necessary: the note does say invertibility (dim ker = 1, Z0) is open. (4) The 52.2 outer-ψ mismatch is unchanged, so x̄ is still NOT an NK center.
- No errors found. Next on the critical path: the linear ψ re-solve with ω held fixed (NIGHT_LOG l.228), then a short Newton on F_sq.

## dtn-lm-bounds — ACCEPTED_WITH_CAVEATS (referee; ndtn_BOUNDS.md; math only; no MORNING_RUNS entry, correctly)
- Code read (omann.py l.77-79, fix=True): q2 and rs=1/(1-q2) match the file's §0 exactly.
- Verified by hand: leading q2' = -ikRt(1+t²s²/2). It follows because z·t = λR is Ω-independent, so d(z t c)/dΩ = 0 and the t' s² term gives the t³ piece.
- Referee re-check (float, <1 s, 20001 θ points at Ω̄): min|1-q2| = 38.27 / 76.51 / 114.7 for k=1,2,3. The ratio to the §2 lower bound is ≥ 1.01, so the bound holds. sup|q2'|/|1-q2| = 2.61 ≤ C0 = 2.69 for k=1..3, which confirms ℓ1's leading term is ≈ 1/Ω̄, not 1.
- Finding [F] confirmed: with Ω-dependent rs, the rs' = q2' rs² term multiplies the full Dθ and D²θ stencils. That gives ℓ1 ≈ 70 as coded. Freezing rs at Ω̄ is legitimate (a constant nonzero row scaling does not change the zeros) and gives ℓ1 ≤ 3.34 and Lip ≤ 4.34 + L_ext + L_mix.
- Caveats:
  (1) Every number is for the discrete Nt=32 operator. C1 and C2 scale with ‖Dth‖ and ‖D2th‖, and ℓ1 is unbounded in the continuum without a gradient/D²θ slot in X.
  (2) The ‖·‖∞ norms are fp and need interval versions.
  (3) ℓ2 is [E] because it uses t1 from the old npy.
  (4) m1 = m2 = 0 holds only for the model DtN. The whole model-vs-exact Oseen DtN gap (the missing ω→ψ coupling, the q2 truncation, Laplace |m|) is unbounded and must go into L_ext/residual.
  (5) Minor inconsistency: the "as coded" §4a uses Λ_k(Ω̄−r), so that variant is r-dependent, contrary to the blanket "independent of r".
- Errors: none substantive.

## sqsys-resid-diagnose — ACCEPTED
- Referee re-ran sqres_loc.py (~3 s) and reproduced every number. |F|_inf=52.24 sits only in the k=0 psi outer (DtN) row (ir=63, it=28). That row holds 1-5e-10 of ||F||_2^2. The k=1 psi outer rows are 9.2e-4 / 8.6e-4 (Re/Im) and the k=2,3 psi outer rows are ~1e-8. Every other row (interior, wall, omega, D, phase) is <=3e-12.
- Verified: F_outer = (Lam_new - Lam_old) psi~_0(R) to 8.6e-13. So G(Lam_old) at the saved orbit is ~1e-12 in the outer rows, and the orbit is an exact (fp) zero of the pre-fix operator. The free-stream cancellation (the Lam sin th terms cancel for any Lam) is correct algebra.
- Referee extra check: Lam_new is correct on the modes tested. |Lam_new sin(m th) - m sin(m th)|_inf = 8e-13, 1.5e-12, 1.3e-10 for m=1,2,3. Lam_old is off by 1.07 even at m=1. So the new operator is the right one and the saved orbit is stale.
- Not verified: the file-timestamp story (00:09 vs 03:18) was not checked. The algebraic identity makes it unnecessary.
- Correctly declined: a Newton re-solve (no MORNING_RUNS entry was added). The homotopy Lam_t is a sound plan, but its convergence is not certain.
- Errors: none.

## kcv2-arc-lemma — ACCEPTED_WITH_CAVEATS (referee; kca_LEMMA.md, kca_check.py; no MORNING_RUNS entry, correctly)
- Re-ran kca_check.py (~5 s) and reproduced its output: s*=0.034849, m*=3.54271, and H(R,0)=95.9991/95.9977/95.9969 at the three grids.
- Math checked, Steps 1-5 [P] hold:
  - Step 1: rho>a(x)/2>=1 gives rho^{-1/2}<=1, so rhoK<=m(s).
  - Step 2: the monotone envelope m* is correct.
  - Step 3: dropping constraints on a nonnegative integrand is valid.
  - Step 4: F(tau)=m*(s(z1,tau)) and g(t)=a^{-3/2}b^{-1/2}1_{|y|<R} are both symmetric-decreasing in t, so the 1-D Hardy-Littlewood/Riesz inequality gives the x2->0 reduction.
  - Step 5: ds/dz1<=0, so H(x1,0) is nondecreasing in x1, and x1<=|x|<R.
  - The §1 correction (A1 part is 0.540 rho^{-1}) and the 0.86 = 2/sqrt(2rho0 e^2) sup are correct. Case A 14.8<=15.7 stands.
- Result: B1<=96.0 [P*]. Far-field total 117.2 G [P*], down from 258.
- Caveats:
  (1) H(R,0), s* and m* are float values, not interval-certified. The Riemann sum on a logspace grid has no rigorous error bound. It needs an enclosure, e.g. monotone upper sums using the monotonicity in r.
  (2) The target B1<=40 was NOT met. The worker's [E] evidence that the B1/B2 split itself costs roughly 57 vs ~21 is plausible but float-only.
  (3) The ~50 total from the refined weight is [E] only; the joint (x2, b(x)) argument is missing.
- Errors: none found.

## phase-row-scaling — ACCEPTED_WITH_CAVEATS
Referee checked phscal.md by hand. There is no MORNING_RUNS entry to review.
- Verified [P]: D²p = 0 and D²(D-row) = 0, so Z2 ≤ ‖A P_f‖·Lip. Y0, Z0 and Z2 do not depend on σ_p, because A_σ = A S⁻¹ and S acts on a row whose second derivative is zero. So σ_p only matters for the crude max-column ‖A‖ bound and for conditioning. The exact phase column is τ/κ. The s=π copy is at δ_π = 8ρn₁ + 16ρ³n₃, and (1−Z0)/Z2 ≤ r_u ≤ δ_π, which also gives the sanity check Z2 ≥ (1−Z0)/δ_π. Lip(w_Ω) is rescaled correctly.
- Arithmetic re-checked from the tabulated sups: ‖τ‖ = 4n₁ρ + 12n₂ρ² + 24n₃ρ³ = 142.8 + 38.3 + 7.9. δ_π = 285.6 + 5.3. The phase column is 31.5 (it would be 172 at σ_p = 1). The alignment ratio 0.042 is correct. All of these are consistent.
- Caveats: every number is a float grid sup without gradient seminorms, so it is a lower bound on the discrete norm only. The comparisons with ‖A‖ ~ 150, Z2 ≈ 750 and Z0 = 0.5 use figures from before the nspec weights. The w_Ω choice depends on ℓ₁ and m₁, which are OPEN. ⟨w*,Mτ⟩ (the size of the Ω row of A) is OPEN. None of these can be evaluated before x̄ converges (current |F| = 52). No errors found.

## wake-decay-remainder — ACCEPTED_WITH_CAVEATS (referee; wrem_REMAINDER.md; math only; no MORNING_RUNS entry, correctly)
- Re-evaluated all [N] constants from the closed forms: a1=3.0258, a2=1.9299, B_E=3.5231, B_D=3.6703, sqrt2*B_E=4.9825, sqrt2*B_D=5.1905, C_SL(2R,1e3,1e4,1e5)=91.30/39.38/12.21/3.837, 2*sqrt(302)=34.756. All match the report.
- Checked by hand: the DLMF 10.40(ii) step (the K1 remainder after one term is negative and the K0 remainder is positive, with l=1 >= nu-1/2) gives g_t(K1-K0) <= 1/(2t). Correct. Lemma E weight shift: 1+|x| <= (3+2/R)|z| when |z| >= R/2. Correct. Form B segment bound |x-ty| >= |x|-R >= |x|/2. Correct.
- Annulus max principle, checked adversarially: grad phi = (Re h, -Im h), so on r=R we have |v1| <= U+P and |v2| <= U+H. Then |u1| <= U+2P and |u2| <= U+2H, so |u| <= 2(U+P+H). The constant is right (I first suspected 2U+3(P+H), but the component-wise split gives 2). This step needs bounded harmonic/Oseen functions with limit 0 and zero pressure flux, both of which hold for linear Oseen with p(inf)=0.
- Caveats: (i) linear Oseen exterior model only; the Reynolds-stress volume term is not treated. (ii) The pressure normalisation p(inf)=0 has not been checked against the code. (iii) No boundary data (U, P, H, L_p, ||sigma||_1, ||u||_1 at R=100) has been evaluated or certified. (iv) The constants are float, not interval (eight trivial numbers). (v) The Hilbert-transform bound is plausible and standard in form, but the referee did not re-derive it line by line. (vi) The practical bound is Form A plus the annulus; the "2.353 F_eff + remainder" Form B is honestly shown to be worse at moderate r. No errors found.

## b0-at-Re50-bound — ACCEPTED_WITH_CAVEATS (referee; b50_B0.md, b50_k0.py; MORNING_RUNS b50_k0 APPROVED)
Verified [P]: provenance of b0=18.17 (k=0 line of b23sweep48.log, old scaled pair, steady base at Re_c, 64x48 R100) checked in the log. Identity J_50 = r(I+Q)J_c with r = Re_c/50 = 0.926889 re-derived (nu=2/Re, J = nu A + B): correct; Lemma 1 bound 18.17/r = 19.60 over (1-q) correct. The negative result (Neumann route needs ||B_c|| in the scaled discrete norm, which grows with grid refinement) is sound as a statement about that route.
Not verified: no analytic bound for b0(50) exists; b0(50) ≈ 20 (16-22) is a spectral heuristic [E] only (non-normality not controlled). The shift from mean flow to steady base and b^b (H-b) remain open, and they are the real blockers. Budget remark (Option II survives for b0 up to ~33) is arithmetic on [E] delta0.
Code: b50_k0.py diffed against b23sweep48.py, and the k=0 path is identical apart from the Re loop. Entry APPROVED as a cheap narrow certificate; note it does not decide Option II. No errors found.

## wake-k0-optionII-kappa4 — ACCEPTED_WITH_CAVEATS (referee)
Referee re-ran wk2_num.py (5 s) and redid the arithmetic independently. Everything reproduces: resonant coefficient 1e-16; int f3 = 1.5349900619 = sqrt(3pi)/2; int S3 H2 = 2 sqrt(pi/3), so beta = -1/(16 sqrt3) (the wk1 sign is right and wk0's "+" is wrong); the momentum identity int f4 = 2.67680655 holds to 5e-13; kappa4 grid value 0.967705 with enclosure [0.9677, 0.9746]; sup|f3| in [0.88839, 0.89025]; sup|f3'| in [0.77153, 0.77568]. Checked by hand: beta_eff = -1/(16 sqrt3) + m/(4a^2) = -1/(16 sqrt3) + nu/(2F) = -0.02180, B = 0.6531, sector-A order-4 remainder 0.02566, the eps3m omission cost 0.0199.
Verified, given H and F: the new third-order source piece eps3m and eps3nu (sympy residual 0); the S4 structure; the need for a phi4 flux companion; (c) momentum and energy balances independent of d (flux is R-independent and the d-with-wake term is -2dF/R^2 -> 0), so d must be bordered.
Caveats (rigor):
1. The enclosures are labelled [P-num] but are NOT rigorous. The Hermite-tail bound uses the quadrature Parseval defect on |eta| <= 13, which measures quadrature consistency, not the true coefficient tail of S for m > 200. The projections of the erf/F3 products are float quadrature without error bounds. Nothing bounds |eta| > 13 analytically. Treat kappa4 <= 0.9747 as [E-num, strong] until an interval or analytic tail bound is given.
2. The a^2 nu order-4 terms (including the linear-|eta| matching term from the phi2 pressure) are unsolved, estimated at 5e-4.
3. b0 = 18.2 is taken at Re_c, F = 1.4 is [E], and the Reynolds-stress mean correction (~0.005) is open, so b0*delta0 ≈ 0.47–0.75 is [E].
4. f4(0) = f3(0) and f4m(0) = -13/6 are unexplained. They are probably identities worth proving, since they would serve as a check.
No MORNING_RUNS entries were added by wk2, so there was nothing to review.
