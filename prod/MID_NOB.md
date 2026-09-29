# MID_NOB: round-7 steps re-checked in the b-free space X' = a+c+d+e (item mid-divcert-nob, prefix mid_nob_)
Pure mathematics. The only run was a few-second numpy check of s_n/h_n (below) for n = 0..80.
No MORNING_RUNS entry. No small computation closes a gap here: every remaining number needs xbar (the spectral orbit).
Inputs: MID_DIVCERT Thm 4.2 (Y', X'), ROUTE_B_RESIDUAL r7 items 8-10 + "Lipschitz", NK_ASSEMBLY §1-2, ASM_YNORM §2-3, MID_NORMS N5, MID_L1H, NIGHT_LOG (E_ts^fin chain), referee caveats 1-5 on mid-divform-cert.

## 0. Inventory: every place b = sum rho^|k| sup W^2|grad omega_k| (or a Bernstein/Markov factor standing in for it) was used
| # | step (source) | used b how | verdict |
|---|---|---|---|
| S1 | r7 "Lipschitz": Lip(F) <= 2 C_BS C_grad (ROUTE_B_RESIDUAL l.215) | u.grad omega needs grad omega | b-FREE REPLACEMENT (§1) |
| S2 | NK_ASSEMBLY §1: "fixed-point form alone costs Bernstein ~N"; Z2 = 2(C_BS+1)||A|| | same | b-FREE, Z2 improved (§1) |
| S3 | r7 item 9: ||B|| <= ||grad xbar||_inf * Bernstein(sqrt N_fin); NIGHT_LOG E_ts^fin = W_max^3 sqrt(N)/sqrt(lam_min)/Wc^3 | t->s embedding into sup rows | REDESIGNED: no embedding needed (§2) |
| S4 | MID_NORMS N5: ||C|| via ||vbar_j.grad omega_P||_L2 <= ||vbar_j||_inf 1.905 b_P | b_P | b-FREE (§3) |
| S5 | MID_NORMS N5: Markov ||d_xi p|| <= N^2 ||p|| to control grad omega on the span | b on finite span | DROPPED (not needed once S1-S4 are b-free) |
| S6 | Mixed P/Q nonlinear terms (ASM_THEOREM R4; never written) | implicit | NEW b-free bound (§4) |
| S7 | DtN omega-rows (Y4) linear part d_r omega - Lam_k omega | looked like it needed b | b never sufficed; graph norm (§5) |
| S8 | Residual ||F(xbar)||_Y, rho-bar Bernstein-ellipse enclosures (r5, ASM_THM_RHO) | grad of the ORBIT, not of the ball | UNAFFECTED |
| S9 | "F(x)=0 in X' is a Navier-Stokes solution" | implicit regularity | PROVED by bootstrap (§6) |
Nothing in round 7 needs b. Two steps are redesigned (S3, S6), one is dropped (S5).

## 1. S1, S2: Lipschitz and Z2 in X' -> Y' [PROVED given L_DtN]
X' = a+c+d+e + |D| + graph terms (ASM §8.2 with Y' in place of Y). Y' = MID_DIVCERT Thm 4.2 (vorticity rows k != 0: inf sup W^2|G| + sup W^3|h| over g = div G + h; k = 0: ASM §9.2).
F is quadratic: F(x) = L0 x + B(x,x) (+ affine rows). So DF(x) - DF(y) = B(x-y, .) + B(., x-y), and Thm 4.2 gives, for the interior rows,
  ||DF(x) - DF(y)||_{X'->Y'} <= 1 * ||x-y||_{X'}  (NOT 2: Thm 4.2 already bounds the symmetrized sum).
Adding the DtN rows (ASM_YNORM §3, which uses only c and d, so it is b-free):
  Lip' := max(1 + l1 + m1, l2 + m2, 1),  Z2' := Lip' * a',  a' := ||A||_{Y'->X'}.
Radii condition: (1 - Z0)^2 > 2 Z2' Y0, Y0 = ||A F(xbar)||_{X'} <= a' ||F(xbar)||_{Y'}.
Compared with NK_ASSEMBLY (Z2 = 2(C_BS+1)||A||, about 10||A||), this removes C_BS (a carries W|grad psi| directly) and the factor 2: indicative Z2' ~ a' if l1+m1 is small (l1 ~ 1 is an ESTIMATE, m1 MISSING, as before).
Why NK_ASSEMBLY's "fixed-point form alone costs Bernstein ~N" no longer applies: there the derivative had to come out of A in the sup scale. Here it goes into the data space: J(psi,omega) = div(omega grad^perp psi) is an element of Y' with flux norm <= product of zero-order seminorms. A: Y' -> X' only has to be bounded, which is the continuum-consistent statement (second-order operator, order -1 data, zero-order output; Lemma 4.1 forbids only a first-order output). [PROVED]
Caveat (inherited, MID_DIVCERT referee caveat 1): a' is computed from ALL columns with the beta_hat weights; it is not the old a.

## 2. S3 redesign: tail -> P coupling without any t->s embedding [PROVED]
Round 7 needed ||B||_{t->s}, i.e. tail data put INTO the sup-weighted P data norm. That needs H^1 -> L^inf (false in 2D; NIGHT_LOG) or Bernstein on a finite span (the tail is not one).
Redesign: the Schur closure only needs the product 𝒜^-1 ℬ (MID_DIVCERT §3: Green-row form). Measure it directly on tested rows; ℬ never needs a norm of its own.
For P = Galerkin/ultraspherical rows with test functions psi_i = psi_{n,m} (MID_DIVCERT §1, vanishing at xi = +-1), vorticity form of the band coupling (time-only split, 1 <= |l| <= K, tail harmonic j = k-l):
  l_i(ℬ h) = - ∫ ( omega_{h,j} Ubar_l + Omegabar_l u_{h,j} ) . grad psi_i dx.
Hence, with the velocity-H^1 tail norm of MID_L1H (||omega_h|| <= sqrt2 ||grad u_h||):
  |l_i(ℬ h)| <= beta_i^(1) ||h||_t,  beta_i^(1) := ( sum_l [ 2 ||Ubar_l |grad psi_i| ||_{L2}^2 + ||Omegabar_l |grad psi_i| ||_{L2}^2 ] )^{1/2}  (Cauchy-Schwarz over l and j),
  ||𝒜^-1 ℬ||_{t -> X'_P} <= g_B^(1) := max_o sum_{i in band} |o(A^-1 e_i)| beta_i^(1).
**Lemma 2.1 [PROVED; numerically sanity-checked].** For M = r^2, theta = phi, L = ln R:
  |d_r psi_{n,m}| <= 8/(pi^2 L^2 r),  r^-1 |d_theta psi_{n,m}| <= (4|m|/(pi^2 L r)) * (s_n/h_n),  s_n/h_n <= 4/pi,
where s_n := max (1-xi^2)^{3/2}|C_n^(2)|. So ||grad psi_{n,m}||_inf <= (4/(pi^2 L))(2/L + 4|m|/pi), uniform in n.
Proof: by (R), |d_xi(w C_n)| = ((n+1)(n+3)/2)|sin((n+2)t)| <= (n+1)(n+3)/2; with h_n = pi(n+1)(n+3)/8 and mu = 2/L this gives |d_xi psi| <= 2mu/pi^2, and d_r = (2/(L r)) d_xi. For s_n: w C_n vanishes at both ends, so |w C_n| <= half its total variation = ((n+1)(n+3)/4) I_n with I_n <= 2; hence s_n/h_n <= 2 I_n/pi <= 4/pi. ∎
Numerical check (few seconds): s_n/h_n = 0.849, 0.413, 0.181, 0.107, 0.058, 0.030, 0.0155 at n = 0,1,5,10,20,40,80 (all < 4/pi = 1.273; it actually decays like 1/n).
Consequences:
- beta_i^(1) is a quadrature of known functions and is bounded uniformly in n (the |m| growth is compensated by the A^-1 columns, as in MID_DIVCERT §2).
- This REPLACES the L^4 route and its beta_i^(2) (referee caveats 2 and 3): no second derivative of psi_i, no L^4 Sobolev constant 2^{1/4}, no extension constant C_ext = 19.6 (all integrals are on D_R, where psi_i lives).
- Closure: theta'' = g_B^(1) * d * c' < 1, B_P = (a' + g_B^(1) d)/(1 - theta''), B_Q = d(1 + c' B_P).
- It also removes the old ||grad omegabar||_inf factor: only Ubar_l and Omegabar_l (zero order) of the orbit appear.

## 3. S4: finite -> tail coupling [PROVED]
𝒞 p = Q div(Ubar_l ⊗ u_p + u_p ⊗ Ubar_l) in velocity H^-1 (MID_DIVCERT §5):
  ||𝒞||_{X'_P -> H^-1} <= c' = 2 sum_{l=1}^K ||W^-1 Ubar_l||_{L2(D)} * a.
Only a (sup W|grad psi|) is used. The old N5 bound with b_P is not needed. If the tail equation is posed in vorticity form instead, use div(Ubar_l omega_p): ||Ubar_l omega_p||_{L2} <= ||Ubar_l||_inf * 1.905 * sup W^2|omega_p| <= ||Ubar_l||_inf * 1.905 * d/|p| (p != 0) — also b-free.

## 4. S6: mixed P/Q nonlinear terms (needed for Z2 on X = X'_P ⊕ tail) [PROVED]
Norm ||x|| = max(||Px||_{X'}, kappa ||Qx||_t). Bilinear pieces, all with tested rows / H^-1 duality, no b:
- (Q,Q) -> tail: ||div(u⊗v)||_{H^-1} <= ||u||_{L4}||v||_{L4} <= sqrt2 ||u||_{H1}||v||_{H1} (Ladyzhenskaya with zero extension across the wall; across r = R the H^1 extension constant is needed ONLY here — or use the D_R Gagliardo-Nirenberg constant).
- (P,Q) -> tail: ||u_P ⊗ v_Q||_{L2} <= sup|u_P| ||v_Q||_{L2} <= a ||v_Q||_{L2} (W >= 1).
- (Q,Q) -> P rows: |l_i(div(omega u))| <= ||grad psi_i||_inf ||omega||_{L2} ||u||_{L2} <= ||grad psi_i||_inf sqrt2 ||grad u|| ||u|| (Lemma 2.1 bound on grad psi_i).
  Note: the velocity form ∫(u⊗v):grad grad^perp psi_i would need grad grad psi_i in L2, which FAILS ((1-xi^2)^{-1/2} at the ends). The vorticity form is the correct one.
- (P,Q) -> P rows: |∫ omega_P u_Q . grad psi_i| <= ||grad psi_i||_inf ||W^-3||_{L2(D_R)} d ||u_Q||_{L2}; |∫ omega_Q u_P . grad psi_i| <= ||W^-1 grad psi_i||_{L2} a ||omega_Q||_{L2}.
  ||W^-3||_{L2(D)}^2 <= ∫ W^-4 <= 2pi/sqrt3 (MID_NORMS). ||W^-1||_{L2(D_R)}^2 = ∫_1^R 2pi r/((1+r) sqrt(1+2r)) dr (exact angular integral 2pi/sqrt(1+2r)); it is O(sqrt R), finite.
Every piece is a product of zero-order seminorms times a known quadrature, so Lip on the mixed space is explicit and b-free. [PROVED; numbers need xbar]

## 5. S7: DtN omega-rows [PROVED observation]
Row (Y4) = d_r omega_k - Lam_k(Omega) omega_k at r = R. Its linear part contains d_r omega (and Lam_k is order 1), so it is not bounded X' -> Y4 — but it was not bounded X -> Y4 with b either (Lam_k is order 1 on the trace). It is an affine row: put ||d_r omega_k - Lam_k(Omegabar) omega_k||_{Y4} into the graph part of X' (as Y3 already is). The Omega-dependent part [Lam(Omega) - Lam(Omegabar)] omega is what enters Lip, via l1, l2 (ASM_YNORM §3), which uses only c, d. Action for asm_: state the Y4 graph term explicitly in the X' definition.
Also: define the omega-components of X' as weighted CONTINUOUS functions (closed subspace of weighted L^inf), so the trace t_k(omega) <= sup W^3|omega_k| is a restriction. A maps Y' into this space (div(L^inf) data -> W^{1,p}_loc ⊂ C^alpha on the continuum; polynomials on the finite block).

## 6. S9: a zero in X' is a classical solution [PROVED, standard]
F(x) = 0 in Y' means the vorticity equation holds in distributions on D_R x T with u = grad^perp psi in L^inf (a) and omega in L^inf (d, e). Linear parabolic equation with bounded divergence-free drift: omega in C^alpha (De Giorgi-Nash / Hölder theory, divergence form since u.grad omega = div(u omega)); then u in C^{1,alpha} (Biot-Savart), then Schauder gives omega in C^{2,alpha}, and bootstrap to C^inf in the interior and up to the wall (smooth boundary, no-slip rows). The Wiener norm with |k| weight (d) gives time regularity. So nothing is lost by dropping b.

## 7. Status
| piece | status |
|---|---|
| Inventory S1-S9 of b / Bernstein uses in round 7 + NK_ASSEMBLY + N5 | DONE |
| Lip' = max(1+l1+m1, l2+m2, 1) on X' -> Y'; Z2' = Lip' a' (factor 2 and C_BS removed vs NK_ASSEMBLY) | PROVED given l1, m1, l2, m2 (m1 still MISSING, l1 ESTIMATE) |
| Tail -> P via tested rows, g_B^(1) with beta_i^(1); replaces round-7 Bernstein sqrt(N_fin), E_ts^fin, and the L^4 route (beta^(2), C_ext) | PROVED |
| Lemma 2.1: ||grad psi_{n,m}||_inf <= (4/(pi^2 L))(2/L + 4|m|/pi), uniform in n | PROVED (numerically sanity-checked) |
| 𝒞 with a only | PROVED |
| Mixed P/Q Lipschitz pieces | PROVED structure; the r = R extension constant is needed only for (Q,Q)->tail L^4 |
| Y4 DtN linear part must be a graph term of X' | PROVED observation; action for asm_ |
| Regularity of a zero in X' | PROVED (standard citations) |
| All numbers (a', g_B^(1), beta_i^(1), c', Ubar_l norms) | MISSING: need xbar |
