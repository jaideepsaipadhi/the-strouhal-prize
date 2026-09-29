# mid-coupling-divform (mid_cdf_): the finite-to-tail coupling C in divergence form

Status: pure mathematics. No computation run and no MORNING_RUNS entry.
Reuses: MID_COER_SCHUR (F1)-(F6), MID_L1H / mid_n53_LEAF (tail inverse constants), MID_DTN_TRANSFER (Lambda_k, equivalence (a)), MID_EXTERIOR (the mean flow cannot be cut).

## 0. Setting
- Linearize about xbar = U(t,x) = U_0(x) + Utilde, where Utilde = sum_{1<=|l|<=K} U_l(x) e^{i l Om t}, U_{-l} = conj(U_l), and K = 8 (ROUTE_B_RESIDUAL).
- The split is time-only: P = harmonics |k| < k0, Q = harmonics |k| >= k0. We assume k0 > K (k0 is 36-40).
- The tail space is H := L2_T H^1_{0,sigma}(D), with D the FULL exterior {r>1}. Its data norm is ||f||_{H'} = sup <f,phi>/||grad phi||. This is the homogeneous "||A^{-1/2}Pf||" of MID_L1H.
- C := Q L P, where L v = d_t v + nu A v + P_Leray[(U.grad)v + (v.grad)U].

## 1. Structure: what is actually in C [PROVED]
- (S1) The operators d_t, nu A and B_0 (the U_0 part) preserve each time harmonic, so Q(.)P = 0 for them (MID_COER_SCHUR F2). **C = Q Btilde P**, where Btilde v = P_Leray[(Utilde.grad)v + (v.grad)Utilde].
- (S2) **Pressure contributes zero.** The tests are phi in H^1_{0,sigma}, so <grad p, phi> = -int p div phi = 0. P_Leray does not increase the H' norm, because H' is a supremum over the divergence-free tests only.
- (S3) **Wall boundary terms are zero.** phi = 0 and Utilde = v = 0 at r = 1.
- (S4) **DtN rows contribute zero to C.** On the full exterior there is no outer boundary. In the truncated form, Lambda = (+)_k Lambda_k is built about the steady U_0 (MID_DTN_TRANSFER), so it is block-diagonal in k and Q Lambda P = 0.
  - Caveat: equivalence (a) of MID_DTN_TRANSFER holds only if Utilde on r > R is kept. It must stay in the volume term over all of D. Dropping it makes a DtN DEFECT, which is a Z-term (MID_EXTERIOR K_B(R)) and not part of C.
  - If C is instead measured on D_R with tests that do not vanish at r = R, the div form leaves int_{r=R} phi.(M n). That boundary term is exactly the r > R volume part. **Measure C on D; do not measure it on D_R.**
- (S5) **Harmonic selection.** (Q Btilde P v)_k = sum_l Btilde_l v_{k-l}, with |k| >= k0 and |k-l| < k0.
  - Since k0 > K, k and k-l have the same sign. So k >= k0 uses only l >= 1, and k <= -k0 uses only l <= -1.
  - Only v_j with k0-K <= |j| < k0 enter, and only tail harmonics k0 <= |k| < k0+K are hit.
  - The positive and negative parts act on disjoint, orthogonal harmonic sets. By a Schur test on the Toeplitz block (row and column sums <= sum_{l=1}^K c_l), **||C|| <= sum_{l=1}^K ||Btilde_l||**, where the sum runs over positive l only and each l is counted once. This is half of the two-sided sum sum_{l != 0}.

## 2. Every term in C is in divergence form, with constant 1 [PROVED]
Let v be divergence-free with v = 0 on the wall, U = U_l, and phi in H^1_{0,sigma}(D).
- (D1) (U.grad)v + (v.grad)U = div M, with M = v(x)U + U(x)v. This uses div U = div v = 0.
- (D2) <div M, phi> = -int M : grad phi. M is symmetric, so this equals -int M : D phi, where D phi = sym grad phi.
- (D3) Since div phi = 0 pointwise, int (v.U) I : D phi = 0. So M may be replaced by M' = M - (v.U)I. The eigenvalues of M are v.U +/- |v||U|, so |M'|_F = sqrt2 |v||U|.
- (D4) ||D phi||^2 = (1/2)||grad phi||^2 + (1/2) int d_i phi_j d_j phi_i, and the last integral equals int (div phi)^2 = 0 for phi in H^1_0. So ||D phi|| = ||grad phi||/sqrt2.
- Hence **|<Btilde_l v, phi>| <= || |U_l||v| ||_{L2} ||grad phi||**, with constant 1.
  - This improves MID_COER_SCHUR F5 (sqrt2) and F6 (2).
  - (D3)+(D4) also apply to the Hardy form in F6. That constant 4 becomes 2 (D5 below).
- (D5) Two ways to finish the bound:
  - **inhomogeneous:** || |U_l||v| || <= ||U_l||_inf ||v||.
  - **homogeneous:** by the Hardy inequality F4 (||v/rho|| <= 2||grad v||, rho = r(1+ln r)), || |U_l||v| || <= 2||rho U_l||_inf ||grad v||.
    - This needs sup rho|U_l| < infinity. For l != 0 the Oseen gamma_l has Re > 0 (MID_DTN_TRANSFER C1), so U_l decays exponentially downstream and like an Oseen dipole elsewhere. The sup is finite [PLAUSIBLE; the value is MISSING].
- (D6) **Vorticity rows** (if the tail is carried as omega): C_omega v = div(Utilde omega_v + v Omegatilde). The wall flux (U omega + v Omega).n vanishes because U = v = 0 there, so no test BC is needed.
  - ||C_omega v||_{Hdot^-1} <= alpha ||omega_v|| + beta ||v||, where ||omega_v|| = ||grad v|| for H^1_0 divergence-free v, and beta := sum_{l=1}^K ||Omega_l||_inf.

## 3. The constants for N5.5
Write alpha := sum_{l=1}^K ||U_l||_{L^inf(D)}, alpha_rho := sum_{l=1}^K ||rho U_l||_inf and gamma := sum_{l=1}^K ||grad U_l||_inf (Frobenius). Every sum is over positive l only, for the complex amplitude U_l. For a real amplitude A_l = 2|U_l|, use (1/2) sum A_l.
- **(C-H')** ||C||_{H^1 -> H'} <= min(alpha ||v||, 2 alpha_rho ||grad v||).
  - Per unit of the full H^1 norm, <= alpha. Per unit of the homogeneous norm, <= 2 alpha_rho.
  - Pressure, wall and DtN contributions are 0 (S2-S4).
- **(C-L2)** ||C v||_{L2} <= alpha ||grad v|| + gamma ||v|| <= (alpha + gamma)||v||_{H^1}.
  - Proof: P_Leray and Q are L2 contractions and |(U.grad)v| <= |U||grad v|_F; then Schur (S5).
  - Homogeneous version: <= (alpha + 2 gamma_rho)||grad v||, with gamma_rho = sum ||rho grad U_l||_inf.
- **Products for N5.5** (inverse constants from mid_n53_LEAF, all INDICATIVE):
  - Tail output in L2: pi_{H'} = C_s alpha and pi_{L2} = (C_f/m)(alpha + gamma).
    - At k0=36: C_s = 59.5 and C_f/m = 4.27 (ratio 13.9).
    - At k0=40: C_s = 18.1 and C_f/m = 1.27 (ratio 14.3).
  - Tail output in H^1: K_grad alpha versus (ii)(alpha + gamma).
    - At k0=36: 525 vs 37.4 (ratio 14.0).
    - At k0=40: 177 vs 12.1 (ratio 14.6).
  - **Decision rule [PROVED as an inequality]:** the H^-1 route gives the smaller product iff gamma/alpha > r(k0) - 1, where r is about 13.9-14.6. That means **gamma > ~13 alpha** at k0 = 36-40.
  - **Indicative verdict [ESTIMATED, not verified]:**
    - Old FD orbit: |omega_1| = 1.25 and |omega| <= sqrt2 |grad U|, so gamma >= ~0.9 for l = 1.
    - sup|U_1| is at least ~0.2-0.4 (0.185-0.37 at r = 25 alone), so gamma/alpha is about 2-6, far below 13.
    - **The L2 route is expected to win by about 3-5x.** The H^-1 route pays ~14x in D^-1 and gains only the factor (alpha+gamma)/alpha in C.
    - The H^-1 route stays useful when B (tail to finite) must be measured in div form (MID_DIVCERT). It is also the only route when the tail output norm has no L2 control of grad U-type terms.
- Note: the whole product also carries ||B|| and ||A^-1||, and those depend on the same choice. The rule above compares only the D^-1 C factor, which is what was asked. N5.5 must use the full product.

## 4. Verified vs estimated
- PROVED:
  - S1-S5, including that pressure, wall and DtN add zero, the one-signed harmonic selection, and the Schur sum over positive l only.
  - D1-D6, including the constant-1 div-form bound (improving sqrt2/2), the Hardy variant with constant 2, and the vorticity form with no wall term.
  - The (C-H') and (C-L2) formulas and the decision rule.
- PLAUSIBLE: alpha_rho < infinity (exponential decay of U_l for l != 0). A proof needs the orbit's far field (MID_EXTERIOR).
- ESTIMATED: gamma/alpha ~ 2-6 from old FD data, so the L2 route wins.
- MISSING: rigorous alpha, gamma, alpha_rho and beta. These are orbit sup norms over ALL of D, including r > R, and they come from the spectral orbit plus the exterior representation (forward team, tail_/ff_).

## 5. What remains
1. Rigorous values of alpha, gamma and alpha_rho for U_l, l = 1..8, on the full exterior. For r > R these need the Oseen/DtN representation of U_l (MID_EXT_DEBYE, MID_EXTERIOR).
2. The Z-defect if the forward code drops Utilde in r > R (S4 caveat).
3. The N5.5 full product with the matching ||B|| (MID_DIVCERT / MID_NORMTRANSFER).
