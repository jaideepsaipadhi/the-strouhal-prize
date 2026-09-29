# mid-prow-tested (mid_prow_): closing I2. P rows as tested rows, with a U->e1-safe weighted substitute
Status: pure mathematics. No computation run. No MORNING_RUNS entry (see sec. 6).
Builds on mid_cplh_COUPLING.md (K_P formulas) and the referee C3 on mid-extension (MIDDLE_LOG). Norms are those of MID_LEMMA1_v3.

## 0. The obstruction, stated precisely [PROVED]
The P/Q split is in time harmonics: P = {|k|<k0}, Q = tail {|k|>=k0}. The tail enters the P equations only through
N_k(v) = [div(U omega_h + v Omega)]_k, |k|<k0, with only 1<=|l|<=K contributing (l=0 gives k-l=k in P).
For v in X_Q, omega_h is only in L2(D), so N_k(v) is in H^{-1}, not in C^0. A pointwise (collocation) row delta_{x_i}(N_k(v)) is therefore
UNDEFINED, not merely unbounded: take omega_h = curl of v with a log-type singularity |ln|x-x_i||^{1/3} (in H^1, not in L^inf) and use a sequence of smooth approximations.
The collocation functional x -> N_k(v)(x_i) is unbounded on X_Q, so NO constant K_P exists for collocation or W^{2,inf}-sup rows.
Consequence: I2 cannot be closed by a lemma "collocation => bounded". It is closed only by changing the P-row representation (sec. 1). This is a requirement on the forward certificate.

## 1. Tested-row representation [PROVED]
Define the P rows for a finite family phi_j in Hdot^1(D) := {phi in H^1_loc(closure D): grad phi in L2(D)} (NO wall condition, NO pointwise decay):
  r_{j,k}(w) := <d_t omega + div(u omega) - nu Lap omega, phi_j>_k, with the flux part defined in WEAK form -int_D F_k . grad conj(phi_j), F = u omega.
Justification of the weak form for phi_j in Hdot^1 (this replaces "integration by parts at infinity"):
 (a) For phi in C_c^inf(closure D) (support possibly touching the wall): <div F, phi> = -int F.grad phi + wall integral of (F.n) phi, and F.n = 0 on r=1 because u = 0 there (U = v = 0). [mid_cplh_ sec. 1]
 (b) For F in L2(D), phi -> -int F.grad phi is continuous in the Hdot^1 seminorm. C_c^inf(closure D) is dense in Hdot^1(D) mod constants (standard truncation phi*chi(r/n) with the 2D log cutoff; ||grad||-error -> 0 since int_{n<r<n^2}|grad chi|^2 ~ 1/ln n). Constants are harmless: grad const = 0. So the weak row is the unique continuous extension. No behaviour of phi_j at infinity is needed beyond grad phi_j in L2.
 (c) The tail part of F is F_Q = sum_{1<=|l|<=K} (U_l omega_{k-l} + v_{k-l} Omega_l). F_Q is in L2 if U_l in L^inf and Omega_l in L4 (then v in L4 by Ladyzhenskaya with zero extension, mid_cplh_ H2b). So (b) applies.
The viscous and d_t parts of r_{j,k} involve only P harmonics (|k|<k0), so they carry no tail coupling. Their wall term nu int_{r=1} d_n omega_k phi_j is a P-internal quantity handled by the P certificate. It can also be removed by choosing phi_j = 0 on r=1; that is optional.

## 2. The U -> e1 issue dissolves [PROVED]
In the coupling, only U_l, Omega_l with 1<=|l|<=K appear (sec. 0). These are time-fluctuation harmonics, and U_l -> 0 at infinity: the mean U_0 -> e1 NEVER multiplies a tail quantity inside a P row.
Hence a_{jl} = || |U_l| |grad phi_j| ||_{L2} <= ||U_l||_{L^inf(supp phi_j)} ||grad phi_j||_{L2} is finite for EVERY phi_j in Hdot^1, including non-decaying ones (phi_j -> const).
Inside the P block itself, the term U_0 omega_P also pairs as int U_0 omega_P . grad phi_j <= ||U_0||_inf ||omega_P|| ||grad phi_j||. That is finite as well.

## 3. Explicit weighted substitute (if the certificate wants global, non-compact phi_j) [PROVED]
With weights w_j>0 and ||r||_P = max_{j,k} w_j|r_{j,k}| (mid_cplh_ sec. 3):
  ||P-rows(v)||_P <= K_P^grad ||grad v|| + K_P^{1/2} ||v||^{1/2}||grad v||^{1/2},
  K_P^grad = max_j w_j (sum_{l=1}^K ||U_l grad phi_j||_2^2)^{1/2} <= max_j w_j ||grad phi_j||_2 (sum_l ||U_l||_inf^2)^{1/2},
  K_P^{1/2} = 2^{1/4} max_j w_j (sum_l ||Omega_l grad phi_j||_{4/3}^2)^{1/2} <= 2^{1/4} max_j w_j ||grad phi_j||_2 (sum_l ||Omega_l||_{L4(supp phi_j)}^2)^{1/2}.
Hardy alternative (homogeneous): replace the second term by 2 max_j w_j (sum_l ||rho Omega_l grad phi_j||_2^2)^{1/2} ||grad v||, with rho = r(1+ln r).
It is finite for compactly supported phi_j. For global phi_j it needs rho|Omega_l| in L^inf, which the Oseen wake (rho Omega ~ ln x on the wake axis) does NOT give. So USE the L4 form for global phi_j (Omega_l in L4: wake |Omega_l| <~ x^{-1} on width x^{1/2} gives int |Omega|^4 ~ int x^{-7/2} dx < inf. This is ESTIMATED from the Oseen asymptotics and must be supplied by ff_/tail_).

## 4. Recommended concrete choice (makes K_P a finite, exactly computable quantity) [PROVED as formulas]
The P certificate uses the forward spectral space on 1<=r<=Rn (xi = ln r in [0,L]).
Take phi_j = p_n(xi) e^{i m theta} with the Shen-type radial basis p_n = T_n(s) - T_{n+2}(s) (s = 1 - 2xi/L). This vanishes at xi=0 and xi=L, so it is supported in r<=Rn and zero on the wall.
(i) Conformal invariance of the Dirichlet integral in log-polar coordinates (dx = e^{2xi} dxi dtheta, |grad|^2 = e^{-2xi}(d_xi^2 + d_theta^2)):
    ||grad phi_j||_2^2 = 2 pi int_0^L (p_n'(xi)^2 + m^2 p_n(xi)^2) dxi. This is an exact rational multiple of 1/L and L, with no metric weight.
    (Note: the test function uses the physical theta, not the wake-map phi. With the mapped phi, the Jacobian 1 - a cos phi of the map appears and must be bounded.)
(ii) Compact support in r<=Rn: only the interior orbit enters. There are no far-field constants and no U -> e1 question.
(iii) The exterior r>Rn equations are NOT P rows. They belong to the DtN/exterior block (MID_EXTERIOR, MID_COER_EXTERIOR) in the energy norm, which is already H^1-consistent.
Hence  K_P^grad <= max_j w_j ||grad phi_j||_2 * (sum_{l=1}^K sup_{r<=Rn}|U_l|^2)^{1/2}
       K_P^{1/2} <= 2^{1/4} max_j w_j ||grad phi_j||_2 * (sum_l ||Omega_l||^2_{L4(1<r<Rn)})^{1/2}   (or the L^inf x area^{1/4} bound; area^{1/4} = (pi(Rn^2-1))^{1/4} ~ 13.3 at Rn=100, lossy).
Sharper: keep the integrals a_{jl}, c_{jl} themselves (mid_cplh_ sec. 2).

## 5. Status of I2
- CLOSED (math): for tested rows with phi_j in Hdot^1(D), including non-decaying ones, the coupling is bounded with the explicit K_P above. The "decaying phi_j" hypothesis of C3 is NOT needed. grad phi_j in L2 suffices, because U_0 -> e1 never meets the tail.
- NOT closable (PROVED impossible, sec. 0): collocation / pointwise-sup P rows. The forward P certificate must be stated as a Petrov-Galerkin system on tested rows (sec. 4), or the certificate must bound its P-block inverse from the tested-row norm. A collocation certificate with a separate collocation->Galerkin consistency estimate is acceptable only if that estimate is applied to P-functions (smooth), never to the tail input.
- Requirement passed to the forward team: the P-block inverse bound must be measured with the tested-row norm ||r||_P = max_{j,k} w_j|r_{j,k}| (or its l2 version). The w_j should be chosen as w_j ~ 1/||grad phi_j|| so that K_P is O(1) in the orbit norms.

## 6. Which K_P quadrature would be certain to close the gap, and why none is proposed now
The quadrature that is CERTAIN (given its inputs) is the following:
  input: a saved RIGOROUS enclosure of the orbit harmonics U_l, Omega_l (l=1..K) on 1<=r<=Rn, as finite Chebyshev(xi) x Fourier(theta) coefficient arrays plus an L^inf defect radius eps_l;
  compute: sup|U_l| <= sum|coefficients| + eps_l (|T_n|,|e^{im theta}| <= 1, pure summation in interval/rounded-up arithmetic), the same for |Omega_l|,
  ||grad phi_j||_2 from the exact formula 4(i), then K_P^grad, K_P^{1/2} by sec. 4.
  Cost: milliseconds. Output: two numbers.
Why it is NOT proposed now:
 (1) No rigorous orbit enclosure exists. Only FD orbits exist (orbit_Re50_*_K3.npy, K=3, FD not spectral, no defect radius), and the spectral orbit run was REJECTED by the referee.
 (2) The weights w_j and the test family are not fixed until the forward P certificate is rewritten in tested form (sec. 5).
Without (1) and (2), the output would be an estimate that closes no gap. Per the standing direction, no MORNING_RUNS entry is proposed. The formulas above make the future run trivial and certain once (1) and (2) exist.
