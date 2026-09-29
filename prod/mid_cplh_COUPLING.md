# mid-coupling-holder (mid_cplh_): tail -> P-row coupling via Holder pairings
Status: pure mathematics. No computation run. No MORNING_RUNS entry: every quantity below is a formula; the numerical inputs (orbit/test-function norms) are forward-team outputs, and no small run is certain to close a gap yet.
Implements referee comments C1/C2 on mid_cdf_ (MIDDLE_LOG, mid-coupling-divform review).

## 0. Norms (exactly those of MID_LEMMA1_v3)
- Tail: v in X_Q, velocity, H^1_0 div-free, v=0 on wall; time norm ||g||^2 = (1/T)int ||g(t)||^2_{L2(D)} dt = sum_m ||g_m||^2 (Parseval, harmonics m, |m|>=k0).
- Tail quantities used: ||v||, ||grad v|| (both components of ||v||_X; ||grad v||^2 <= ||Av|| ||v||).
- omega_h := curl v. For v in H^1_0 div-free: ||omega_h|| = ||grad v|| exactly (int|grad v|^2 = int|curl v|^2 + int (div v)^2).
- Orbit: U = U_0 + sum_{1<=|l|<=K} U_l e^{il Om t}, Omega_l = curl U_l, K = 8, k0 > K.

## 1. P-row representation (Galerkin/tested rows; pointwise rows excluded, see sec. 5)
Vorticity P rows: for test functions phi_j (j in finite index set J, phi_j in W^{1,inf}_loc, grad phi_j in L2 with the weights below) and harmonic |k| < k0:
  r_{j,k}(v) := < [div(U omega_h + v Omega)]_k , phi_j > = - int_D ( sum_l U_l omega_{k-l} + v_{k-l} Omega_l ) . grad conj(phi_j).
Wall term (U omega_h + v Omega).n = 0 since U = v = 0 on r=1: no test BC needed [PROVED]. Only |k-l| >= k0 contributes (P-to-Q selection as mid_cdf_ S5): l has the sign of k, 1<=|l|<=K, and only |k| >= k0-K are hit [PROVED].
P-row norm: ||r||_P := max_{j,k} w_j |r_{j,k}| (sup-weighted, weights w_j>0 from the certificate). l2 variant in sec. 4.

## 2. Pairings [PROVED]
(H1) omega_h term, L2 x L2, NO extension:  |int U_l omega_m . grad phi_j| <= ||omega_m||_{L2} a_{jl},  a_{jl} := || |U_l| |grad phi_j| ||_{L2(D)}.
(H2) v Omega term, three interchangeable options:
  (H2a) L2 x L2 (tail norm contains ||v||):  <= ||v_m|| b_{jl},  b_{jl} := || Omega_l grad phi_j ||_{L2(D)}.
  (H2b) L4 x L4/3:  <= ||v_m||_{L4} c_{jl},  c_{jl} := || Omega_l grad phi_j ||_{L4/3(D)}.
       Ladyzhenskaya WITHOUT the 19.6 extension: v in H^1_0(D) extended by 0 into the disk is in H^1(R^2) with identical norms. Apply ||f||_4^4 <= 2||f||^2||grad f||^2 (R^2) to f = |v_m| (|grad|v_m|| <= |grad v_m|_F, a.e.): ||v_m||_4^2 <= sqrt2 ||v_m|| ||grad v_m||. The 19.6 H^1-extension constant is only needed if the tail were not zero on the wall; here it is superseded.
  (H2c) homogeneous (Hardy, MID_COER_SCHUR F4, ||v/rho|| <= 2||grad v||, rho = r(1+ln r)):  <= 2||grad v_m|| h_{jl},  h_{jl} := || rho Omega_l grad phi_j ||_{L2(D)}.
       For localized phi_j (supp in r<=R_j) h_{jl} <= R_j(1+ln R_j) b_{jl}.

## 3. K_P [PROVED as inequality]
Time sum: for fixed (j,k), Cauchy-Schwarz over l (at most K terms, distinct m = k-l):
  |r_{j,k}| <= sum_l a_{jl}||omega_{k-l}|| + sum_l b_{jl}||v_{k-l}||
            <= A_j ||grad v|| + B_j ||v||,   A_j := (sum_{l=1}^K a_{jl}^2)^{1/2}, B_j := (sum_{l=1}^K b_{jl}^2)^{1/2}
(used sum_m ||omega_m||^2 = ||omega_h||^2 = ||grad v||^2; the sum over l is one-signed, so a_{jl} for l>0 suffices; for l<0, |U_{-l}|=|U_l|).
Hence
  **||P-rows(v)||_P <= K_P^grad ||grad v|| + K_P^0 ||v||,  K_P^grad := max_j w_j A_j,  K_P^0 := max_j w_j B_j.**
  In ||v||_{H1} := (||v||^2+||grad v||^2)^{1/2}: K_P <= max_j w_j (A_j^2+B_j^2)^{1/2}.
Variants replacing the B term:
  (L4) B_j||v|| -> 2^{1/4} C_j ||v||^{1/2}||grad v||^{1/2},  C_j := (sum_l c_{jl}^2)^{1/2}  (C-S: sum_m||v_m||_4^2 <= sqrt2 ||v|| ||grad v||).
  (Hardy, homogeneous) K_P^hom := max_j w_j (A_j + 2 H_j), H_j := (sum_l h_{jl}^2)^{1/2}, bound K_P^hom ||grad v||.
Useful crude upper bounds: a_{jl} <= ||U_l||_inf ||grad phi_j||, b_{jl} <= ||Omega_l||_inf ||grad phi_j|| (both L2 norms of grad phi_j over D).
In terms of the X_Q graph norm: ||grad v|| <= ||Av||^{1/2}||v||^{1/2} <= ||v||_X /sqrt2... (use ||grad v|| <= (||Av||+||v||)/2 <= ||v||_X/sqrt2).

## 4. l2 row norm
If ||r||_P := (sum_{j,k} w_j^2 |r_{j,k}|^2)^{1/2}: Schur on the Toeplitz block (mid_cdf_ S5) gives K_P^grad <= (sum_j w_j^2 (sum_l a_{jl})^2)^{1/2} (and same with b), i.e. l1 in l instead of l2; the sup-row form of sec. 3 is sharper for sup norms.

## 5. Scope / caveats
- PROVED: sec. 1-4 (wall term zero, selection, all pairings, Ladyzhenskaya via zero extension, K_P formulas).
- Gap closed: mid_cdf_ item I1 (L^inf/H^2 route and extension constant) is not needed; tail needs only ||v||, ||grad v|| (MID_LEMMA1 components).
- STILL a gap (unchanged, genuine): pointwise-collocation or W^2-sup-weighted P rows are NOT covered (would need omega_h in L^inf). The forward certificate must use tested rows with grad phi_j in L2 (weighted by |U_l|, |Omega_l|); if its rows are collocation, a conversion lemma is needed.
- MISSING numbers: a_{jl}, b_{jl} (or c, h) for the actual phi_j and U_l, l=1..8, over ALL of D (far field needs MID_EXTERIOR/ff_). If phi_j are compactly supported in r<=R, only the interior orbit is needed: a finite quadrature, but its rigor depends on the forward orbit enclosure, so no run is proposed now.
