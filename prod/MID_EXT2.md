# MID_EXT2 -- explicit H^2 extension {r>=1} -> R^2 and the tail->P-row coupling (item mid-extension, prefix mid_ext2_)
Pure mathematics. Only check run: a sympy check (a few seconds) of the Laplacian identity (L1) below, p=1,2: residual 0.

## Norms
D={|x|>=1}, B={|x|<1}, A={1/2<r<1}, Omega={1<rho<4}.  ||u||_{H2(D)}^2 := ||u||^2+||grad u||^2+||D^2u||_F^2 (L2(D)).
On R^2: ||g||_inf <= ||(1-Delta)g||_{L2(R2)}/(2 sqrt pi) <= (||g||+||Delta g||)/(2 sqrt pi)   (accepted in mid-norms).

## Construction
phi_p(x) = x|x|^{-(p+1)} (so rho=r^{-p}, same angle), p=1 (Kelvin inversion r->1/r), p=2 (r->1/r^2); both fix the unit circle.
chi(r) = 3s^2-2s^3, s=2r-1 on [1/2,1]; chi=0 for r<=1/2.  chi in C^1, piecewise C^2, chi(1)=1, chi'(1)=0,
|chi'| <= 3, |chi''| <= 24, |chi'/r| <= 6.
  Eu = u on D;   Eu = chi(r) [3 u(phi_1 x) - 2 u(phi_2 x)] on B.
Traces at r=1: value 3-2=1 times u; d_r: 3(-1)u_rho - 2(-2)u_rho = u_rho; tangential derivatives match trivially.
So Eu is C^1-matched across r=1 (for smooth u; density), both sides H^2 => Eu in H^2(R^2). Uses u only on Omega.

## Lemma (change of variables), v_p = u o phi_p on A
dx = J_p rho drho dtheta, J_p = p^{-1} rho^{-2-2/p} <= 1/p.  d_r v_p = -p rho^{1+1/p} u_rho, r^{-1}d_theta v_p = rho^{1+1/p}(rho^{-1}u_theta).
(L1)  Delta v_p = rho^{2+2/p} [ p^2 H_rhorho + H_thth + (p^2-1) u_rho/rho ],  H = Hessian of u in polar frame  [sympy-checked].
  p=1: Delta v_1 = rho^4 (Delta u)  (Kelvin);  p=2: Delta v_2 = rho^3 [4H_rr + H_tt + 3u_rho/rho].
Hence ||v_p||_A <= p^{-1/2}||u||_Omega;  ||d_r v_p||_A <= sqrt(p)||u_rho||;  ||Delta v_p||_A^2 <= p^{-1} sup_{1<rho<2^p} rho^{2+2/p} * ||[.]||^2:
  ||Delta v_1|| <= 4||Delta u|| <= 4 sqrt2 ||D^2u||;  ||Delta v_2|| <= 4 sqrt2 (sqrt17 ||D^2u|| + 3||grad u||).

## Theorem E (PROVED)
With V = 3v_1-2v_2:  ||V|| <= (3+sqrt2)||u|| = 4.414||u||;  ||V_r|| <= (3+2sqrt2)||grad u|| = 5.828||grad u||;
||Delta V|| <= 63.62||D^2u|| + 33.94||grad u||.
Delta(chi V) = chi Delta V + 2chi' V_r + (chi''+chi'/r)V  =>  ||Delta Eu||_B <= 132.5||u|| + 68.91||grad u|| + 63.62||D^2u||.
Totals: ||Eu||_{L2(R2)} <= 4.53||u||,  ||Delta Eu||_{L2(R2)} <= 132.5||u|| + 68.91||grad u|| + 65.04||D^2u||.
  ||(1-Delta)Eu||_{L2(R2)} <= C_E ||u||_{H2(D)},   C_E = 167.2   (Cauchy-Schwarz over the three seminorms; rounding up).
COROLLARY (the constant the coupling needs):
  ||u||_{L^inf(D)} <= C_inf ||u||_{H2(D)},  C_inf = C_E/(2 sqrt pi) <= 47.2.
Remarks: constants are crude (sup of rho-weights over the whole image annulus); rigorous, not optimal. Tunable by cutoff width
(narrower cutoff: smaller images/weights, larger chi''). Dominant term is chi''V on ||u||; if the tail norm weights L2 lightly
this is the term to optimise. Does NOT need u|_{r=1}=0; with Dirichlet data one could instead use odd reflection (only H^1 though).

## Tail -> P-row coupling (closes the GAP flagged in mid-norms item 5, modulo inputs I1-I3)
Advection of vorticity with div-free velocities: u.grad w = div(u w). Tail/P cross terms in the P rows are
  B(h) = div( U omega_h + u_h Omega ),  (U,Omega) = P-part (spectral orbit), (u_h,omega_h) = tail.
No-slip on r=1 for both U and u_h gives F.n = 0 there, so testing a P-row functional phi_j (smooth P basis / collocation kernel):
  <B(h), phi_j> = - <F, grad phi_j>,   F = U omega_h + u_h Omega,  no derivative ever falls on omega_h.
Pointwise in t:  |F| <= |U| C_inf ||omega_h(t)||_{H2(D)} + |Omega| C_inf ||u_h(t)||_{H2(D)}   (Corollary, C_inf <= 47.2).
Then |<B h, phi_j>| <= C_inf ( ||U grad phi_j||_{L1} ||omega_h||_{H2} + ||Omega grad phi_j||_{L1} ||u_h||_{H2} ).
Time: P/Q split in time only (mid-norms); per Fourier mode k the product is a convolution; with an l1_rho (Wiener, const 1, rho>=1)
norm in k one needs sum_k rho^|k| ||omega_{h,k}||_{H2}; from an l2-in-k tail norm this costs (sum_k rho^{2|k|} w_k^{-2})^{1/2} by C-S.
Result: ||P-row coupling|| <= C_inf * K_P * ||tail||_{H2},  K_P = max_j (||U grad phi_j||_{L1}+||Omega grad phi_j||_{L1}) * time factor.
REQUIRED INPUTS (not proved here, honest):
 I1 tail space must control omega_h and u_h in H^2(D) (i.e. psi_h in H^3, omega_h in H^2) -- Lemma 1 / L1H give H^1/H^2 of velocity;
    omega_h in H^2 is one derivative MORE than MID_LEMMA1 provides. If only omega_h in H^1: use instead ||omega_h||_{L^p}, p<inf
    (no L^inf) and pair with grad phi_j in L^{p'}: 2D H^1 -> L^4 (Ladyzhenskaya: ||f||_4^2 <= ||f|| ||grad f|| on R^2, then E at
    H^1 level, same construction, constants from (a),(b) only: ||Eu||_{H1(R2)} <= 19.6||u||_{H1(D)} crude: ||grad(chi V)|| <= 5.83||grad u|| + 13.24||u||). This AVOIDS the H^2
    requirement since the P-row is a weak (tested) row -- RECOMMENDED variant.
 I2 if P rows are sup-WEIGHTED (W^2 weights): need weighted tail control or K_P must absorb W^2 (phi_j decaying); U -> e1 at infinity,
    so ||U grad phi_j||_{L1} is finite only for decaying test functions phi_j. For pointwise-collocation P rows (delta functionals)
    the div form gives d(F) at a point -> needs grad omega_h again: GAP persists for collocation rows; use Galerkin/tested rows.
 I3 K_P numeric from spec_ basis (a quadrature of known smooth functions) -- a candidate for MORNING_RUNS only once the P-row
    representation is fixed; NOT proposed now (not certain it closes the gap until I1/I2 are settled).
MORNING_RUNS: none proposed.
