# ASM_R7_PARITY (item asm_r7_parity): the S-reflection convention. Pure math plus reading symmetry.py (read only). Nothing was run.

## 1. Derivation
Take the reflection y -> -y (theta -> -theta). Velocity transforms as (u,v)(x,y) -> (u,-v)(x,-y). So om = v_x - u_y and psi transform as
pseudo-scalars: om -> -om(x,-y). The shedding symmetry on velocity is u(x,-y,t+T/2) = u, v(x,-y,t+T/2) = -v. Equivalently,
  om(x,-y,t+T/2) = -om(x,y,t).
Insert om = sum_k om_k(r,theta) e^{ik tau} with tau = Om t. A shift of t by T/2 shifts tau by pi, which gives (-1)^k:
  (-1)^k om_k(r,-theta) = -om_k(r,theta)   <=>   om_k(r,-theta) = -(-1)^k om_k(r,theta).                     (P)
So k even (k=0 included) is ODD in theta, and k odd is EVEN in theta. psi_k has the same parity.
Angular Fourier form (om_k = sum_m c_{k,m} e^{i m theta}): c_{k,-m} = (-1)^{k+1} c_{k,m}. For even k, c_{k,0} = 0.
Physical check: the mean vorticity om_0 is odd in y (the upper and lower shear layers have opposite signs), and the lift and
circulation live in odd k. Both agree with (P).

## 2. What the code enforces
symmetry.py docstring and code: f(r,-theta,tau+pi) = -f(r,theta,tau) <=> c_{k,-m} = (-1)^{k+1} c_{k,m}. This is sym_project and
indep_modes, with c_0 = 0 for even k. That is exactly (P). The code therefore enforces om_0 ODD, and it is CORRECT.
Consumers: coupled.py (sym_project) and fillscan.py (embed/project/sym_project). [VERIFIED by reading]

## 3. What PHASE_BORDER §3 must say
Let R w(r,theta) := w(r,-theta) be the plain index reflection theta_j -> theta_{-j}, and R_sigma := -R the pseudo-scalar
reflection. The correct forms are:
  (S U)_k = (-1)^k R_sigma U_k = -(-1)^k R U_k,     Fix(S):  om_k = -(-1)^k R om_k  =  (-1)^k R_sigma om_k.
§3 as written has "om_k = -(-1)^k R om_k" with R := R_sigma (the "R_sigma w = -w(r,-theta)" line). Read that way it is
om_k(theta) = (-1)^k om_k(-theta), which makes om_0 EVEN. It is off by one sign from both the physics and the code.
That formulation is inconsistent: the S it defines is (-1)^k R_sigma, so its fixed-point condition is om_k = (-1)^k R_sigma om_k,
not -(-1)^k R_sigma om_k. The extra minus sign turns Fix(S) into the anti-fixed set -S U = U. In that set the k=0 steady wake
(om_0 odd) is excluded, and the NK problem would be posed on the wrong subspace.
The numerical check "holds with defect 1e-13" can only have used R = plain index reflection (with R_sigma, om_0 odd would give a
defect of 2, not 1e-13). So the numbers are right and the label "R_sigma" in the check line is wrong.
Phase row: at k=1, Fix(S) means om_1 is even (om_1 = R om_1). "phi = R phi" is correct with R plain (phi even). Then
<phi,(SU)_1> = <phi, R om_1> = <R phi, om_1> = <phi, om_1> (R is unitary and self-adjoint for the theta-symmetric
quadrature), so p(SU) = p(U) holds. With R_sigma, phi would be odd and the phase row would vanish identically on Fix(S), so the
border would be singular. This is a second reason the plain-R reading is the only consistent one.
v = {ik U_k}: multiplying by ik does not change the parity, so v is in Fix(S). The drag functional is even under R_sigma, so S fixes D.
Commutation of S with T_s, M, L, B: this holds for the pseudo-scalar action R_sigma on (psi,om) jointly, with the free stream
psi ~ r sin(theta) odd, so the convention is consistent with the base flow.

## 4. Correct formula (to replace PHASE_BORDER §3 line 33-36)
  R w(r,theta) = w(r,-theta);  (S U)_k = -(-1)^k R U_k;  Fix(S) <=> c_{k,-m} = (-1)^{k+1} c_{k,m} (symmetry.py), i.e. om_0 odd,
  om_odd even, theta-mean only at odd k (ASM_R7 (S1) confirmed).  phi = R phi (even), in the k=1 sector.
ASM_R7's OPEN item "Fix(S) theta-convention" is CLOSED: the code convention and the physics agree with (S1).

Status: PROVED (derivation (P), the sign of the Fix(S) condition, phase-row invariance). VERIFIED by reading the code (symmetry.py).
Nothing estimated, nothing run. No MORNING_RUNS entry: no computation is needed.
