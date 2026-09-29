# MID_BETA2 — closed-form bound on beta_i^(2)  (item mid-divcert-beta2)
Pure mathematics. The only computation was a sympy/mpmath check of about 5 s (identity (R2) for n=0..4, B(1/2,1/3), the quadrature for n=0,5,20,60). Nothing was run beyond that, and there is no MORNING_RUNS entry.
Setting (MID_DIVCERT §1): D_R = {1<r<R}, s = ln r = (xi+1)L/2, L = ln R, angular map theta = phi (the general theta(phi) case is at the end),
psi_i = psi_{n,m} = A f(xi) e^{-im theta}, f = w C_n^(2), w = (1-xi^2)^{3/2}, A = mu/(2 pi h_n) = 1/(pi L h_n) = 4/(pi^2 L k_n),  k_n := (n+1)(n+3)/2.

## 1. Second Rodrigues identity (R2) [PROVED; sympy-checked n=0..4]
From (R), f'(xi) = -k_n sin((n+2)t) with xi = cos t. Differentiating once more (dt/dxi = -1/sin t) gives
  f''(xi) = k_n (n+2) cos((n+2)t) / sin t = k_n (n+2) T_{n+2}(xi) (1-xi^2)^{-1/2}.
The endpoint singularity is exactly (1-xi^2)^{-1/2}. It is in L^p for p<2, so it is in L^{4/3}:
  ||f''||_{L^{4/3}(dxi)}^{4/3} = (k_n(n+2))^{4/3} ∫_0^pi |cos((n+2)t)|^{4/3} (sin t)^{-1/3} dt <= (k_n(n+2))^{4/3} B(1/2,1/3),
  B(1/2,1/3) = sqrt(pi) Γ(1/3)/Γ(5/6) = 4.20655, so **||f''||_{4/3} <= S k_n (n+2), with S := B(1/2,1/3)^{3/4} = 2.9373** (uniform in n).
  (Checked by quadrature: the true ratio is 0.711, 0.685, 0.674 and 0.669 of the bound at n = 0, 5, 20, 60, so the bound is sharp up to about 1.5.)
We also have ||f'||_{4/3} <= 2^{3/4} k_n (from ∫|sin|^{4/3} sin t dt <= 2). Since f(±1) = 0 and ∫|f'| = k_n I_n <= 2k_n, sup|f| <= k_n, so ||f||_{4/3} <= 2^{3/4} k_n.

## 2. Hessian in log-polar coordinates [PROVED]
With G := r^2 Hess(psi), the Frobenius entries are a = psi_ss - psi_s, b = psi_{s theta} - psi_theta, c = psi_s + psi_{theta theta}, and |G|_F <= |a| + sqrt2|b| + |c|.
grad grad^perp psi is Hess(psi) composed with a rotation, so it has the same Frobenius norm. Using d_s = (2/L) d_xi and d_theta = -im:
  |G| <= A [ (4/L^2)|f''| + (2/L)(2 + sqrt2|m|)|f'| + (sqrt2|m| + m^2)|f| ].
L^{4/3}: dx = r^2 ds dtheta, and |H|^{4/3} r^2 = r^{-2/3}|G|^{4/3} <= |G|^{4/3} since r >= 1. The theta-integral gives 2 pi and ds = (L/2)dxi. By Minkowski:
  ||Hess psi_i||_{L^{4/3}(D_R)} <= (pi L)^{3/4} A [ (4/L^2)||f''|| + (2/L)(2+sqrt2|m|)||f'|| + (sqrt2|m|+m^2)||f|| ]_{4/3}.
Since A k_n = 4/(pi^2 L), the k_n cancels exactly:
**(B2)  ||Hess psi_{n,m}||_{L^{4/3}} <= h2(n,m) := (4 (pi L)^{3/4}/(pi^2 L)) [ (4S/L^2)(n+2) + 2^{3/4}(2/L)(2+sqrt2|m|) + 2^{3/4}(sqrt2|m|+m^2) ].**
**beta_{n,m}^(2) <= (sum_l ||Ubar_l||_{L^inf(D_R)}) h2(n,m).**   [PROVED; the Ubar_l norms need xbar]
The growth is **exactly linear in n** (the earlier O(n) estimate is now proved, and the constant is n-uniform) and **quadratic in m** (from psi_{theta theta}; this is intrinsic, not an artefact).
At R=100 (L=4.605): h2 <= 0.2626 [0.554(n+2) + 0.7302(2+1.414|m|) + 1.682(1.414|m|+m^2)] (evaluated by hand; INDICATIVE rounding).
Refinement available: keep r^{-2/3} and Ubar_l together as sup_r r^{-1/2}|Ubar_l| (Hölder in r). This is not needed for finiteness.

## 3. Consistent L^4-route Schur factor [PROVED, norms fixed]
Row bound (MID_DIVCERT §3): |l_i(curl div T)| <= 2 sum_l ||u_{h,k-l}||_{L^4} ||Ubar_l ⊗ grad grad^perp psi_i||_{L^{4/3}}, and |U⊗H| = |U||H|, so the l-sum is at most beta_i^(2) sup_j||u_{h,j}||_4.
L^4 must be taken on R^2, for the extension E u (MID_EXT: ||Eu||_{H^1(R^2)} <= C_ext ||u||_{H^1}, C_ext = 19.6 across r=R). Ladyzhenskaya ||v||_4^2 <= sqrt2||v|| ||grad v|| together with AM-GM gives ||v||_4 <= 2^{-1/4}||v||_{H^1} <= 2^{1/4}||v||_{H^1}.
With g_B^(2) := max_o sum_{i in band} |o(A^{-1}e_i)| beta_i^(2):
  **theta' = 2 * 2^{-1/4} * g_B^(2) * C_ext * d * c' = 2^{3/4} g_B^(2) C_ext d c'.**
NOTE: the referee's form "g_B^(2) 2^{1/4} C_ext d c'" drops the symmetric-tensor factor 2 and uses the non-sharp 2^{1/4}. With the factor 2 it becomes 2^{5/4}(...), which is valid but 2^{1/2} worse. Either 2 is kept here, or it must be shown to be inside the definition of c'. In MID_DIVCERT c' has its own factor 2 for C, and that 2 is a different one, so do not cancel them.
Column absorption: A^{-1} columns decay like 1/(nu(n^2+m^2)) (type), so |o(A^-1 e_i)| beta_i^(2) is summable in n but only borderline in m (m^2/m^2). The band sum is finite, so this is fine, but g_B^(2) will NOT shrink with the m-band. This is ESTIMATED; the values need the LU columns.

## Remains
- General angular map theta(phi): the extra terms involve theta_phi, theta_phiphi and theta_phiphiphi. The same proof works with kappa^(2)_m := <m^2/theta_phi^2 + |m theta_phiphi|/theta_phi^3 + ...>, but this is not written out.
- Values of ||Ubar_l||_inf, g_B^(2), d and c' need xbar/LU (MISSING). No computation is proposed.
