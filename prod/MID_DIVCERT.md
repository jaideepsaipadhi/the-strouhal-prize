# MID_DIVCERT: the finite-block (P) certificates with divergence-form data (item mid-divform-cert, prefix mid_divcert_)
Pure mathematics. The only thing run was a sympy/quad check of a few seconds: identity (R) for n=0..5, the norm h_n, and I_n for n=0,5,20,60.
No MORNING_RUNS entry. No small computation is certain to close a gap: every number below needs the spectral orbit / LU, which does not exist yet.
Inputs: ASM_SCHUR §1-3 (block form; the band reduction G <= g_B b), ASM_THEOREM §9.2/§10, ASM_YNORM §2, MID_NORMS N5 (GAP: tail -> P rows), MID_EXT2 (C_inf=47.2, H^1 ext 19.6), MID_L1H (H^-1 -> H^1 tail), MID_TRUNCATION (ultraspherical T->C^(2) rows).

## 0. Results
1. [PROVED] Ultraspherical C^(2) rows are tested rows. Their test functions vanish to order 3/2 at xi = +-1. So every P-row accepts divergence-form data with **no boundary terms** (wall or r=R), and with a row constant that is **uniform in the Chebyshev index**: beta_n <= 8/pi (numerically 1.62-1.70).
2. [PROVED] Explicit bound for the div-form row functional, beta_hat_{n,m} (§2). With a time-only P/Q split, the tail -> P coupling B hits only interior vorticity rows of the band harmonics, and **never the mean flow** (l = k - j != 0).
3. [PROVED] Certificate formula: g_B^div <= max over output functionals o of sum_{i in band} |o(A^-1 e_i)| beta_hat_i. It uses the same band columns of the same LU as g_B; only the weight vector changes. So div-form costs **zero extra solves**.
4. [PROVED, obstruction] In the continuum, div(L^inf(W^2)) -> sup W^2|grad omega| is UNBOUNDED (Riesz transform / log). Consequences:
   - (a) g_B^div, with the b-seminorm in the output, grows with the resolution (~log N expected; not bounded here);
   - (b) the ASM N5.7 target "div(W^-2)+R -> W^2|grad omega_0|" is FALSE as stated.
5. [PROVED] Fix, keeping Lip <= 1: use div-form Y' for ALL vorticity rows and DROP b from X (X' = a+c+d+e). Then A^-1 : Y' -> X' has zero-order outputs only, which is continuum-consistent. The Schur closure becomes theta' = g_B^div * b_div * d * c' (§5), with explicit b_div and c'.

## 1. Rows are tested functionals [PROVED]
Coordinates are the ones in MID_NORMS N5: ln r = (xi+1)L/2 with L = ln R, theta = theta(phi), and physical measure dx = J dxi dphi with J = r^2 (L/2) theta_phi.
Row (n,m) of a vorticity row group is the C^(2)_n-coefficient, then the m-th Fourier coefficient, of M * (equation), where M is the row multiplier (M = r^2 for the conformal form):
  l_{n,m}(f) = (1/(2 pi h_n)) ∫∫ M f w C_n^(2)(xi) e^{-i m phi} dxi dphi = ∫_{D_R} f psi_{n,m} dx,
  w = (1-xi^2)^{3/2},  h_n = ∫ w (C_n^(2))^2 = pi(n+1)(n+3)/8 (sympy-checked),  psi_{n,m} = mu w C_n e^{-imphi}/(2 pi h_n),  mu := M/J.
**(R) Rodrigues identity** (sympy-checked for n=0..5; it is the standard d/dx[(1-x^2)^{l+1/2}C_{n}^{(l+1)}] identity with l=1):
  d/dxi [ w C_n^(2)(xi) ] = -((n+1)(n+3)/2) (1-xi^2)^{1/2} U_{n+1}(xi) ; with xi = cos t, (1-xi^2)^{1/2}U_{n+1}(xi) = sin((n+2)t).
Hence
  beta_n := (1/h_n) ∫_{-1}^1 |d/dxi(w C_n)| dxi = (4/pi) I_n,  I_n = ∫_0^pi |sin((n+2)t)| sin t dt <= 2,
  so **beta_n <= 8/pi = 2.546**. [PROVED] Numerically I_0 = 4/3 and I_n -> 4/pi, so beta_n is in [1.621, 1.698].
  gamma_n := (1/h_n) ∫ w |C_n| <= (∫w)^{1/2}/h_n^{1/2} = sqrt(3pi/8)/sqrt(h_n) = **sqrt(3/((n+1)(n+3)))** (Cauchy-Schwarz, ∫w = 3pi/8). [PROVED]
psi_{n,m} vanishes at the wall (xi = -1) and at r = R (xi = +1). So for any flux F in L^1_loc with div F in the row's data class:
  l_{n,m}(div F) = -∫_{D_R} F . grad psi_{n,m} dx   (no boundary terms, no-slip not even needed).   [PROVED]
Collocation rows (point values) do NOT have this property: div F at a point needs grad F. That is the MID_EXT2 I2 gap. Use the ultraspherical/Galerkin rows for the band.

## 2. Row constant for div-form data [PROVED]
Data norm ||F||_{W2} := sup W^2|F|, with W (or the capped W-hat) >= sqrt(1+r). Take the conformal multiplier M = r^2, so mu = 2/(L theta_phi). Then
  |l_{n,m}(div F)| <= ||F||_{W2} ∫ W^-2 |grad psi| dx <= ||F||_{W2} ∫∫ (r/(1+r)) [ theta_phi |d_xi psi| + (L/2)|d_phi psi| ] dxi dphi
  <= ||F||_{W2} * beta_hat_{n,m},   **beta_hat_{n,m} = (2/L) beta_n + gamma_n kappa_m,**
  kappa_m = |m| <1/theta_phi> + <|theta_phiphi|/theta_phi^2>   (<.> = angular mean; kappa_m = |m| for theta = phi).
Numbers at R = 100 (L = 4.605): (2/L)beta_n <= 1.106 (<= 0.737 using the numerical I_n); gamma_n kappa_m <= sqrt3 |m|/(n+1).
For a general multiplier M, replace mu = 2/(L theta_phi) by M/J and add the |grad mu| term. The formula stays ∫ W^-2|grad psi_{n,m}| dx, which is an exact quadrature of known functions.
The |m| growth is real (Fourier rows are not smoothing). A^-1 compensates for it: columns at angular index m carry ~1/(nu m^2). Only the product enters §3.

## 3. The certificate quantity [PROVED]
Exact (Green-row) form: for an output functional o (a point evaluation times the X-weight, one per seminorm, harmonic and point),
  o(A^-1 P_band div F) = -∫ F . grad Phi_o dx,  Phi_o := sum_{i in band} o(A^-1 e_i) psi_i,
so ||A^-1 P_band div||_{W2 -> X_P} = sup_o ∫ W^-2 |grad Phi_o| dx. Phi_o is the discrete adjoint Green function, and this is the "elliptic smoothing".
Computable upper bound (triangle inequality):
  **g_B^div <= max_o sum_{i in band} |o(A^-1 e_i)| * beta_hat_i.**
These are the same band columns A^-1 e_i that g_B needs (ASM_SCHUR §1, O(|P_band|) solves with the existing LU). Only the weight changes: beta_hat_i replaces the W^3-sup row weight. The sup over continuum points x is handled by the coefficient majorants ccert_ already uses for a.
Full-block analogue (data = div G + h): a' := ||A^-1||_{Y'->X'} <= max(a_G, a_h). Here a_h is the old column norm on h, and a_G = max_o sum_i |o(A^-1 e_i)| beta_hat_i over all columns. This follows because ||A^-1(div G + h)|| <= a_G||G|| + a_h||h||, then take the inf over decompositions.

## 4. Obstruction and the norm fix
**Lemma 4.1 [PROVED; standard].** There is no C with sup|grad omega| <= C sup|G| for solutions of (k-th harmonic Oseen, any lower-order terms) omega = L^-1 div G, even locally.
Proof: near an interior point x_0, L = -nu Delta + (terms of order <= 1). Take G = chi_eps(x - x_0) sgn(y_1 y_2) e_2, with y = x - x_0 and cutoff chi_eps. The principal part gives d_1 omega(x_0) = -nu^-1 d_1 d_2 Delta^-1 (sgn(y_1y_2) chi_eps)(x_0) + (bounded). The kernel is d_1d_2 Gamma = c sin(2 theta)/r^2 (c != 0). Against sgn(sin 2 theta) this gives c' ∫_0^eps dr/r = infinity. The lower-order terms map L^inf to W^{1,p} for all p, and after Delta^-1 their gradient is continuous, so they cannot cancel the divergence. ∎
- (a) The finite block inherits this as a resolution-dependent g_B^div when b = sup W^2|grad omega| is an output seminorm. The expected growth is log N (INDICATIVE; not bounded here).
- (b) ASM_THEOREM §9.2's new N5.7 lists W^2|grad omega_0| among the outputs for div(W^-2) data. By Lemma 4.1 (k=0, local), that is FALSE. The heat-model argument there only controls omega_0 (zero order), which is consistent.
**Fix (Theorem 4.2) [PROVED].** For every vorticity row group, let
  Y'_k := { g = div G + h }, ||g||_{Y'_k} = inf( sup W^2|G| + sup W^3|h| ) (k != 0; k=0 as in ASM §9.2, plus |mass|);
  X' := a + c + d + e (b REMOVED), with a, c, d, e as in ASM_YNORM §2.
Then ||B(h,k) + B(k,h)||_{Y'} <= ||h||_{X'} ||k||_{X'}, so Lip(DF) <= 1 is kept for the interior rows.
Proof: J(psi,omega) = div(omega grad^perp psi) goes into G. For j=0: W^2|omega_0||grad psi| <= e a. For j != 0: W^2|omega_j||grad psi| <= (W^3|omega_j|)(W|grad psi|) (W >= 1), with the Wiener sum (rho >= 1) giving d a. The Omega term i k Omega omega_k goes into h: sup W^3|k Omega omega_k| gives c d. The monomials a_h(d+e)_k, a_k(d+e)_h, c_h d_k, c_k d_h are distinct terms of (a+c+d+e)_h(a+c+d+e)_k. ∎
What it changes downstream (for asm_):
- (i) Lemma P is no longer needed, since e is already independent (ASM_YNORM §2).
- (ii) DtN rows (Y4/Y5) use only the omega traces and d. They are unchanged.
- (iii) The residual ||F(xbar)||_{Y'} <= ||F||_{sup W^3} (take G = 0), so Y' only helps. A flux representation of the residual lowers it further.
- (iv) The N5.7 target becomes (W|omega_0|, W|grad psi_0|) + R(D), which is zero order and consistent with the heat model.
- (v) The X' ball no longer controls grad omega pointwise. Anything that used b (the round-7 fixed-point form, Bernstein) must be re-checked. Nothing in ASM_YNORM §3 uses b.

## 5. Schur form with elliptic smoothing: explicit constants for asm_/ccert_
In ASM_SCHUR §1, replace (G, c) by the following. The algebra (B_P, B_Q) is unchanged.
  theta' = g_B^div * b_div * d * c',   G <= g_B^div * b_div.
**b_div** := ||B||_{X_Q -> div(L^inf(W^2)) on band rows}. With a time-only split, the band row k (k_0-K <= k < k_0) receives
  F_k = sum_{j >= k_0, l = k-j, 1 <= |l| <= K} ( Ubar_l omega_{h,j} + u_{h,j} Omegabar_l ),
and l != 0 always, so the mean flow never appears. [PROVED]
- L^inf route (tail omega_h, u_h in H^2(D)):
  sup W^2|F_k| <= C_inf sum_l ( sup W^2|Ubar_l| ||omega_{h,k-l}||_{H^2} + sup W^2|Omegabar_l| ||u_{h,k-l}||_{H^2} ), with C_inf <= 47.2 (MID_EXT2).
  The sups are finite on all of D, because the harmonics l != 0 decay exponentially in the wake (ASM §8.4).
  The time factor depends on the tail norm: for an l2-in-j tail norm, Cauchy-Schwarz gives sqrt(2K) rho^{k_0}; take rho = 1 unless the tail norm carries rho^{|j|}.
- L^4 route (tail = velocity H^1, as in MID_L1H; RECOMMENDED because it needs no extra derivative). Write the band vorticity data as curl div T with T_k = sum_l (Ubar_l ⊗ u_{h,k-l} + u_{h,k-l} ⊗ Ubar_l). Then
  |l_i(curl div T)| <= 2 sum_l ||u_{h,k-l}||_{L^4} ||Ubar_l ⊗ grad grad^perp psi_i||_{L^{4/3}},  and ||u||_{L^4}^2 <= sqrt2 ||u|| ||grad u||.
  The zero extension across the wall is H^1 because u_h = 0 there. Across r = R use the H^1 extension, constant 19.6.
  The test weights beta_i^{(2)} := sum_l ||Ubar_l grad grad^perp psi_i||_{L^{4/3}} are quadratures of known functions. Differentiating (R) once more suggests O(n) growth (ESTIMATE, not proved), not n^2. A^-1 absorbs this with its 1/(nu n^2)-type column decay. The rule "multiply by the column" in §3 is the same, with beta_i^{(2)} in place of beta_hat_i.
**c'** := ||C||_{X' -> H^-1 (velocity)}. Here C p = Q div(Ubar_l ⊗ u_p + u_p ⊗ Ubar_l) (div form, as in MID_L1H), so
  c' <= 2 sum_{l=1}^K ||W^-1 Ubar_l||_{L^2(D)} * a_P   (only the a-seminorm; no b needed).  [PROVED; the numbers need xbar]
  For omega-form tail data use MID_NORMS: ||Ubar_l omega_p||_{L^2} <= ||Ubar_l||_inf * 1.905 * sup W^2|omega_p|, with W^2 <= W^3 feeding d.
**d**: MID_L1H, K_grad or C_s (INDICATIVE 344 / 39.4 at k_0 = 36; 152 / 15.7 at k_0 = 40). The pairing is consistent: the L^4 route needs exactly H^-1 -> H^1 velocity.
**Closure:** theta' < 1 with B_P = (a' + g_B^div b_div d)/(1-theta'), B_Q = d(1 + c' B_P). Once x̄ exists, every factor is a named, computable number.

## 6. Status
| piece | status |
|---|---|
| C^(2) rows = tested rows, vanishing at both ends; beta_n <= 8/pi, gamma_n <= sqrt(3/((n+1)(n+3))) | PROVED (identity sympy-checked) |
| div-form row bound beta_hat_{n,m} = (2/L)beta_n + gamma_n kappa_m | PROVED |
| g_B^div column formula; same LU columns as g_B; exact Green-row form | PROVED |
| B hits only band interior rows, only l != 0 harmonics of xbar | PROVED (time-only split) |
| Lemma 4.1: div(L^inf) -> grad omega unbounded; N5.7's W^2|grad omega_0| target FALSE | PROVED |
| Theorem 4.2: Y' div-form for all omega rows, X' without b, Lip <= 1 | PROVED |
| b_div (L^inf and L^4 routes), c' formulas | PROVED structure; values need xbar (MISSING) |
| growth of g_B^div if b is kept (log N) | INDICATIVE only |
| beta_i^{(2)} explicit closed form (the second-derivative analogue of (R)) | MISSING (O(n) growth is an ESTIMATE) |
| collocation band rows | NOT covered: must be ultraspherical/Galerkin |
