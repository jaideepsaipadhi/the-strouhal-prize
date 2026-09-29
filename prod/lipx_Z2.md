# lipx_Z2 — Lipschitz / Z2 bound for Route B NK, with grad(omega) in X (item "lipschitz-X-with-gradomega", prefix lipx)

Mathematics only. Nothing was run. No MORNING_RUNS entry (no small computation closes anything here).
Labels: **[P]** proved here, constant explicit. **[C]** proved modulo a named, cited constant from an accepted doc. **[E]** estimate. **[M]** missing.
Inputs: ROUTE_B_RESIDUAL r7 §B; ASM_LIPSCHITZ (accepted, adopts the same decision); ASM_LIPOM; wc_NORMS (Lemma W, BS); exk_EXTERIOR (submultiplicative W, boundary BS 0.8714 / 1.2974, theta = 0.2588); NIGHT_LOG (Bernstein objection to the fixed-point form, the k=0 flux-form obstruction).
Units B (code units): radius 1, nu = 0.04, Omega-bar = 0.38249, W = sqrt(1+r) sqrt(1+r-x1).

## 0. Result
Variant (a) is chosen: add sup W^2|grad omega_k| to X. With the norm of §1,

  **Z2(r) = ||A||_{Y->X} · Lip(r),   Lip(r) = 2·C_h·C_BS·C_grad + L_Lambda(r) + L_ext + L_mix**

- C_grad = 1 [P]: the weight on grad(omega) is exactly the one Y needs (§2).
- C_BS = 1 [P] if the velocity sup W|grad psi_k| is itself a component of X (recommended, all k). C_BS = 3.757 [C] (units B, 2.4 A) is the fallback for k >= 1 only, when psi is carried in the osc-norm (§3). For k = 0 the fallback does not exist (C_BS = infinity, ASM_LIPSCHITZ §2), so u_0 must be in X.
- C_h, the l1 harmonic convolution constant [P] (§4): C_h = 1 for the two-sided sum over k in Z (conjugate modes counted), and C_h = 3 (sharp) for the one-sided sum over k >= 0 of complex |v_k|.
- Recommended convention (two-sided, u in X): **Lip_int = 2 [P]**, so Z2 = ||A||·(2 + L_Lambda + L_ext + L_mix).
- The last three terms are unchanged from ASM_LIPSCHITZ / ASM_LIPOM: [E]/[M].
- Radii polynomial: p(r) = Y0 − (1 − Z0) r + (Z2/2) r^2. Existence holds iff (1 − Z0)^2 > 2 Z2 Y0 (NIGHT_LOG round 1 check).

## 1. Norms [definition]
Unknown x = ((psi_k, omega_k)_{|k|<=K}, Omega, D), with v_{-k} = conj(v_k). Per harmonic:

  n_k = max( sup W|grad psi_k| , sup W^{a_k}|omega_k| , sup W^2|grad omega_k| ),   a_0 = 1, a_k = 3 (k != 0).

  ||x||_X = sum_{k in Z, |k|<=K} rho^{|k|}(1+|k|) n_k + |Omega| + |D|,   rho >= 1.

  ||g||_Y = sum_k rho^{|k|} sup W^3|g_k| on the vorticity rows (non-divergence form), plus the psi/wall/DtN rows as in ASM_YNORM, plus |.| on the phase and D rows.

Why W^2 on grad(omega) for every k: W^3|u_j . grad omega_l| <= (W|u_j|)(W^2|grad omega_l|), and W|u_j| is O(1) for every j (Oseen: |u_0| <~ W^-1). Consistency check at k = 0 [E, from the Oseen wake asymptotics]: omega_0 ~ x^-1 at y ~ sqrt(x) and |grad omega_0| ~ x^-3/2, while W ~ sqrt(x) in the wake. So W^2|grad omega_0| ~ x^-1/2, which is bounded, and the orbit lies in X.

## 2. Bilinear estimate [P]
F_{omega,k} = ik Omega omega_k + sum_{j+l=k} u_j . grad omega_l + d1 omega_k − nu Delta omega_k, with u_j = grad^perp psi_j. All other rows are affine except the DtN rows (§5). Hence

  D^2F[h,g]_k = sum_{j+l=k}(u^h_j . grad omega^g_l + u^g_j . grad omega^h_l) + ik(h_Omega omega^g_k + g_Omega omega^h_k).

(i) Pointwise: W^3|u_j . grad omega_l| <= (W|u_j|)(W^2|grad omega_l|) <= C_BS n_j · C_grad n_l, where C_grad = 1 by the definition of n_l.
(ii) Harmonic sum: sum_k rho^{|k|} sum_{j+l=k} c_j d_l <= C_h (sum_j rho^{|j|} c_j)(sum_l rho^{|l|} d_l), using rho^{|j+l|} <= rho^{|j|} rho^{|l|} (§4). Truncation to |k| <= K only drops nonnegative terms.
(iii) Omega term: sup W^3|k omega_k| <= |k| n_k <= (1+|k|) n_k, since a_k = 3 for k != 0. The term vanishes at k = 0, so the weaker a_0 = 1 costs nothing.
Write a = field part of ||h||, alpha = |h_Omega|, and b, beta likewise for g. Then

  ||D^2F_int[h,g]||_Y <= 2 C_h C_BS C_grad ab + alpha b + beta a <= 2 C_h C_BS C_grad (a+alpha)(b+beta) <= 2 C_h C_BS C_grad ||h|| ||g||,

because C_h C_BS C_grad >= 1/2. So **B(v,v') = sum u.grad omega' satisfies ||B(v,v')||_Y <= C_h C_BS C_grad ||v||_X ||v'||_X**, and Lip_int = 2 C_h C_BS C_grad. F_int is exactly quadratic, so this holds on the whole space with no radius restriction.

## 3. C_BS: the two admissible choices
(a1) u_k in X (sup W|grad psi_k|) for all k: C_BS = 1 [P]. The relation Delta psi = −omega is enforced by the psi rows of F, not by the norm. Cost: A must map Y into sup W|grad psi_k| (one more row set, §6). This is the only option for k = 0.
(a2) k >= 1 only, with psi in the osc-norm: ||psi||_osc = sup_x osc_{B(x, theta W(x))} psi, theta = 0.2588. From wc_NORMS Lemma BS plus the exk_EXTERIOR boundary extension (zero extension exact under psi = d_n psi = 0):
  W|u| <= (4/(pi theta))·osc/2 + c_b sup W^2|omega| = 2.46 osc + c_b ||omega||_{W^2},   c_b = 1.2974 (B), 0.8714 (A).
  With a max-type n_k this gives C_BS = 2.46 + c_b = **3.757 (B) / 3.33 (A)** [C: boundary constants as accepted in exterior-kernels. The FD wall rows enforcing both wall conditions is UNCHECKED there.]
  Note a_k = 3 >= 2, so sup W^2|omega_k| <= sup W^3|omega_k| <= n_k.
Mixed choice (u_0 in X, osc for k >= 1): §2(ii) is applied with c_0 = 1 and c_j = C_BS, which still gives the bound C_h·C_BS. So Lip_int = 2 C_h · 3.757 = 7.51 (two-sided). **Recommendation: (a1)**, Lip_int = 2. It is simpler, and the extra A-rows are needed at k = 0 anyway.

## 4. Harmonic l1 constant C_h [P]
Two-sided norm N(c) = sum_{k in Z} rho^{|k|} c_k: Young's inequality in weighted l1 gives C_h = 1, since rho^{|j+l|} <= rho^{|j|}rho^{|l|} for rho >= 1.
One-sided norm N1 = c_0 + sum_{k>=1} rho^k c_k (complex coefficients of a real field, c_{-k} = c_k), with only k >= 0 output rows:
  sum_{k>=0} out_k <= (1/2)[N2(h)N2(g) + sum_j rho^{2|j|} h_j g_j],  N2 = 2N1 − c_0 <= 2N1,
  so out <= (1/2)(4 + 2) N1(h)N1(g) = **3 N1 N1**.
Sharpness: h = g = e^{is} + e^{-is} (rho = 1) gives N1 = 1 and product 2 + e^{2is} + e^{-2is}, with one-sided mass 3.
Use the constant matching whatever ASM_NORM fixes. With the two-sided sum, |D|, |Omega| and the Z0/||A|| certificates must use the same convention. The factor 2 between N2 and N1 is a norm equivalence, not a free gain.

## 5. Why not (b), and why not the flux form
- Fixed point x -> x − A F(x) with grad(omega) not in X: D^2F[h,g] then contains u.grad omega with omega only in weighted sup, i.e. a W^{-1,infty}_{W^3} object. Z2 = ||A D^2F|| needs A: W^{-1,infty} -> X. On the finite block, the only available route is an inverse Bernstein estimate costing ~N (NIGHT_LOG round 1, agreed by the referee). The loss moves into A and is not removed. **Rejected.**
- Genuine version of (b), the flux form (wc_NORMS): Y = {div F: sup W^2|F|}, B = div(u omega' + u' omega). Its Lemma B constant is 1 with no grad(omega), so A gains the derivative. But (1) exk_EXTERIOR proves k = 0 non-closure in (X_0, Y_div): the term w omega_0 gives an R-independent O(C_U), a structural obstruction; (2) the residual needs a (nonlocal, non-unique) div-representation of the FD defect (NIGHT_LOG weight-consistency, gap (a)). **Incompatible with the k = 0 treatment. Rejected** for the orbit problem as a whole. (It remains usable for k >= 1 blocks in isolation.)
- Variant (a) is compatible: k = 0 needs only a_0 = 1 plus the gradient rows, and the Omega term vanishes at k = 0.

## 6. Extra certificate rows created by (a) [P structure; numbers M]
||A||_{Y->X} gains two row families per harmonic: G_psi = W·grad psi_k and G_omega = W^2·grad omega_k, both applied to the output of A.
- Finite block: grad is a fixed linear map G on the discrete representation. The extra rows are |D_X^grad G A D_Y^-1| e, computed with the same O(nnz) comparison-matrix machinery as round 7 item 8: |G|(<U>^-1 <L>^-1 e), plus the Higham defect term.
- Grid-to-continuum: for a Chebyshev x Fourier (degree N_r, N_t) representation, sup over the cell <= Lambda_{N_r} Lambda_{N_t} · max over the nodes, with Lebesgue constants Lambda_N <= (2/pi) log(N+1) + 1 [C, standard]. Alternatively, grad is computed spectrally and bounded by coefficient l1 sums, with no Lebesgue factor [P]. For the FD orbit, a mesh-interpolation constant is needed [M].
- Weight variation within a cell: W^m(y) <= W^m(x) W^m(y−x) (submultiplicative, exk §1), so a cell of size h costs at most a factor W(h)^m, which is about 1 + O(h) [P].
- Tail: X_tail = kappa H^1 does not carry sup W^2|grad omega|. Tail products land in the L^2 tail Y. This is exactly L_mix (ASM_LIPSCHITZ §6: 2 max(C_H, beta_N C_H)/kappa, with C_H and beta_N [M]).
- k = 0: the inverse must bound sup W|grad psi_0| and sup W^2|grad omega_0| from W^3 data (leaf N5.7) [M].

## 7. Final formula and status
  **Z2(r) = ||A||_{Y->X} [ 2 C_h C_BS C_grad + L_Lambda(r) + L_ext + L_mix ]**
  recommended: C_h = 1 (two-sided), C_BS = 1 (u in X), C_grad = 1, so Lip_int = 2.

| term | value | label |
|---|---|---|
| C_grad | 1 | [P] |
| C_BS, u in X | 1 | [P] |
| C_BS, osc-psi, k>=1 | 3.757 (B) / 3.33 (A) | [C] exk boundary constants; FD wall rows unchecked |
| C_BS, k=0 without u in X | infinity | [P] (ASM_LIPSCHITZ §2) |
| C_h | 1 two-sided / 3 one-sided (sharp) | [P] |
| Lip_int | 2 (recommended); 6 one-sided; 7.51 mixed osc; 22.5 one-sided mixed | [P]/[C] |
| L_Lambda(r) | about 2 + 1.3e-7 r·(row scale); rigorous Kato l1 <= 5.95e3 | [E] / [P, large] |
| L_ext | fields about 0.02; Omega-direction about 3.1 C_sec/w_Omega | [E]; the r=R near field is [M] |
| L_mix | 2 max(C_H, beta_N C_H)/kappa (plus 1 for the Omega part) | [M] numbers |
| ||A||_{Y->X} incl. gradient rows | none | [M] (needs the spectral orbit; indicative about 150, NIGHT_LOG) |

Indicative only: Lip about 5, Z2 about 750, Z0 = 0.5. Then (1−Z0)^2 > 2 Z2 Y0 needs Y0 = ||A F(x-bar)|| < 1.7e-4, i.e. ||F||_Y <~ 1.1e-6 in the W^3-weighted norm. NOT a claim: all inputs except Lip_int are [E]/[M].
