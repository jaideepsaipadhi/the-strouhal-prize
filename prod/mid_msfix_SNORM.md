# mid_msfix_SNORM: corrected bound on ||S|| for MID_MIXED_SCALING §3(d) (item mid-ms-fix-S-norm, prefix mid_msfix_)
Pure mathematics. The only computation was a sympy expansion of Th^3 in b (<1 s, done inline, no file, no MORNING_RUNS entry). No small run closes any gap here.
Standing direction (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.
This file SUPERSEDES MID_MIXED_SCALING §3(d), the product iota = iota_phi*iota_xi, and the "residual fully cleared" wording of §0 and §4. MID_MIXED_SCALING.md itself is left unedited.

## 0. Setting and notation
- Y = Y_P x Y_Q has the max-split norm ||y|| = max(||P y||, ||Q y||).
- P = P_k P_x P_phi is a product of commuting diagonal coordinate projections.
- Coordinate weights are rho_phi^|m| in phi, and each projection has norm 1.
- M = Th^3 on the field rows, under the r^2-in-F_omega convention of §3(c), which is still pending ratification. M = 1 on the scalar rows.
- Write a(xi) = 1 - b(xi), with b = e^{-xi/2}/4.
- Let ||f||_xi be the operator norm of multiplication by f(xi) on the xi-coordinate space. Operator norms are submultiplicative, so ||b^p||_xi <= beta^p, where beta := ||b||_xi.

## 1. Block norm [PROVED]
S = [[PMP, PMQ], [0, I_Q]]. For y = (y_P, y_Q):
||S y|| = max(||PMP y_P + PMQ y_Q||, ||y_Q||) <= max(||PMP|| + ||PMQ||, 1) ||y||.
So ||S|| <= max(||PMP|| + ||PMQ||, 1).
The old claim "<= ||Th^3||_rho" is withdrawn (referee caveat 1).

## 2. Laurent coefficients as polynomials in b [PROVED, exact algebra]
Th^3 = Σ_{|j|<=3} ĉ_j(xi) z^j, where:
- ĉ0 = 5/2 - 3b + 3b^2/2;
- ĉ1 = -15/8 + 21b/8 - 9b^2/8 + 3b^3/8;
- ĉ2 = 3/4 - 3b/2 + 3b^2/4;
- ĉ3 = -1/8 + 3b/8 - 3b^2/8 + b^3/8;
- ĉ_{-j} = ĉ_j.

Write ĉ_j = Σ_p γ_{j,p} b^p. Define two majorants:
- C_j(beta) := Σ_p |γ_{j,p}| beta^p, which gives ||ĉ_j||_xi <= C_j;
- T_j(beta) := Σ_{p>=1} |γ_{j,p}| beta^p, which gives ||ĉ_j - γ_{j,0}||_xi <= T_j.

## 3. ||PMQ|| with the xi-dependence of a [PROVED]
Decompose I - P into three disjoint diagonal pieces: Q_k + P_k Q_x + P_k P_x Q_phi.
- M commutes with P_k, so P M Q_k = 0.
- (phi cut) Consider P M P_x Q_phi = Σ_{j≠0} P_phi z^j Q_phi ⊗ P_x ĉ_j P_x. The j = 0 term vanishes because it is phi-diagonal. The shift z^j from |m'| > M to |m| <= M has weighted norm <= rho_phi^{-|j|}. Hence
  iota_phi := ||P M P_x Q_phi|| <= Σ_{j=1..3} C_j(beta) rho_phi^{-j}.
  Only one of ±j can cross the cut into a given row side, which is why the factor is 1 and not 2.
- (xi cut) Consider P M P_k Q_x = Σ_j P_phi z^j ⊗ P_x ĉ_j Q_x. Multiplication by a constant is xi-diagonal, so P_x γ Q_x = 0 and P_x ĉ_j Q_x = P_x (ĉ_j - γ_{j,0}) Q_x. Hence
  iota_xi := ||P M P_k Q_x|| <= T_0(beta) + 2 Σ_{j=1..3} T_j(beta) rho_phi^{j}.
- Combining the two cuts: ||PMQ|| <= iota_phi + iota_xi. This is the referee's form iota_phi ||M||_xi + ||M||_phi iota_xi, now made explicit with a(xi).
- If Y_Q carries a column-l1 norm, the two column sets are disjoint and the bound improves to max(iota_phi, iota_xi).

The bound is basis-free: it uses only the diagonality of P and of constant multiplication, and beta = ||b||_xi. It holds in the C^(2) row basis once beta is known in that basis.

## 4. ||PMP|| [PROVED]
||PMP|| <= ||M|| <= Σ_j C_j(beta) rho_phi^{|j|} <= (1 + (1+beta)(rho_phi + rho_phi^{-1})/2)^3.
This is the majorant of Th with ||a||_xi <= 1 + beta.

## 5. Numbers at rho_phi = 1
beta = 1/4 is exact in the Chebyshev-l1 xi norm at rho_x = 1, for any L. The Chebyshev coefficients of e^{-cx} are (-1)^n 2 I_n(c), with abs-sum e^c, so ||e^{-L(1+x)/4}|| = 1.
- [PROVED] (C_0..C_3) = (3.3438, 2.6074, 1.1719, 0.2441).
- [PROVED] (T_0..T_3) = (0.8438, 0.7324, 0.4219, 0.1191).
- [PROVED] ||PMP|| <= 11.391 (= 2.25^3).
- [PROVED] iota_phi <= 4.023.
- [PROVED] iota_xi <= 3.391.
- [PROVED] **||S|| <= 11.391 + 4.023 + 3.391 = 18.80** in the general max-split norm.
- [PROVED] ||S|| <= 15.41 if Y_Q is column-l1.
- [PROVED] Referee's safe fallback: ||S|| <= 2||M|| <= 22.78.

The old value "<= 8" treated a as the scalar sup_xi a <= 1. That is not an operator norm in xi, and the number is withdrawn.
||S|| enters Z2 only and never theta, so the net change to Z2 is a factor of at most 18.8/8 = 2.35.

Caveats:
- [CAVEAT] beta must be recomputed if the row basis is C^(2) rather than Chebyshev, or if rho_x > 1. In Chebyshev-l1 at rho_x > 1, beta ≈ (1/4) e^{-L/4} e^{(L/8)(rho_x + 1/rho_x)} [ESTIMATED], which grows with L. For rho_x > 1, the reader should use the formulas in §§3-4 with the correct beta.
- [CAVEAT] Without the r^2 convention, the omega-row M = e^{2xi} Th^3 has ||e^{2xi}||_xi = R^2 at rho_x = 1, and iota_xi carries no smallness. Then ||S|| = O(R^2) (up to about 1.9e5 at R = 100). So §3(c) ratification is necessary for the numbers above.

## 6. Residual wording [PROVED correction]
The "residual fully cleared" statement is withdrawn. M F(xbar) has time harmonics <= 2K (inside P if 2K < k0). Its phi support also grows by 3 and its xi support by n_c, so P F~(xbar) does not contain all of M F(xbar) unless M_phi >= M_res + 3 and N >= N_res + n_c.
This is harmless: F^#(xbar) = P M F(xbar) + Q F(xbar) is an exact identity. The Q F(xbar) term, which must be bounded to Y0 accuracy via the lag-w split of MID_MIXED_SCALING §4, now also includes the phi band (M, M+3] and the xi band (N, N+n_c] pieces of the unscaled residual.

## 7. Status
- PROVED: §§1-4, the §5 numbers given beta = 1/4 (Chebyshev-l1, rho_x = 1), and §6.
- ESTIMATED: beta for rho_x > 1.
- MISSING:
  - beta in the actual C^(2) row basis (forward team);
  - ratification of the r^2 convention;
  - whether ASM_THEOREM's Y_Q is column-l1, which decides between 15.41 and 18.80.
