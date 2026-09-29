# bwi_BOUND — the exterior inverse about e1 + wake (item "bw-exterior-inverse", prefix bwi)

Legend: [P] proved here (for the stated model or algebra), [C] proved modulo a cited standard fact, [E] estimate, [open].
This is pure mathematics. The only computation was a few seconds of arithmetic on formulas. No run is proposed (see section 7).
Units and constants follow frb_BUDGET: nu = 0.04, Omega = 0.38249, F ~ 1.4, C_U = 1.975, C_om = 4.234, c_1 = 0.005845, c_2 = 0.02330, c_3 = 0.05212.

## 1. Setting: the weighted norms (as in k0x_FIX / wc_NORMS)
- The weights are s = r - x1 and W = (1+r)^{1/2}(1+s)^{1/2}. In the wake (s = O(1)), W ~ r^{1/2}.
- **Harmonics k >= 1:**
  - X_k = {(u,zeta)} with ||v||_{X_k} = sup W|u| + sup W^2|zeta|.
  - Y_k = flux data f in zeta-equations of the form ... = div f, with norm ||f||_{Y_k} = sup W^2|f|.
- **Harmonic k = 0:** the modified pair of k0x_FIX section 1 (P-weight on omega_0, transverse weight (1+r)^{1/2} on u_{0,2}). Its exterior-Oseen boundedness is log-borderline, see k0x_FIX section 5 [open].
- **Operator.** The exterior operator on r > R, linearised about U_0 = e1 + w, is
  T_R^w,k v = ik Omega zeta + (e1+w)·grad zeta + u·grad omega_U - nu Lap zeta.
  Here u = BS(zeta) with the exact flux-form Oseen DtN at r = R. Write T_R^w = T_R^0 + P_w, where T_R^0 is the time-periodic Oseen operator and P_w v = div(w zeta + u omega_U) in flux form.
- **Definition.** b_k^w := ||(T_R^w,k)^{-1}||_{Y_k -> X_k}.

## 2. Hypotheses of Theorem 1' (frb_BUDGET section 6), stated precisely
- **(H1')** For each k in {0, ..., K}, T_R^w,k : X_k -> Y_k is boundedly invertible, and b_k^w < infinity is known with an explicit, verified numerical value.
  Equivalently: T_R^w,k is injective and onto, and its inverse satisfies ||v||_{X_k} <= b_k^w ||T v||_{Y_k}. [open]
- **(H4')** For k != 0, the orbit harmonics satisfy explicit bounds on r > R:
  - tau_k(R) := sup_{r>R} W|U_k| is known.
  - sigma_k(R) := sup_{r>R} W^2|Omega_k| is known.
  - Both are proved from the decay of the harmonic equations linearised about e1 + w (the same operator as H1'). The frozen-e1 rate c_k is not admissible for x < 724 (frb section 4c). [open]
- H2' and H3' are the k0x row-count and bilinear lemmas. They are unchanged: Lemma B' [P].

## 3. Why direct perturbation fails [P, scaling]
- ||P_w||_{X->Y} <= sup(|w| + W|omega_U|) restricted to r > R, which is at most (C_U + C_om)(1+R)^{-1/2}.
- Combined with the Oseen inverse this gives q = b^0 (C_U + C_om)(1+R)^{-1/2}, and q < 1/2 needs R > 154 (b^0)^2.
- The multiplier sup is attained along the whole wake, so no fixed R makes q small when b^0 >~ 1 at practical R. This is the frb section 3 obstruction.
- The remedy uses the **causal (parabolic-in-x1) structure** of the wake: in the wake the perturbation is a Volterra operator in x1, not just a small multiplier.

## 4. Route: near-wake certificate + Oseen tail, via a Schur complement

### 4a. Splitting
- The near region is N_X = {R < r, x1 < X} ∩ {r < R_box or |x2| < m sqrt(nu x1) + y0}. This is the FD box plus the wake strip up to x1 = X. It is compact.
- The tail region is Tl_X = the complement of N_X in {r > R}. It contains x1 > X, and also the off-wake lateral exterior, where |w| is exponentially small (factor e^{-m^2/4}) apart from the source part F/(2 pi r).
- In block form, T = [[A, B], [C, D]]:
  - A is the operator on N_X (a finite-dimensional discretisation plus a verified discretisation-error term).
  - D = D_0 + P_tail is the tail operator, with D_0 the Oseen operator on the tail.
  - B and C are the interface (DtN / trace) couplings.

### 4b. Block-inverse lemma [P, algebra]
Assume the following:
- (i) ||D_0^{-1}|| <= d_0 and q := ||D_0^{-1} P_tail|| <= 1/2. Then ||D^{-1}|| <= delta := 2 d_0 (Neumann).
- (ii) ||A^{-1}|| <= a, verified by a d5fast-style certificate with Higham gamma_k.
- (iii) theta := a · beta · delta · gamma < 1, with beta = ||B|| and gamma = ||C||.

Then S = A - B D^{-1} C satisfies ||S^{-1}|| <= s := a/(1 - theta), and

  **b^w <= s + s·beta·delta + delta·gamma·s + delta + delta·gamma·s·beta·delta**

(read off from T^{-1} = [[S^{-1}, -S^{-1} B D^{-1}], [-D^{-1} C S^{-1}, D^{-1} + D^{-1} C S^{-1} B D^{-1}]]). This gives H1' for that k once (i)–(iii) hold.

### 4c. Tail estimate: Volterra structure

**k >= 1 (Oseen damping c_k) [P for the parabolic model; constants E]:**
- In the wake, the tail perturbation acts along x1 as a causal kernel. It has local rate kappa(y) <= C_om/y, from the shear |d2 w1| <= C_om W^{-2} (frb section 4c), and is propagated by the Oseen semigroup, which damps like e^{-c_k(x-y)}.
- Hence q_k(X) <= sup_x ∫_X^x (C_om/y) e^{-c_k(x-y)} dy <= C_om/(c_k X).
- **q_k < 1/2 iff X > X_k := 2 C_om / c_k:**
  - X_1 = 1449
  - X_2 = 363
  - X_3 = 162
- A refined count (u2 d2 omega_0 with the true g_yy scale, rate a y^{-3/2}, a = F/(sqrt(4pi) nu^{3/2} Omega) ~ 129) gives X_1 ~ (2a/c_1)^{2/3} = 1249 [E]. It is the same order.

**k = 0 (no damping) [E]:**
- With kernel C/y, the Neumann/Volterra sum diverges logarithmically, like (x/X)^C (frb section 4c).
- In similarity variables (xi = x2/sqrt(nu x1), tau = log x1), the wake perturbation is relatively O(C_U x1^{-1/2}):
  - w1 d1 is an advection-speed change.
  - For slender perturbations, continuity gives v ~ nu zeta, so v d2 omega_0 ~ C_U x^{-3/2} zeta.
- The kernel a0 e^{-tau/2} is integrable, and q_0 <= 2 a0 M X^{-1/2}. Here M is the Hermite-semigroup bound and a0 = C_U (1 + c_H).
- q_0 < 1/2 iff X > (4 a0 M)^2 = 62.4 (1+c_H)^2 M^2. c_H and M are [open]. The k=0 exterior Oseen d_0 itself is log-borderline [open].

**Smallest X [E]:** X* = max_k X_k = X_1 ~ 1.45e3 radii, set by the k=1 street. This is the same obstruction as frb section 6: the slow street decay, not the mean wake, binds.

## 5. Constants that must be computed / proved
1. d_0,k = ||(Oseen on Tl_X)^{-1}||_{Y_k->X_k}. Analytic: Eiter–Kyed fundamental solution, weighted-kernel counts. For k = 0 this is the open log-borderline lemma of k0x section 5. [open]
2. Rigorous C_U and C_om, with remainders, on x1 > X (not only the leading-order Oseen values). [open, E values known]
3. The kernel bound kappa(y) <= C_om/y as a rigorous weighted-Volterra lemma, including the nonlocal Biot–Savart part of u. For k = 0, also c_H and M. [open]
4. a = ||A^{-1}|| on N_X: a verified finite certificate on the box plus the wake strip to x1 = X_1 ~ 1450, width ~ 6 sqrt(nu x1) ~ 46 at the end. It needs >= 8–16 points per street wavelength 2 pi/Omega = 16.4, i.e. >~ 700–1400 streamwise points times the transverse resolution, per harmonic. [open; large but finite]
5. beta and gamma (interface trace/DtN norms). Local, and computable once the interface is fixed. [open]
6. The discretisation-error term converting the FD certificate into a bound on the continuous A (the D3-q2 issue). [open]

## 6. Status
| item | status |
|---|---|
| Norm setting, T_R^w, precise H1', H4' | stated [P] |
| Direct perturbation needs R > 154 (b^0)^2 | [P] |
| Block-inverse / Schur bound for b^w given (i)–(iii) | [P] |
| Tail q_k <= C_om/(c_k X) under the Volterra-kernel model | [P model] / [E constants] |
| X_1 = 1449, X_2 = 363, X_3 = 162; refined X_1 ~ 1249 | [E] |
| k=0 tail: integrable x^{-1/2} kernel, X_0 ~ 62 (1+c_H)^2 M^2 | [E] / [open] |
| d_0,k (k=0 log-borderline), rigorous C_U and C_om, kernel lemma, a, beta, gamma | [open] |
| b^w numerical value | [open] |

## 7. MORNING_RUNS
No entry is proposed. No small computation is certain to close a gap:
- The certificate for a needs a near-wake domain to x1 ~ 1450. That is a large run, and the FD orbit is numerically damped beyond r ~ 40 (frb section 4b).
- The tail constants are analytic and open.
