# bvl_LEMMA — the weighted Volterra kernel lemma of bwi_BOUND section 4c (item "bw-volterra-lemma", prefix bvl)

Legend: [P] proved here; [P-sketch] proof given in outline with the error terms named; [E] estimate; [open].
This is pure mathematics. The only computation was a few seconds of arithmetic on closed-form constants. No run is proposed.
Constants: nu = 0.04, Omega = 0.38249, F = 1.4, C_U = F/sqrt(4 pi nu) = 1.975, C_om = 4.234.

## 0. Verdict
- **The lemma as stated in bwi section 4c, q_k(X) <= C_om/(c_k X), is FALSE** in the X_k -> X_k norm. A counterexample follows in section 3.
- The true scaling is **q_k(X) ~ X^{-1/2}**, not X^{-1}. There are two independent reasons:
  1. The weight gain of P_w is W^{-1}, not W^{-2} (section 2).
  2. A Doppler resonance: the perturbation of the advection speed w1 d1 acts on the street wavenumber xi1 = -k Omega, where the Oseen_k symbol is only nu k^2 Omega^2 (section 3).
- Lower bound [P for constant coefficients; P-sketch for the true wake]:
  q_k(X) >= (1 - eps) C_U / (nu k Omega sqrt(X)).
- Upper bound [E]:
  q_k(X) <~ (C_U + C_om) / (nu k Omega sqrt(X)).
- So q_k < 1/2 **needs** X > (2 C_U/(nu k Omega))^2:
  - k = 1: 66,655
  - k = 2: 16,664
  - k = 3: 7,406
- By comparison, bwi gave X_k = 2 C_om/c_k = 1449, 363, 162.
- At X = X_1 = 1449, q_1 >= 129.09/sqrt(1449) = 3.39 > 1/2. The ratio at X = X_k is about 3.39 for every k.
- **No bound of the form K_k/X holds.**

## 1. Exact time-harmonic kernel and pointwise domination [P]
The fundamental solution of L_k = ik Omega + d1 - nu Lap on R^2 is

  Gamma_k(x) = (1/(2 pi nu)) e^{x1/(2nu)} K_0(beta_k r/(2nu)),  with beta_k = sqrt(1 + 4 i nu k Omega) and Re beta_k > 1.

Check: substituting Gamma = e^{x1/2nu} g reduces L_k to -nu(Lap - beta^2/(4nu^2)) g.

- **(1a)** K_n(z) = ∫_0^∞ e^{-z cosh t} cosh(nt) dt for Re z > 0, and cosh t >= 1. This gives
  |K_n(a + b + i c)| <= e^{-b} K_n(a) for a, b > 0. [P]
- **(1b)** Hence, with the exact rate
  c_k := (Re beta_k - 1)/(2 nu):
  - |Gamma_k(x)| <= e^{-c_k r} Gamma_0(x)
  - |grad Gamma_k(x)| <= e^{-c_k r} (1/(2nu)) (1/(2 pi nu)) e^{x1/2nu} [K_0 + |beta_k| K_1](r/(2nu)) [P]
  - c_1 = 0.0058451, c_2 = 0.023299, c_3 = 0.052122. These agree with frb (c_k ~ nu k^2 Omega^2).
  - The damping is **in r, not in x1 - y1**. That is the precise form of the "e^{-c_k(x-y)}" factor in the bwi model.
- **(1c) Upstream/elliptic part.** For z1 < 0 we have e^{(z1 - r)/2nu} <= e^{-r/nu}. The upstream kernel is therefore confined to a length scale nu = 0.04.
  - The near-singular part obeys |grad Gamma_k| <= 1/(2 pi nu rho) + O(1) for rho < 2nu. It has L^1 mass about 2 on the ball of radius 2 nu.
  - So the upstream/local part of Oseen_k^{-1} div is a **local** operator with L^1 kernel mass L = O(1). [P for the form; L ~ 2-4, E]
  - It contributes q_loc <= L (C_U + C_om) sup_{tail} W^{-1} <= L (C_U + C_om) X^{-1/2}. [E]
- **(1d) Parabolic part.** In the wake cone, Gamma_0 ≈ (4 pi nu z1)^{-1/2} e^{-z2^2/(4 nu z1)}, the 1D heat kernel with time z1 and unit transverse mass. Asymptotically,
  grad Gamma_k ≈ Gamma_k [ (1 - beta_k)/(2nu) e1 - z2/(2 nu z1) e2 ] + O(Gamma_k/z1),
  with |1 - beta_k|/(2nu) = 0.3824 k-ish (≈ k Omega: the streamwise phase gradient). [P for the asymptotics of K_0, K_1]

## 2. Weight bookkeeping: P_w gains W^{-1}, not W^{-2} [P]
Take v = (u, zeta) in X_k with ||v|| = 1, i.e. W|u| <= 1 and W^2|zeta| <= 1. Assume |w| <= C_U W^{-1} and |omega_U| <= C_om W^{-2}. Then the flux

  f = w zeta + u omega_U satisfies |f| <= (C_U + C_om) W^{-3}.

- The Y_k norm is sup W^2|f|, so the gain over Y_k is exactly one factor W^{-1} ~ x1^{-1/2} in the wake. [P]
- bwi 4c used a local rate kappa(y) = C_om/y = C_om W^{-2}. That tacitly takes |u| ~ |zeta|.
  - In the X_k norm, u is measured with one weight less than zeta. It is also only log-controlled by BS(zeta) for non-oscillating zeta: the line density of W^{-2} vorticity is ~ y1^{-1/2}, which gives W|BS zeta| ~ log x1.
  - So the multiplier rate admissible in X_k is W^{-1}, not W^{-2}.
- **(2a) Upper-bound model** [E]: combine 1b-1d with |f| <= M W^{-3}, M = C_U + C_om. In the wake (W(x)^2 ≈ x1):
  - W(x)^2 |zeta_out(x)| <= M x1 [ k Omega ∫_X^{x1} e^{-c_k(x1-y1)} y1^{-3/2} dy1 + ... ] ≈ M k Omega/(c_k sqrt(x1)) = M/(nu k Omega sqrt(x1)).
  - The step uses the unit transverse mass of Gamma_0 and c_k ≈ nu k^2 Omega^2.
  - Hence q_k <~ K_k/sqrt(X) with K_k ≈ (C_U + C_om)/(nu k Omega) = 405.8, 202.9, 135.3 for k = 1, 2, 3. Adding the local part of 1c gives + L M, about 12-25, which is minor.
  - The z2/z1 part of the gradient gives ∫ y^{-3/2}(x-y)^{-1/2} ~ x^{-1} log, which is lower order.
  - **(b) Nonlocal Biot-Savart:** the output velocity from the potential (pressure) part of the Oseen tensor has kernel ~ rho^{-2}. It gives W|u_out| <~ M W^{-2} log x1 ~ X^{-1} log X, which is lower order [E]. The heat part gives |u_out| ~ |zeta_out|/(k Omega), so W|u_out| ~ W^{-1}/(k Omega), also lower order [E].
  - **(c) Weight ratio:** in the wake cone, W(x)/W(y) = (x1/y1)^{1/2}(1 + O(s)). It is absorbed in the y1^{-3/2} x1 factor above. Lateral targets have W(x) ~ r but Gamma ≤ e^{-s_z/2nu}, so only the local part (1c) acts there, and it gives <= L M W(x)^{-1}. [E]

## 3. Counterexample: Doppler resonance [P constant-coefficient core; P-sketch localisation]
**Core [P].** Freeze w1 ≡ w̄ (a constant). Then Oseen_k^{-1}(w̄ d1) is the Fourier multiplier

  m(xi) = i w̄ xi1 / (ik Omega + i xi1 + nu|xi|^2).

At xi = (-k Omega, 0) this gives |m| = |w̄| k Omega/(nu k^2 Omega^2) = |w̄|/(nu k Omega). An L^∞ (or any translation-invariant sup-type) multiplier norm is >= sup|m|, using wave packets. So the norm is >= |w̄|/(nu k Omega).

Interpretation: a speed change w̄ shifts the phase k Omega x1 by k Omega |w̄| per unit length. Over the damping length 1/c_k, the accumulated phase is |w̄| k Omega/c_k = |w̄|/(nu k Omega). The two quantities are the same.

**Localisation to the true tail [P-sketch].** Take the packet

  zeta = A phi((x1 - x0)/Lx) psi(x2/delta) e^{-i k Omega x1},

with A = 1/W(x0)^2 and support in x1 > X, so ||v||_{X_k} ≈ 1 (the u = BS(zeta) term is O(1/(k Omega W))). The relative errors are:
- transverse: nu/delta^2 against nu k^2 Omega^2, and the variation of w1 across delta, delta^2/(4 nu x0);
- streamwise: 1/(c_k Lx) and Lx/x0.

Choose delta^2 = 2 sqrt(nu x0)/(k Omega) and Lx = sqrt(x0/c_k). Then eps(x0) = O(1/(k Omega sqrt(nu x0)) + (c_k x0)^{-1/2}) -> 0.

With the Oseen wake w1(x1, 0) = -F/sqrt(4 pi nu x1) = -C_U x1^{-1/2}, this gives

  q_k(X) >= (1 - eps) C_U/(nu k Omega sqrt(x0)) for x0 >~ a few X.

Taking x0 = X(1 + o(1)) with a packet fully inside the tail, q_k(X) >= (1 - eps') 129.09/(k sqrt(X)).
- At X = 1449: q_1 >= 3.39 (1 - eps'), where eps' is roughly 0.2 [E].
- The statement "q_k <= C_om/(c_k X)" is contradicted for all X up to about 10^4 (k = 1).
- Asymptotically the claimed X^{-1} rate is contradicted by the X^{-1/2} lower bound.

Note: C_U/(nu Omega) = F/(sqrt(4 pi) nu^{3/2} Omega) = 129.09 is exactly bwi's "a". bwi applied it with rate y^{-3/2}. The Doppler term carries rate y^{-1/2}.

## 4. What this means for Route B, and the repair [open]
- Treating w as a perturbation of the Oseen tail is not viable at any practical X. The tail box would need X_1 >~ 6.7e4 (necessary) to 6.6e5 (by the E upper bound). This is consistent with the NIGHT_LOG note that the Volterra route fails as stated (loop gain ~44).
- **Repair [open]:** put the mean advection into the reference operator,
  D_0^w = ik Omega + (1 + w1) d1 + w2 d2 - nu Lap.
  Equivalently, conjugate by the WKB phase e^{-i k Omega theta(x)} with (1 + w1) d1 theta = 1.
  - The remainder then involves only grad w (|grad w| ~ C/x1 in the wake) and u omega_U.
  - These carry genuinely 1/y-type rates, times the extra transverse-shear factor.
  - A K/X lemma is plausible only for this conjugated operator. It must still be proved with the same kernel machinery as section 1.
- The u omega_U term needs a norm in which u is controlled by zeta with the oscillation gain 1/(k Omega). Examples: a norm on zeta only with u = BS zeta and a log-weighted velocity, or a dual-weighted H^{-1} norm. [open]

## 5. Status
| item | status |
|---|---|
| Exact Gamma_k, c_k = (Re beta_k - 1)/(2nu), and domination |Gamma_k| <= e^{-c_k r} Gamma_0 | [P] |
| Upstream part local, O(1) L^1 mass | [P] form, [E] constant |
| P_w gains only W^{-1} in X_k | [P] |
| bwi 4c lemma q_k <= C_om/(c_k X) | **false** (section 3) |
| Lower bound q_k >= (1 - eps) C_U/(nu k Omega sqrt X) | [P] core, [P-sketch] localisation |
| Upper bound q_k <~ (C_U + C_om)/(nu k Omega sqrt X) | [E] |
| Conjugated (Doppler-absorbed) tail lemma with K/X | [open] |

MORNING_RUNS: no entry proposed. No small computation closes a gap. The obstruction is structural.
