# 340: item-4 certification attempt (route B). Result: NEGATIVE on (1) and (2) as posed; item 4 still not certified

Script: `a340/cert340.py [R1] [R2]` (arb, prec 128; env KX340 x-cells, HE340 eta-step). Run: `KX340=200 HE340=0.005 python3 cert340.py 4 7` (229 s) -> `cert340_4_7.{log,json}`.

## (1) Smooth-cutoff H->w transfer of Lambda: written, certified, USELESS (k-cutoff)
Proved ingredients (all arb or exact):
- w-weight identity: Q_w = int w'^2 rho_w - ||w||^2 + 2 s(7)rho(7)w(7)^2 + 2 int_{>7}(s' + 2mu's) w^2 rho_w, so int w'^2 rho_w <= Q_w + ||w||^2.
- IMS with chi = cos(theta), zeta = sin(theta), theta = (pi/2)S7((eta-R1)/(R2-R1)), R2 <= 7 (rho_w = e^{eta^2/4} there):
  ||(chi w)'||_H^2 <= Q_w + (1 + sup(theta'^2 + zeta zeta'' + eta zeta zeta'/2)) ||w||^2.
- Flux defect of chi k absorbed by beta G' (L G' = 0, so B(u + beta G') = B(u) + beta <L(PG'), w1>).
- B^w(k) = B^H(chi k) + int_{|eta|>R1} I(k) rho_w - int_{annulus} I(chi k) rho_H, with coefficient sups enclosed on x-cells.

The obstruction: cutting k (not w) gives w1 = chi w + 2chi'k' + (chi'' + eta chi'/2)k. The drift terms make A1 = sup|3chi'' - eta chi'/2| = 5.69 and A0 = 6.97 at (R1, R2) = (4, 7). The result is **Q_H(chi k) <= 387 Q_w**, so Lambda_w <= 0.28 x 387 + O(250): vacuous.
- 337's "3-4x" estimate was for cutting w (Q_H(chi w)). That route needs k1 = L_H^{-1}(chi w + beta G'), which differs from k on the core by kappa G' + beta p (the 314 step (iii) structure).
- The core error is then linear in the tail mass b of w, with O(1) coefficients, so it is the full 314-template in Q-form. **NOT done.**
- The beta/||L(PG')||_H column prints nan (an exp-overflow/0*inf in the cell integral). It is irrelevant given the 387 factor and is not fixed.

**Gap:** the H value 0.98382 stands. The w-gap g(1 - e0 Lambda_w) is NOT certified.

## (2) kappa-fold ceiling K <= sup|m|: NOT provable by the direct route
The identity (w weight, exact):
  <L(mw), w>_w = -int m w'^2 rho + int (m + m''/2 + mu' m') w^2 rho + int_{|eta|>7} (m'w^2 + m w w') 2s rho
gives
  K <= M(1 + 1/g) + (A + B)/g + C sqrt(1 + 1/g)/sqrt(g),
with M = sup|m|, A = sup|m + m''/2 + mu'm'|, and B, C the outer terms.
- The literal ceiling K <= M fails at this level: w'^2 - w^2 is not pointwise positive, so low modes cost the factor 1 + 1/g, and the A term is O(10 M).
- Certified values (arb, uniform s' >= s):

| s >= | arb sup\|m\| | K_bar |
|---|---|---|
| 0 | 0.01768 | 0.1379 |
| 0.0953 | 0.01278 | 0.0900 |
| 0.5 | 0.00336 | 0.0173 |

- The float value is sup|m| = 0.00913. The arb enclosure is about 2x loose from cell wrapping (x and eta balls on h_{1+xi} - G and the Hermite recurrence). Tightening it needs a mean-value cell form; not done.
- K_bar(0) = 0.138 > 0.057, the unabsorbed full-row NK. **The certified kappa-fold absorption is worse than not absorbing.** The chain therefore keeps NK on the full rows (KF338 unset).

## (3) Float inputs chain336 still uses
- level-1/2 and level-3 ROWS F0, F1, F2, F0t, B0, Tb, Tft, Tc0-2: these are sup|c_tr +/- c_dat| on the data grid. c_dat is the march/POD data (float).
  - c_tr is closed-form (trace_part), and its sup could be arb'd.
  - Only the triangle form arb(c_tr) + sup|c_dat| could be certified, and sup|c_dat| stays data-float. **Not done.**
- RF = 0.01: an assumption.
- x_v = 29.9 and the 5 modes: POD fits.
- THD (thd(), arb moments on sympy, certified), mu_v and kernel constants (kern314, arb): certified.
- Chain arithmetic: planning float.

## Chain with all certified pieces actually available
This is chain337_lambda337_61.log: Lambda_bar_H(337, H weight, NOT transferred) and NK on full rows. x1 = 300.

| loop (N3) | a3(tau0) | Delta a3 | b0_A | Z2 | thr K_tr | Z1_max |
|---|---|---|---|---|---|---|
| 0.7020 | 0.5226 | 0.0875 | 47.66 (9.55 in N3) | 1817.46 | 0.70532 | 0.16017 |

Margin check: the chain tolerates 8 Lambda_bar (loop 0.78). A w-cut transfer needs to deliver a factor <= ~8.

## Status
Item 4 is **NOT certified**.
- Open: a w-cutoff transfer (314 template in Q-form) for Lambda.
- The kappa-fold stays on the full rows (certified absorption is counterproductive).
- The data rows stay float.
