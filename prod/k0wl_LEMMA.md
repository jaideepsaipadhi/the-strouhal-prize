# k0wl_LEMMA — a k=0 pair with slice (L^1-in-x2) flux norms, for linearising about e1 + w
Item "k0-wake-linearised-pair" (prefix k0wl). Pure mathematics.

Legend: [P] proved here. [P-model] proved for the whole-plane steady Oseen operator. [E] estimate. [open] not done.

Tiny checks, each a few seconds and not saved in prod: one 1-D quadrature for C_3 (section 3). No MORNING_RUNS entry.

Notation follows k0x_FIX and k0ls_LEMMA:
- s = r - x1, W = (1+r)^{1/2}(1+s)^{1/2}, P = (1+r)^{1/2}(1+s).
- L omega = d1 omega - nu Delta omega = div F, with u = O * F^perp.
- The kernels (k0ls section 0) are:
  - omega = -grad Gamma * F;
  - u1 = -O_11 * F2 + O_12 * F1;
  - u2 = -O_21 * F2 + O_22 * F1;
  - O_11 = Gamma - d1(nu Gamma + E), O_12 = O_21 = -d2(nu Gamma + E), O_22 = nu d1 Gamma + d1 E.
- Fix(S) parities: omega_0 odd, u_{0,1} even, u_{0,2} odd.

## 0. Why a slice norm is the right object
The k0ls counterexample shows the following. The pointwise flux weight P lets a sqrt X x sqrt X box of F1 carry slice mass ∫|F1| dx2 = O(1). The potential kernel d1 E (which is scale-invariant, of degree -1) turns that into u_{0,2} = O(1).

Physical fluxes have much smaller slice mass. For the wake itself, ∫|u_1 omega| dx2 ~ x^{-1/2} · x^{-1} · x^{1/2} = x^{-1}.

Every potential channel (d_i E) and every heat channel (Gamma, grad Gamma) has an exact or asymptotic sup-in-x2 or L^1-in-x2 kernel bound. So data measured slice by slice feeds 1-D convolution inequalities in x1 with explicit exponents. That is the whole design.

**Slice kernel bounds.** For t = x1 - y1:
- [P] sup_{z2} |d1 E(t, z2)| = 1/(2 pi |t|), and sup_{z2} |d2 E(t, z2)| = 1/(4 pi |t|). These are elementary: |z2|/|z|^2 <= 1/(2|t|).
- [P] sup_{z2} Gamma(t, z2) = Gamma(t, 0) <= (4 pi nu t)^{-1/2} for t > 0. For t < 0 the bound is (4 pi nu |t|)^{-1/2} e^{-|t|/nu}. Proof: Gamma = (2 pi nu)^{-1} e^{z1/2nu} K0(|z|/2nu), K0 is decreasing, and K0(x) <= sqrt(pi/2x) e^{-x}.
- [E] ||d2 Gamma(t, ·)||_{L^1} <= 2 (4 pi nu t)^{-1/2}(1 + o(1)) and ||d1 Gamma(t, ·)||_{L^1} <= c_1/t for t -> +infinity. Upstream, both decay exponentially. As t -> 0 both are O(log(1/|t|)), which is integrable. The explicit constants and the O(1)-t range have not been enclosed.

## 1. The pair (X_0^wl, Y_0^wl), with margin parameter m in (0, 1/6)
Set a1 = s_w = 1/2 - m, a2 = 1/2 + m, sigma1 = 1 - 2m, sigma2 = 1.

**X_0 (Fix(S))**, where ||v|| is the maximum of:
- sup (1+r)^{a1} |u_{0,1}|
- sup (1+r)^{a2} |u_{0,2}|
- sup P |omega_0|  (pointwise, the same as k0x)
- Sigma_omega := sup_{x1} (1+|x1|)^{s_w} ∫ |omega_0(x1, x2)| dx2  (NEW slice norm)

**Y_0 (flux; quotient over div F = g as in k0x)**, where ||F|| is the maximum of:
- sup Q1 |F1|, with Q1 = (1+r)^{sigma1}(1+s)
- sup Q2 |F2|, with Q2 = (1+r)^{3/2-4m}(1+s)
- sup_{x1} (1+|x1|)^{sigma1} ∫ |F1| dx2  (slice)
- sup_{x1} (1+|x1|)^{sigma2} ∫ |F2| dx2  (slice)

The pairs for k != 0 are unchanged: u_k in W^{-1}, omega_k in W^{-2}, and F_k in W^{-2} as in wc_NORMS.

**Wake membership [P given H]:** the steady wake itself lies in X_0. It satisfies |w1| ~ C_U x^{-1/2}, |w2| ~ x^{-1}, P|Omega_w| is bounded, and ∫|Omega_w| dx2 ~ 2 C_U x^{-1/2}. The exponents a1 = s_w = 1/2 - m < 1/2 leave slack m. This is consistent with the lipx convention, in which the wake sits inside u_0.

**Recommended value:** m = 1/8 (all margins 1/8). The range allows up to m = 3/20 with the log-channel margin m' = 1/20 (section 2).

## 2. Inverse (whole-plane Oseen, flux -> X_0): channel-by-channel exponent budget
Slice data are m_i(y1) = ∫|F_i(y1, ·)| <= N (1+|y1|)^{-sigma_i}. Each channel reduces to a 1-D integral. The two basic integrals are:
- (Beta) ∫ (1+y)^{-sigma}(x-y)^{-1/2} dy <= B(1 - sigma, 1/2) x^{1/2 - sigma} for sigma < 1. For sigma = 1 it is <= x^{-1/2}(log x + 2).
- (Log) ∫_{|x-y|>1} (1+|y|)^{-sigma}|x-y|^{-1} dy <= (2 log(1+x) + C_sigma) x^{-sigma}.

The part |x - y| < 1 of each potential channel is taken from the pointwise norm Q_i. That part is O(Q_i^{-1}(x) log) [E].

| output | from F1 (slice sigma1 = 1-2m) | from F2 (slice sigma2 = 1) | need | margin |
|---|---|---|---|---|
| u_{0,1} (a1 = 1/2-m) | d2 E: Log gives x^{-(1-2m)} log | Gamma: Beta gives x^{-1/2} log x | x^{-1/2+m} | m (both) |
| u_{0,2} (a2 = 1/2+m) | d1 E: Log gives x^{-(1-2m)} log | d2 E: Log gives x^{-1} log | x^{-1/2-m} | 1/2-3m = m' >= 1/20; 1/2-m |
| Sigma_omega (s_w = 1/2-m) | d1 Gamma L^1 ~ 1/t: Log gives x^{-(1-2m)} log | d2 Gamma L^1 ~ t^{-1/2}: Beta gives x^{-1/2} log x | x^{-1/2+m} | 1/2-m; m |
| P omega_0 pointwise | as in k0ls (I): a <= f1, a <= f2 - 1/2 | | | 1/2-2m; 1-4m |

Status:
- [P] The 1-D slice arithmetic, given the slice kernel bounds of section 0.
- [E] The pointwise near-field pieces. The lateral and upstream sector (|x1| << r), where slices do not localise in x2: the k0ls-type bound off-wake uses Q_i ~ r^{2-2m} >= r^{2-2m}, and the check far-part <= Sigma · 4 log r / r was done by hand for the u_{0,2} channel only.
- [E] The d_i Gamma L^1 constants.

**Consequence [E]:** b_0^{wl} = ||L^{-1} div||_{Y_0 -> X_0} (whole plane) is finite. It is bounded by C(nu)·(1/m + 1/m') times the kernel constants. It is not yet explicit: [open] numerically. Section 5 lists what is needed.

**Exterior transfer:** boundary correction at r = R, as in k0ls. [E]

**Why m <= 3/20 is forced within this family [P, arithmetic]:**
- sigma2 = 1 is capped by the orbit row (section 3).
- The Sigma_omega <- F2 channel needs s_w <= sigma2 - 1/2 - m, so s_w <= 1/2 - m.
- B' needs sigma2 <= a2 + s_w, so a2 >= 1/2 + m.
- The u_{0,2} <- F1 log channel needs a2 <= sigma1 - m' = a1 + s_w - m' = 1 - 2m - m'.
- Together these give 3m + m' <= 1/2.
- Wake rows (section 4) decay at rate min(1/2 - a1, 1/2 - s_w) = m.
- So the slice pair gives rate m < 1/6, a modest gain over the k0ls power-weight cap of 1/8. **Slice norms alone do not beat the "w as perturbation" barrier.** They do fix b_0 (section 6).

## 3. Lemma B' rows (explicit constants)
**Pointwise rows [P]:**
- u01 omega0: (1+r)^{-a1}·P^{-1} = (1+r)^{-(1-m)}(1+s)^{-1} <= Q1^{-1}. Constant 1, slack m.
- u02 omega0: (1+r)^{-(1+m)}(1+s)^{-1} <= Q2^{-1}, because 3/2 - 4m <= 1 + m for m >= 1/10. For m < 1/10, use the choice Q2 = (1+r)^{1+m}(1+s). Every channel above still has margin, since f2 enters only via slices plus a near field [E]. Constant 1.
- Orbit rows u_j omega_{-j}: |.| <= ||u_j|| ||omega_{-j}|| W^{-3}, and W^{-3} = (1+r)^{-3/2}(1+s)^{-3/2} <= Q_i^{-1}. Constant 1.

**Slice rows [P]:**
- ∫|u0i omega0| dx2 <= sup_slice |u0i| · ∫|omega0| <= (1+|x1|)^{-a_i}(1+|x1|)^{-s_w}·||u|| ||omega||, using 1 + r >= 1 + |x1|.
- F1: exponent a1 + s_w = 1 - 2m = sigma1. Constant 1.
- F2: a2 + s_w = 1 = sigma2. Constant 1.

**Orbit slice row:**
- ∫ W^{-3} dx2 <= C_3 (1+|x1|)^{-1}.
- C_3 = sup_{x1} (1+|x1|) ∫_R (1+r)^{-3/2}(1+s)^{-3/2} dx2 = 2 sqrt 2 = 2.828. The supremum is reached as x1 -> +infinity.
- Status: the asymptotic value 2 sqrt 2 = ∫(1+t^2/2)^{-3/2} dt is [P]. That it is a supremum, not exceeded at finite x1, is [E]: quadrature over x1 in [-1e3, 1e6] gave max 2.8285, with the quadrature tolerance at the 1e-4 level.
- Hence the orbit -> k=0 bilinear row constant is C_3 <= 2.83 [E], not 1.

**k != 0 outputs from k = 0 inputs [P]:**
- u_k omega_0: W^{-1}P^{-1} = (1+r)^{-1}(1+s)^{-3/2} <= W^{-2}. Constant 1.
- u_0 omega_k: (1+r)^{-a1} W^{-2} <= W^{-2}. Constant 1.
- The Fix(S) parities are unchanged.

**Summary:** the bilinear constant is max(1, C_3) = 2.83 [E], so the NK Lipschitz constant is 2 C_B = 5.66. The pointwise and k = 0 x k = 0 rows keep constant 1 [P]. Only the orbit-into-k=0 slice row grows, by C_3.

## 4. Tail rows
**(a) Treating w as a perturbation of e1 in this pair [P given H1s, H4s].** The hypotheses are:
- H1s: |w1| <= C_U(1+|x1|)^{-1/2} on slices, and |w1| <= C_U^perp (1+r)^{-1} where s >= r/2.
- H2: |w2| <= C_2(1+r)^{-1}.
- H4s: ∫|Omega_w| dx2 <= C_Om (1+|x1|)^{-1/2}, and |Omega_w| <= C_om W^{-2}.

The rows, relative to their Y_0 weights on r > R:
- w1 omega0 -> F1 slice: C_U (1+|x1|)^{-1/2-s_w+sigma1} = C_U (1+|x1|)^{-m}. The lateral part |x1| < R, |x2| > R is <= C_U^perp C R^{-1/2}.
- u01 Omega_w -> F1 slice: C_Om (1+|x1|)^{-m}.
- w2 omega0 -> F2 slice: C_2 (1+R)^{-(1/2-m)}.
- u02 Omega_w -> F2 slice: C_Om (1+R)^{-m}. Here a2 + 1/2 - sigma2 = m.
- Pointwise rows: all decay at least like (1+R)^{-m}, with constants C_U, C_om, C_2.

Result: ||Delta_R^{e1}|| <= (1+R)^{-m}(C_U + 2 C_Om) + O(R^{-1/2+m}) + orbit(tau_j + sigma_j).

Numbers:
- At leading order ∫|Omega_w| = 2 × deficit, so C_Om ≈ 2 C_U = 3.95 [E; F = 1.4 assumed, as in wake-decay-constants].
- m = 1/8, R = 100: 0.562 × (1.975 + 7.90) = 5.55.
- m = 3/20: 0.50 × 9.88 = 4.9.
- Does not close [P arithmetic on E inputs]. This matches k0ls: linearising about e1 is dead in slice norms too.

**(b) Linearising about e1 + w_as**, where w_as is the leading Oseen wake (Theorem 1' of wake-linearized-farfield):
- Delta_R involves only w - w_as and Omega_w - Omega_as.
- If |w - w_as| <= kappa2 (1+r)^{-1} log(e+r) and ∫|Omega_w - Omega_as| dx2 <= kappa2' (1+|x1|)^{-1} log (second-order wake; [E], kappa's not enclosed), then each row in (a) gains (1+R)^{-1/2} log(e+R).
- So ||Delta_R^{wl}|| <= (1+R)^{-1/2-m} log(e+R)(kappa2 + 2 kappa2') + orbit. At R = 100 with m = 1/8: 0.056 × 4.62 = 0.26 (kappa2 + 2 kappa2').
- [P given H] for the row algebra; the inputs are [E].
- The price: b^w = ||(L + B_{w_as})^{-1}||_{Y_0 -> X_0} replaces b_0 (section 5).

## 5. The model inverse b^w: reduction and status [open]
- In this pair ||B_{w_as}|| restricted to r > R is <= (1+R)^{-m}(C_U + 2 C_Om). A Neumann series around L^{-1} needs b_0^{wl}(1+R)^{-m}(C_U + 2 C_Om) < 1, which is the same wall as (a).
- **Volterra route [open, sketch].** In the heat channels (Gamma, grad Gamma) the slice kernels are causal: upstream (t < 0) contributions are e^{-|t|/nu} small. The wake coefficients decay like x^{-m} relative to the drift. For such a Volterra operator the Gronwall resolvent bound is exp(K/m) × (upstream corrections), with no smallness condition, because ∫ x^{-m} d(log x)·(kernel) converges when weighted correctly.
- The obstruction to making this rigorous is the potential channels d_i E. They are elliptic, so not causal. They feed u_{0,1} and u_{0,2}, which re-enter through u·Omega_w. Their contribution per loop is relatively O(C_Om x^{-m}) through the Log integral, with no causal ordering.
- Needed lemma: a two-block (heat Volterra | potential bounded) resolvent estimate, with the potential block's loop gain (1+R)^{-m} C_Om (1/m') required to be < 1. At m' = 1/20 that gain is 20 × 0.56 × 3.95 ≈ 44. So even this route needs R large, unless the potential loop is shown to cancel. u_{0,2} from an odd F1 with the wake's own structure is a dipole, which suggests it does, but this is not proved.
- Honest verdict: b^w is [open]. The pair makes the question well-posed (all rows finite, b_0 finite) but does not answer it.

## 6. Test against the k0ls box counterexample [P-model]
Data (k0ls section 1): F1 = X^{-1/2} sign(y2) on Q ∪ Q*, with Q = (X - sqrt X, X) x (0, sqrt X), and F2 = 0.
- Output: (1+r)^{a2}|u_{0,2}(x*)| >= (c0 - o(1)) X^{a2} X^0 = c0 X^{1/2+m}, where c0 = 0.2132.
- Y_0 norm:
  - slice term: (1+X)^{sigma1} · 2 X^{-1/2} X^{1/2} = 2 X^{1-2m}(1+o(1));
  - pointwise term: Q1|F1| <= (3X)^{1-2m} · 2 · X^{-1/2}, which is of order X^{1/2-2m}, smaller.
- **Ratio: c0 X^{1/2+m} / (2 X^{1-2m}) = (c0/2) X^{-(1/2-3m)} -> 0.** At m = 1/8 this is 0.107 X^{-1/8}. The counterexample is defeated.

**The whole box family [P-model, for rectangles in the wake]:**
- Box of width h, length l <= X, amplitude A, at distance ~X.
- Constraints: A <= Q1^{-1} ~ X^{-(1-2m)}, and slice A · 2h <= X^{-(1-2m)}.
- d1 E scaling gives |u_{0,2}| <= (A h / pi)(1 + log(l/h)).
- So the weighted output is <= X^{1/2+m} X^{-(1-2m)}(1 + log X)/(2 pi) = X^{-(1/2-3m)}(1 + log X)/(2 pi).
- Its maximum over X is <= 1/(2 pi e m') + 1/(2 pi) (m' = 1/2 - 3m): 0.63 at m = 1/8, 1.33 at m = 3/20. Bounded.
- By contrast, in the k0x pair the same family gives c0 sqrt X, which is unbounded.

## 7. Status table
| item | status |
|---|---|
| Slice kernel bounds for d_i E, sup Gamma | [P] |
| L^1-slice constants of d_i Gamma | [E] |
| Pair with slack m < 1/6; the wake lies in X_0 | [P given H] |
| 1-D slice channel exponents (section 2 table) | [P] arithmetic; near-field and lateral [E] |
| b_0^{wl} finite (whole plane, exterior) | [E]; explicit value [open] |
| Box counterexample and every wake rectangle bounded (0.63 at m = 1/8) | [P-model] |
| B' constants: 1 pointwise and k0 x k0; orbit slice C_3 = 2 sqrt 2 ≈ 2.83 | 1: [P]; C_3 asymptotic [P], sup [E] |
| Tail about e1: (1+R)^{-m}(C_U + 2 C_Om) ≈ 5.5 at R = 100 | [P given H], dead |
| Tail about e1 + w_as: (1+R)^{-1/2-m} log(e+R)(kappa2 + 2 kappa2') ≈ 0.26 kappa-sum | [P given H]; kappas [E] |
| Cap m < 1/6 for slice-power pairs | [P] within the family |
| b^w (model inverse with w_as) | [open]; Volterra route sketched, and its potential loop gain ~44 is not small |

No MORNING_RUNS entry: no small computation certifies b^w, which is the gap that matters.
