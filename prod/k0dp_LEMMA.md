# k0dp_LEMMA — dipole structure of the potential channel on wake-structured F1
Item "k0-dipole-potential-cancel" (prefix k0dp). Pure mathematics. There is one few-second numerical evaluation of the closed-form sup in section 4; nothing is saved. No MORNING_RUNS entry.
Legend: [P] proved. [P|H] proved given the stated hypotheses. [P-model] proved for the Gaussian leading-order wake. [E] estimate. [open] not done.
Notation is from k0wl_LEMMA:
- nu = 0.04 (diameter 2, Re = 50).
- m' = 1/2 - 3m and sigma1 = 1 - 2m.
- C_U = 1.975 and C_Om = 2 C_U = 3.95 [E, F = 1.4].

## 0. Verdict
- **Dipole structure: TRUE [P].**
  - In Fix(S), w1 is even, w2 is odd, Omega_w is odd, omega_0 is odd, u01 is even and u02 is odd.
  - So F1 = w1 omega + u1 Omega_w is odd in x2 on every slice. Hence ∫F1 dx2 = 0.
  - Therefore F1 = d2 G with G(y1,y2) = ∫_{-inf}^{y2} F1, where G is even and ∫|G| dy2 <= mu1(y1) := ∫|y2||F1| dy2.
- **The claimed full gain of (1+|x1|)^{-1/2} in the k0wl norms: REFUTED [P].**
  - The first moment m1 = ∫ y2 F1 dy2 does not vanish. Explicit obstruction (section 3): m1 = C_U^2 sqrt(2 pi nu) x^{-1/2} ≈ 1.96 x^{-1/2}.
  - The k0wl slice and pointwise norms carry no x1-regularity. So the near range |x1-y1| < sqrt(nu x) keeps a log.
  - What survives in these norms: the log coefficient halves (2 log x becomes log x), and the constant improves by a nu-dependent amount.
- **Full gain holds conditionally [P|H-slab]** (section 5). It needs F1 = d2 G with G slowly varying in x1, i.e. |d1 G| <= K x^{-1}|G|-profile. Then |u02| <= C mu1/x ~ sqrt(nu/x) · (slice mass). Propagating this x1-regularity through the loop is [open].
- **Loop gain (section 4):**
  - In the k0wl norms with the dipole cut, the gain is < 1 at R = 100 for m <= 0.1: 0.40 at m = 0.05, 0.65 at m = 0.10. It is 0.97 at m = 1/8, which is borderline.
  - This is the leading-order constant with the near-field constant c_nf dropped, so it is [E].
  - Correction: k0wl's "about 44" omitted the kernel factor 1/(2 pi) and used 1/m' crudely. The plain Log channel, done carefully, already gives 1.0 to 2.2 (table below).

## 1. Parity and representation [P]
- The parities are listed in k0wl and k0x. Odd times even is odd, so F1 is odd and F2 is even.
- u02 has a potential part d1E * F1, with E = (1/2pi) log|z|.
- Integrate by parts in y2 only, over the full line, for each fixed y1 != x1. There are no boundary terms. This gives

  ∫ d1E(x-y) F1(y) dy2 = ∫ (d1d2E)(x-y) G(y) dy2,  with d1d2E(z) = -z1 z2/(pi |z|^4).
- Slice sup [P]: sup_{z2}|d1d2E(t,z2)| = 3 sqrt3/(16 pi) t^{-2} = 0.1034 t^{-2}, attained at |z2| = |t|/sqrt3. The L^1 slice norm is 1/(pi|t|).
- Hence, for every rho >= 1 [P]:

  |u02^pot(x)| <= ∫_{|t|<rho} S(y1)/(2pi|t|) dy1 + 0.1034 ∫_{|t|>rho} mu1(y1) t^{-2} dy1,  where t = x1-y1 and S = ∫|F1| dy2.

  The part with |t| < 1 is the near field from the pointwise Q1 norm, carried by c_nf [E] as in k0wl.

## 2. Moment of wake-structured F1 [P-model]
Hypothesis H-G (leading-order Oseen wake): w1 = -C_U x^{-1/2} e^{-y2^2/(4 nu x)} + w1^pot, with |w1^pot| <= C_p/r and C_p = F/(2pi) ≈ 0.22 [E]. Also Omega_w ≈ -d2 w1.
- Gaussian part of w1 omega: sup|y2| e^{-y2^2/4nu x} = sqrt(2 nu x/e). So mu <= sqrt(2 nu x/e) × (its slice bound).
- u1 Omega_w: ∫|y2||Omega_w| = 2 sqrt(pi nu x) C_U x^{-1/2} = sqrt(pi nu x) ∫|Omega_w|.
- Hence mu1 <= c_d sqrt(nu x) S_bound, with c_d = max(sqrt(2/e), sqrt(pi)) = 1.7725 [P-model].
- The w1^pot omega piece is not concentrated in the wake. Its slice mass is smaller by C_p x^{-1/2}. Through the plain Log channel it contributes <= C_p R^{-1/2-m}/(pi e m'), which is < 0.01 at R = 100 [P|H].

## 3. Explicit obstruction: the moment is nonzero [P-model]
- Take omega = Omega_w, the wake's own vorticity (a heat-channel output of the wake forcing).
- Then F1 = 2 w1 Omega_w = -d2(w1^2). So G = -w1^2 and

  m1 = ∫ y2 F1 dy2 = ∫ w1^2 dy2 = C_U^2 sqrt(2 pi nu) x^{-1/2} = 1.955 x^{-1/2} (nu = 0.04),

  which is not 0.
- This is only a dipole: m0 = 0 and m1 != 0.
- The quadrupole-type cancellation behind a full u02 = O(x^{-1/2} S) is not a parity fact. It comes from slow x1-variation, not from moment vanishing.
- In norm terms: an odd pair of strips at y2 = ±c sqrt(nu x), of thickness h >= 1 and length l, has m1 = c sqrt(nu x) S. On the strip it gives |u02| ≈ (S/2pi) log(c sqrt(nu x)/h), with no gain. Such F1 is Y0-admissible.

## 4. Loop gain with the dipole cut [P structure; constants E]
Insert mu1 <= c_d sqrt(nu x) S and S <= N x^{-sigma1} into section 1. At leading order in rho/x, the bound is (1/pi) log rho + (3 sqrt3/8pi) c_d sqrt(nu x)/rho.
- Minimising: rho* = (3 sqrt3/8) c_d sqrt(nu x) = 0.230 sqrt x (nu = 0.04; valid for x >= 19). This gives

  |u02^pot| <= N x^{-sigma1} (1/2pi)(log x + b),  with b = -0.94.
- Allowing the upstream variation of mu over (x/2, x) multiplies the far term by up to (1+2^{1/2-2m})/2 = 1.21, which gives b = -0.56 (still leading order).
- The near field adds c_nf to b [E].
- Compare the plain Log channel: (1/2pi)(2 log(1+x) + C). The coefficient is halved.
- The potential-block loop, with u02 -> F2 via u02 Omega_w (factor C_Om (1+R)^{-m}), then has gain

  G(m,R) = (C_Om/2pi)(1+R)^{-m} sup_{x>=R} x^{-m'}(log x + b).

  For R >= e^{1/m'-b} this equals (C_Om/2pi) R^{-(1/2-2m)}(log R + b). Otherwise the sup equals (1/(e m')) e^{b m'}.

Values (b = -0.56 "dip"; b+1 = "c_nf = 1"; plain Log with 2 log x + 1):

| m | R=50 | R=100 | R=200 | R=400 | R=1000 |
|---|---|---|---|---|---|
| 0.05 dip / c_nf=1 / Log | .44/.57/1.16 | .40/.50/1.02 | .36/.43/.88 | .31/.37/.74 | .25/.29/.59 |
| 0.08 | .56/.72/1.47 | .53/.66/1.34 | .49/.60/1.20 | .45/.53/1.06 | .38/.44/.89 |
| 0.10 | .70/.85/1.73 | .65/.80/1.61 | .61/.74/1.49 | .57/.67/1.35 | .50/.58/1.17 |
| 0.125 | 1.06/1.20/2.41 | .97/1.10/2.21 | .89/1.01/2.03 | .82/.92/1.86 | .73/.82/1.66 |
| 0.15 | 2.5/2.6/5.3 | 2.3/2.4/4.7 | 2.0/2.1/4.3 | 1.8/1.9/3.9 | 1.6/1.7/3.4 |

**Where the gain is below 1 [E]:**
- With the dipole cut, G < 1 at R = 100 for every m <= 0.10, even with c_nf = 1. The same holds for m = 1/8 once R >= 400 (c_nf = 1) or R >= 100 (c_nf = 0).
- The gain is smaller for small m because m' = 1/2 - 3m grows. However, the other k0wl tail rows decay only like R^{-m}, and m < 1/10 needs the alternative Q2 weight (k0wl section 3). So m ≈ 0.08 to 0.10 is the working window.

**Status:**
- Formula structure [P|H-G].
- The leading-order-in-rho/x replacement S(y) ≈ S(x) and mu(y) ≈ mu(x) is [E]; a rigorous version costs the factor 1.21, which is already included in b = -0.56.
- c_nf is [E, not enclosed].
- C_U and C_Om are [E].
- Only the critical row F1 -> u02 is treated. The other potential rows (F2 -> u01 and F2 -> u02) have margins of 1/2 or more [k0wl section 2] and are small. The full 2x2 block norm is not assembled [open].

## 5. Conditional full gain [P|H-slab]
- Hypothesis H-slab: F1 = d2 G with G even, ∫|G| dy2 <= mu1, and ∫|d1 G| dy2 <= K mu1/x.
- Write u02^pot = d1 d2 (E*G) and split E*G into the 1-D slab part plus the remainder. Then |u02| <= (1/2 + K') mu1/x, and the log is absent. So

  u02 = O(c_d sqrt(nu) x^{-1/2} S): the claimed (1+|x1|)^{-1/2} gain.
- The resulting loop gain is ~ C_Om c_d sqrt(nu) R^{-(1-3m)} (1+K'), which is < 0.05 at R = 100 [P|H-slab].
- The section 3 example (G = -w1^2) satisfies H-slab with K = 1 [P-model].
- [open] H-slab is propagated by the loop only if x1 d1 is bounded on L^{-1}. The commutator [x1 d1, L] = -d1 + 2 nu d1^2 loses derivatives. B_w contributes the harmless extra term B_{x d1 w}, of size O(1) × B_w. So an extra x d1 norm component would be needed in X0/Y0, and that is not done.

## 6. Status table
| claim | status |
|---|---|
| F1 odd, m0 = 0, F1 = d2 G | [P] |
| d1d2E slice sup 3sqrt3/(16 pi t^2) | [P] |
| mu1 <= 1.77 sqrt(nu x) S for wake-structured F1 | [P-model] |
| m1 != 0 (1.96 x^{-1/2} for omega = Omega_w) | [P-model]; refutes the unconditional x^{-1/2} gain |
| Log coefficient 2 -> 1 in the u02 <- F1 channel; b = -0.56 | [P] structure, [E] constants |
| Loop gain < 1 at R=100 for m <= 0.10 (0.40-0.80) | [E] (c_nf, C_Om not enclosed) |
| Full x^{-1/2} gain under H-slab | [P|H]; propagation [open] |
| Full block resolvent b^w | [open] |
