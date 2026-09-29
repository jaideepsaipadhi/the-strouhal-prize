# ASM_UA2 — exponent check and proof attempt for the UA2 anisotropic Farwig convolution lemma (item asm-ua2-lemma)

Pure mathematics. No computation was run. No MORNING_RUNS entry.

Notation: r=|x|, s(x)=|x|-x1 >= 0 (the wake is s=O(1)). W=(1+r)^{1/2}(1+s)^{1/2}.
Steady 2D Oseen (U=1, nu normalised; constants depend on Re only):
- Scalar kernel Phi(z) = (2pi)^{-1} e^{z1/2} K0(|z|/2).
  For |z|>=1: |Phi| <~ |z|^{-1/2} e^{-s/2} and |grad Phi| <~ |z|^{-1} e^{-s/4}.
- Velocity tensor E(z) (momentum forcing -> velocity): E = E^iso + E^wake. The isotropic part is O(|z|^{-1}). The wake part is, to leading order, E^wake_11 ~ c0 |z|^{-1/2} e^{-z2^2/(4|z|)} with c0>0. E^wake_12, E^wake_21 = O(|z|^{-1}) and are odd in z2. E^wake_22 has no |z|^{-1/2} term. Overall |E(z)| <~ (|z|(1+s))^{-1/2} for |z|>=1, and log near 0.
- The UA2 data class (k0f_LEMMA §5) is |F| <= (1+r)^{-3/2}(1+s)^{-d}, with outputs u0 <= (1+r)^{-1/2}(1+s)^{-b} and omega0 <= (1+r)^{-1}(1+s)^{-g}.
- The vorticity nonlinearity is div(u omega), with flux F=(F1,F2)=(u1 omega, u2 omega). Its momentum form is f = omega u^perp = (-F2, F1). So u = E*f and omega = -grad Phi * F.
- Fix(S) parities in y2: u1 even, u2 odd, omega odd, hence F1 odd and F2 even.

## 1. The circle integral (elementary) [P]
Let J_d(rho) = ∫_{|y|=rho} (1+s(y))^{-d} dsigma. Since s = rho(1-cos theta), the change of variables t = rho^{1/2} theta near theta=0, together with the bound s >= 2rho theta^2/pi^2 on |theta|<=pi, gives:
  J_d(rho) ≍ rho^{1/2}                   if d > 1/2,
  J_d(rho) ≍ rho^{1/2} log(2+rho)        if d = 1/2,
  J_d(rho) ≍ rho^{1-d}                   if d < 1/2.
Consequence: ∫_{1<|y|<X} (1+|y|)^{-3/2}(1+s)^{-d} dy ≍ log X for every d > 1/2. **The data class is not in L^1, whatever d is.** The mass sits in the wake strip |y2| < |y|^{1/2}, where (1+s)^{-d} ≍ 1. So d cannot remove it.

## 2. Exponent check of the stated triple (b+g >= d, d > 1/2): NEGATIVE as stated [P, modulo the cited kernel lower bound]
**Claim.** For any d, there is F in the class, even of Fix(S) type, whose velocity u1 at the wake point x=(X,0) satisfies u1(x) >= c X^{-1/2} log X. So u0 <= (1+r)^{-1/2}(1+s)^{-b} fails at s=0 for every b.

**Proof.**
- Take F1 = 0 and F2 = (1+r)^{-3/2} chi(|y2| < |y1|^{1/2}, y1>1). F2 is even, so it is admissible on Fix(S), and it is in the class for any d because s <= 1 on its support.
- Then u1(x) = -∫E_11(x-y)F2(y)dy - ∫E_12(x-y)·0.
- For 1 < y1 < X/2: z = x-y has |z| ≍ X and z2^2/|z| <= 2y1/X <= 1. So E^wake_11(z) >= c0 e^{-1/4} X^{-1/2}, while |E^iso| + |error| <= C X^{-1}.
- The integral over that region is >= (c0 e^{-1/4} X^{-1/2} - C X^{-1}) · 2∫_1^{X/2} y1^{-1} dy1 ≍ X^{-1/2} log X.
- The regions y1 > X/2 and |y-x| < X/2 add O(X^{-1/2}) (§3 counts). So they cannot cancel the log. ∎
- (The sign of the overall contribution is fixed by the choice F2 >= 0.) The only cited ingredient is the leading wake asymptotics of E_11 (Oseen 1927; Guillod–Wittwer 2015, 2D). This is the rigorous version of the "E*F gives X^{-1/2} log X" heuristic in k0f_LEMMA §3, which previously had no lower bound.

**Diagnosis.** The condition d > 1/2 in k0f_LEMMA §5 was aimed at the wrong integral. The log does not come from the kernel strip integral. It comes from ∫F2 over the wake, and s-decay of the data cannot remove it. The actual obstruction is **the r-exponent of the even component F2, which meets the even wake kernel E_11**. The requirement b+g >= d (for Lemma B) is harmless; see §3.

## 3. Repaired lemma (UA2'): component-split data [P for the exponent counts; constants not explicit]
Data class Y': |F1| <= (1+r)^{-3/2}(1+s)^{-d}, |F2| <= (1+r)^{-3/2-e}(1+s)^{-d'}, with e > 0, 0 < d, d' arbitrary, and F in Fix(S).
Outputs: |u| <= M (1+r)^{-1/2}(1+s)^{-b} with 0 <= b < 1/2, and |omega| <= M (1+r)^{-1}(1+s)^{-g} with g = min(d, d', 1/2).

The proof goes by dyadic regions, with x at distance X >> 1. I write only the wake point s(x)=O(1) and the off-wake point s(x)≍X; intermediate s interpolate.

**(u, wake point).** A three-region split:
- R1, |y| < X/2: |E(x-y)| <= C X^{-1/2}. The F2 part gives X^{-1/2}∫(1+r)^{-3/2-e} dy-strip mass <= C X^{-1/2} ∫ rho^{-1-e} = C_e X^{-1/2}. The F1 part: since f = (-F2, F1), F1 enters u1 through E_12 (odd, O(|z|^{-1})) and u2 through E_22 (no wake term, O(|z|^{-1})). The F1 contribution is therefore <= C X^{-1} log X <= C X^{-1/2}. [P-count]
- R2, |x-y| < X/2: |F| <= C X^{-3/2} on the strip |y2| < X^{1/2}, and off it F decays by (1+s)^{-d}. ∫_{|z|<X/2}|E(z)| dz <= C X ∫ ... gives ∫_{|z|<X/2} (|z|(1+s(z)))^{-1/2} dz ≍ ∫_0^X rho^{-1/2} J_{1/2}(rho) d rho ≍ X log X. **Too crude.** Refined: the strip of F has width X^{1/2} around x, and the |z|^{-1/2} wake of E is aligned with it only for z1 > 0. That gives X^{-3/2}·∫_0^{X/2} dz1 ∫_{|z2|<X^{1/2}} (z1(1+z2^2/z1))^{-1/2} dz2 ≍ X^{-3/2}·∫ z1^{-1/2}·z1^{1/2} log(X/z1) dz1 ≍ X^{-1/2}. [P-count] (The log(X/z1) integrates to O(X).)
- R3, |y| > 2X: |E| <= C|y|^{-1/2}, |F| <= |y|^{-3/2}. On the strip, ∫ |y|^{-2}·|y|^{1/2} d|y| ≍ X^{-1/2}. [P-count]
- Total: u(x) <= M X^{-1/2}. **The log is gone exactly when e > 0.**

**(u, off-wake point, s≍X).** In R1, E(x-y) is isotropic, so O(X^{-1}), times ∫_{|y|<X}|F| ≍ log X. That gives X^{-1} log X <= C X^{-1/2-b} for every b < 1/2. **This is why b < 1/2 strictly: log(2+r) is lost off the wake.** R2 gives <= X^{-3/2-d}·X ... <= X^{-1/2-b}. R3 is as before. [P-count]

**(omega).** omega = -(∂1Phi*F1 + ∂2Phi*F2).
- Wake point: ∂2Phi is odd in z2 and F2 is even, so their contribution vanishes on the axis to leading order. Off the axis it is bounded by X^{-1}·∫... The ∂1Phi*F1 contribution is <= X^{-3/2} log X. R2: X^{-3/2}·∫_{|z|<X}|grad Phi| ≍ X^{-3/2}·X^{1/2} = X^{-1} (k0f §4(c)). So omega <= M X^{-1} at s=O(1).
- Off-wake point: grad Phi(x-y) <= e^{-cX} on R1. R2 gives F(x)·X^{1/2} ≍ X^{-3/2-d}·X^{1/2} = X^{-1-d}, i.e. g <= d (and g <= d' for F2). Data from the wake cannot reach x except through the e^{-s/4} tail. So g = min(d, d') works. I cap at g <= 1/2 only to stay in the regime the counts were done in. [P-count]

**Lemma B compatibility (the old condition).**
- F1 = u1 omega: (1+r)^{-1/2-1}(1+s)^{-b-g}. That lies in Y' iff b+g >= d. This is the old condition, now satisfiable, e.g. with d = g and b >= 0.
- F2 = u2 omega needs **u2 <= (1+r)^{-1/2-e}(1+s)^{-b2}** with e > 0 and b2+g >= d'. So UA2' must carry u2 with its own, faster weight. This is consistent with the physical wake: u2 = O(r^{-1}), from ∂2u2 = -∂1u1 across a width r^{1/2}. Whether the Oseen inverse returns u2 with e > 0 from Y' data: u2 = E_21*f1 + E_22*f2, with no |z|^{-1/2} wake term in either (§0). By the R1–R3 counts with kernel O(|z|^{-1}) plus the odd wake remainder, u2 <= C (1+r)^{-1} log(2+r) in the wake. So any e < 1/2 is attained. [P-count]
- The loop closes: Y' -> X' (with u1 weight 1/2, u2 weight 1/2+e, omega weight 1) -> Y' under the bilinear map, and all bilinear constants are 1.

**Admissible set (answer to the exponent question):**
- 0 < e < 1/2, 0 <= b < 1/2, 0 <= b2, g = min(d, d') <= 1/2, b+g >= d, b2+g >= d'.
- Example: e = 1/4, d = d' = g = 1/4, b = b2 = 0. Every count has strict margin except the u-wake count, which is exactly X^{-1/2} with no log. That count is the only borderline one, and it is borderline in the harmless (bounded-constant) sense.
- **d > 1/2 is NOT needed and does not help.**

## 4. Verified vs estimated
- [P] §1 circle integral; §2 the counterexample to the stated triple (modulo the cited leading asymptotics of E_11, which is classical); the corrected diagnosis (the log comes from the r-exponent of F2, not from d).
- [P-count] §3 region-by-region exponent counts for UA2'. They are rigorous as upper-bound integrals given pointwise kernel bounds of the form |E| <~ (|z|(1+s))^{-1/2}, |E_12|,|E_21|,|E_22| <~ |z|^{-1}(1+log), |grad Phi| <~ |z|^{-1}e^{-s/4}. Those kernel bounds are cited (Guillod–Wittwer; k0f C_b = 2.781 for grad Phi) and were NOT re-derived for the E components.
- [E] The |z2|-odd cancellation for ∂2Phi*F2 at wake points that are off the axis but have s = O(1). It is bounded by the same count with an extra |z2|/|z| factor, but that was not written out.
- NOT DONE: explicit constant M. It is a sum of about 8 elementary integrals and would need interval bounds; there are no structural obstacles. Also not done: the exterior (r>R, boundary/DtN) transfer, and the k>=1 cross terms in the pair.

## 5. Consequences for the ledger
- The K2/UA2 row: the stated triple is REFUTED in 2D (§2). The repaired pair UA2' (with split u2 and F2 weights, e > 0) passes all exponent checks. The J2 fallback is not triggered by this lemma.
- The k0x_FIX §86 "borderline (A,B)=(1,1)" regress and the k0ls table's F2 row (total exponent 2, but only 3/2 in r) should be re-read against §3: what matters is the r-exponent of F2 inside the wake strip, which must be > 3/2.
