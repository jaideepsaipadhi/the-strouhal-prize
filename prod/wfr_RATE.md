# wfr_RATE: spatial Floquet/WKB rate of the k=1 harmonic about e1 + mean wake

Constants (frb_BUDGET / NIGHT_LOG): nu=0.04, Omega=0.3825, C_U=1.975, C_om=4.234, c_1=0.005845.
Mean wake model: U(x,y)=1-d(x) g(y/delta), d=C_U x^{-1/2}, delta=sqrt(4 nu x)=0.4 sqrt(x), g Gaussian.
Tags: [P] proved (given the stated model/constants), [E] estimate, [open].

## 1. Linearised k=1 problem
The harmonic zeta_1 e^{i Omega t} solves
  i Omega zeta + U d_x zeta + V d_y zeta + v.grad omega_U = nu Lap zeta,  v = K*zeta (Biot-Savart).
Split the right side into (a) passive transport by U (the terms with zeta) and (b) production v.grad omega_U (nonlocal, the only term that can lower the damping).

## 2. Passive part: the wake INCREASES damping [P for the frozen parallel model]
Frozen U=U(y) and zeta ~ exp(i alpha x + i l y): the spatial branch that decays downstream gives
  Im alpha = nu Omega^2 / U^3 + O(nu^2), so the local rate is c_1/U(y)^3 >= c_1 because 0<U<=1.
The phase gradient d_y(Omega x/U) = -Omega x U'/U^2 builds a transverse wavenumber l(x) ~ Omega x |U'|, which adds nu l^2 >= 0 to the damping.
So advection by the deficit on its own never reduces the rate below c_1. On the centreline (U_min = 1-C_U/sqrt x) the rate is c_1/U_min^3: 0.01131 at x=100, 0.00841 at x=300, 0.00709 at x=1000.

## 3. Production term (the 4.23/x shear)
(a) Worst-case energy/Gronwall bound [P, conditional]. In the velocity-energy form only sym grad U enters, and |sym grad U| <= |omega_U|/2 <= (C_om/2) W^{-2}. That gives
  |U_1|(x) <= |U_1|(x0) e^{-c_1(x-x0)} (x/x0)^{C_om/2},  where C_om/2 = 2.117 (half of frb's exponent).
This is rigorous only if the energy identity is available in the exterior weighted setting (wall and Biot-Savart issues, NIGHT_LOG line 82): [P given H] / [open] in general. It is numerically useless: with T(33)=5.3 the bound is 37 at R=100, a peak of 119 at R=300, and 25 at R=1000. The pointwise rate c_1 - 2.117/x only becomes positive at x > 362.
(b) Modal/WKB estimate [E]. The wake Reynolds number d*delta/nu = 0.4 C_U/nu = 19.75 is independent of x. The local wavenumber scaled by the width is alpha*delta = Omega*0.4 sqrt(x) = 0.153 sqrt(x): 1.53 at x=100, 2.65 at 300, 4.84 at 1000. For a weak Gaussian wake (deficit d<0.2, no backflow, Re_w~20), the sinuous and varicose spatial-instability bands lie at alpha*delta of order 1 or below. Past x ~ 50-100 the forcing frequency is therefore outside the unstable band, so the local modal production is <= 0 and
  c_1^w(x) >= c_1  (x >= ~100) [E],
  more precisely c_1^w(x) ~ c_1 * <U^{-3}>_mode + nu l(x)^2 > c_1 [E].
Frb's 4.23/x is an upper bound on |production|, not the actual modal rate: the modal production is a Rayleigh-quotient average of order d/delta times the growth coefficient, and that coefficient is <= 0 outside the band. The transient (Orr, non-normal) amplification is [open]. It is algebraic and bounded by the Gronwall factor in (a).

## 4. Bounds on tau_1(R)+sigma_1(R), R in [100,1000]
Taking the section-3b rate and frb's normalisation T(33)=5.3 (itself [E], from an under-resolved orbit):
  T(R) <= 5.3 sqrt(R/33) e^{-c_1(R-33)}  [E]
| R | [E] WKB | [P-cond] Gronwall |
|---|---|---|
|100|6.24|37.5|
|200|4.92|90.6|
|300|3.36|119|
|500|1.35|109|
|724|0.437|64.5|
|1000|0.102|25.5|
Using c_1/U_min^3 instead of c_1 only helps by a few percent (the region is thin). None of these rows is [P] without conditions.

## 5. Status
- [P] (frozen parallel model): passive wake transport gives rate >= c_1; the shear-induced l^2 term only adds damping.
- [P given the energy identity]: Gronwall exponent C_om/2 = 2.117 instead of C_om; still unusable for R <= 1000.
- [E]: the forcing frequency leaves the local wake instability band for x >~ 100 (alpha*delta >= 1.5, Re_w = 19.75), so c_1^w >= c_1 and T(R) ~ 0.44 at R=724 and 0.10 at R=1000.
- [open]: (i) a rigorous exterior inverse of Oseen-about-wake (H1'); (ii) a rigorous bound on the non-normal transient; (iii) certified neutral-curve data for the Gaussian wake at Re_w=19.75 (a small Orr-Sommerfeld eigenvalue check could certify 3b; not proposed, because the parallel-flow approximation error would remain uncontrolled, so it would not close the gap).
- Conclusion: the k=1 street decay does not rescue closure below R ~ 600-800 even under [E]. That is consistent with frb.
No MORNING_RUNS entry proposed.
