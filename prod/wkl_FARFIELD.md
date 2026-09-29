# wkl_FARFIELD — Route B exterior linearised about U_app = e1 + w_wake

Labels: [P] proved here (given the cited inputs), [C] cited or classical, [E] estimate or asymptotic that is not an enclosure, [open].
Units: D = 2, U_inf = 1, Re = 50, so nu = 0.04. F = C_d D/2 ~ 1.4 [E]. Weight W = sqrt((1+r)(1+s)), s = r - x1 (exk section 1).
Inputs: cuom_CONST section 1 (C_U = 1.975, C_om = 4.234, ||Delta_R|| ~ 0.62 at R = 100), and exk section 4 (the divergence-form tail bound).

## 0. Summary
1. **[P] Structural bound.** Linearise the exterior r > R about U_app = e1 + w_app instead of e1. Then the tail operator is
   Delta_R' v = div( 1_{r>R} ( (U - U_app) zeta + v (omega_U - omega_app) ) ), and
   **||Delta_R'||_{X_k->Y} <= sup_{r>R} ( |U - U_app| + W |omega_U - omega_app| ) =: delta'(R)** for k >= 1.
   The proof is the same line as exk section 4, with w replaced by w - w_app.
   For **k = 0** the bound is sup_{r>R} W(|U-U_app| + |omega_U-omega_app|). The non-decaying exk obstruction W|w| ~ C_U becomes W|w - w_app|, and this now decays (section 2).
2. **[E] Size.** With the next-order wake (the x^-1 deficit term), delta'(R) ~ kappa2 d(R) (C_U + C_om)(1+R)^{-1/2}, where d(R) = F/sqrt(4 pi nu R) = 0.197 at R = 100 and kappa2 = O(1) is not computed. So delta'(100) ~ 0.12 kappa2 (it was 0.62), and **eta_k' = b_k delta' ~ 0.12 kappa2 b_k ~ 4-12 kappa2 for b_k = 30-100. At R = 100 this still does not close.** The rate is now R^-1 rather than R^-1/2, so eta' < 1 needs R ~ 12 kappa2 b_k, i.e. **R ~ 400-1200** (it was ~4e5).
3. **[P] Caveat, and the real cost.** The wake drift is moved into the "exact" exterior operator T_R'. If T_R' is then inverted as a perturbation of the e1 operator T_R, the perturbation has norm sup(|w_app| + W|omega_app|) = 0.62 again. That is circular. **The reformulation only helps if T_R' (Oseen plus wake drift) is inverted or DtN'd directly with its own certified bound.** This is the new open item (section 4).
4. **[E] The unsteady wake must be in U_app.** The k >= 1 vortex-street harmonics decay only like exp(-nu k^2 Omega^2 x), with length 171/k^2 (cuom). At x = 100 the k = 1 factor is e^{-0.58} = 0.56. A steady-only U_app leaves an O(1)-relative k = 1 remainder, and delta' falls back to ~0.3-0.6. So U_app must include the linear Oseen harmonic wake modes w_app,k (section 1).
5. **[P] Parameter mismatch.** If U_app uses F_app while the orbit has drag F, the remainder contains (F - F_app)/F times the leading wake, of size |dF/F| * 0.62. This needs |dF/F| << 0.12 kappa2/0.62 ~ 0.2 kappa2, i.e. a few percent to be harmless. The clean fix is to make F (and the harmonic amplitudes A_k) unknowns of the Newton system, bordered like D, Om, Re, with F tied to the momentum flux through r = R.

## 1. The approximate far field [C/E]
Steady part (classical Oseen far wake plus potential part):
 w_app,0 = -e1 (F/sqrt(4 pi nu x)) exp(-y^2/(4 nu x)) 1_{x>0}-smoothed + (F/2pi) x/|x|^2   (source potential that carries the wake's mass deficit),
 omega_app,0 = d_y w1 = (F y/(2 nu x sqrt(4 pi nu x))) exp(-y^2/(4 nu x)).
Harmonics k >= 1 (linear Oseen, advected at speed 1):
 w_app,k ~ A_k e^{ik Omega (t - x)} e^{-nu k^2 Omega^2 x} G_k(y; x), where G_k is the heat-kernel profile of the street (its odd/even parity alternates with k). A_k is fitted to the orbit at r = R, or taken as Newton unknowns.
U_app is divergence-free by construction if it is written through a streamfunction psi_app; use psi_app, not the velocity formula, in the code.

## 2. Remainder size [E]
Boundary-layer expansion of the steady wake, with eta = y/sqrt(4 nu x) and a = F/sqrt(4 pi nu):
 u1 = 1 - a x^{-1/2} f1(eta) - a^2 x^{-1} f2(eta) + O(x^{-3/2} log x),   f1 = e^{-eta^2}.
- The x^-1 term: nonlinear terms u u_x + v u_y are O(a^2 x^-2), the same order as (d_x - nu d_yy)(x^-1 f2). So f2 is an O(1) Gaussian-type profile. Momentum conservation fixes int f2 through int f1^2, and there is no resonance for the symmetric wake. kappa2 := sup|f2|/sup|f1| = O(1) [E, not computed].
- Deficit: |U - U_app| <= kappa2 a^2/x + O(|x|^-1) (potential correction) + the harmonic mismatch. At x = 100: kappa2 * 0.039.
- Vorticity: W|omega - omega_app| ~ sqrt(x) * a^2 x^-1 (nu x)^{-1/2} kappa2' = kappa2' a^2/(sqrt(nu) x). The ratio to the leading W|omega_app| = C_om x^{-1/2} is O(d(x)). At x = 100 it is ~0.42 * 0.197 * kappa2' ~ 0.083 kappa2'.
- Hence delta'(100) ~ 0.04 kappa2 + 0.083 kappa2' ~ 0.12 kappa2 (the summary figure), and delta'(R) proportional to R^-1.
- k = 0 pair: W|U - U_app| ~ sqrt(x) a^2/x = a^2 x^{-1/2}, which is 0.39 kappa2 at R = 100 and decays like R^-1/2. The exk section 4 k = 0 obstruction (R-independent C_U) is removed in rate, but not in size at R = 100.
Rigour: the f2 profile and kappa2 are formal asymptotics [E]. An enclosure needs a weighted a-posteriori bound of U - U_app, i.e. a supersolution argument. cuom section 4 [P] shows positive barriers cannot give W^-2 for omega, so this again needs the sign cancellation (int omega dy = 0), which the remainder inherits because omega_app is odd. [open]

## 3. Extra terms in the exterior operator [P algebra, E size]
L'_k zeta = ik Omega zeta + (e1 + w_app).grad zeta + v.grad omega_app - nu Delta zeta. The extra terms relative to Oseen-e1 are
 (i) w_app.grad zeta (wake drift), and (ii) v.grad omega_app (base vorticity advected by the perturbation velocity; nonlocal through v = BS(zeta)).
Relative to the Oseen symbol m = ik Omega + i xi1 + nu|xi|^2:
 - (i) is a drift change of relative size |w_app| <= d(x) = 0.197 at x = 100, and it decays like x^-1/2. Pointwise it is small: the effective drift 1 + w1 >= 0.8 keeps the symbol elliptic-parabolic with the same sign structure. **It is a small relative perturbation of m in the symbol sense (<= 20% at R = 100).**
 - (ii) has symbol size |grad omega_app| / |xi| relative to |m|. In the wake |grad omega_app| ~ a/(nu x^{3/2}) * O(1), and at low frequency |m| ~ |xi1| does not dominate it. In the operator norm used in the proof it is exactly the W|omega_app| piece, ~0.42. **It is not small**, and it is the dominant piece.
 So: (i) is perturbative, (ii) is not. The exterior inverse must keep (ii) exactly (for example with a similarity-variable wake operator, where the linearised far wake is an Ornstein-Uhlenbeck operator in eta plus an explicit Gaussian potential, whose spectrum is Hermite-explicit). [open, but it is a well-posed 1-D certified problem]

## 4. What remains
1. [open] A certified inverse or DtN for T_R' = Oseen + wake drift on r > R (section 3 (ii)). Without it, point 1 is circular.
2. [E -> needs P] kappa2 (the second-order wake profile). It is a 1-D ODE, but it only changes the numbers, not the verdict at R = 100.
3. [open] Rigorous (non-asymptotic) enclosure of U - U_app in the W norms (section 2, Rigour).
4. Verdict: at R = 100, eta_k' ~ 4-12 kappa2. **The wake linearisation gains a factor ~5 and a better rate (R^-1), but it does not close Route B's exterior at R = 100.** It would plausibly close at R ~ 400-1200 with b_k <= 100, if item 1 is solved.
No MORNING_RUNS entry: no small computation is certain to close a named gap.
