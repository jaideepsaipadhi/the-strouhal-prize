# cuom_CONST — wake-decay constants C_U, C_om, d_R, Delta_H1 (item wake-decay-constants)

Code units (B): radius 1, nu = 0.04, lambda = 1/(2nu) = 12.5, Omega = 0.38249, R = 100. W = sqrt(1+r) sqrt(1+s), s = r - x1.
Labels: [P] proved here (or from a cited classical fact, marked C); [E] estimate; [open] gap. Only a few seconds of scalar evaluation were done. No MORNING_RUNS entry was added (see section 6).

## 0. Headline
1. **[E] Sharp far-wake constants.** C_U ~ F/sqrt(4 pi nu) = 1.97 and C_om ~ F e^{-1/2}/(nu sqrt(8 pi)) = 4.23, with F = C_d D/2 ~ 1.4. So **||Delta_R|| <= (C_U+C_om)(1+R)^{-1/2} ~ 0.62 at R = 100.** The dominant piece is W|omega_U| ~ 0.42 in the wake, which cross-checks ASM_BOUT's "W|omega_0| ~ 4.2/sqrt(x1)". The deficit |w| is 0.20.
2. **Consequence.** eta_k(R) = b_k ||Delta_R|| ~ 0.6 b_k. With b_k ~ 30-100, this is about 20-60, far from < 1. Reaching ||Delta_R|| ~ 1e-2 would need R ~ 4e5. **So the D3 small-tail route about e1 cannot close at any practical R, even with perfect constants.** The obstruction is the physical wake (deficit and vorticity at W-critical scaling), not a lack of constants. This matches ASM_BOUT ("Neumann about e1 fails for every rho"). The far field must be linearised about e1 + (wake deficit), not about e1.
3. **[P] What can be proved from trace data** (sections 2-3): explicit Green-representation bounds for the *linear frozen-e1 Oseen* exterior field, in terms of the two trace norms T0 and T1. Also a proof that the Bessel-mode (DtN) trace route is conditioned like e^{2 lambda R} = e^{2500}, so it must not be used for bounds.
4. **[P] negative result.** No positive (maximum-principle) barrier gives |omega| <= C W^{-2}, or even C W^{-1}, in the wake for the true NS drift (section 4). Any W^{-2} bound for omega needs the sign cancellation (int omega dy = 0), so it cannot come from a comparison argument.
5. **[P] Explicit d_R and Delta_H1, and [E] optimal eta** (section 5). d_R ~ 0.20. With the nu-loss charged to Y0, eta* ~ 0.19, and k0 shifts by ~6.5 harmonics, not the referee's 1.5-2.

## 1. Far-wake asymptotics [E] (classical Oseen wake; not an enclosure)
Momentum deficit: w1 ~ -F (4 pi nu x)^{-1/2} exp(-y^2/(4 nu x)), with F = C_d D/2 = C_d (D = 2), C_d(Re=50) ~ 1.4. Also y^2/(4 nu x) ~ s/(2nu).
- d(x) := max|w1| = F/sqrt(4 pi nu x) = **0.197 at x = 100**.
- W|w1| = sqrt((1+r)(1+s)) d e^{-s/2nu}, which is maximal at s = 0 because 1/(2nu) > 1/2. So **C_U = F/sqrt(4 pi nu) = 1.975** (wake part). The potential (source/dipole) part gives W|w_pot| <= sqrt2 F/(2 pi) ~ 0.31 upstream, which is below C_U. The time harmonics k >= 1 carry an extra factor exp(-nu k^2 Omega^2 x) (length 171/k^2) and add an [E] O(0.05) at x = 100. This is unquantified.
- omega = d_y w1: max_y |omega| = F e^{-1/2}/(nu x sqrt(8 pi)), at y = sqrt(2 nu x) (so s ~ nu). Hence W|omega| ~ F e^{-1/2}/(nu sqrt(8 pi x)) and **C_om = 4.234**. W|omega| = 0.42 at x = 100.
- **sup_{r>R}(|w| + W|omega_U|) ~ 0.197 + 0.42 ~ 0.62** at R = 100. This matches (C_U+C_om)/sqrt(101) = 0.618.

## 2. Linear exterior representation from trace data [P for the frozen-e1 steady/time-harmonic Oseen model]
Fundamental solution of L = -nu Delta + d1: E(z) = (2 pi nu)^{-1} e^{lambda z1} K0(lambda|z|). Check: with the conjugation e^{lambda z1} f, and since 2 nu lambda = 1, L becomes nu(-Delta + lambda^2) f. For harmonic k, L_k = L + ik Omega and E_k = (2 pi nu)^{-1} e^{lambda z1} K0(mu_k|z|) with mu_k^2 = lambda^2 + ik Omega/nu. Also |K0(mu z)| <= K0(Re mu |z|) (C: integral representation), and Re mu_k >= lambda. So every bound below for k = 0 also holds for k >= 1.
Green identity on r > R, for omega solving L_k omega = 0 and decaying:
  omega(x) = oint_{r=R} [ nu E d_n omega - nu omega d_n E - (e1.n) E omega ] ds_y,
so |omega(x)| <= oint ( nu|E||d_n omega| + nu|grad E||omega| + |E||omega| ).
Kernel bounds, with t = lambda|z| and s = s(z):
- (C) sqrt(t) e^t K0(t) increases to sqrt(pi/2). So nu|E| <= (2 pi)^{-1} sqrt(pi/(2 lambda |z|)) e^{-lambda s}.
- (C, and checked on t in (0, 5000)) K1/K0 <= 1 + 1/(2t). grad(e^{lambda z1}K0) = lambda e^{lambda z1}(K0 e1 - K1 z/|z|), which gives |.| <= lambda e^{lambda z1}K0 [1/(2t) + sqrt(2 q s/|z|)] with q = K1/K0.
- W submultiplicative (exk section 1): W(x) <= W(y) W(x-y).
**Proposition G [P].** For dist(x, {r=R}) >= rho = 1:
  W(x)|omega(x)| <= A_E T1 + (A_grad + A_E/nu) T0,   with T0 = oint_{r=R} W|omega| ds, T1 = oint_{r=R} W|d_r omega| ds,
  A_E = sup_{|z|>=1} nu W|E| <= (2pi)^{-1} sqrt(pi/(2 lambda)) sqrt2 = **0.0798**, A_E/nu = **1.995**,
  A_grad = sup_{|z|>=1} nu W|grad E| <= (lambda/2pi) sqrt(pi/2lambda) sqrt2 [1/(2 lambda) + sqrt(2 q(lambda)) max_s sqrt(s(1+s)) e^{-lambda s}] = **0.218**.
Velocity (Lamb/Oseen decomposition, C): w = grad(phi) + (2 lambda)^{-1} grad(chi) - chi e1, with Delta phi = 0 and (Delta - 2 lambda d1) chi = 0. The same Green bound applied to chi, together with the harmonic trace sum |grad phi(r,.)| <= sum_n |phi_hat_n| |n| R^{|n|} r^{-|n|-1} + |Q|/(2 pi r) + |Gamma|/(2 pi r), gives
  sup_{r>=R+1} |w| <= H + (1 + A_grad/(2 lambda A_E)) (A_E T1^chi + (A_grad + A_E/nu) T0^chi) / sqrt(1+R),   H := (1/R)(sum_n |n||phi_hat_n| + (|Q|+|Gamma|)/2pi).
**[E] Pessimism.** The convective term |E||omega|/nu dominates and throws away the cancellation int omega dy = 0. With the section 1 trace (T0 ~ W(R) * 2 d ~ 4) we get W|omega| <= ~8, against the true 0.42. That is a factor of about 20. This does not change conclusion 0.2: even the sharp value fails.

## 3. Why the Bessel-mode (DtN) sums must not be used for bounds [P]
Write omega = e^{lambda x1} sum_n a_n K_n(mu r) e^{in theta}. The coefficients are the Fourier coefficients of e^{-lambda R cos theta} omega(R, .). Taking g = e^{lambda s}omega|_{r=R}, and using (C) that sqrt(t)e^t K_n(t) is nonincreasing for n >= 1/2 (c0 = 1.0001 for n = 0), gives the clean bound
  |omega(r,theta)| <= c0 sqrt(R/r) e^{-lambda s} sum_n |g_hat_n|.
But g carries the weight e^{lambda s} <= e^{2 lambda R} = e^{2500} upstream. Any trace error delta (FD, truncation, or interval width) off the wake enters as delta e^{2500}. This is the R = 100 version of exk's e^{25} finding. **The Green form (section 2) propagates upstream errors with weight e^{-lambda s(x-y)} <= 1 and is the only usable form.**

## 4. The true NS exterior: no comparison bound at W-rate [P, negative]
Vorticity satisfies d_t omega + (e1+w).grad omega = nu Delta omega exactly (no linearisation). Take the barrier B = r^{-a} e^{-kappa s}, with c = 1 - cos theta. A computation (sympy) gives
  (d1 B - nu Delta B)/B = kappa c(1 - 2 kappa nu) + [kappa nu - a(1-c) - 2 a kappa nu c]/r - a^2 nu/r^2.
On the wake axis (c = 0) the supersolution condition needs a < kappa nu. Off the axis it needs kappa < lambda. Together these force a < 1/2. With the deficit (|w1| <= eps1 < tau := 1 - 2 kappa nu) and |w2| <= eps2 ~ C r^{-1/2}, a supersolution exists for a < (1-tau)/(2(1+eps1)) (about 0.31 for eps1 = 0.2). This gives |omega| <= A r^{-a} e^{-kappa s} with a < 1/2. Then W|omega| grows like r^{1/2-a}, so sup_{r>R} is infinite. Positive solutions of the wake equation have x^{-1/2} amplitude (int phi dy is conserved), so **no positive barrier reaches W^{-1}, let alone W^{-2}. A rigorous C_om must use the antisymmetry of omega.** The nonlinear volume term int grad E (w omega) cannot be absorbed in the W^2 weights either: int |grad E| W^2 dz diverges for k = 0. So Proposition G is [P] only for the frozen-e1 linear model. For the orbit it is [open].

## 5. d_R and Delta_H1 [P formulas], eta optimisation [E]
From dtn-accretivity-H1 (NIGHT_LOG): B(v) >= (1-eta) nu ||grad v||^2 - Delta_H1 ||v||^2, with
  **Delta_H1(eta) = d_R/2 + d_R^2/(4 eta nu)**,   **d_R := sup_{t, theta} ( -(U - e1).e_r )_+ at r = R**.
d_R is a pure trace quantity. In the NK ball ||U - U_app||_X <= r*, with the W-weight (W >= sqrt(1+R) on r = R), this gives [P]:
  **d_R <= d_R^app + r*/sqrt(1+R)**,   d_R^app = max over the r = R grid of (-(w_app . e_r))_+, which interval evaluation of the finite orbit data can enclose (grid-to-continuum needs a trace-Lipschitz term ||d_theta w_app|| * dtheta/2).
[E] d_R^app ~ F/sqrt(4 pi nu R) = 0.197 at R = 100, since the wake axis has e_r = e1. The worker's 0.05 is too optimistic (referee confirmed).
Delta_H1 at eta = 1/2: 0.600 (d = 0.2) and 0.175 (d = 0.1).
**eta optimisation [E, model].** If the viscosity loss nu -> (1-eta) nu enters Y0 = G0 + U0 sqrt(G0/nu) (U0 = 1.18, G0 = 2.62), the k0 condition cost is
  f(eta) = U0 sqrt(G0/((1-eta) nu)) + d/2 + d^2/(4 eta nu).
The stationarity condition is (U0 sqrt(G0/nu)/2)(1-eta)^{-3/2} = d^2/(4 nu eta^2), which gives eta* ~ d/sqrt(2 nu U0 sqrt(G0/nu)) for small d.
| d_R | eta* | total shift | Delta_H1(eta*) | k0 shift = shift/Omega |
|---|---|---|---|---|
| 0.05 | 0.055 | 0.58 | 0.31 | 1.5 |
| 0.10 | 0.105 | 1.19 | 0.64 | 3.1 |
| 0.20 | 0.195 | 2.48 | 1.39 | **6.5** |
| 0.30 | 0.271 | 3.86 | 2.23 | 10.1 |
If instead the nu-loss is free (it hits only terms with slack), take eta -> 1. Then Delta_H1 -> d/2 + d^2/(4 nu) = 0.35 (d = 0.2), and the k0 shift is ~0.9. The referee's 1.5-2 lies between these two extremes. Which regime applies depends on where the tail lemma spends nu. **[open]:** the tail-lemma author must state this.

## 6. Why no MORNING_RUNS entry
A certified trace evaluation (T0, T1, d_R^app on the r = R circle) is cheap. But by section 0.2 it cannot close the D3 tail: the sharp value 0.62 already fails eta < 1. By the standing rule it is therefore not proposed. The d_R^app enclosure is worth proposing only once an orbit at Re = 50 with the Lambda-fix exists (the current .npy predates it).

## Remains open
- Rebase the far field on e1 + deficit (ASM_BOUT F1 parametrix), because D3 about e1 is structurally dead at R = 100.
- A rigorous W^{-2} omega bound that uses the antisymmetry (for example, bound the stream-like primitive int^y omega = -(u1 - 1) + ..., which is sign-definite, by a barrier, then differentiate using interior parabolic estimates).
- Proposition G has 1/sqrt|z| edge singularities for 0 < dist < 1: cover them by extending the certified FD region to R+1.
- The k >= 1 vortex-street contribution to C_U is unquantified.
- The nu-bookkeeping in the tail lemma, which fixes the eta regime.
