# frb_BUDGET — far-field R budget for k0x Theorem 1 (item "far-field-R-budget", prefix frb)

Legend: [P] proved here (algebra/analysis), [C] proved modulo a cited standard fact, [E] estimate/heuristic, [open].
Pure mathematics plus arithmetic. The only computation was a few seconds of formula evaluation and reading the existing orbit file. No MORNING_RUNS entry is proposed (reason in section 7).
Units: cylinder radius 1 (D=2), U_inf=1, nu=0.04 (Re=50 on the diameter). Orbit file: Omega = 0.38249.

## 1. Strouhal frequency and the Oseen time-periodic decay rate c_k [P as algebra, C as model]
- St = f D/U = Omega D/(2 pi) = Omega/pi. From the orbit, St = 0.1218, so Omega = 0.3825.
- Linearised about e1, the k-th harmonic of the vorticity solves ik Omega w + d1 w = nu Lap w.
  - Take the x2-uniform mode e^{lambda x1}, which is the slowest decaying one: nu lambda^2 - lambda - ik Omega = 0.
  - The downstream root is lambda = (1 - sqrt(1 + 4 i nu k Omega))/(2 nu).
  - Therefore **c_k = -Re lambda = ( sqrt((|1+4i nu k Omega| + 1)/2) - 1 )/(2 nu) = nu k^2 Omega^2 (1 + O((nu k Omega)^2))** [P].
  - Any transverse wavenumber alpha only increases the decay rate [P, since Re lambda is monotone in alpha^2].
- WKB check: set w = e^{-ik Omega x1} phi. Then phi_x = nu phi_yy - nu k^2 Omega^2 phi + O(nu phi_xx). The street therefore spreads like a heat kernel in x2 and is damped by e^{-c_k x1} [P to leading order].
- Numbers: c_1 = 0.005845, c_2 = 0.02330, c_3 = 0.05212. The e-folding length of k=1 is **171 radii**.

## 2. C_2 from the Oseen far field [C leading order, E constants]
Leading Oseen asymptotics with drag F (force/density) = C_d·D/2·U^2, where F ~ 1.4 (C_d ~ 1.4 assumed, as in NIGHT_LOG):
- The wake defect is w1 = -F g, where g = (4 pi nu x1)^{-1/2} exp(-x2^2/(4 nu x1)) and g_x = nu g_yy.
- Continuity gives d2 w2 = F nu g_yy. Hence w2_wake = F nu g_y = -(F x2/(2 x1)) g [P].
  - The maximum over x2 is at x2^2 = 2 nu x1, giving |w2_wake| <= F e^{-1/2}/(2 sqrt(2 pi) x1) [P].
- The compensating source is F/(2 pi) x/|x|^2, which gives |w2_pot| <= F/(2 pi r).
- In the wake r ~ x1, so **C_2 = F[1/(2pi) + e^{-1/2}/(2 sqrt(2pi))] = 0.223 + 0.169 = 0.392** [E: leading order only, and (1+r)/r ~ 1 for r >= R].
- Side remark [E]: the source also adds F W/(2 pi r) <= 0.32 to W|w1| off the wake. A conservative C_U would be about 2.29 instead of 1.975. It is not used below; it would raise R_0 by about 7%.

## 3. eta_0 budget (k0x Theorem 1) [P given H1–H4 and the constants]
- C_Sigma = C_U + C_2 + 2 C_om + max_j(tau_j + sigma_j) = 1.975 + 0.392 + 8.468 + T = **10.835 + T**.
- eta_0 < 1 iff 1+R > b_0^2 C_Sigma^2. With T -> 0 this gives **R_0 = 117.4 b_0^2 - 1**, i.e. R_0 = 116.4 for b_0 = 1 and 469 for b_0 = 2.
- For b_0 = 5 the condition is 1 + R > (5 C_Sigma)^2 = 2935 (R_0 = 2934). This matches the arithmetic in the table of section 5.
- This refines the referee's "R >~ 108 b_0^2" by adding C_2.

## 4. tau_1(R) and sigma_1(R): upper bounds

### 4a. Structure [C / E]
- **Vortical (wake) part.** Omega_1 carries a heat-spreading envelope x^{-1/2} e^{-c_1 x}.
- U_1 is the Biot–Savart field of a transversely thin, x-periodic sheet of wavelength 2pi/Omega. Its amplitude ~ (int Omega_1 dx2) e^{-Omega|x2|} does not carry the x^{-1/2} factor.
- So W|U_1| and W^2|Omega_1| both behave like A sqrt(x1) e^{-c_1 x1} in the wake:
  **tau_1(R) + sigma_1(R) <= T_* sqrt(R/x_*) e^{-c_1 (R - x_*)}** for R >= 1/(2c_1) = 86 [E]. The sup over r > R is monotone only past 86.
- **Potential part** (new; not in k0x): the k=1 lift harmonic F_1 drives the purely periodic Oseen field. By Eiter–Kyed (time-periodic Oseen fundamental solution) the velocity of that field decays only algebraically, |U_1^pot| ~ |F_1|/(2 pi r^2) [C].
  - So tau_1 contains a term ~ sqrt(2)|F_1|/(2 pi R). With C_L' ~ 0.12, |F_1| ~ 0.06, this is ~1.4e-4 at R=100 [E]. It is negligible but not exponential.
  - sigma_1 is unaffected by this part, which carries no vorticity.

### 4b. Normalisation from the existing FD orbit (read-only) [E]
- At r = 33.4 the orbit gives sup W|U_1| ~ 0.83 and sup W^2|Omega_1| ~ 4.5, so T_* ~ 5.3 at x_* = 33 (s ~ 0 wake weight).
- Beyond r ~ 40 the FD k=1 field collapses: W^2|Omega_1| drops 4.5 -> 0.37 -> 0.019 at r = 33 -> 52 -> 69.
  - That is a decay rate of about 0.13 per radius, which is 20x c_1.
  - The log grid has about 4 points per street wavelength (2pi/Omega = 16.4) at r ~ 50.
  - **This decay is numerical dissipation, not physics.** The orbit file cannot be used to bound tau_1 or sigma_1 past r ~ 35.

### 4c. The frozen-e1 rate is not justified for R < ~700 [P as a rate comparison, E as a consequence]
- The mean-wake shear felt by the harmonic is |d2 w1| <= C_om W^{-2} ~ 4.23/x1.
- It exceeds the Oseen damping c_1 for x1 < C_om/c_1 = **724**.
- A Gronwall treatment of the u·grad(omega_U) and w·grad(omega_k) terms as perturbations of the e1-Oseen semigroup gives only |Omega_1(x)| <~ e^{-c_1(x-x0)}(x/x0)^{O(C_om)}. The exponential wins only for c_1 x >> 4.2 log x, i.e. x ~ 10^3–10^4.
- **So the e1-based c_k gives no usable bound for tau_1 or sigma_1 at any R where the FD box is practical.**

## 5. Joint budget: smallest R with eta_0 < 1 and eta_1 < 1 [arithmetic P; inputs E]
The condition is eta_1 = b_1[(C_U+C_om)(1+R)^{-1/2} + tau_1 + sigma_1] < 1, with C_U + C_om = 6.209. k=1 is the worst k >= 1, since c_k grows like k^2. b_0 = b_1 = b.

| model for T(R) = tau_1 + sigma_1 | b=1 | b=2 | b=5 |
|---|---|---|---|
| optimistic: T = e^{-c_1 R} | R* = 133 | 469 (eta_0 binds; eta_1 alone 321) | 2935 (eta_0 binds) |
| orbit-normalised: T = 5.3 sqrt(R/33) e^{-c_1(R-33)} | R* = 619 | 809 | 2935 (eta_1 alone 1260) |

- Even the optimistic case with b = 1 needs R >= 133. The realistic normalisation needs R >= 619 for b = 1.
- Those R values sit inside the zone R < 724 where section 4c says the e1 rate itself is not valid.
- Earlier NIGHT_LOG entries put the actual inverse norms at b ~ 10^2. At b = 100, R_0 ~ 1.2e6.
- **Verdict [E, robust]: in the e1-linearised far field, eta_0 < 1 and eta_1 < 1 cannot hold simultaneously at any practical R (≲ 10^3).** This negative result does not depend on the uncertain constants: b >= 1 forces R >= 117 from C_Sigma alone.

## 6. Linearising about e1 + wake: restated Theorem 1 [P given H1'–H4']
- Let T_R^w be the exact exterior operator for r > R, linearised about U_0 = e1 + w, with the k-harmonic operators
  ik Omega v + (e1+w)·grad v + u·grad omega_U - nu Lap v.
- The terms w zeta_k and u_k omega_U are then part of T_R^w and no longer appear in the tail Delta_R^w. Only the orbit couplings are left. The k0x section 3 and 4 rows give:

**Theorem 1' [P, same row counts as k0x].**
- ||Delta_R^w||_{X->Y_0} <= (1+R)^{-1/2} max_{j != 0}(tau_j(R) + sigma_j(R)).
- For k >= 1: ||Delta_R^w||_{X->Y_k} <= tau_k(R) + sigma_k(R) + (1+R)^{-1/2} max_{j != 0, k}(tau_j + sigma_j).
- Hence eta_0^w <= b_0^w (1+R)^{-1/2} T and eta_k^w <= b_k^w [tau_k + sigma_k + (1+R)^{-1/2} T].
- The constants C_U, C_2, C_om drop out entirely.

Here b_k^w = ||(T_R^w)^{-1}||_{Y_k -> X_k}. The linearisation moves the difficulty in two places:
1. **(H1') b_k^w finite [open].** This requires exterior linear theory about a non-constant flow that is **not** small in the weighted norm, since W|w| ~ C_U = O(1). Perturbation from Oseen fails for exactly the reason of section 3. What is needed is an exterior Oseen-about-wake inverse, i.e. a parabolic (Burgers-wake) model operator plus a remainder. ASM_BOUT F1 points to this.
2. **(H4') tau_k, sigma_k [open].** They now need the decay of the orbit harmonics linearised about e1 + w, which is the same operator. Section 4c shows the frozen-e1 rate c_k is invalid for x < 724. The correct rate is the spatial Floquet/WKB exponent of the Burgers-wake operator at frequency k Omega [open; for large x it tends to c_k·(1+O(C_U x^{-1/2})) [E]].
- Closure then needs b_1^w (tau_1 + sigma_1)(R) < 1 - O(R^{-1/2}). With the section-4b amplitude T ~ 5 at x ~ 33 and a rate near c_1, this still needs R of several hundred [E]. The wake linearisation removes the C_Sigma obstruction, but **not** the slow street decay. **The k=1 street, not the mean wake, is then the binding constraint.**

## 7. Why no MORNING_RUNS entry
- A cheap run could re-evaluate T_* on a better-resolved orbit. That would not close any gap: the bound needs (i) a proof of the decay rate about e1 + w and (ii) b^w, and both are [open] mathematics.
- Reading the existing file already showed that its far field is numerically damped (section 4b).

## 8. Status
| item | status |
|---|---|
| Omega = pi St = 0.3825; c_k closed form, c_k ~ nu k^2 Omega^2 (c_1 = 0.005845) | [P] |
| C_2 = 0.392 (Oseen leading order, F = 1.4) | [C/E] |
| R_0 = (b_0 C_Sigma)^2 - 1, C_Sigma = 10.835 + T, i.e. 116.4 b_0^2 at leading order | [P] given constants |
| tau_1 has an algebraic potential part ~ |F_1|/(2pi R) (Eiter–Kyed) | [C] (new) |
| tau_1 + sigma_1 ~ T_* sqrt(R/x_*) e^{-c_1(R-x_*)}, T_*(33) ~ 5.3 | [E] |
| FD orbit k=1 decay beyond r ~ 40 is numerical dissipation | [E] (20x c_1, ~4 pts/wavelength) |
| Wake shear 4.23/x > c_1 for x < 724: e1 rate invalid there | [P] comparison / [E] consequence |
| Joint R* = 133 (optimistic, b = 1) to 619 (orbit-normalised, b = 1); 2935 at b = 5 | [E] |
| Theorem 1' (linearise about e1 + w): C's drop out; eta^w depends only on b^w and tau, sigma | [P] given H1', H4' |
| b^w, decay rate about e1 + w | [open] |
