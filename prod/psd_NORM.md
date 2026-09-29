# psd_NORM — explicit Psi_D and a rigorous bound on ||Psi_D||_X (item "psiD-norm", prefix psd)

Mathematics only. The only computation was a check of a few seconds, evaluating closed-form Bessel expressions on a grid as a sanity comparison; nothing was proposed to MORNING_RUNS. Labels: [P] proved here; [N] sup of an explicit 1-D elementary function, evaluated on a fine grid; [E] estimate.
Units B: radius 1, U = e1, nu = 0.04, k = 1/(2nu) = 12.5, W = sqrt(1+r) sqrt(1+s), s = r - x1 >= 0. D = {1 < r < R}, R = 100.

## 1. Psi_D (the k = 0 drag column)
Psi_D is the drag Oseenlet per unit force (Lamb form, identical to oseenlet.py), restricted to D:
  B = k/pi = 3.9789,  chi = B e^{kx} K0(kr),  phi = (B/2k) log r,
  u = grad phi + (1/2k) grad chi - chi e1 = r_hat/(2 pi r) - (B/2) e^{kx} (K0(kr) e1 + K1(kr) r_hat),
  omega = d_y chi = -B k e^{kx} K1(kr) y/r,
  psi = (B/2k) theta + (B/2) int_{-inf}^x e^{ks'} K1(k rho) y/rho ds'   (grad psi = u^perp is single-valued).
Wake momentum deficit: int chi dy = pi B/k = 1 (unit drag).
Matching at r = R: Psi_D solves the steady Oseen system exactly in r > 1. So the Oseen DtN rows at r = R are exact on it by construction (the "D-column fix", ROUTE_B_CRUSH §2): Psi_D|_D plus its exterior continuation is an exact exterior Oseen field. The truncation to D adds no DtN residual. The X-norm uses only grad psi, omega and grad omega, so the theta branch and the additive constant in psi do not enter.

## 2. Bessel envelopes [P]
Watson's remainder rule (real z > 0; for these nu the terms alternate from the first correction on, and the remainder has the sign of the first neglected term). With S(z) = sqrt(pi/(2z)):
  e^z K1(z) <= S (1 + 3/(8z)),   e^z K0(z) <= S,   e^z K0(z) >= S (1 - 1/(8z)),
  hence e^z (K1 - K0)(z) <= S/(2z).
On D we have z = kr >= 12.5, so c1 := 1 + 3/(8z) <= 1.03. Check: kve(1,12.5)·S^{-1} = 1.0293.
Geometry: y^2 = s(2r - s) <= 2rs, and e^{kx} = e^{kr} e^{-ks}.

## 3. The three components of n_0 (k = 0: a_0 = 1)
(a) Velocity [P]. |u| <= 1/(2 pi r) + (B/2) S(kr) e^{-ks}(2 + 0.03) = 1/(2 pi r) + 1.432 r^{-1/2} e^{-ks}.
  Then W|u| <= sqrt((1+r)(1+2r))/(2 pi r) + 1.432 sqrt((1+r)/r) sqrt(1+s) e^{-ks} <= 0.390 + 2.025 = **2.42**.
  (Both terms peak at r = 1; the far-wake limit is 1.432, about 1/sqrt(4 pi nu) = 1.41.)
(b) Vorticity [P]. |omega| <= 1.03 (k^{3/2}/sqrt(pi)) sqrt(2) sqrt(s) e^{-ks}/r, and sqrt(1+s) <= e^{s/2}, so
  Multiply by W = sqrt(1+r) sqrt(1+s) and use sqrt(1+r)/r <= sqrt(2):
  W|omega| <= 1.03·(k^{3/2}/sqrt pi)·sqrt(2)·sqrt(s) e^{-(k-1/2)s} = 36.32 sqrt(s) e^{-(k-1/2)s} <= 36.32 (2e(k-1/2))^{-1/2} = 36.32·0.1238 = **4.50**.
(c) Vorticity gradient [P]. Write omega = -Bk e^{kx} y g(r), g = K1(kr)/r, g' = -kK0/r - 2K1/r^2. The key step: substitute x/r = 1 - s/r in d_x omega, which exposes the K1 - K0 cancellation:
  k g + x g'/r = (k/r)(K1 - K0) + (s/r)(kK0/r + 2K1/r^2) - 2K1/r^2,
  e^{kx}|k g + x g'/r| <= S e^{-ks} r^{-2} (2.56 + 14.56 s),
  e^{kx}|g + y^2 g'/r| <= S e^{-ks} r^{-1} (1.03 + 29.12 s).
  With Bk S(kr) = 17.63 r^{-1/2}, |y| <= sqrt(2rs), W^2 <= (1+r)(1+s), (1+r) r^{-3/2} <= 2 and (1+r) r^{-2} <= 2:
  W^2|grad omega| <= 35.26 · h(s),  h(s) = (1+s) e^{-ks} [1.03 + 29.12 s + 3.62 sqrt(s) + 20.59 s^{3/2}].
  Taking the sup of each term separately with (1+s) <= e^s: h <= 1.03 + 0.932 + 0.446 + 0.216 = 2.624, so **W^2|grad omega| <= 92.5 [P]**.
  The joint sup of h is 1.988 at s = 0.0566 [N], giving **<= 70.1**.
  Without the cancellation, the plain triangle inequality gives 242. That value is also valid but loose.

## 4. Result
  **||Psi_D||_X = n_0(Psi_D) = max(W|u|, W|omega|, W^2|grad omega|) <= 92.5 [P]  (70.1 [N])**, per unit drag, uniformly in R.
  The bound holds for every R >= 1, because all envelopes are R-independent. The weight rho^0(1+0) = 1. Any |D| entry of the column is 1 and sits outside n_0.
Sanity comparison [E], sampled on a 1500 x 4001 polar grid of the exact Bessel formulas:
  sup W|u| = 1.79, sup W|omega| = 4.45, sup W^2|grad omega| = 36.3, all at r = 1 (at the rear point for u and grad omega).
  So the bounds 2.42 / 4.50 / 92.5 are 1.35x / 1.01x / 2.5x above the sampled values.
  Values at r = R: 1.40 / 0.31 / 1.78. The column's norm is set entirely at the body. The far wake is O(1).
The sampled value of W^2|grad omega| at r = 1, s = 0 is exactly the analytic term 17.63·2·c1 = 36.3. Only the s-dependent terms of h are slack.

## 5. Caveats / what remains
- The norm is dominated by sup W^2|grad omega| near r = 1, where the Oseenlet is a fictitious singular extension, not the physical flow. A cutoff version (Psi_D times chi(r >= r_c), with the defect put into the RHS) would reduce the column to about the r_c values. That is a design option and was not done here.
- Tightening 92.5 toward 36 needs an s-dependent joint bound of h, which is elementary: the 70.1 [N] is a sup over one variable.
- The claim in lipx_Z2 §1 that "W^2|grad omega_0| ~ x^{-1/2}" does not hold for the Oseenlet itself. Along the wake the sampled W^2|grad omega| tends to about 1.8 (it stays bounded but does not decay). Membership in X still holds.
- Not addressed: how Psi_D enters ||A|| (the bordered D column), and the discrete (FD or spectral) representation of Psi_D. Its interpolation error near r = 1 is where the norm lives.
MORNING_RUNS: no entry. The gap is closed analytically.
