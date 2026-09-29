# wtrans_BOUND: how the k=1 wake amplitude carries from r0 to R (time-harmonic Oseen)

Item: wake-amp-transport (prefix wtrans). This is math only. The only computation was a few-second evaluation of closed formulas and scipy `kve` values, used to check the eta_n table. No .py file was written or modified, and no MORNING_RUNS entry is proposed.

Notation follows wamp_BOUND.md:
- nu = 0.04, lam = 1/(2nu) = 12.5, R = 100, Om = 0.38249.
- mu = mu_1 = sqrt(lam^2 + 2i lam Om) = 12.505845 + 0.382311 i, with |mu| = 12.51169.
- delta := delta_1 = Re mu - lam = 0.0058451.
- c = cos th.

The spatial k=1 wavelength on the axis is 2pi/Im mu = 16.435.

**Hypothesis (H0).** On r >= r0, the k=1 vorticity solves the homogeneous time-harmonic linearised Oseen equation, and it decays at infinity. This is the same exterior model as wrow/wamp. Nonlinear and base-flow-deviation sources in r0 < r < R are not in (H0). They add a Duhamel term (§4).

## 1. Exact representation between r0 and R
Let phi := e^{-lam r c} omega. Then (Lap - mu^2) phi = 0 on r > r0, and phi decays. So

  omega(R,th) = e^{lam R c} Σ_n phi_n K_n(mu R)/K_n(mu r0) e^{inth},   with phi_n = [e^{-lam r0 c} omega(r0,.)]^_n.

Define eta_n by K_n(mu R)/K_n(mu r0) = (r0/R)^{1/2} e^{-mu(R-r0)} (1 + eta_n). Also define the weighted trace coefficients

  w_n := e^{lam r0}|phi_n| = |[e^{lam r0 (1-c)} omega(r0,.)]^_n|.

## 2. Theorem (two-sided amplitude transport) [PROVED under (H0)]
Split omega(R,th) = M(th) + E(th), where the main term is

  M(th) = (r0/R)^{1/2} e^{-(mu - lam c)(R - r0)} omega(r0, th).

This is exact resummation: Σ phi_n e^{inth} = phi(r0,th). Since Re(mu - lam c) = delta + lam(1-c) >= delta:

(a) |M(th)| = (r0/R)^{1/2} e^{-delta(R-r0)} e^{-lam(1-c)(R-r0)} |omega(r0,th)|. This holds pointwise, with equality of the envelope on the axis.

(b) For every th,
    |E(th)| <= (r0/R)^{1/2} e^{-delta(R-r0)} Σ_n w_n |eta_n|.
Proof: |e^{lam R c} e^{-mu(R-r0)}| = e^{-delta(R-r0)} e^{-lam R(1-c)} e^{lam r0} <= e^{-delta(R-r0)} e^{lam r0}.

Hence, with A(r) := sup_th |omega(r,th)|,

  **A(R) <= A(r0) e^{-delta(R-r0)} (r0/R)^{1/2} (1 + err),   err := Σ_n w_n |eta_n| / A(r0),**

and on the axis we get the matching lower bound

  |omega(R,0)| >= e^{-delta(R-r0)} (r0/R)^{1/2} (|omega(r0,0)| - Σ_n w_n |eta_n|).

The phase is also carried. With Im mu = 0.382311 we have

  omega(R,0) = e^{-i Im mu (R-r0)} e^{-delta(R-r0)} (r0/R)^{1/2} omega(r0,0) + E(0).

(c) The angular profile narrows automatically. The factor e^{-lam(1-c)(R-r0)} turns a width (lam r0)^{-1/2} at r0 into (lam R)^{-1/2} = beta^{-1/2} = 0.0283 at R. The half-width is (2/beta)^{1/2} = 0.040.

Transport factors e^{-delta(R-r0)} (r0/R)^{1/2} [exact]:

| r0 | factor |
|---|---|
| 20 | 0.2802 |
| 30 | 0.3638 |
| 40 | 0.4454 |

## 3. Explicit bounds on eta_n
**(i) Rigorous, for moderate n (wamp Lemma 2(c), DLMF 10.40(iii)).** Let e_n(x) := (pi|n^2-1/4|/2x) exp(pi|n^2-1/4|/2x). Then

  |eta_n| <= (e_n(|mu|r0) + e_n(|mu|R)) / (1 - e_n(|mu|r0)),   valid while e_n(|mu| r0) < 1.

The bound is useful for n^2 <~ 0.36 |mu| r0, that is n <= 9 at r0 = 20 and n <= 13 at r0 = 40.

Bound values [computed from the formula]:

| r0 | n=0 | n=1 | n=2 | n=4 | n=8 |
|---|---|---|---|---|---|
| 20 | 1.9e-3 | 5.7e-3 | 3.0e-2 | 0.145 | 1.70 |
| 40 | 1.1e-3 | 3.3e-3 | 1.7e-2 | 0.076 | 0.44 |

**(ii) True size [evaluated with scipy kve; a check, not a proof].** |eta_n| ≈ |n^2 - 1/4| (1/r0 - 1/R) / (2|mu|). This is the first Hankel correction.

| r0 | n=0 | n=1 | n=2 | n=4 | n=8 | n=16 |
|---|---|---|---|---|---|---|
| 20 | 4.0e-4 | 1.2e-3 | 6.0e-3 | 2.5e-2 | 9.7e-2 | 0.34 |
| 40 | 1.5e-4 | 4.5e-4 | 2.2e-3 | 9.4e-3 | 3.7e-2 | 0.14 |

The one-term Olver bound in (i) is therefore about 4-5x pessimistic.

**(iii) High n cannot be bounded uniformly.** For n^2 >> |mu| r0, the ratio K_n(muR)/K_n(mu r0) behaves like the Debye form with growth exp(n^2 (1/r0 - 1/R)/(2|mu|)) relative to the ray law. So eta_n is unbounded in n. err is finite only if the weighted trace e^{lam r0(1-c)} omega(r0) has decaying Fourier coefficients: its high modes are not carried along rays.

This is exactly the phi-norm requirement of wamp §1 caveat (e). Rigorous statement:

  err <= [Σ_{n<=N} w_n b_n + Σ_{n>N} w_n |eta_n|] / A(r0),

where b_n is from (i). The tail must be controlled by an assumed decay of w_n, hypothesis (H1). Closing (H1) needs a lower bound for |K_n(mu r0)| at large n and complex argument. That is open; for real argument it follows from the monotonicity of sqrt(t) e^t K_n(t).

**(iv) Sizes [ESTIMATE].** For the physical wake, phi at r0 is dominated by low multipoles. The body radius is 0.5, and phi_n ~ (mu/2 · 0.5)^n / n! relative to phi_0. Then err ≈ |eta_0| + O(|eta_2|) ≈ 1e-3 to 6e-3 at r0 = 20, and ≈ 5e-4 to 2e-3 at r0 = 40.

- Pure Oseenlet (phi = K_0, only n = 0): err = 4.0e-4 at r0 = 20 [exact].
- Rigorous version of the same case: err <= 1.9e-3.

## 4. Sources between r0 and R [PROVED form, sizes open]
If Oseen_k omega = f on r0 < r < R, then E gains a Duhamel term. It is the time-harmonic Oseen Green function G_mu applied to f; G_mu = (1/2pi) e^{lam(x-x')} K_0(mu|x - x'|). Its kernel satisfies the same ray law. Using Lemma 2(b),

  |e^{lam(x-x')} K_0(mu|x-x'|)| <= e^{lam(x-x')} K_0(Re mu |x-x'|) <= sqrt(pi/(2 Re mu |x-x'|)) e^{-delta|x-x'|}.

So a source of size ||f||_{L1} adds at most (1/2pi) sqrt(pi/(2 Re mu d)) e^{-delta d} ||f||_{L1}, where d is the distance to R.

For k=1, f is the quadratic k=0 x k=1 coupling with the base-flow deviation from uniform flow. Its size is not bounded here.

## 5. Grid resolution to reproduce the wake to relative accuracy 1e-3 [ESTIMATE: 1D modified-equation analysis along the axis and across the wake; not a proof about the 2D FD operator]

### Radial
Along the axis, omega ~ e^{-s x} with s = mu - lam = 0.005845 + 0.382311 i. This is the root of nu s^2 + s = i Om.

The centered 2nd-order scheme with spacing h replaces this by nu(2cosh sh - 2)/h^2 + sinh(sh)/h = i Om. That gives

  s_h - s ≈ -s^3 h^2/6 ≈ i Om^3 h^2/6.

The error is almost pure phase. The amplitude part is O(Om^2 delta h^2) and O(nu Om^4 h^2), which is negligible.

The accumulated relative error over a transport length D is |s_h - s| D. [Checked by solving the discrete dispersion relation exactly: h = 0.0327 gives |s_h - s| · 100 = 1.0e-3; h = 1 gives 1.0.]

| Scheme | Condition for 1e-3 over D | Result at D = 100 | Points per 2pi/Om = 16.43 |
|---|---|---|---|
| Uniform h, 2nd order | Om^3 h^2 D/6 <= 1e-3 | h <= 0.033 | ≈ 500 |
| Uniform h, 4th order (error ~ Om^5 h^4 D/30) | Om^5 h^4 D/30 <= 1e-3 | h <= 0.44 | ≈ 38 |
| Chebyshev / spectral in r | — | — | ≈ 6-10 per wavelength |

For the log-radial 2nd-order grid (h(r) = eta r), the phase error is Om^3 eta^2 (R^3 - r0^3)/18. That requires eta <= 5.7e-4, i.e. Nr ≈ ln(200)/eta ≈ 9300. A log grid is therefore unusable for the far wake.

The old grid has h(R) ≈ 7.3, i.e. |s h| ≈ 2.8. The discrete root is then no longer close to s: the check gives |s_h - s| · D ≈ 1.4. This is consistent with the 2000x deficit seen in wamp §3.

The wamp suggestion of 8-10 points per wavelength (Nr >~ 230 log-radial) is correct only for a 4th-order or spectral radial discretisation. At 2nd order it gives O(1) phase error.

### Angular
At R, the wake profile is ≈ e^{-beta th^2/2} with sigma = beta^{-1/2} = 0.0283; the half-width is (2/beta)^{1/2} = 0.040.

The 2nd-order discrete Laplacian of a Gaussian at spacing Δ has relative error Δ^2/(4 sigma^2) on the peak curvature. This acts as a relative error in the lateral diffusivity, and the amplitude scales as ν^{-1/2}. So the amplitude error is ≈ Δ^2/(8 sigma^2). The constraint binds at R, because sigma_th ∝ r^{-1/2}.

| Scheme | Condition for 1e-3 | Result | Points across the half-width 0.040 | Uniform points on 2pi |
|---|---|---|---|---|
| 2nd order | Δ^2/(8 sigma^2) <= 1e-3 | Δ <= 0.089 sigma = 2.5e-3 rad | ≈ 16 | ≈ 2500 |
| 4th order | Δ^4/(12 sigma^4) <= 1e-3 | Δ <= 0.33 sigma = 9.3e-3 rad | ≈ 4-5 | — |

At 2nd order, a wake-clustering map is mandatory. With the omann map th = phi - a sin phi, the spacing near 0 is (1-a) 2pi/Nt. That needs (1-a)/Nt <= 4e-4, for example a = 0.95 with Nt = 128.

The old grid spacing is 0.049 ≈ 1.7 sigma: unresolved.

### Summary
To reproduce the k=1 wake at R = 100 to 1e-3, you need:
- radially, 4th-order or spectral discretisation with h <= 0.4 (2nd order needs h <= 0.033) on [~1, 100];
- angularly, Δth <= 2.5e-3 (2nd order) or 9e-3 (4th order) near th = 0, out to r = R.

## 6. Use
The Theorem gives the NK proof a rigorous link from interior data to the R-trace, including phase, with relative defect err.

As a sanity certificate for any new orbit: compare A(R) with A(r0) · factor within err + source term. For the old orbit, with r0 = 38.7, the transport factor is e^{-delta · 61.3} (0.387)^{1/2} = 0.435. If (H0)/(H1) held and the axis carried the maximum 5.4e-2, the Theorem would give A(R) >= 0.435 · 5.4e-2 · (1 - err) ≈ 2.3e-2. The measured value is 2.7e-5. So the old orbit violates the transport by about 850x. [The factor values are computed; the violation is a statement about the grid data, modulo (H0)/(H1) and the sources of §4.]

## Status
- **Verified:** the Theorem (two-sided transport with phase, pointwise main term, explicit err formula); the eta_n bounds of §3(i) for n <= N; the transport factors; the Green-kernel bound of §4.
- **Checked numerically, not proved:** the true eta_n sizes (§3 ii); the discrete dispersion errors.
- **Estimated:** the err sizes for the physical wake (§3 iv); all grid-resolution thresholds (§5, 1D modified-equation model).
- **Open:** (H1), the high-n tail, which needs a lower bound for |K_n(mu r0)| at complex mu and n^2 >> |mu| r0; the size of the nonlinear source f in r0 < r < R.
