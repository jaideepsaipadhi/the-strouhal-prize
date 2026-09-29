# phibw_ — phi-bandwidth / phi-tail of the Route B orbit (Sept 25, math only)

## 1. Main result: the "M=48 gap" is a framing error. No a-priori phi-tail of the true orbit is needed.
In the Newton-Kantorovich (NK) setup, u in the aliasing bound 2 T_p(Np/2-M-d) ||u||_A is the APPROXIMATE orbit xbar, not the true orbit x*.
xbar is a finite spectral object: a Chebyshev x Fourier(phi) x Fourier(t) polynomial with phi-degree <= M BY CONSTRUCTION.

**Lemma.** Let u be a trig polynomial in phi of degree <= M, and let g = Theta_phi^{-p} with Fourier coefficients c_m^(p) > 0 (closed form, mtail_bounds.py).
Evaluate g*u on Np equispaced phi-points, where the metric factor is also truncated at degree N_g.
Then the Wiener-norm error of the computed coefficients of g*u, for |m| <= Np/2 - M - d, is
  <= 2 T_p(Np/2 - M - d) ||u||_A + T_p(N_g) ||u||_A.
The first term is aliasing; the second is truncation of g.
This holds exactly, with ||u||_A = sum |uhat| a finite computed number.
Proof: the product of g_{<=N_g} with u has degree <= N_g+M, and the DFT on Np points is exact for degree < Np - (N_g+M).
The only error is from the modes of g that are dropped or folded back. Each such mode c_m multiplies a coefficient of u, which gives the T_p sums.

So M is a **design parameter**, chosen freely: M = Nphi/2 of xbar, for example M = 48 per the round-3 sizing.
It is not a regularity property that has to be proved. The phi-tail of the TRUE orbit is:
- **not** an input to Y. Y = ||F(xbar)||, a finite computation plus the explicit T_p remainders above (and the Jacobi-Anger remainder (a/2)^n/n!);
- an **output** of NK. The true orbit is x* = xbar + h with ||h||_X <= r_NK. Every phi-mode above M of x* is bounded by r_NK (in the X-weight), and above N by the X-norm of the tail block of h.

The truncation of the orbit at phi-degree M shows up in two places:
- (a) Y. F(xbar) contains the high-mode residual that xbar fails to cancel, and it is computed exactly (degrees add).
- (b) Z. The tail block m > M must be invertible. This is round 6, Risk 1: coercivity for m > M_* ~ 20-30, with M = 48 > M_*.

Neither of these needs a bound on the true orbit's spectrum.

**Consequence for the NIGHT_LOG caveat (2).** Replace "M=48 is assumed" with: "M = phi-degree of xbar (by construction). The error is the closed-form T_p(Np/2-M-d)||xbar||_A with computed ||xbar||_A."
With p=3 and a=0.975 (N*=123 from mtail), dealiasing needs Np/2 >= M + d + 123, i.e. Np >= 2(48+3+123) = 348 phi points.
Alternatively, a smaller Np can be used if the outer a is lowered (a=0.9: N*=59, so Np >= 220). This is a pure evaluation cost, not an unknown count.

Status: VERIFIED as mathematics (elementary; same type of argument the referee already accepted for the metric-tail bound). The Np figures are arithmetic on the refereed N* table.

## 2. What remains of the question (honest)
The real open item is quantitative: **is Y small at M=48?** That is, does the true orbit's phi-spectrum decay enough by m=48 for ||F(xbar)|| to be <= ~5e-6 (the round-6 budget)?
That depends on the true orbit, and it can only be CERTIFIED a posteriori, by computing Y for an actual spectral xbar.
No spectral orbit exists yet (spec_orbit was REJECTED as a run).

### 2a. Tiny check on existing data (seconds): the FD orbits cannot supply a decay rate
For each harmonic block, max_r |FFT_phi| normalized, sampled every second mode:
- 64x32: harmonic blocks 1-3 stay O(1e-1..1) up to Nt/2.
- 64x48: they decay only to ~1e-2..5e-2 at m = 24.

The FD orbits are angularly under-resolved (consistent with tau_theta = 1.3 in round 4). **No verified decay rate can be read from them.** Any "a-posteriori bound from existing coefficients" would be fake.

### 2b. Analytic estimate of the decay rate (ESTIMATE, not proof)
Take the orbit analytic in theta in a strip |Im theta| < sigma(theta_0), which is local: wake width delta_w near theta = 0, and sigma_up = O(1) upstream.
Pull back through the entire map theta = phi - a sin phi.
- At phi = i*eta: Im theta = eta - a sinh eta ~ delta*eta - eta^3/6.
- At phi = pi + i*eta: Im theta = eta + a sinh eta ~ (1+a) eta.

The phi-strip half-width is therefore
  eta_* ~ min( (6 delta_w)^{1/3}, sigma_up/2 )
(sign of the cubic ignored; |Im theta| is what matters). The Cauchy/Paley-Wiener bound gives |hat u_m| <= sup_{strip}|u| e^{-eta_* m}.
- With delta_w = 0.02: eta_* ~ 0.49, so |hat u_48| / sup ~ e^{-23.6} ~ 6e-11.
- With delta_w = 0.01: eta_* ~ 0.39, giving ~ 7e-9.

Both are well inside the 5e-6 budget. Using sigma_up/2 with sigma_up >= 0.5 gives e^{-12} ~ 6e-6, which is marginal. **The upstream/boundary-layer strip is the binding constraint, not the wake.**

What would make 2b rigorous: an explicit lower bound on the complex-analyticity strip of the time-periodic solution in theta at Re = 50.
- Foias-Temam / Gevrey-class results give a radius of the form c*nu/sup|u|, about 0.04*c in physical units at r = 1. This is too small by roughly 10x to give useful decay at m = 48 (e^{-0.04*48/2} ~ 0.4). So the a-priori route does NOT close the gap. I state this plainly.
- The a-posteriori route (Section 1 + computed Y) does close it once a spectral xbar exists. It is the only viable route.

## 3. MORNING_RUNS
None proposed.
- The run that would settle 2 is the spectral continuation (spec_orbit). It was already rejected as not certain to succeed.
- Nothing smaller closes this gap: reading FD data cannot, as 2a shows.

## Summary
- PROVED: the aliasing/metric bound needs only the bandwidth of xbar (a design choice) and ||xbar||_A (computed). The true orbit's phi-tail is an NK output. Caveat (2) is dissolved as a logical gap.
- ARITHMETIC: dealiased evaluation needs Np >= 348 (a=0.975, p=3) or Np >= 220 (a=0.9).
- ESTIMATED: decay e^{-eta_* m} with eta_* ~ 0.4-0.5 from the wake. The upstream strip is binding; the margin at m=48 is 1e-11..6e-6 against a 5e-6 budget.
- NOT CLOSABLE a priori: Gevrey radii are about 10x too small.
- OPEN: whether Y <= 5e-6 at M=48. This can be certified only from a computed spectral xbar.
