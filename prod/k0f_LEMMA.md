# k0f_LEMMA.md — Lemma O0 (k=0 steady Oseen, W^2 flux -> W^1): analysis
Item k0-oseen-flux. Purely mathematical; the only computation was one check of a few seconds (a Bessel sup on a grid). No MORNING_RUNS entry.

Units: diameter 1, U=1, nu = 1/Re = 1/50, k := 1/(2nu) = Re/2 = 25.
Weights: r=|x|, s=r-x1, W = sqrt(1+r) sqrt(1+s).

## Summary: Lemma O0 is FALSE as stated (velocity half). The vorticity half is true without a log in X.

### 1. The kernels, identified correctly
Scalar Oseen fundamental solution: (-nu Delta + d1) Phi = delta, Phi(z) = (k/pi) e^{k z1} K_0(k|z|).
Let Psi solve Delta(-nu Delta + d1)Psi = delta. Then Delta Psi = Phi, and **d1 Psi = nu Phi + Gamma** with Gamma = (1/2pi)log|z| (exact). The velocity Oseen tensor is E_ij = delta_ij Phi - d_i d_j Psi, so:
  E_11 = Phi - nu d1Phi - d1Gamma,  E_12 = -(nu d2Phi + d2Gamma),  E_22 = nu d1Phi + d1Gamma.
- Vorticity: the steady vorticity equation with flux data, -nu Delta w + d1 w = div F (for example F = u w), gives w_0 = -(grad Phi) * F. **This kernel is correct in wc_NORMS.**
- Velocity: flux data div F in the vorticity equation corresponds to a velocity forcing f = F^perp, **undifferentiated** (curl F^perp = div F; this is the Lamb vector u x w). Hence **u_0 = E * F^perp, not grad E * F.** The kernel is E, which in the wake is ~ Phi ~ |z|^{-1/2} e^{-ks} (the classical Oseen wake), one power of W worse than the kernel assumed in wc_NORMS line 55.
  The same result comes from Biot-Savart: u_0 = grad^perp Delta^{-1} w_0 = grad^perp d_j Psi * F_j. This contains d2d2Psi = Phi - nu d1Phi - d1Gamma, so bare Phi appears.

### 2. Explicit kernel bound (VERIFIED, with one small numeric sup)
grad Phi = (k^2/pi) e^{k z1} [K_0(k|z|) e1 - K_1(k|z|) z/|z|], so
  |grad Phi(z)| <= (k^2/pi) (K_0+K_1)(k|z|) e^{k z1}.
Bessel bound: (K_0+K_1)(t) <= C_b e^{-t} t^{-1/2} max(1, t^{-1/2}) with **C_b = 2.781**. This is the grid sup over t in [1e-6, 1e4] (200k log points). The maximum is at t=1; the limit as t->inf is 2 sqrt(pi/2) = 2.507; as t->0 the product ~ t K_1 -> 1. The tail limits are analytic, but the interior value is a grid evaluation [V-numeric, not interval-certified]. Hence
  **|grad Phi(z)| <= (C_b/pi) k^{3/2} |z|^{-1/2} max(1,(k|z|)^{-1/2}) e^{-k s(z)}**,  s(z) = |z| - z1.
Likewise |Phi(z)| <= (1/pi) sqrt(pi/2) k^{1/2} |z|^{-1/2} e^{-ks} for k|z| >= 1, using K_0(t) <= sqrt(pi/(2t)) e^{-t}.

### 3. Velocity half: counterexample (heuristic but robust) [E, strong]
Take F^perp = f = e1 chi W^{-2} with f >= 0, i.e. a streamwise force whose drag line-density at station y1 is int f dy2 = pi y1^{-1/2} (1+o(1)). At x = (X,0) the wake part of E_11 * f is
  int Phi(x-y) f(y) dy ≈ int_1^{X/k} sqrt(k/X) pi y1^{-1/2} dy1 + int_{X/k}^{X/2} (1/y1) dy1 + O(1) ≈ 2pi + log(k/2) + O(1) = O(1).
The first term comes from Phi's peak sqrt(k/(pi X))-ish times the line density, the second from Phi's unit cross-stream mass times W^{-2}(y1,0) = 1/y1. The non-wake part (d1Gamma, nu d1Phi) cannot cancel this: it is smooth on the scale sqrt(X/k) of Phi's core.
So |u_0(X,0)| does NOT decay, whereas the lemma needs <= M_0 W(x)^{-1} ~ M_0 X^{-1/2}. **No constant M_0 exists for the u_0 part in these weights.** Changing to W^2 log W data does not help: the gap is a power, X^{1/2}, not a log.
(Consistency check: data with finite total force would give u ~ Phi ~ X^{-1/2}. Here int W^{-2} over the wake strip grows like X^{1/2}, and that growth is exactly the lost power.)

Physical data are better than the worst case: u_0 ~ W^{-1} and w_0 ~ r^{-1}e^{-cs} give F = u_0 w_0 ~ r^{-3/2}. Even then, E * F with |F| <= (1+r)^{-3/2} gives ~ X^{-1/2} log X in the wake: int dy2 W^{-3} = 2/y1, and int dy1/y1 = log X. **That is where the log appears.**

### 4. Vorticity half: true, no log in X [P for finiteness; M_w only estimated]
Claim: sup W|w_0| <= M_w sup W^2|F|, with w_0 = -grad Phi * F.
Proof outline with explicit pieces (x in the wake at distance X; off the wake the bound is better by e^{-ks} and the r^{-3/2} decay):
- (a) y with |y| < X/2 inside the kernel strip |y2-x2| < sqrt(X/k): |grad Phi| <= (C_b/pi) k (2/X)... more precisely (C_b/pi)k^{3/2}(X/2)^{-1/2}·(X/2)^{-1/2}-scale bound. Using int_strip W^{-2} <= 2pi sqrt(X/k)... the contribution is <= c1 sqrt(k) X^{-1/2}, with c1 ~ 2 C_b.
- (b) |y| < X/2 outside the strip: the exponential e^{-k y2^2/(2X)} is summable, and the contribution is <= c2 sqrt(k) X^{-1/2} log k.
- (c) |x-y| < X/2: W(y) >= W(x)/2 (Lemma W), and int |grad Phi| over the wake cone ~ int_0^{X/2} sqrt(k/t) dt = sqrt(2kX), times 4W(x)^{-2} ~ 4/X. The contribution is <= c3 sqrt(k) X^{-1/2}.
- (d) the far region |y| > 2X: kernel <= k^{3/2}|z|^{-1/2}e^{-ks}·|z|^{-?}. The contribution is O(X^{-1/2}).
The crossover at y1 ~ X/k produces log k, not log X. **So there is no X-log, and the exponent claim in wc_NORMS for w_0 is right.** But the prefactor scales like sqrt(k) log k ~ 5·3.2: M_w is O(10-50) [E]. A fully explicit M_w requires the four integrals above done with interval bounds. This is doable by hand along the lines of (a)-(d) but was NOT completed here.

### 5. Consequences for the (X,Y) framework (Lemma B check)
- In the wake, u_0 in X must carry weight 1, not W, for W^2 flux data. Lemma B then fails for the j=k=0 term: W^2 |u_0||w_0| <= W^2·1·W^{-1} = W, which is unbounded.
- Candidate repair [E, not proved]: an anisotropic pair in the style of Farwig and Galdi (Ch. X):
  - data |F| <= (1+r)^{-3/2}(1+s)^{-d};
  - u_0 <= (1+r)^{-1/2}(1+s)^{-b};
  - w_0 <= (1+r)^{-1}(1+s)^{-g}.
  Lemma B for the k=0 term needs b+g >= d. The Oseen estimate then needs d > 1/2 to kill the log int dy1/y1 (the strip integral int dy2 (1+r)^{-3/2}(1+s)^{-d} ~ y1^{-1}·y1^{1/2-d}... for d > 1/2 it becomes y1^{-1}... ). **The exact admissible (b,g,d) and the k>=1 cross terms need to be redone.** Note also the off-wake velocity decay: the isotropic d1Gamma part of E gives u ~ r^{-1/2}-type fields off the wake, so b is limited there.
- Exterior boundary / DtN: the body enters through a single-layer / force term a·E(x - 0), with |E| ~ Phi ~ W^{-1} in the wake and ~ r^{-1} off it (the Stokes paradox is resolved by Oseen). It lies in any u-weight <= W; the constant is |a|·sup W|E|, which is finite and explicit from the Phi bound in section 2 plus |grad Gamma| = 1/(2pi r). This part is fine.

## Status
- VERIFIED: kernel identities (section 1, exact algebra); explicit grad-Phi bound with C_b = 2.781 (grid-evaluated sup).
- ESTIMATED (strong heuristic): Lemma O0's velocity half is false; there is a power loss, not a log. Physical-decay data produce a log X.
- PROVED IN OUTLINE, CONSTANT NOT CLOSED: the vorticity half has no X-log, with M_w ~ sqrt(k) log k scale.
- NOT DONE: an explicit M_0 (impossible as stated); the repaired weight triple; a rigorous lower bound for the counterexample.
- MORNING_RUNS: none proposed. No small computation closes the gap: the gap is structural (the norms must change).
