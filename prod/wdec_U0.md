# wdec_U0 — Ŵ|u~_0| is bounded for the Oseen far field (item wake-decay-u0)

Units: cylinder radius 1, U = e1, nu = 2/Re = 0.04, k := 1/(2 nu) = Re/4 = 12.5.
Weight: Ŵ^2 = (1+r)(1+min(s,1)), s = r - x1 >= 0. So sqrt(1+r) <= Ŵ <= sqrt(2(1+r)).
u~_0 = time-mean velocity minus e1. The model exterior (omann Oseen DtN) is linear Oseen about e1 on r > R.
f = (f1,f2) = the Oseen "force" (momentum flux) that the far field carries; f1 = -F.

## 1. Oseen tensor in closed form [P, derived by hand]
Solve -nu Lap u + d1 u + grad p = f delta, div u = 0. Take G_O = (1/(2 pi nu)) e^{k x1} K0(k r), which is the fundamental solution of -nu Lap + d1, and G_L = -(1/2pi) log r. Take Psi with Lap Psi = G_O and d1 Psi = nu G_O - G_L. This is consistent: (-nu Lap + d1) Lap Psi = delta. Then E_ij = delta_ij G_O - d_i d_j Psi. This gives

  E e1 = (k/2pi) e^{k x1} [ K0(kr) e1 + K1(kr) xhat ] - xhat/(2 pi r),
  E e2 = rot90-type: |E e2| = |grad(nu G_O - G_L)| = |(k/2pi) e^{k x1}[K0 e1 - K1 xhat] + xhat/(2 pi r)|.

Checks:
- Upstream, u = -F E e1 -> F xhat/(2 pi r). This is the mass source of strength F, as expected.
- On the wake axis, u1 -> -F (4 pi nu r)^{-1/2} e^{-k s}, with k s ~ y^2/(4 nu x). This is the classical deficit and matches C_U = F/sqrt(4 pi nu) (NIGHT_LOG wake-decay-constants).

## 2. Weighted bound on E [P]
The proof uses two Bessel facts, both classical and monotone:
- e^t sqrt(2t/pi) K0(t) <= 1.
- e^t sqrt(2t/pi) K1(t) <= 1 + 1/(2t).
Grid sanity check on t in [1e-3, 1e4]: the maxima are 0.99999 and 0.99999 [E-check only].

Write e^{k x1} = e^{kr} e^{-ks}. Then:
- Wake part: |.| <= (k/2pi) sqrt(pi/(2kr)) e^{-ks} (2 + 1/(2kr)).
- Since d/ds[ (1/2)log(1+s) - ks ] < 0, we have sqrt(1+min(s,1)) e^{-ks} <= 1.
- With r >= 1: Ŵ * wake <= sqrt(2) sqrt(k/(8 pi)) (2 + 1/(2k)) = 2.0346.
- Potential part: Ŵ/(2 pi r) <= sqrt(2(1+r))/(2 pi r) <= 1/pi = 0.3183, attained at r = 1.

**Lemma W1.** For |x| >= 1 and j = 1, 2: Ŵ(x) |E(x) e_j| <= C_E := 2.353.
Hence Ŵ |E f| <= 2.353 (F + |L|), where L = f2 (the mean lift, which is 0 under the street's reflection/half-period symmetry).
- Grid sup over r in [1, 1e5]: 1.789 for E e1 and 0.318 for E e2. This is consistent with the lemma [E].
- Sharp asymptote on the wake ray: limsup Ŵ|E e1| = (4 pi nu)^{-1/2} = sqrt(Re/(8 pi)) = 1.4105.

At F = C_d ~ 1.4 [E, not certified], the leading term gives sup Ŵ|u~_0,lead| <= 3.3, and the far-field limit is ~1.97 (= C_U).

## 3. Force carried by the Oseen field vs the drag [P algebra, value E]
For an Oseen solution on r > R, the flux f = ∮_{r=rho} [T(u~,p) - u~ ⊗ e1] n dS does not depend on rho.
Taking the time-mean momentum balance of Navier-Stokes on 1 < r < R gives

  f = -(D, L) - ∮_{r=R} <u~ ⊗ u~> n dS,  with <u~⊗u~> = sum_k u~_k ⊗ u~_{-k}.

So |f| <= F + |L| + Q_R, where Q_R = ∮_{r=R} sum_k |u~_k|^2 dS. By the wake widths, Q_R is estimated at ~0.1 at R = 100, with k≠0 street terms included [E]. Put F_eff := F + |L| + Q_R in place of F in Lemma W1.

## 4. Remainder [P, qualitative with explicit form]
On r > R the exterior Oseen Green identity gives

  u~_0(x) = E(x) f + Rm(x),
  Rm(x) = ∮_{|y|=R} { [E(x-y) - E(x)] sigma(y) - (T* E)(x-y)[n] u~_0(y) } dS,

where sigma = [T(u~,p) - u~⊗e1] n.

(a) For |x| >= 2R: |E(x-y) - E(x)| <= R sup_seg |grad E|. The wake gradient satisfies |grad E_wake(z)| <= c k |z|^{-1} sqrt(2 k s) e^{-ks} + O(k^{1/2}|z|^{-3/2}), and the potential gradient is <= 1/(pi |z|^2). So
  Ŵ|Rm(x)| <= c' (R k |x|^{-1/2} ||sigma||_{L1(r=R)} + ||u~_0||_{L1(r=R)} sup|T*E|),
and this tends to 0 as |x| -> inf. So Ŵ|u~_0| -> the limit of Ŵ|E f|, and
  limsup_{|x|->inf} Ŵ|u~_0| = F_eff sqrt(Re/(8 pi)) = 1.4105 F_eff.
The explicit c, c' are not pinned down: they come from the gradient identity of k0gradN57 (NIGHT_LOG). This bound is lossy (~R k): it proves boundedness, not a useful constant.

(b) On R <= |x| <= 2R: Rm is a smooth exterior Oseen field determined by its trace on r = R (the omann DtN Fourier modes e^{k x1} K_n(kr) e^{in th}, r^{-n}). The sup is finite because the field is continuous on a compact annulus. No explicit constant is given here.

(c) On 1 <= r <= R the field is the computed orbit. Ŵ <= sqrt(2(1+R)) = 14.2, so the bound is finite for any bounded discrete field. The grid value has not been evaluated. A grid max would not be a verified sup anyway (interpolation error), so no MORNING_RUNS entry was proposed.

## Verdict
- PROVED: Ŵ|u~_0| < inf for the Oseen far field.
- Explicit leading constant: 2.353 F_eff (global, |x| >= 1). The asymptotic sharp constant is 1.4105 F_eff.
- Remainder: tends to 0 at infinity, with a lossy explicit form.
- ESTIMATED: F ~ 1.4, Q_R ~ 0.1, so sup Ŵ|u~_0| is O(3-4) in the far field.
- OPEN:
  - a certified F (drag) from a verified orbit;
  - explicit c, c' in §4(a);
  - an explicit annulus bound §4(b);
  - the nonlinear exterior. The true Navier-Stokes exterior adds -∫ grad E : <u~⊗u~> dy. Its wake part is O(r^{-1} log r) and is harmless against Ŵ ~ sqrt r [E]. The k≠0 Reynolds stress decays like e^{-2 c1 r} with c1 ~ 0.006, so its constant is large [E].
