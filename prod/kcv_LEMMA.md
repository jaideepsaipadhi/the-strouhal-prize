# kcv_LEMMA.md — anisotropic weighted convolution lemma for grad Phi (item k0-aniso-conv-lemma, prefix kcv)
Labels: [P] proved; [P*] proved except for a float sup or quadrature (not interval-certified); [E] estimate; [M] missing.
Units and notation follow k0g_GRAD.md: k=1/(2nu)=12.5, a(y)=1+|y|, b(y)=1+s(y) with s(y)=|y|-y1, W=sqrt(ab), D={1<r<R}, R=100.
The near part |x-y|<theta W(x) (theta=0.2588) is k0g §2 (29.0 G, or 74.7 G near the body). This file covers the far part:
J(x) := W(x)^2 ∫_{D, |x-y|>=theta W(x)} |grad Phi(x-y)| W(y)^{-3} dy,   and   sup W^2|grad omega_far| <= (sup_x J) G.
Checks: kcv_check.py (a few seconds; float). No MORNING_RUNS entry.

## 0. Result
- **Rigorous [P*]: sup_D J <= 15.7 + 5.5 + 236.8 = 258.** k0g §3 had 2.50e4, so this is about 100x smaller. It is still about 5-10x above the 20-50 target.
- **Estimate [E]: sup J ≈ 21**, attained on the wake axis at |x|=R and growing like log|x|. Grid values of J along the axis: 2.6 at |x|=2, 9.3 at 8, 16.0 at 32, 19.1 at 64, 20.8 at 99. Off-axis values are smaller. This agrees with the k0g "4 log R ≈ 20" heuristic.
- Far plus near: the rigorous total is 258+29 = **287 G** [P*], versus 2.5e4 before. The estimated total is about **50 G** [E].
- The whole remaining gap is the single term B1 (§4). The other terms already meet the target.

## 1. Kernel in usable form [P*]
- Take |z|=rho >= rho0 = theta sqrt2 = 0.366, and write t=k rho >= 4.575, s=s(z)=rho(1-cos phi).
- From (K) in k0g, with c1 = sup t^{3/2}f1 = 0.62666 and c2 = sup t^{1/2}f2 = 1.28473 [P*]:
  K(z) := |grad Phi(z)| <= e^{-ks}[A1 rho^{-3/2} + A2 s^{1/2} rho^{-1}],
  where A1 = sqrt(k) c1/pi = 0.7052 and A2 = sqrt2 c2 k^{3/2}/pi = 25.56. [P given c1,c2]
- Elementary facts:
  - (1+s)e^{-ks} <= e^{-k's} with k'=k-1=11.5, because e^s >= 1+s. [P]
  - sup_s s^{1/2}e^{-ks} = (2ek)^{-1/2} = 0.12129, and sup_s s^{3/2}e^{-ks} = (3/(2ek))^{3/2} = 0.009275. [P]
- Exact angular integrals (k0g §2):
  - ∫ e^{-t(1-cos)} dphi = 2pi e^{-t}I0(t) <= c_I sqrt(2pi/t), with c_I = sup_{t>=k'rho0} sqrt(2pi t) e^{-t}I0(t) = 1.0354 [P*].
  - ∫ (1-cos)^{1/2} e^{-t(1-cos)} dphi = 4 D(sqrt(2t))/sqrt t <= sqrt2 d*/t, with d* = sup_{x>=sqrt(2k'rho0)} 2x D(x) = 1.0761 [P*].
- Radial density [P*]: rho ∫ dphi (1+s)K <= C_A rho^{-1/2}, where
  C_A = A1 c_I sqrt(2pi/k') + A2 sqrt2 d*/k' = 0.540 + 3.383 = **3.922**.

## 2. Weight algebra [P]
- Write z = x-y. Two subadditivity facts hold:
  - a(x) <= a(y) + |z|.
  - b(x) <= b(y) + s(z). This holds because s(x) = |y+z| - y1 - z1 <= s(y) + s(z).
- From the second, b(x)/b(y)^{3/2} <= b(y)^{-1/2} + s(z) b(y)^{-3/2}. Since b >= 1, this is also <= 1 + s(z).
- W(x)^2 W(y)^{-3} = [a(x)/a(y)^{3/2}] [b(x)/b(y)^{3/2}]. Split into two cases:
  - Case A, rho <= a(x)/2: here a(y) >= a(x)/2, so the weight is <= 2^{3/2} a(x)^{-1/2} (1+s(z)).
  - Case B, rho > a(x)/2: here a(x) < 2rho and rho >= 1, so the weight is <= 2rho a(y)^{-3/2}[b(y)^{-1/2} + s(z) b(y)^{-3/2}].

## 3. Case A and term B2 [P*]
- A: extend the angular integral to the full circle and use §1:
  J_A <= 2^{3/2} a(x)^{-1/2} C_A ∫_{rho0}^{a(x)/2} rho^{-1/2} drho <= 2^{3/2} C_A sqrt2 = **4 C_A = 15.7**.
  This bound is uniform in x; there is no log.
- B2: sup_{rho>=1} rho s K <= A1/(ek) + A2 (3/(2ek))^{3/2} = 0.0208 + 0.2371 = 0.258. With M3 = ∫_D W^{-3} = 10.64:
  J_B2 <= 2 · 0.258 · M3 = **5.5**.

## 4. Term B1 [P*, the lossy step]
- sup_{rho>=1} rho K <= A1 + A2 (2ek)^{-1/2} = 0.705 + 3.100 = 3.805 [P].
- Let M_{3/2,1/2} := ∫_D a^{-3/2} b^{-1/2} = 31.12 [P*, quad]. This mass grows like (log R)^2, because the angular mass of b^{-1/2} is about 2sqrt2 log r / sqrt r.
- Hence J_B1 <= 2 · 3.805 · 31.12 = **236.8**.
- Why this step is lossy [E]:
  - The L-infinity × L1 split puts the peak of rho K (reached only inside the upstream parabola |z2| ≲ sqrt(rho/k)) against the full off-wake mass of b^{-1/2}.
  - The true contribution comes from y upstream of x in its parabola, where b(y) = O(1). That gives the log R behaviour seen in §0.
- [M] The fix is an arc-integral bound: for each radius r, bound ∫_{|y|=r} K(x-y) dpsi by C sqrt(rho/k)/r uniformly in x. The difficult configuration is where the circle is tangent to the parabola axis, at y ⊥ e1. Taking the minimum of that bound and the present one for each r should turn (log R)^2 into log R, giving B1 of about 20-40 [E, not derived].
- A cheaper partial improvement [E]: in region b(y) >= b(x), use b(x)/b(y)^{3/2} <= min(b(y)^{-1/2}, b(x) b(y)^{-3/2}). This removes the loss for x in the wake but not for x off the wake.

## 5. Verified vs estimated
- The following steps are [P]:
  - the kernel algebra;
  - the subadditivity of a and s;
  - the (1+s)e^{-ks} absorption;
  - the sup_s values;
  - the case split.
- The following constants are [P*], computed as float sups or quadratures in kcv_check.py or k0g:
  - c1, c2, c_I, d*;
  - M3 = 10.639;
  - M_{3/2,1/2} = 31.115.
- The grid value sup J ≈ 21 is [E]. It is a float Riemann sum on a coarse log-polar grid (400 × 1200) at 30 sample points x, using kernel bound (K) with exact K0 and K1.
- Note: when kcv_check.py is re-run as edited, it prints only the constants and the grid; the M lines are commented out to keep the run short.

## 6. Remains
1. [M] The arc-integral lemma for B1 (§4). This is the only obstruction to a rigorous C of about 30-50.
2. [M] Interval certification of c1, c2, c_I, d*, M3 and M_{3/2,1/2}. These are cheap 1-D or 2-D quadratures.
3. Near-body constant: case A and B are unchanged, since they use the kappa-free algebra of §2. The near-field part stays at 74.7 (k0g).
