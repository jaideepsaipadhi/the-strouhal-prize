# 459 — remaining items, round 3: the wall-pressure glue constant is O(0.1-1), not small; Neumann-strip split

## 1. C_emb computed (cemb.py, proxy annulus 1 < r < 20, Dirichlet, per angular mode)  [N]
Exponent: |d_n f|_{L2(wall)} <= C_emb |A_S^s f| needs s > 3/4 STRICTLY (per mode the series sum tau_j^2/lam_j^{2s} ~ sum
j^{2-4s}: divergent at s = 3/4; 458's s = 3/4 is corrected).  Values (m = 1 binds, m = 0..5 similar):
   s = 7/8:  C_1 = 3.74 / 4.20 (N 80 / 120), tail ~N^{-1/2}, extrapolated ~5.7
   s = 0.95: C_1 = 2.75 / 2.87 / 2.95 (N 80 / 120 / 160), extrapolated ~3.1-3.2
## 2. The glue term with these numbers
int_0^T |d_n Phi_S(t) v0| <= C_emb (s/(e nu))^s int_0^T t^{-s} dt |v0| = C_emb (s/(e nu))^s T^{1-s}/(1-s) |v0|:
   s = 7/8: 5.7 * 6.2 * 11.4 ~ 400;   s = 0.95: 3.2 * 7.9 * 23 ~ 580   (the 1/(1-s) factor fights C_emb).
Prefactor of the annulus term 2 L^{-1} nu b^{-1} sqrt(2 pi ln((b+L)/b)):  b = 7, L = 10: 2.7e-3;  b = 7, L = 40: 9.9e-4;
b = 20, L = 40: 2.6e-4.   => glue term per period ~1.1 (b 7, L 10), ~0.4 (b 7, L 40), ~0.1 (b 20, L 40), before the
Duhamel (advection) part, which adds a comparable amount.  NOT negligible at b = 7: it competes with the contraction margin.
Trade-off: larger b shrinks it like 1/b but the near-field block grows like the area: with the radial strain majorant
(~0.31 beyond r = 7, conservative: it is the max over angle, i.e. the wake value) the count is ~0.7 x area:
b = 20 -> ~900 (collocation runs at b >= 10 are not resolution-clean; Weyl used).  Better: an ANGLE-dependent majorant
(wake strain only in the wake sector) cuts the large-b count to the wake strip — same physics as the mid-field ~270.
Practical choice: b = 10-14, L = 30-40: glue ~0.15-0.25 per period, near-field block ~300-500 (Weyl with angular majorant).
## 3. Mid-field split HQ: Neumann strip  [C]
For the wake strip S (x <= X, |eta| <= 6), take the first N Neumann eigenfunctions of -Lap on S (extended by 0) as Pi_S;
for Qw: the Neumann-Poincare inequality |grad q|_S^2 >= mu_{N+1} |q|_S^2 holds for the restriction of Qw to S (Rayleigh
quotient on S, no boundary condition needed) — this is what Dirichlet modes could not give.  Price: Pi_S w is
discontinuous across dS, so <nu Lap w, Qw> produces the jump term nu int_{dS} d_n w (Pi_S w)|_{dS}: a trace of d_n w
(vorticity, needs H^{3/2+}), bounded over the period by the same Duhamel-without-loop argument (vorticity semigroup
smoothing), coefficient nu x (N computed traces) ~ 0.04 C — expected small.  Count: Neumann Weyl on S with the
thresholds xi = 2.6 / 1.8 / 1.1 -> ~270 (unchanged).
## 4. Summary
Structural: closed.  Numbers that now MATTER: the wall-pressure glue term (0.1-1 per period depending on b, L) —
choose b ~ 10-14, L ~ 30-40 and an angle-dependent strain majorant; total certificate ~600-800 validated columns.
Remaining code: rigorous C_emb (interval Bessel/collocation with tail bound), eigen counts, interval sups, integrator.
