# MID_HT_TAIL — rigorous phi-lag tail of 1/Th^3 (item mid-htail-proof, prefix mid_ht_)
Pure mathematics. Checks: mid_ht_exact.py (sympy residue, <5 s), mid_ht_check.py (closed forms vs FFT, <1 s). No MORNING_RUNS entry.

## Setting
Th(xi,phi) = 1 - a cos phi, 0 <= a = a(xi) < 1; worst case a_max = 1 - delta, delta = R^{-1/2}/4 (MID_MIXED_SCALING).
h_j = Fourier coefficients of 1/Th^3 in phi; h_tail(w) := Sum_{|j|>w} h_j rho^{|j|}, integer w >= 0.
Define A = (1-a^2)^{-1/2}, beta = (1 - sqrt(1-a^2))/a in [0,1) (beta = 0 at a = 0), q = beta*max(rho,1).

## Lemma 1 (Poisson kernel). 1/Th = A Sum_{k in Z} beta^{|k|} e^{ik phi}, absolutely for beta<1.
Proof. a = 2beta/(1+beta^2) (solve beta^2 a - 2beta + a = 0, root in [0,1)). Then
1 - a cos phi = (1-beta z)(1-beta/z)/(1+beta^2), z = e^{i phi}. Expand both factors geometrically (|beta z| = beta < 1):
1/((1-beta z)(1-beta/z)) = Sum_k beta^{|k|} z^k /(1-beta^2) (collect z^k: Sum_{n>=0} beta^{2n+|k|} = beta^{|k|}/(1-beta^2)).
And (1+beta^2)/(1-beta^2) = A (check: 1-a^2 = (1-beta^2)^2/(1+beta^2)^2). QED. All coefficients positive.

## Lemma 2 (crude closed-form tail, constant 6 confirmed). For rho > 0 with q < 1, w >= 0:
  h_tail(w) <= 6 A^3 q^{floor(w/3)+1} (1+q)^2/(1-q)^3,   q = beta*max(rho,1).
Proof, line by line.
1. By Lemma 1 and Cauchy product (absolute convergence), h_j = A^3 Sum_{j1+j2+j3=j} beta^{|j1|+|j2|+|j3|} >= 0.
2. |j| <= |j1|+|j2|+|j3|, so rho^{|j|} <= max(rho,1)^{|j1|+|j2|+|j3|}. Hence
   h_tail(w) <= A^3 Sum_{(j1,j2,j3): |j1+j2+j3|>w} q^{|j1|+|j2|+|j3|}.
3. If |j1+j2+j3| > w then max_i |ji| >= |j|/3 > w/3; ji integer => max_i |ji| >= m0 := floor(w/3)+1.
4. Union bound over the index i attaining it (3 choices), the other two free:
   <= 3 A^3 [Sum_{|k|>=m0} q^{|k|}] [Sum_{k in Z} q^{|k|}]^2.
5. Sum_{|k|>=m0} q^{|k|} = 2 q^{m0}/(1-q) (m0 >= 1); Sum_k q^{|k|} = (1+q)/(1-q).
6. Product: 3 * 2q^{m0}/(1-q) * (1+q)^2/(1-q)^2 = 6 q^{m0}(1+q)^2/(1-q)^3. QED.
Constant: 6 = 3 (index choice) x 2 (two signs of the long lag). Correct as stated in MID_MIXED_SCALING §4, with q = beta*rho READ AS beta*max(rho,1) (for rho<1 step 2 needs max; the original wording "beta rho" is valid only for rho >= 1).
Monotonicity: A, beta increase in a, and the RHS increases in A and q, so a = a_max gives a bound uniform in xi.

## Lemma 3 (exact tail, sharp; recommended). For every rho > 0 with q := beta*rho < 1 (no rho >= 1 needed) and w >= 0:
  h_j = (A^3 beta^{|j|}/2) [ j^2 + 3A|j| + C ],   C = 2(1+4beta^2+beta^4)/(1-beta^2)^2,
  h_tail(w) = A^3 [ S2 + 3A S1 + C S0 ]   (EQUALITY), m = w+1,
  S0 = q^m/(1-q),  S1 = q^m [ m/(1-q) + q/(1-q)^2 ],  S2 = q^m [ m^2/(1-q) + (2m+1)q/(1-q)^2 + 2q^2/(1-q)^3 ].
Proof. 1/Th^3 = g(z) = ((1+beta^2) z/((1-beta z)(z-beta)))^3. For j >= 0, h_j = (1/2 pi i) oint_{|z|=1} g z^{j-1} dz; the integrand's only pole in |z|<1 is the triple pole z = beta (z^{j+2} is analytic). Residue = (1/2) d^2/dz^2 [ (1+beta^2)^3 z^{j+2}/(1-beta z)^3 ] at z=beta; evaluated symbolically (mid_ht_exact.py) it equals the stated formula, using (1+beta^2)/(1-beta^2) = A. h_{-j} = h_j by evenness. Tail: 2 Sum_{j>=m} h_j rho^j, with the standard sums Sum_{j>=m} j^k q^j (k=0,1,2) as written (check at m=0: S2 = q(1+q)/(1-q)^3). QED.
Checks (VERIFIED, not proof): h_0,h_1,h_5,h_20 match FFT to 1e-13 at beta=0.72395; exact tail matches FFT table of MID_MIXED_SCALING at w = 30, 60, 100.
Rigour note: in an actual certificate evaluate A, beta, q, S_k in interval arithmetic (outward rounding); formula has no cancellation (all terms positive).

## w(R, target)
Worst case a = 1 - R^{-1/2}/4. Then 1-a^2 = delta(2-delta), A = (delta(2-delta))^{-1/2} ~ sqrt2 R^{1/4}, beta = (1-sqrt(delta(2-delta)))/(1-delta), 1-beta ~ sqrt(2 delta) = R^{-1/4}/sqrt2.
Crude (Lemma 2): with K = 6A^3(1+q)^2/(1-q)^3,
  w_crude(R,tau) = 3 * max(0, ceil( ln(K/tau)/ln(1/q) ) - 1)   (then floor(w/3)+1 = m0 exactly).
  Asymptotically w ~ 3 sqrt2 R^{1/4} ln(K/tau), K ~ 6 (2 R^{1/2})^{3/2}... i.e. K = O(R^{3/2}).
Sharp (Lemma 3): w_sharp(R,tau) = min{ w >= 0 : A^3[S2+3A S1+C S0](w) <= tau } — monotone decreasing in w, so a direct scan; asymptotically w ~ sqrt2 R^{1/4} ln(R^{3/2}/tau) (a factor 3 smaller than crude).
Values at rho = 1 (tot = 1/delta^3 = 64 R^{3/2}; relative = tau/tot):
| R | a | A | beta | rel 1e-2 crude/sharp | rel 1e-10 crude/sharp | abs 1e-10 crude/sharp |
|---|---|---|---|---|---|---|
| 25 | 0.95 | 3.2026 | 0.72395 | 54 / 22 | 225 / 86 | 306 / 115 |
| 100 | 0.975 | 4.5004 | 0.79774 | 75 / 31 | 321 / 123 | 468 / 175 |
| 400 | 0.9875 | 6.3444 | 0.85304 | 108 / 44 | 456 / 175 | 702 / 262 |
(these w values are evaluations of the proved formulas in floating point; they are VERIFIED to ~1e-12 relative, not interval-certified.)
Consequence for MID_MIXED_SCALING §4: its "w ~ 30-60 for c^#, w ~ 100-150 for Q F(xbar)" is CONFIRMED by the sharp bound (R <= 100); the crude Lemma 2 would need ~2.5-3x larger w. Recommend Lemma 3 in the certificate.

## Status
PROVED: Lemma 1, Lemma 2 (constant 6, with q = beta*max(rho,1)), Lemma 3 (exact, symbolic residue + closed sums), monotonicity in a, formulas for w(R,tau).
VERIFIED (seconds): coefficient and tail agreement with FFT; w table.
REMAINS: interval-arithmetic evaluation inside the certificate code (trivial, closed form); the xi-dependence enters only through a(xi) <= a_max (covered by monotonicity); rho_phi used must satisfy beta(a_max) rho_phi < 1, i.e. rho_phi < 1/beta = 1.381 (R=25), 1.254 (R=100).
