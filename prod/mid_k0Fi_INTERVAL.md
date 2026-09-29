# mid_k0Fi_INTERVAL -- making C_grad(k=+-1), M1 and the tail of mid_k0F_FNORM rigorous (item mid-k0F-interval, prefix mid_k0Fi_)
Pure math plus float previews of a few seconds. The rigorous (interval) evaluation is PROPOSED in MORNING_RUNS and was NOT run
(only a 3-s smoke test on a coarse grid, which gives valid but loose bounds). Notation as in mid_k0F_FNORM. Scope: whole plane, k=+-1, Omega=0.38249 taken as exact.

## 1. What was non-rigorous (referee caveat C1) and how each piece is replaced
1. S(l): sup over d on a float grid -> Lemma S (analytic sup, rigorous cell majorant).
2. rho-integrals by scipy quad truncated at 2.5e4 -> upper Darboux sums with factor-wise monotone majorants + closed-form ends (Lemmas E0, T).
3. N(l) by quad -> upper Darboux sums (integrand factors monotone).
4. Tail L>6e4 used M1 from quad -> M1 now a rigorous upper sum; A-tail by Lemma TA.
All four are evaluated in mid_k0Fi_cert.py with mpmath.iv (outward rounding), no quadrature anywhere.

## 2. Lemmas [PROVED]
Monotone-factor principle: if F = prod f_i with each f_i >= 0 monotone on [u,v], then sup_[u,v] F <= prod f_i(end where f_i is larger), and int_u^v F w <= (v-u) sup F * w(u) for w >= 0 decreasing. P_hand = pref*rho^{1/2}e^{-delta rho}br(rho), pref=(2 pi nu)^{-1}sqrt(pi/2b); br is a sum of products of: rho^{-1} and c=1+1/(2b rho) (decreasing), Ang(p,rho)=min(2pi(2rho)^p [inc], G_p pi/sqrt(2a rho) [dec]) <= min(inc(v),dec(u)). All weights w used (U, B, M1) are decreasing in rho. Hence every cell bound is rigorous.
- Lemma E0 (rho in [0,eps], eps=1e-6): with Ang<=2pi(2rho)^p, rho*br(rho) is a sum of products of increasing nonnegative functions, so rho*br <= its value at eps =: Cs/pref; P_hand <= Cs rho^{-1/2}; int_0^eps P w <= 2Cs sqrt(eps) w(0). (Value 0.0269.)
- Lemma T (rho >= Rc = 2.5e4): with the decreasing Ang branch, rho^{1/2}Ang_p <= G_p pi/sqrt(2a) and all remaining factors decrease, so P_hand <= Kt e^{-delta rho}, Kt = value at Rc; int_Rc^inf P w <= w(Rc) Kt e^{-delta Rc}/delta = 4.2e-62 * w(Rc). This bounds the rho-truncation analytically.
- Lemma S: for fixed d the bound (ii) is decreasing in rho (factors rho^{-1/2}, e^{-delta rho}, 1/rho, d/rho, sqrt(d/rho), c all decrease), so S(l) <= pref l^{-1/2}e^{-delta l} sup_{d>=0} g(d), g = e^{-ad}(1+d)(al0+al1 d+al2 sqrt d), al0=a/(2bl)+kappa'c, al1=a/l, al2=|beta|c sqrt(2/l) (d ranges over all of [0,inf), which covers d<=2rho for every rho>=l). For d>=1, (log g)' <= -a + 1/(1+d) + 1/d + 1/(2d) <= -12.5+2 < 0, so the sup is attained on [0,1] and is bounded by max over 2000 cells of e^{-a d_j}(1+d_{j+1})(al0+al1 d_{j+1}+al2 sqrt(d_{j+1})) (loss <= e^{a/2000}=1.006). A fully closed-form alternative (sum of separate sups (p/(ea))^p) is also valid but 22% looser (C_grad preview 475 at 60 brackets).
- Lemma N: N(l) <= cumulative upper sum of 2pi r(1+r)^{-3/2} min(1, asinh sqrt(2r)/sqrt(2r)) (r at right end, the other two decreasing factors at left end), taken at the first grid edge >= l (N increasing in l).
- Lemma TA (L >= Lm = 6e4): B(L) <= 2^{3/2}(1+L)^{-1/2} M1 <= 2^{3/2}M1/sqrt(1+Lm), since (1+L)(1+L/2)^{-3/2} <= 2^{3/2}(1+L)^{-1/2}. A(L) <= (1+L) S(L/2) 4pi sqrt(1+L/2) (N(l) <= 2pi*2(sqrt(1+l)-1)); the L-dependence (1+L)(L/2)^{-1/2}(1+L/2)^{1/2}e^{-delta L/2} x (decreasing sup g) has log-derivative <= 1/(1+L)+1/(2+L)-delta/2 < 0 for L > 700, so A(L) <= its value at Lm.
- L-brackets: unchanged from mid_k0F (min(U, B+A), monotone in L), now with 300 geometric brackets on [7,6e4] plus [0,0.5,1,2,3,5,7].

## 3. Numbers
FLOAT PREVIEW of the exact same arithmetic (python3 mid_k0Fi_cert.py float 3000 300; 0.2 s) -- NOT yet rigorous:
- C_grad(k=+-1) <= 404.0 on L<6e4 (worst bracket L in [208.1, 214.5]); 60 brackets give 475, 1000 give 393.
- M1 <= 343.04 (end pieces: head 0.0269, rho>Rc 4.2e-62).
- Tail L>6e4: B <= 3.961, A <= 2.9e-71.
- So C_grad(+-1) <= max(404.0, 3.97) = 404.0, below the 467 used in the budget.
iv smoke test (100 cells, 8 brackets, 3 s): runs cleanly; gives valid-but-loose C_grad <= 2010, M1 <= 435 (coarse grid).
Expected rigorous result (PROPOSED run): the iv upper endpoints agree with the float preview to ~1e-12 relative: C_grad <= 404.03, M1 <= 343.04, tail <= 3.97.

## 4. Status
- PROVED: Lemmas E0, T, S, N, TA; the full C_grad bound is now a finite interval-evaluable expression with no quadrature and no truncation gap.
- VERIFIED (float preview only): 404.0 / 343.0 / 3.96.
- RIGOROUS number: pending the PROPOSED MORNING_RUNS entry mid_k0Fi_cert (about 5 min, 1 CPU).
- Remains: Omega must enter as the orbit's certified interval (delta ~ Omega^2; a one-line change C('0.38249') -> iv.mpf([lo,hi]); all formulas are monotone-safe in iv). Whole plane only (C3 unchanged); |k|>=2 not tabulated (C5); j-harmonic truncation of Lemma 1 (C2) not addressed here.
