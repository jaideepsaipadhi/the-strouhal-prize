# mid_k0F2_KMONO -- C_grad for |k|>=2 (item mid-k0F-k2, prefix mid_k0F2_)
Scope: the whole-plane kernel, as in mid_k0F_FNORM. Notation is the same: nu=0.04, a=12.5, kappa=|k|*Omega, beta^2=a^2+i kappa/nu, b=Re beta, delta=b-a, kappa'=|beta-a|. The case k<0 is the complex conjugate of k>0 and has the same bounds.

## 0. The pointwise monotonicity claim is FALSE for the hand bound (so "C_grad(|k|>=2) <= C_grad(1) by monotonicity" cannot be proved that way)
In bound (ii), the prefactor e^{-delta rho} b^{-1/2} decreases in k. But kappa' (about kappa) and |beta| INCREASE in k.
Take rho=1, d=0. The bracket is a/(2b) + kappa'(1+1/2b): it is 0.897 at k=1 and 1.294 at k=2. The ratio of the full bounds is k2/k1 = 1.41 > 1.
So P_hand(rho,k) is not monotone in k pointwise. Any proof has to be per-k or asymptotic. We do both.

## 1. Lemma U (explicit k-uniform bound, all k >= 8; PROVED by hand)
Facts:
- |beta|^4 = a^4 + kappa^2/nu^2 and b^2 = (|beta|^2 + a^2)/2. Hence b and delta increase in k, delta/b = 1 - a/b increases, and |beta| <= sqrt2 * b.
- Also a/b <= 1 and kappa' <= |beta|.

(a) M1 bound. Use Ang(p) <= 2pi(2rho)^p in (ii). This gives
  P_hand <= nu^{-1} sqrt(pi/2b) e^{-delta rho}(1+2rho)[(3sqrt2 b + 2a) rho^{1/2} + 2.63 rho^{-1/2}],
where 2.63 >= 1/2 + 3/sqrt2 absorbs c = 1 + 1/(2b rho). Integrating with Gamma functions:
  M1(k) <= M1b(k) := nu^{-1} sqrt(pi/2b)[(3sqrt2 b + 2a)(G(3/2)delta^{-3/2} + 2G(5/2)delta^{-5/2}) + 2.63(G(1/2)delta^{-1/2} + 2G(3/2)delta^{-3/2})].
Each term is a product of factors that decrease in k (b^{1/2}delta^{-3/2} = (b/delta)^{3/2} b^{-1}, and so on). So M1b is decreasing in k.

(b) Region A for L >= 1 (l = L/2 >= 1/2). Use the elementary suprema with a = 12.5:
- sup_{d>=0} e^{-ad}(1+d) = 1
- sup e^{-ad} d(1+d) <= 0.033
- sup e^{-ad} d^{1/2}(1+d) <= 0.131
Also c <= 1.08 and sqrt(2/l) <= 2. These give
  S(l) <= (2 pi nu)^{-1} sqrt(pi/2bl) e^{-delta l}(1.83 + 1.37|beta|).
We also have N(l) <= 4pi sqrt(1+l) and 1+L <= 2(1+l). The function l -> (1+l)^{3/2} l^{-1/2} e^{-delta l} decreases on l >= 1/2 once delta >= 0.268, which holds for all k >= 8. Hence
  A(L) <= Ab(k) := (4/nu) sqrt(pi/2b) * 2.598 e^{-delta/2} (1.83 + 1.37 sqrt2 b).
Ab is decreasing in k, because b^{1/2}e^{-b/2} decreases for b > 1.

(c) Assembling the bound:
- For L <= 1, U(L) <= 2 M1, since the weight is <= 1+L.
- For L >= 1, B(L) <= M1 * sup m <= 1.089 M1, since (1+L)(1+L/2)^{-3/2} has its maximum 2/1.5^{1.5} at L = 1.
Therefore
  **C_grad(k) <= D(k) := max(2 M1b, 1.089 M1b + Ab)**, and D is DECREASING in k for k >= 8 (proved, factor-wise).
This also covers every L, including L > 6e4, so no separate tail estimate is needed.
Values of D(k) (float evaluation of a closed form, mid_k0F2_uniform.py, under 1 s):
- k=40: 461
- k=64: 142
- k=128: about 50
- k=1000: about 10
- D(k) -> 0 like 1/(nu|beta|).
**Hence C_grad(|k|) <= 461 < 467 for all |k| >= 40, and C_grad(|k|) <= 142 for |k| >= 64.** D(k) decays only like k^{-1/2}.

## 2. Per-k table, 2 <= k <= 40 (float mode of the mid_k0Fi_cert majorant, mid_k0F2_table.py)
The table substitutes k into an exec'd copy of mid_k0Fi_cert.py; the original file is untouched.

Upper bound on C_grad over L < 6e4, followed by the tail bound B for L > 6e4:

| k | C_grad bound | tail B |
|---|---|---|
| 1 | 404.0 | 3.96 |
| 2 | 261.6 | 2.13 |
| 3 | 206.1 | 1.51 |
| 4 | 202.5 | |
| 5 | 195.6 | |
| 6 | 186.6 | |
| 8 | 165.6 | |
| 10 | 144.0 | |
| 12 | 123.7 | |
| 16 | 103.6 | |
| 20 | 90.4 | |
| 25 | 76.9 | |
| 30 | 66.0 | |
| 35 | 57.5 | |
| 40 | 50.8 | 0.27 |

For k = 4 to 40 the tail B lies between 1.19 and 0.27.
The values are strictly decreasing over the whole range 1..40, although this is observed rather than proved. The k=1 column matches mid_k0Fi (404.03).

## 3. Result
- sup_{k != 0} C_grad(k) = C_grad(+-1) holds under these conditions:
  - k = 1..39 are covered by the table in §2;
  - k >= 40 is covered by Lemma U: D(40) = 461 exceeds the k=1 table value 404, but not the FNORM value 467.
- Honest statement:
  - sup_{|k|>=2} C_grad(k) <= max(261.6 [table, k=2], 461 [Lemma U, k>=40]) = 461 <= 467 = the FNORM k=1 constant.
  - Using the table up to k=64 (a 3-s extension) would give sup_{|k|>=2} = 261.6 < C_grad(1).
- Status:
  - PROVED: the non-monotonicity of the pointwise bound (§0), Lemma U, and the monotonicity of D in k.
  - FLOAT: the D values (closed form, evaluated in float) and the per-k table.
  - The table is rigorous only once the mid_k0Fi lemmas S, E0, T, TA are checked for general k. Their proofs are written at k=1: they use delta, b, kappa' only through factor-monotone majorants. Lemma S's claim "sup over d on [0,1]" and Lemma TA's claim "A decreasing for L > 700" must be rechecked for k <= 40.
  - No MORNING_RUNS entry: the iv run for k in 2..40 would need those rechecks first.
