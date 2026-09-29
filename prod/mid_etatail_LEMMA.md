# mid_etatail_LEMMA — |m|>=3 tail of eta_coup,k (middle item mid-etacoup-tail). Pure math, nothing run. No MORNING_RUNS entry.
Builds on ASM_ETACOUP §1-2 (Lemma, constants M0_k, M1_k, S_k; W-weights of ASM_THEOREM §8.4) and mid_etam1_LEMMA (proof is m-independent).

## Setting
Harmonic weights nu_k = rho^{|k|}(1+|k|) (ASM_THEOREM §8.3), rho >= 1. Per-harmonic seminorms of xbar (W-convention, §8.4):
  a_m := sup_{R^2\D} W|vbar_m|,  b_m := sup W^2|grad omegabar_m|.   ||xbar||_X >= sum_m nu_m (a_m + b_m).
Tail of the X-norm: T_3(xbar) := sum_{|m|>=3} nu_m (a_m + b_m).
Row factor w_{k,m} = nu_k / nu_{k-m}.

## Lemma T (PROVED)
For every k >= 1, R > 0:
  sum_{|m|>=3} w_{k,m} [ (M1_k+S_k) A_m + M0_k G_m ]  <=  C_k(R) * T_3(xbar),
  C_k(R) := max{ M0_k(R), (M1_k(R)+S_k(R)) / sqrt(1+R) }.
(for the column j=k-m=0, i.e. m=k>=3, the admissible non-divergence form of ASM_ETACOUP line 27 is used: M0_k*sup W|vbar_m| in place of (M1+S)A^{(1)}.)

Proof.
(1) Weight ratio. |k| <= |k-m| + |m| and 1+|k| <= (1+|k-m|)(1+|m|), rho>=1, so w_{k,m} <= rho^{|m|}(1+|m|) = nu_m.
(2) Advection data, column j != 0 (p = 3): A_m = sup_{r>=R}|vbar_m| <= a_m / inf_{r>=R} W <= a_m/sqrt(1+R), since W = sqrt(1+r)sqrt(1+s) >= sqrt(1+r).
(3) Column j = 0 (m = k): W^3|vbar_m||grad h_{omega,0}| <= (W|vbar_m|)(W^2|grad h_{omega,0}|) <= a_m ||h||, and the source is then
    bounded exactly like the stretching term of ASM_ETACOUP §2(iv) (kernel modulus (i) + transfer (iii)) with constant M0_k. So the term is <= M0_k a_m.
    (A^{(1)} = sup W^2|vbar_m| is NOT controlled by X; this is why the non-divergence form is mandatory here.)
(4) Stretching: G_m = sup_{r>=R} W^2|grad omegabar_m| <= b_m.
(5) Hence each m-term <= nu_m [max(M0_k,(M1_k+S_k)/sqrt(1+R)) a_m + M0_k b_m] <= C_k nu_m (a_m+b_m). Sum over |m|>=3 (both signs). QED
The Lemma of ASM_ETACOUP applies to each m unchanged (mid_etam1: the proof uses only div vbar_m = 0), and the m-series converges
absolutely by (5) because T_3 <= ||xbar||_X < inf; so interchanging the (finite, for Galerkin xbar) sum with the kernel convolution is legitimate.

## Constant to add to eta_coup,k
  eta_coup,k  +=  C_k(R) * T_3(xbar),     C_k = M0_k in every tabulated case:
| R | k | M0_k | (M1+S)/sqrt(1+R) | C_k |
|---|---|---|---|---|
| 200 | 1 | 490 | 580/14.18 = 40.9 | 490 |
| 200 | 2 | 61.5 | 215.5/14.18 = 15.2 | 61.5 |
| 200 | 3 | 23.4 | 131.4/14.18 = 9.3 | 23.4 |
| 200 | 4 | 12.5 | 95.9/14.18 = 6.8 | 12.5 |
| 200 | 8 | 3.06 | 48.0/14.18 = 3.4 | 3.4 |
| 100 | 1 | 909 | 786/10.05 = 78.2 | 909 |
(M0,M1,S are ASM_ETACOUP FLOATING quadrature values — not interval; C_k is exact given them.)
T_3(xbar) = sum_{3<=|m|<=K} nu_m(a_m+b_m) is a FINITE sum for a Galerkin xbar (|k|<=K); it can be sharpened to the r>=R sups
(a_m^R, b_m^R) in place of global sups, with the same proof. Budget: contribution <= eps needs T_3 <= eps/C_1, e.g. eps=0.01, R=200 -> T_3 <= 2.0e-5.
Variant: with weights nu_k = rho^{|k|} only (no 1+|k|), replace nu_m by rho^{|m|} throughout; same C_k.

## Caveats
- Row-sum form as posed (w_{k,m} = nu_k/nu_{k-m}); for the l^1-in-k operator norm one needs column sums sup_j sum_k (nu_k/nu_j)||T_kj||: the same
  bound (1) holds per entry, giving sup_j sum_{|m|>=3} C_{j+m} nu_m(...) <= (sup_k C_k) T_3 = C_1 T_3 (C_k decreasing in the table; uniformity in k is
  NOT proved in ASM_ETACOUP — inherited caveat).
- Weight convention: proved in the W-convention (ASM_ETACOUP/§8.4). If X uses Ŵ^2=(1+r)(1+min(s,1)) (ASM_NORM/ASM_YNORM), step (2) still holds
  (Ŵ >= sqrt(1+r)), but step (4) fails as written (W^2/Ŵ^2 unbounded upstream); the whole ETACOUP Lemma would need redoing in Ŵ (transfer (iii) survives,
  since min(s,1) is subadditive). Not done.
- Inherits the whole-plane-model scope caveat of ASM_ETACOUP (no DtN/no-slip correction factor).
- T_3(xbar) not measured (xbar not certified yet). Value: UNDECIDED; indicative only once forward team supplies per-harmonic seminorms.
