# kca_LEMMA.md — B1 arc/line-integral lemma for kcv_LEMMA.md §4 (item kcv2-arc-lemma, prefix kca)
Labels: [P] proved; [P*] proved up to float sup/quadrature (not interval-certified); [E] estimate; [M] missing.
Notation as kcv_LEMMA.md: k=12.5, A1=0.7052, A2=25.56, a=1+|y|, b=1+s(y), s(z)=|z|-z1, R=100.
Target quantity: B1 := sup_x ∫_{Ω_x} 2ρ K(x-y) a(y)^{-3/2} b(y)^{-1/2} dy, Ω_x={1<|y|<R, ρ=|x-y|>a(x)/2}.
Check script: kca_check.py (3 runs of a 2-D Riemann sum, ~5 s total). No MORNING_RUNS entry.

## 0. Result
- **B1 <= 96.0 [P*]** (was 236.8). New far-field total: 15.7 + 5.5 + 96.0 = **117.2 G [P*]** (was 258). Far+near: 117.2+29 = 146 G (74.7 near body -> 192 G).
- **The target B1 <= 40 is NOT attainable for B1 as posed [E]:** a direct quadrature of the B1 integral itself (kernel bound (K), no further majorants) gives 57 at x=(99,0) (36 at 30, 48 at 60). Growth is log^2-like, not log: the weight b(y)^{-1/2} is too weak on the kernel parabola. The ~21 of kcv §0 relies on the true weight b(x)b(y)^{-3/2}, which the B1/B2 split throws away.
- The arc-integral route of kcv §4 cannot fix this: an arc bound C sqrt(rho/k)/r that ignores b(y) integrates to O(sqrt R), and one that keeps b(y) runs into the same log^2 behaviour. I replaced it with a line-by-line rearrangement argument (§2), which has no tangency case at all.

## 1. Fix of kcv §1 radial-density line [P*]
- The A1 part: rho · A1 rho^{-3/2} · c_I sqrt(2pi/(k' rho)) = 0.540 rho^{-1}, NOT rho^{-1/2}. The A2 part is 3.383 rho^{-1/2} (as stated).
- Corrected statement: rho ∫dphi (1+s)K <= 0.540 rho^{-1} + 3.383 rho^{-1/2}.
- Case A (kcv §3): 2^{3/2} a^{-1/2}[0.540 log(a/(2rho0)) + 3.383·2 sqrt(a/2)] <= 2^{3/2}[0.540·0.86 + 4.785] = 14.8 <= 15.7. (sup_a a^{-1/2}log(a/(2rho0)) = 2/sqrt(2 rho0 e^2) = 0.86, attained at a = 2 rho0 e^2 = 5.41 [P].) Bound 15.7 stands.

## 2. The lemma [P except the final number, which is P*]
Step 1 [P]. On Ω_x, rho > a(x)/2 >= 1 (|x|>1), so (K) applies and
  rho K(z) <= e^{-ks}(A1 rho^{-1/2} + A2 s^{1/2}) <= m(s) := e^{-ks}(A1 + A2 s^{1/2}).
Step 2 [P]. Replace m by its nonincreasing majorant m*(s) = sup_{σ>=s} m(σ). m'=0 at sqrt(s*) = u solving 2kA2 u^2 + 2kA1 u - A2 = 0: s* = 0.034849, m*(s)=m(s*)=3.5427 for s<=s*, m*=m for s>=s*. [P; numbers P*]
Step 3 [P]. Drop the constraints |y|>1 and rho>a(x)/2 (integrand >= 0; m* is a majorant of rho K only where (K) holds, but after Step 1 we integrate the explicit function m*(s(x-y)), which is defined everywhere):
  B1(x) <= H(x) := 2 ∫_{|y|<R} m*(s(x-y)) a(y)^{-3/2} b(y)^{-1/2} dy.
Step 4 [P] (removes x2). Fix y1, put t=y2. f(t)=m*(s(x1-y1, x2-t)) is a translate by x2 of the even function F(τ)=m*(s(z1,τ)), nonincreasing in |τ| (s = sqrt(z1²+τ²)-z1 is increasing in |τ|; m* nonincreasing). g(t)=a^{-3/2}b^{-1/2}1_{|y|<R} is even and nonincreasing in |t| (|y| and |y|-y1 increase with |t|). Hardy–Littlewood: ∫F(x2-t)g(t)dt <= ∫F(t)g(t)dt. Hence H(x1,x2) <= H(x1,0).
Step 5 [P] (removes x1). ∂s/∂z1 = z1/|z| - 1 <= 0, so s(x1-y1,y2) is nonincreasing in x1 and m*(s) nondecreasing in x1. Hence H(x1,0) <= H(R,0) for |x|<R.
Step 6 [P*]. H(R,0) = 95.997 (log-polar Riemann sum; 95.9991 / 95.9977 / 95.9969 at 750x3000, 1500x6000, 3000x12000; kca_check.py).
Conclusion: sup_x B1(x) <= 96.0. The sup is taken on the wake axis at |x|=R, and it is uniform in x by Steps 4-5 (no tangency case). Growth in R [E]: H(30)=60.9, H(60)=79.9, H(100)=96.0 (log^2-like).

## 3. Verified vs estimated
- [P]: Steps 1-5 (majorant, monotone envelope, rearrangement, monotonicity in x1), the §1 correction algebra.
- [P*]: s*, m*, H(R,0)=96.0 (float quadrature, converged to 3e-3; not interval-certified). Rest of the total: 15.7 and 5.5 as in kcv (referee-accepted).
- [E]: B1 true ≈ 57 (so B1 <= 40 is impossible); refined-weight value ≈ 28 (below).

## 4. What remains [M]
1. To reach 20-50 the B1/B2 split has to go. Keep the case-B weight 2 rho a(y)^{-3/2} min(b(x) b(y)^{-3/2}, b(y)^{-1/2}) + 2 rho a(y)^{-3/2} s(z) b(y)^{-3/2}, using min(A,B+C) <= min(A,B)+C [P]. The first term has quadrature value 28.4 at x=(99,0) and 2.1 at angle 0.2 [E]. Adding B2 = 5.5 and A = 15.7 gives about 50 in total [E].
   - Obstacle: Step 4 no longer reduces x to the axis, because b(x) is tied to x2. With β=b(x) as a free parameter, the bound F(R,β) rises from 55.7 [P*-type, β=1] toward 96 as β→∞.
   - The off-wake alternative, b(y) >= b(x)-s(z), also fails. It requires the b-free mass 2∫m* a^{-3/2} = 177 [P*], so it wins only when β > ~40.
   - The missing piece is a joint (x2, b(x)) argument, for example a rearrangement that keeps b(x) ≈ 1 + x2²/(2x1).
2. Interval certification of H(R,0) (a single smooth 2-D integral, apart from the |z|->0 corner at y=x) and of s*, m*.
