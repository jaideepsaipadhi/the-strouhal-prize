# k0c3_LEMMA — C_3 = 2√2 exactly (sup not attained) and explicit slice-L^1 constants of ∇Γ
Item k0wl-C3-sup-proof (prefix k0c3). Pure mathematics. [P] = proved here. No MORNING_RUNS entry.
Sanity check (a few seconds, not saved): quadrature of f and of ||d1Γ(t,·)||_1 agrees with every bound below.

## 1. Lemma C3 [P]
f(x1) := (1+|x1|) ∫_R (1+r)^{-3/2}(1+s)^{-3/2} dx2, with r = |x|, s = r - x1.
**Claim:** f(x1) < 2√2 for every x1, and f(x1) -> 2√2 as x1 -> +∞. So C_3 = sup f = 2√2 and the sup is not attained.

**Key inequality:** (1+r)(1+s) >= 1 + |x1| + x2²/2 for all x (x ≠ 0), strict when x2 ≠ 0.
- Case x1 = a >= 0. Then s = x2²/(r+a) and r+a <= 2r, so r s >= x2²/2. Also 1+r >= 1+a. Hence (1+r)(1+s) = 1+r+s+rs >= (1+a) + s + x2²/2.
- Case x1 = -a < 0. Then s = r + a >= r, so (1+r)(1+s) >= (1+r)² >= 1 + 2r + r² >= 1 + a + x2²/2, using r >= a and r >= |x2|.

**Bound.** Let A = 1+|x1|. Then
f(x1) <= A ∫ (A + x2²/2)^{-3/2} dx2 = ∫ (1+u²/2)^{-3/2} du = √2 ∫ (1+v²)^{-3/2} dv = 2√2
(substitute x2 = √A u, then u = √2 v). The inequality is strict because the key inequality is strict for x2 ≠ 0.
For x1 <= 0 there is the cruder bound f <= ∫(1+r)^{-2} dx2 <= ∫(1+|x2|)^{-2} dx2 = 2. It uses (1+|x1|)(1+s)^{-3/2} <= (1+s)^{-1/2} <= (1+r)^{-1/2}.

**Limit.** Substitute x2 = √A u with a = x1 -> +∞. Then r = a + O(u²) and s = A u²/(r+a) -> u²/2. The integrand A^{3/2}(1+r)^{-3/2}(1+s)^{-3/2} -> (1+u²/2)^{-3/2} pointwise. By the key inequality it is dominated by (1+u²/2)^{-3/2}. Dominated convergence gives f -> 2√2.

**Resolution of the referee flag.** f < 2√2 holds strictly everywhere. So the quadrature value slightly above 2√2 at x1 = 1e6 is quadrature error. A re-check with split intervals at scale √A gives f(1e6) = 2.8284114 < 2.8284271. Other values: f(-5) = 0.152, f(0) = 1, f(1) = 1.739, f(10) = 2.496, f(1e3) = 2.8201.

**Consequence for k0wl §3:** the orbit slice row constant C_3 = 2√2 is now [P], so C_B = max(1, C_3) = 2√2 is [P].

## 2. Slice L^1 constants of ∇Γ [P], all t = z1 ∈ R, all ν > 0
Γ solves ∂1Γ - νΔΓ = δ. Γ = (2πν)^{-1} e^{z1/2ν} K0(|z|/2ν) = ∫_0^∞ H dτ, where H = (4πντ)^{-1} exp(-|z-τe1|²/4ντ). The identity uses ∫_0^∞ τ^{μ-1} e^{-(b/τ+cτ)} dτ = 2(b/c)^{μ/2} K_μ(2√(bc)).

**Bessel facts [P].** From K_μ(x) = ∫_0^∞ e^{-x cosh u} cosh(μu) du, write w = cosh u - 1 and du = dw/√(w(w+2)) <= dw/√(2w). This gives:
- (B0) e^x K0(x) <= √(π/(2x));
- (B1) e^x (K1 - K0)(x) = ∫ e^{-xw} w dw/√(w(w+2)) <= √(π/8) x^{-3/2}.

**(a) d2Γ, exact.** d2H = -(z2/2ντ) H has sign -sign(z2) for every τ, so the Minkowski step is an equality. Since ∫|y| e^{-y²/4ντ} dy = 4ντ:
||d2Γ(t,·)||_{L^1} = ∫_0^∞ 2(4πντ)^{-1} e^{-(t-τ)²/4ντ} dτ = 2Γ(t,0) = (πν)^{-1} e^{t/2ν} K0(|t|/2ν).
By (B0):
- ||d2Γ(t,·)||_1 <= (πν|t|)^{-1/2} = 2(4πν|t|)^{-1/2} for t > 0 (for all t > 0, not only asymptotically);
- ||d2Γ(t,·)||_1 <= (πν|t|)^{-1/2} e^{-|t|/ν} for t < 0.
Both are integrable at t = 0. This upgrades k0wl §0's [E] "2(4πνt)^{-1/2}(1+o(1))" to an exact [P] bound.

**(b) d1Γ, cancellation bound ~ 1/t (t > 0).** d1H = ((τ-t)/2ντ) H. Write H = (4πντ)^{-1/2} E(τ) g_τ(z2), where E = e^{-(t-τ)²/4ντ} and g_τ is the 1-D heat kernel with variance 2ντ and mass 1.
- Cancellation: substitute v = √τ + t/√τ, so dv = (τ-t)/(2τ^{3/2}) dτ and (t-τ)²/τ = v² - 4t. Then ∫_0^∞ (τ-t) τ^{-3/2} E dτ = 0, since v runs ∞ -> 2√t -> ∞. So g_τ may be replaced by g_τ - g_t.
- Heat-kernel difference: ||∂_σ g_σ||_1 = ν||g''||_1 = κ/σ with κ = 2/√(2πe) = 0.48394, and |log x| <= |x-1|/√x. Together these give ||g_τ - g_t||_1 <= κ|τ-t|/√(τt).
- Minkowski then gives ||d1Γ(t,·)||_1 <= (2ν)^{-1}(4πν)^{-1/2} κ t^{-1/2} ∫_0^∞ (τ-t)² τ^{-2} E dτ.
- The last integral equals 4t e^x (K1-K0)(x) with x = t/2ν, by the K_μ formula with μ = 1, 0, -1.
- By (B1), the ν-dependence cancels exactly, giving
  **||d1Γ(t,·)||_{L^1} <= κ/t = 0.48394/t for all t > 0 and all ν.**

**(c) d1Γ, crude bound without cancellation.** Put the absolute value inside and use the same v-substitution:
- t > 0: ||d1Γ(t,·)||_1 <= ν^{-1} e^{t/ν} erfc(√(t/ν)) <= min(1/ν, (πνt)^{-1/2});
- t < 0: ||d1Γ(t,·)||_1 <= ν^{-1} e^{-|t|/ν}, where v = √τ - |t|/√τ is monotone and the integral is exact.
So ||d1Γ(t,·)||_1 is bounded near t = 0. That is better than the O(log) stated in k0wl §0.

**Summary constants** (use in k0wl §2):
- ||d2Γ(t)||_1 <= (πν|t|)^{-1/2}·(1 if t > 0; e^{-|t|/ν} if t < 0);
- ||d1Γ(t)||_1 <= min(κ/t, 1/ν, (πνt)^{-1/2}) for t > 0, and ν^{-1}e^{-|t|/ν} for t < 0.

Sanity check at ν = 1, t = 0.5, 2, 5, 20 (true value vs κ/t): 0.331 vs 0.968, 0.152 vs 0.242, 0.0766 vs 0.0968, 0.0226 vs 0.0242. The bound is asymptotically sharp to within about 7%.

## 3. What remains
- k0wl §2 [E] items other than these kernel constants: the pointwise near-field pieces, the lateral/upstream sector, and the exterior transfer. They are untouched here.
- These slice constants now make the 1-D Beta/Log channel arithmetic of k0wl §2 fully explicit.
- Γ here is the whole-plane Oseen kernel, so everything is [P-model] with respect to the exterior problem.
