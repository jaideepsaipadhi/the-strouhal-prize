# wal_WEIGHT.md — wake-anisotropic weight for Lip_ell (item wake-aniso-weight-lipell, prefix wal)
Math only. There was one float check of a few seconds (nested scipy quad of W^{-p} over the strip and its complement, p=2,3,4, R=100 and 1e4). No MORNING_RUNS entry was added.
Labels: [P] proved; [P*] proved up to float quadrature; [E] estimate/heuristic; [M] missing.
Notation (k0g/kpw): W=sqrt(1+r)sqrt(1+s), s=r-x, x=y1, D={1<r<R}. Wake strip S={x>0, y2^2<2x}; C=D\S.
Target: V := ∫_D |u2 ω'| for k=0×k=0, the volume part of Lip_ell (kpw §4).

## 1. I2 recheck [P, P*]
- I2(R) = ∫_1^R 2π r/((1+r)sqrt(1+2r)) dr. The integrand is 2π(2r)^{-1/2}(1+O(1/r)), and d/dr (2r)^{1/2} = (2r)^{-1/2}. So **I2 ~ 2π sqrt(2R)** [P]. kpw §2 says π sqrt(2R); **that is wrong by a factor 2**.
- Check [P*]: I2(100) = 72.50 (2π sqrt(2R) = 88.9); I2(1e4) = 871.2 (888.6). The offset is O(1)-bounded (about -17).
- Where π sqrt(2R) comes from [P]: asymptotically the strip S and the complement C each carry exactly half. Near the axis, S is |θ| < θ0 ≈ sqrt(2/r), and ∫ dθ/(1+rθ^2/2) splits at arctan(1) = π/4 of π/2. Floats: S 36.6 / C 35.9 at R=100, and 436.0 / 435.2 at R=1e4.

## 2. The proposed weight (strip only) does NOT give R-uniformity [P]
Norm A: N(u) = max(sup_D W|u|, sup_S W^2|u2_0|), and the same for ω_0. Outside S the current weights W^1 are kept.
- Inside S: |u2 ω'| <= N N' W^{-3}, or W^{-4} if both carry W^2.
  - ∫_S W^{-4} <= ∫_0^∞ 2sqrt(2x)(1+x)^{-2} dx = sqrt2·π = 4.44, since r >= x. This is **R-uniform** [P]. Float value: 1.94 (R=100), 2.27 (R=1e4).
  - ∫_S W^{-3} ~ 2 log R [P*: 7.22 → 16.4]. This is the case with only one W^2 factor.
- On C: |u2 ω'| <= N N' W^{-2}, and **∫_C W^{-2} ~ π sqrt(2R)** (§1). This is sharp for W^1×W^1 data (take u2, ω' = W^{-1} on C) [P].
- Conclusion [P]: with "W^2 in the strip, current weights outside", V is still O(sqrt R), with half of the old constant. The reason is that the sqrt R mass of W^{-2} lives on the whole parabolic scale s = O(1)... O(r). It is not concentrated in |y| < sqrt(2x).
  - Precise statement: ∫_{θ0<|θ|} dθ/(1+rθ^2/2)^{1+γ} ~ c_γ r^{-1/2} for every γ >= 0. So **no s-dependent weight outside S helps; only an extra power of r does.**

## 3. The weight that works (up to log R): W^2 on u2_0 globally [P for the bound, given the norm]
Norm B: n_0(u) includes sup_D W^2|u2_0|, and ω_0 keeps W^1.
- V <= sup W^2|u2| · sup W|ω'| · M3, with M3 = ∫_D W^{-3} [P].
- M3(100) = 10.64 [P*, agrees with k0g]; M3(1e4) = 23.6. **M3 ~ 2 sqrt2 log R** [P]: the angular integral is (1+r)^{-3/2}·2sqrt(2/r)(1+o(1)), using ∫(1+t^2)^{-3/2} dt = 2. The float slope is 2.83 per unit of ln R.
- Symmetrised: **Lip_ell(volume) <= 2 M3 = 21.3 at R=100** [P*], against 2·I2 = 145. Growth: log R instead of sqrt R.
- Fully R-uniform (W^{-4}, <= 2π + 2.5) needs both factors at W^2. That is impossible for ω_0 (§4).
- Physical consistency [E]: with M=0 (Fix(S)), u_0 off-wake is dipole-like, |u| ~ r^{-2}, and W^2 ~ r(1+s) ~ r^2. In the wake, u2 ~ x^{-1} with W^2 ~ x. So W^2|u2_0| = O(1) for the true orbit, and Norm B does not exclude it.

## 4. Does the k0g inverse map W^3 data into Norm B?
- **ω_0 at W^2 in S: NO** [E, with an explicit mechanism]. Take data g = G W^{-3} sign(y2) on S. It has lateral mass about ξ^{-1} per unit length. Oseen transport-diffusion gives ω(x, O(sqrt x)) ~ ν^{-1/2} ∫_1^x ξ^{-1}(x-ξ)^{-1/2} dξ ~ x^{-1/2} log x. So W^2|ω_0| ~ sqrt x log x → ∞. This matches k0g §3 ("ω_0 only W^1·log"). **The ω-variant of the requested weight is not reachable from W^3 data.**
- **u2_0 at W^2: plausible, not proved.**
  - Near field [P]: k0g §2 gives W|ω_near| <= (κ^3/2)W^{-2}G, i.e. W^3|ω_near| <= 4G (10.3G near the body). Its Biot–Savart contribution to u2 is local. The W^2 bound follows with a Lemma-W constant, but it has not been written out [M, routine].
  - Far field [E]: ψ_0 in the wake ~ ∫ω dy ~ log x (deficit flux). With ell = 0 (the A_⊥ part, kpw §4) the leading x-independent part cancels, and u2 = -∂_x ψ ~ x^{-1} log x. So sup W^2|u2_0| <= c_u G log R, with **c_u = O(1)-O(10) [E], i.e. about 5-50 at R=100** (the same log R as the k0g far field, 4 log R ≈ 20). On the Psi_D mode, u2 ~ x^{-1} exactly (Oseenlet), so W^2|u2| = O(1) [E, closed-form checkable].
  - Rigorous version [M]: this is exactly the KNP-type anisotropic lemma of k0g §7.1, applied to the Biot–Savart velocity (or directly to the Oseen velocity tensor, which decays as x^{-1/2}e^{-ks} in the wake and r^{-1} off it) instead of to grad ω. No rigorous constant exists yet. The crude kernel route (no wake geometry) gives W_max·(k0g far-field 352G-type) ~ 1e4-1e5, which is useless.
- **Resulting constant (conditional):** Lip_ell(volume) <= 2 M3 = 21.3 [P*] in Norm B. The price is that the u2_0 row of ||A_⊥||_{Y->X} grows by the factor c_u ~ log R [E]/[M]. So **Z2's volume Lip_ell part is O(log R) ≈ 21 at R=100 [P* given Norm B], and the A-row feeding Norm B is [E] ~ 5-50.** The product ||A||·Lip is therefore log^2 R at worst, against the old sqrt R·(...).

## 5. Verdict
- The requested strip-only weight: R-uniform inside S [P], but it fails globally, because the complement C carries π sqrt(2R) [P]. Also, its ω-variant is not an image of W^3 data [E].
- The working replacement is W^2 on u2_0 on all of D. It gives Lip_ell(volume) <= 2 M3 ~ 4 sqrt2 log R, = 21.3 at R=100 [P*]. True R-uniformity is not available with ω_0 at W^1 [P: the W^{-3} integral diverges logarithmically].
- kpw §2 fix: I2 ~ 2π sqrt(2R).

## 6. Remains
1. [M] The KNP lemma for sup W^2|u2_0| of the A_⊥ inverse, with an explicit c_u (k0g §7.1, velocity version).
2. [M, routine] The near-field W^2|u2| constant via Lemma W / Biot–Savart.
3. [M] The r=R boundary term of Lip_ell (unchanged from kpw §4). In Norm B it is |∮ y2 u·n ω'| <= 2πR·R·W^{-3}|_{r=R}, which is ~ R^{1/2} in the wake angle only. It must still merge with the DtN rows.
4. [E→P] The closed-form check that the Psi_D mode has W^2|u2| = O(1).
