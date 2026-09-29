# ASM_WA_REBOUND: ||A|| under the capped weight What, the e-row, the Z-margin, and the cone lemma (asm-wres-A-rebound, prefix asm_wA_)
Pure math. The only thing run was asm_wA_numbers.py (closed-form arithmetic, <1 s). No MORNING_RUNS entry.
Notation: s(x) = r - x1 >= 0; q(s) = 1 + min(s,h); What^2 = (1+r) q(s); W^2 = (1+r)(1+s); rho(x) = (1+r)^{1/2}.
Convention (fixes E1): X and Y BOTH use What, with the same per-component exponents as ASM_YNORM (X: p_i <= 3, e has p=1; Y: p=3).

## 1. Downstream-cone lemma (closes E4) [PROVED]
Define the downstream parabolic region P(y) = {x : s(x) <= s(y)}. Its boundary is the confocal parabola through y, focus at 0, opening in +x1.
(a) P(y) contains the ray y + t e1, t >= 0: d/dt s = x1/r - 1 <= 0.
(b) q is nondecreasing, so for x in P(y): q(s_x) <= q(s_y), and What(x)/What(y) <= ((1+r_x)/(1+r_y))^{1/2} <= ((1+R)/(1+r_y))^{1/2}.
    This is exactly the ASM_WRES section 4 claim, now proved, with the cone made precise as P(y).
(c) For ANY x, y: q(s_x)/q(s_y) <= min(1+h, max(1,(1+s_x)/(1+s_y))). (Case check: s_y >= h gives 1; s_y < h <= s_x gives (1+h)/(1+s_y) <= (1+s_x)/(1+s_y); s_x < h is equality.)
    So the What kernel ratio never exceeds the W kernel ratio, and the upstream/lateral leakage costs at most (1+h)^{1/2} per power (1.41 at h=1). Under W the same leakage can cost (1+2R)^{1/2} = 14.2.
(d) Mixed exponents a <= b (X exponent <= Y exponent): What(x)^a / What(y)^b <= rho(x)^a/rho(y)^b * q(s_x)^{a/2} q(s_y)^{-b/2}, and for x in P(y) the last factor is <= 1. Outside P(y) it is <= (1+h)^{a/2}.
(e) (E3 smoothing) q_tanh(s) = 1 + h tanh(s/h) is also nondecreasing with 1 <= q_tanh <= q. (a)-(d) hold verbatim, and the weight is C^infinity away from r=0.

## 2. ||A|| transfer [PROVED; numbers ESTIMATED]
(i) Norm equivalence: rho <= What <= (1+h)^{1/2} rho. Hence, for any linear A,
    ||A||_What <= (1+h)^{3/2} ||A||_rho  and  ||A||_rho <= (1+h)^{3/2} ||A||_What.   (1+h)^{3/2} = 2.83 (h=1), 1.84 (h=0.5).
    So the What problem is the radial-weight problem up to a factor 2.83.
(ii) Kernel-majorized parts (|Ay(x)| <= integral of k(x,y)|y(y)|, e.g. the Oseen/transport solution operators): split k = k_down (x in P(y)) + k_up. By 1(d),
    ||A||_What <= ||A_down||_rho + (1+h)^{3/2} ||A_up||_rho,  where k_up carries the upstream factor e^{-(s_y - s_x)/(2nu)} type decay.
(iii) NO rigorous transfer from W: ||A||_W and ||A||_rho are not comparable in general. The only generic bound is ||A||_What <= kappa^3 ||A||_W with kappa^3 = ((1+2R)/(1+h))^{3/2} = 1.0e3 (h=1), which is useless.
    Also, the 150 itself (=2a/(1-theta), a=75) was never a bound (ASSEMBLY_LOG E3: a=75 unsupported). STATUS: ||A|| = 150 is withdrawn as an input. It survives only as a planning figure:
    PLANNING: ||A||_What <~ 150 if the leakage is negligible (kernel-majorized, 1(ii)); worst case 2.83*150 = 424 (h=1), 1.84*150 = 276 (h=0.5).

## 3. The e-row (e = sup What|om0|, independent X component) [PARTIAL]
- The e-row of A is the k=0 Oseen/flux inverse measured in What^1. The wake is untouched by the cap (s <= h there, What = W), so mu_hat = sup What|ubar - e1| = mu ~ 1.97 (wake deficit).
  The ASM_G1 NEGATIVE therefore transfers unchanged: E_g*mu >> 1, so no Neumann bound. The e-row needs the F1/F2 parametrix (ASM_BOUT), exactly as under W. MISSING, same blocker.
- The upstream part of the e-row is BETTER under What: by 1(c), the leakage factor is <= (1+h)^{1/2} instead of (1+2R)^{1/2}.
- Lemma P cannot supply the e-row (fails uniformly under What; the C_om ~ 30 at R=100 is ESTIMATED only). Keep e independent (ASM_WRES 3b).

## 4. Z-margin recomputed (asm_wA_numbers.py, VERIFIED arithmetic; inputs ESTIMATED)
Condition (1-Z0)^2 > 2 Z2 Y0, Y0 = ||A|| ||F||_Y. Two conventions: Lip<=1 (Z2=||A||, adopted What-Y) and NIGHT_LOG Z2 = 2(C_BS+1)||A|| with C_BS=4.
Max_{r=R} What^3 = 2.87e3 (h=1), 1.86e3 (h=0.5). Required UNWEIGHTED upstream residual:
  h=1,  ||A||=150: Z0=0: 7.7e-9 / 7.7e-10 ; Z0=0.5: 1.9e-9 / 1.9e-10   (Lip1 / CBS4)
  h=1,  ||A||=424: Z0=0: 9.7e-10 / 9.7e-11; Z0=0.5: 2.4e-10 / 2.4e-11
  h=.5, ||A||=276: Z0=0: 3.5e-9 / 3.5e-10 ; Z0=0.5: 8.8e-10 / 8.8e-11
Against the spectral expectation ~1e-10 (ESTIMATED, no xbar exists):
- In the adopted Lip<=1 convention the margin is 2.4x-19x (h=1) even in the worst case 424. OK.
- In the conservative C_BS=4 convention the worst case (h=1, Z0=0.5) FAILS (2.4e-11 < 1e-10). h=0.5 brings it to 0.9x, still marginal.
- Lip<=1 was PROVED in the What-Y (ASM_WRES 3), so C_BS=4 is not needed. The ~2x claim of ASM_WRES is superseded: the margin is >=2.4x (Lip1, worst case), CONDITIONAL on ||A||_rho <~ 150, which is unproved.

## 5. Remains
- An actual bound on ||A||_rho (or ||A_down||_rho + leakage) from a certified inverse. None exists; ||A|| < inf is itself blocked by N5.7/H1.
- The e-row: needs F1/F2 (ASM_BOUT). Same blocker as under W; not created by the cap.
- D3/GALDI constants restated in What: by 2(i) this is at most a factor (1+h)^{p/2} change from a radial-weight restatement, but the constants were not rechecked.
- No MORNING_RUNS entry: no small computation is certain to close any of these gaps.
