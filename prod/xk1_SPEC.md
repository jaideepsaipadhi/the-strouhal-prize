# xk1_SPEC: k=1 psi-row moments for high |m| (replacement for xrow_SPEC §2.2)

Item: psi-rows-k1-high (prefix xk1). This is mathematics only. No existing file was modified. No MORNING_RUNS entry is proposed.
Files: xk1_SPEC.md (this file), xk1_check.py (a verification that runs in seconds).
Conventions are those of xrow_SPEC §0: nu = 2/Re, lam = 1/(2nu), lam_e = i k Om, and
  Mt_m := R^{|m|} M_m,   M_m = ∫_{r>R} omega^ext zeta_m dA.
Numbers are for Re = 50, R = 100, k = 1 and Om = 0.38249 unless stated. Then a := k Om R = 38.25 and kappa := k Om.

## 0. Diagnosis: why the recursion cannot be fixed on its own
- (P*) fixes M_0. For each sign of m it then leaves exactly one free constant, say M_1.
- The homogeneous solution Mt^h_n ∝ (-lam_e R)^{n-1}/(n-1)! is the minimal one.
- Every scheme that uses only the B_n therefore has an error proportional to one number. Starting backward at N gives E_m = Π_{j=m}^{N-1}(j/(lam_e R)) · Mt_N exactly (with its sign).
- For m = 16 the factor Π is at least 1.6e-4 for every N. The minimum is at N ≈ a.
- An asymptotic start value Mt_N does not help either:
  - the integration-by-parts or Taylor series for Mt_N needs radial derivatives that grow like (2 lam)^p;
  - convective coupling (lam R = 1250) spreads trace mode j over all modes up to ~beta.
  - So Mt_N is not ≈ R^2 omega_N(R)/(N-2) for any usable N. [PROVED for the first point; the second is a heuristic]
- Conclusion: the recursion needs ONE external anchor per sign of m, computed accurately at the TOP index |m| = Nt/2 = 16. Below the top the recursion runs downward, where it is stable.

## 1. Anchor formula: the Fourier-plane moment kernel [PROVED; VERIFIED]
Setup:
- Let W_m(y) := ∫_{|x|>R} zeta_m(x) G_k(x-y) dA_x, with |m| >= 3, so that zeta_m 1_{r>R} is in L^1.
- The representation omega^ext = -S_k q + D_k omega (xrow §1) and Fubini give
    M_m = ∮_{r=R} [ -q W_m + nu omega d_r W_m ] ds.
- Absolute integrability: |G_k(z)| <= (2 pi nu)^{-1} e^{lam z1} K_0(lam|z|) <= C|z|^{-1/2} for |z| >= 1, using xrow 3.2 with n = 0. Also |grad G| = O(|z|^{-1}) near 0 and O(|z|^{-1/2}) at infinity.
- W_m is C^1 on R^2 (volume potential of an L^1 ∩ L^∞ density), so d_r W_m on r = R is two-sided.

Theorem (Fourier-plane kernel). Write Ĝ(xi) = 1/(nu|xi|^2 + i xi_1 + lam_e), from L G = -delta. Also write s = |xi|, a(s) = nu s^2 + lam_e, w(s) = a sqrt(1 + s^2/a^2) (principal root), and rho(s) = (w - a)/(-i s). Expand on the circle as W_m(R, th) = Σ_j Ŵ_{m,j} e^{ij th}. Then

  Wt_{m,j} := R^{|m|} Ŵ_{m,j}  = (-i)^{|m|} i^j ∫_0^∞ J_{|m|-1}(u) J_j(u)  rho(u/R)^{|m+j|} / w(u/R) du,
  Wt'_{m,j} := R^{|m|} (d_rW)^_{m,j} = (-i)^{|m|} i^j R^{-1} ∫_0^∞ u J_{|m|-1}(u) J_j'(u) rho(u/R)^{|m+j|} / w(u/R) du,

  Mt_m = 2 pi R Σ_j [ -q̂_{-j} Wt_{m,j} + nu omegâ_{-j} Wt'_{m,j} ].        (A)

Proof ingredients:
1. The Fourier transform of zeta_m 1_{r>R} is 2 pi (-i)^{|m|} e^{-i m phi} R^{1-|m|} J_{|m|-1}(sR)/s. This uses the closed integral ∫_x^∞ t^{1-n} J_n dt = x^{1-n} J_{n-1}(x) and J_{-n} = (-1)^n J_n.
2. The angular integral is ∫_0^{2pi} e^{-ip phi}/(a - i s cos phi) d phi = 2 pi rho^{|p|}/w, from the generating function 1/(a + b cos phi) = (a^2 - b^2)^{-1/2}(1 + 2 Σ rho^p cos p phi) with b = -is and |rho| < 1.
3. Jacobi–Anger for e^{i xi·y} on |y| = R.

Branch lemma [PROVED]:
- For s > 0, 1 + s^2/a^2 never lies in (-inf, 0], because Im a^2 = 2 nu kappa s^2 ≠ 0. So w is continuous on (0, ∞).
- |rho| = 1 would force rho + 1/rho = 2kappa/s - 2i nu s to be real, which needs s = 0. Hence |rho| < 1 on the whole axis: it is near 0 as s -> 0 and as s -> ∞.
- The integrand is analytic in a neighbourhood of [0, ∞) except at the branch points of w, where a^2 + s^2 = 0. The relevant one is s* ≈ kappa - i nu kappa^2, which gives u* ≈ 38.25 - 0.585i, at distance 0.585 from the axis.

Verification [VERIFIED, xk1_check.py, < 1 min]:
- Test case: nu = 0.5, R = 2, kappa = 0.38249. This checks the lam_e sign, the ξ_1 sign (odd m) and the rho branch.

| check | (A)-kernel value | exact value | agreement |
|---|---|---|---|
| W_m(0), m = 3 and m = -3 | 0.00086316859021 - 0.01520061522069i | exact radial integral (1/nu)∫ r^{1-m} I_m(lam r) K_0(mu r) dr: 0.00086316859024 - 0.01520061522067i | 2e-12 relative |
| W_m(0), m = 4 | | exact radial integral | 3e-11 relative |
| W_m(x0), x0 = (0.5, 0.3), m = 3 and m = -4, formula generalised to |y| = r0 < R | | brute-force 2D quadrature | about 1e-8, limited by the 2D quadrature truncated at r = 400 |

Magnitudes at R = 100 [ESTIMATE: double-precision trapezoid to u = 2e4, no tail]. The coefficient mapping into Mt_16 is about 2 pi R nu · 1.7 ≈ 43 per unit omegâ_16, versus the crude scale 2 pi R^2/14 ≈ 4500.

| entry | value |
|---|---|
| Wt_{16,-16} | 0.342 - 1.345i |
| Wt'_{16,-16} | 1.678 - 0.302i |
| Wt_{16,-15} | -0.060 - 0.812i |
| Wt_{16,0} | about 0.037 |
| Wt_{16,16} | about 0.028 |

## 2. Scheme: anchor at the top, then recurse downward [PROVED]
For each sign sigma = ±:
1. Compute Mt_{16 sigma} from (A), with the kernel enclosure of §3.
2. For n = 15, 14, ..., 1, use
     Mt_{sigma n} = -R^n B_{sigma n}/lam_e - (n/(lam_e R)) Mt_{sigma(n+1)}.
3. Set M_0 = -B_0/lam_e (exact).

Properties:
- The recursion is exact, by (P*) with n >= 1.
- An anchor error delta_16 gives |E_m| = Π_{j=m}^{15}(j/a) |delta_16| <= (15/38.25)^{16-m} |delta_16| <= |delta_16|. The same damping applies to rounding errors, so the scheme is backward-stable.
- The recursion needs B_n only for n <= 15. Those B_n involve only in-band trace modes |n| <= Nt/2. By contrast, the xrow §2.2 recursion needs B_n up to N ≈ 38, which is out of band at Nt = 32.
- For |m| >= 3 the rows can also be computed from (A) directly, which gives a cross-check. Neither route needs overflow-prone e^{±beta} quantities: every factor in (A) is O(1) and |rho| < 1.

Target accounting:
- Band-limited rows, |j| <= 16.
- A per-coefficient enclosure radius delta gives |E_m| <= 2 pi R · 33 · (delta sup|q| + nu delta sup|omega|).
- So delta <= 5e-13 gives <= 1e-8 (sup|omega| + sup|q|) for every |m| <= 16.

## 3. Rigorous enclosure of the kernel integrals [method PROVED; implementation NOT DONE]
Split the integral at U = 1e4. Then nu s = nu U/R = 4.
- **[0, U]:** rigorous adaptive Gauss–Legendre in ball arithmetic (arb/python-flint acb.integral, available as flint 0.9.0).
  - The integrand is analytic by the branch lemma, and the analytic w is given via the principal sqrt, as in §1.
  - Place a panel break at Re u* = 38.25, since the branch point is 0.585 from the axis.
  - The work is about 1600 oscillation periods per entry. That is 2 anchors × 33 j × 2 kernels = 132 integrals.
  - [ESTIMATE] minutes to tens of minutes at 30 digits.
- **[U, ∞): closed tail with explicit remainders.**
  - (i) Kernel factor. With x := s^2/a^2, |x| <= 1/(nu s)^2 <= 1/16. Here 1/w = a^{-1}(1+x)^{-1/2}, and a^{-1} = (nu s^2)^{-1}(1 + i kappa/(nu s^2))^{-1}. Both expand in geometric series with ratio <= 1/16, and the remainder after K terms is bounded by the next term times 16/15.
  - The same applies to rho, which is the small root of rho^2 - (2a/(is)) rho + 1 = 0. This gives the rigorous bound |rho| <= 1/(2|a|/s - 1) <= 1/(2 nu s - 1), and a convergent series in (nu s)^{-1}.
  - (ii) Bessel factor. Use Hankel's expansion of J_n, J_n' for n <= 17 at u >= 1e4, with the DLMF 10.17(iii) error bounds. The expansion parameter is (4n^2)/(8u) <= 0.015.
  - (iii) Integrate term by term. The non-oscillatory terms give ∫_U^∞ u^{-q} du = U^{1-q}/(q-1). The e^{±2iu} terms give incomplete Gamma functions, which are enclosable in arb.
  - K = 10 terms in (i) and 6 terms in (ii) give remainders below 1e-15 · (R/nu). [ESTIMATE of the term counts; the remainder bounds themselves are PROVED/CITED]
- **Why the tail cannot be skipped.** For p = |m+j| = 0 (the diagonal) the integrands have a non-oscillatory part.
  - For Wt' it is about R/(pi nu u^2).
  - For Wt with (m-1) - j even it is about R^2/(2 pi nu u^3)·(...).
  - Plain truncation would therefore need U ~ 1e7–1e8. The tail treatment is mandatory. It comes from the jump of zeta_m 1_{r>R} on the evaluation circle.

## 4. Verified / proved / estimated
- VERIFIED: formula (A) and its signs and branch (2e-12 against the exact radial integral; 1e-8 against 2D quadrature at an off-centre point).
- PROVED:
  - Fubini and the C^1 regularity of W;
  - the branch lemma (|rho| < 1, analyticity strip 0.585);
  - the exactness and downward stability of the anchored recursion, with its error factor;
  - the bound on rho and the geometric remainders of the kernel expansion for nu s >= 4.
- CITED: Hankel expansion error bounds (DLMF 10.17(iii)); arb rigorous integration.
- ESTIMATED: the R = 100 magnitudes above, and the run time.
- NOT DONE: the interval implementation of §3. So there is no certified number yet for the target 1e-8.

## 5. Remaining issues
1. Implement §3 (script xk1_anchor.py, not written). It should be proposed for MORNING_RUNS only after a referee checks the tail algebra.
2. **Band limit (this is not specific to this item).** The kernels Wt_{m,j} do NOT decay in j until |j| ≳ e·u_eff/2, where |rho| ≈ 1 for kappa < s < 1/nu.
   - So M_{±16} depends on trace modes far above Nt/2 = 16.
   - The old §2.2 recursion had the same dependence (it needs B_n up to 38).
   - The omitted-mode error Σ_{|j|>16} |coef| |trace_j| needs the decay of the trace spectrum, and must be charged to the NK residual. By wamp_BOUND, the wake width suggests modes up to ~100 matter at R = 100.
3. |m| <= 2 only needs the downward recursion, so it is covered.
