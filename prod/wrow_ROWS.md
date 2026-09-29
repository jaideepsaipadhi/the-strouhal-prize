# wrow_ROWS: the FD boundary rows of omann.py compared with the exact flux-form conditions

Item: fd-rows-vs-exact (prefix wrow). This is purely mathematical: I read omann.py, orbit.py and ladjac.py and modified none of them.
The only computations are three checks of a few seconds each, marked [CHECK]. No MORNING_RUNS entry is proposed.
Notation: nu = 2/Re = 0.04, lam = 1/(2 nu) = 12.5, R = 100, beta = lam R = 1250, Om = 0.38249 (old orbit), h = dxi = ln R/(Nr-1).
Block k has lam_e = i k Om, mu_k = sqrt(lam^2 + 2 lam lam_e) with Re mu_k >= lam, and z_k = mu_k R.
Grid functions are trigonometric polynomials in phi, with th = phi - a sin phi.

## 0. Verdict

| property | status |
|---|---|
| (a1) psi = 0 at r=1, wall constant gauged to 0 | IMPOSED EXACTLY (row `G[0] = P[k][0]`) |
| (a2) d_n psi = 0 at r=1 | NOT imposed as a row. It enters only through the Woods closure, to O(h^2). |
| lam_e scaling per block | CORRECT. lam_e = i k Om gives the exact Oseen mu_k (algebra in §2.1). |
| omega far row: conjugation algebra | EXACT (§2.2). |
| omega far row: Bessel symbol | 3-term Debye truncation. The error is tiny in phi-modes, but O(1) in the X/Y sup norms (§2.3). |
| psi far row, k >= 1 | WRONG MODEL. It is the pure Laplace DtN and omits the exterior-vorticity source (§3). |
| psi far row, k = 0 | Replaces the exterior vorticity by an Oseenlet of strength D. This is a model defect, not an FD defect (§3). |

Consequence. The rows are an accurate discretisation of a DIFFERENT boundary operator, not a small perturbation of the exact one.
For the NK proof, the exact rows must be built into DF_N (§5), not bounded as an a posteriori defect.

## 1. What the code imposes (per block k, every node j)

Wall, i = 0 (orbit.py lines 70-71; omann lines 153-156):
- (W1) psi_{0,j} = 0.
- (W2) omega_{0,j} + (1/2) e^{2h} omega_{1,j} + 3 psi_{1,j}/h^2 = 0. This is Woods' condition in log-radial form. The e^{2h} is r^2 at i=1.

Far field, i = N = Nr-1:
- (P) (3psi_N - 4psi_{N-1} + psi_{N-2})/(2h) + (Lam psi_N)_j = f_j.
  - f = R(sin th + Lam sin th) + R s_src D if k = 0. This is the uniform stream r sin th plus the Oseenlet source.
  - f = 0 if k >= 1.
  - Lam is |m| in THETA-Fourier. It is computed exactly for the phi-interpolant by resampling to 4096 uniform theta points.
- (O) rs_j [ BDF2_xi omega - q2_j omega - j2 t sin th_j (Dth omega)_j - (j2/(2z)) (D2th omega)_j ] = 0.
  - q2 = z(tc-1) - 1/2 + j2/(8z) + j2(z t^2 s^2/2 + t c/2), with t = lam/mu, j2 = 1 - 1/z, rs = 1/(1-q2).
- Drag row: D = -nu ∮ sin th · d_xi omega(1,th) dth, with a one-sided BDF2 xi-derivative whose extra "-1" term is the r^{-1} Jacobian.

## 2. Algebra checks

### 2.1 lam_e scaling [PROVED]
Write omega = e^{lam x} phi. Then nu Lap omega - d_x omega - lam_e omega = 0 becomes Lap phi = (lam^2 + lam_e/nu) phi = (lam^2 + 2 lam lam_e) phi.
This is exactly mu_of(lam, lam_e)^2.
- The interior row carries -lam_e omega with an unscaled nu Lap, and orbit/ladjac set lam_e = 1j*k*Om. So the blocks are consistent. No rescaling of lam_e is needed or present.
- Re mu >= lam, because the branch is chosen with Re >= 0 and Re sqrt(1 + i eps) >= 1. The time-harmonic k>=1 wake therefore decays in r like exp(-(Re mu - lam) r).
  - Re mu - lam ≈ nu k^2 Om^2 = 0.00585 k^2, so the e-folding length is about 171/k^2.
  - This number matters in §3.

### 2.2 Conjugation [PROVED]
Let y_m(z) = z K_m'(z)/K_m(z) act on the phi-Fourier modes. The exact condition at r=R is
  r d_r omega = beta c omega + e^{beta c} y(D) e^{-beta c} omega,   D = -i d_th.
Replace y by the polynomial T(m) = -z - 1/2 - j2 (4m^2 - 1)/(8z) and conjugate exactly. The result is
  e^{bc}(d_th^2)e^{-bc} = d_th^2 + 2 b s d_th + (b^2 s^2 + b c),
which reproduces q2, tsin and j2/(2z) term by term, with b = beta = z t.
- Check: the Oseenlet trace omega = e^{beta c} (phi constant) is annihilated up to delta_0 ≈ 1e-10.
- In theta, Dth and D2th = Dth^2 are exact on phi-trig polynomials below Nyquist, since the map enters only through 1/g'.
- The Nyquist mode is zeroed in Dth. D2th therefore misses the -(Nt/2)^2 part on that one mode. This is a known, harmless, rank-1 defect.

### 2.3 Symbol defect [CHECK, mpmath, single evaluations]
- T(m) agrees with the Debye expansion y_m = -z - 1/2 - a1/z + a1/z^2 + O(m^6/z^3), where a1 = (4m^2-1)/8. This uses j2 = 1 - 1/z and the identity a1^2 - 2 a2 = a1.
- Measured |y_m(z_k) - T(m)| is about m^4/(8|z|^3):

| k | m=1 | m=8 | m=16 | m=32 | m=64 | m=128 |
|---|---|---|---|---|---|---|
| 0 | 2.5e-10 | 2.4e-7 | 4.1e-6 | 6.6e-5 | 1.1e-3 | 1.7e-2 |
| 8 | 2.1e-10 | 2.0e-7 | 3.5e-6 | 5.7e-5 | 9.1e-4 | 1.5e-2 |

- **The catch.** The row acts on omega, and phi = e^{-beta c} omega. A trace that is smooth in theta has phi-Fourier content out to |m| ~ beta|sin th| ~ 1250, where the defect is O(z).
- By Weyl calculus with the complex shift m -> m - i beta s, the local defect on a trace that is locally flat in theta is about beta s^4/8 (leading order).
- After the row scaling rs, the relative defect is f(th) = (beta s^4/8)/|1 - q2|.
  - [CHECK] max f = 0.80 at th = 31 deg (k=0). It is 0.25 at 90 deg and falls below 0.01 only for th < ~10 deg.
- Physical reading: vorticity leaving r=R off-axis on the downstream side convects with essentially no decay. The truncated symbol damps it at rate beta(1-c)^2/2, which is about 12 at 31 deg.
- ESTIMATE (heuristic, leading order): the frozen-symbol omega row is accurate on the wake cone |th| < (8/beta)^{1/4} ≈ 0.28. Off the cone it has an O(1) relative error in any norm that sees off-wake traces, and the X-weight W^2 does not cure it, because W^2 cancels between the row and X.
- For the ORBIT RESIDUAL (the Y-bound) this is harmless. The orbit's trace sits in the wake (|th| ≲ 0.06), where the defect is ≲ z(0.06)^4/8 ≈ 2e-3 relative, and much less in the rs scaling.
- For the Z-bound it is NOT a small additive perturbation.

### 2.4 Radial one-sided derivative
BDF2 has truncation (h^2/3) d_xi^3 at xi = ln R. It disappears in a spectral (Chebyshev-in-xi) code, where the xi-derivative of the trace is exact on the span.

## 3. The psi far row versus the exact flux-form condition [PROVED]

Take n = |m| and v = r^n psi_{k,m}. Outside R the equation is Lap psi = -omega. The identity
  L_n(r^{-n} v) = r^{n-1}(r^{1-2n} v')'
gives the EXACT condition for the decaying exterior solution:

  (R d_r + |m|) psi_{k,m}(R) = S_{k,m} := R^{|m|} ∫_R^∞ rho^{1-|m|} omega^ext_{k,m}(rho) drho.

Here omega^ext is the exact Oseen extension of the trace.
With phi_n := [e^{-beta c} omega(R,.)]^_n and e^{lam rho c} = Σ_l I_l(lam rho) e^{il th}:

  S_{k,m} = R^{|m|} Σ_n (phi_n / K_n(mu_k R)) ∫_R^∞ rho^{1-|m|} I_{m-n}(lam rho) K_n(mu_k rho) drho.

For comparison, omann's s_src is the n=0 Oseenlet (x-dipole) special case, with steady mu = lam, times D. The FD row replaces S by:
- k = 0: D · s_src. This is exact only if the exterior vorticity is exactly the linear Oseenlet of strength D. The difference S_{0,m}[omega^ext - D·Oseenlet] is a MODEL defect of relative size O(R^{-1/2}). It is not bounded anywhere yet.
- k >= 1: zero. This is the Laplace DtN, which is wrong by S_{k,m}.
  - The harmonic-k wake crosses R and decays only like e^{-0.00585 k^2 rho} (§2.1), while oscillating like e^{-i k Om x}.
  - Hence |S_{k,m}| ~ R A_{k,m}/(k Om), where A_{k,m} is the (k,m) amplitude of omega at r=R in the wake.
  - For odd k (Fix(S)), the m=0 component is nonzero. The code imposes zero circulation at R, whereas the exact circulation is -S_{k,0}.
  - This is O(1) relative to the row, not O(h^2). ESTIMATE: the amplitude has not been measured.

Relation to the other documents:
- D3_EXTERIOR's T_R ("closed by the exact Oseen DtN for psi and omega") is the operator above, NOT omann's.
- Every FD number (b(R), resolvent sweeps) was computed for the omann closure. The NIGHT_LOG line "k=1 outer psi 1.26e-3" is the residual in the omann rows, not in the exact rows.

## 4. Wall rows and the zero extension [PROVED; CHECK sympy]

- (W1) is exact.
- (W2) is equivalent to psi_1 = -(h^2/3) omega_0 - (h^2/6) e^{2h} omega_1. This is the cubic-Hermite consistency of psi(0) = psi_xi(0) = 0 and psi_xixi = -r^2 omega - psi_thth, with psi_thth(h) dropped.
- Its truncation on an exact function (psi = psi_xi = 0 at the wall) is
    tau_W = (h^2/8)(4 omega + 4 omega_xi + omega_xixi + omega_thth)|_{r=1} + O(h^3).
  - [CHECK] sympy: tau - prediction = 0 exactly on the family xi^2(a0+..+a3 xi^3) cos 2th.
  - So d_n psi = 0 is enforced only weakly. A grid function satisfying (W1)-(W2) has, for any interpolant, a wall slip g(th) := d_r psi_bar(1,th) = O(h^2), and g is not zero.
- Zero extension. With psi_bar = 0 on r=1:
    Lap(psi_bar 1_{r>1}) = 1_{r>1} Lap psi_bar + g(th) delta_{r=1}.
  - The boundary Biot–Savart constants (exterior-kernels) assume g = 0.
  - Rigorous fix: define the NK approximate solution as x_bar = interpolant - g(th) chi(r), where chi(1) = 0, chi'(1) = 1, and chi is supported in r < 1 + delta.
  - Then psi_bar = d_n psi_bar = 0 hold EXACTLY and the zero extension is legitimate.
  - The price is an additional Y-residual ||L[g chi]||_Y ≤ C_chi ||g||_{C^2_th}, computable from the orbit. It is O(h^2) on FD and at round-off level for a Chebyshev reconstruction that imposes both conditions.
- In the exact problem, psi = d_n psi = 0 are constraints of X, not rows. They enter Z only through §5.

## 5. How the defects enter NK

Let x_bar satisfy the exact wall conditions (§4). DF is the exact derivative with exact rows B_ex = (ψ-row (§3), omega-row (§2.2), wall). A is the approximate inverse, and Y_b is the boundary-row part of Y. Then

  Y  ≤ ||A F_int(x_bar)|| + ||A|| ( ||B_ex x_bar - f||_{Y_b} + ||L[g chi]||_Y ),
  Z0 ≤ ||I - A DF_N^{ex}|| ,   and if A and DF_N use the FD rows B_FD instead:
  Z0 ≤ ||I - A DF_N^{FD}|| + ||A||_{Y→X} · delta_rows,
  delta_rows = max_k || (B_ex,k - B_FD,k) ||_{X_k → Y_b}.

The row scaling adopted here, the one that makes both row maps O(1) on X-unit data:
- psi rows are divided by R, matching X's sup|psi|/r.
- omega rows are multiplied by rs_j · W(R,th_j)^2, matching X's sup W^2|omega|.

Per-block ingredients of delta_rows:
- psi, k>=1: ||S_k||, with S_k : omega-trace -> S_{k,m} and ||S_k|| ~ R/(k Om) (ESTIMATE). This is O(1) and above budget.
- psi, k=0: the Oseenlet-model defect (unbounded so far).
- omega: sup_th f(th) ≈ 0.8 (ESTIMATE, §2.3), plus the phi-mode symbol defect ≤ 1.1 m^4/(8|z|^3), which is negligible.
- wall: (h^2/8) sup|4omega + 4omega_xi + omega_xixi + omega_thth| on FD. This is zero for spectral rows that impose psi = d_n psi = 0 directly.

Since ||A|| is of order 1e2–1e4, delta_rows ~ O(1) cannot be carried additively. Therefore:
**the exact rows must be inside DF_N and A** (spectral code), and Z0 must be computed on them. The FD rows can remain as the preconditioner only, and their defect then appears only through ||I - A DF_N^ex||, which is computed, not estimated.

For H1 (dtn-accretivity): the identity (*) of h1acc_PROOF holds for B_ex. For B_FD:
  Delta_H1 -> Delta_H1 + delta_B + delta_B^2/(eta' nu),
  delta_B = ||N_FD - N_ex||_{L2(r=R)→L2(r=R)}.
By §2.3 and §3, delta_B is O(1) off the wake cone. H1 should therefore be claimed ONLY for the exact rows below.

## 6. Corrected rows for the spectral code (mathematical specification)

(W) Wall:
- Impose psi = 0 and d_r psi = 0 at r=1 as two psi-rows, with NO omega row. This is the influence-matrix or tau formulation.
- omega_wall is then an output, and the zero extension holds exactly.
- Gauge: the wall constant is 0. The far-field constant is set by the m=0 psi row below.

(O) Omega at r=R, in flux (Calderón) form. Write q := nu d_r omega - (e_1·e_r) omega on r=R. Let G_k(x) = (2 pi nu)^{-1} e^{x_1/(2nu)} K_0(mu_k|x|) be the Oseen kernel.
- The exterior Green representation gives the boundary integral row
    S_k q = (K_k - 1/2 I) omega  on r=R,
  with S_k and K_k the single- and double-layer operators of G_k (signs fixed by the exterior normal).
- On the circle, e^{(x_1-y_1)/(2nu)} K_0(mu|x-y|) ≤ K_0-type decay, because x_1 - y_1 ≤ |x-y| and Re mu ≥ lam. So the kernel NEVER overflows. This avoids the e^{±beta c} conjugation (e^{2500}), which makes the Fourier form unusable in double precision.
- Discretise with Kress log-splitting on the wake-mapped phi grid. The accuracy is spectral in Nphi, and the kernel's wake scale sqrt(nu/R) is resolved by the map.
- This row IS the exact DtN, so h1acc's identity (*) applies to it verbatim. Its interval enclosure needs K_0 and K_1 at complex argument, which is standard.

(P) Psi at r=R:
- The row is (R d_r + |m|) psi_{k,m} = S_{k,m}.
- S_{k,m} = R^{|m|} ∫_{r>R} rho^{-|m|} e^{-im th} omega^ext dA/(2π). Here omega^ext is given by the same layer potentials of (q, omega), so S_{k,m} is a bounded linear functional of the boundary data.
- It is computed once per (k, m, grid) by 2D quadrature of the layer kernels against rho^{-|m|}e^{-im th}. This is exponentially convergent for k ≥ 1. For k = 0 the tail is rho^{-|m|-1}, as in the existing border() tail formula.
- The scalar D disappears from the psi row. It stays only in the drag row, as a diagnostic or border variable.

## 7. Verified vs estimated

VERIFIED (proof or check):
- the imposed conditions (§1);
- lam_e scaling (§2.1);
- the conjugation algebra (§2.2);
- the Debye 3-term identity and the phi-mode symbol defects (mpmath);
- the Woods truncation formula (sympy);
- the exact psi exterior condition (§3);
- the zero-extension layer formula and the corrector (§4);
- the Z/Y insertion formulas (§5), which are standard NK algebra.

ESTIMATED:
- the O(1) omega-row defect off the wake cone (leading-order Weyl calculus, not a rigorous operator bound; max f = 0.80);
- |S_{k,m}| ~ R A/(kOm) for k ≥ 1;
- the size of the k = 0 Oseenlet-model defect.

OPEN:
- rigorous operator norms of B_ex - B_FD (moot if §6 is adopted);
- sign conventions of S_k and K_k to be fixed at implementation;
- IA enclosures of the layer kernels.
