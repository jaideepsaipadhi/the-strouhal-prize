# xrow_SPEC: exact far-field rows at r = R, harmonic k (Oseen-linearised, time-periodic)

Item: exact-far-rows-spec (prefix xrow). This is mathematics only. No existing .py file was modified.
There was one computation, xrow_check.py (scipy quad, a few seconds). No MORNING_RUNS entry is proposed.
Builds on wrow_ROWS.md §3 and §6, and on h1acc_PROOF.md.

## 0. Conventions (fixed; the signs are verified in §2.3)
- nu = 2/Re, lam = 1/(2nu), lam_e = i k Om, beta = lam R.
- mu_k = sqrt(lam^2 + 2 i lam k Om), principal branch, so Re mu_k >= lam > 0. Write z_k = mu_k R.
- Since Re(mu_k^2) = lam^2 > 0, we have |ph mu_k| < pi/4.
- The block-k exterior vorticity equation is
    L omega := nu Lap omega - d_1 omega - lam_e omega = 0   for r > R.
- Oseen kernel: G_k(x) = (2 pi nu)^{-1} e^{lam x_1} K_0(mu_k |x|). It satisfies L G_k = -delta. The derivation uses L(e^{lam x1} f) = nu e^{lam x1}(Lap - mu^2) f.
- Boundary quantities: n = e_r (the outward normal of the disk), ds = R dth, c = cos th, and D = -i d_th.
- Flux: q := nu d_r omega - c omega on r = R.
- Layer operators on r = R, where "K_k" is the principal value:
    (S_k f)(x) = ∫ G_k(x-y) f(y) ds_y,
    (K_k g)(x) = nu ∫ d_{r_y}[G_k(x-y)] g(y) ds_y.

## 1. Omega row (Calderón form) [PROVED]
Green's identity for L and its adjoint L* = nu Lap + d_1 - lam_e on {r > R} is
  ∫(v Lw - w L*v) = ∮ [nu(v d_n w - w d_n v) - (e1.n) w v],
with n = -e_r on r = R. The terms at infinity vanish. For k >= 1 the decay is exponential, like e^{-(Re mu - lam) r}. For k = 0 the wake flux is O(r^{-1/2}).
- Take v = G_k(x - .). This gives, for |x| > R,
    omega(x) = -(S_k q)(x) + (D_k omega)(x),
  where D_k is the double layer.
- The double layer has a Laplace-type singularity (nu G ~ -(1/2pi) ln|x|), and its normal e_r points into the exterior. Its exterior limit is therefore K_k + I/2.
- Letting x -> r = R+ gives the row

    **S_k q = (K_k - I/2) omega   on r = R.**   (O)

- Injectivity. The phi-frame symbol of S_k (§3) is (R/nu) I_n(z_k) K_n(z_k). This is never zero:
  - K_n has no zeros for Re z >= 0;
  - I_n(z) = i^{-n} J_n(iz) vanishes only on the imaginary axis.
- So (O) determines q = S_k^{-1}(K_k - I/2) omega uniquely. This IS the exterior Oseen Dirichlet-to-flux map.

## 2. Psi row [PROVED]
### 2.1 Flux condition
The equation is Lap psi = -omega. For n = |m| >= 1, and for m = 0 when k >= 1, the exact decaying-exterior condition (wrow §3) is
  (R d_r + |m|) psi_{k,m}(R) = S_{k,m} := R^{|m|} ∫_R^∞ rho^{1-|m|} omega_{k,m}(rho) drho = (R^{|m|}/2pi) M_{k,m},
  M_{k,m} := ∫_{r>R} omega^ext zeta_m dA,   zeta_m = z^{-m} (m >= 0), zbar^{-|m|} (m < 0),   z = x_1 + i x_2.
- I rechecked the sign: integrate (r^{1-2n}(r^n psi)')' = -r^{1-n} omega_m from R to infinity.
- For k = 0, |m| = 1, the full psi includes the stream r sin th. This lies in the kernel of R d_r - 1, not of R d_r + 1, so the right side gains 2R sin th: (R d_r + 1)(R sin th) = 2R sin th.

### 2.2 Right side through the same boundary data (no 2D quadrature, no e^{beta} overflow) [PROVED, new]
Apply the Green identity with the harmonic test function h = zeta_n (n >= 0). Since h is harmonic, L* h = d_1 h - lam_e h = -n zeta_{n+1} - lam_e zeta_n, which gives

  -n M_{n+1} - lam_e M_n = B_n := ∮_{r=R} zeta_n [ q + nu n omega / R ] ds,   n >= 0   (the same for m < 0 with zbar).   (P*)

- k = 0 (lam_e = 0): M_m = -B_{m-1}/(m-1) EXACTLY, for |m| >= 2. This is a closed boundary functional of (omega, q).
  - For |m| <= 1 the n = 0 identity only says ∮q = the flux at infinity. M_{0,0} and M_{0,±1} converge conditionally and need the Oseenlet asymptotics, via the border variable D, exactly as border() does now. [OPEN, see §6]
- k >= 1: M_0 = -B_0/lam_e. Two schemes follow.
  - Forward: M_{n+1} = -(B_n + lam_e M_n)/n. This is unstable; with scaled Mt_n = R^n M_n the growth is (kOm R)^n/n!.
  - Backward, which is the one to use:
      Mt_n = -R^n B_n/lam_e - (n/(lam_e R)) Mt_{n+1}.
    It is exact once started from the true Mt_N. Starting it from 0 instead gives the remainder

      |E_m| <= Π_{j=m}^{N-1} (j/(k Om R)) · |Mt_N|,
      |Mt_N| <= R^N ∫_{r>R} r^{-N}|omega^ext| dA <= (2 pi R^2/(N-2)) sup_{r>=R}|omega^ext|   (N >= 3).

    The sup term is enclosed by the Poisson-kernel representation (the same layer potentials), which does not grow in r beyond R.
  - Best N is about kOm R (= 38.2 k at R = 100, Om = 0.38249). Numbers:

    | k | m | product | E bound |
    |---|---|---|---|
    | 1 | 1 | e^{-35} | |
    | 1 | 8 | 9.4e-9 | ~1.6e-5 sup|omega| |
    | 1 | 16 | 1.6e-4 | ~0.29 sup|omega| (too weak) |
    | 2 | 16 | < 1e-20 | |

    So the scheme is rigorous and cheap for m <~ 0.25 kOm R. For larger |m| at k = 1 (not needed with Nt = 32, |m| <= 16 only borderline), use the mode form (wrow §3) in interval arithmetic with about 1100 guard digits, or a direct radial quadrature. [ESTIMATE of practicality; the bound itself is proved]

## 3. Fourier-in-theta symbols of S_k and K_k [PROVED; CHECK]
Graf's addition theorem on the circle gives K_0(mu|x-y|) = Σ_n I_n(z)K_n(z) e^{in(th-th')}, and e^{lam(x1-y1)} = e^{beta c} e^{-beta c'}.
Write C[a] := e^{beta c} a(D) e^{-beta c}, the conjugated Fourier multiplier (the "phi frame").

  S_k = (R/nu) C[ I_n(z_k) K_n(z_k) ],
  K_k - I/2 = C[ z_k I_n(z_k) K_n'(z_k) ] - C[ I_n(z_k) K_n(z_k) ] ∘ (beta c).

- The second line uses the Wronskian z I_n'K_n - 1 = z I_n K_n' (checked to 1e-15).
- Dividing (O) by C[I_nK_n] and using R/nu = 2 beta gives
    R d_r omega = beta c omega + C[ y_n ] omega,   y_n = z K_n'(z)/K_n(z).
  This is exactly wrow §2.2. So the Calderón row and the conjugated DtN are the same operator.

### 3.1 True theta-Fourier matrices (for interval arithmetic)
Using e^{±beta c} = Σ_j (±1)^j I_j(beta) e^{ij th}:
  [S_k]_{mn} = (R/nu) Σ_l (-1)^{l-n} I_{m-l}(beta) I_{l-n}(beta) I_l(z)K_l(z),
and likewise for K_k with I_lK_l replaced by z I_l K_l' (and the beta c factor).
- The entries are O(1), but the partial sums are of size e^{2beta} = 10^{1086} at R = 100. Enclosing them needs about 1100 + d digits for d correct digits.
- Tail: for |l - m| > L the factor I_{m-l}(beta) ≤ (beta/2)^{|l-m|} e^{beta^2/(4(|l-m|+1))} / |l-m|!, which decays superexponentially once L > e beta/2.

### 3.2 Rigorous symbol bounds (elementary) [PROVED; CHECK]
DLMF 10.32.10 applies for |ph z| < pi/4, and Re z^2 = beta^2. Together with the power series of I_n, this gives
  |K_n(z_k)| <= (|z_k|/beta)^n K_n(beta),   |I_n(z_k)| <= I_n(|z_k|),
  |I_n K_n(z_k)| <= (|z_k|/beta)^n I_n(|z_k|) K_n(beta),   |z_k|/beta = (1 + (2kOm/lam)^2)^{1/4}.
- Checked at n = 0, 1, 5, 20 (xrow_check.py): every bound holds, with ratios 0.8–0.97.
- These bounds are enough to bound the l-tail of 3.1 for |l| <= ~ beta^2/(kOm). For larger |l|, use Olver's uniform Debye expansion with its explicit error bounds (Olver, Asymptotics and Special Functions, Ch. 10 §7).
  - Leading term: I_nK_n ≈ 1/(2 sqrt(n^2 + z^2)), and y_n ≈ -sqrt(n^2 + z^2) - ...
  - [CITED, not re-derived here]

### 3.3 Recommended enclosure route: kernel quadrature (no overflow)
The kernels are
  kS(th, th') = (R/2pi nu) e^{beta(c - c')} K_0(2 z sin|th-th'|/2)
and the analogous kernel for K. Since x1 - y1 <= |x - y| and Re mu >= lam, |kS| <= (R/2pi nu)|K_0|-type decay.
- Near the diagonal (|th - th'| < delta): use Kress log-splitting, K_0(w) = -I_0(w) ln(w/2) + F(w) with F entire. Use a partition of unity, because I_0·e^{beta(c-c')} overflows away from the diagonal.
- Trapezoid on N nodes for a 2pi-periodic integrand analytic in |Im th'| < sigma, with |f| <= M there:
    |err| <= 4 pi M/(e^{sigma N} - 1).
- The Kress log-weights have the same order of error (Kress, Linear Integral Equations, Thm 12.18).
- In the raw theta variable the wake forces sigma ~ beta^{-1/2}, which gives M ~ e^{1/2}. The wake map phi enlarges sigma. M must be enclosed by evaluating on the strip boundary. [bound PROVED; the sigma and M values are ESTIMATED]

### 3.4 Sign and branch check [VERIFIED, xrow_check.py, < 5 s]
Test case: nu = 0.1, R = 2, k = 1, Om = 0.38249, and the exact Oseen field omega = G_k(x - x0), with th = 0.7.

| x0 | S q vs (K - I/2) omega: relative diff | wrong sign (K + I/2): relative diff |
|---|---|---|
| (0,0), the Oseenlet | 1.7e-13 | 1.11 |
| (0.4, -0.3) | 9.2e-12 | 1.08 |

The principal branch Re mu > 0 is asserted in the script.

## 4. Energy identity of h1acc for these rows [PROVED]
Claim: if the interior solution (psi, omega) of block k satisfies (O) and the psi rows of §2.1 for all m, then (v, p)|_{r=R} is the trace of the decaying exterior Oseen solution. h1acc (*) therefore holds verbatim:
  B(v) = nu ||grad w||^2_{r>R} + (1/2) ∫ ((U - U_inf).e_r)|v|^2 ds.

Proof.
1. Define omega^ext := -S_k q + D_k omega in r > R. It solves L omega^ext = 0 and decays.
   - By (O) and the jump relation, its exterior trace is omega.
   - Its flux is q (the exterior Calderón projector identity, together with injectivity of S_k, §1).
   - Hence omega and d_r omega are continuous across r = R.
2. Define psi^ext_m on r > R as the solution of Lap psi = -omega^ext with psi^ext_m(R) = psi_m(R) and the decaying behaviour at infinity: r^{-|m|}, or for m = 0 bounded with r d_r psi -> 0.
   - Its one-sided derivative at R is fixed by the same flux identity, and the §2.1 row says the interior derivative equals it. So psi is C^1 across R.
   - With omega also C^1, the glued psi is C^3 across R. So the glued velocity w is C^2 across R, divergence free, and decaying.
3. Pressure. The exterior momentum right side F = -(lam_e w + d_1 w - nu Lap w) is curl free, because curl F = -L omega^ext = 0.
   - ∮_rho F.tau ds is independent of rho and tends to 0 as rho -> infinity (for k >= 1 exponentially; for k = 0 by the O(rho^{-1/2}) wake bound).
   - So the exterior p is single valued.
   - Its tangential derivative on r = R is determined by w, omega and d_r omega, which match the interior values. So p matches up to a constant c0.
   - That constant adds c0 ∮ conj(v_r) ds = 0, since the flux of a single-valued psi is zero.
4. The data (v, p) on r = R are therefore the exterior Oseen trace at frequency lam_e. The proof of h1acc (*) applies without change, including the exact cancellation of the U_inf flux. QED.

Scope.
- The theorem covers the exact rows (all m, untruncated symbols or exactly enclosed kernels).
- For a Galerkin truncation, (*) holds up to delta_B = ||N_trunc - N_ex||_{L2 -> L2}, exactly as in wrow §5. With interval-enclosed kernel quadrature (§3.3), delta_B is controlled by the quadrature bound; it is not O(1) as it is for the FD rows.
- For k = 0, steps 2 and 3 need the conditional |m| <= 1 terms (§2.2). This holds on the physical solution, where ∮_{r=1} nu d_n omega = ∮ d_tau p = 0 gives ∮_R q = 0 at k = 0. An enclosure is still open.

## 5. Verified vs estimated
VERIFIED:
- the (O) signs and branch, and the Oseenlet trace (1.7e-13);
- the Wronskian;
- the Bessel bounds of 3.2 (spot values).

PROVED:
- (O) and the injectivity of S_k;
- the phi-frame symbols and their equivalence with wrow §2.2;
- the boundary-moment identity (P*): k = 0 closed form for |m| >= 2, and the k >= 1 backward recursion with its explicit remainder;
- the energy identity (§4).

ESTIMATED:
- the strip width and M for the quadrature;
- the practicality ranges (m <~ 0.25 kOm R for the recursion; about 1100 digits for the Fourier-matrix route).

CITED:
- the Olver large-order error bounds;
- the Kress log-quadrature error theorem.

## 6. Open
- k = 0, |m| <= 1 psi rows. These need the Oseenlet asymptotics and a rigorous tail. A candidate is the border variable D plus an explicit O(rho^{-|m|-1}) remainder.
- k = 1, |m| > ~10: needs either the high-precision mode form or radial quadrature. The recursion bound weakens there (0.29 sup|omega| at m = 16).
- Implementation and interval enclosure of the kernel quadrature (§3.3) in a spectral code. This is not done.
