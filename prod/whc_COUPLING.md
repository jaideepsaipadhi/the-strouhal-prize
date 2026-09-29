# whc_COUPLING — coupling of exterior harmonics k <-> k±j through the unsteady wake (item wake-harmonic-coupling)

Labels: [P] proved (for the wxi similarity model), [E] estimate or float, [open].
Units are as in wxi: nu = 0.04, Omega = 0.38249, a = 1.975, beta = a/(2 sqrt nu) = 4.94, c_j = nu j^2 Omega^2 = 0.005852 j^2.
E_j(x) = e^{-c_j x}. For j = 1 this is 0.557, 0.310 and 0.096 at x = 100, 200 and 400. For j = 2 it is 0.096, 0.0093 and 1e-4.
Code: whc_norms.py (a float Hermite matrix-norm check, about 10 s per point, not certified). No MORNING_RUNS entry (section 6).

## 0. Verdict
1. **[P] Structure.** The unsteady wake adds three kinds of block coupling k -> k±j. The phases match exactly, since both are advected at speed 1, so there is **no oscillatory cancellation**.
   - (a) v2 d_y omega_app,j
   - (b) v1 d_x omega_app,j. This term is NOT O(d): d_x ~ -ij Omega, and relative to (a) it has size j Omega sqrt(nu x) = 0.77 j at x = 100.
   - (c) Drift w_app,j . grad zeta.
2. **[P] How the structure compares with the steady wake.**
   - (c) is skew. More precisely: div w_app = 0 makes it exactly skew in unweighted space-time L^2, and the Gaussian weight and the x^{-1/2} envelope leave a remainder of size O(d theta_j E_j). So, like the steady drift, it costs nothing in the energy frame.
   - (a)+(b) together are **neither triangular nor skew.** Take j = 1 in the limit kt -> 0. Then (a) sends Hermite mode 0 of harmonic k to mode 1 of harmonic k+1. Then (b), through conj(omega_app,1), sends mode 1 of harmonic k+1 back to mode 0 of harmonic k, via phi0 S phi1 = 2 phi0^2, whose <.> is nonzero.
   - So the 2-cycle k -> k+1 -> k has a nonzero (0,0) entry and B^2 != 0. **The mechanism that made the steady base vorticity harmless (nilpotence, B_0^2 = 0) is lost.** It has to be treated as a genuine perturbation.
3. **[E] Size.** Measure the coupling in Volterra form in the wxi model norm (sup_tau int ||S|| d sigma). The row ratio is
   Q_k = s_k * beta * theta_1 * E_1(R) * (mu_{k-1} + mu_{k+1}).
   The table below uses theta_1 = 1:

| R | k=1 | k=2 | k=3 | k=4 | k=5 |
|---|---|---|---|---|---|
| 100 | **3.7** | **0.71** | 0.26 | 0.13 | 0.08 |
| 200 | **1.6** | 0.23 | 0.08 | 0.04 | 0.02 |
| 400 | 0.43 | 0.04 | 0.013 | 0.006 | 0.003 |

   The block-inverse inflation is b_k'' <= b_k' / (1 - Q) wherever the Neumann series converges. That gives:
   - R = 400: k = 1 x1.75, k >= 2 <= 1.05.
   - R = 200: it fails at k = 1; k = 2 x1.3; k >= 3 <= 1.09.
   - R = 100: it fails at k = 1 and is marginal at k = 2 (x3.4).
   **The unsteady-wake coupling is the dominant exterior effect at R <= 200 for k = 1, 2.** It is much larger than the +5% of the steady wake terms (wxi). The k = 1 row is dominated by the link to **k = 0**, whose block is open (wxi section 6). For that block I used the bordered model s_0 <= 2 and mu_0 from the kt = 0 limit.

## 1. Model [P algebra, E for the truncations of wxi section 1]
Street harmonic j >= 1, with omega_app,-j = conj(omega_app,j):
 omega_app,j = theta_j E_j(x) e^{-ij Omega x} a nu^{-1/2} x^{-1} Phi_j(eta).
 - Phi_j = phi0 for odd j: the fundamental of a Karman street is **even** in y, because the two rows have opposite sign and a half-wavelength shift.
 - Phi_j = phi1 for even j.
 - Normalisation: the steady wake is omega_app,0 = -a nu^{-1/2} x^{-1} phi1, so theta_j is the amplitude of the street harmonic relative to the steady wake vorticity. theta_1 = O(1) [E, see section 5].
Take a perturbation zeta_k = e^{-ik Omega x} x^{-1/2} g_k. As in wxi, v2 = (i/2) sqrt(nu) e^{-ik Omega x} K_kt g and v1 = -(1/2) sqrt(nu) e^{-ik Omega x} S_kt g, where S_kt is convolution with sign(eta) e^{-kt|eta|}. Multiply by x^{3/2} e^{i(k+j) Omega x}. The g_{k+j} equation then receives
 C_{k+j,k} g = i beta theta_j E_j [ Phi_j' K_kt g + jt Phi_j S_kt g ] + i beta theta_j E_j kt m_j g + O(d),
 with jt = j Omega sqrt(nu x) and m_j = -(S_jt Phi_j)/1 (the street's u-velocity profile, which is bounded).
The g_{k-j} equation receives the same expression with conj(theta_j).
Identity check: with j = 0 and Phi = phi1, the first bracket reduces to wxi's i beta phi2 K_kt [P].

## 2. Structure [P]
- **(c) is skew.** Consider the full time-periodic field Z = sum_k zeta_k e^{ik Omega t}. Then Re int int (w_app . grad Z) conj(Z) dx dt = 0 because div w_app = 0. The only non-skew parts come from the envelope and weight factors x^{-1/2} and e^{eta^2/4}. They amount to multiplication by (eta/2) w2,j/sqrt(nu x) and by w1,j/(2x), which are bounded by 0.86 d theta_j E_j. Hence the drift coupling (c) enters the energy identity only at O(d) [P algebra; the constant is E].
  Caveat: skewness holds for the ladder **including k = 0**. After bordering, the projection that removes mode 0 of k = 0 breaks skewness at the k=1 <-> k=0 link [open].
- **(a)+(b) are not nilpotent.** In the limit kt -> 0 we have K g = <g> and S phi_n = 2 phi_{n-1} for n >= 1. So C_{k+1,k} phi0 = i beta theta 2 sqrt(pi) phi1, and the phi0-component of C_{k,k+1} phi1 is i beta conj(theta) jt sqrt(2). Their product, -2 sqrt(2 pi) beta^2 |theta|^2 jt, is nonzero.
- **Not skew either.** The adjoint of phi1 <.> is phi0 <phi1 .>_w, which is not -(the reverse block).
- **Energy does not work.** The naive bound |Re <C g, g>| is <= beta theta E (2.51 + 3.54 jt) ||g||^2, which is about 15 at R = 100 and far exceeds the OU gap. So energy methods fail, exactly as for B_0 in wxi section 2.
- **Bounded operators.** ||Phi_j' K g||_w <= ||phi1||_w ||phi0||_w ||g||_w = 2.51 ||g||_w, and ||jt phi0 S g||_w <= 2 sqrt(pi) jt ||g||_w = 3.54 jt ||g||_w [P].

## 3. Float norms mu(kt) = ||phi1 K_kt + jt phi0 S_kt|| in orthonormal Hermite L^2(w), N = 24 [E] (whc_norms.py)
| R \ source k | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| 100 | 1.73 | 0.78 | 0.46 | 0.32 | 0.25 | 0.20 | 0.17 |
| 200 | 2.44 | 0.78 | 0.40 | 0.27 | 0.20 | 0.16 | ~0.13 |
| 400 | 3.45 | 0.78 | 0.38 | 0.23 | 0.16 | 0.12 | 0.09 |

The rows grow with R at small kt because jt grows like sqrt(R). This growth is outweighed by E_1(R).

## 4. Block-inverse bound [P given the model hypotheses; the numbers are E]
**Hypotheses.**
- Let S_D be the block-diagonal solution operator. It includes the steady wake and all skew drift terms, and it satisfies sup_tau int ||S_k|| <= s_k.
- Let C be the base-vorticity ladder coupling, with ||C_{k,k'}(sigma)|| <= beta theta_1 E_1(e^sigma) mu_{k'}. This bound is non-increasing in sigma for sigma >= log R, so it is maximal at x = R.
**Claim.** The Volterra equation u = S_D f + S_D C u in L^inf_tau(l^inf_k(L^2_w)) has ||S_D C|| <= max_k Q_k. If max_k Q_k < 1, then the full ladder inverse satisfies ||S|| <= max_k s_k / (1 - max_k Q_k). The row-wise version also holds when the ladder is truncated at k >= k0, with the rows below k0 treated separately.
**Inputs.**
- s_k(R) = f(k^2 R/100), with f(n) ~ 0.609 n^{-0.69}. This is an interpolation of the wxi table [E].
- s_0 = 2: bordered k = 0 on phi0^perp [E, model; wxi section 6 is open].
- The j = 2 terms are added with theta_2 <= 0.3 [E]. They change Q by less than 3% at R = 100 and negligibly beyond.
**Results.** They are the table in section 0.
- The k = 0 row itself is Q_0 = 2 beta E_1 mu_1 = 4.3, 2.4 and 0.74 at R = 100, 200 and 400.
- The 0 <-> 1 2-cycle has gain about sqrt(Q_0 Q_1): 4.0 at R = 100, 2.0 at R = 200 and 0.56 at R = 400.
- **So the harmonic ladder is contractive only at R ~ 400** (theta_1 = 1). Scaling: Q is proportional to theta_1. With theta_1 = 0.5, R = 200 becomes marginal (2-cycle gain ~1.0).
**Caveats.**
- The Volterra bound is pessimistic. Mode 0 of harmonic k also decays at rate c_k x, and that is already in s_k. The 2-cycle product computed in section 2 has a negative-real (damping) sign at kt -> 0, so the true effect may be smaller [E, not shown].
- A sharper number needs the coupled-ladder Galerkin analogue of wxi_model.py (K <= 6 harmonics x 24 modes, seconds). It would give an [E] number only, not a certificate.

## 5. Uncertain inputs [E / open]
- **theta_1.** The FD orbit orbit_Re50_64x32_R100_K3.npy gives an O(1) ratio of harmonic-1 to harmonic-0 |omega| at mid radius (about 0.9 at ir = 48, assuming r-major layout). It is under-resolved further out, where harmonic 1 decays to ~1e-5 at the outer ring: the grid is Nt = 32 and dissipation is numerical. So theta_1 is taken in [0.5, 1.5] [E].
- The steady-wake-type truncations O(d) of wxi section 1, gaps (a), (b), (d) and (e) of wxi section 5, and the k = 0 block are unchanged.

## 6. MORNING_RUNS
None. The coupled-ladder float Galerkin would only refine an [E] number and would not close a named gap. So under the standing rule it is not proposed.

Files: whc_COUPLING.md (this file) and whc_norms.py (float norms; its last edit loops over R = 400 only).
