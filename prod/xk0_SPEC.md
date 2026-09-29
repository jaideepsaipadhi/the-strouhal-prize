# xk0_SPEC: exact k=0, |m|<=1 psi rows at r=R (Re=50, R=100), wake decay, energy identity

Item psi-rows-k0-low (prefix xk0). This is mathematics only. No existing .py file was modified. There was one check, xk0_check.py (scipy quad, about 10 s, on exact Oseenlets). No MORNING_RUNS entry is proposed.
Conventions are those of xrow_SPEC §0, at k=0: nu=0.04, lam=1/(2nu)=12.5, beta=lam R=1250.
- L = nu Lap - d_1 and L* = nu Lap + d_1.
- q = nu d_r omega - c omega, c = cos th, s = sin th, ds = R dth.
- G(x) = (2 pi nu)^{-1} e^{lam x_1} K_0(lam|x|).
- omega^ext := -S q + D omega (xrow §1). Under row (O), its trace and flux are (omega, q).

## 0. Result in one paragraph
The three conditionally convergent moments M_{0,0}, M^c = ∫ omega x1/r^2 and M^s = ∫ omega x2/r^2 have limits that are exact boundary functionals of (omega, q). The drag coefficient D does not appear in the limit. It enters only in the finite-rho tail, as its leading term (-D/rho for M^s). D itself is an exact conserved boundary functional, I2.

The production NK works in Fix(S), where omega_0 is odd in x2. There M_{0,0} = M^c = 0 and Q = 0 hold identically. The only low row that is not trivial is:

  (R d_r + 1) b_1(R) = (R/pi) M^s + 2R,   where psi_0 ∋ b_1(r) sin th,
  M^s = - ∮_R h_w q ds + U_w,        (exact, with no remainder)

- h_w is the explicit single-valued "smoothed angle" of §2.
- U_w is an absolutely convergent upstream-sector functional. It is bounded by 28.3 ∮_R(|q|+|omega|)ds (crude bound), and it is exponentially small on the orbit.

## 1. Two conserved invariants [PROVED; VERIFIED]
Take the Green identity for L and L* on R<r<rho with a harmonic h. Then -∫ omega d_1h dA = J_h(rho) - J_h(R), where J_h(r) := ∮_r [h q - nu omega d_r h] ds.
- h=1 gives that Q := ∮_r q ds is independent of r.
- h=x2 gives that I2 := ∮_r (r s q - nu s omega) ds is independent of r.
- On the drag Oseenlet omega = -f1 d_2 G, the value is I2 = -f1 at r = 1, 3 and 10, to 1e-15 (xk0_check.py).
- omann's border() uses psi-source R*s_src*D. Its s_src_m equals the |m|-moment of omega_D = -d_2G with the sign (i m/(2 pi nu)), because s e^{zc} = -(1/z) Σ i n I_n e^{in th}. Hence D_code = -f1 = I2. The sign and normalisation of this last identification are derived from the code, not re-run [ESTIMATE, high confidence].
- So **D = I2 = i pi R [R(q_1 - q_{-1}) - nu(omega_1 - omega_{-1})]** (theta-Fourier coefficients at r=R). D is a boundary functional and does not need to be a free unknown. As a border row, "D = I2" is the consistent Oseen-exterior drag.
- Fix(S): omega and q are odd in theta, so Q = 0.

## 2. Exact M^s (sine part of M_{0,+-1}) [PROVED; VERIFIED]
Choose a weight w >= 0 with ∫w = 1, supported in the upstream sector [2pi/3, 4pi/3]. Take it to be the hat of height 3/pi centred at pi.
Define h_w(th) := th - 2pi W(th), where W(th) = ∫_{2pi/3}^{th} w, so that h_w = th for |th| <= 2pi/3.
- h_w is single valued, C^1 and piecewise C^2.
- d_1 h_w = -(s/r)(1 - 2pi w) and Lap h_w = -2pi w'/r^2.
- Green on R<r<rho gives, exactly for every rho:

  M^s(rho) := ∫_{R<r<rho} omega s/r dA = J_w(rho) - J_w(R) + U_w(rho),
  J_w(r) = ∮_r h_w q ds,   U_w(rho) = 2pi ∫_{R<r<rho} omega [ w s/r - nu w'/r^2 ] dA.

- Equivalent point-cut form (w = delta_pi): U = -2pi nu ∫_R^rho d_2 omega(-r,0) dr. Deriving it needs the convective cut term 2pi sin(alpha) omega, which vanishes only at alpha = pi.
- VERIFIED on the drag Oseenlet (nu=0.1, R=1, rho=4): direct 2D quadrature gives 0.7449447903421744. The identity gives 0.74494479034217 in both the point-cut and the hat form.
- Limit: by Lemma W (§4), J_w(rho) = O(rho^{-1/2}) -> 0, and U_w(rho) converges absolutely because the sector lies upstream. Hence

  **M^s = -J_w(R) + U_w(∞),   J_w(R) = 2 pi R Σ_m ĥ_w(m) q_{-m},   ĥ_w(m) = i(-1)^m sinc^2(m pi/6)/m, ĥ_w(0) = 0**

  with sinc x = sin x/x. The coefficients are O(m^{-3}), so the sum is exact on trig-polynomial data, with an explicit tail otherwise.
- U_w bound [PROVED, crude]. Lemma W gives |U_w| <= kappa_U ∮_R(|q|+|omega|) ds, where
  kappa_U <= m_inf C0 [∫_0^{3R} d^{1/2}(1+1/(4lam d)) min(pi, pi^{3/2}(2lam d)^{-1/2}) dd + pi∫_0^∞ d^{1/2}(1+1/(4lam d)) e^{-lam d} dd] = 28.31,
  with m_inf = 2pi(w_max/R + nu|w'|_max/R^2) = 0.0600 and C0 = (2pi nu)^{-1}(pi/(2lam))^{1/2} = 1.4105.
  - For y with cos th_y >= 0 the kernel is <= e^{-beta/2}.
  - On the orbit the upstream trace is exponentially small, so U_w is negligible there [ESTIMATE]. In Z it must be carried as an exact row term, or bounded by 28.3 times the upstream L1 trace.
- Finite-rho "Oseenlet" form, which is what border() does. Tail(rho) = ∫_{r>rho} omega s/r = -J_w(rho) + (U tail) = -D/rho + remainder.
  - On the pure Oseenlet the remainder is 0.005/rho^3 = O(rho^{-|m|-2}) [VERIFIED numerically: rho J = -0.99488, -0.99944, -0.99995 at rho = 1, 3, 10].
  - For general data the only rigorous rate here is O(rho^{-1/2}) (Lemma W). The O(rho^{-2}) bound for general boundary data is **not proved**. It is not needed, because the exact form above has no remainder.

## 3. M_{0,0} and M^c (only relevant outside Fix(S))
- h = log r gives M^c = -nu∮_R omega dth + Q·(log terms). If Q != 0, M^c diverges logarithmically.
  - With Q = 0: **M^c = -nu ∮_R omega dth** [PROVED: the far term nu∮_rho omega dth = O(rho^{-1}) by Lemma W].
- h = x1 gives M_{0,0} = J_{x1}(R) - lim J_{x1}(rho), where J_{x1}(r) = ∮_r(r c q - nu c omega) ds.
  - On the lift Oseenlet f2 d_1G, J_{x1}(rho) = nu f2/rho -> 0 (0.0033334 at rho=30), and the direct 2D quadrature M0(4) matches the identity to 1e-10 [VERIFIED].
  - For general data, Lemma W's absolute bounds give only O(1) for J_{x1}(rho), so the limit 0 is **not proved** (it needs the wake's odd/even cancellation).
- Structural remark [ARGUED, not fully proved]. Outside Fix(S), the decay of w requires Q = 0: otherwise Gamma(rho) grows like Q rho. The circulation at infinity Gamma_inf = Gamma_R + M_0 (Kutta–Joukowski, lift) is then free. The xrow m=0 row R psi_0' = M_0/2pi forces Gamma_inf = 0. That is correct in Fix(S) (vacuous there), but not for non-symmetric k=0 perturbations. Their correct m=0 far pair is {(O)_0, Q=0}, with Gamma_inf free.

## 4. Lemma W: wake decay of omega^ext [PROVED]
Ingredients:
- d := |x-y|, and E := exp(-lam(d - (x1-y1))) = exp(-lam (x2-y2)^2/(d + x1 - y1)) <= 1.
- DLMF 10.40(ii) bounds for real z > 0: K0 e^z <= (pi/2z)^{1/2}; K1 e^z <= (pi/2z)^{1/2}(1+3/(8z)); K1-K0 <= (pi/2z)^{1/2}e^{-z}/(2z).
- Using 2 lam nu = 1:

  |G(x-y)| <= (2pi nu)^{-1}(pi/(2lam d))^{1/2} E,   nu|d_{r_y}G(x-y)| <= (2pi nu)^{-1}(pi/(2lam d))^{1/2}(1+1/(4lam d)) E,
  |grad_x G| <= (2pi nu)^{-1} lam (pi/(2lam d))^{1/2} [1/(2lam d) + (1+3/(8lam d)) (e lam d)^{-1/2} E^{1/2}].

Hence, for r > R with d_x = r - R, and ||.||_1 := ∮_R(|q|+|omega|)ds:

  |omega^ext(x)| <= 1.4105 d_x^{-1/2}(1+0.02/d_x) ∮ E(x,y)(|q|+|omega|)(y) ds_y <= 1.4105 d_x^{-1/2}(1+0.02/d_x)||.||_1,

so omega^ext = O(rho^{-1/2}) uniformly, and grad omega^ext = O(rho^{-1}).

Arc integral: ∮_rho E ds_x <= 2(2pi(rho+R)/lam)^{1/2} + pi rho[e^{-lam(rho-2R)} + e^{-lam rho^2/(8(rho+R))}] (rho >= 3R), and the same holds for E^{1/2} with lam -> lam/2. Consequences:
- ∮_rho|omega| ds = O(1);
- ∮_rho|omega| dth = O(rho^{-1});
- ∮_rho|grad omega| ds = O(rho^{-1/2});
- ∮_rho|th||omega| ds = O(rho^{-1/2}), so J_w(rho) -> 0;
- with Q = 0, all modes satisfy |omega_m(rho)| <= C(1+|m|) rho^{-3/2}, and Σ_m|omega_m|^2 = O(rho^{-3/2}).
- Upstream (cos th <= -1/2), |omega^ext| <= K d^{-1/2} e^{-lam(3r/2 - 2R)} ||.||_1 for r >= 2R.

This is the rigorous O(rho^{-1/2}) bound invoked in xrow §4 step 3, for omega and grad omega.

## 5. Exterior psi for |m|<=1 and the energy identity of h1acc [PROVED in Fix(S), with one correction and one cited step]
1. psi^ext_{+-1}. The ODE (r^{-1}(r psi_1)')' = -omega_1 has general solution a r + b/r + particular. Write S(r) := ∫_r^∞ omega_1 = (1/2pi)(tail of M_1) = O(r^{-1/2}) (§2 and §4).
   - Then (R d_r + 1)psi_1(R) = R S(R) (plus the stream term 2R sin th, as in xrow) holds exactly when a = 0.
   - In that case psi_1 = O(r^{1/2}) and the mode velocity tends to 0.
   - So the §0 row is the correct decay condition, and its kernel (a r) is excluded.
   - m = 0 is vacuous in Fix(S). m >= 2 is covered by xrow §2.2, where the P* closed form M_m = -B_{m-1}/(m-1) holds at k = 0.
2. Pressure single-valuedness. In Fix(S) the fields F_th and F_int·tau are odd in theta, so ∮F·tau = 0 on every circle by symmetry. No decay argument is needed. (Outside Fix(S), Pi_ext = lim_rho ∮F·tau requires lim ∮_rho d_1w·tau ds = 0. This is open here.)
3. Energy flux at infinity.
   - The vorticity terms are PROVED to tend to 0 by Lemma W.
   - The velocity and pressure terms (∮|w|^2, ∮|grad w||w|, ∮|p||w| -> 0) are CITED: Galdi, IMTNS Ch. VII, 2D exterior Oseen asymptotics w = O(r^{-1/2}), grad w, p = O(r^{-1}). A self-contained mode/Schur proof from Σ|omega_m|^2 = O(rho^{-3/2}) is sketched but not written.
4. **Correction to xrow §4 step 3 [PROVED].** The interior block is linearised about U, and the exterior about U_inf = e1. With w of class C^2 across r=R (which the rows enforce), the tangential momentum gives
     d_s(p_int - p_ext) = -delta_tau,   delta_tau := [((U - e1).grad)w + (w.grad)U].tau   on r=R.
   - So the pressure does NOT match unless U = e1 and grad U = 0 at R.
   - h1acc (*) holds exactly with p = p_ext, and the U_inf flux cancels exactly as in h1acc.
   - With the interior p, one extra term appears. After integrating by parts, using v_r = d_s psi:
       E_p := Re∮_R (p_int - p_ext) conj(v_r) ds = ± Re∮_R delta_tau conj(psi) ds,
       |E_p| <= ||delta_tau||_{L2(r=R)} ||psi||_{L2(r=R)},   ||delta_tau|| <= d_R ||grad v||_{L2(r=R)} + sup_R|grad U| ||v||_{L2(r=R)}.
   - E_p must be added to Delta_H1. It needs the trace of grad v at R, which the H1 energy does not control. Use the X-norm, or absorb the term via the ω-row. This is a new gap for H1.

## 6. Verified vs estimated
- VERIFIED (xk0_check.py, ~10 s):
  - the M^s identity, in both the point-cut and the hat-cut form (agreement 1e-15);
  - I2 = -f1 conserved;
  - rho J_theta -> -f1, with an O(rho^{-3}) remainder on the Oseenlet;
  - the lift-Oseenlet M_0 identity, and J_{x1} = nu f2/rho.
- PROVED:
  - Q and I2 are invariants;
  - the exact M^s formula and its Fourier weights;
  - M^c when Q = 0;
  - Lemma W, with explicit constants;
  - the |m| = 1 row is equivalent to velocity decay;
  - single-valued pressure in Fix(S);
  - the pressure-mismatch correction E_p.
- ESTIMATED: D_code = I2 (sign and normalisation read off border()); U_w is negligible on the orbit.
- CITED: DLMF 10.40(ii) error bounds; Galdi's velocity and pressure asymptotics.
- NOT PROVED / OPEN:
  - an O(rho^{-2}) rigorous remainder for the finite-rho D form (not needed);
  - the limit of M_{0,0} for general non-symmetric data;
  - the m=0 row outside Fix(S) (Q=0 vs Gamma_inf=0);
  - E_p control in H1;
  - a sharp enclosure of U_w (28.3 is crude).
