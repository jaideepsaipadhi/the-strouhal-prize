# odi_INV — k=0 inverse of Oseen + wake linearisation (T_R') at Re=50: reduction to scalars

Item "oseen-drift-inverse-bound" (prefix odi); this is wkl_FARFIELD open item 1, restricted to k=0.
Labels: [P] proved here; [P-model] proved for the boundary-layer (similarity-variable) far-wake model; [C] cited; [E] estimate; [open].
Units: D=2, U=1, nu=0.04, a=F/sqrt(4 pi nu)=1.975 [E, F~1.4], d(x)=a x^{-1/2} (0.1975 at x=100), beta=a/(2 sqrt nu)=4.94.
Only checks run: closed-form constants (Gamma function, one grid sup), a few seconds. **No MORNING_RUNS entry** (section 7).

## 0. Summary
1. **[P] Choice of the k=0 space.** b_0 = infinity in the k0x pair (k0ls, accepted). The loss sits in the velocity channel u_{0,2} <- F1 (the potential kernel d1 E).
   The vorticity channel has no loss. So this item bounds T_R'^{-1} in a **split space**: the wake sector Z (similarity frame, Gaussian-weighted L^2 and maximal-regularity norms, on Fix(S)), plus the remainder X_0^b (the k0x pair with the u_{0,2} weight (1+r)^{1/2} dropped to 1).
   Whether the flat pair X_0^b has b_0^b < infinity is hypothesis **H-b** (the k0ls counterexample gives |u_2| ~ c0 = O(1), which is consistent with H-b but does not prove it).
2. **[P] Fix(S) removes the neutral mode.** On Fix(S) the k=0 vorticity is odd in x2, so g is odd in eta. Hence its Hermite coefficients are c_n = 0 for all even n, and the OU spectrum on the wake sector is {-1/2, -3/2, ...}.
   The Oseen-paradox / log-divergence mechanism (neutral OU mode 0 fed by data) is absent on Fix(S) in the wake sector. What remains of D3-q's k=0 divergence is the far-field row (non-harmonic psi) and the potential channel, not the wake.
3. **[P-model] Wake terms are NOT a perturbation in X->Y, but they ARE small relative to the OU dissipation.** In the similarity frame, every wake term of T_R' at k=0 (drift w1, w2, and base vorticity v.grad omega_app, local part) is d(x) x (explicit profile constant) x (one of ||L g||, ||d_eta g||, ||g||).
   Maximal L^2 regularity for the self-adjoint OU operator has constant exactly 1 [P]. So the local wake loop has gain
   **q_loc(R) <= d/(1-d) (sqrt6 + 2*0.4289) + (d/2)(kappa_v) = 0.814 + 0.099 kappa_v at R=100**,
   with kappa_v an explicit profile constant (section 4; the loose bound is ~17.8, including the data-feedback term).
   The drift/w2 part alone is 0.814 at R=100, 0.537 at R=200 and 0.363 at R=400.
   **So the local wake loop does NOT close at R=100 in this crude form. It closes (q_loc<1) for R >~ 600 with the loose kappa_v, and plausibly for R ~ 300-400 once kappa_v is sharpened** [P-model; the kappa_v arithmetic is [P-model], its sharpness is [E]].
4. **[P] Assembly (Schur).** b_0' <= b^b/(1-theta) * [1 + b^b c_B c_C/((1-theta)(1-q))]. Every quantity is one of the finitely many scalars in section 6. Unlike wkl's circular route, q is not b^b*0.62: it is q_loc + (cross terms that decay like R^{-1/2}).
5. Verdict: **b_0 at Re=50 is reduced to 9 named scalars (section 6). 4 are in closed form here, 2 are 1-D quadratures, and 3 (b^b, H-b, the model-to-true transfer) are open.** No closure at R=100 is claimed. The model says R >~ 610 (loose kappa_v), or ~300-400 if kappa_v is ~3.

## 1. The operator (k=0, steady)
T_R' zeta = div( U_app zeta + v omega_app ) - nu Delta zeta on r>R (interior r<R as T_R), with v = BS(zeta), U_app = e1 + w_app, and omega_app = curl w_app.
Split w_app = w^g + w^p:
- the Gaussian (wake) part w^g, which carries the factor e^{-eta^2/4} in eta = y/sqrt(nu x);
- the potential part w^p: the source (F/2pi) x/|x|^2, the phi2 companion of wk0, and the dipole.
omega_app is purely Gaussian: its off-wake part is <= e^{-36} at the wake-sector edge (wk0 item 12).
- A_pot zeta := div(w^p zeta). [P, k0x_FIX sec. 3 algebra] ||A_pot||_{X_0^b -> Y_0} <= C_p (1+R)^{-1/2}, with C_p := sup_{r>R} (1+r)|w^p| (F/2pi = 0.223 from the source, plus |d| and 0.977 R^{-1/2} from the companions) [E values].
- A_wake zeta := div(w^g zeta + v omega_app). This is the non-perturbative part (wkl sec. 3: norm ~0.42 in X->Y; wxi sec. 3: ~13/k at k>=1).

## 2. Similarity frame and Fix(S) [P]
zeta = x^{-1/2} g(tau, eta), tau = ln x, eta = y/sqrt(nu x). Then (d_x - nu d_yy) zeta = x^{-3/2}(d_tau - L) g, where L = d_eta(d_eta + eta/2).
The model drops -nu d_xx, which is O(nu/x) relative [E, standard].
- L is self-adjoint and <= 0 in L^2(w), w = e^{eta^2/4}. Its eigenfunctions are phi_n = d_eta^n e^{-eta^2/4}, with L phi_n = -(n/2) phi_n and ||phi_n||_w^2 = 2^{1-n} sqrt(pi) n!.
- Physical meaning: w = e^{s/(2nu)} (since s ~ y^2/2x), i.e. exactly the Oseen off-wake decay factor.
- Ladder identities [P, checked by hand]:
  - d_eta phi_n = phi_{n+1};
  - A phi_n = -(n/2) phi_{n-1}, with A = d_eta + eta/2;
  - eta phi_n = -2 phi_{n+1} - n phi_{n-1};
  - L d_eta = d_eta (L - 1/2).
- Orthonormal basis psi_n: d_eta psi_n = sqrt((n+1)/2) psi_{n+1}, and d_eta^{-1} psi_n = sqrt(2/n) psi_{n-1} for n>=1.
- **Fix(S):** omega_0 is odd in x2, so g(-eta) = -g(eta) and c_n = 0 for even n. Every term of T_R' preserves parity (w1 even, w2 odd, omega_app odd). So the wake problem lives on span{psi_1, psi_3, ...}, where -L >= 1/2.
- Consequences on odd g [P]:
  - ||d_eta g||_w <= 2 ||Lg||_w, since max over odd n of 2(n+1)/n^2 is 4, at n=1;
  - ||d_eta^2 g||_w <= sqrt6 ||Lg||_w, since max of (n+1)(n+2)/n^2 is 6;
  - ||A g||_w <= sqrt2 ||Lg||_w;
  - ||d_eta^{-1} g||_w <= sqrt2 ||g||_w <= 2 sqrt2 ||Lg||_w.

## 3. Exact OU propagator constants [P]
(a) **Maximal regularity.** For d_tau g = L g + h on (tau_R, inf) with g(tau_R) = 0 (inflow at x=R into the wake sector; see caveat G3), ||L g||_{L^2_tau L^2_w} <= ||h||_{L^2_tau L^2_w}.
   Proof: pair with -Lg to get (1/2) d_tau <g,-Lg> + ||Lg||^2 = <h,-Lg>. Integrate, and drop <g,-Lg>(inf) >= 0. On odd g, also ||g||_{L^2L^2} <= 2 ||h||.
(b) **Flux data, L^2(w).**
   - e^{tL} d_eta has norm sup_{m>=1} sqrt(m/2) e^{-mt/2}.
   - This gives int_0^inf ||e^{tL} d_eta|| dt <= sqrt(2/e) + sqrt2 e^{-1/2} = **2 sqrt(2/e) = 1.7155**.
   - The bound (2et)^{-1/2} is used on t<1, and the m=1 term on t>=1, where the sup is attained at m=1.
   - The d_eta-form data has zero mass, so no neutral mode is fed even without Fix(S).
(c) **Flux data, L^2(w) -> pointwise.**
   - Mehler kernel: e^{tL} d_eta H(eta) = e^{t/2} int G'_sigma(e^{t/2} eta - eta') H(eta') d eta', with sigma^2 = 2(e^t - 1).
   - Cauchy-Schwarz with ||G'_sigma||_2^2 = 1/(4 sqrt(pi) sigma^3) gives |.| <= (4 sqrt pi)^{-1/2} 2^{-3/4} e^{t/2}(e^t-1)^{-3/4} ||H||_w.
   - Its t-integral is (4 sqrt pi)^{-1/2} 2^{-3/4} B(1/4,1/4) = 0.3756*0.5946*7.4163 = **C_inf = 1.656**.
   - This bound ignores the weight P ~ sqrt(1+nu eta^2/2) of X_0. The weighted version C_inf^P is a 1-D Gaussian-integral sup (named in section 6, [open number, closed-form integrand]).

## 4. Wake terms in the frame; local loop gain [P-model]
Divide the steady equation by (1+w1^g) >= 1-d > 0 (the transport speed stays positive). This gives
 d_tau g = L g + m d_eta^2 g + (w2 term) + (base-vorticity terms) + h, with |m| = |1/(1+w1)-1| <= d/(1-d).
- **Diffusion coefficient:** cost <= (d/(1-d)) sqrt6 ||Lg||.
- **w2 (continuity gives w2 = -(d/2) sqrt(nu/x) eta e^{-eta^2/4} exactly for the leading wake):**
  - the term is -(d/2)(1-d)^{-1} eta phi0 d_eta g;
  - sup|eta phi0|/2 = sqrt2 e^{-1/2}/2 = 0.4289;
  - cost <= (d/(1-d)) 0.4289 * 2 ||Lg||.
- **Base vorticity, local part** (the velocity of the wake-sector zeta itself):
  - u1 = -sqrt(nu) G with G = d_eta^{-1} g;
  - v2 = sqrt(nu) sqrt(nu/x) int_0^eta (d_tau - eta'/2 d_eta') G;
  - omega_app = beta x^{-1} eta phi0.
  - v1 d_x omega_app -> (d/2) G (1 + eta/2 d_eta)(eta phi0) = (d/2) G * 2 phi3. The identity (1 + eta/2 d_eta)(eta phi0) = 2 phi3 is [P]: ||2phi3||_w = 3.261, and the grid sup is 0.976.
  - v2 d_y omega_app -> (d/2)[int_0^eta ...](-2 phi2).
  - Using d_eta^{-1} d_tau g = A g + d_eta^{-1}(perturbation + h) and |int_0^eta f| <= pi^{1/4} ||f||_w, these are bounded by (d/2) kappa_v (||Lg|| + ||h||).
  - kappa_v <= 0.976*2sqrt2 + 2.663*pi^{1/4}*(sqrt2 + 2sqrt2) ~= 2.76 + 15.0 = 17.8 [P-model arithmetic, loose]. The data-feedback part has constant (d/2)*2.663*pi^{1/4}*sqrt2.
  - An honest summary: 0.099*kappa_v <= ~1.76 at R=100. **This term is the weakest link in the estimate** and is where a sharper (Hermite-matrix) bound is needed; see G1.
- Totals, local loop: q_loc(R) = (d/(1-d))(sqrt6 + 0.858) + (d/2) kappa_v.
  - Drift + w2 part: 0.814 / 0.537 / 0.363 at R = 100 / 200 / 400.
  - Adding the kappa_v part (loose) gives q_loc < 1 only for d <~ 0.08, i.e. **R >~ 610 with the loose kappa_v**, and R ~ 300-400 if kappa_v is sharpened to ~3 [E].
  - The loop gain does not need integrability in tau: it is pointwise in d(x) <= d(R), because the OU dissipation (gap 1/2 on Fix(S)) pays for it. This is the gain over wkl's circular route.

## 5. Global assembly [P, given the scalars]
Write T_R' = T_R + A_pot + B C, where C: X_0^b -> Z restricts zeta to the wake sector and forms the Gaussian-weighted flux, and B: Z -> Y_0 is the divergence.
- ||C|| <= c_C := (2 sqrt pi)^{1/2} sup|profile| = 1.883 * sup|profile| [P: the Gaussian factor of the base flow makes w^g zeta square-integrable in L^2(w) from sup|g|].
- Let theta := b^b C_p (1+R)^{-1/2} < 1, and q := q_loc + q_x < 1. Here q_x is the cross (non-local) coupling:
  - outer velocity at the wake (the u^out d omega_app terms). On Fix(S), v2^out is odd, so |v2^out| <= |y| sup|d_x u1^out|. This gives a coefficient kappa_out d(R) nu^{-1/2}, times ||u||_{X_0^b} <= c_BS ||zeta||;
  - the feedback of the wake sector on r<R and on the off-wake arc (D3 (b),(c): exponentially small upstream plus an O(R^{-1/2}) dipole sheet), constant nu_N.
- Then (Woodbury / Neumann on the Schur complement)
  **b_0' <= b^b/(1-theta) * [1 + b^b c_B c_C /((1-theta)(1-q))]**, and on the wake sector alone ||g||_Z <= C_Z ||h||/(1-q).
  (This does not assume that b^b*||BC|| is small. That assumption is what made wkl circular.)

## 6. The finitely many scalars (Re = 50)
| # | scalar | status |
|---|---|---|
| 1 | C_OU = 2 sqrt(2/e) = 1.7155; C_inf = 1.656; max-reg constant 1; ladder constants sqrt6, 2, sqrt2 | [P] closed form |
| 2 | profile constants 0.4289, 3.261 (= 2||phi3||), 2.663 (= 2 pi^{1/4}), 0.976 | [P] closed form / grid sup |
| 3 | d(R) = a R^{-1/2}, i.e. F (drag at Re=50) | [E] F~1.4; must be a bordered unknown (wkl pt 5) |
| 4 | kappa_v (sharp) = norm of an explicit 3-term Hermite-ladder operator on odd modes | [open number; closed-form matrix, exact] |
| 5 | C_inf^P (weighted pointwise transfer) | [open; closed-form 1-D Gaussian sup + t-integral] |
| 6 | C_p = sup (1+r)|w^p| (source, phi2, dipole d) | [E]; d is open (wk0) |
| 7 | kappa_out, c_BS (outer velocity at wake; BS in X_0^b) | [open] |
| 8 | nu_N (wake-sector feedback on r<R) | [open; D3 (b),(c) 1-D quadratures] |
| 9 | b^b = ||T_R^{-1}||_{Y_0 -> X_0^b} at Re=50 with an EXACT steady (psi, omega) DtN | [open]; H-b itself unproved; D3-q says the current omann far-field row is not transparent at k=0, so no existing FD number (b23sweep48's 18.17 is at Re_c and in the old pair) is valid |

## 7. Gaps and honesty
- G1. kappa_v is loose. The d_tau G term produces a data-feedback piece and an implicit piece. A sharp bound is the operator norm of an explicit finite-band matrix in the psi_n basis (exact, no discretisation error, because the ladder closes). That would be a legitimate tiny computation. It is **not proposed**: a sharp kappa_v changes the R threshold, but it does not close any named gap while b^b and H-b are open.
- G2. Model to truth. Dropping -nu d_xx, the O(y^2/x^2) boundary-layer error (6% at the sector edge), the f2 and harmonic parts of U_app, and the lateral arc are all [E]. The k>=1 -> k=0 Reynolds-stress coupling (the omega_app,j terms) is excluded (k=0 block only).
- G3. The inflow condition g(tau_R) = 0 is not the true one: the wake sector receives the interior trace at x=R. That trace is a data term. It is bounded through ||e^{tL}|| <= e^{-t/2} on odd modes, so it costs sup||g(tau_R)||_w * 2 in L^2_tau. This is a boundary-trace constant tied to b^b [P structure, number open].
- G4. Norm transfer between Z (L^2_tau L^2_w) and the sup-weight X_0^b needs C_inf^P and a tau-L^2 -> sup_tau step. The step uses g_tau in L^2 plus Lg in L^2, which gives sup_tau ||(-L)^{1/2}g|| by interpolation [P]; with the pointwise bound of section 3(c) this gives the transfer.
- G5. H-b (finite b_0 in the flat pair) is the true root blocker and is not settled here. The u_{0,2} channel of the Oseen-e1 k=0 operator must be shown bounded (at most log R) in sup norm: k0ls's counterexample is O(1) there.
- Not verified by anyone: all of sections 4-5 are [P-model]. The constants of section 3 and the identities of section 2 are [P].

No MORNING_RUNS entry: no small computation is certain to close a named gap while items 7-9 are open.
