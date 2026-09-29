# wnt_TRANSFER — from the similarity-frame bound on the wake core to exk's sup-W^2 norms (item wake-norm-transfer)

Labels: [P] proved (inside the stated model), [E] estimate / float / unproved identification, [open].
Model: the parabolic far-wake model of wxi_INVERSE §1 (code units B: nu=0.04, Omega=0.38249, a=1.975, beta=a/(2 sqrt nu)=4.94), harmonic k>=1, sector x>=R, |y|<=x.
Computation: one closed-form quadrature check (<2 s, inline python, not saved). No MORNING_RUNS entry (see §8).

## 0. Summary
1. **[P] Drift costs nothing in ANY lattice (sup-weighted) norm, not only in L^2(e^{eta^2/4}).** The drift -i gamma(tau) phi0 is an imaginary multiplication potential. So its propagator is pointwise dominated by the free OU propagator: |U_d f| <= U_0|f| (Kato/Trotter, §2). The wxi §3 obstruction ("drift not perturbative in X_k->Y, 13/k") is therefore an artefact of Neumann splitting. **No cutoff and no commutator are needed for the drift.**
2. **[P] The base-vorticity term B = i beta phi2 K_kt factorises** as (Gaussian-localised left factor phi2) x (bounded right factor K_kt: L^inf->L^inf, norm 2/kt; and L^2_w->L^inf, norm (2 sqrt pi)^{1/2}=1.883). This factorisation is the two-region argument. The wake-core frame is needed only on the range of B. The eta* cutoff commutator can then be taken to vanish (eta*=inf). With a finite eta* it costs the explicit terms in §5.3, which are worse.
3. **[P] Theorem L (pure lattice transfer, zeroth-order data).** b_k' <= b_k^lat / (1 - q_k(R)), with q_k(R) = A_k J_k(R), A_k = 2 beta C_phi/(k Omega sqrt nu) = 129.1/k and C_phi <= 1. **Explicit: C = 1/(1-q) when q<1.**

| R | k | q_k(R) | C = 1/(1-q) |
|---|---|---|---|
| 100 | 1 | 7.20 | fails |
| 100 | 2 | 1.48 | fails |
| 100 | 3 | 0.543 | 2.19 |
| 400 | 1 | 1.48 | fails |
| 400 | 2 | 0.257 | 1.35 |
| 400 | 3 | 0.086 | 1.09 |
| 1000 | 1 | 0.474 | 1.90 |
| 1000 | 2 | 0.074 | 1.08 |
| 1000 | 3 | 0.024 | 1.02 |
   J_k(R) = sup_x x^{1/2} int_R^x s^{-2} e^{-c(x-s)} ds, c = nu k^2 Omega^2. The q values are a 1-D quadrature [E as numbers, formula P]. An interval evaluation is trivial because the integrand is explicit and monotone.
4. **[P formula / E value] Theorem H (hybrid: wake-core similarity frame on the range of B).** b_k' <= b_k^lat [1 + E_sh(delta) + e^{delta/2} C_conv(delta) Sigma_k(delta)]. Here E_sh and C_conv are explicit (E_sh(0.02) = 0.258/0.129/0.086 at R=100, k=1/2/3; C_conv(0.02) = 1.38). Sigma_k is ONE model quantity: the L^2_w norm of the wake-model propagator restricted to the range of B (§5). **Replacing Sigma_k by an operator-norm product (max||S||~1 from wxi) gives 13.2 at k=1, R=100, which is useless.** wxi's "+6%" cannot be transferred by multiplying norms. It transfers only if Sigma_k itself is small, and wxi did not compute Sigma_k.
5. **Flux data d_eta H (lateral flux F2) break domination.** A one-step smoothing gives a loss factor C_f <= 2 sqrt(2 gamma_R)(1+o(1)) (~7.8 at k=1, R=100) on the flux share of b_k [P formula for the smoothing step; E for the share, ~10%] (§6). This is the weakest link.
6. **Net statement.** In the model, b_k' <= C b_k with C = C_0 (1 + (C_f - 1) phi_f):
   - C_0 = 1/(1-q) from Theorem L, or 1 + E_sh + 1.39 Sigma_k from Theorem H;
   - phi_f = flux share of b_k [E, ~0.1].
   **Rigorous and explicit at (R>=100, k>=3), (R>=400, k>=2), (R>=1000, all k>=1), modulo the flux share. At R=100 with k=1,2 the transfer is open.** It needs Sigma_k (a certifiable 1-D Hermite enclosure) or a sharper B-structure argument.

## 1. Norm dictionary [P]
Envelope: zeta = e^{-ik Omega x} x^{-1/2} g(tau, eta), with tau = log x and eta = y/sqrt(nu x). Then s := r - x = y^2/(r+x).
On the sector |y|<=x we have r <= sqrt2 x, so nu eta^2/(2 sqrt2) <= s <= nu eta^2/2. Set mt(eta) := 1 + nu eta^2/(2 sqrt2).
- **W^2 = (1+x)(1+s) is in [x mt, sqrt2 (1+1/R) x mt].**
- Hence ||zeta||_{X_k} (sector) <= kW N_X(g), with kW = sqrt2 (1+1/R) = 1.428 (R=100), where N_X(g) := sup_tau e^{tau/2} sup_eta mt|g|. The reverse inequality holds with constant 1.
- Data: flux form f = div F, with |F| <= W^-2 ||F||_Y. In the g-equation the source is h = x^{3/2} e^{ik Omega x} f. It splits exactly into three parts:
  - **(i) zeroth order:** h0 = -ik Omega x^{3/2} F1, with |h0| <= k Omega e^{sigma/2} mt^{-1} ||F||_Y;
  - **(ii) lateral flux:** d_eta H, with H = nu^{-1/2} x e F2 and |H| <= nu^{-1/2} mt^{-1} ||F||_Y;
  - **(iii) the x-derivative remainder:** absorbed by g -> g - x^{1/2} e F1. The shifted piece has X-norm <= ||F||_Y, which is negligible against b_k ~ 65/k [E], and it re-emits sources of types (i) and (ii) of the same order.
- Define N_Y(h0) := sup e^{-sigma/2} mt|h0|, and the lattice constant b_k^lat := N_X(U_0 rho) with rho = e^{sigma/2} mt^{-1}. By positivity (§3), b_k^lat = sup_h N_X(U_0 h)/N_Y(h) exactly. Its asymptotic value is 1/(nu k Omega) = 65/k [E, wxi §3]. **Identifying b_k^lat with the far-wake part of exk's b_k is [E]** (parabolic model; gaps wxi 5(b),(d)).

## 2. Lemma D (drift domination) [P]
Let U_d(tau, sigma) be the propagator of L - c e^tau - i V(tau, eta), with V real, bounded and continuous (here V = gamma(tau) phi0). Let U_0 be the propagator of L - c e^tau. Then **|U_d f| <= U_0 |f| pointwise.**
Proof. e^{hL} is positivity preserving (§3), so |e^{hL} u| <= e^{hL}|u|. Also |e^{-ihV} u| = |u|. Apply the Trotter product formula for time-dependent bounded perturbations (Kato), and pass to the limit in the positive-cone order. The real damping -c e^tau <= 0 only helps. ∎
Consequence: sup-weighted bounds for the drift problem are **identical** to the Oseen ones (b^lat). No eta* is needed.

## 3. Lemma M (Mehler facts) [P]
- **Kernel.** L = d(d + eta/2) is the Fokker-Planck operator of dX = -X/2 dt + sqrt2 dW. So (e^{uL}p)(eta) = int p(xi) N(eta; e^{-u/2} xi, sigma_u^2) d xi with sigma_u^2 = 2(1 - e^{-u}). The kernel is positive and mass preserving, and ||e^{uL}||_{inf->inf} = e^{u/2}.
- **Localisation.** |phi2| <= phi0 + phi2 = (eta^2/4 + 1/2) e^{-eta^2/4}, and e^{uL}(phi0 + phi2) = phi0 + e^{-u} phi2 >= 0. Hence **sup_eta mt e^{uL}|phi2| <= C_phi := sup_{u,t} (1 + sqrt2 nu t)(1 + e^{-u}(t - 1/2)) e^{-t} = 1.000** (value 0.99998, at u -> inf and t = 0) [P; checked on a grid].
- **Smoothing L^2_w -> L^inf.** Cauchy-Schwarz gives |e^{uL}v(eta)| <= ||v||_w Gamma_u(eta), with
  Gamma_u(0)^2 = [sigma_u sqrt(pi) sqrt(2 + 2e^{-u})]^{-1} and Gamma_u(eta) decreasing like exp(-eta^2/(2(2+2e^{-u}))).
  Values: Gamma(0.02) = 1.19, Gamma(0.1) = 0.81, Gamma(1) = 0.55. Since nu is small, mt changes these by < 1%.
- **B bounds.** For g in L^inf: ||B g||_w <= beta pi^{1/4} (2/kt) ||g||_inf, because ||phi2||_w = pi^{1/4}. Pointwise: |B g| <= beta |phi2| min((2/kt) ||g||_inf, 1.883 ||g||_w).

## 4. Theorem L (lattice transfer) [P in the model, zeroth-order data]
Let S be the full model propagator (drift + B). By Dyson expansion and Lemma D, |S h| <= U_+|h|, where U_+ is the positive propagator of L - c e^tau + |B| and |B| g := beta |phi2| K_kt g. [P: termwise domination; |B| has a nonnegative kernel.]
Let N(x) := e^{tau/2} sup mt |U_+|h||. Using ||g(s)||_inf <= e^{-s/2} N(s) together with Lemma M:
  N(x) <= b^lat N_Y(h) + int_R^x G(x,s) N(s) ds,  with G = A_k x^{1/2} s^{-2} e^{-c(x-s)}, A_k = 2 beta C_phi/(k Omega sqrt nu) = a C_phi/(nu k Omega).
Hence, when q = sup_x int G < 1, **N <= b^lat N_Y/(1-q)**. (Every finite x-truncation has finite sup N, so the absorption is legitimate.)
Remark: the separable-Gronwall alternative gives the factor e^{2A/sqrt R}, which is e^{25.8} at k=1, R=100. Absorption is the only usable form.
Why this fails at small k and R: the absolute value discards the zero mass of phi2 (the wxi nilpotency B_0^2 = 0, mode 2 decaying like e^{-u}), and keeps only the neutral mode phi0. This is the lattice counterpart of the energy failure |Re<Bg,g>| <= 12.4||g||^2 (wxi §2).

## 5. Theorem H (two-region: similarity frame on the core = range of B) [P formula]
**5.1 Identity [P].** S = U_d + S B U_d (time-ordered). Every wake-core object then appears as S acting on B U_d h, which lies in phi2 x L^inf, i.e. is Gaussian and belongs to L^2(e^{eta^2/4}). This is the exact place where the similarity frame is valid.

**5.2 Splitting at tau - delta [P].**
- For s in (tau - delta, tau), use the lattice bound. This gives E_sh(delta) <= beta C_phi (2/kt(R)) delta e^{delta/2}, which equals 0.258/0.129/0.086 at R=100 (k=1/2/3) for delta = 0.02.
- For s < tau - delta, write S(tau, s) = S(tau, tau - delta) S(tau - delta, s). The last step converts L^2_w to L^inf by the identity S(tau, tau - delta) = U_d + int U_d B S, using Lemma D and Lemma M:
  **C_conv(delta) = sup mt Gamma_delta + delta x 1.883 beta M_S C_phi**, which is 1.19 + 0.19 = 1.38 at delta = 0.02 (M_S := max ||S||_w <= 1 [E, wxi table]).
- Hence
  **N_X(S h) <= b^lat N_Y(h) [1 + E_sh(delta) + e^{delta/2} C_conv(delta) Sigma_k(delta)]**, with
  Sigma_k(delta) := sup_tau e^{tau/2} int_{tau_R}^{tau - delta} ||S(tau - delta, s) B(s)||_{L^inf -> L^2_w} e^{-s/2} ds.
- Sigma_k is a pure 1-D model quantity, computable by Hermite enclosure; it is exactly what wxi should have measured.
- The a-priori bound ||S B|| <= M_S e^{-c(x - x_s)} beta pi^{1/4} (2/kt) [E] gives Sigma <= A_k pi^{1/4} J_k / C_phi. This yields C_0 = 1 + 0.26 + 13.2 at k=1, R=100, which is worse than Theorem L.
- **Sigma_k is only small if the nilpotent/mode-2 decay survives the drift in L^2_w (the wxi float mechanism), and that has not been measured on this quantity. [open]**

**5.3 The commutator at eta* (if one insists on a cutoff) [P formula].** Let chi = 1_{|eta| <= eta*}, and apply the L^2_w model only to chi g.
- Leak through K_kt from |eta'| > eta* into B: <= beta (2/kt) sup_eta |phi2(eta)| e^{-kt(eta* - |eta|)} ||g||_inf. At kt = 0.765 and eta* = 8 this is ~ 2e-3 x beta (2/kt).
- The core embedding of sup data into L^2_w(core) costs (int_core e^{eta^2/4})^{1/2} ~ 2 e^{eta*^2/8}/eta* ~ 7e2 at eta* = 8.
- The smooth-cutoff commutator [L, chi] = 2 chi' d_eta + chi'' + (eta/2) chi' needs one more parabolic smoothing, with factor sqrt(2/pi) sigma_u^{-1}.
- Because B's left factor already localises, all three costs are avoidable. **The factorised form (5.1) is the correct two-region argument: region 1 is the range of B (Gaussian, where the similarity frame applies); region 2 is everything else, handled by domination (Lemma D).**

## 6. Lateral flux data [P formula, E value]
Domination fails for d_eta H. Steps:
- Duhamel U_d = U_0 - i int U_0 gamma phi0 U_d, and the bound |U_0(u) d_eta H| <= sqrt(2/pi) sigma_u^{-1} ||H||_inf [P, exact L^1 norm of the kernel derivative].
- For u <= delta0 = 1/(4 gamma) these give |U_d d_eta H| <= 2 sqrt(2/pi) sigma_u^{-1} ||H||.
- After delta0, apply Lemma D.
- Relative to the Oseen flux response this loses a factor **C_f <= 2 sigma_{delta0}^{-1}/<sigma^{-1}> ~ 2 sqrt(2 gamma_R) = 7.8 (k=1, R=100; gamma = k Omega a sqrt x = 7.55)** [E, since the ratio of time averages is estimated].
The flux share phi_f of b_k is ~ 1/(nu k Omega sqrt x)/(65/k) ~ 0.1 at x = 100 [E]. So flux data add ~ +0.7 to C at k=1, R=100, and less at larger R and k. A sharper route, which is open: commute d_eta through L using e^{uL} d = e^{-u/2} d e^{uL} [P], with [d, i gamma phi0] = i gamma phi0'.

## 7. What is verified vs estimated
- [P, model]: Lemma D; Lemma M (Mehler kernel, C_phi <= 1, Gamma_u, the B bounds); identity S = U_d + S B U_d; the Theorem L absorption; the Theorem H inequality with Sigma_k as defined; the norm dictionary constants (kW = 1.428).
- [E]: all numerical q, J, E_sh values (float quadrature; an interval version is trivial); M_S <= 1; the flux factor C_f and share phi_f; the identification of b^lat with exk's far-wake b_k; b^lat ~ 65/k.
- Not covered (unchanged from wxi §5): O(d) remainders (b), harmonic coupling omega_app,j (c), near-lateral x ~ R region (d), kappa2 (e), and k = 0.
- **Consequence for NK:** wxi's b_k' <= 1.06 b_k is NOT established in exk norms. What is established (model) is b_k' <= b_k/(1-q) in the regimes of the §0 table. At R = 100, k = 1, 2 no transfer constant is proved.

## 8. MORNING_RUNS
None proposed. Computing Sigma_k(0.02) for k=1,2 at R=100 by a certified Hermite march is small, but I cannot be sure beforehand that it will come out < ~0.5 (the float mechanism is plausible, not certain). By the standing rule it is therefore not proposed.

Files: wnt_TRANSFER.md (this file only).
