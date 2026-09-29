# phir_ROWS: exact k>=1 far-boundary psi rows with phi_R as the boundary unknown

Item phiR-row-assembly (prefix phir). This is math only. The only computation was a few-second evaluation of the closed-form constants below, which I checked twice. No .py file was modified. No MORNING_RUNS entry is proposed.
Notation follows wamp_BOUND.md:
- lam = 12.5, R = 100, beta = lam R = 1250, Om = 0.38249;
- mu_k = sqrt(lam^2 + 2 i lam k Om), delta_k = Re mu_k - lam, X_k = |mu_k| R, phi_k = ph mu_k;
- nu_m = |m| - 1/2, c = cos th.

## 0. The unknown and its scaling

The exterior vorticity is omega^ext = e^{lam rho c} phi, with (Lap - mu^2) phi = 0.

**NK boundary unknown.** Use the scaled trace
  Phi(th) := e^{beta} phi_R(th) = e^{beta(1-c)} omega_R(th),  Phi = Σ_n Phi_n e^{inth}.
This is the same object as phi_R, only multiplied by the constant e^beta, so that O(1) wake data has O(1) norm.

**Space.** X_w := { Phi : ||Phi||_w := Σ_n (1+n^2)|Phi_n| < ∞ }.
- (1+n^2) replaces n^2 so that the n = 0 mode is weighted too.
- The FD trace omega_R is a derived quantity: omega_R(th_j) = e^{-beta(1-cos th_j)} Phi(th_j), used in the interior collocation.
- Never invert this relation (upstream amplification up to e^{2 beta}; see wamp §1 caveat).

## 1. The psi row (task 1)

For k >= 1 and every m, from wamp §1 / wrow:

  (R d_r + |m|) psi_{k,m}(R) = R (M_{k,m} + E_{k,m}) = S_{k,m}.

**Main term, closed form in Phi.** Substitute omega_R e^{-imth} = e^{-beta(1-c)} Phi e^{-imth}:

  M_{k,m}[Phi] = (1/2pi) ∫_{-pi}^{pi} Phi(th) e^{-beta(1-c)} e^{-imth} G_{k,m}(th) dth,

  G_{k,m}(th) = ∫_R^∞ (R/rho)^{nu_m} e^{-(mu_k - lam c)(rho-R)} drho = R e^{R z} z^{nu_m - 1} Γ(1 - nu_m, R z),  with z = mu_k - lam c.

- The incomplete-Gamma form is exact, from the substitution rho = R + s. The integral form is the one to evaluate with interval quadrature.
- In Fourier form, M_{k,m} = Σ_n Phi_n A_{k,m,n} with A_{k,m,n} = (1/2pi) ∫ e^{-beta(1-c)} G_{k,m}(th) e^{i(n-m)th} dth.
- The weight e^{-beta(1-c)} is a Gaussian of width beta^{-1/2} = 0.028 at th = 0.

**Remainder, exact form.**

  E_{k,m} = e^{-beta} Σ_n Phi_n R^{|m|-1} ∫_R^∞ rho^{1-|m|} I_{m-n}(lam rho) (R/rho)^{1/2} e^{-mu(rho-R)} eta_{k,n}(rho) drho,

where K_n(mu rho)/K_n(mu R) = (R/rho)^{1/2} e^{-mu(rho-R)} (1 + eta_{k,n}(rho)).

## 2. Bounds (task 2)

### Lemma A (main term) [PROVED; Lemma 1 of wamp plus two elementary steps]

|M_{k,m}| <= C_{k,m} · e^{-beta} I_0(beta) · sup|Phi| <= 0.01773 C_{k,m} Σ_n |Phi_n|, with

  C_{k,m} := min{ (1 + nu_m/(R delta_k)) / |mu_k - lam| ,  R/(nu_m - 1) [only for |m| >= 2] }.

- The second entry uses ∫_R^∞ (R/rho)^{nu} drho = R/(nu - 1) for nu > 1. This caps the linear growth in |m|.
- e^{-beta} I_0(beta) <= 0.6267 beta^{-1/2} = 0.01773 is Lemma 2(a) of wamp. The true value is 0.01128.

### Lemma B (Olver, small n) [PROVED; DLMF 10.40(iii), constant pi/2 kept, which is conservative for |ph z| <= pi/2]

With eps_n = q e^q and q = pi|n^2 - 1/4|/(2 X_k), whenever eps_n < 1:

  |eta_{k,n}| <= 2 eps_n/(1 - eps_n).

**The (|mu|/Re mu)^{1/2} factor.**
- If you apply Olver directly at the complex argument, the prefactor ratio |sqrt(pi/(2 mu rho))| / |sqrt(pi/(2 mu R))| is exactly (R/rho)^{1/2}. No extra factor appears.
- The factor kappa_k = (|mu_k|/Re mu_k)^{1/2} appears only on the route via wamp Lemma 2(b), |K_n(mu rho)| <= K_n(Re mu rho). On that route it multiplies the phase-blind bound.
- kappa_1 = 1.00024, kappa_2 = 1.00093, kappa_3 = 1.00207. It is carried below as a safe multiplier.

### Lemma C (Laplace representation, all n up to N_gamma) [PROVED, new]

Start from DLMF 10.32.8, valid for |ph z| < pi:
  K_n(z) = sqrt(pi/(2z)) e^{-z} w_n(z), w_n(z) = Γ(p+1)^{-1} ∫_0^∞ e^{-t} t^p (1 + t/(2z))^p dt, p = n - 1/2.

(i) Upper bound. |1 + t/(2 mu rho)| <= 1 + t/(2|mu| rho), and w_n is decreasing on (0, ∞). So |w_n(mu rho)| <= w_n(X).

(ii) Lower bound on Re w_n(mu R). Write 1 + t/(2 mu R) = |.| e^{i theta_t}. Then:
- |theta_t| <= t s/(2X), with s = sin phi_k;
- |.|^2 >= (1 + t/2X)^2 (1 - t(1 - cos phi)/X);
- by Bernoulli, and cos x >= 1 - x^2/2:

  Re w_n(mu R) >= w_n(X) [1 - gamma_n],  gamma_n := p(1 - cos phi)<t>/(2X) + p^2 s^2 <t^2>/(8X^2),

  where <.> is the average under the density proportional to e^{-t} t^p (1 + t/2X)^p.

(iii) Moment bound. The factor (1 + t/2X)^p e^{-pt/2X} is decreasing in t. Chebyshev's association inequality then bounds the moments by those of Gamma(p+1, rate r), with r = 1 - p/(2X):
  <t> <= (p+1)/r,  <t^2> <= (p+1)(p+2)/r^2.

Hence |K_n(mu rho)/K_n(mu R)| <= (R/rho)^{1/2} e^{-Re mu (rho-R)} / (1 - gamma_n), so |eta_n| <= (2 - gamma_n)/(1 - gamma_n).

**Validity range.** gamma_n <= 1/2 holds for n <= N_gamma = 268, 191, 157 at k = 1, 2, 3.

### Theorem D (E in the phi-norm) [PROVED, given Lemmas B and C; constants evaluated in closed form]

Let c_{k,n} := min(Lemma B, Lemma C). Then for every m and every Phi with Phi_n = 0 for |n| > N_gamma(k):

  |E_{k,m}| <= (0.01773 kappa_k / delta_k) Σ_n c_{k,n} |Phi_n| <= (0.01773 kappa_k K_k / delta_k) ||Phi||_w,  K_k := sup_n c_{k,n}/(1+n^2).

- The I-bound and the rho-integral are wamp Lemma 2(a),(d). Their e^{beta} cancels the e^{-beta} in Phi.
- K_k = 6.897e-3 at k = 1, 2, 3. The sup is attained at n* = 17, where Olver meets Lemma C.
- Sample values of c_{1,n}: n = 1: 1.9e-3; n = 5: 0.066; n = 10: 0.33; n = 16: 1.59; n >= 20: about 2.0 to 2.01; n = 100: 2.01.

## 3. Operator norm entering Z (task 3)

The row functional is L_{k,m} : X_w -> C, with L_{k,m} Phi = S_{k,m}/R (psi-row scaling). Its norm is

  ||L_{k,m}|| <= N_{k,m} := 0.01773 [ C_{k,m} + kappa_k K_k/delta_k ].

| k | delta_k | C_{k,0..1} | K_k/delta_k | N_{k,|m|<=1} |
|---|---|---|---|---|
| 1 | 0.005845 | 4.853 | 1.180 | 0.1070 |
| 2 | 0.02330 | 1.590 | 0.296 | 0.0334 |
| 3 | 0.05212 | 0.958 | 0.132 | 0.0193 |

- For larger |m|, use C_{k,m} from Lemma A. For example, C_{1,8} = 15.4 and C_{1,16} = 6.90 (R/(nu - 1) cap), so N_{1,16} = 0.143.
- In DF_N, these rows enter as the dense block Phi -> psi-row, with entries A_{k,m,n} computed by interval quadrature of G. The block counts toward Z only through the part DF_N omits. If A is included exactly, only E enters Z/Z-tail, at 0.01773 kappa_k K_k/delta_k = 0.0209 / 0.0053 / 0.0023 (k = 1, 2, 3), in ||Phi||_w -> row units.
- A tail Phi_n with |n| > N_gamma(k) is NOT covered.

## 4. Honest assessment

**Verified (proved):**
- Lemmas A, B and C, and Theorem D, for Phi band-limited to N_gamma. Lemmas B and C rest on DLMF 10.40(iii) and 10.32.8 as cited.
- The constants in the tables, from closed-form evaluation.

**Estimated / caveat (important):**
- In ||.||_w, the n^2 weight hides the cost. A physical Gaussian wake of width beta^{-1/2} has Σ n^2|Phi_n| of about beta Σ|Phi_n| ≈ 1250 Σ|Phi_n|.
- So in natural (unweighted) units, the E-bound is about (0.01773/delta_1) · 2.01 Σ|Phi_n| ≈ 6.1 Σ|Phi_n| at k = 1. The main term is 0.086 Σ|Phi_n|. For n >= 20 the remainder is O(1) relative, not 10%.
- Reason: for n^2 >~ X ≈ 1250, the true ratio K_n(mu rho)/K_n(mu R) carries the extra Debye damping exp(-(n^2/2mu)(1/R - 1/rho)), which is not small. The one-term main term G_m cannot represent it.
- wamp's "|E|/|M| ~ 0.1" holds only for content with n <~ 10. [ESTIMATE, from the Debye form; not proved as a lower bound.]
- Consequence for the NK design:
  - either accept the weighted norm, where the Z entry is small but the Y and radius scales grow by about beta;
  - or replace G_m by an n-dependent Debye kernel, M_{k,m} = Σ_n Phi_n A^{Debye}_{k,m,n}. Then E shrinks to the O(n^4/X^2 · phi_k^2)-type terms controlled by gamma_n.
  - The second option is recommended.

**Open:**
1. A Debye (uniform in n/X) main term with a rigorous remainder, DLMF 10.41 error bounds.
2. The tail |n| > N_gamma(k).
3. Interval quadrature for A_{k,m,n}. This is a later cheap run, not proposed tonight because the kernel choice (item 1) is not settled.

Files: /root/cyl/prod/phir_ROWS.md (this file). No code, no runs.
