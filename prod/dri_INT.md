# dri_INT.md: weighted-integral replacement for sup d_R in Delta_H1 (item dR-integrated)

This is a math-only document; the only computation was a closed-form evaluation of model B taking under 1 s. Labels: [P] means proved here, conditional on the stated hypotheses. [E] means estimate or model constant.
Setting (NIGHT_LOG, dtn-accretivity-H1): the exact-DtN energy identity has the bad boundary term
  B_d(v) = (1/2) int_{r=R} d(theta) |v|^2 R dtheta,   d = max(0, -(U-U_inf).e_r) >= 0.
The current bound is B_d <= (d_sup/2)||v||_G^2, where G is the circle r=R and ||.||_G is L2 in arc length. The trace inequality ||v||_G^2 <= ||v||^2 + 2||v|| ||grad v|| and a Young step then give
  Delta_H1 = d/2 + d^2/(4 eta nu),  with d = d_sup = 0.197 [E].

## 1. Phi-map Jacobian fix [P]
On r=R with theta = phi - a sin phi, dtheta/dphi = J(phi) = 1 - a cos phi, so:
- u_r = R^{-1} d_theta psi = d_phi psi / (R (1 - a cos phi))
- d_s = R^{-1} d_theta = d_phi / (R J)
- arc measure: R dtheta = R J dphi
So B_d = (1/2) int d |v|^2 R J dphi. Every inequality below is written in arc length, so it is map-invariant. Any discrete evaluation in phi must carry J, and the tangential derivative must carry 1/J.
When a rigorous enclosure is needed, write g = d_phi psi (a finite trig polynomial) and multiply it by 1/J in [1/(1+a), 1/(1-a)]. The Lipschitz constant then needs the product rule: L_g max|1/J| + max|g| a/(1-a)^2.
At a = 0.975, max|1/J| = 40, which amplifies any d_s-based bound in section 3 by up to 40. Recommendation: use a = 0 on the ring r=R (J = 1), which is consistent with the ring-map-phi finding that the j>=1 rows are phi-limited.

## 2. Negative result: at H^1 level the integral gives no gain [P]
(a) Trace H^1 -> H^{1/2}(G), and H^{1/2}(G) is not contained in L^inf, so sup_G |v|^2 is not bounded by the H^1 energy. The failure is logarithmic, so no constant exists.
(b) Mode-split attempt. Write v|_G = sum_m v_m e^{i m theta}.
- Dirichlet principle in 1<r<R with v(1)=0: for m != 0, the minimum extension energy is 2 pi |m| |v_m|^2 (R^{2m}+1)/(R^{2m}-1) >= 2 pi |m| |v_m|^2. Hence ||Q_M v||_G^2 <= (R/(M+1)) ||grad v||^2 [P].
- Cauchy-Schwarz: sup |P_M v|^2 <= (2M+1)/(2 pi R) ||v||_G^2 [P].
- Result, for any beta > 0:
  B_d <= (1+beta) F (2M+1)/(4 pi R) ||v||_G^2 + (1+1/beta) (d_sup R /(2(M+1))) ||grad v||^2.
- For the gradient term to cost at most eta nu, the arc scale R/M must be of order eta nu/d_sup ~ 0.05. The low-mode term is then of order F d_sup/(eta nu) ~ 7/eta, which is worse than d_sup/2 + d_sup^2/(4 eta nu).
Conclusion [P, structural]: the H^1 energy cannot see that the weight is localized. The Young loss d^2/(4 eta nu) is already the optimal balance at the viscous scale nu/d. **The drop to about F/(2 pi R) is impossible with the energy norm alone.**

## 3. Gagliardo-Nirenberg route (needs tangential H^1 of the trace) [P]
Let L = 2 pi R. For periodic f = |v|^2, sup f <= mean f + (1/2) int |f'|. This gives
  sup_G |v|^2 <= ||v||_G^2 / L + ||v||_G ||d_s v||_G.
Use int d R dtheta = F. For any tau > 0:
  B_d <= (F/2)(1/L + 1/(2tau)) ||v||_G^2 + (F tau/4) ||d_s v||_G^2.
Therefore **d_eff = F/(2 pi R) + F/(2 tau)**, and Delta_H1(eta) = d_eff/2 + d_eff^2/(4 eta nu). The additional term (F tau/4)||d_s v||_G^2 must be paid somewhere else.

Required norm. ||d_s v||_G <= ||grad v||_G. A collar trace gives ||grad v||_G^2 <= delta^{-1}||grad v||^2_{collar} + 2||grad v|| ||grad^2 v||. This needs the tail lemma to carry H^2-level (enstrophy) dissipation nu||grad^2 v||^2 near r=R. Equivalently, the X-norm must contain ||grad omega|| or ||v||_{H^2(collar)}. Tangential H^{1/2+} of the trace is the minimal requirement (Brezis-Gallouet would need only H^{1/2} times a log of a higher norm).
The present energy-level tail lemma does not have this. The farwake enstrophy estimate has it only modulo its unresolved wall-flux term (NIGHT_LOG farwake-threshold caveat (i)). **[OPEN]**

The cost at enstrophy level [E, sketch]: 2(F tau/4)||grad v|| ||grad^2 v|| <= (nu/2)||grad^2 v||^2 + (F tau)^2/(8 nu) ||grad v||^2. This is an enstrophy-level shift of about (F tau)^2/(8 nu), which is 61 at tau = 10. If the enstrophy lemma has its own threshold k Omega > shift, then tau is bounded jointly by both levels. **Large tau is not free.**

## 4. Numbers (model B, nul_ETA.md: G0=2.62, U0=1.18, nu=0.04, Omega=0.38249, F=1.4, R=100) [E]
The baseline is Y0 = 12.17. dk0 is the energy-level k0 shift only.

| tau | d_eff | eta* | Delta_H1(eta*) | dk0 |
|---|---|---|---|---|
| inf (ideal) | 0.00223 | 0.004 | 0.0084 | 0.12 |
| 100 | 0.0092 | 0.018 | 0.035 | 0.48 |
| 30 | 0.0256 | 0.047 | 0.100 | 1.35 |
| 10 | 0.0722 | 0.123 | 0.301 | 3.97 |
| 3.6 (break-even) | 0.197 | 0.275 | 0.98 | 11.95 |
| sup d_R (current) | 0.197 | 0.275 | 0.98 | 11.97 |

For the gain to be real, tau must exceed 3.6. The enstrophy-level cost in section 3 grows like tau^2 (7.7 at tau = 10/sqrt(8), 61 at tau = 10). A realistic joint optimum is probably tau ~ 3-10, which gives a k0 shift of about 4-12 rather than 0.1. This is [E] and depends on the enstrophy lemma, which does not exist yet.

## 5. Caveats [E]
- F = int d R dtheta = drag holds only for the linear Oseen far-wake momentum deficit (k = 0). Pressure and k >= 1 vortex-street contributions are not accounted for, and C_d ~ 1.4 is assumed.
- The window width of about 4 is not used by section 3. Only the integral F enters. Width enters only if sup-in-window bounds are used, as in section 2.
- d_sup = 0.197 is still unenclosed.

## 6. Status
- [P] Section 1 Jacobian formulas. Section 2 no-go at H^1 level. The section 3 inequality and the formula for d_eff.
- [E] All numbers in section 4.
- OPEN: an H^2 or enstrophy-level tail lemma near r=R that includes the wall-flux term. Without it, keep d = 0.197 and the k0 shift of about +12.
- MORNING_RUNS: no entry. No small computation closes this gap.
