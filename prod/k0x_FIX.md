# k0x_FIX — structural replacement for the k=0 block (item "k0-exterior-structural-fix", prefix k0x)

Legend: **[P]** proved here. **[C]** proved modulo a cited standard fact (named). **[E]** estimate/heuristic. **[open]** not done.
Pure mathematics. No runs. No MORNING_RUNS entry (reason in section 7).
Notation as in wc_NORMS / exk_EXTERIOR: s = r - x1, W = (1+r)^{1/2}(1+s)^{1/2}. The base mean flow is U_0 = e1 + w, with orbit harmonics (U_j, Omega_j) for j != 0.

## 0. Diagnosis: why no isotropic reweighting can work [P, scaling argument]
The obstruction in exk section 4 is the flux w·zeta_0. For isotropic sup-weights with flux weight A and vorticity weight P_0, the tail gives A|w|/P_0. The Oseen steady inverse, which is what b_0 measures, loses a factor (1+r)^{1/2} in the wake (O0 counts, Farwig scaling), so A <~ (1+r)^{1/2} P_0. The loop gain is then |w|(1+r)^{1/2} ~ C_U in the wake, independent of the weights. This explains why exk found a sharp O(1).

The way out is **anisotropy in the flux components**. The (1+r)^{1/2} loss comes only from the transverse flux F2, through d2 K_0 (width sqrt(nu r), length r). The longitudinal flux F1 enters as d1 K_0 * F1, which is approximately F1 plus a heat-type term (d1 = nu d2^2 on the parabolic scale). That channel is order 0 and loses no power of r. The base velocity is also anisotropic in the wake:
- the defect is w1 ~ r^{-1/2}·Gaussian;
- by continuity, d2 w2 = -d1 w1 ~ r^{-3/2} across a width sqrt(r), so w2 ~ r^{-1}.

The large component w1 therefore multiplies zeta into the harmless channel F1. The small component w2 feeds the lossy channel F2, where it is small enough to decay.

## 1. The new k=0 pair (only k=0 changes; X_k, Y_k for k != 0 are exactly wc_NORMS)
P := (1+r)^{1/2} (1+s). Facts [P]:
- W <= P <= W^2.
- P is submultiplicative: P(x+y) <= P(x)P(y), because 1+|x+y| <= (1+|x|)(1+|y|) and s is subadditive.
- |grad log P| <= 1/2 + 1 = 3/2 for r >= 1/2, because |grad s| = sqrt(2s/r) and sqrt(s)/(1+s) <= 1/2.

- **X_0:** ||v_0|| = sup |u_{0,1}| + sup (1+r)^{1/2}|u_{0,2}| + sup P|omega_0|, on Fix(S): omega_0 odd in x2, u_{0,1} even, u_{0,2} odd.
- **Y_0 (quotient flux norm):** ||g_0|| = inf over {F : div F = g_0} of max( sup P|F1| , sup W^2|F2| ).
- X, Y are l^1 over k as before.

Comparison with the old pair [P]: Y_0^new <= Y_0^old, since P <= W^2 and F2 is unchanged. So every old residual bound in Y_0 still holds. omega_0 carries a stronger weight (P >= W). u_0 carries a weaker longitudinal weight (1 instead of W) and a transverse weight (1+r)^{1/2} <= W. The weakening of u_{0,1} is forced by k0-oseen-flux: u_0 = E_0 * F^perp does not decay like W^{-1} in the wake.

## 2. Hypotheses on the fixed base/orbit data (not on the unknown)
- H1 [C, Babenko / Galdi Ch. XII steady far field; symmetric mean flow on Fix(S), so there is no lift and no circulation term]: |w1| <= C_U W^{-1}.
- H2 (new) [C, same asymptotics plus continuity; the wake transverse velocity is O(r^{-1}) and the potential part is O(r^{-1})]: |w2| <= C_2 (1+r)^{-1}.
- H3 [C, same as exk]: |omega_U| <= C_om W^{-2}.
- H4 (orbit, j != 0): (U_j, Omega_j) lies in X_j, so |U_j| <= a_j W^{-1} and |Omega_j| <= a_j W^{-2}. In addition:
  - tau_j(R) := sup_{r>R} W|U_j| -> 0;
  - sigma_j(R) := sup_{r>R} W^2|Omega_j| -> 0.
  Both hold via exponential wake decay e^{-c_j r}, c_j ~ nu j^2 Omega^2 [C GALDI_B; rates E].

None of C_U, C_2, C_om, tau_j, sigma_j is computed here [open numbers]. H2 is the one genuinely new input.

## 3. k=0 D3 tail in the new pair [P given H1–H4]
Delta_R v at output k=0 is div(1_{r>R}[w zeta_0 + u_0 omega_U + sum_{j != 0}(U_j zeta_{-j} + u_{-j} Omega_j)]). Use the flux itself as the representative (quotient norm <= this). Pointwise:
- w1 zeta_0 in F1: P·C_U W^{-1}·P^{-1}||v|| = C_U W^{-1} <= C_U (1+R)^{-1/2}.
- w2 zeta_0 in F2: W^2·C_2(1+r)^{-1}·P^{-1}||v|| = C_2 (1+r)^{-1/2}. This uses W^2/((1+r)P) = (1+r)^{-1/2}.
- u_{0,1} omega_U in F1: P·1·C_om W^{-2} = C_om (1+r)^{-1/2}.
- u_{0,2} omega_U in F2: W^2 (1+r)^{-1/2} C_om W^{-2} = C_om (1+r)^{-1/2}.
- U_j zeta_{-j} (both components, P <= W^2): W^2 |U_j| W^{-2}||v_{-j}|| <= W^{-1}·tau_j(R) <= tau_j(R)(1+R)^{-1/2}.
- u_{-j} Omega_j: W^2 W^{-1} |Omega_j| ||v_{-j}|| <= sigma_j(R)(1+R)^{-1/2}.

**Theorem 1 [P given H1–H4].**
  ||Delta_R||_{X -> Y_0} <= (1+R)^{-1/2} [ C_U + C_2 + 2 C_om + max_{j != 0}(tau_j(R) + sigma_j(R)) ].
So **eta_0(R) <= b_0(R)(1+R)^{-1/2} C_Sigma(R)**, where b_0(R) = ||T_R^{-1}||_{Y_0 -> X_0} in the new pair. The old sharp O(C_U) is gone. The decay rate is exactly R^{-1/2}, the same rate as k >= 1.
Closure criterion (explicit): eta_0 < 1 iff b_0(R) C_Sigma(R) < sqrt(1+R), which is 10.05 at R = 100.

**Robustness [P]:** any growth b_0(R) = o(R^{1/2}) still gives eta_0 -> 0. In particular the borderline logs of section 5 cannot destroy closure for R large.

## 4. Compatibility with k >= 1 and with Lemma B [P]
Inputs from k=0 into k >= 1 outputs (Y_k = W^2):
- **Tail.** U_k zeta_0: W^2 |U_k| P^{-1}||v_0|| = W|U_k|·(W/P) <= tau_k(R)(1+s)^{-1/2}. It decays only through tau_k(R). This is the old exk obstruction ("pairing with omega_0"), now reduced to orbit data: it is small iff the orbit harmonic velocity is small at r > R. At R = 100, k = 1, the rate is ~e^{-c_1 R} ~ 0.3 [E]. So **tau_1(R) is a new named quantity that must be bounded** [open number].
- **Tail.** u_0 Omega_k: W^2 |Omega_k|·max(1, (1+r)^{-1/2}) ||v_0|| <= sigma_k(R).
- The terms w zeta_k and u_k omega_U are unchanged (exk section 4, rate (1+R)^{-1/2}).
- So eta_k(R) <= b_k(R)[(C_U + C_om)(1+R)^{-1/2} + tau_k(R) + sigma_k(R)] [P given H].

**Lemma B' (bilinear, new weights) [P].** The pointwise counts for B(v,w)_k = div sum_j u_j omega_{k-j}:

| output | term | weight count | result |
|---|---|---|---|
| 0 | j = 0, F1 = u_{0,1} omega_0 | P·1·P^{-1} | 1 |
| 0 | j = 0, F2 = u_{0,2} omega_0 | W^2 (1+r)^{-1/2} P^{-1} | 1 |
| 0 | j != 0 | max(P, W^2) W^{-1} W^{-2} | <= W^{-1} <= 1 |
| k != 0 | u_0 omega_k | W^2·1·W^{-2} | 1 |
| k != 0 | u_k omega_0 | W^2 W^{-1} P^{-1} | (1+s)^{-1/2} <= 1 |
| k != 0 | j, k-j != 0 | as before | <= 1 |

Hence ||B(v,w)||_Y <= ||v||_X ||w||_X, and the quadratic (Lipschitz) estimate ||B(v,v) - B(w,w)|| <= (||v|| + ||w||)||v - w|| holds unchanged. **The NK Lipschitz constant 2 is unchanged.**
- Fix(S) is preserved by B, since the product of the even/odd parities is consistent [P].

**Weight lemmas [P].** P and W^2 are submultiplicative (section 1), and P has the Lipschitz bound |grad log P| <= 3/2. So every convolution/shift argument that used Lemma W or exk section 1 goes through for P. For k=0, u_0 is carried in X directly, so no local Biot-Savart constant is needed.

## 5. What the new pair costs: b_0 (the k=0 inverse) [E / open]
The whole difficulty has moved into one place: b_0(R) = ||T_R^{-1}||_{Y_0 -> X_0}. Exponent counts for the exterior steady Oseen part at a wake point at distance X, with data F1 in P^{-1} and F2 in W^{-2}:
- **omega_0 from F2** via d2 K_0 (near 0, near x, along the wake): X^{-1/2} each. This matches P^{-1} ~ X^{-1/2} in the wake. Off the wake, e^{-s/2nu} forces s(y) >~ s(x), so (1+s)^{-1} passes through (s subadditive). Borderline, no margin, as in O0 [E].
- **omega_0 from F1** via d1 K_0 = delta-type + nu d2^2 heat term: order 0, with a possible log (L^inf maximal-regularity failure). A local log is absorbed by the FD region r < R. A global log would give b_0 ~ log R, which Theorem 1 tolerates [E].
- **u_{0,2} from F1 (transverse force):** potential kernel ~ |z|^{-1}.
  - Without symmetry, the far integral of |y|^{-1} P^{-1} diverges logarithmically. On Fix(S), F1 is odd in x2 and the dipole cancellation gives ~ X^{-1/2} log X.
  - The weight (1+r)^{1/2} on u_{0,2} is therefore attained only **up to a log** [E]. This is the one place where a log is not just "b_0 ~ log R": it concerns the full exterior and makes b_0 potentially infinite.
  - Remedy [P as algebra]: replace (1+r)^{1/2} by (1+r)^{1/2}/lambda(r) with lambda = log(e+r), and F2's weight by W^2/lambda. Then the F2 row of Lemma B' is W^2 lambda^{-1}·lambda(1+r)^{-1/2} P^{-1} = 1, and it stays exact. Section 3 is also unchanged: the F2 rows gain a factor lambda^{-1} <= 1. The cost is that omega_0 from F2 in W^{-2}lambda data is X^{-1/2} lambda, which forces P -> P/lambda. That feeds back into the F2 row, and the chain regresses one log per step [E].
  - **This regress is the precise remaining obstruction.** It is logarithmic, not polynomial. It is exactly the borderline case of Farwig's anisotropic convolution lemma (data exponents (A,B) = (1,1)).
- **u_{0,1}**: bounded, borderline, on Fix(S) [E].

## 6. Status table
| step | status |
|---|---|
| Diagnosis: isotropic weights cannot close (loop gain invariant) | [P] scaling |
| New pair (X_0, Y_0) with anisotropic flux; Y_0^new <= Y_0^old | [P] |
| k=0 tail ||Delta_R|| <= C_Sigma(R)(1+R)^{-1/2} | [P] given H1–H4 (H2 is new) |
| eta_0 < 1 iff b_0 C_Sigma < sqrt(1+R) | [P] (explicit, computable once b_0, C's are numbers) |
| Lemma B' constant 1, Lipschitz 2, Fix(S) preserved | [P] |
| P submultiplicative, |grad log P| <= 3/2 | [P] |
| k >= 1 tail compatible; new term tau_k(R) from U_k zeta_0 | [P] formula; tau_1(100) ~ 0.3 [E] |
| b_0(R) finite / at most log R in the new pair | [E], log regress in the u_{0,2} <- F1 channel [open] |
| C_U, C_2, C_om, tau_j, sigma_j numbers | [open] |
| discrete far-field row (D3-q2), FD wall rows | [open], unchanged |

## 7. Why no MORNING_RUNS entry
A run could certify b_0(R) on the FD box in the new weights. But T_R contains the exact exterior Oseen part, whose boundedness in (Y_0, X_0) is the open log-borderline lemma of section 5. No small computation is certain to close that. So under the standing rule nothing is proposed.

## 8. Recommended next step (math)
Prove the anisotropic steady Oseen lemma for data (F1, F2) in (P^{-1}, W^{-2}) on Fix(S), with output in X_0 up to a log(e+r) factor, by Farwig's dyadic wake decomposition.
Then close the log regress in one of two ways:
- (a) Put a Lyapunov–Schmidt 1-D unknown on the odd transverse-force moment M_2 = ∫ x2 F1, which is the coefficient of the dipole-log term. Once M_2 is subtracted with an explicit profile, the remainder decays with margin.
- (b) Use weights (1+r)^{1/2-delta} for u_{0,2} and the F2 row, with delta > 0. This gives a polynomial margin, and Theorem 1 still decays like (1+R)^{-1/2+delta}.
Option (b) is the cheaper route. Its Lemma B' F2 row becomes W^2(1+r)^{-delta}·(1+r)^{-1/2+delta}P^{-1} = 1, which is still exact. The tail rows get (1+R)^{-1/2+delta}. Caution: omega_0 computed from F2 data in W^{-2}(1+r)^{delta} lands only in P^{-1}(1+r)^{delta}. So the omega weight must also drop to P(1+r)^{-delta}, and the u_{0,1}/F1 rows must be re-balanced. Whether this system of exponents has a consistent non-borderline solution is exactly the Farwig lemma question [E/open]. It is NOT claimed here. Option (a) is the structurally cleaner route.
