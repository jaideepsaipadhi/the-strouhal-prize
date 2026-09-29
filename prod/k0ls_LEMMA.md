# k0ls_LEMMA — k=0 exterior Oseen inverse in the k0x pair: the obstruction, a consistent exponent system, and the extended NK check
Item "k0-ls-dipole-oseen" (prefix k0ls). Pure mathematics.

Legend: [P] proved here. [P-model] proved for the whole-plane steady Oseen operator. [E] estimate or heuristic kernel count. [open] not done.

Tiny checks, each a few seconds:
- one 2-D quadrature for c0 (section 1);
- one 11-variable LP whose dual certificate is re-derived by hand in section 3. Script: scratchpad k0ls_lp.py, not in prod.

No MORNING_RUNS entry.

## 0. Setup
Flux form of the k=0 equation: L omega := d1 omega - nu Delta omega = div F, with F_i = u_i omega.
- Gamma is the fundamental solution of L. E = (1/2pi) log|x|.
- The velocity is u = O * F^perp, where O = Gamma I - grad grad Delta^{-1} Gamma is the Oseen tensor.
- Identity [P]: from d1 Gamma = nu Delta Gamma + delta we get d1 Delta^{-1} Gamma = nu Gamma + E. Hence
  - O_22 = d1^2 Delta^{-1} Gamma = nu d1 Gamma + d1 E,
  - O_12 = O_21 = -d2(nu Gamma + E),
  - O_11 = Gamma - d1(nu Gamma + E).
- The channel u_2 <- F1 is therefore the pure potential kernel d1 E = z1/(2pi|z|^2), plus a wake-small term nu d1 Gamma.

## 1. Main negative result: the k0x pair has b_0 = infinity, and the defect is local and polynomial, not a dipole-log
**Proposition 1 [P-model].** Take (X_0, Y_0) exactly as in k0x_FIX, with P = (1+r)^{1/2}(1+s) on F1 and on omega_0, and (1+r)^{1/2} on u_{0,2}. Then there are data F with ||F||_{Y_0} <= 2 sqrt 3, F1 odd in x2 (so on Fix(S)) and F2 = 0, such that
  (1+r)^{1/2} |u_{0,2}(x*)| >= (c0 - o(1)) sqrt(X),  where x* = (X, sqrt(X)/2).
Here c0 = ∫_{(0,1)^2} (t1/2pi)[1/(t1^2+(1/2-t2)^2) - 1/(t1^2+(1/2+t2)^2)] dt = 0.2132 (quadrature). The integrand is positive, so c0 > 0 [P].

Construction:
- F1 = X^{-1/2} sign(y2) on Q ∪ Q*, where Q = (X - sqrt X, X) x (0, sqrt X) and Q* is its mirror.
- On Q, s <= 1 and 1+r <= 3X, so P|F1| <= 2 sqrt 3.
- The d1 E part gives exactly c0 by scaling: area X times kernel X^{-1/2} times data X^{-1/2}. The sign is fixed because |x* - y*| > |x* - y|.
- The nu d1 Gamma part is O(X^{-1/2} log X): its L^1 mass on |z| < 2 sqrt X is O(log X).

Consequences:
- sup (1+r)^{1/2}|u_{0,2}| / ||F||_{Y_0} is at least of order sqrt X, which is unbounded, so **b_0 = infinity** in the k0x pair.
- The quotient norm does not help: ||div F||_{Y_0} <= ||F||, and u depends only on div F.
- Transfer to the exterior T_R: the data sit at distance ~X >> R from r = R, and the boundary correction is a regular Oseen field [E, standard]. So b_0 = infinity for T_R too.

**Corollaries [P].**
- The loss is sqrt(X), which is polynomial and local: it comes from the sqrt X x sqrt X box next to x. k0x §5 called it a global dipole-log. That is wrong. The genuine X^{-1/2} log X belongs to the OLD pair (F1 in W^{-2}), not to the P-pair.
- Even plain sup|u_{0,2}| grows like log X, because ∫_strip |z|^{-1} P^{-1} is about log X. So the defect is not a matter of weights on u alone.
- **Lyapunov–Schmidt on M_2 cannot repair it.** Two reasons:
  - (i) M_2 = ∫ x2 F1 is not even defined on Y_0. The wake line-density of |x2| P^{-1} grows like rho^{1/2}, so the integral diverges.
  - (ii) Any bounded rank-one correction changes u by one fixed profile. The counterexample family (X -> infinity) is not asymptotically in any finite-dimensional span, since the data supports are disjoint and escape to infinity.
- Option (a) is therefore **dead [P]**. The extended NK system needs **no extra scalar unknown**. The only natural candidate, the net force ∫F2, which multiplies Gamma ~ X^{-1/2} in u_1, is absorbed by the weights in section 2 (b1 = 3/8 < 1/2).

## 2. Option (b): a consistent exponent system with margin delta = 1/8
The weights are products (1+r)^alpha (1+s)^beta.
- Write the wake exponent as alpha (s ~ 0) and the off-wake exponent as alpha + beta (s ~ r).
- A product of such weights is bounded iff both exponents are <= 0, with constant 2^{max(beta,0)} because s <= 2r.

New k=0 pair (k != 0 is unchanged: u_k in W^{-1}, omega_k and F_k in W^{-2}):

| quantity | alpha (wake) | beta | off-wake |
|---|---|---|---|
| omega_0 | 7/8 | 1/2 | 11/8 |
| u_{0,1} | 3/8 | 1/4 | 5/8 |
| u_{0,2} | 5/8 | 0 | 5/8 |
| F1 | 5/4 | 1/2 | 7/4 |
| F2 | 3/2 | 1/2 | 2 |

Constraint families. For inverse and tail rows, "margin" means the inequality holds with slack >= delta.
- **(I) Oseen inverse kernel counts [E]** (Farwig dyadic wake decomposition, section 4):
  - wake: a <= f1; a <= f2 - 1/2; b1 <= f2 - 1; b1 <= f1 - 1/2; b2 <= f1 - 1/2; b2 <= f2 - 1/2; b <= f' - 1;
  - off-wake: a' <= f1'; a' <= f2' - 1/2; b' <= f' - 1; b' <= f - 1/2.
  - All hold with margin delta = 1/8 (tight ones: a/f2, b1/f2, b2/f1, a'/f2', b'/f1', b'/f1).
- **(B) Lemma B' [P]:**
  - F1 = u01 omega0: (5/4, 1/2) <= (5/4, 3/4).
  - F2 = u02 omega0: (3/2, 1/2) <= (3/2, 1/2).
  - output 0 from u_j omega_{-j}: W^{-3} = (3/2, 3/2) dominates both F rows.
  - output k from u_k omega0: (11/8, 1) >= (1, 1).
  - output k from u0 omega_k: alpha, beta >= 0.
  - **All constants are exactly 1. Bilinear constant 1, NK Lipschitz constant 2: unchanged [P].** Fix(S) parities are unchanged [P].
- **(T) Tail rows [P given H1–H4]** (pointwise, r > R):
  - w1 zeta0 -> F1: C_U (1+r)^{-1/8}(1+s)^{-1/2}.
  - w2 zeta0 -> F2: C_2 (1+r)^{-3/8}.
  - u01 omega_U -> F1: C_om (1+r)^{-1/8}(1+s)^{-3/4}.
  - u02 omega_U -> F2: C_om (1+r)^{-1/8}(1+s)^{-1/2}.
  - orbit terms into output 0: <= tau_j(R) + sigma_j(R).
  - into output k, U_k zeta0: tau_k (1+r)^{-3/8}.
  - **Theorem 1':** ||Delta_R||_{X -> Y_0} <= (1+R)^{-1/8}(C_U + 2 C_om) + C_2 (1+R)^{-3/8} + max_j(tau_j + sigma_j).
- **Sharpness of 1/8 [P, within the (I),(B),(T),(K) model].** Add these six constraints with weight 1/4 each:
  - I3: b1 <= f2 - 1 - d;
  - off-wake I: a' <= f2' - 1/2 - d;
  - off-wake I: b2' <= f1 - 1/2 - d;
  - B: f2' <= a' + b2';
  - K: f2 <= 3/2 (from u_j omega_{-j} in W^{-3});
  - T3: f1 <= b1 + 1 - d.
  - The sum gives 4d <= 1/2, so **d <= 1/8**. The system above attains it, so no power-weight pair of this form does better.

## 3. Quantitative verdict [P arithmetic, E inputs]
- (1+R)^{-1/8} = 0.562 at R = 100. With C_U = 1.975 and C_om = 4.234 (the wake-decay-constants values, [E]), the leading tail is 10.44 x 0.562 = **5.87 > 1**, before b_0 is applied.
- Closure needs b_0 x 10.44 x (1+R)^{-1/8} < 1, i.e. **R > 10.44^8 b_0^8 ≈ 1.4e8 b_0^8**.
- Option (b) is therefore mathematically consistent but numerically dead. It is worse than the k0x rate R^{-1/2}, which itself was invalid because b_0 = infinity.
- The polynomial margin cannot exceed 1/8 while the wake w is treated as a tail perturbation. This reinforces the referee's conclusion: the far field must be linearised about e1 + wake (w inside the exterior operator), not about e1.

## 4. The Farwig dyadic lemma (status of (I))
Statement sought: for data (F1, F2) in the weights of section 2, split dyadically into A_m = {2^m <= |y| < 2^{m+1}}, and each A_m further into wake and off-wake parts.
- Use the Farwig bounds on O and on grad Gamma:
  - |O| <= C|z|^{-1/2}(1+s(z))^{-1/2} in the wake and C|z|^{-1} outside it;
  - |O_12|, |O_22| <= C|z|^{-1};
  - |grad Gamma| <= C|z|^{-1}(1+s)^{-1}·(wake) plus near-field.
- Sum three regions: near (|y - x| < |x|/2), inner (|y| < |x|/2) and outer (|y| > 2|x|).
- Every sum that meets a constraint of (I) with margin delta is geometric, with ratio 2^{-delta}. The resulting constant is <= C_Farwig·(1 - 2^{-1/8})^{-1} ≈ 12·C_Farwig.
- Tight cases (margin exactly delta) still have geometric sums. Only zero-margin cases give logs.

Status:
- The exponent counts are [E]: done by hand from the kernel shapes, not written out with explicit C_Farwig.
- An explicit b_0 in the new pair is [open]. The explicit constants of the anisotropic Oseen kernel bounds (Farwig 1992, exterior version) have not been extracted.
- No log(e+R) statement is needed: with margin 1/8, b_0 is R-independent up to the interior (FD) block [E].

## 5. Status table
| item | status |
|---|---|
| O_22 = nu d1 Gamma + d1 E (u_2 <- F1 is the potential kernel) | [P] |
| b_0 = infinity in the k0x pair; loss sqrt X, c0 = 0.213 | [P-model]; exterior transfer [E] |
| M_2 undefined on Y_0; rank-one Lyapunov–Schmidt cannot fix it; option (a) dead | [P] |
| Extended NK system: no extra scalar needed | [P] (given option (b)) |
| Consistent pair, margin delta = 1/8, and delta <= 1/8 is sharp in the model | pair and dual certificate [P]; kernel-count model [E] |
| Lemma B' constant 1, Lipschitz 2 in the new pair | [P] |
| Theorem 1' tail (1+R)^{-1/8}(C_U + 2C_om) + ... | [P given H1–H4] |
| Closure at R = 100 | fails: 5.87·b_0 > 1 [P arithmetic on E inputs] |
| explicit b_0 / Farwig constants | [open] |

No MORNING_RUNS entry: no small run closes a gap. The obstruction is structural.
