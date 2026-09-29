# blkrec_BOUND — block recursion over harmonics in place of the H-matrix comparison bound

Item: blockrec-bound. Prefix blkrec_. Standing rule respected: purely mathematical. The only computations were four
checks of a few seconds each, reading the stored orbit and evaluating the existing `orbit.resid` once (section 6), plus
formula arithmetic (section 4). No run was proposed in MORNING_RUNS.md, and no existing file was changed.

Tags: [PROVEN] means a complete argument under the hypotheses stated. [ESTIMATED] means it uses grid sups of the K=3
float orbit or literature expectations. [OPEN] means not done.

---------------------------------------------------------------------------------------------------------------
## 0. Why the H-matrix comparison bound has to go

ccert.py bounds ||A|| through |T^-1| <= <T>^-1 applied to the LU factors. For a triangular T this inequality is always
true, so it is not wrong. It is useless here, though: <U>^-1 grows like a product of |off-diag/diag| ratios along the
elimination, and when the cell Peclet number is >> 1 that product is exponential. The 2D model gave 5.5e32 against a true
value of 3.8 (NIGHT_LOG, coupled-cert). Any bound built on entrywise absolute values discards the skew-symmetry of
convection, and that skew-symmetry is exactly what makes the true operator well conditioned. The replacement below uses
inner-product (energy) estimates, which keep that cancellation.

---------------------------------------------------------------------------------------------------------------
## 1. Block structure

Orbit x(t) = sum_{|m|<=K} x_m e^{imOm t}, with velocity U(t) = sum U_m e^{imOm t} (div U_m = 0) and vorticity
W = curl U. Work in the Leray-projected L2 velocity space H (psi-omega is equivalent via v = curl psi). The complexified
linearisation acts on v = sum_k v_k e^{ikOm t}:

    (J v)_k = A_k v_k + sum_{1<=|m|<=K} B_m v_{k-m}                 (plus the bordered D, dOm and phase rows)
    A_k v   = ikOm v + P[ -nu Lap v + (U_0.grad)v + (v.grad)U_0 ]      (Oseen-type operator about the mean flow)
    B_m w   = P[ (U_m.grad)w + (w.grad)U_m ]                         (coupling through the base-orbit harmonics)

So J = D + E, where D = diag_k(A_k) and E is block-banded with bandwidth K (K=3 for the stored orbit).

Constants (sups over the domain, and over t where stated):
  a = sup_{x,t}|U|;  G_s = sup_{x,t}|sym grad U|;  G = sup_{x,t}|grad U|   (time-dependent orbit)
  a_0, G_{s,0}, G_0: the same quantities for U_0 only;   u_m = sup|U_m|, g_m = sup|grad U_m|.

Hypothesis H1 (boundary): the problem is posed on the exterior domain with v = 0 on the cylinder and v -> 0 at
infinity, OR on the truncated annulus with an outer condition that makes Re<(U.grad)v, v> >= 0. The convective
boundary flux (1/2) int_{r=R} (U.n)|v|^2 is <= 0 on the outflow half and must be absorbed by the DtN. [OPEN] for the
omann Oseen DtN rows. This is the same gap as the "exterior not rigorous" item in NIGHT_LOG (N7).

---------------------------------------------------------------------------------------------------------------
## 2. Per-block resolvent bound [PROVEN under H1]

Let A_k v = f, with phi = ||f||, alpha = ||v||, g = ||grad v||. Take the inner product with v. Two facts are used:
<(U_0.grad)v, v> is purely imaginary by skew-symmetry, and |Re<(v.grad)U_0, v>| <= G_{s,0} alpha^2.

  real part:      nu g^2 <= G_{s,0} alpha^2 + phi alpha
  imaginary part: kOm alpha^2 <= phi alpha + a_0 g alpha + G_0 alpha^2

The real part gives g <= sqrt(G_{s,0}/nu) alpha + sqrt(phi alpha/nu). Young's inequality gives
a_0 sqrt(phi alpha/nu) <= eps alpha + a_0^2 phi/(4 eps nu). Therefore, for mu_k := kOm - Y_0 > eps > 0,

    ||A_k^{-1}||_{H->H}  <=  c_k := min_eps (1 + a_0^2/(4 eps nu)) / (mu_k - eps),
    Y_0 = a_0 sqrt(G_{s,0}/nu) + G_0,                                                         (2.1)
    ||grad A_k^{-1}||    <=  beta_k := sqrt(G_{s,0}/nu) c_k + sqrt(c_k/nu).                         (2.2)

(2.1) is the FF_CONSTANTS / MID_LEMMA1 lemma applied to a single block. (2.2) is new here and is needed to make B_m
relatively bounded.

Decay in k [PROVEN]: for fixed eps, c_k = (1+a_0^2/(4 eps nu))/(kOm - Y_0 - eps), which is O(1/(kOm)). Choosing
eps ~ sqrt(kOm) gives kOm * c_k -> 1 as k -> infinity, so ||A_k^{-1}|| ~ 1/(kOm) asymptotically. The rate is set by
the Young term: kOm c_k = 1 + O(a_0/sqrt(nu kOm)). Also beta_k = O((kOm nu)^{-1/2}). A gradient gain of only
half a power is the parabolic smoothing, and it is sharp.

Indicative numbers [ESTIMATED]: grid values from TAIL_CONSTANTS are a = 1.381, G_s = 3.41, G = 6.82, with nu = 0.04 and
Om = 0.38249. These are time-dependent sups used here as a conservative stand-in for the U_0-only ones. They give
Y_0 = 19.57, so (2.1) applies for k >= 52.

| k | c_k | kOm c_k | beta_k (k-3) | theta_k (3.1) |
|---|-----|---------|--------------|---------------|
| 55 | 23.5 | 495 | 4.5e3 | 2.0e3 |
| 60 | 4.75 | 109 | 113 | 49.9 |
| 80 | 0.559 | 17.1 | 10.3 | 4.5 |
| 100 | 0.231 | 8.85 | 4.9 | 2.1 |
| 150 | 0.077 | 4.43 | 2.17 | 0.93 |
| 200 | 0.043 | 3.26 | 1.45 | 0.62 |
| 1000 | 0.0040 | 1.51 | 0.35 | 0.15 |

---------------------------------------------------------------------------------------------------------------
## 3. Block recursion / Neumann series

### 3a. Diagonal-block Neumann series (relative bound) [PROVEN, but crude]
||B_m w|| <= u_m ||grad w|| + g_m ||w||, so ||B_m A_j^{-1}|| <= u_m beta_j + g_m c_j. Apply the block Schur test on
ell^2_k(H) to E D^{-1} restricted to the harmonics |k| >= k1. Each block row and block column has at most 2K nonzero
blocks, and beta_j and c_j decrease in j, so

    ||E_TT D_T^{-1}|| <= theta(k1) := (sum_{m != 0} u_m) beta_{k1-K} + (sum_{m != 0} g_m) c_{k1-K}      (3.1)

and ||J_TT^{-1}|| <= c_{k1}/(1 - theta(k1)) when theta < 1. Using the indicative two-sided sums from TAIL_CONSTANTS,
sum u_m = 0.418 and sum g_m = 0.262, this gives theta < 1 only for k1 >= ~150 (see the table). The route is correct but
wasteful. The factor sqrt(G_s/nu) = 9.2 in beta, together with splitting U into U_0 plus perturbations, loses the fact
that B_m is itself convection by a divergence-free field.

### 3b. Better tail: a coupled energy estimate on the tail subspace [PROVEN under H1]
Let P_T project onto the harmonics k >= k0 (one-sided ladder; negative k follow by conjugation). For v in range(P_T),
the space-time inner product gives

    <P_T J v, v> = <J v, v>,   and   <(U(t).grad)v, v>_{L2(space-time)} = 0   (div U(t) = 0 for every t, H1).

This holds because P_T v = v and P_T is orthogonal. All couplings B_m that stay inside the tail are therefore absorbed.
Convection by the whole time-dependent U is skew, and only the stretching term (v.grad)U is left, bounded by G_s and G
sup'd over t. The per-block argument then goes through with U_0 replaced by U(t):

    ||J_TT^{-1}|| <= c_{k0}(a, G_s, G)        (formula (2.1) with the time-dependent constants).     (3.2)

This is the time-dependent Lemma 1 (MID_LEMMA1), now placed inside the block framework. With the indicative
constants it gives k0 >= 52 (c = 476 at 52, 4.75 at 60, 1.18 at 70). This is the tail bound to use. Proven modulo H1
and modulo rigorous sup enclosures.

### 3c. Schur complement coupling core and tail [PROVEN algebra]
Let C = {|k| < k0} (with the bordered scalars D, dOm and phase) and T its complement. J_CT and J_TC are nonzero only on
the interface harmonics k0-K <= |k| < k0+K. Then

    S = J_CC - J_CT J_TT^{-1} J_TC,
    ||J^{-1}|| <= ||S^{-1}|| (1 + ||J_TT^{-1} J_TC||)(1 + ||J_CT J_TT^{-1}||) + ||J_TT^{-1}||,
    ||S^{-1}|| <= ||J_CC^{-1}|| / (1 - ||J_CC^{-1}|| ||J_CT|| ||J_TT^{-1} J_TC||)   (denominator > 0).     (3.3)

Here ||J_TT^{-1} J_TC|| <= (sum_{m} u_m) beta_T + (sum_m g_m) c_T, where beta_T is (2.2) with the time-dependent
constants. That is the same relative bound as 3a, but it is needed only at the K interface harmonics. For J_CT, the
unbounded derivative must fall on a core function. Take the adjoint form: bound ||J_CT J_TT^{-1}|| through the
adjoint tail estimate, which has the same constants because -U.grad is also skew. A weighted core norm is not needed.

### 3d. Recursion inside the core [PROVEN algebra; applicability ESTIMATED]
Group the core harmonics into super-blocks of K consecutive harmonics. J_CC is then block-tridiagonal. Backward block
elimination from the top gives

    S_top = A_top,   S_j = A_j - E_{j,j+1} S_{j+1}^{-1} E_{j+1,j},
    s_j := ||S_j^{-1}|| <= c_j / (1 - c_j ||E_{j,j+1}|| s_{j+1} ||E_{j+1,j}||)     (with relative norms as in 3a).  (3.4)

This recursion is stable as long as the denominators stay positive. For large j, s_j ~ c_j, so it is stable. It cannot
reach the bottom. Mean-flow theory (Barkley 2006, EPL 75) says that the linearisation about the mean flow U_0 has an
eigenvalue close to +-iOm at Re ~ 50. So A_{+-1} is nearly singular: ||A_1^{-1}|| is large, and no diagonal-dominance
argument will certify k = 0, +-1 (+-2). [ESTIMATED: literature, not checked on this operator.] Also, J itself has the
time-translation neutral mode d_t x in k = +-1, which only the bordering removes.

Consequence: the harmonics |k| <= k_c (a few) must be certified as one coupled, bordered block. Its inverse bound comes
from a verified approximate-inverse residual,

    ||J_low^{-1}|| <= ||R|| / (1 - ||I - R J_low||),   R a computed approximate inverse.

This is not an LU comparison bound. The recursion (3.4) then bridges k_c..k0, and (3.2) covers the tail. The recursion
requires per-block (or per-super-block) bounds for k_c < k < 52, where (2.1) does not apply because kOm < Y_0. Those
bounds must also come from verified approximate inverses of single blocks of size 2n. They are cheap per block, but
they are computation, and none is proposed here (section 7).

---------------------------------------------------------------------------------------------------------------
## 4. Summary of the bound

    ||J^{-1}|| <= (3.3), with ||J_TT^{-1}|| from (3.2), J_CC^{-1} from (3.4) seeded by a verified low block,
                 and interface terms from (2.2).

No step multiplies absolute values of LU entries, so the Peclet blow-up of section 0 cannot occur. The price is that
every per-block number below k ~ Y_0/Om has to be computed, and cannot be derived analytically.

---------------------------------------------------------------------------------------------------------------
## 5. What is proven vs estimated

PROVEN (given H1, div U = 0, no-slip, and rigorous sup enclosures of a, G_s, G, u_m, g_m):
  - (2.1) the per-block resolvent bound, and the decay ||A_k^{-1}|| ~ 1/(kOm), with kOm c_k -> 1.
  - (2.2) the gradient bound beta_k = O((kOm nu)^{-1/2}).
  - 3a (the relative Neumann bound), 3b (the coupled tail energy estimate), and the algebra of (3.3) and (3.4).
ESTIMATED:
  - Every number. They come from the grid sups of the K=3 FD orbit, which are known to be lower bounds at the wall
    (TAIL_CONSTANTS).
  - The k0 ~ 52-60 threshold, and theta < 1 at k1 ~ 150 in 3a.
  - Near-singularity of A_{+-1} (from the mean-flow literature).
OPEN:
  - H1 for the omann DtN (accretivity of the convective flux at r = R).
  - Rigorous sup enclosures.
  - Verified bounds for the low bordered core and for the per-block values at k_c < k < 52.
  - The norm transfer from L2 velocity to the X-norm of ccert (sup|psi|/r, W^2|om|).

---------------------------------------------------------------------------------------------------------------
## 6. The 5.22e1 residual — diagnosed (checks of a few seconds, reading data + one resid evaluation)

`orbit.resid(a, X, eps, phi)` on orbit_Re50_64x32_R100_K3.npy with the ccert setup (Ann(64,32,100,nu=0.04,a=0.75), K=3):
  - max|F| = 52.238 at index 2044. That is the k=0 psi block, row i_r = 63 (the OUTER boundary), theta-index 28.
  - Every interior row in every harmonic is <= 8e-15, and all omega rows (wall and outer) are <= 8e-15.
  - The k=0 outer psi row G[-1] = dp + Lam P[-1] - fs has 32 entries up to 52.2. They are odd in theta
    (g(theta_j) = -g(-theta_j)) and oscillate at high angular frequency (sign changes between most neighbours).
  - The k=1 outer psi row is 1.3e-3. The k=2 and k=3 outer rows are ~1e-8.
  - The amplitude row: <phi, om_1> = 1.1005 (real, phase ~2e-17). With eps = 0 this row is 1.10. With eps = 1.1005 it is 0.
    The max stays 52.24 either way.
Conclusion [VERIFIED as a location; cause ESTIMATED]: the 5.22e1 is not an eps mismatch. The eps row contributes only
1.10. It sits entirely in the k=0 Oseen DtN outer rows of psi. That points to the DtN operator (a.Lam / s_src) having
changed since the orbit was converged: the "post-Lambda-fix" noted in NIGHT_LOG ff-constants. The orbit satisfies every
interior equation to round-off but not the current outer condition. A fit of g to span{sin, Lam sin, s_src} does not
absorb it (the remainder is 66), so the change is in the high-mode DtN symbols, not in the uniform-stream source. With
Rn = 100 scaling the row, the underlying Neumann mismatch in dpsi/dr is ~0.5.
Consequence: the stored orbit is a converged orbit of a slightly different (old-DtN) problem. It must be re-converged
with the current omann DtN before it is used as an NK center. (That is Newton on an existing converged orbit with a
changed outer row. It is the corb/orbit code's own job, and it is not proposed here, per the standing rule.)

---------------------------------------------------------------------------------------------------------------
## 7. MORNING_RUNS

Nothing proposed. The per-block verified inverses (k_c < k < 52) and the low bordered core would each be small. But
they cannot be certain to close the gap while H1 is open, the sup enclosures are non-rigorous, and the center orbit
does not satisfy the current DtN (section 6). Under the standing rule (propose only when absolutely sure, with the
referee's APPROVED mark, that the small run closes a specific gap) this does not qualify.
