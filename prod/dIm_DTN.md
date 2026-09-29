# dIm_DTN: sign of Im of the outer boundary form (exact Oseen DtN), tail harmonics |k| >= Kt
Tags: [P] proved (sketch level, hypotheses stated), [E] estimate/number, [O] open. No computation run; no MORNING_RUNS entry.

## 0. Setting
T_R = interior operator on 1<r<R closed at r=R by the EXACT Oseen DtN for time frequency lam_k = k*Om
(D3_EXTERIOR.md: outside r=R the base flow is U_inf e1, U_inf = 1). Per harmonic k != 0 the interior field v_k has a unique
exterior extension w_k (r>R): i lam w + U d1 w - nu Lap w + grad p = 0, div w = 0, w -> 0, with continuous velocity
trace AND continuous normal stress (-p n + nu d_r w) at r=R. That is what "exact DtN" means.
Interior boundary form (outer normal e_r):
  b_k(v) := -nu int_{r=R} d_r v . conj v + int_{r=R} p conj(v_r) + (1/2) int_{r=R} U cos(th) |v|^2.

## 1. Main identity  [P]
Test the exterior equation with conj w over {r>R} (outward normal of the exterior is -e_r):
  -nu int Lap w.w~ = nu||grad w||_e^2 + nu int_{r=R} d_r w.w~,    int grad p.w~ = -int_{r=R} p w~_r,
  int U d1 w.w~ = -(1/2) int_{r=R} U cos(th)|w|^2 + i U Im int_e d1 w.w~ .
Matching traces/stress (v = w, same p, same d_r at r=R) gives
  (1.1)  b_k(v_k) = i k Om ||w_k||_e^2 + nu ||grad w_k||_e^2 + i U Im int_{r>R} d1 w_k . conj w_k.
Hence
  (1.2)  Re b_k = nu||grad w_k||_e^2 >= 0          -> this PROVES the Re half of (H_DtN) in ccn_NORMS.md.
  (1.3)  sign(k) Im b_k >= |k| Om ||w_k||_e^2 - U ||grad w_k||_e ||w_k||_e
                        >= (|k|Om - U^2/(4 eps nu)) ||w_k||_e^2 - eps nu ||grad w_k||_e^2.
So the requested bound holds in the form
  sign(k) Im b_k >= -c_b ||w_k||_e^2 - eps nu ||grad w_k||_e^2,  c_b = (U^2/(4 eps nu) - |k|Om)_+,
with EXTERIOR norms on the right, uniformly in the angular mode n (no symbol needed; the identity is mode-free).
Decay needed for (1.1) [P sketch]: for k != 0 the exterior solution is in H^1(r>R): vorticity ~ e^{x/2nu} K_n(kap r),
kap^2 = 1/(4nu^2) + i k Om/nu, Re kap > 1/(2nu), so it decays exponentially in every direction; the potential part has no
log/source term (zero net flux, v = 0 on r=1) and no 1/r swirl (circulation at infinity Gam satisfies i k Om Gam = 0),
so it is O(r^-2), which is L2 in 2D. The case k = 0 is not needed (tail only).

## 2. How this enters Y0' and delta0'  [P]
Do NOT bound the exterior norms by interior ones (that would need a trace/DtN symbol constant that is O(1/nu)).
Glue instead: vt := v in 1<r<R, w in r>R. vt is in H^1 (continuous trace), solenoidal, and by (1.1)
  <L_R v, v>_{Omega_R} = <Lt vt, vt>_{r>1},  where Lt = linearisation about the base flow extended by U e1 for r>R.
(The boundary terms cancel exactly. This is the same statement as D3's "T_R is exactly L_lambda with Ubar_ext = U e1".)
Step 2(a) of tD0_TAIL.md and (1.3)-(1.4) of ccn_NORMS.md then run VERBATIM on vt over r>1, with
  a' = max(a, U) = a   (a = 1.381 [E] > U = 1),   G' = G, G_s' = G_s   (grad(U e1) = 0 outside),
the exterior contributing +|k|Om||w||^2 to Im and nu||grad w||^2 >= 0 to Re, both on the good side.
Therefore c_b = 0, y_b = 0:  Y0' = Y0 = G + a sqrt(G_s/nu),  delta0' = delta0,  delta1' = delta1  (ccn_NORMS (1.4),(1.5)).
Resolvent bound: D vt = f with f supported in Omega_R gives ||v||_{Omega_R} <= ||vt|| <= delta0 ||f||, so the interior
bound follows. Also ||grad v||_{Omega_R} <= ||grad vt|| <= delta1 ||f||.
Cross-side terms (Step 2(b)): the exterior base flow is steady (U e1), so it has no m != 0 harmonics and adds nothing.
In the bookkeeping of (1.3), if someone prefers the non-glued form: with eps the same eps as in (1.4), c_b = 0
whenever Kt*Om >= U^2/(4 eps nu). That is weaker than gluing and not needed.

## 3. Adjoint L*  [P, with one [O] caveat]
L* = -d_t - vbar.grad + (grad vbar)^T - nu Lap (Leray). Exterior adjoint problem: -i k Om w - U d1 w - nu Lap w + grad q = 0,
i.e. Oseen with reversed stream and time. Its DtN is the L2(r=R) adjoint of the Oseen DtN (Green's second identity for the
Oseen pair, both solutions decaying as in Section 1). The same computation gives
  b*_k = -i k Om ||w||_e^2 + nu||grad w||_e^2 - i U Im int_e d1 w.conj w,
  Re b*_k >= 0,  -sign(k) Im b*_k >= |k|Om||w||_e^2 - U||grad w||_e||w||_e.
So the sign flips exactly as the numerical range of D* is the conjugate of that of D. The S-test for D* uses -S, and
gluing again gives c_b* = 0, and the same Y0 and delta0. Hence ccn_NORMS' invertibility claim (bound for D and D*, plus
Fredholm index 0) needs NO boundary correction.
[O] The claim "adjoint of T_R's DtN closure = reverse-flow exterior Oseen DtN" is proved only via Green's identity for the
EXACT DtN. If the implemented closure is the truncated/approximate omann.py DtN rows (see D3 sec. 160: the psi row lacks the
exterior Biot-Savart part at k=0), then (1.1) holds only up to the row error E_k. That adds |<E_k v, v>| <= e_k ||v||^2 to
Y0 (y_b = sup_{|k|>=Kt} e_k). No bound on e_k exists yet.

## 4. Status
[P] Re b_k >= 0 and the good sign of sign(k) Im b_k (up to the harmless U-term), for all k != 0, uniform in n, for the exact
    Oseen DtN. For D and D*.
[P] Gluing: c_b = 0, Y0' = Y0, delta0' = delta0, delta1' = delta1. This closes (H_DtN) for the tail, given the exact DtN.
[E] a = 1.381 >= U = 1 is used so that a' = a. It is a grid sup (lower bound), so certify it (a >= 1 holds trivially, since
    vbar -> U).
[O] Consistency between the implemented DtN rows and the exact Oseen DtN (row error e_k for |k| >= Kt). Also the rigorous
    decay/regularity lemma for the exterior time-harmonic Oseen solution in 2D (sketched in Section 1; standard via Galdi
    Ch. VII/VIII type estimates, reference to be pinned).
