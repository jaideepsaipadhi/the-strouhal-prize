# ASM_MPRIME — phase-aware bound for m1, m2 (d_Om M_k, d_Om^2 M_k) (item asm-dtnom-Mprime-dispersive)
Pure mathematics. The only run was asm_mprime_consts.py (closed-form arithmetic, seconds). No MORNING_RUNS entry.
Setting and notation are as in ASM_DTNM1: nu=0.04, R=100, sigma=k*Om, Om in [0.35,0.40], L = i sigma + d1 - nu Lap,
L w1 = -ik om, L w2 = -2ik w1, w_j|_R = 0, and |d_Om^j M_k g(theta)| = |int_{r>R} P(x_theta,y) w_j(y) dy|. The cutoff chi
(C^1 smoothstep, 0 for r<=R_a, 1 for r>=R_b), a1, a2, S_j and N_j = ||chi w_j||_1 are the same as in ASM_DTNM1 (reused).
The ASM_DTNOM "Kato cannot" obstruction is already bypassed by DTNM1. This note does NOT duplicate that; it sharpens it by
exploiting the wake PHASE (the i sigma term) instead of the modulus decay 1/delta.

## 1. Lemmas (PROVED)
- P1 (exact split). For |x|=R, P(x,y) = (|y|^2-R^2)/(2 pi R|x-y|^2) = 1/(2 pi R) + h(y), where h = (1/(pi R)) Re( x/(y-x) ).
  This holds because Re((y+x)/(y-x)) = (|y|^2-|x|^2)/|y-x|^2. h is harmonic on r>R, and d1^n h = (1/(pi R)) Re( x (-1)^n n!/(y-x)^{n+1} ). So on r>=R_a, with d=R_a-R,
  |d1^n h| <= T_n := n!/(pi d^{n+1}) and |grad d1^n h| <= U_n := (n+1)!/(pi d^{n+2}). (A float check of the identity at 3 points agrees to 1e-18.)
- P2 (pairing identity). Let w be smooth on r>R with chi w in L^1 and chi Lw in L^1, and let H be smooth and bounded, with bounded
  derivatives on r>=R_a. Then
      i sigma * I[H;w] = int chi (Lw) H + int (d1 chi + nu Lap chi) w H + 2 nu int w grad chi . grad H + I[d1 H + nu Lap H; w],
  where I[H;w] := int H chi w.
  Proof: L(chi w) = chi Lw + (d1 chi + nu Lap chi) w - 2 nu div(w grad chi) holds classically on r>R and as distributions on R^2.
  Test this against H*theta(y/rho), with a cutoff theta. The terms containing derivatives of theta are O(rho^-1)|chi w| on rho<|y|<2rho, and they vanish
  as rho->inf by dominated convergence (chi w in L^1). The formal transpose of L is i sigma - d1 - nu Lap.
  No gradient of w and no Fourier argument is needed, only chi w_j in L^1 (ASM_DTNM1, which rests on Lemma D / the tempered class).
- P3 (mean identity, H=const). I[c;w] = (c/(i sigma)) [ int chi Lw + int (d1 chi + nu Lap chi) w ]. The divergence commutator drops out EXACTLY,
  and no ||E||_1 or ||grad E||_1 appears.
- P4 (iterated phase expansion). H = d1^n h is harmonic, so P2 gives, with b_S(n) := S (a1 T_n + 2 nu a2 U_n),
      J0(n) <= (b_{S0}(n) + J0(n+1))/sigma,   J1(n) <= (k J0(n) + b_{S1}(n) + J1(n+1))/sigma,   J2(n) <= (2k J1(n) + b_{S2}(n) + J2(n+1))/sigma,
  where J_j(n) >= |I[d1^n h; w_j]| (w_0 = om), and the remainder is J_j(N) = T_N N_j (the crude L^1 bound of DTNM1). The constant part from P3 is
      |I[c;om]| <= c S0 a1/sigma,  |I[c;w1]| <= (k|I[c;om]| + c S1 a1)/sigma,  |I[c;w2]| <= (2k|I[c;w1]| + c S2 a1)/sigma.
  Final: m_j <= sqrt(202) [ S_j (R_b^2-R^2)/(2R) + |I[c;w_j]| + J_j(0) ]. This holds for ANY R<R_a<R_b and N>=0. The grid only selects the parameters.
  Why it gains: each step pays 1/sigma = 1/(0.35k) in place of ||E||_1 ~ pi/(2 delta) = 321 (k=1). The factorial growth n!/(sigma d)^n is harmless
  because sigma d >> 1. The remainder carries the old N_j times T_N/sigma^N, which is tiny.

## 2. Numbers (asm_mprime_consts.py; closed-form, remainder uses DTNM1's PROVED closed-form (a) E-norms)
| k | m1 new | (near / const / harm / rem) | DTNM1 (a) m1 | m2 new | DTNM1 (a) m2 |
|---|---|---|---|---|---|
| 1 | 873 | 540 / 31 / 300 / 56 | 9.4e4 | 3.4e5 | 9.0e7 |
| 2 | 946 | 500 / 26 / 420 / 24 | 4.1e4 | 6.4e5 | 4.4e7 |
| 3 | 1.08e3 | | 2.9e4 | 1.06e6 | 3.8e7 |
| 4 | 1.20e3 | | 2.3e4 | 1.55e6 | 3.8e7 |
| 8 | 1.63e3 | | 1.7e4 | 4.1e6 | 4.8e7 |
| 16 | 2.26e3 | | - | 1.1e7 | - |
Status: PROVED up to float rounding (closed-form evaluation of proved formulas; it is not interval arithmetic). Gains at k=1: about 100x for m1 and about 260x for m2.
The ||grad E|| crude/sharp issue (factor 40 in DTNM1) is now irrelevant: grad E enters only through the negligible remainder.
Growth: m1 ~ A + Bk, m2 ~ A' + B'k^2. This is now set by the Kato near-field sup S_j (linear/quadratic in k), not by the wake.

## 3. What remains / caveats
- The dominant term is now the NEAR annulus: S1 * area and the b-terms with small d=R_a-R. S1 comes from the crude Kato barrier of DTNOM/DTNM1
  (constant majorant eps0, p<=2R_b). A sharper near-field sup of w1 on R<r<R_b is the next lever (it is estimated to give 2-5x more). NOT done.
- Inherited dependencies: chi w_j in L^1 (DTNM1 E-representation, which needs Lemma D / tempered uniqueness; referee status pending), the S_j barriers, and Om in [0.35,0.40].
- Floats are not intervals. The margins are large (every term is monotone in the proved majorants), so an interval re-evaluation would not change a digit that matters.
  For that reason it is NOT proposed as a morning run.
- Design consequence: m1 <= ~1e3 is now at or below Lambda'_k (1.39e4, DTNL1). The psi-row down-weight required by M' drops from ~1e-4 to ~1e-3,
  and Lambda' (DTNL1) is now the binding DtN derivative.
