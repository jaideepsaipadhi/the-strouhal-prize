# MID_MIXED_SCALING: mixed-scaling Theorem T4'' (item mid-mixed-scaling, prefix mid_ms_)

Pure mathematics. The only run was mid_ms_check.py (<5 s): the Laurent expansion of Th^3 and the FFT l1-sums and tails of 1/Th^3 at R=25 and R=100. There is no MORNING_RUNS entry, because no small run closes a gap here (standing direction: a run is handed over only when we are absolutely sure, with referee agreement, that it closes the gap).
The file builds on MID_TRUNCATION (T2-T4), MID_TRUNC_BDRY (T4', the boundary rows), ASM_SCHUR §1 and the tail lemmas (MID_LEMMA1_v2, MID_L1H, MID_COERCIVE, MID_COER_SCHUR Thm J).
Tags: PROVED / INDICATIVE / MISSING.

## 0. Setting
- F: X -> Y is the original map (uncleared rows).
- M is the row multiplier of Lemma T2:
  - omega rows: M = w_om = e^{2xi} Th^3;
  - psi rows: M = w_psi = Th^3;
  - BC, drag, phase and amplitude rows: M = 1.
- Th = 1 - a(xi) cos phi, with delta(xi) = 1 - a = r^{-1/2}/4 <= Th <= 1 + a.
- P is the Galerkin coordinate projection (|k| < k0, n <= N, |m| <= M, plus the scalars) and Q = I - P. On rows, "coordinate" means C^(2) coefficients in xi (MID_TRUNCATION §3).
- Residual rows: F~(xbar) = M F(xbar) has harmonics <= 2K (T1). **Assume 2K < k0**, so the whole residual lies in P-harmonics. This holds for every k0 in play (k0 >= 35, K <= 12).

**Mixed map:** F^# := P M F + Q F = S F, where S := P M + Q.
The finite block, the band P_b and the residual are cleared. The tail rows are the original F.

## 1. S is invertible and the zero sets agree [PROVED]
In the P/Q split, S = [[PMP, PMQ], [0, I_Q]] (upper triangular).

Lemma 1.1: PMP is invertible on ran P. So S is invertible, with
S^{-1} = [[(PMP)^{-1}, -(PMP)^{-1} PMQ], [0, I_Q]].

Proof:
- H0 = L2(dtau) (x) L2((1-x^2)^{3/2} dx) (x) L2(dphi), with M = 1 on the scalar rows. In H0 the C^(2) basis is orthogonal, and so are e^{ik tau} and e^{im phi}. So P is an H0-orthogonal projection.
- M is a real multiplier with M >= m_- > 0 (m_- = delta_min^3 for psi rows, delta_min^3 for omega rows since e^{2xi} >= 1, and 1 on scalar rows).
- Hence <PMPu, u>_{H0} = <Mu, u> >= m_- ||u||^2 for u in ran P. So PMP is injective, and on a finite-dimensional space it is invertible. ∎

Corollary: F^#(x) = 0 <=> F(x) = 0, and DF^#(x) = S DF(x) for every x (S is linear and independent of x).

## 2. Block form: the tail is the ORIGINAL operator [PROVED]
DF^# = [[A^#, B^#], [C, D]] with:
- A^# = P M DF P. This is the finite certificate matrix of T4 (A_N after coefficient truncation). **It is unchanged.**
- B^# = P (M DF) Q = P_b (M DF) Q_b. This is the cleared band of T3/T4'. **It is unchanged.** It is finite in phi (width M̄+3), in xi (N̄+n_c+2) and in time (K); the boundary piece is as in MID_TRUNC_BDRY B1.
- C = Q DF P: ORIGINAL rows. This is new relative to T4; see §4.
- D = Q DF Q: the ORIGINAL tail. **So d = ||D^{-1}|| comes directly from MID_LEMMA1_v2 / MID_L1H (time tail) and MID_COERCIVE / MID_COER_SCHUR Thm J (space and joint tail), with no rescaling of constants.** This removes the (1+a)^3/delta^3 loss (up to 6.4e4 at R=100) and the commutator 3a/delta that §6.2 of MID_TRUNCATION feared.

Theorem T4'' [PROVED, given inputs]. Assume:
- the certificate items (i)-(iii) of T4 on A^# (Ã, delta_fin, g~ = ||Ã P_b||, b = ||B^#_c||);
- eps_c and the defect eta = eta_ext + eta_Lam as in T4 / T4';
- c^# >= ||C|| (§4);
- d >= ||D^{-1}||, GIVEN by the original tail lemmas in THEIR norm, with the transfer constants E_ts, E_st of ASM_SCHUR §3 as the only conversion.

Define a, g_B, b' = b + eps_c (plus the g_bd(b_bdry + eta_Lam) term of T4') exactly as in T4/T4'. If a_N(eps_c + eta) < 1 and theta^# = G^# d c^# < 1, where G^# = g_B b', then DF^#(xbar) is invertible and obeys the ASM_SCHUR master bound with (a, g_B, b', c^#, d).

Moreover, DF(xbar)^{-1} = DF^#(xbar)^{-1} S, so the NK operator for the ORIGINAL F has
||DF^{-1}||_{Y->X} <= ||DF^{#-1}||_{Y^#->X} * ||S||_{Y->Y^#}.

Proof: this is the ASM_SCHUR §1 algebra on the blocks above. The only change is that A, B are cleared and C, D are not; the algebra never uses how the rows were scaled. The last identity is DF^# = S DF with S invertible (§1). ∎

NK with the ORIGINAL F and x^* - xbar measured in X:
- the fixed-point map is T(x) = x - DF^#(xbar)^{-1} F^#(x) = x - DF(xbar)^{-1} F(x) (the same map);
- Y0 = ||DF^{#-1} F^#(xbar)||, with F^#(xbar) = P F~(xbar) + Q F(xbar);
- Z2 = ||DF^{#-1}|| ||S|| Lip(DF).
Nothing depends on the scaling except through the named constants.

## 3. Interface terms from the Th^3 row scaling on the P/Q cut [PROVED]
The scaling creates exactly three interface objects: PMQ (in S), (PMP)^{-1}, and the residual split.

(a) The Th^3 Laurent series is exact (sympy): Th^3 = ĉ0 + Σ_{j=1..3} ĉ_j (z^j + z^-j), z = e^{i phi}, with
- ĉ0 = 1 + 3a^2/2,
- ĉ1 = -(3a/2 + 3a^3/8),
- ĉ2 = 3a^2/4,
- ĉ3 = -a^3/8.

So PMQ is supported on the phi-band |m| in (M-3, M] × (M, M+3]: it is a FINITE band.

(b) Norm in l1_rho, phi part (weights rho^|m|, max column sum): ||P_phi Th^3 Q_phi|| = iota_phi := Σ_{j=1..3} |ĉ_j| rho_phi^{-j}. This is attained at column m' = M+1.
- a -> 1: iota_phi <= 15/8 + 3/4 + 1/8 = 2.75.
- INDICATIVE check at a(R): 2.53 (R=25), 2.64 (R=100) at rho = 1; 2.07 at rho = 1.2.
- Compare the full ||Th^3||_rho <= (1 + a rho)^3 <= 8 at rho = 1.
- The interface is O(1). **It is NOT small**, so it cannot be treated perturbatively. It is finite and exact, and enters only through ||S||.

(c) xi part. a(xi) = 1 - e^{-xi/2}/4 and e^{2xi} are entire. PMQ in n is supported within n_M of the cut. With the coefficient Chebyshev truncation at n_c (eps_c as in T2), the norm is <= Σ_{j=1..n_c} |ĉ^xi_j| rho_x^{-j} + eps_c.
For the omega row, e^{2xi} = e^{L(1+x)} has positive Chebyshev coefficients 2e^L I_n(L). They sum to R^2, so iota_xi(omega) <= R^2 at rho_x = 1. This is referee caveat 3 of mid-trunc, now localised: it is harmless iff the omega-row Y weight on P carries r^{-2}, i.e. the "original" omega row is defined as r^2 × (omega equation) on BOTH P and Q, and M_om = Th^3 only. **Recommendation: take M = Th^3 on both field rows, and put r^2 into the definition of F_omega itself** (the tail lemmas are then applied to the r^2-weighted row; their data norm is the physical one after the Jacobian, MID_COERN N5.4). Clearing still works, because Th^3 alone removes every 1/Th (T2).

(d) Hence ||S||_{Y->Y^#} <= max( ||PMP|| + iota, 1 ) <= ||Th^3||_rho <= (1 + a_max rho_phi)^3 in the max-split norm, with iota = iota_phi iota_xi. For the choice in (c) the bound is <= 8 at rho = 1. This multiplies only Z2 and never theta.

(e) ||(PMP)^{-1}|| is needed only if the certificate is to be read back into the original rows. The Hilbert bound of §1 (1/m_- = 64 R^{3/2}) is useless numerically. It is NOT needed by T4'', which works entirely with F^# and uses S only through ||S||.

## 4. The coupling C = Q DF P in the original rows [PROVED formula]
C = Q M^{-1} (M DF) P = Q M^{-1} P_ext C~, where C~ = P_ext (M DF) P is finite: P_ext = P ⊕ band of width (K, M̄+3, N̄+n_c+2). Split the phi-lag of the 1/Th^3 series at w:
  c^# <= ||Q_b DF_c P||_{band, lag <= w} + h_tail(w) ||C~|| + (eps_c terms),
where h_tail(w) = Σ_{|j|>w} h_j rho^|j| and h_j >= 0 are the Fourier coefficients of 1/Th^3 (all positive, since 1/Th has positive coefficients). Their sum at rho = 1 is 1/delta^3 = 64 R^{3/2}. A rigorous closed-form tail:
  h_tail(w) <= 6 A^3 (beta rho)^{floor(w/3)+1} (1+beta rho)^2 / (1-beta rho)^3,  A = (1-a^2)^{-1/2}.
Proof: one of the three lags exceeds w/3, then sum the geometric series.
This needs beta rho_phi < 1, the same necessary condition as MID_TRUNC_BDRY (rho_phi < e^alpha).
INDICATIVE (FFT, mid_ms_check.py), relative tail h_tail(w)/h_tail(-1) at rho = 1:
| w | R=25 | R=100 |
|---|---|---|
| 30 | 1e-3 | 1.1e-2 |
| 60 | 1.9e-7 | 3.8e-5 |
| 100 | 1.2e-12 | 1.1e-8 |
c^# needs only O(1e-2) relative accuracy (it is a factor in theta, not a residual), so w ~ 30-60 extra phi-lags suffice. **The residual does NOT pay this cost**, because it is cleared (P F~) except for Q F(xbar). For that term:
  ||Q F(xbar)|| = ||Q M^{-1} F~(xbar)||, with F~(xbar) a finite polynomial object (T4).
This is the same lag-w split. Its absolute size must reach Y0 accuracy, so here the w ~ 100-150 of the table applies. It is still one pass over a known finite object, not a new solve.

## 5. Verified vs estimated
PROVED:
- S invertible;
- zero sets equal; DF^# = S DF;
- block form, in which A^# and B^# are the T4/T4' objects unchanged and D is the original tail (d direct);
- Theorem T4'' and the NK transfer;
- exact Th^3 coefficients, interface support and iota_phi <= 2.75, ||S|| <= (1 + a rho)^3;
- the rigorous h_tail bound.

INDICATIVE: the iota values at a(R); the FFT tail table; the "w ~ 30-60" estimate.

MISSING:
- all actual numbers (b, g_B, c^#, ||F^#(xbar)||), which need the forward-team coefficient build;
- E_ts / E_st;
- the k = 0 exterior tail (H_W);
- confirmation by the forward/assembly teams of the r^2-in-F_omega convention of §3(c);
- a check that ASM_THEOREM's Y max-split matches the P/Q split used for ||S||.
