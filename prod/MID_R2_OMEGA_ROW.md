# MID_R2_OMEGA_ROW: tail lemmas under the r^2 omega-row convention (item mid-r2-omega-row, prefix mid_r2_)

Pure mathematics. Nothing was run, and there is no MORNING_RUNS entry: no computation closes a gap here.
Standing direction (for all 15): hand over computation only when you are absolutely sure, with the referee's agreement, that the small run will close the gap.
Tags: PROVED / INDICATIVE / MISSING.

## 0. The convention being checked (MID_MIXED_SCALING §3(c))
- Old: the omega row is F_om (the physical vorticity equation, with Delta = e^{-2xi} Delta_{xi theta}), and the row multiplier is M_om = e^{2xi} Th^3.
- New: the omega row is F_om^b := r^2 F_om = e^{2xi} F_om on BOTH P and Q, and the multiplier is M_om = Th^3. The psi, BC, DtN, drag, phase and amplitude rows are unchanged.
- Write R := multiplication by r^2 on the omega row (identity on the other rows). Then F^b = R F and DF^b = R DF.

## 1. Pairing identity [PROVED]
dx = r dr dtheta = e^{2xi} dxi dtheta = e^{2xi} Th dxi dphi. So for omega-row data h and a tail test psi (v = grad^perp psi):
  (1.1)  <h, psi>_{dx} = <r^2 h, psi>_{dxi dtheta} = <R h, psi>_{Th dxi dphi}.
This holds on the exterior and on the annulus, per time harmonic and over a period (R does not depend on t), and for Re and Hermitian pairings.

Definition: the tail data norm of an r^2-row is ||h^b||_{T'_b} := sup_{t in T} Re<h^b, psi_t>_{dxi dtheta} / ||grad t||. By (1.1), ||R h||_{T'_b} = ||h||_{T'}.

## 2. d is unchanged [PROVED]
Theorem R2. With T'_b as above:
  ||(D^b)^{-1}||_{T'_b -> T} = ||D^{-1}||_{T' -> T}, where D^b = R D. The same holds for every tail constant.

Proof:
- The tail operators in MID_LEMMA1_v2 / MID_L1H, MID_COERCIVE (Lemma C, C', N5.4) and MID_COER_SCHUR Thm J are variational: <D v, t> is the velocity-energy pairing, which by MID_COERCIVE §0 equals the omega row tested with psi in dx.
- By (1.1), <D^b v, t>_{dxi dtheta} = <D v, t>_{dx} for all v, t. So D^b and D define the SAME map T -> T' (dual). Only the coordinate representative of the functional changes.
- All the hypotheses are on the orbit U, not on the rows: (O1-O3); beta = sup r^2 s / nu; (H_W), kappa_W, a~, G~; k0 Omega > Y0 or Y0^T. So mu, Y0, Y0^T, lambda*, c_*, tau_T, tau_Q^{L2} and C_f are identical.
- Projector compatibility, as an extra check: R is t-independent, so it commutes with Q_{k0}. It depends only on r, so it commutes with the physical-angle projector Q_{n0}. The pencil part of W (lambda > Lambda) lives only on the solution side, and data enter only as functionals on T, so no data projector is needed. Thm J's test functions v + lambda H q are unaffected, because H acts in t only.
- The existence parts (Lax-Milgram, rotated LM, BNB and Galerkin in MID_COER_SCHUR §3.3, MID_ADJCHK) use only the bilinear form, which is identical. The adjoint is the same form transposed. ∎

Consequences, all [PROVED]:
- d = ||D^{-1}|| is unchanged, with modification constant exactly 1, PROVIDED the Q-part of the Y norm on the omega row is the dual norm T'_b (equivalently T' of r^{-2} h^b).
- MID_LEMMA1_v2 (L2_T velocity data) is unchanged. Its data are velocity F in L2(dx), and R acts on curl F only after the physical pairing.
- A^#, B^# (P-side, the finite certificate) are NUMERICALLY IDENTICAL: P (Th^3)(e^{2xi} F_om) = P (e^{2xi} Th^3) F_om. The convention only moves e^{2xi} from M into F.
- C = Q DF P becomes R C. In the T'_b norm, ||R C||_{->T'_b} = ||C||_{->T'}, so c^# is unchanged. The same holds for the Q-residual Q F(xbar) and for the Q-part of Lip(DF).
- S = P M + Q with M_om = Th^3: m_- = delta_min^3 as before (Lemma 1.1 of MID_MIXED_SCALING still holds). iota_xi(omega) drops from <= R^2 to the Th^3 value, which gains a factor of up to R^2 = 1e4 at R = 100 in ||PMQ||, and so in Z2 only.

## 3. Coordinate-norm constants that DO change [PROVED]
Only where a Q-row is measured in a coordinate (weighted-L2/Chebyshev) norm instead of T'_b does a conversion constant change. It changes only in the data transfer E_ts; E_st (the solution side) is untouched, because X is not rescaled.
- (D2) of mid_coern_N54 (the vorticity-row data bound), rewritten for the r^2-row h^b = r^2 h:
    ||h^b||_{T'_b} <= ||r h^b||_{L2(dxi dtheta)} / (n0 sqrt(n0^2 - 4)) <= Th_max^{1/2} ||e^{xi} h^b||_{L2(dxi dphi)} / (n0 sqrt(n0^2 - 4)).
  Proof: <h^b, psi>_{dxi dtheta} = int (e^{xi} h^b)(e^{-xi} psi), followed by the same Hardy/angular step 2 pi sum int e^{-2xi} n^2 |f_n|^2 <= ||grad v||^2/(n0^2-4). The old weight r^3 on h is now r on h^b. With r^2 counted, this is the same bound; there is no loss and no gain in the physical data.
- (D1) velocity/div form: unchanged.
- (D3) pencil low-mode part: unchanged (it acts on velocity data F).
- Warning: if the Y norm on the r^2-row is taken to be the FLAT l1/L2 of h^b with no e^{xi} weight, the transfer to T'_b needs the Hardy weight e^{-xi}psi, i.e. the bound ||h^b||_{T'_b} <= ||e^{xi} h^b|| ... above. Measuring h^b without that weight gives no finite constant on the exterior; on the annulus the constant would be at most R (INDICATIVE scaling only). Do not use the unweighted choice for Q rows.

## 4. What is not affected / caveats
- Wall rows (clamped psi) and DtN/far-field rows: M = 1 and no r^2, so they are unchanged. The psi row Delta_{xi theta} psi + e^{2xi} omega = 0 is not rescaled.
- The Th Jacobian: (1.1) is written in dxi dtheta. If the code's omega row is r^2 x (equation) expressed in (xi, phi), the pairing weight is Th dxi dphi. The convention note must say that Th is NOT folded into F_om^b (otherwise replace Th by 1 and dtheta by dphi throughout; d is still unchanged).
- The P-block Y norm (sup-weighted, ASM) is untouched, because A^# and B^# are identical.
- MISSING (not this item): the numbers E_ts, E_st themselves (NK_ASSEMBLY G1/G2), beta, and the k = 0 exterior Oseen existence.
