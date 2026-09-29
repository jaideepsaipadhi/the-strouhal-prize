# mid-vtrace-kpin: pinning k0, K, Omega_lo for Thm V (mid_vtrace)

## 1. Pinned values (from ASM_THEOREM, current convention)
- K = 8: orbit harmonic truncation (ASM_THEOREM N1, line 113; ROUTE_B_RESIDUAL line 43 "Take K = 8").
- k0 = 36: time-tail cut (ASM_THEOREM N5.1 "k < k0 = 36"; N5.3).
- So **k0 - K = 28**, NOT the 30 assumed in mid_vtrace / mid_vtmono (mid_vtmono caveat 2).
  The mid_vtmono |k|=30 value 7.0517 is therefore NOT a valid bound under the current convention.
- Omega: the certificate's linear operator uses Omega_bar (L0 = Omega_bar d_s - nu Delta + d_x1, ASM_THEOREM §8).
  The NK ball contains Omega in [Omega_bar - r_Omega, Omega_bar + r_Omega], with r_Omega = r (ASM_THEOREM line 91).
  Omega_bar and r_Omega are NOT yet certified (N3 MISSING). Indicative Omega_bar = 0.3825.
  Rule: **Omega_lo := Omega_bar - r_Omega** (take the lower endpoint of the rounded interval).

## 2. Thm V restated (pinned)
Under (H_omega), for every P harmonic with k0-K <= |k| < k0 and every Omega >= Omega_lo in the NK ball,
  c_E_hat <= 2 A_u^E rho_t^{-(k0-K)} max(C_E, C_omega*)   (sum-norm form, mid_pnorm; the looser C_E + C_omega* also holds),
  C_omega* := C_omega(tau = (k0-K)*Omega_lo, R, M).
Proof of the reduction: C_omega depends on (k, Omega) only through tau = |k|*Omega, and it is strictly decreasing in tau
(Lemma M, accepted). For |k| >= k0-K and Omega >= Omega_lo we have tau >= (k0-K)*Omega_lo. QED.

## 3. Values (mpmath.iv, 80-bit directed rounding, fixed L, so an upper bound on inf_L; mid_kpin_eval.py, <5 s)
Upper bounds on C_omega at tau = kk*Omega_lo:
| R,M | kk | Om_lo=0.3825 | 0.38 | 0.37 | 0.35 |
|---|---|---|---|---|---|
| 100,30 | 28 | 7.9258 | 8.0151 | 8.3900 | 9.2364 |
| 25,24  | 28 | 3.9960 | 4.0413 | 4.2318 | 4.6621 |
Fallback k0 (NIGHT_LOG suggests k0 may rise to 40-60): kk = k0-8 = 32/37/44/52 gives, at (100,30), Om_lo=0.37:
6.69/5.27/4.01/3.11; at (25,24): 3.37/2.65/2.01/1.56 (full table in the script output).
**Recommended pinned constant: C_omega* <= 8.39 (R=100,M=30) and <= 4.24 (R=25,M=24), valid for any Omega_lo >= 0.37
and any k0 - K >= 28.** 0.37 is a safe floor: it is below Omega_bar - r for any r <= 0.0125 (St margin 0.004).
When N3 is certified, re-run with the true Omega_lo; if Omega_lo < 0.37 use that column or re-run.

## 4. Status
- PROVED: the reduction (§2) from Lemma M.
- VERIFIED (interval arithmetic): the table in §3, conditional on nu = 0.04 exact and the Thm V formula.
- ASSUMED: K = 8 and k0 = 36 as read from ASM_THEOREM; if the forward team raises k0, the bound only improves (monotone).
  If K rises (e.g. to 9), kk = 27 is needed: re-run (C_omega grows about 1/tau^2 at low tau; about +7% per unit kk here).
- OPEN (inherited): Omega_bar, r_Omega not certified; G1 constant (mid_ntx), (H_omega).
