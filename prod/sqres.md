# sqres — where |F|_inf = 52.24 of sqsys.SqSys comes from

Check script: `sqres_loc.py`, one run of about 3 s at `orbit_Re50_64x32_R100_K3.npy` with `orbit_Re50_phi_64x32_R100.npy`.

## 1. Location (verified numerically)
| block | max abs | where |
|---|---|---|
| k=0 psi, **outer row ir=63 (Oseen DtN psi row)** | **5.224e1** | it=28; row pattern is odd in theta |
| k=0 psi, interior rows / wall row | <= 3.0e-12 | |
| k=0 omega (all rows) | 5.8e-14 | |
| k=1 psi outer row (Re / Im) | 9.2e-4 / 8.6e-4 | ir=63 |
| k=2, k=3 psi outer row | 2.5e-8, 8.1e-9 | ir=63 |
| all other k>=1 rows (interior, wall, omega outer) | <= 2e-16 | |
| D-row / phase row | 8e-15 / -2e-17 | |

The k=0 outer psi row carries 1 - 5e-10 of ||F||_2^2. Every other row is at round-off, except the psi outer rows of k>=1, which carry the same defect at lower amplitude. This agrees with oresid_blocks.py (NIGHT_LOG, orbit-resid-audit).

## 2. Cause: a convention/operator change in Lam, not a bad orbit and not under-resolution
The outer psi row of `orbit.resid` is
  G_k = dpsi_k/dh(R) + Lam psi_k(R) - fs_k,  fs_0 = R(sin th + Lam sin th) + R s_src D.
Write psi_0 = psi~_0 + R sin th. The R sin th part cancels exactly against fs_0: the Lam sin th terms cancel for **any** matrix Lam, and dh(r sin th) = r sin th. So the free-stream shift and Re/nu play no part in this row.

The orbit file (00:09) was converged with Lam_old = Re(E |m| Ei), a quadrature on the non-uniform mapped theta grid. The current omann (03:18) uses the exact theta-Fourier |m|, Lam_new. Every other row is identical in both codes. So G_k(Lam_old) ~ 0 at the saved orbit, and therefore

  **F_outer,k = (Lam_new - Lam_old) psi~_k(R)**  (exact algebraic identity).

Check: max|F_outer,0 - dLam psi~_0(R)| = 8.6e-13. Also ||dLam||_inf = 79.6, |psi~_0(R)| <= 6.34, and |dLam sin th| = 1.07, so Lam_old is O(1) wrong already for m=1. The k>=1 defects are small only because psi_k(R) is small.

Verdict:
- (a) The saved orbit is **not wrong**. It is a Newton-converged zero (round-off residual in every row) of the pre-fix operator.
- (b) The cause is an operator change in the DtN matrix Lam between the solver that produced the file and the current resid. It is not a psi-shift or Re/nu convention; both are excluded by the cancellation above and by the round-off interior rows.
- (c) Grid under-resolution is not the cause on this grid. The defect is exactly dLam psi~, which is a code difference and not a truncation error. (Resolution of the exact Lam at other maps is a separate issue, see spec3_lamloc.)

## 3. Re-solve
A Newton re-solve of the square system with Lam_new is required before any Y0. The residual is 52, and ||dLam|| is O(80) acting on a boundary trace of size 6. This is not a small perturbation of the old solution in any norm I can bound on paper, and the Newton basin of the square map at this point is not certified (sigma_min(DF) is unknown). I therefore **cannot** argue that convergence is certain.

Per the standing rule, I wrote no sqres_newton.py and made no MORNING_RUNS entry. The natural safe route is a homotopy Lam_t = (1-t)Lam_old + t Lam_new, t: 0 -> 1, with Newton on SqSys at each t (this needs a SqSys variant with a settable Lam). At t=0 the saved orbit is an exact zero. Each step is a boundary-row perturbation of size |dt| * 52, so small steps converge whenever DF stays invertible along the path. A fold in t or loss of simplicity of the multiplier cannot be excluded a priori, so this too is "expected", not certain.

## Status
- Verified (numerical, floating point): the localization table, and the identity F = dLam psi~(R) to 8.6e-13.
- Proved (algebra): the free-stream shift cancels in the outer row for any Lam, so the defect is independent of the shift and of Re.
- Open: re-converging the orbit under Lam_new (homotopy), and a certificate of DF invertibility along the path.
