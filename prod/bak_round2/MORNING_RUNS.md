
## asm_thm_1 (from ASM_THEOREM.md §8.4) — WITHDRAWN by asm_thm_ round 3 (indicative only; closes no gap; §8.4 k=0 row superseded by §9.2). Do not run.
Purpose: an indicative check that the harmonics k ≥ 1 of the existing FD orbit have finite sup W³|ω_k| on the grid, and that sup W²|∇ω_0| is finite. These are the new spatial weights.
Why it should work: it is a single pass over the grid of the existing orbit file (orbit_Re50_64x32_R100_K3.npy), taking max(|w_k|·W^p). It runs in under a second and gives 6 numbers. Each value should be O(1)–O(10) and should not grow with R if the §8.4 weights are right.
Script: not written yet. The npy layout must be read from corb.py first; a one-liner is intended.

## spectral-orbit (spec_) -- WITHDRAWN (not a hand-over candidate; do NOT run)
Reason: user directive -- hand over only small computations that are ABSOLUTELY certain, with referee agreement, to close
a specific gap. This run is up to 60 min and has three open risks listed below (Hopf threshold, seed mismatch, LU memory).
It is not certain to succeed, so it does not meet the bar. Kept here for the record only. The gap stays open mathematically.
Pre-validated tonight (few-second check, spec_mms.py): spectral residual matches manufactured solution to
1e-11..1e-12 rel at N=48,Np=95 (exponential convergence N=16->40); outer DtN rows, Lam, s_src identical to omann (0.0);
dealiasing exact to 1e-15.
Run (low res N=24,Np=47,K=5 continuation from Re0=47; full res N=40,Np=79,K=7):
  cd /root/cyl/prod && nohup timeout 3600 python3 spec_orbit.py 24 47 5 40 79 7 47.0 > spec_orbit.log 2>&1 &
Expected output: steady C_D, eps steps with Re rising to 50, "LOW-RES orbit Re=50 St~0.122" (FD gave Om=0.38249, St=0.12175),
prolonged |R|, KANTOROVICH eta0 (plan estimate <=5e-5 -> h~0.025), full-res St, residual sup, coeff sums, decay, A1(25)=3.9e-35.
Saves spec_orbit_Re50_low.npy, spec_orbit_Re50.npy.
Honest risks: (1) Re0=47 must be above the spectral Hopf Re_c (~46.x); if first eps-step fails, rerun with Re0=47.5.
(2) seed mode is the FD Re=50 harmonic-1 (not the Hopf eigenvector); Newton at eps=0.02*epsFD must absorb the mismatch.
(3) FD preconditioner LU with dense-in-time coupling: fill grows ~NT; at K=7 full res watch memory. Not guaranteed.

## ccert (coupled-cert agent) -- diagnostic only, cheap
Purpose: confirm on the REAL operator the predicted failure of the comparison-matrix bound (see report: cell Peclet >> 1 => J not an H-matrix => <U>^-1<L>^-1 blows up exponentially; 2D model 32x32, Pe=20: comparison 5.5e32 vs true 3.8).
    cd /root/cyl/prod && timeout 600 python3 -u ccert.py 1 --est > ccert_k1.log 2>&1
    cd /root/cyl/prod && timeout 900 python3 -u ccert.py 2 --est > ccert_k2.log 2>&1
Expected: "RIGOROUS ||A|| <=" astronomically large (>1e20, possibly inf/overflow), delta >= 1, "comparison bound NOT usable"; onenormest estimate O(1e1-1e3). Runtime ~1-2 min each (build dominates; N~4k/12k).
If instead the bound is within ~10x of the estimate, the prediction was wrong and k0=4 (python3 -u ccert.py 4 --est, ~5 min) is the next step.

## ccert -- NOTE (coupled-cert agent, Sept 25): entry above is NOT a gap-closing run
Under the standing rule (hand over only computation certain to close a specific gap, with referee agreement),
the ccert k1/k2 diagnostic does not qualify: it would only confirm a predicted FAILURE of the comparison-matrix
bound. ccert withdraws it from consideration unless the referee explicitly wants it. No new ccert entry proposed.

## ccert -- REFEREE: REJECTED (k1/k2 diagnostic)
Referee agrees with withdrawal: the run only confirms a predicted failure of the comparison-matrix bound; it closes no gap. Follow-up is mathematical (block recursion over harmonics with a non-H-matrix per-block bound; explain 5.22e1 residual).

## spectral-orbit -- REFEREE: REJECTED (spec_orbit.py 60-min continuation)
Referee agrees with the withdrawal. The run is not certain to close a gap: the Hopf threshold is unknown (Re0=47 is unverified), the seed does not come from the Hopf eigenvector, and the fill of the K=7 LU preconditioner is unbounded. The follow-up is mathematical: locate spectral Re_c, bound the Newton basin along the eps-path, and bound the preconditioner memory a priori. Then propose again only the smallest step that is certain to succeed.

## mid_k0Fi_cert (middle team, item mid-k0F-interval) -- APPROVED (middle referee: code audited line-by-line vs Lemmas E0/T/S/N/TA; iv run 'iv 3000 3' took 7 s and already gives rigorous M1<=343.0372, tail B<=3.9611, tail A<=2.9e-71; full run extrapolates to ~2-4 min, far below timeout 1800. Caveat: Omega=0.38249 treated as exact.)
Gap closed: MIDDLE_LOG referee caveat C1 on mid-k0-Fnorm -- makes C_grad(k=+-1), M1 and the L>6e4 tail rigorous (interval, outward rounding). Doc: mid_k0Fi_INTERVAL.md.
Why certain: pure mpmath.iv arithmetic on closed-form monotone majorants (no quadrature, no solver, no iteration, no memory growth). The identical code path in float mode runs in 0.2 s and gives the numbers below; a 3-s iv smoke test on a coarse grid (100 cells, 8 brackets) completed without error. Runtime is only larger by the iv overhead (~1e4 ops/s): estimate 3-6 min, single CPU, <100 MB.
Expected output: "C_grad(k=+-1) upper over L<6e4 = [404.03...]" , "M1 upper = [343.04...]", "tail B (L>6e4) <= [3.961...]", "tail A ... <= ~2.9e-71". Any upper endpoint <= 467 closes the gap (rigorous C_grad = max of bracket sup and tail).
Command:
  cd /root/cyl/prod && timeout 1800 nice python3 -u mid_k0Fi_cert.py iv 3000 300 > mid_k0Fi_cert.log 2>&1

## spec_residual (C1a) -- PROPOSED, CONDITIONAL (blocked until a spectral Re=50 orbit file exists; awaiting referee)
Gap: rigorous interior residual ||F(xbar)||_Y for C3 (target < 5e-6; the phi-strip estimate is ~6e-6, which is marginal). Code and tests: C_C1a.md.
Command, once spec_orbit_Re50.npy from a spec_core.Spec(N,Np,K) solve exists, solved with the delta polynomial of spec_residual.Metric:
  cd /root/cyl/prod && timeout 3600 nice python3 -u spec_residual.py spec_orbit_Re50.npy N Np K 512 2048 4 > spec_residual.log 2>&1
Expected runtime: 5-15 min, single CPU, < 4 GB. This is extrapolated from 2.7 s at 7x24x33 per field (linear). Branch-and-bound work is capped at 5e4 cells per level.
Expected outputs: per-k RIGOROUS sup W^4|F_om,k|, sup W^4|Lap psi+om|_k, exact wall rows, FLOAT outer and scalar rows, "MAX interior Y_om".
PASS: max_k interior bound < 5e-6, with the tightness ratio upper/lower < 2 in the log. FAIL: >= 5e-6 means C3 fails at this resolution. Rerun with more levels only if the upper/lower ratio is > 2.
Not certain to close the whole gap: the outer DtN rows remain non-rigorous (C_C1a open issue 2).

## mid_k0Fo_cert (middle team, item mid-k0Fi-omega) -- APPROVED (middle referee: identical to approved mid_k0Fi_cert except Omega constant; float rerun reproduced expected values; PASS iff C_grad upper * O+/0.380 <= 467 for the certified O+)
Gap closed: the mid_k0Fi bounds took Omega=0.38249 as exact. By the Theorem in mid_k0Fo_OMEGA.md, Q(Omega) <= (O+/O-)Q(O-) for Omega in [O-,O+]. This run gives rigorous Q(0.380), which then covers every enclosure in [0.380, 0.437].
Why certain: it is byte-identical arithmetic to the APPROVED mid_k0Fi_cert. The only change is the Omega constant, read from env OM_LO. It was checked in float (0.2 s) and in iv smoke mode (5 s).
Expected: M1 <= 345.10, C_grad(k=+-1) <= 405.60 (worst bracket [208.1,214.5]), tail B <= 3.985, tail A <= 2.8e-70. The iv endpoints should match these to about 1e-10 relative. Runtime is about 2-4 min, on 1 CPU.
  cd /root/cyl/prod && OM_LO=0.380 timeout 1800 nice python3 -u mid_k0Fo_cert.py iv 3000 300 > mid_k0Fo_cert.log 2>&1

## PROPOSED (C3 addendum to the C2 run): phi-tail diagnostic
Parameters for C2: delta(xi) = 0.25 exp(-0.3 xi), taken as its deg-4 polynomial; Nphi = 128 (64 per parity), K = 8.
After Newton: per-xi, per-k angular tail sum_{|m|>=56} (1+nu m^2)|c_m|. This adds under 1 s to the C2 run. [Referee: tails two-sided (+m and -m); model margin ~0.5 decade, not 1.5.]
- PASS: every tail <= 1e-8 * max|om_k|, and ||F(xbar)||_Y (C1a Wiener sum) <= 1e-6.
- FAIL: rerun at Nphi = 160.
See C_C3.md.

## mid_kge2_blocks (middle team, item mid-k-ge2) -- APPROVED (middle referee: injection audited -- placed after |beta| line, before pref, so pref/b/delta from k1,Omega_lo and kp/|beta| from k2,Omega_hi; float reruns reproduce 284.79 [2,2] and 404.03/441.36 [1,1]. PASS threshold made explicit: every block C_grad upper < 404.03 (rigorous mid_k0Fi k=1 value; also < budget 467). Worst block 284.8, margin 30%.)
Gap closed: FNORM caveat C5 (C_grad(|k|>=2) <= C_grad(1)). Doc: mid_kge2_BLOCK.md. Together with Lemma U (|k|>=81, closed form), this makes sup_{|k|>=2} C_grad rigorous, for Omega in [0.380, 0.437].
Why certain:
- It runs the APPROVED mid_k0Fi_cert source unmodified. The only change is that 3 assignment lines are injected to set b, delta, kappa' and |beta| from the block ends.
- The float preview ran for all 9 blocks (about 1 s each). An iv smoke run (block [2,2], 100 cells, 8 brackets) completed in 2.7 s without error.
- The approved k=1 run has the same cost per block, about 2-4 min.
Expected: iv upper endpoints within 1e-9 relative of the table in mid_kge2_BLOCK.md §3 (Omega-interval column): 284.79, 214.29, 227.34, 222.78, 199.16, 138.73, 115.27, 79.90, 53.84. PASS if every value is < the rigorous k=1 value. Total runtime about 20-40 min on 1 CPU, < 100 MB.
Command:
  cd /root/cyl/prod && for bl in "2 2" "3 3" "4 5" "6 8" "9 13" "14 20" "21 32" "33 50" "51 80"; do OM_LO=0.380 OM_HI=0.437 timeout 1800 nice python3 -u mid_kge2_block.py iv $bl 3000 300; done > mid_kge2_blocks.log 2>&1

## C2 spec_newton (sequencing driver) -- PROPOSED (awaiting referee / user APPROVAL)
Doc: C_C2.md. Code: spec_newton.py (smoke passed, ~20 s: equivariance 7e-15, eta0 vs true error 1.07e-3/1.00e-3).
Step 1 (smoke, re-run first, 40 s):
    cd /root/cyl/prod && timeout 300 python3 -u spec_newton.py smoke hopf > spec_newton_smoke.log 2>&1
  PASS: equivariance < 1e-12, Hopf odd/even < 1e-10, prolong identity < 1e-12.
Step 2 (production):
    cd /root/cyl/prod && timeout 21600 nice python3 -u spec_newton.py run 40 49 5 64 81 8 64 32 --pc fd --beta 50 --lip 10 > spec_newton.log 2>&1; echo exit=$? >> spec_newton.log
  Fallback if fd-pc memory/iterations fail:  same command with --pc spec  (log spec_newton_spec.log).
Expected runtime: NOT KNOWN a priori; estimate 1-4 h (continuation ~10-20 eps steps, low res 2*11*41*49 = 44k
  unknowns; full res 2*17*65*81 = 179k unknowns). Memory: fd LU 1-4 GB (extrapolated, unverified).
Expected outputs: spec_newton_low.npy (low-res orbit Re=50), spec_newton_pad.npy (only on abort),
  spec_newton_Re50.npy, spec_newton_phiref.npy; log lines "H", "S", "C", "P", "K", "N".
PASS criteria: (i) C: St at low res within 1e-3 of FD St (Om/pi, Om~0.382 -> St~0.1217) and Re reaches 50;
  (ii) K: "h=... " < 0.5 with gmres rel < 1e-6 (else exit 3 = FAIL, no full solve performed);
  (iii) N: final |R|_inf < 1e-10, a-posteriori "CONSISTENT"; (iv) St change low->full < 1e-5.
FAIL = exit != 0, any of (i)-(iv) violated. Honest status: NOT certain to succeed (GMRES quality of both
preconditioners is weak on toy states; memory unverified; beta, L estimated). Under the standing rule this is a
risk-bearing run; the referee should decide.

## mid_k0Fxs_cert (middle team, item mid-k0Fx-supx) -- REJECTED (middle referee: runtime unbounded at 1% T_B margin; no rounding lemma yet; see MIDDLE_LOG mid-k0Fx-supx)
Gap closed: caveat C1 of mid-k0F-exterior. The sup over x of T_A and T_B was only sampled. Proof: mid_k0Fxs_SUPX.md. §1 proves the far field r>=R+L in closed form. §3 gives the cell lemma. This run covers the rest, [0,pi]x[R,R+L].
Why certain:
- On the patch that contains the float argmax (the hardest region: k=1, T_A, [1.3,1.5]x[200,201]), the same script already CERTIFIED, with 0 failures, 12196 cells and max 20.49997, in 79 s.
- Two further boxes also certified in 2 s and 8 s.
- A single-cell check near the argmax gives T_B cells <= 0.6934 < 0.70, and k=2 cells <= 18.90.
- A failure cannot be silently accepted: the script prints the failure count.
Expected: for each of the 4 lines, failures=0 and worst_scaled <= 20.5 (C=1) or <= 0.70 (C=0). Cells about 2e4-6e4 per line. About 3-8 min per line; total <= 30 min on 1 CPU, < 100 MB.
PASS: all 4 lines have failures=0.
FAIL: any failure. Its location is printed. The fix is to raise the 64-way arc refinement, not to change the math.
  cd /root/cyl/prod && for kc in "1 1 1000" "1 0 1000" "2 1 500" "2 0 500"; do timeout 3600 nice python3 -u mid_k0Fxs_cert.py $kc; done > mid_k0Fxs_cert.log 2>&1

## GROUP C REFEREE (integration, Sept 25) -- verdicts on this run's PROPOSED entries
- spec_residual (C1a): REJECTED. The input file spec_orbit_Re50.npy is never produced (C2 writes spec_newton_Re50.npy), and the delta used for it would not match Metric.dcoef.
- C3 addendum (phi-tail diagnostic): REJECTED. Its PASS rule uses the C1a Wiener sum, which overestimates by about 4e5; it must use cell_sup_bound. It also assumes Nphi=128, but the C2 command uses Np=81.
- C2 spec_newton: REJECTED. spec_newton.py imports only spec_core and uses spec_core.delta = 0.25 exp(-xi/2), the exponential and not a polynomial. That differs from C1a (deg-10 of exp(-xi/2)), C1b (deg-4 of exp(-xi/2)) and C3 (deg-4 of exp(-0.3 xi)). Its Np is 81, not C3's 128. The GMRES gate (rel<1e-6) is likely to fail (1e-2 at 40 its). Runtime and memory are unverified. So it cannot close C2 or C3 with certainty.
See C_GROUP_REPORT.md.

## b50_k0 (item b0-at-Re50-bound) -- APPROVED (referee: diff vs b23sweep48.py checked, k=0 path identical except Re loop; closes only the narrow Re_c->50 gap in OLD pair about STEADY base. A b0 outside 15-25 is a valid result, not a FAIL; only non-reproduction of 18.17 at Re_c or rho>=1 or traceback = FAIL)
Gap closed: wk1_K0RIG and wk0_K0 use b0 = 18.17 computed at Re_c = 46.344. This entry certifies the same quantity (the same pair, grid 64x48, R=100, and d5fast Higham certificate) about the steady solution at Re = 50. See b50_B0.md §5.
Why certain: b50_k0.py copies b23sweep48.py line for line, with k fixed to 0 (Jl(a,F,0j) is identical to 1j*0*Om). The Re_c k=0 line took 9 s in b23sweep48.log.
The one new element is steadyom.solve at Re=50. The steady symmetric branch exists and has no fold there, and Newton is started exactly as at Re_c. **Residual risk:** Newton might not converge from its default init at Re=50. If so, the run prints a traceback, which is a plain FAIL, never a wrong number.
Expected output (2 lines, < 2 min, < 1 GB):
  Re=46.34444 rho<=~1e-4 b0<=18.17 INVERTIBLE     (reproduction check; any other value = FAIL)
  Re=50.00000 rho<1 b0<= ~20 (expected range 15-25) INVERTIBLE
Caveat: this is still the old pair about the steady base, not the time mean, and not b^b (H-b).
  cd /root/cyl/prod && timeout 900 nice python3 -u b50_k0.py 46.34444 50.0 > b50_k0.log 2>&1; echo exit=$? >> b50_k0.log
