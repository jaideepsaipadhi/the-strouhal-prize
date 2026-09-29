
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

## C2+C1a+C3 (Group C round 2) -- REJECTED (referee 9: smoke+e2e pass, but a low-res pilot run 40 49 5 locks the continuation at Re~31.02 (spectral Re_c mismatch vs FD 46.34), C steps ~60 s with Re barely moving, so the runtime estimate is refuted; PcHarm build measured 73 s / 5.62 GB maxRSS; the C1a threshold 1e-6 vs the 5e-6 target is inconsistent. See A_ROUND4.md Referee report 9)
Doc: C_ROUND2.md. The precondition was the tiny end-to-end smoke; it PASSED (`spec_newton.py e2e`: every stage H,S,C,P,K,N plus save and the C1a reader, 14.6 s CPU, 0.12 GB).
Fixes relative to the rejection (C_GROUP_REPORT items 1-5):
- one delta: spec_core.DCHEB, the deg-4 fit of 0.25e^{-0.3xi}, used by spec_core, spec_ops, spec_residual.Metric and spec_tail;
- Np = 129;
- one filename family: spec_orbit_Re50{.npy,.json,_phiref.npy};
- C3 pass rule on cell_sup_bound;
- new preconditioner --pc harm: tiny tests reach GMRES rel 5e-9 (manufactured) and 4e-11 on a toy periodic orbit (45 its).
Step 0 (smoke, re-run first, ~25 s):
    cd /root/cyl/prod && (timeout 300 python3 -u spec_newton.py smoke hopf && timeout 300 python3 -u spec_newton.py e2e) > spec_newton_smoke.log 2>&1; echo exit=$? >> spec_newton_smoke.log
  PASS: exit=0, "E2E SMOKE PASS", smoke "pc=harm ... rel" < 1e-6, equivariance < 1e-12, Hopf odd/even < 1e-10.
Step 1 (C2 orbit, only if step 0 passes; Re = 50 only):
    cd /root/cyl/prod && timeout 7200 nice python3 -u spec_newton.py run 40 49 5 40 129 8 64 32 --pc harm > spec_newton.log 2>&1; echo exit=$? >> spec_newton.log
  Runtime estimate 15-30 min (extrapolated, NOT measured at this size):
  - low-res continuation: pc build 6 s, 0.05 s per pc solve, about 40 GMRES its per solve, 10-20 eps steps;
  - production N40/Np129/K8: 9 dense LUs of size 5289 at ~5 s each, then K plus <= 4 Newton solves.
  Memory: <= 1 GB at low res. At production the factors are 16(K+1)(Nx Np)^2 B = 4.0 GB, and the extrapolated peak is ~5.3 GB. That is tight on a 7 GB machine. (N64 would need 10 GB and is not proposed.)
  Outputs: spec_orbit_Re50_low.npy, spec_orbit_Re50.npy, spec_orbit_Re50_phiref.npy, spec_orbit_Re50.json; spec_orbit_Re50_pad.npy on a K abort.
  PASS, all of:
  - (i) line "C LOW-RES Re=50" present (amplitude guard passed) and St = Om/pi within 1e-3 of the FD value 0.12175;
  - (ii) K: gmres rel < 1e-6 and h < 0.5 (beta = 50 and L = 10 are ESTIMATES);
  - (iii) N: |R|_inf < 1e-9 and a-posteriori "CONSISTENT";
  - (iv) |St_full - St_low| < 1e-5;
  - (v) C3 phi-tail diag <= 1e-8. If (v) fails, rerun with Np1 = 161 on a larger machine (not proposed here).
  FAIL: exit != 0 or any of (i)-(iv).
  Honest risks:
  - (a) the spectral Re_c at N40/Np49 must be < 50. FD gives 46.34 and the toy N16 grid gives 51.6; N40 is untested. If it is > 50, stage C aborts cleanly.
  - (b) the peak memory is extrapolated.
  - (c) N = 40 in xi is unverified; step 2 decides.
Step 2 (C1a residual plus the C3 rule; only if step 1 exit=0):
    cd /root/cyl/prod && timeout 3600 nice python3 -u spec_residual.py spec_orbit_Re50.npy 40 129 8 512 2048 4 > spec_residual.log 2>&1; echo exit=$? >> spec_residual.log
  Runtime 5-30 min, < 4 GB (the C_C1a linear extrapolation).
  PASS: "MAX interior Y_om" (cell_sup_bound, rigorous) <= 1e-6, with upper/lower < 2 in the log.
  FAIL: > 1e-6, which means C3 fails at N40/Np129; next is N48 on a machine with >= 12 GB.
Under the standing rule this is a RISK-BEARING run (risks a-c). It does not close the tail items (C_ROUND2 sec E), and the referee decides.

## fast_rec_40_49 (Stage 1 of the conjugated pipeline) -- REFEREE: APPROVED (report 31, informative)
  cd /root/cyl/prod && timeout 1800 nice python3 -u fast_pipeline.py rec 40 49 > fast_rec_40_49.log 2>&1; echo exit=$? >> fast_rec_40_49.log
  Runtime ~5-10 min, memory < 1 GB.
  PASS: exit=0 and |Re_c - 46.344| < 0.5 and |Om_c - 0.357| < 0.005.
  FAIL: anything else; Re_c < 40 => the "31" cause survives conjugation + Fix A -> stop the Re=50 pipeline.
  (64,105) BLOCKED until Stage 1 assembly is per-parity/sparse (dense A would need ~9 GB).
### fast_rec_40_49 RESULT (Sept 25)
- Run 1 (column-built k1 matrix, the approved code): TIMED OUT at 1800 s (each 4018-column build ~470 s). Partial:
  Re=44: lam = -1.148e-2 + 0.36623i (frozen-symbol converged in 1 iteration). Steady C_D: 40 -> 1.4993, 46 -> 1.4100, 48 -> 1.3836.
- Run 2 (k1 block taken from PcHarm's lean k=1 block: pointwise-coefficient linearisation, parity-reduced, n=2050; ~6 s/eig):
  Re=44: -2.104e-3 + 0.374151i | Re=46: -6.557e-4 + 0.375649i | Re=48: +6.277e-4 + 0.377591i
  => Re_c = 46.99, Om_c = 0.3766 (St = Om/pi = 0.1199).  exit=0.
- vs PASS rule: |Re_c - 46.344| = 0.65 (> 0.5), |Om_c - 0.357| = 0.020 (> 0.005)  => formally FAIL.
  But: literature Re_c ~ 46.7 (diff 0.3), St ~ 0.12 (consistent). The Re_c ~ 31 is GONE.
- NEW ISSUE: at Re=44 the resid-consistent (dealiased) Jacobian gives Re(lam) = -1.15e-2, the pointwise block -2.1e-3.
  The two discretisations of the same continuum operator disagree by ~5x in growth rate at (40,49) => not resolved.

## Referee report 32 (math + code reading; Stage-1 results, the k1_eig/keep_raw change)
Read: the MORNING_RUNS "fast_rec_40_49 RESULT" section, fast_rec_40_49.log (timed out at 1800 s; Re = 44 λ = −1.148e-2 + 0.36623i) and fast_rec_40_49_b.log, fast_pipeline.k1_eig, spec_pc keep_raw (l.43-49, 200-201), and the spec_pc ring row (l.192, now S.ring_m).

**(1) The PcHarm k=1 block as the linearisation about a STEADY base: STANDS (with one stated difference).**
- For a τ-independent base, the "time-mean coefficients" (pt, px, ot, ox = means of Dth/Dxt of the base) ARE the base. Harmonics decouple, so the lean k = 1 block is the exact k = 1 Jacobian of a scheme with pointwise (collocation) products.
- It includes: the exact Chebyshev ξ derivative (xi = 'exact'); the conjugation terms −ikΦ_ξ, −ikΦ_θ (k = 1); the ring rows with the frozen symbol and S.ring_m (Fix A, consistent with resid); and parity reduction to sg = +1 (the Hopf parity; n = 2·41·25 = 2050 ✓).
- **The only systematic difference from resid:** resid 3/2-dealiases the (φ,τ) products. For a steady base × k = 1 perturbation, the τ-direction product has no aliasing (k_base = 0). So the difference is **φ-aliasing only**: pointwise a·δb versus Trunc_M(pad(a)·pad(δb)).
- **Mass mask:** zeros on ψ rows; ones on F rows except the wall row w0 and the ring rows wN (which are overwritten by the algebraic ψ_ξ and ω-ring rows). Correct.
- **+iOm:** B[m:, m:] = Fom − ikOm·I, and the wall/ring F rows are then overwritten (their −ikOm disappears). Adding +iOm·diag(Md), with Md = 0 exactly on those rows, restores A without double counting. ✓ The ring row's λ_e = ikOm stays frozen in the symbol (the frozen-symbol iteration handles it). ✓

**(2) Re_c = 46.99, Om_c = 0.3766 against the PASS rule: formally FAIL; the rule's Om target was inappropriate (a referee error, conceded).**
- The target Om_c = 0.357 was the FD Hopf value, and the FD far wake is under-resolved and dissipative (report 26). The literature at onset gives St_c ≈ 0.117-0.123 (Re_c ≈ 46-47.5, depending on the blockage/domain). With St = Om/π this is **Om_c ∈ [0.36, 0.39]**, and the result St = 0.1199 sits inside it. Re_c = 46.99 is within ~0.3 of the literature 46.7.
- Honest verdict: the pre-registered rule is FAILED by 0.65 (Re) and 0.020 (Om). The Re_c ≈ 31 artefact is GONE (the decisive question). The result is physically consistent.
- Revised rule for future runs (stated BEFORE they run): Re_c ∈ [45.5, 48.0], Om_c ∈ [0.360, 0.393], resolution agreement |ΔRe_c| < 0.2.

**(3) Re = 44 disagreement (dealiased resid Jacobian −1.15e-2 vs pointwise block −2.1e-3; Om 0.3662 vs 0.3741).**
- Both implement the same continuum operator. With the ring rows now identical (ring_m in both) and conj terms identical at k = 1 (report 29), the only systematic difference is φ-aliasing (see (1)).
- The toy entry difference (82 on 1.1e4, an F row near the wall, a ψ column) is exactly an advection coefficient (ω-derivative × ψ_θ): the aliasing of the near-wall base vorticity (sharp in φ at separation) times the perturbation. It is consistent with aliasing; no sign or term bug is indicated.
- Both the growth rate (5x) and the frequency (2%) differ, so the k = 1 mode is **NOT resolved in φ at Np = 49** (aliasing is O(1) relative to the small growth rate near onset). This is consistent with report 26 (the wake width at the ring and in the separation region). Under-resolution, not an implementation bug.
- **Trust:** for the Re_c OF THE DISCRETISATION ACTUALLY SOLVED (the Newton orbit at Re = 50 uses resid, i.e. the dealiased scheme), only the dealiased Jacobian is relevant. Its Re_c at (40,49) is likely HIGHER than 46.99 (it is more stable at 44), possibly near or above 50. If it is ≥ 50, **no orbit exists at Re = 50 in the (40,49) resid discretisation.** For the continuum Re_c, neither is trustworthy until the two agree under refinement.

**(4) Diagnostics and fixes: STAND.**
- D1 (toy k=1 stable at Re = 50, so no toy orbit): this explains the toy Stage-3 failure. ✓
- D2 (seed |R| dominated by the interior Poisson rows: 534 vs ~1): the FD ψ satisfies the FD Poisson equation, not the spectral one, and I_loc interpolation kinks are amplified by spectral second derivatives.
  - **Fix "re-solve ψ from the seed's ω": SOUND.** Solve, per harmonic, the conjugated Laplacian Dxh² + Dthh² ψ = −E2 ω with ψ = 0 at the wall and the ring Lam row. Drop ψ_ξ = 0 at the wall: the Poisson solve cannot take both wall conditions, and the no-slip condition is enforced by the coupled system.
  - Optionally low-pass the ω seed (top 10% of the Chebyshev/Fourier modes) to remove the interpolation roughness.
  - **Damped Newton: SOUND.** Backtrack on ||R||² (halve until decrease; accept at most 8 halvings), keep rebuilding the PC while |R| > 1e-3, and log the GMRES rel per step.

**(5) Next runs.**
**(a) rec 64 105 with the block eigen: APPROVED (informative; it tests the POINTWISE scheme's convergence).**
- Memory (estimate; measure with /usr/bin/time -v):
  - the parity-reduced block is n = 2·65·53 = 6890 complex (0.76 GB);
  - A, A − σM and the LU come to ≈ 2.3 GB;
  - the PcHarm K = 1 build (k = 0, 1 blocks) adds ≈ 1.5 GB;
  - so ≈ **4 GB**.
- Runtime: the steady ramp at (64,105) with the harm PC, factorisations ≈ 40x the (40,49) cost, is ≈ 15-25 min; 3 Re × 3 iterations of block eigs is ≈ 10-15 min. Total ≈ **30-45 min**.
- Command:
  cd /root/cyl/prod && /usr/bin/time -v timeout 5400 nice python3 -u fast_pipeline.py rec 64 105 > fast_rec_64_105.log 2>&1; echo exit=$? >> fast_rec_64_105.log
- PASS (pre-registered here): exit = 0, and |Re_c(64,105) − 46.99| < 0.2, and Re_c ∈ [45.5, 48.0], and Om_c ∈ [0.360, 0.393], and maxRSS < 6.5 GB. FAIL otherwise. A difference > 0.2 means the pointwise scheme is not yet converged at (40,49).

**(b) The resolution check with BOTH discretisations: NOT APPROVED until the dealiased block is coded.**
- Column-building at (64,105) takes 13650 columns × 2 resid ≈ 2-3 h per matrix. Infeasible.
- **Fast exact construction:** the base is steady, so the only difference from the lean block is φ-dealiasing of the base × perturbation products. Replace each pointwise coefficient operator diag(a) (a ∈ {pt, px, ot, ox}, parity-reduced) by the DEALIASED multiplication operator per ξ-node:
  M_a = F_φ^{−1} · Trunc_{|m|≤M} · Conv(â_pad) · Pad · F_φ,
  an Np × Np dense matrix per ξ-node (block-diagonal in ξ), formed exactly from â in O(Nx Np²). Then parity-reduce with Qp/Qm as now.
  - This reproduces resid's k = 1 Jacobian exactly (τ-dealiasing is inert for a steady base).
  - The cost is seconds, like the current block.
- Validation smoke (required before approval): at the toy size (24,25), the dealiased block must equal the column-built resid Jacobian to ≤ 1e-9 relative (entrywise). Also repeat the Re = 44 eigenvalue at (40,49): it must reproduce −1.148e-2 + 0.3662i.
- Then run at (40,49) and (64,105), with rec reporting both eigenvalues (the pointwise block and the dealiased block) per Re.
- PASS: the two discretisations agree on Re_c within 0.2 at (64,105), and each is within the revised window. If the dealiased Re_c at (40,49) is ≥ 50, flag "no orbit at Re = 50 on (40,49)" (a Stage-3 blocker).

| item | verdict |
|---|---|
| (1) block = exact steady-base k=1 Jacobian (pointwise scheme); mask; +iOm | STANDS |
| (2) Re_c 46.99 / Om_c 0.3766 | formally FAIL (pre-registered rule), physically consistent; the rule's Om target was wrong (conceded); revised window stated |
| (3) the 5x disagreement | φ-aliasing (under-resolution), not a bug; the dealiased Jacobian is the relevant one for the solved scheme |
| (4) D1, D2; the ψ re-solve; damped Newton | STAND (drop ψ_ξ = 0 in the Poisson re-solve) |
| (5a) rec 64 105 | APPROVED (command/PASS above) |
| (5b) dual-discretisation check | NOT APPROVED until the dealiased block (exact M_a construction) is coded and smoke-validated against the column Jacobian |
### fast_rec_64_105 RESULT (Sept 25, report-32 approved (a))
- Steady ramp OK (|R| ~ 3e-9): C_D 40 -> 1.4980, 44 -> 1.4427, 46 -> 1.4178, 48 -> 1.3945 (vs 40x49: 1.4993/1.4380/1.4100/1.3836).
- k=1 block eigen, Re=44, it0 (frozen Om 0.36): lam = +1.1012e-2 + 0.352498i  -> UNSTABLE at Re=44 (40x49 gave -2.1e-3).
- Then KILLED: exit=137 (OOM; sampled maxRSS 6.10 GB). Steady states were not saved.
- => FAIL (and the Re_c estimate is NOT resolution-stable: 46.99 at 40x49, < 44 at 64x105, pointwise block).
- Side result: the DEALIASED k=1 block (spec_pc dealias=True; conjugation terms kept pointwise) matches the column-built
  resid Jacobian to 1.1e-13 rel at toy size (report-32 smoke item 1 PASSED). Item 2 (reproduce -1.148e-2+0.3662i at
  Re=44 on 40x49) not yet run.
### Dealiased k=1 Re_c at (40,49) (report-32 smoke item 2 + 5b first half), Sept 25
- Reproduces the column-built value at Re=44: -1.148384e-2 + 0.366237i  => smoke item 2 PASSED.
- dealiased: Re 44/46/48 -> -1.1484e-2/-9.277e-3/-7.151e-3 (Om .3662/.3679/.3697): Re_c ~ 54.7 (linear from 46,48).
- pointwise : -2.104e-3/-6.557e-4/+6.277e-4 -> Re_c = 46.99.
- => at (40,49) the two discretisations disagree by ~8 in Re_c; the dealiased one (what Newton solves) has NO orbit at Re=50.
  Steady states saved: steady_40_49_44_46_48.npy.
### nf_seed_spec.py smoke (toy 24/25/K3)
- (a) quadratic structure PASS (two B estimates 1.5e-7, polarisation 4.7e-8); (b) q, p residuals 1e-12, <p,Mq>=1 PASS.
- (c) NOT MEANINGFUL on toy: the toy dealiased k=1 mode never crosses (Re lam -2.0e-3 at 107, -1.6e-3 at 111, slope ~9e-5/Re);
  seed residual slope 1.0 = the O(eps) term eps*Re(lam)*Mq. Needs a grid with a genuine Hopf.
