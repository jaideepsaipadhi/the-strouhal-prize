# 310 — gal_dns.py v66: resume-as-extension of a completed checkpoint

Change (diff against `gal_dns.py.bak_v66`; 3 hunks):
1. `load()`: if the checkpoint phase is `sampling`, all Ns+1 samples are nonzero (the sampling is complete), and t < --t_end, then reset to `transient` (samples/T/t_s cleared, ns_done dropped). The lift history is kept.
2. `run()`: `self.t_resume = self.t`.
3. Saturation gate: `t > max(t_min, t_resume)` instead of `t > t_min`.

Purpose: `orbit300.sh` stage loop (TES = 900…2500, t_min = TE − 400) can extend a finished DNS instead of refitting the same period. The refit-only call (t_end = int(t) ≤ t) does not trigger the extension.

## Referee
**Verdict: ACCEPTED_WITH_NOTES.**
- Compiles. Functional test on a small case (GAL_R 40, layout 6,6, M 12, dt 0.02, sat_tol 0.1, scratch `/tmp/claude-0/t310`):
  - fresh → t_end 400 not saturated (exit 2);
  - resume → saturated, fit, return defect 1.02e-2;
  - resume with t_min 0 → "extension", fit 1.80e-2;
  - resume with t_min 700 → integrates on to 701, defect 1.39e-3;
  - refit-only (t_end 714 < t) → no extension, same defect 1.393e-3.
  
  The logic works as specified.
- **Note 1 (the comment overclaims).** "Re-measure the period AFTER the resume point" is false whenever max(t_min, t_resume) = t_resume. Saturation fires at the first it % 50 check after resume, because the lift history is kept. The period then comes from `nper + 1` crossings that lie almost entirely BEFORE the resume, and the run advances only about one period. In the test, t_min 0 gave a resume at 414.3, saturation at 415.0, and a worse defect. orbit300 is safe only because t_min = TE − 400 normally exceeds the previous stop. That fails if a stage sampled past its own t_end, which can happen because sampling ignores t_end. Fix: gate the period on crossings > t_resume as well (or require t_min > t_resume in orbit300).
- **Note 2.** The "completed" test is "every sample slice nonzero", a heuristic. It is acceptable.
- **Note 3.** The checkpoint meta still lacks bc_m0 (309 §1.4). An extension could mix conventions undetected, and `check_resume` does not compare GAL_BC_M0.
