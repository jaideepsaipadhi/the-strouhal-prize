# mid_pnorm28_FIX — item mid-pnorm-fix28 (resolves the mid-vtrace-Pnorm referee caveat, MIDDLE_LOG l.1804)
Pure bookkeeping. No computation. No MORNING_RUNS entry.

## Patches (backups: mid_pnorm28_CE_prepatch.bak.md, mid_pnorm28_vtrace_prepatch.bak.md)
1. mid_pnorm_CE.md §4: the table is rebuilt at k₀−K = 28 (K=8, k₀=36) using the interval values from mid_kpin §3.
   C_ω* ≤ 7.9258/8.3900 (R=100,M=30; Ω_lo = 0.3825/0.37) and ≤ 3.9960/4.2318 (R=25,M=24).
2. mid_vtrace_TRACE.md l.37: C_E + C_ω is replaced by max(C_E, sup C_ω) (sum-norm P, sharp by the mid_pnorm §2 lemma).
   l.45 is updated to the k₀−K=28 values.

## Statement [PROVED given Thm V, Lemma M, and mid_kpin §2]
For Ω_lo ≥ 0.37 and k₀−K ≥ 28:
  ĉ_E = 2 A_u^E ρ_t^{−(k₀−K)} max(C_E, C_ω*) = 2 A_u^E ρ_t^{−28} C_E   at (R,M) = (100,30) [C_E=20.0] and (25,24) [C_E=16.4].
The max equals C_E because C_ω* ≤ 8.39 < 20.0 and ≤ 4.24 < 16.4, with margins 11.6 and 12.2.
Worst case in the band: ρ_t ≥ 1, so ρ_t^{−|k|} ≤ ρ_t^{−28}. C_ω is decreasing in τ = |k|Ω (Lemma M), so C_ω(k,Ω) ≤ C_ω*.

## Verified vs estimated
- VERIFIED (interval, via mid_kpin_eval.py; mid_kpin is still awaiting referee): C_ω* values.
- ESTIMATED: C_E (floating). The conclusion max = C_E needs only C_E > 8.39, which is robust. The value of ĉ_E itself
  needs a certified C_E.
- CONDITIONAL: K=8, k₀=36 (ASM_THEOREM). Ω_lo ≥ 0.37 needs N3 (Ω̄ − r_Ω ≥ 0.37). The (H_ω) and B-mirror caveats are inherited.
