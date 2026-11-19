# 420 — S3 first coupled loop (gal r ≤ 100 ⇄ W x ≥ 60 + Biot–Savart exterior): runs, not yet robust

Status 2026-11-18. Scripts: `couple.py` (one round), `w_s3.py` (W with inflow/lateral/Ω overrides), `loop.sh` (rounds with relaxed g), `bs_check.py`, `ga_check.py`, `ga_from_w.py`, `mk_g.py`.

## Pieces that work
- **gA identity (k ≠ 0):** gA_{k,m} = ∫_{r>100}(100/ρ)^{|m|} ω_{k,m}(ρ) ρ dρ — checked against the R180 orbit to ~1e-5. k = 0 = same minus the linear Oseen-wake term R·ssrc·D.
- **ψ representation:** ψ = Uy + BS(ω) + H, H harmonic (c_m r^{-|m|} + d_m r^{|m|}, log for m = 0), fitted on r = 25, 45 from gal: reproduces gal's ψ to 1e-5 inside the fit range.
  The interior-type part d_m (|d_m|·100^{|m|} ≈ 0.75–0.9) stays large: gal's own outer closure implies exterior vorticity that is not the W vorticity — this is exactly the mismatch the loop must remove.
- **g from traces:** g := closure rows on the exterior traces at r = 100 (W ψ in the wake strip, BS + H elsewhere, C² blend on η ∈ [4.5, 7.5]). Consistent by construction; no Green kernels.
  Its m-spectrum is broad (as is the R180-orbit g): the wake crosses r = 100 narrowly.

## Loop results (R = 100, 12,10,48,10; W: ND 16, NE 32, K_W = 3)
| round | g used | gal | Ω | St | C_D |
|---|---|---|---|---|---|
| — | 0 (uniform Oseen) | conv. | 0.372023 | 0.11842 | 1.3969 |
| — | from R180 orbit | conv. | 0.390991 | 0.12446 | 1.4440 |
| 2 | ext (W from Neumann-lateral round 1) | conv. (12 its) | 0.383841 | 0.12218 | 1.4254 |
| 3 | 0.5-relaxed | conv. (≈ 15 its) | 0.386592 | 0.12306 | 1.4194 |
| 4 | — | **W mean diverged** (Dirichlet lateral data from round-3 W) | — | — | — |
- Un-relaxed g steps stall gal's line search (|R| ≈ 0.06); θ = 0.5 relaxation converges.
- Round 4 failure: W's mean Newton (29 its, |ΔSrc| 4e4) with lateral ψ data built from the previous W. The k = 0 lateral Dirichlet data are the weak point (far-x BS of the truncated wake;
  constant extrapolation beyond x = 2000; inflow-corner mismatch 2 %).
- St literature at Re 50 (Williamson fits) ≈ 0.1225–0.1231 — rounds 2–3 sit in that band, but the loop is **not converged** (Ω moved 7e-3 between rounds 2 and 3).

## Next fixes
1. k = 0 lateral data: add the analytic far-wake tail to BS (Oseen wake beyond x = 10⁶ and beyond the W window), drop the constant extrapolation; relax lateral data between rounds.
2. Under-relax W's lateral data as well as g; monitor ‖ψ_gal − ψ_ext‖ at r = 100 (round 3: k0 7e-4, k1 1.3e-2) as the convergence measure.
3. Then K_W ≥ 6, NE ≥ 40, and the convergence table.
