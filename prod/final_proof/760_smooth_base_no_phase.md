# 760 — Smooth W evaluation fixes the base residual; μ = 1 is still absent → the defect is in the memory closure

1. Smooth base. `scripts/a412/wsmooth.py` evaluates W on its own element structure: 13 x-elements with 21
   Chebyshev–Lobatto nodes in log x each (node fit error 2e-14), 41 CL nodes in η ∈ [−8, 8], barycentric in both,
   harmonic velocities from W's ψ_k. Base residual as in 758/759 (`rbtest2.py`):

   | h | ‖∂_t w̄ + ∇·(U w̄)‖ | ‖νΔw̄‖ | ‖R_B‖ / ‖∂_t w̄‖ |
   |---|---|---|---|
   | 0.25 | 0.0387 | 0.0390 | 0.0058 |
   | 0.125 | 0.0387 | 0.0391 | 0.0030 |
   | 0.0625 | 0.0388 | 0.0391 | 0.0029 |

   It converges now. The plateau 0.29 % is W's own L² residual (K_W = 6 truncation; W's H⁻¹ residual 1.16e-5 is a
   different, weaker measure). This beats production's 2.65 % by ×9 at h = 0.25. It is available as
   `WSMOOTH=1` in `/home/claude/work/stripbase.py` (default unchanged; backup stripbase.py.bak760).

2. Spectrum with the smooth base (`floqe.py`, WSMOOTH=1, deflating only the non-phase slow modes, restricted
   space, 50 matvecs). Top multipliers: 0.7875 (pair), 0.7836, 0.7704 (pair), 0.7643. **Still no μ ≈ 1.** At a
   0.3–0.6 % base residual a time-shift mode would sit within a few per cent of 1. So 758's residual was real but
   is not the cause.

3. Does any Floquet mode look like the time shift? Cosine between the Y block (m ≥ 1, where the ẏ fit is good to
   2e-4) of each 744 Floquet vector and ẏ(0) from the orbit: at most 0.20, for every mode including the 1.676
   pair, the 0.967 pair and the 0.957–0.91 real modes. No mode of E is the shift.

4. Together with the 1.676 pair. The Re = 50 limit cycle is attracting, so the linearized period map of the
   autonomous flow has its nontrivial multipliers inside the unit circle and a μ = 1 shift mode. E has the
   opposite on both counts: an unstable pair at 1.676 and no shift. 744 attributed the 1.676 and 0.967 pairs to
   the Γ-record delay loop. So the extended state (records GK, emg, F, Qtab carried between periods,
   periodicity imposed on the exterior memory) defines a linear system that is not the linearization of the flow.
   The disc and strip pieces are each validated (adjoints to 1e-13, base now consistent); the coupling through
   the memory records is where the dynamics changes.

Consequence (honest). The cheap extended-shooting route (745–757) costs a map E that is not the derivative needed
by the NK. Its contraction and cost numbers stand as properties of E, but they don't certify the orbit. Options:
  (a) Go back to 697's interface factorization (disc-only state, exterior through a low-rank (I − L)⁻¹
      precompute). There the period map is the disc map plus a fixed linear exterior response: check first that it
      has the shift mode.
  (b) Reformulate the memory: carry the exterior as a genuine state (strip vorticity plus far-field multipoles)
      rather than as periodic records closed by Picard. That is the formulation in which time-shift equivariance
      holds by construction.
Before either, the quickest discriminating test is to take the ψ-map of 696/cpladj (records closed by Picard
over 16 periods, i.e. Ψ itself) and apply it to ẏ: Ψẏ ≈ ẏ or not. That isolates whether the Picard-closed exterior
keeps the shift.
