# 756 — Where the absolute clock enters the coupled linearization (answers 755's question)

Read from `scripts/a412/cplstep.py` and `/home/claude/work/stripbase.py`. No computation.

The linear map E is assembled from three base states that are not one solution of one autonomous system:

1. Disc: libdisc linearized about the refined orbit R48M176(f), stepped at absolute times t_n = nH.
2. Strip base flow: `stripbase.make()` prescribes it. Mean plus K = 6 harmonics interpolated from the separate
   far-wake dataset `session_1127/W48_1/w.npz` in similarity variables (log x, y/√(νx)). The harmonics carry an
   absolute phase ph(x) = ∫ −Ω/(1 − 0.0245√(130/x)) dx, an empirical dispersion fit with Ω taken from the orbit.
   `S.vel(t)` evaluates this at absolute t. So the strip base is an external forcing of fixed phase. It is not
   advanced with the disc state and not the time-shift of a coupled solution.
3. Exterior history `qhist`: the emission record is convected at a fixed speed Uc = 0.98 with a fixed period
   TP = NST·H and summed over KH = 180 past periods. The period is input.

Consequence. Shifting the disc orbit in time while holding (2)–(3) fixed is not a solution of the linearized
problem, so E has no μ = 1 mode. That is exactly what 755 measured (nearest multipliers 0.967 pair, 0.957). This is
reading (a) of 755: the object certified is a T-periodic orbit of a disc-plus-strip model **forced** by a
prescribed far-wake base flow with period T = 2π/Ω set from the orbit. In such a model T is not determined; it is
an input.

For the prize statement (the Strouhal number of the Re = 50 wake) this is a real gap in the architecture, not a
cost issue. The period has to be an output. That needs one of:
  (i) a phase-equivariant exterior: strip base and history kernels expressed relative to the disc phase (base
      harmonics as functions of x − ct and of the same phase variable as the disc), with T as an NK unknown plus
      a phase condition; the linearization then gains the ∂/∂T and ∂/∂phase columns and a genuine μ = 1;
  (ii) a sensitivity argument: certify the forced orbit for every T in an interval and show that only one T is
      consistent with the strip base being the far field of the disc orbit itself (a 1-D shooting in T on top
      of NK), which makes the far-wake fit part of the fixed point instead of data.
(i) is the clean route. All the deflation and cost work (radius 0.609 after deflation, transient ≤ few hundred)
carries over, since the new columns are rank-2 additions.

Next: check how the earlier final-proof docs posed the exterior (whether T was already meant to be fixed, with
St argued separately) before building (i).

## Check against the architecture (154, 530, 602)
The architecture always meant Ω to be an unknown: 154 has "unknowns (c, Ω), phase condition is the extra row";
530 has F(x₀, Ω) = Φ_{2π/Ω}(x₀) − x₀ bordered by the phase condition; and 602 lists the phase condition among the
items that carry over. So the drift is in the coupled/extended implementation (696 → 744–755), which inherited a
prescribed strip base and a fixed-period history from couple_abc. The NK built on E must go back to the
architecture: route (i), with the strip base and history kernels phase-locked to the disc unknowns and Ω bordered.
That is now the blocking item for the matrix-free route, ahead of cost.
