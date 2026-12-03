# 739 — Pinning the mechanism: the viscous closure is dissipative; energy enters through the Oseen rows and the base-flow inflow flux at r = 48

Experiment: drop the Oseen coupling (no OSEEN, CVEC kept) and repeat 738 and 735.
1. **Per-m viscous closure without Oseen rows** (lyap.py, NOOSE): ‖R‖_E = 1.000 for m = 0…5, symmetric part ≥ +2.9e-4. **Dissipative.** The
   CVEC fill is innocent.
2. **With Oseen rows** (738): symmetric part down to −83 at m = 1, ‖R‖_E = 4.3. The rank-one Oseen rows carry all of the per-m
   non-normality.
3. **Full SDC step (base flow in Fexp) without Oseen**: one-step gain **57** (vs 14.4 with Oseen).

Mechanism. On the open disc, the perturbation energy identity has the boundary flux −∮ U_r |u|²/2. On the inflow arc (U_r < 0) it
injects energy at a rate set by the boundary trace |u(R)|². A thin sheet in the last element (h small) has tiny E but a large trace, since
|u(R)|² ≲ (C/h)·E. So the inflow flux amplifies it in one step. Without the Oseen closure nothing supplies the compensating exterior flux,
so the gain is 57. The Oseen rows bring the exterior's linear response back, which gives 14, but the rank-one form is not the energy-exact
exterior. In the continuum, disc + exterior energy has no boundary term (the flux cancels across R), so the sup over L² is controlled. A
disc-only norm cannot be, because the trace is not L²-bounded.

Consequences:
- No disc-only quadratic norm (E, E + β·m|ψ_p|², per-m Lyapunov) can remove this. The defect is a trace term.
- The step-augmented norm G_K works because S smooths the trace. That is why the gain drops from 14.4 to 2.49 at K = 1.
- The principled closure would discretise the exterior Oseen energy flux exactly, as a DtN in the energy-symmetric form, so that the
  discrete disc + exterior energy has no boundary source. That is a stepper redesign. Without it the NK runs in G_K, where all sup-type
  constants (m̃, Γ, Γ*, Φ*) are measured, and the 14× never enters.
