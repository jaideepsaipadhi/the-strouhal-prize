# 728 — Discrete adjoint of the coupled map Ψ (disc + strip + exterior glue)

Builds on 727 (disc step adjoint).  Everything below is the exact transpose of the code that defines Ψ (cplstep.py),
checked by dot tests.

## Pieces
1. **Disc step with boundary data.** `disc_stepT` now also returns the bars of the boundary tables it reads: the Oseen
   flux data Q (NAB×NM, through `qa` at implicit nodes and `qd` in Fexp) and the m=0 edge data G (through `ga`/`gadot`).
   Data columns are probed once per implicit coefficient d. Dot test incl. data (`cdisc/tadj3.py`): 6e-13.
   Step n reads Q rows n, n+1 and (with weight that turns out to be zero, see below) n+2.
2. **Strip RK4 step (cons form).** `ls_stepT` in `cstrip/libstrip.c`: transpose of fluxes, ownership/lost functional,
   outflow row, and the Biot–Savart convolution (kernel odd ⇒ Kᵀ = −K on the padded grid). Inputs (z, u_e, v_e), outputs
   (z′, lost). Dot test (`cstrip/tadjs.py`): 3e-16.
3. **Glue** (`cpladj.py`): drive (disc → strip vorticity and induced velocity), ψ_ind/qfar/qhist (strip → Q),
   Γ bookkeeping (GK), emission record, fill/begin, and the 1-D m=0 edge solver M0 (hand-transposed time loop, forcing
   via jax vjp). `period_fwd` re-implements one period of `cplstep.psi` as an explicitly linear map of
   (Y0, carry) with carry = (z0, emission record, Γ record, disc states, Q table); it reproduces cplstep to 1.2e-12 /
   9e-13 over two periods.
4. **One period.** `period_adj` is the exact transpose of `period_fwd`: dot test with random Y0, carry and bars,
   rel. 2.1e-12 (fwd 71 s, adj 116 s on 2 threads). The stale-Q-row channel (row n+2 read at step n from the previous
   period) carries 1e-11 of a 7e3 inner product — numerically zero, so Ψ has no hidden period-lag coupling through it.
5. **Ψ\*.** At the periodic fixed point Ψ = C_y + C_x(I−B)⁻¹A, so Ψ\* = C_y\* + A\*(I−B\*)⁻¹C_x\*: iterate
   carry-bars ← period_adj(ȳ, carry-bars); each sweep's Y0-bar converges to Ψ\*ȳ at the same geometric rate as the
   forward Picard over periods (`psi_adj`).

## Cost
Forward period ≈ 70 s, adjoint period ≈ 2 min (2 threads); Ψ\* ≈ 12–16 adjoint periods. Same order as Ψ, as it must be.
The adjoint is what makes Y₀ = ‖A F‖, Φ\*, Γ\* and the Z₁ tails (doc 725) computable column-by-column on a cluster.

## Full Ψ\* check (fixed point)
Forward: 16 Picard periods on Y = fill(tv) (|Δy|/|y| per period: 1.4, 2.4, 2.3, .59, .51, .85, .36, .10, 1.4e-2, 1.7e-3,
1.1e-3, 8e-4, 1.1e-4, 2.1e-5, 2.7e-5). Adjoint: 16 sweeps on random ȳ (|ΔȲ|/|Ȳ|: .73, .36, .36, .28, .22, .13, 4.9e-2,
1.4e-2, 2.9e-3, 1.3e-3, 7.6e-4, 2.0e-4, 4.9e-5, 9.5e-6, 4.7e-6).
⟨Ψ Y, ȳ⟩ = 1.7072359673 vs ⟨Y, Ψ\*ȳ⟩ = 1.7072359675: **rel 9.5e-11**.

Observation that matters for cost: both iterations show the same profile — ~8 periods of transport transient (strip
flush-out, nilpotent-like) followed by geometric decay at ≈0.2–0.5/period. Picard to 1e-10 needs ~25 periods; the
tail is a handful of slow modes, so Anderson/GMRES on the carry should cut Ψ and Ψ\* to ~12 periods each. Not done yet.

## 729 addendum: Anderson on the period carry does not pay
Type-II Anderson (m=4, memory-light Gram form) on the full carry vector (z0, emissions, Γ, states, Q table), forward, Y = fill(tv).
Residual |G(x) − x|/|G(x)| per iteration:
1.73, .94, .18, .25, .08, .12, .032, .015, 7.7e-3, 4.7e-3, 2.8e-3.
That is ≈0.6 per iteration after the transient. It is no better than plain Picard, whose |Δy| reached 2e-5 at period 14.
The reason is structural: the carry dynamics is dominated by transport through the strip and the emission history. That is a
shift-like (nearly nilpotent) operator, and Anderson extrapolation gains little on it.
Decision: keep plain Picard, about 16 periods for 1e-5 and about 25 for 1e-10. For the dense columns this matters less, because
697's interface factorization Ψ = Ψ₀ + G_T(I−L)⁻¹F̃Γ₀ already removes the per-column period iteration. The period loop is only needed
for the few right-hand sides (F, and the adjoint data for Y₀/Φ*).
