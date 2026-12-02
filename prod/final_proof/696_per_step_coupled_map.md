# 696 — Per-step coupled Schur map built and validated (2e-5 vs couple_abc); two corrections to 694's cost plan

## What was built (scripts/a412/cdisc, cstrip, cplstep.py)
| piece | check | speed |
|---|---|---|
| libdisc.c: integ9c as a library (disc_init / disc_run / per-step disc_begin, disc_step, tables filled step by step) | vs the integ9c executable, same tables: 1.3e-12 (whole run), 3e-13 (per step, progressive filling) | 25 s per period (exe: 100 s) |
| libstrip.c: batched strip, both rhs forms (conservative flux form with ownmask and the lost-circulation rate; non-conservative), bsmask, per-vector u_ext | vs strip.py: 9e-17 (both forms, 4 RK4 steps, 3 vectors) | 5.2 ms/step/vector (numpy 34 ms). FFT padded to 5-smooth sizes ≥ 2n−1 (514 = 2·257 was the bottleneck) |
| cplstep.py: the Schur map Ψ (disc map with periodic exterior) with per-step coupling: strip from the disc at t_n, then the disc with Q[n+1] from the strip at t_{n+1}; the period loop only enforces exterior periodicity (z₀, emission record) and the m=0 edge table A₀ | vs couple_abc converged (10 sweeps, NPER=5, dQ 3e-7) on the arn_psi test vector: **2.0e-5** | 33 s per period (disc 26 s) |

Exterior fixed point of cplstep, |dz₀|/|z| per period: 1, 0.45, 0.31, 0.22, 6.3e-2, 1.9e-2, 1.2e-2, 6.8e-3, 2.9e-3,
9.8e-4, 2.7e-4, 1.2e-4, 4.3e-5, 1.6e-5. Flush (~4 periods, the strip residence time) then ×0.4 per period.

## Correction 1: R1 (half-period symmetry) holds for the Schur map, but does not reduce cost
Ψ is not U(T,0) on the disc. It is the Schur complement S = I − A − B(I−D)⁻¹C of I − U with respect to the exterior.
With Ũ = R·U(T/2,0), U = Ũ², and the scalar identity (1−λ²)⁻¹ = ½[(1−λ)⁻¹ + (1+λ)⁻¹] applied to the commuting
operator Ũ:
  (I − U)⁻¹ = ½[(I − Ũ)⁻¹ + (I + Ũ)⁻¹].
Taking disc blocks: **S⁻¹ = ½(S₋⁻¹ + S₊⁻¹)**, with S∓ the Schur complements of I ∓ Ũ (half-period disc map, exterior
twisted-periodic: z(T/2) = ±R z(0)). Exact, and ‖S⁻¹‖ ≤ ½(‖S₋⁻¹‖ + ‖S₊⁻¹‖). S₋ carries the phase mode (Ũ ∂ₜu = ∂ₜu).
But each half-period problem still needs the exterior flushed (~2× as many half-periods), and both signs are
needed, so the column-period count is the same as for S. **No ×2.**

## Correction 2: R4 ("one solve per step, no Picard") does not exist for Ψ
Per-step coupling removes the disc↔strip sweeps within a period, but Ψ's exterior must be time-periodic. That is a
fixed point over periods whose rate is set by the strip's residence time (~4 periods at x₁ = 100) and then the slow
loops (emission-record history, m=0 edge): ~12 periods per column to 1e-4. couple_abc reaches the same accuracy in
~8 sweeps × (1 disc + 5 strip periods). The gain from per-step coupling is ~1.6×, not ≥7×.

## Negative result: IMEX on the real disc
CN/AB2 (factor ~2 growth per step) and SBDF2 (~1.5 per step) are unstable at H = 0.1, because the explicit advection at the
wall (m|u|/r·H ≈ 6–8) lies outside both stability regions. CN also does not damp the stiff νm²/r² modes. SBDF2 is
stable from 4 substeps per H. Against SDC on smooth data after 20 steps: 2.7% (k=4), 0.6% (k=16), at 0.31 / 1.1 s per H,
versus SDC's 0.157 s per H. **SDC stays.** 690's 25× was on small cores, with the mean advection inside the CN factor.

## Revised cost of the dense Ψ
Per column ≈ 12 periods × 33 s ≈ 6.6 min. 2.2e4 columns ≈ 2400 CPU-h; with R3's adaptive truncation (×3.7)
≈ 650 CPU-h. **On this machine (2 cores): ~2 weeks. On a 128-core node: ~5 h** (columns are independent).
Remaining realistic levers, in order:
1. Krylov (block GMRES) on the exterior fixed point instead of plain iteration: near-nilpotent transport ⇒ ~5–6
   iterations instead of 12 (×2).
2. Disc batching: the band solves and FFTs for many columns at once (×2–3 expected; the disc is 79% of the time).
3. R3 itself (the energy-tail bound of 530, made explicit).
Together, maybe ~100–150 CPU-h, which is days here.
