# 547 — Probe stepper integ7c built. First separation test: locality fails at t = 0 for both bump types. No-slip forces a wall vortex sheet. The fix: probe in interior vorticity, with the wall part slaved.

## integ7c
integ6c with a probe driver:
- reads the export once, then loops segments × probes from a probe file;
- writes each probe's state at the end of every segment (T0, NSEG and SEGSTEPS from env; forcing moved to argv[4]);
- export /tmp/p48.bin: R48M176, RO = 48, m0free, H = 0.1, M = K = 4, so one step per Δt = 0.1 segment.

**Cost:** 4 probes × 1 segment = 3.4 s including setup. The setup is paid once per call, not per probe.

## Test (`probe_test.py`)
Colour 0 has 45 band members. One run with the colour probe plus 3 of its members alone. For each member, compare the footprint-masked probe output
with the member's own output.

| measure | ψ-bump band (544/546), in ψ | ψ-bump band, in ω | ω-bump band (Galerkin Poisson), in ω |
|---|---|---|---|
| single-column content outside its footprint after 1 step | ≈ 1.0 | 0.09–0.23 | 0.06 (near wall) / **0.87–0.89 (far)** |
| the same at **t = 0** | — | 0.09–0.25 | 0.06 / **0.98** |

### Reading
1. **ψ is non-local** (Δ⁻¹), so locality must be measured in vorticity. As expected.
2. **ψ-bumps are not vorticity-local**, 9–25% outside the footprint at t = 0. The radial LSQ fit into gal's basis rings, and vorticity is two
   derivatives of ψ. Fixable by construction, but see 3.
3. **ω-bumps cannot be admissible on their own.** No-slip (ψ = ψ_r = 0) requires the compatibility conditions ∫ω·h dA = 0 for every
   harmonic h. So a far vorticity bump comes with a **wall vortex sheet** that cancels its harmonic moments. The Galerkin projection produces it:
   98% of the L² vorticity of a far ω-bump sits at r = 1.00. **This is the non-locality of caveat 3 (542), present at t = 0 and not small.**
   - In velocity norm the sheet is milder, but probing separates vorticity, so it is decisive.

## Fix (design)
Use **interior vorticity** as the probed variable, with the wall part **slaved**:
- ω = ω_int + Σ_k μ_k(ω_int)·W_k. Here μ_k are the harmonic moments of ω_int (exact functionals) and W_k are fixed wall-layer fields: the response
  of the no-slip projection to unit moments, computed once from the basis.
- Probes and columns live in ω_int, which is local. After each segment, take the output ω, subtract Σ_k μ_k(ω_int,out)·W_k exactly (an algebraic
  identity, not an approximation), then mask footprints.
- The wall layer's dynamical effect on the interior (diffusion off the wall) is local to the near-wall columns. Its induced velocity on far
  columns is the 542 first-order moment subtraction, with the wall moments added to the far-BS moments.
- **Moment count:** harmonics on the exterior of the cylinder with decay, r^{−k}cos kθ and r^{−k}sin kθ for k ≤ p. With p ≈ 20 that is about
  40 fields W_k.

## Next
1. Compute W_k: the Galerkin no-slip projection of each harmonic-moment generator.
2. Redo the t = 0 locality check in ω_int; the target is ≤ 1e-3 outside the footprint.
3. One segment: separation error with the slaved wall part removed, before and after the far-BS first-order subtraction.
