# 769 — The unstable pair is the m = 0 forcing path: disc → F → 1-D u_θ solver → pivot A0 → disc

Facts about the "edge solver" (m0lib, M0S_): its grid rM covers the **whole disc**, r ∈ [1, 48] (1500 points),
with no-slip u = 0 at r = 1 and u(48) = Kelvin u_R. It integrates the m = 0 azimuthal momentum equation with
forcing F(t) = the m = 0 projection of the disc's coupling terms (`forcing_j`), using dt = 0.01 and 10 substeps
per H. Each step, only one number goes back to the disc: the m = 0 pivot A0 = P_fit(u). So m = 0 is represented
twice: the disc's own m = 0 block, forced through the disc's own coupling, and the 1-D profile, forced by F
computed from the disc.

Test: inline E with the edge solver's forcing switched off (NOF=1: u evolves by viscous diffusion with the Kelvin
boundary value only). Growth of ‖E^k x‖ (`powgrow.py`, 16 periods):

  step ratios k=9..16: 0.915, 0.999, 1.611, 0.687, 1.059, 1.243, 1.013, 0.647. Product over these 8 periods 0.873,
  i.e. **≈ 0.98 per period**. Versus ≈ 1.21–1.29 per period with F on (767/768).

The 4-step beat of the ±1.7 rad pair is gone. So the spurious instability is the F path alone. The forcing that
drives the disc's own m = 0 block is applied a second time through the 1-D solver, and the result is injected at
the pivot. That closes a positive loop: m=0 ↔ m=±1 through the base, with a gain above 1 at frequency ≈ 0.28Ω.

What the m = 0 closure has to supply, per 574/582: one datum the interior cannot determine, namely u_θ(R), which
Kelvin's circulation gives. The interior m = 0 dynamics already lives in the disc. So the consistent closure is NOF
plus Kelvin. The 1-D solver then only interpolates the boundary datum, and could be replaced by the CVEC/GBC
affine m = 0 row with g = u_R from Kelvin, which is what 568/576 did.

Next: phase multiplier of inline E with NOF (Arnoldi, running). If it stays ≈ 1 with no unstable modes, NOF + Kelvin
is the m = 0 closure for the NK, and the linearization has a clean spectrum: phase mode plus decaying modes.
