# 442 — wake subtraction (lift) in gal

psi_tot = psi_base + psi_gal + psi_L.  psi_L is FIXED: defined by its vorticity zeta_L = chi(x) sigma(eta) zeta_W
(W's resolved wake, x0 = 12, harmonics k <= 3), psi_L = rho(r) * (exact polar Biot-Savart of zeta_L on [13, 100]),
rho a C^inf ramp 0 (r <= 2) -> 1 (r >= 13) so the lift vanishes at the cylinder.  Green's integrals by exact
exponential-kernel product integration on a 0.02 grid (liftbuild.py); band ML = 256, |k| <= 3 (lift12s.npz, 114 MB).

gal changes (env GAL_WAKELIFT; unset => bit-identical, checked: residual 1.472e-11 both ways):
- Core.momentum: products (Z + Z_L) x (U + U_L) on the lift band, rows truncated to M; lift linear terms (d_t, nu curl)
  added truncated; same for the zone-2 pressure-tail path.  Core.lift_fields / bg_fields.
- gal_bc: trace T += lift trace at R (boundary rows, and the dOmega rows).
- gal_jac: PC/array path uses base + truncated lift; the GMRES matvec (jac_action) uses the exact full-band lift
  linearisation: |Jv - FD| / |Jv| = 1.5e-15.
- W: under-relaxed street Picard (RELAX, RELAXS, NPIC) lets W start at x0 = 12 (was singular at 15).
- liftseed.py: seed = c - (gal-basis LSQ fit of the lift).

Result (mesh 6,10,128,10,G12:7,Z~40:48, g = coupled_sg4, NOT re-coupled):
Newton |R| 1.4 -> 1.3e-1 -> 1.8e-3 -> ... -> 1.0e-9 (exact-J restart: 2e-4, 3.7e-5, 1.1e-6, 1.0e-9; GMRES 100-400/step).
Omega 0.3833086 (unlifted, same mesh and g: 0.3831587)  St 0.1220109  C_D 1.405227.
Absolute vorticity tail in the top 8 kept modes (max over k <= 2):
| r | 10 | 20 | 30 | 38 | 45 | 60 | 80 | 99 |
| no lift | 3.4e-5 | 3.3e-4 | 4.6e-4 | 3.7e-4 | 6.4e-8 | 2.2e-6 | 6.1e-6 | 6.2e-6 |
| lift | 3.4e-5 | 5.2e-5 | 3.9e-5 | 2.9e-5 | 3.1e-6 | 3.2e-6 | 1.9e-6 | 2.1e-6 |
Inner zone 6-15x better; r = 10 untouched (lift starts at 13); r = 45 worse (correction near the zone interface).
The remaining correction tail is W's own error (its inflow at x0 = 12 came from the truncated gal) - it should fall
when the lift is rebuilt inside the coupled loop (W inflow from the lifted gal).
(lift12s.npz, 109 MB, not committed: rebuild with liftbuild.py data/re50/w_x0_12.npz 12 6,10,128,10,G12:7,Z~40:48 OUT 384, then truncate to |k|<=3, ML=256)
