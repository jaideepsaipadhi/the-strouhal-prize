# Re = 50 orbits (2026-11-18, sandbox, 2 CPU)
Galerkin solver (prod/final_proof/scripts/gal), GAL_R=100, GAL_BC_M0=DTN, oseen PC.
| file | size (E,p,M,K) | |R| (Galerkin) | Omega | St | Cd |
|---|---|---|---|---|---|
| orbit_Re50_R100_8_8_24_6.npz | 8,8,24,6 | 4.97e-11 | 0.4032 | 0.1283 | 1.487 |
| orbit_Re50_R100_12_10_48_10.npz | 12,10,48,10 | 4.74e-11 | 0.37202295 | 0.11841858 | 1.396858 |
Recipe: DNS (gal_dns.py, dt 5e-3, saturate; return defect 1.5e-3) -> fit K -> gal_newton.py (6 Newton steps, quadratic).
DNS at the larger size was started with --init from the small checkpoint (direct Newton prolongation 8,8,24 -> 12,10,48 stalls; damped steps).
Harmonic sizes from the DNS fit (12,10,48,10): |c_k| k=0..7 = 2.9, 3.8, 0.90, 0.38, 0.048, 0.0087, 0.0010, 1.6e-4 (ratios ~0.1-0.4, mean ~0.18; Re 65: ~0.43).
NOT production: R=100 (production R0=300), modest resolution; the Galerkin residual is a test-space residual, not the continuum Y residual.
