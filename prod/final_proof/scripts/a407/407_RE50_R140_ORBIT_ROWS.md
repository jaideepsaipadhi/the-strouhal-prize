# 407 — Re = 50 orbit on R = 140, measured trace rows at R₀ = 100, and the far-wake loop with real data

Status: 2026-11-18. RUN (sandbox, 2 CPU, ~35 min total).

**Orbit** (data/re50/orbit_Re50_R140_14_10_48_10.npz): GAL_R = 140, size 14,10,48,10. DNS from rest (return defect 6.6e-4, Fix(S) defect 2.8e-4), then Newton:
|R| 1.05e-2 → 9.0e-3 → 7.9e-3 → 7.7e-3 → 4.1e-3 → 3.6e-5 → 2.3e-9 → **2.2e-11**. **Ω = 0.3889734230, St = 0.12381409, C_D = 1.433600** (literature at Re 50: St ≈ 0.122–0.123,
C_D ≈ 1.4; the R = 100 orbit's 0.1184 was domain-truncated).

**Rows at R₀ = 100** (a314/rows314.py, slices x = 55…97, ETAMAX 14; data/re50/rows100.json):
F0 0.619, F1 0.550, F2 0.728, F3 0.850, F0t 0.362, F1t 0.278, B0 0.840, f0 1.517 (D_eff ≈ 1.41–1.43). Against the Re 65 stand-ins (0.382, 0.425, 0.74, 1.334): F0/F1
higher, F0t/B0 lower. Flag: the "d_eta(mode) 2.4–3.2" resolution diagnostic (M = 48) says the angular resolution is marginal for η-derivatives at x ≈ 100. Re-measure at
M ≥ 96 for rigour. (rows314's PART B needs G314 for R₀ ≠ 300 and was not run.)

**Far-wake loop with these rows** (agrp_unified_numrange.py: Lemma 404 level-1, a_g = C₂ε²; D = C_D = 1.4336):

| R₀ | 80 | 90 | 100 | 120 |
|---|---|---|---|---|
| C₂ = 1.0 (float) | 0.93 | 0.72 | **0.58** | 0.41 |
| C₂ = 3.0 (crude rigorous) | 1.12 | 0.84 | **0.66** | 0.45 |

**R₀ = 100 passes with measured Re 50 data** (loop 0.58–0.66). R₀_min ≈ 85–90. The R₀ reduction 300 → 100 now rests on Lemma 404 (proved) plus owed items 405 §3.
