# 786 — Power iteration for the Schur left phase vector is impractical at psi_adj cost

`scripts/a412/wpow.py`: power iteration on Ψ'ᵀ (cpladj.psi_adj, 16 Picard periods, ≈ 45 min per application),
started from the Y part of E's left vector for 0.9574.

| it | Rayleigh wᵀΨ'ᵀw | ‖Ψ'ᵀw − λw‖ (‖w‖ = 1) | cos(w, ẏ) |
|---|---|---|---|
| 0 | 0.540 | **87.3** | 1.2e-3 |
| 1 | 0.078 | 0.148 | 5.4e-3 |

Readings.
1. ‖Ψ'ᵀ w_E‖ ≈ 87 for the unit start vector. E's left phase vector, restricted to Y, is **not** close to a left
   eigenvector of the Schur map. It has a large component along Ψ''s strongly amplified directions (consistent with
   the transient ≲ 340 of 752 and the one-period enstrophy gain 8.24 of 740). The μ = 1 relation between E-level
   and Schur-level eigenvectors does not transfer at μ = 0.957, so 784's γ ≈ 7e-4 is an E-level number, not yet the
   Schur one.
2. After one step the iterate falls into a weakly amplified subspace (Rayleigh 0.08). Plain power iteration targets
   the largest |μ| of Ψ', not μ = 1, so it will not find w; it needs inverse/shifted iteration, i.e. solves with
   I − Ψ'ᵀ.
3. Cost. One solve needs ~60 period-map applications through the deflated Neumann series (752–753). At psi_adj's
   45 min each that is ~45 h per solve. Not affordable. This is precisely the case for 697's interface factorization
   (Ψ' application ≈ 35 s instead of ~17–45 min): with it a solve is ~35 min, and w costs a few solves.

So the next item is engineering, not analysis: build 697's factorization
  Ψ = Ψ₀ + G_T (I − L)⁻¹ F̃ Γ₀,
with Ψ₀ = disc period with frozen tables, G_T / G_tr = disc responses to tables, F̃ = strip-only periodic flush
(~9 s), and L = F̃ G_tr resolved once on its range. Validate one column against psi_fwd (target 1e-6). Then w by
inverse iteration, then the two scalar checks of 785.
