# TAIL_CONSTANTS — numbers for the Schur tail (item tail-numbers, prefix tail_)

Script: tail_fieldsups.py. This is a few-second grid evaluation of orbit_Re50_64x32_R100_K3.npy (FD, K=3, wake map a=0.75, log-radial, Rn=100). ν = 2/Re = 0.04, Ω = 0.382494.
Labels:
- **[RIGOROUS]** marks a formula or inequality that is proved.
- **[INDICATIVE]** marks a number that is a grid sup of a float FD orbit. It is not an enclosure, the wall is under-resolved (h_ξ = 0.073), and the K=3 time truncation applies.

No MORNING_RUNS entry is proposed. Turning these numbers into rigorous ones needs the spectral orbit x̄ plus a derivative enclosure between nodes (FF_CONSTANTS §5). That is not a small computation certain to close a gap.

## 1. Orbit field sups: sup over t (96 phases, all harmonics k ≤ 3 included) and over the grid [INDICATIVE]
| quantity | value | note |
|---|---|---|
| a = sup_{t,x} \|U\| | 1.381 | the old mean-flow value was 1.18; the orbit oscillation adds about 0.2 |
| sup_{t} \|ω_wall\| | 6.82 | |
| G = sup \|∇U\|_op | **6.82** | set by the wall (G ≥ sup\|ω_wall\|); the interior grid max is 4.62 |
| G_s (grid) | 3.10 | below the rigorous lower bound, so the grid misses the wall value |
| G_s used | **3.41** | = ½ sup\|ω_wall\| ([RIGOROUS] lower bound G_s ≥ ½ sup\|ω_wall\|) |

## 2. Time-dependent Lemma 1 (MID_LEMMA1): Y₀ = a√(G_s/ν) + G, C_f = 1 + a/(2√(νG_s))
- The formula and the need for k₀Ω > Y₀ are [RIGOROUS] (MID_LEMMA1 §1–3).
- **Correction:** the old Y₀ = 12.8 used ½‖ω‖ in place of G and mean-flow sups. The proved lemma has G in full, and the orbit makes a larger.

| input set | Y₀ | k₀ = ⌊Y₀/Ω⌋+1 | C_f |
|---|---|---|---|
| grid values (a=1.381, G_s=3.41, G=6.82) [INDICATIVE] | **19.57** | **52** | 2.87 |
| +10% safety on a, G_s, G (1.52, 3.75, 7.5) [INDICATIVE] | 22.22 | 59 | 2.96 |

Tail resolvent ‖𝒟⁻¹‖_{L²→L²} ≤ C_f/(k₀Ω − Y₀), using the grid values:

| k₀ | ‖𝒟⁻¹‖ bound |
|---|---|
| 52 | 9.0 (margin 0.32, fragile) |
| 55 | 1.95 |
| 60 | 0.85 |

**Recommendation (indicative):** k₀ ≈ 60. That gives an O(1) Schur constant and survives about 10% error in the sups.

## 3. Spatial high-mode threshold
Criterion: ν|k_phys|³ > |∇ω̄| pointwise.

**Physical wavenumber [INDICATIVE]:**
- k*_phys = sup_{t,x}(|∇ω̄|/ν)^{1/3} = (30.9/0.04)^{1/3} = **9.2**.
- The sup of |∇ω̄| is 30.9 and is attained at the wall.

**In angular modes m, with k_phys = m/r:** M*(r) = r(sup_{t,θ}|∇ω̄(r,·)|/ν)^{1/3}.

| r | 1 | 1.6 | 3 | 5 | 9.6 | 31 | 100 |
|---|---|---|---|---|---|---|---|
| M*(r) | 9.2 | 7.7 | 9.1 | 12.2 | 21.6 | 49 | 75.5 |

- M*(r) grows with r in the wake, because |∇ω̄| decays more slowly than r⁻³.
- So **no finite uniform angular M* exists** for the pointwise criterion on the whole exterior.
- For the inner region r ≤ 3 it is **M* ≈ 10**. Outside it, the threshold must come from the far-field/Oseen part (D3_EXTERIOR) or from a radially weighted criterion. This is a real open point.
- The grid resolves theta wavenumbers of only 9 to 64 (the wake map compresses near φ=0), so the wall value is at the edge of resolution.

## 4. Bernstein / norm-equivalence factors [RIGOROUS]
- **Time, trig polynomial with |k| ≤ k₀−1, normalised L²_T:** ‖p‖_∞ ≤ √(2k₀−1)‖p‖. That is 10.1 at k₀=52 and 10.9 at k₀=60. With Fix(S), only half the harmonics are nonzero, but the bound is kept as stated.
- **Time derivative:** ‖∂_t p‖ ≤ (k₀−1)Ω‖p‖ (Bernstein).
- **Chebyshev degree N:** |Σc_nT_n| ≤ √((2N+1)/π)‖p‖_{L²_w}.
- **Vorticity:** ‖ω‖ ≤ √2‖∇v‖ (MID_LEMMA1 §5).

## 5. Off-diagonal (harmonic) coupling from orbit coefficient tails [INDICATIVE]
Per-harmonic grid sups of the complex amplitude (k=0 has e₁ removed):

| k | sup\|u_k\| | sup\|∇u_k\|_F |
|---|---|---|
| 0 | 1.099 | 6.195 |
| 1 | 1.94e-1 | 1.16e-1 |
| 2 | 1.34e-2 | 1.33e-2 |
| 3 | 1.17e-3 | 1.23e-3 |

- Geometric decay ρ ≈ 10–13 per harmonic. The vorticity L² ratios are 0.121 and 0.124.
- Geometric tail sums for j ≥ 4: a-tail 1e-4, G-tail 1.4e-4. They are indicative; the [RIGOROUS] form is |ĉ_N|ρ⁻¹/(1−ρ⁻¹) once ρ is enclosed.
- **Total off-diagonal part of B:** ‖B_off v‖ ≤ 2Σ_{j≥1}(sup|u_j|·‖∇v‖ + sup|∇u_j|·‖v‖), with 2Σsup|u_j| ≈ 0.418 and 2Σsup|∇u_j| ≈ 0.262.
  - This is the coupling between band harmonic k₀−1 and the tail k₀ (through j=1). It is **O(0.4), not small**.
  - Hence the Schur complement needs the full band 0..k₀−1 in the finite block, and the tail bound must absorb 0.42·‖∇v‖ + 0.26·‖v‖. That is already inside Lemma 1's a and G, because Lemma 1 uses the full U(t).
- **Core (k ≤ 3) to tail (k ≥ k₀) coupling:** it needs j ≥ k₀−3, estimated at ~1e-50. It is negligible, but only as an extrapolation.

## 6. What remains
1. Rigorous enclosures of a, G, G_s, sup|∇ω̄| and sup|u_j|, |∇u_j| from a spectral orbit, with a derivative bound between nodes. The wall values dominate everything.
2. The far-wake spatial threshold (§3). The angular M* is unbounded in r, so a weighted or Oseen-based argument is required.
3. Whether the operator uses γ_k (MID_LEMMA1 T4). This is needed before Lemma 1 transfers to the truncated DtN operator.
