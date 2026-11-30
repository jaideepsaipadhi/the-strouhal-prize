# 659 — Block Newton–Kantorovich with a θ-weighted max norm: the far field closes without the joint b run

## Lemma (block-triangular inverse in a weighted max norm) — elementary, exact
Split the state x = (x_n, x_f) (near: disc + strip to x = 200; far: x > 200). By 657 the linearization is
[[A, C],[D, B]] with ‖A⁻¹CB⁻¹‖ ≤ ρ ≈ 4e-4·b-scale (feedback). Use ‖x‖_θ = max(‖x_n‖, θ‖x_f‖) on states and
‖(f,g)‖_θ = max(‖f‖, θ‖g‖) on data. For the triangular part (C = 0):
x_n = A⁻¹f, x_f = B⁻¹g − X f with X = B⁻¹DA⁻¹, so θ‖x_f‖ ≤ ‖B⁻¹‖·θ‖g‖ + θ‖X‖·‖f‖, i.e.
  **b(θ) ≤ max(‖A⁻¹‖, ‖B⁻¹‖ + θ‖X‖)**, and C adds a factor (1 − ρ/θ)⁻¹.
The three-term sum of 658 was the wrong combination: in a max norm the near inverse and the far chain do not add.

## Z₁ is blockwise, not b·0.025
621 wrote Z₁ ≈ 0.02 + b·0.025, charging the near-model phase defect δ_n = 0.025 to the whole inverse. Blockwise,
Z₁(θ) = max over rows:
- near row: ‖A⁻¹‖δ_n + (feedback)/θ ≈ b_n·δ_n;
- far row: ‖B⁻¹‖δ_f + θ‖X‖δ_n, with δ_f ≈ 0.012 (street ≤1% + base ≤0.2%, 653).
Z₂(θ) ≤ Z₂/θ (worst case: every bilinear part as large as the total, far state allowed up to 1/θ).

## Numbers (per period T = 16.4; continuum-rigorous far values via 645–646, ×1.3 on the discrete ones)
b_n ≈ 9 (block Krylov 8.95), ‖B⁻¹‖ ≈ 153 → 200 (12.2/T), Y₀ = 4e-5, Z₂ = 47.
‖X‖: measured 189 (11.5/T) for strip forcing; for forcing through the disc the slow pair can raise it. Scaling
by ‖A_near⁻¹‖/‖A_strip⁻¹‖ ≈ 148/67 gives ≲ 415 (25/T) as a pessimistic value. ×1.3 continuum: 15 / 33 per T.

| case | θ | b(θ) | Z₁(θ) | (1−Z₁)² | 2Y₀bZ₂/θ | margin |
|---|---|---|---|---|---|---|
| X = 15/T | 1 | 27.2 | 0.02+0.146+0.375 = 0.54 | 0.21 | 0.10 | 2.1× |
| X = 15/T | 0.5 | 19.7 | 0.02+0.146+0.19 = 0.36 | 0.41 | 0.15 | 2.8× |
| X = 33/T (pessimistic) | 0.5 | 28.7 | 0.02+0.146+0.41 = 0.58 | 0.18 | 0.22 | 0.8× ✗ |
| X = 33/T | 0.35 | 23.8 | 0.02+0.146+0.29 = 0.45 | 0.30 | 0.33 | 0.9× ✗ |
| X = 33/T | 0.25 | 20.5 | 0.02+0.146+0.21 = 0.37 | 0.40 | 0.42 | 0.95× ✗ |

(Z₁ near row 9·0.025 = 0.225 never binds here.)

## Reading
- With the measured cross term the NK condition closes at 2–3× with no joint b run, and with every far-field number
  continuum-rigorous (modulo the owed constants of 636/645/646).
- With the pessimistic slow-pair scaling of X it just fails (0.8–0.95×). That case rests on the worst-case Z₂/θ:
  the far-far bilinear constant on W-weighted long waves is certainly smaller than the global Z₂.
  So the deciding quantities are (i) ‖X‖ for disc forcing, i.e. the slow pair's outflow, and (ii) Z₂'s far-far part.
- (i) is cheap to bound by mathematics, not a Krylov run: X restricted to the slow pair is rank 2,
  X·P_slow = B⁻¹D·(outflow of the two slow eigenvectors)·(1−μ)⁻¹. The eigenvectors are already stored
  (/tmp/defl2_Y.npy, psipow iterates): one far-box solve each.
- (ii) Z₂ far-far: the far perturbation is a long wave with ‖u‖_∞ controlled by Biot–Savart on W-weighted ω
  (bsfar.py-type kernel bound ≈ 1e-2 per unit at distance, local part via Lemma O dissipation). Expect Z₂,ff ≪ Z₂,
  which lifts the 1/θ penalty and closes the pessimistic row too.
