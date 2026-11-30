# 646 — Lifting transit-time domination to the W-weighted L² operator norm; k=1 continuum ≈ 215

636 gives a pointwise modulus domination |G_δ| ≤ (1−d)⁻¹·1.023·|E_free| (+ absolute window tails). Turning that
into an operator bound in the certificate's norm (W-weighted L², ‖Wω‖_{L²}) is a Schur test on the MODULUS
kernel W(x)|E_k(x−x')|/W(x'). schurW.py, E_k = (2πν)⁻¹e^{λx}K₀(μ_k r), grid 0.5×0.125 on [−60,4000]×[−80,80]:

| k | ‖E_k‖_{L¹} | column sums (sources at (100,0),(100,5),(1000,0),(1000,20),(300,−40)) | row sums | Schur √(sup col · sup row) |
|---|---|---|---|---|
| 1 | 170.2 | 271, 262, 184, 182, 183 | 133, 121, 190, 186, 155 | **≈ 227** |
| 2 | 42.5 | 51, 50, 43, 43, 43 | 53, 49, 44, 43, 43 | ≈ 53 |

The column sum is worst for sources near x' = 100: W grows like √x along the wake, so mass carried downstream is
weighted up by √(x/x'). Sharper Schur test functions (h = W^{-α}) could trim this; not tried yet.

**Consequence.** In W-L², ‖A_tr⁻¹‖ ≤ 1.040·1.023·227 ≈ 242 (not 181 — that used the unweighted L¹ of 621).
The modulus route loses against the true free norm (174 measured on the grid) because it discards the
k≥1 interference cancellation. This bound only enters the TRANSFER constants of 645, not the main term:

| | 645 (with 181) | redone with 242 |
|---|---|---|
| ‖ν∂_y²A⁻¹‖ | 4.3 | 5.14 |
| D_y | 38.5h_y² | 55h_y² (13.8 at 0.5, 31 at 0.75) |
| D_x low-ξ piece | 5.5h_x² | 9.8h_x² (+0.8h_x) |
| total k=1, dx=2/dy=0.5 | 196 | 158.4 + 41 + 13.8 + 2 ≈ **215** |
| total k=1, dx=1.5/dy=0.75 | 197 | 158.2 + 23 + 31 + 2 ≈ **214** |

Per period ≈ 13.1 → b ≈ 13–16 against ~25: margin ≈ 1.6–1.9×. Still closes.

## New gap found
645's D_x argument fibres in x-Fourier modes, which needs translation invariance in x. The W weight depends on x
(scale x itself), so in W-L² the fibring picks up a commutator [W, ∂ₓ]/W ~ 1/(2x) ≤ 5e-3 at x ≥ 100.
Through the low-ξ resolvent factor this costs ≲ 242·5e-3·(local) — needs an explicit write-out, expected O(1).

## Owed on item 6 (updated)
(i) ∂ₓδ and W-weight commutators in the fibring (both ~1/x, expected O(1) total);
(ii) W-weight commutators in the y energy identities (Lemma O type);
(iii) production transfer "~2" as a bound;
(iv) 636 constants (frozen variance 0.02, window tail e^{−K²/2}) at x ≥ 100 instead of ≥ 2600: δ up to 0.17
     there, so use (1−0.17)⁻¹ = 1.20 locally — but only for the transfer constants, the main 158 term is certified;
(v) sharper Schur weight (optional).

## Addendum: power-weight Schur test functions (schurA.py, 9 sample points incl. (150,0), (2000,0))
| h = W^α | max col | max row | Schur |
|---|---|---|---|
| α=0 | 272 | 207 | 237 |
| −0.25 | 241 | 229 | 235 |
| −0.5 | 214 | 258 | 235 |
| −1 | 171 | 350 | 245 |
More sample points raise the α=0 value from 227 to 237. Power weights only trade column against row: the floor is
≈235. The modulus loss (235 vs 174 true) is intrinsic to dropping the k≥1 interference, not a test-function
artefact. Use 240 in the transfer constants; totals of the main table move by < 1.
