# 331: core-band fit of the k0 trace + analytic tail (answers the pod result on 330)

Pod (330): the full-window weighted residual is a tail-noise artefact: ETA 8/10/12 give x_v 6.41/−263/−107, rel_w 0.50/4.17/25.3, rel_unw 0.08/1.14/0.26, and Hermite modes 4..12 make rel_w worse.

## Changes (`a327/`)
- `trace327_k0.py --etac 5,6,7`. For each η_c it does a least-squares fit in L²(e^{η²/8}) on |η| ≤ η_c only. The unknowns are (A, ξ, a_n for even n = 4..NMAX). It reports x_v (with modes and family-only), the band residual rel_band (weighted and unweighted), and the tail. The output goes to `k0.band[η_c]`, with `k0.band_default` = the middle η_c.
- Tail |η| > η_c: ‖r‖_{w,tail} ≤ ‖f‖_{w,tail} + ‖model‖_{w,tail}.
  - The f-part is an **arb** bound under hypothesis (TL): |f_e| ≤ K·A·e^{−λη²}. This gives ‖f‖²_{w,tail}/‖AG‖²_w ≤ K²√(π/c)·erfc(η_c√c)/√(8π/3), with c = 2λ − 1/8.
  - The default (K, λ) = (2.0341e4, 0.2) is **Lemma T** (197 §3, β = 13, rate βν/2 = 0.2; constant B = e^{0.2η_b²}C_mv·Mf at η_b 5.58, 199 §5 / 228). Env `TL_K` and `TL_LAM` override it.
  - The model tail is closed-form and integrated in float.
- `ext327.py` uses `k0.band[η_c]` when it is present (`--band ETAC`, `--no-band`): x_v and modes come from the band fit, and the share that is NOT carried = rel_band + rel_tail. It prints a `331 |` line, and the 0.05 warning applies to that total.

## Local test (synthetic: x_v 6.41, a₄ 0.03, a₆ −0.01, noise 0.5·A·e^{−η²/8} only for |η| > 8)
| η_c | x_v (band + modes) | rel_band_w | tail f-part (Lemma T) | model tail |
|---|---|---|---|---|
| 5 | 6.41 | 0.0000 | 317.6 | 5.7e-3 |
| 6 | 6.41 | 0.0000 | 64.45 | 3.7e-4 |
| 7 | 6.41 | 0.0000 | 10.04 | 2.1e-4 |

- The band fit is stable across η_c and recovers a₄ and a₆ exactly.
- Full-window ETA 8/10/12 drifts (rel_trunc 2e-4/4e-3/9e-3) because of the tail noise.
- ext327 picks up the band data. Its rows could not be run locally because the only local trace (`trace242_pol_k16`, R0 100) trips the pre-existing γ₁ ≤ 0 assert.

## Main finding: Lemma T's constant is far too large for this use
With K = 2.03e4, the rigorous tail share is 64 at η_c = 6. The tail share drops to ≤ 0.02 only at η_c ≳ 10.3 (1.2 at 8, 0.11 at 9, 7.6e-3 at 10), and that is exactly the noisy region. For the share to be ≤ 0.02 we need K ≤ 1.28 / 6.3 / 40.5 at η_c = 5 / 6 / 7.

Caveats:
- Lemma T is a **k1** statement (R₀ 200, D 1.3635), and its constant B multiplies the first level, not A. Using it for the k0 mean deficit at R₀ 300 is **not established**.
- **OPEN:** we need a k0 Gaussian-tail lemma with an O(1) constant. One candidate is the heat-kernel sup-bound of the mean deficit, with K ~ sup|f|/A·e^{λη_c²} on the boundary data. Until it exists, the band route closes only if TL_K ≲ 6 is justified.
