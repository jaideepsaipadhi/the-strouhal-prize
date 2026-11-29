# 605 — The orbit's mean wake is in the similarity regime by r≈30–46 (b² grows at exactly 4ν). Re_w measured ≈ 16. The momentum deficit is still relaxing because of the street's Reynolds stress. Also: the gal orbit is already a space-time Galerkin solution with residual 1.9e-6.

## Already in hand: a space-time solution
/tmp/R48M176_seed.npz is the gal orbit:
- size 6,10,176,10, so **K = 10 time harmonics, M = 176**;
- converged Newton residual hist 1.0e-4 → 1.0e-5 → **1.9e-6**;
- Ω = 0.38316, T = 16.398.

So the space-time zero-finding problem that 602 called for already exists (gal_core). In that formulation **Y ≈ 2e-6**, not the 1–2% defect of the period-map/coupled-stepper model. The certificate should be built on gal's F directly. The stepper-based Ψ work (590–601) was diagnostic.

## Mean wake (k=0 block of c_), centreline profiles of u_x across |θ| ≤ 0.6
U_edge is the departure of the edge velocity from U∞; it is about 0.03 at r=48.

| r | u_d | b | u_d·b·√π | u_d·√r |
|---|---|---|---|---|
| 10 | 0.760 | 1.76 | 2.37 | 2.41 |
| 18 | 0.423 | 2.21 | 1.66 | 1.80 |
| 26 | 0.289 | 2.66 | 1.37 | 1.48 |
| 30 | 0.255 | 2.84 | 1.29 | 1.40 |
| 38 | 0.216 | 3.10 | 1.19 | 1.33 |
| 46 | 0.196 | 3.26 | 1.13 | 1.33 |

- **Width:** from r = 30 to 46, Δ(b²)/Δx = 0.160 = 4ν (ν = 0.04) **exactly**, which is laminar similarity growth. The virtual origin from b² = 4ν(x − x₀) is x₀ ≈ −20.
- **Deficit:** u_d·√x is flat (1.33) from r = 38 to 46, so the x^{−1/2} law holds. The mean momentum-deficit proxy u_d·b·√π is still falling (1.29 → 1.13) because momentum is being transferred out of the mean by the vortex street's Reynolds stress. This matches 604: the street persists to x ≈ 72 at k=1.
- **Measured** Re_w = u_d·b/ν = 0.196·3.26/0.04 ≈ **16**. The estimate in 603 was 20.

## Consequences
1. The similarity reference is valid for the **mean** beyond r ≈ 40. The mean residual against w_ss decays, but the drift in momentum flux makes the correction about 10–15% at r ≈ 30–46, not yet small. Its source is the k≠0 Reynolds stress, which decays together with the street.
2. So in the certificate the matching radius for the similarity reference is not R = 48 for everything. For k=0 it is R ≈ 48 with an explicit Reynolds-stress source term. For k=1 the street has to be resolved to x ≈ 72 (604), or carried by the WKB gain factor (about 1.2) together with a decaying-street ansatz.
3. With Re_w ≈ 16, the OS growth rate at the peak is ≈ 0.085 (interpolating 604), and the k=1 unstable reach is unchanged (it is set by α ≤ 1.3 and b(x)).

## Next
Re-base the certificate on gal's space-time F. Read off gal's boundary operator at R = 48 per (k, m): is it the Oseen DtN (604 says it should become the similarity-wake DtN)? Then quantify Z₁, the effect of the k=0, 1 wake mismatch, at R = 48.
