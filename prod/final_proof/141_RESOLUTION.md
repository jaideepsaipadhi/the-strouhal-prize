# 141 — Resolution vs the route-P defect target on the REAL Re=65 orbit (pipeline follow-up (a))

Question. Can a Newton-polishable size meet the route-P tail datum ‖(I−Q)F(x̄_G)‖ ≤ F_T^max, with F_T^max ≈ 3.4e-12 (93 §1, the 78 closure point) or 1e-12 (121: 1.7e-11 / 2.7e-12)? Candidate sizes: (a) S2 `16,14,160,16`, (b) `16,14,160,28`, (c) `doc80,270,28`. If none meets it, what is the minimal size and what does Newton on it cost in memory (gal_pc memory CLI)?

**Answer: no.** (a) and (b) miss the target by 8–11 orders of magnitude. The binding direction is radial (the far-ring street waves on the 16-element geometric mesh), then angular. (c) is the right class of size. It is borderline in M and needs a few more radial degrees on its last two elements. The minimal adequate size is about **doc80 (last two elements p+6), M ≈ 290, K = 28**. Its Newton preconditioner is **≈ 3.0 TB** (oseen, bm = 1) against the 71 GB cap. **So no size that meets the target can be Newton-polished on the pod.** The largest size that can be polished there (`16,14,160,28`) has a defect of about 1e-1.

## Scripts (all in `scripts/`)
| file | run | output |
|---|---|---|
| `res_embed.py spectra` | `OMP_NUM_THREADS=2 python3 scripts/res_embed.py spectra` (~1 min) | `res_spectra.json`: coefficient spectra of pol_k8/pol_k16 in k, m and bubble degree (per element) |
| `res_embed.py embed` | same, `embed` (~2–4 min per case, 2 cores) | `res_embed.log/.json`: a root is zero-padded into a larger (K, M) or exactly re-expressed at p = 14 (lstsq map, error 4e-15). The residual there is split into the old test span ("inside") and its complement ("OUTSIDE" = measured (I−Q)F). The run was stopped after the 4 cases used here; the json was transcribed from the log (noted inside the file). |
| `res_scaled.py` | same (~9 min) | `res_scaled.log/.json`: the same embeddings, rows scaled by ‖Δ_m φ_j‖_{L²(r dr)} (a dual-H² proxy, because raw pairings of degree-14 bubbles grow like p⁴/h⁴) |
| `res_model.py` | `python3 scripts/res_model.py` (~1 min) | `res_model.json`: the extrapolations below |

## 1. Measurements on the real orbit (16,10,48,·)
- **Root residual** (own index set): raw 9.0e-11, scaled 3.5e-12. This reproduces the "4.8e-11" of pol_k16 up to the phase row and the norm convention.
- **Time (measured twice):** OUTSIDE = 0.44 (K = 8 root → K = 16 test) and 7.6e-6 (K = 16 → 24). Scaled values: 5.6e-3 and 1.16e-7. **The ratio per harmonic is q = 0.254 raw / 0.260 scaled**, consistent with the |c|_k tail (7.9e-8 at k = 16, ratio 0.21–0.28). The tail sits in r ∈ [5.6, 24] and rises toward m = 48.
- **Angle:** M 48 → 72 gives OUTSIDE = 14 raw / 0.39 scaled, from the elements with r ≥ 5.6. |c|_m by region: at r < 3.2 it decays ×0.63 per m (1e-10 at m = 48). **At r > 56 it is flat (0.3–1.1) up to m = 48, with pile-up at m = 48.** The far wake is not resolved angularly at M = 48.
- **Radius:** p 10 → 14 gives OUTSIDE = 7.4 raw / 0.23 scaled, from el 8–15 (r > 10). The bubble coefficients in the far elements decay only ×2–3 per degree (4e-3 at the last bubble).
- **Consequence:** the pol_k16 "root" is converged to 5e-11 in its own space, but its truncation defect is O(0.1–1). All amplitudes below that come from r > 10 are therefore pre-asymptotic estimates (IND), not measurements.

## 2. Extrapolation (res_model.py)
| direction | model | result |
|---|---|---|
| time | geometric through the two measured points | K = 28: 5.5e-13 raw / 1.1e-14 scaled. **K_need(3.4e-12) = 27 raw / 24 scaled; K_need(1e-12) = 28 / 25.** This agrees with 93's model (K ≥ 23–28). |
| angle | Oseen-wake Gaussian c_m ∝ exp(−m²σ²/2), σ(100) = f·√(2νr)/r. Fitted f ≈ 1.6 (r ≈ 17) and 2.1 (r ≈ 40); f = 1 is the conservative case (the narrowest wake feature sets the tail). Amplitude = measured M = 48 defect. | M = 160: 2.5e-4 (f = 1) / 1.1e-6 (1.3) / 1.1e-9 (1.6) / 1.3e-14 (2). M = 270: 1.2e-10 / 2e-17 / 1e-25. **M_need(3.4e-12) = 291 / 224 / 182 / 146.** This is 93's 254–274 bracketed from above. |
| radius | Chebyshev tail of the street wave e^{2πikr/λ} on each element: a_k(r)·\|J_{p+1}(πkh/λ)\|, λ = 2πU_c/Ω = 12.5–14.2. a_k(r) is measured per element group on pol_k16 and calibrated to the measured p 10 → 14 defect (cal 1.5–1.8). | uniform_geometric(16): p = 14: 1e-1; p = 30: 3e-4 to 1e-3; p = 60: 5e-8 to 1e-8. **p_need ≈ 87–97 on every element.** doc80 as tabulated: **3e-10 to 2e-9**, dominated by k = 9 on the last elements [89.6, 100] with p = 18–19. **Adding 4–6 degrees there reaches 3.4e-12.** |

### Verdict per size (defect is the root-sum over directions, dominant term shown)
| size | time | angle | radius | total | meets 1e-12–3.4e-12? |
|---|---|---|---|---|---|
| (a) 16,14,160,16 | 7.6e-6 raw (measured) | 1e-14 to 2.5e-4 | **≈ 1e-1** | ~1e-1 | **NO** (×1e10–1e11) |
| (b) 16,14,160,28 | 5.5e-13 | 1e-14 to 2.5e-4 | **≈ 1e-1** | ~1e-1 | **NO** |
| (c) doc80,270,28 | 5.5e-13 | **1.2e-10 (f = 1)**, ≤ 2e-17 (f ≥ 1.3) | **3e-10 to 2e-9** (last 2 elements) | 3e-10 to 2e-9 | **NO as tabulated. YES with p_last + 6 and f ≥ 1.1 (or M ≈ 290).** |
| minimal: doc80, p(last two) + 6, M ≈ 290, K = 28 | 5.5e-13 | ≤ 1.5e-12 | ≤ 3.4e-12 | ≈ 3e-12 | yes (model) |

## 3. Newton memory (`python3 scripts/gal/gal_pc.py memory SIZE bm --mode … --cap 71`; Krylov = 8·x_len·(300+13+240) B)
| size | x_len | PC oseen bm=1 f64 | f32 | coupled bm=1 | Krylov | fits 71 GB? |
|---|---|---|---|---|---|---|
| 16,14,160,16 | 1.02e6 | 22 GB | — | 401 GB | 4.5 GB | yes (oseen) |
| 16,14,160,28 | 1.77e6 | 37 GB | 27 GB | 1.2 TB | 7.8 GB | yes (oseen) |
| 16,14,240,28 | ≈2.6e6 | 63 GB | 47 GB | — | ≈12 GB | f32 only |
| 16,14,300,28 | 3.31e6 | 85 GB | 65 GB | 2.7 TB | 15 GB | no |
| doc80,270,28 | 2.24e7 | 2.83 TB | — | 85 TB | 99 GB | no |
| doc80,290,27 | 2.32e7 | 2.95 TB | — | — | ≈103 GB | no |
| doc80,300,28 | 2.49e7 | 3.17 TB (bm = 0: 390 GB; f32: 345 GB) | — | 95 TB | 110 GB | no (even bm = 0 is ×5) |

The Krylov workspace alone exceeds the cap at every doc80 size.

## Status
| item | status | evidence |
|---|---|---|
| Can the S2 size (a) or (b) meet the defect target? | **CLOSED: NO** | measured radial 0.23 (scaled) at p 10 → 14 plus the model: ≈ 1e-1 at p = 14 on 16 elements (IND) |
| Time resolution K | **REDUCED: K = 28** (raw) / 25 (scaled), q = 0.254–0.260 measured twice | res_embed / res_scaled |
| doc80 M = 270, K = 28 | **REDUCED: borderline.** The last two elements (p = 18/19) are short by about 4–6 degrees. M = 270 is enough only if the wake-width factor is f ≥ 1.15; otherwise M ≈ 290 | res_model (IND) |
| Newton-polishable size meeting the target | **OPEN (negative): none.** Minimal adequate size ≈ 3 TB PC and ≥ 100 GB Krylov | gal_pc memory |
| Minimal missing input | a **solver that is not Newton-with-banded-LU at doc80**, e.g. two-level defect correction: Newton on 16,14,160,28 (47 GB), fine-size residual evaluations only (their cost at doc80,290,28 is not measured; API.md gives 12–20 ms per DNS step at doc80 M = 270), with the contraction factor of the defect correction measured. Alternatively a matrix-free PC under 71 GB at doc80. Also the norm: which scaling (raw pairing vs dual-H²) is the proof's Y_T norm. This moves K between 25 and 28. | — |

## Self-referee
1. **The spectra come from an unresolved root.** At r > 10 the M = 48 / p = 10 amplitudes are contaminated, as the pile-up at m = 48 shows. The radial and angular extrapolations use them as amplitudes. The time rate q was measured twice and is the most reliable number, but the rising out_m profile of the K-defect means q could grow once M is resolved. Treat K = 28 as a floor.
2. **The angular model is physical, not fitted to asymptotic data.** f = 1 (steady Oseen deficit width) is conservative for the tail only if no feature is narrower than the laminar wake. Vortex cores are wider, so this is believed to hold. The factor between f = 1 and f = 2 moves M_need from 291 to 146.
3. **Radial model.** A single travelling wave with wavelength λ/k and amplitude a_k(r) is used, with the Bessel tail as the Chebyshev coefficient. The calibration factor 1.5–1.8 against the measured p 10 → 14 defect is O(1), so the model is consistent there. The doc80 "short last elements" finding conflicts with 93 ("no element short"). 93 used a model orbit with ρ = 0.30, whereas here the real far-wake k-amplitudes are used. This is cheap to settle: raise p on [89.6, 100].
4. **Norm.** Both raw and dual-H² scaled numbers are reported, and neither is the certified Y_T norm. The a/b verdict (×1e10) is norm-independent. The (c) verdict is not.
5. **p-embedding "inside"** rose to 4.5e-6 raw at p = 14 because of the quadrature change (npts = 2·deg + 6). This is a variational-crime effect at the 1e-6–1e-8 level and does not affect the conclusions.
