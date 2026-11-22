# 476 — Stretched-η W: the downstream "EM sensitivity" was mostly η resolution; W's floor is about 1e-3

## Change

`EMAP = β` in w_s3.py. It sets η = EM·sinh(βt)/sinh(β), with De and the Clenshaw–Curtis weights mapped to match, and evaluation in the t variable (couple.py w_psi, the probe). The default is 0, which is the old linear map.

## Tests

All from the same gal (latfix Fg2) at NE = 40, comparing relative max|ΔW| with wcmpW.py.

| pair | x = 65 k=1 | 85 k=1 | 150 k=1 | 300 k=1 | k=0 (all x) |
|---|---|---|---|---|---|
| linear EM 8 vs linear EM 11 (475) | 5.5e-4 | 2.2e-3 | **3.9e-2** | **1.0e-1** | ≤ 1.4e-3 |
| linear EM 8 vs sinh EM 16 (β = 2.18, same centre spacing) | 9.8e-4 | 1.3e-3 | **2.3e-3** | 6.5e-3 | ≤ 5.9e-4 |
| sinh EM 16 vs sinh EM 22 (β = 2.89, coarse edges) | 2.3e-3 | 4.2e-3 | 1.1e-2 | 3.1e-2 | ≤ 3.0e-3 |

## Reading

- The large downstream differences in 475 came from the coarser centre spacing of linear EM 11 at NE 40. They were not lateral-data error.
- With the centre spacing held fixed, pushing the lateral edge from 8 to 16 changes the street by only about 1–2e-3 up to x = 150.
- Stretching too hard (EM 22) starves the |η| ≈ 5–10 band, and the differences grow again.

**So W's street accuracy floor is about 1e-3 relative**, set by η resolution under the NE ≤ 40 memory cap (7.6 GB). Independent of that, the gross error was the lateral-data bug fixed in 475.

## To go below 1e-3

W needs a memory-lean rewrite so that NE can be 56–80:
- per-harmonic street solves with an iterative Krylov method instead of a direct sparse LU of the full (ψ, a) block;
- or ND 20 → 14 if the s-resolution allows; to be checked.

This is pure engineering. Until it is done, Y in the downstream street is about 1e-3, while gal's own residual is 5e-8.

## Orbit after 475/476 (latfix Fg2)

Ω = 0.3831325, St = 0.1219549, C_D = 1.405101.
