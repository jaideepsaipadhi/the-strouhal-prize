# 473 — Hunting the gal–W overlap gap

## What the gap is

Pair: loop round 6, /tmp/Lg6 (gal) + /tmp/Lw6 (W, EM = 8, NE = 40, ND = NDL = 20). Vorticity in the overlap:

| x | k = 0 | k = 1 | k = 2 |
|---|---|---|---|
| 65 | 1.55e-3 | 1.06e-3 | 7e-3 |
| 95 | 0.88e-3 | 1.12e-3 | 2e-2 |

Relative max errors. In absolute terms this is 3–9e-5 in every k (ovprof.py).

## Hypotheses killed

1. **Angular truncation of gal (M = 128).** The lift carries 0.03 and the gal part only about 7e-4. The spectrum of the difference peaks at equivalent m ≈ 29 (k = 1) and m ≈ 86 (k = 0), with only 8–10% of |d|² above m = 128. KILLED.
2. **Linear interpolation of the street phase Φ₁ in the overlap evaluation.** Barycentric Φ₁ changes nothing (2.5e-5 → 2.5e-5). KILLED.
3. **W η-resolution.** NE = 32 vs 40 at EM = 8 gives an identical profile. KILLED.

## What it is: W's street solution depends on its lateral extent at the 1% level

Same gal orbit and data. W's k = 1 field at x = 85, compared with gal:

| EM | center \|d\|, k = 1 | outer \|d\| (η = 7) |
|---|---|---|
| 8 (loop) | 2.5e-5 | 1.4e-5 |
| 9.5 | 2.5e-4 | 1.2e-5 |
| 11 | 3.9e-4 | 1.4e-5 |

Street vorticity at the center is about 0.03, so the jump from EM = 8 to 11 is about 1.3% of the street amplitude. k = 0 is insensitive: 2–4e-5 for every EM. The EM = 12 / NE = 60 attempt hit the 7.6 GB memory cap (OOM).

**Reading.** The 1e-3 loop-pair agreement is a fixed-point artefact. gal's r = 100 data come from W(EM = 8), and W's lateral data come from gal, so the pair agrees with itself. Meanwhile W(EM) moves by **≈ 1% in the k = 1 street at x ≈ 65–95** as the lateral boundary moves. The real error of the composite in the downstream street is therefore of order 1e-2, not 1e-3. The overlap metric was hiding it.

## Remaining checks (each W solve is about 20 min)

- **EM = 9.5 at NE = 34** (same η spacing as EM 8 / NE 28.6), to rule out resolution in the EM test.
- **Re-run the coupled loop at EM = 11**, to see whether the *fixed point* moves by about 1% in the street. That is the decisive test.

## Fix candidates

- **Exact lateral condition for the street harmonics.** Outside the vortical strip, ψ_k is harmonic, and with the phase factoring ψ_k ∝ e^{ikΦ(x)} it decays like e^{−k|Φ'||y|}. Impose the Robin condition ∂_y ψ_k = ∓k|Φ'|ψ_k at η = ±EM in place of Neumann data taken from gal. This decouples W's lateral boundary from gal and is exact up to the O(ω) tail.
- Or take EM ≥ 11 with memory-lean W: drop ND to 16 and sparse-factor the street block.

## Consequence for the certificate

Y is currently dominated by this W street uncertainty, about 1e-2 relative downstream. With the certificate's b ≈ 33 × (Floquet part), NK cannot close until W's lateral condition is fixed. This is an orbit-side item and the top priority there.
