# 742 — Refined orbit (h-refinement in the wake band and at the wall): disc Y at the vorticity-H⁻¹ level drops from 5.1e-5 to 2.0e-5; total Y ≈ 5.5e-5 < 6.6e-5

741 found the vorticity-H⁻¹ disc residual radial-dominated. The worst element was the wall element [1, 1.45] (η 2.2e-5), followed
by [1.45, 2.07] and the wake elements 24–39 (3–6e-6 each). Raising p is not possible here: the PC build OOMs at n = 692k (6.3 GB). The
refinement is therefore in h, with the factors file-backed (GAL_PC_MMAP; 3.1 GB of factors on disk).

## Orbit solves (gal_newton, GAL_BC_G = gAA4, Re 50, f32 block-tri Oseen PC, mmap)
| orbit | size | n | Newton |R| |
|---|---|---|---|
| R48M176d (round 4) | 6,10,176,10,G8:2:24:3 | 573 643 | 9.9e-7 |
| R48M176e | 6,10,176,10,**G8:2:40:3** (width 2 up to r = 40) | 662 587 | 5.0e-7 (2 its) |
| **R48M176f** | **9**,10,176,10,G8:2:40:3 (9 geometric elements on [1,8], first [1,1.28]) | 711 211 | 5.0e-7 (3 its) |
Ω = 0.3831587, St = 0.121963, Cd = 1.405208 throughout (changes ≤ 2e-7).

## Disc Y, vorticity-H⁻¹ level (yest48h, NG 16, NTH 1024)
| piece | d (741) | e | **f** |
|---|---|---|---|
| radial 509e (spectral constant) | 2.63e-5 | 2.35e-5 | **3.89e-6** |
| radial incl. interfaces | 2.75e-5 | 2.38e-5 | 4.24e-6 |
| m-tail | 1.20e-5 | 1.20e-5 | 1.20e-5 |
| k-tail, |m| ≥ 3 | 2.49e-6 | 2.52e-6 | 2.52e-6 |
| k-tail, |m| ≤ 2 (Green, ∇) | 8.3e-8 | 8.3e-8 | 8.3e-8 |
- Wake band (e): the worst element went from 6.2e-6 to 2.3e-7, and the band is now smooth (‖r_w‖ ≈ 3e-6 per element).
- Wall (f): [1, 1.28] gives 2.2e-6 (was 2.2e-5) and [1.28, 1.63] gives 5.4e-7.
- Largest remaining: wall 2.2e-6, then the outer elements [40, 42.7] at 1.0e-6 and [45.3, 48] at 2.8e-6 (the 3-wide elements kept for memory).

With 741's corrected Legendre-H¹ constant (×1.37): radial ≈ 5.8e-6. **Disc ≈ 5.8e-6 + 1.20e-5 + 2.5e-6 + 0.1e-6 ≈ 2.0e-5.** The m-tail
(angular truncation at M = 176) is now the dominant disc term.

## Total Y in the vorticity-L² norm
disc 2.0e-5 + gluing ≈ 1.8e-5 + strip 48–150 1.16e-5 + far ≲ 0.5e-5 ≈ **5.5e-5**. That is below 6.6e-5, the old-norm budget; the budget
still has to be recomputed in the new norm (dense run).
Caveat: the gluing and strip terms were measured with the round-4 orbit (d). The closure g₄ is unchanged and the orbit moved by
≲ 1e-6 at r = 48, so they should carry over, but they should be re-run on f for the record.
Next levers if needed: the m-tail (M = 176 → 200+, memory-bound), and the outer 3-wide elements (G8:2, which OOMs without mmap; now feasible).

## Re-run on the refined orbit f (caveat closed)
glue3.py with the orbit-f velocity and vorticity (OSIZE = 9,10,176,10,G8:2:40:3): the ∇-level transport residual is **1.593e-5** (1.590e-5
on d) and production is 1.18e-6, both unchanged to 3 digits. The strip residual (wvprime/whm1) depends only on W and not on the disc orbit,
so 1.16e-5 stands. **Total Y ≈ 5.5e-5 confirmed on orbit f.**
