# 857 — Can the near/far cut move in to R ≈ 16? The outside-wake perturbation, measured on the R = 48 orbit

The perturbation velocity u′ = u − U∞ comes from the production orbit (R48M176d). The wake sector is |θ| < asin(3/r) + 0.15.

| r | mean u′ outside wake | in wake | k = 1 outside | k = 1 in wake | mean ω outside |
|---|---|---|---|---|---|
| 8 | 8.3e-2 | 0.88 | 2.1e-2 | 9.6e-2 | 3.4e-3 |
| 12 | 4.8e-2 | 0.65 | 2.7e-2 | 0.12 | 1.5e-3 |
| 16 | 2.9e-2 | 0.49 | 2.9e-2 | 0.13 | 9.2e-4 |
| 24 | 1.6e-2 | 0.33 | 2.5e-2 | 0.12 | 2.6e-4 |
| 32 | 1.1e-2 | 0.26 | 2.0e-2 | 0.11 | 1.3e-4 |
| 47 | 7.0e-3 | 0.20 | 9.5e-3 | 9.5e-2 | 1.2e-5 |

Outside the wake, the closure linearises about the uniform stream (uniform-Oseen DtN). The term it drops is quadratic in u′.
- Outside-wake |u′| total: about 1.2e-2 at r = 47 and about 4.1e-2 at r = 16. The neglected quadratic term grows by **(4.1/1.2)² ≈ 12×**.
- Mean outside-wake vorticity grows **77×** (1.2e-5 → 9.2e-4). That is the part of the "irrotational exterior" assumption that the DtN rows also rely on.
- Inside the wake, the W solver is nonlinear (mean Newton plus street), so moving the cut does not add model error there.

Reference scale (840): at R = 48 the DtN approximation moves Ω by about 3e-4. Scaling by 12–77× gives **about 4e-3 to 2e-2 in Ω at R = 16**. That is not a perturbation that a Y ≈ 4e-5 budget can absorb. Moving the cut inward is only viable if the outside-wake exterior is *also* treated nonlinearly, for example by the hybrid annulus (a374–378), which is again a large build at r = 16–48.

## Verdict
Moving the cut does not crush the computation. It moves the same far-wake difficulty out of the PC and into the model error. The obstruction is physical: at Re = 50 the near field has to reach r ≈ 48 to make the outside-wake linearisation good to about 1e-4, and over r = 16–48 the wake is thin in angle, which a polar Fourier basis can only represent with |m| up to about 40–80.

The options are therefore:
1. a big-memory machine running the existing PC at bm ≈ 40 (853);
2. a wake-aligned discretisation of the near field over r = 16–48 (the polar basis is the wrong basis there);
3. the hybrid annulus (a374–378), which already discretises r = 16–48 with a wake-aware solver, reattached as the outer part of the space-time F. The gal disc then stays at R ≈ 16 with a small M, and the PC fits. This is the only on-box option that is not a new discretisation. Its cost is reconnecting a374–378 to the space-time Γ framework (846–847).
