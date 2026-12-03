# 722 — W's residual on 48 ≤ x ≤ 200 counts against b directly; the resolution test is blocked by memory here

## Where W's residual enters (from 660–664)
- x ≥ 200: the slaved exterior. Its residual reaches the disc through the feedback ‖L‖_W ≈ 0.03 times the far inverse X ≲ 415, measured in the
  W-weighted norm (weight W ≈ √(1 + r) ≳ 14 on the axis). The weight makes the far residual count ~14–45× its unweighted size.
  **To be evaluated in that norm.**
- 48 ≤ x ≤ 200: the strip, **inside the closed model whose inverse is b itself.** W's vorticity residual there adds to Y like disc residual.
Scaling check: R2 carries B²Wv/x² with coefficient 1, so R2/x² is the physical mean-vorticity residual r_ω.
From 721 (area-L², unweighted): r_ω ≤ 1.1e-5 (64–83), ≤ 3.2e-5 (83–156), 3.5e-5 (156–215); a₁ ≤ 6.7e-6.
Their V′ size depends on the residual's scale. For wake-width structure (ℓ ~ 5–10), V′ ≈ L²·ℓ/π to ℓ²/π², i.e. comparable or larger.

## Budget (crude route, 717: Y < 6.6e-5)
disc 1.5e-5 + gluing 2.6e-5 + W strip ~3–5e-5 (V′ conversion pending) ≈ **7–9e-5: marginally over.**

## Resolution test (is r_ω discretization error?)
r_ω grows with x at fixed ND = 20 per domain, which suggests s-under-resolution. W at ND = 26 was OOM-killed (memcg 6.27 GB) at the fourth street
factorization (0.51 GB each, peak much higher) with KW = 6 and XK = 2000, then XK = 1057, then KW = 4. Not runnable on this machine without
a leaner street solve (factorize one harmonic at a time and keep only the solves, or iterative solves).

## Options
1. **Y₀ = ‖A F‖** (514) instead of b·‖F‖. That route was always expected to be far smaller (the actual Newton correction). It needs the dense
   machinery, which also delivers b, so it costs no new architecture.
2. A memory-lean W (one street harmonic factorized at a time), then ND = 26–30 to drive r_ω down.
3. Move the strip/exterior cut from x = 200 down (the strip part counts against b, the exterior part against the 0.03 feedback). That changes
   the certified constants of 660–664.
**Assessment: on the crude b·Y route, Y is at the edge (~1–1.4× over). With the proper ‖AF‖ route it is very likely fine.** That ties Y₀ to the
same dense computation as b.
