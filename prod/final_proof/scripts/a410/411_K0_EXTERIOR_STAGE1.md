# 411 — k = 0 far-wake exterior, stage 1: can a marching boundary-layer model serve as the exterior? (No, not alone)

Status: 2026-11-18. Diagnostics on the R = 180 Re 50 orbit (16,10,48,10). Scripts: a410/wake_profile.py, a410/bl.py.

1. **Mean deficit profiles** f = √x(1 − ū_x)(η), η = y/√(νx): f(0) = 1.488, 1.506, 1.490, 1.463, 1.443 at x = 100, 120, 140, 160, 170. ∫f dη = 7.60 → 7.17.
   (Linear Oseen: f → A·G, A = D/√(4πν) ≈ 2.02, ∫ = A√(4π) ≈ 7.17.) The profile is flatter than the Oseen Gaussian (f(0) ≈ 1.46 against 2.02).
2. **Marching from the orbit's own profile at x = 100:**
   | x | nonlinear BL: max diff/max f | linear Oseen | orbit f(0) | model f(0) |
   |---|---|---|---|---|
   | 120 | 6.3 % | 6.1 % | 1.506 | 1.559 |
   | 140 | 11.7 % | 11.4 % | 1.490 | 1.615 |
   | 160 | 15.9 % | 15.5 % | 1.463 | 1.660 |
   Mean-deficit nonlinearity is a minor effect (BL ≈ Oseen). The models drift toward the Oseen Gaussian; the orbit does not.
3. **Street Reynolds stress is not negligible at x ≈ 100:** max|∂_y⟨u′v′⟩| / max|ν∂_yyū| = 0.24 (x = 100), 0.14 (x = 120). The k ≠ 0 street feeds the mean wake there.
   (Part of the model–orbit gap is also the orbit's own outer-boundary influence, 409, and its M = 48 resolution, 408.)

**Conclusion for the build.** A k = 0-only marching model is not an adequate exterior at R₀ = 100. Even the nonlinear BL misses ≈ 6 % within 20 units. The exterior needs (a) the
street's Reynolds stress, i.e. k = 0 ↔ k ≠ 0 coupling, (b) elliptic corrections (ν∂_xx, pressure; relative O(ν/x)·…), and (c) accuracy that can reach the proof's ~1e-8. A marching model
cannot deliver (c). **So the exterior must be a numerical solve of the full time-periodic problem in wake-adapted coordinates** (Hermite/similarity in η, log x, Fourier in t), coupled to
the polar interior at r = R₀. That is the same build as 408 option 2. It now serves three purposes: domain = R₀ (409/410), the angular-resolution problem (408), and EXT-XBAR.
Scope: a new exterior spectral discretisation, interface rows, a coupled Newton/preconditioner, and a residual estimator. Multi-session engineering.
