# Route B for D3 at k = 0 — interior certificate + analytic exterior (Sept 25)

## 1. The finding that reframes D3 at k = 0

All earlier shell tests let the DATA support grow with the domain: data columns ran over every interior node up to R_s. The measured ‖D‖ was therefore the response to data sitting next to the cut, which is O(1) by construction. That is not an operator failure.

With FIXED data support (`d3q13.py`; uniform shell, log-weighted outputs, Nt = 48), the truncation converges:

| data support | 27→53 | 53→103 | 103→200 | bound b_s |
|---|---|---|---|---|
| r ≤ 10 | 3.66 (η 0.17) | 3.36 (0.15) | 2.74 (0.11) | 21.8 → 24.7 |
| r ≤ 25 | 6.01 (0.23) | 5.03 (0.18) | 3.87 (0.13) | 25.8 → 29.3 |

- ‖D‖ decays by a factor of about 0.8 per doubling.
- The geometric tail beyond R = 200 is ≲ 0.8/(1 − 0.8) × ‖D‖ ≈ 11–13, i.e. η_total ≈ 0.45–0.5 < 1.
- **The k = 0 truncated operator converges for compactly supported data.**

## 2. Why data support is the real question

In the Newton–Kantorovich ladder, the k = 0 block is fed only by the Reynolds stress Σ_k (v_k·∇)v_{−k} of the k ≥ 1 harmonics (plus the residual). Harmonic k decays at rate c_k = ν k² Ω² + O(ν²) along the wake (Lemma 2 kernel; exponential off the wake). So the k = 0 data decay like e^{−2 c₁ r}:

- 1/c₁ = 1/(ν Ω²) ≈ 182 radii;
- the Reynolds-stress length 1/(2c₁) ≈ 91 radii.

(`d3q14.py` with data weight e^{−r/91} gives η = 0.90 / 0.72 / 0.52 per shell: decreasing, but the bound grows 600 → 4400 because the data are not yet small at R ≤ 200.)

## 3. Route B, concretely

Split at R₀ (e.g. R₀ = 100). Write the k = 0 data g = g_in + g_out, with g_in = g·1_{r<R₀}.

1. **Interior (certified).** The response to g_in is certified by the truncated operator at R and R' > R, with the geometric-tail bound from §1. Measured η ≈ 0.1–0.2 per shell for fixed support; it needs one extra run at R₀ = 100 support (same script, `RD=100`).
2. **Exterior data g_out (analytic).** For r > R₀, v_k (k ≥ 1) is asymptotically the Oseen k-mode, ω_k ≈ a_k e^{x/2ν} K_m(μ_k r)·(angular). So g_out is explicit up to a certified remainder, and its response is given by the steady Oseen volume potential, with kernel K₀ (Lamb/Oseen scalar kernel for vorticity, Biot–Savart for velocity). What must be bounded is its influence on r < R₀:
   - through advection: exponentially small upstream, since g_out lies downstream or lateral;
   - through the elliptic (Biot–Savart) coupling: ≲ ∫_{r>R₀} |g_out| · dist⁻² (dipole structure, since curl data have zero net streak strength).

   With |g_out| ≲ A² e^{−2c₁ r} r^{−1} in the wake strip of width √(νr), this is ≲ A² e^{−2c₁ R₀} R₀^{−1}: a one-dimensional quadrature.
3. **Closure.** The Neumann/NK constant for the k = 0 block becomes b_in(R₀)/(1 − η_in) + (explicit exterior term). The exterior term needs only the certified amplitudes A_k of the k ≥ 1 harmonics at r = R₀ (already outputs of the ladder certificate) and the kernel integrals.

## 4. What remains (all explicit, no new mechanism)

- (i) The interior run with data support R₀ = 100: one run, same script.
- (ii) The exterior quadrature: the Oseen kernel integrals of item 2, with rigorous tail bounds (Bessel asymptotics).
- (iii) The ladder must output A_k(R₀) = sup_{r=R₀} |ω_k|. The existing C3 plan provides it.

B1 (Lemma V) then uses the same exterior Oseen representation of the base flow beyond R₀ to check V1/V2. D5 closes with D3.
