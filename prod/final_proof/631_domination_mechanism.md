# 631 — Wake Domination: positivity (Feynman–Kac/Kato) domination is impossible, because all k ≥ 1 decay is interference. The correct mechanism is transit-time dispersion (Taylor dispersion in the wake shear). That gives a well-posed probabilistic route.

## Why modulus domination fails
In envelope variables, L_free = −νΔ + c∂ₓ + νκ² with complex drift c = 1 − 2iνκ. The heat kernel is
  |exp(−(x − ct)²/4νt)| = exp(−[(x − t)² − (2νκt)²]/4νt) = (real Gaussian)·e^{+νκ²t},
which cancels e^{−νκ²t} exactly. So |kernel| is the undamped real drift-diffusion kernel, whose ∫dt diverges (Oseen's zero mode). **Every k ≥ 1 decay is phase interference.** Any argument that bounds a kernel by its modulus discards it, and so do the size-only Neumann and energy arguments (629).

## The mechanism, stated correctly
In the original variables, G_k(x, y) = ∫₀^∞ e^{−ikΩt} p_t(x, y) dt with p_t ≥ 0 the transition density of the diffusion dX = U_b(X)dt + √(2ν)dB. For a fixed source and target this is (an unnormalized) characteristic function, at frequency kΩ, of the transit time T. For free flow, Var T ≈ 2νx/U³, so |φ| ≈ e^{−(kΩ)²νx/U³} = e^{−ε_k x}, which is exactly Lemma R's decay.

With the wake, paths near the centreline are slower: U_b = 1 − dG. **Shear disperses transit times (Taylor dispersion), so |φ| gets smaller.** This explains all the measurements: 623's downstream ratios < 1, 626's certified constants below free Oseen, and 630's approach to the free value only far downstream where d → 0.

## The lemma to prove (well-posed, probabilistic)
**Transit-time domination.** For the diffusion with drift (1 − dG(y/b(x)), V_b) and the free diffusion, coupled through the same Brownian path,
  |E[e^{−ikΩT} 1_{X_T ∈ dz}]| ≤ (1 + δ)·|E[e^{−ikΩT₀} 1_{X⁰_{T₀} ∈ dz}]|  (in W-weighted operator norm).
If the extra delay ΔT = T − T₀ were independent of T₀, this would follow from |φ_{T₀+ΔT}| = |φ_{T₀}||φ_{ΔT}|. Under the coupling it is not independent: ΔT ≈ ∫ dG(Y_s/b)ds depends on the lateral path, and so does the endpoint.

Possible approaches:
1. **Condition on the lateral path Y.** T₀ given Y is the free streamwise passage time, an inverse-Gaussian law independent of Y. The wake delay is a functional of Y plus a streamwise correction of order d². So |E[e^{−ikΩT}|Y]| ≈ |φ_{T₀}|·1 + O(d²kΩ·…). Domination holds up to O(d²) terms, which are summable in x since d² ∝ 1/x… a log again, so it needs care.
2. Bound the error by the certified strip: use domination only beyond X = 2600, where d ≤ 0.039 and d² ≤ 1.5e-3.

## Status
The k ≥ 1 tail is now one probability lemma with a clear mechanism, plus quantitative inputs (d(x), b(x), ε_k) that are already in hand. Everything up to x = 2600 is certified (628/629).
