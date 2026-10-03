# 358: phase factor P and Ξ (354 Lemma P) from the orbit ring harmonics. Status: plumbing done, IND on the local analogues, R300 pod run pending.

Script: `a355p/phase358.py`. It reuses the trace232 prefix through exec, the same way trace242 does, and honours TRACE_R. For each radius it auto-selects the gal element and re-runs the prefix in a child process.

## Definitions
- Ring profile at radius r: f_k(η) = Σ_m ω_km(r)e^{imθ}, with the 242 arc and weight e^{βη²}.
- Amplitude: A_k = r√ν‖f_k‖_w.
- Phase: φ_k = arg⟨f_k(r), f_k(r_ref)⟩_w.
- Least-squares fits over the radii 265…285 give θ_k = φ_k′ and γ_k = −(ln A_k)′.
- (H4) removes phases of the form k·c(r). What survives is δ_k = θ_k − kθ₁, giving P_k = 1 + |δ_k|/|θ_k + iγ_k|. This is the β′-row relative to the α-row, since R_β ~ β′x̄ while α∂ₓx̄ ~ (θ_k + iγ_k)x̄.
- P = A-weighted mean of P_k. Ξ₀ = 2ΣA_k and Ξ = PΞ₀.
- P_mod keeps the full phase gradient, i.e. no Lemma P.
- **Not included:** the h^⊥ row. It needs joint346's Σ⁻¹C columns (354 §4.5).

## Local test (GAL_R=300 analogues, coarse 12-element, Re 65)
| orbit | K | P | P on adjacent-radius pairs | P_mod | Ξ₀ |
|---|---|---|---|---|---|
| sd/r300.npz | 2 | 1.033 | 1.019–1.095 | 1.97 | 196.8 |
| sd/r300k4.npz | 4 | 1.036 | 1.014–1.100 | 1.97 | 196.9 |

Per-mode behaviour:
- k = 1 carries ≈ 94 % of the weight and has δ = 0 by construction.
- k = 2…4 have P_k ≈ 1.5–3.5, but carry little weight.
- P·G ≈ 1.04, against the gate of 7.4, giving Z₁ ≈ 0.085–0.086.
- Caveats:
  - The analogue orbits have γ < 0: the amplitude still grows at r ≈ 280 on the coarse orbit. Also, |θ₁| = 0.137 is not the 0.44 of 321. The clean R300 orbit must be checked for both.
  - On the analogues, P is stable to within ±0.04 across the radius pairs.

## Analytic expectation (321 street asymptotics)
- A rigid street x̄_k ∝ e^{ikθs − γ_k s} gives θ_k = kθ₁ exactly, so δ_k = 0 and P = 1 at leading order.
- Dispersion between harmonics enters only through the weights A_k/A₁ ~ 10⁻¹ and below, so P − 1 ≲ Σ_{k≥2}(A_k/A₁)·|δ_k|/|kθ₁| ≲ 0.1.
- The perturbation's own β′ ≤ |g_k/x̄_k| enters as β′/|∂ ln x̄| ≈ β′/0.44. Reaching the gate P ≤ 7.4 would need β′ ≈ 2.8 per unit length, versus a forcing that is O(γ₁) small.
- **Expected P ≈ 1.0–1.1, against the ×7 room.**

## Pod
```
cd /workspace && tar xzf phase90.tgz && md5sum phase90.tgz   # 1c4f1da76851b5e34cba127d2ddbba8f
cd cyl/prod/final_proof/scripts && GAL_R=300 OMP_NUM_THREADS=1 python3 a355p/phase358.py /workspace/R300_orbit_23_14_128_8.npz 265,270,275,280,285 > a355p/phase358_R300.log 2>&1
```
- Output: `a355p/phase358_R300_orbit_23_14_128_8.json`.
- The package contains code only: phase358 plus trace232/kern232. It assumes gs_sup/gal are already on the pod.
- Run time is about 5 × the trace232 prefix, which is minutes at 23 elements.
- Options: ETA can be passed as argv[3] and BETA through the environment, to bracket the 254/320 sensitivity to the η-tail.
