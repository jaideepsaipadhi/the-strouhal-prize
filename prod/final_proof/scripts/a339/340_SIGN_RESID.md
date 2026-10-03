# 340 — Residual test of the k=2 closure sign (replaces 339's single-radius sign)

All numbers are IND (float). The street equation is MODEL.

## Why
Pod sign339 on the converged R300 orbit (23,14,128,8; element [234.1,300]):

| r | \|c10\| | arg ρ | sign |
|---|---|---|---|
| 250 | 2.69e-3 | +0.075π | −1 |
| 275 | 1.505e-3 | +0.804π | +1 |
| 300 | 3.119e-3 | −0.262π | +1 |

arg ρ drifts by about 0.7π in r, so the sign at a single radius is not an observable. The \|c10\| dip at 275 is also non-monotone, which is not what an e^{−γ₁x} decay looks like (see §2).

## 1. `a339/resid340.py`: residual test
- **Inputs.** C1 = c_{1,0}(x) and C2 = c_{2,1}(x) on the wake arc. Basis is 328's ψ_m(η/√2), with η = r sinθ/√(νr) and x ≈ r. Radii are dense, step DR = 0.5 on [240, R].
- **Model row.** This is the street329/328 k=2, m=1 row at n_η = 1, written for the full amplitude:
  D₂C2 := C2′ − λ₂C2 − C2/(4x) = −b·s·C1², with b ≥ 0 (β₁₁ < 0 in street312).
  - λ_k is the Oseen spatial root, using Ω from the orbit.
  - C2′ is taken by centred finite differences on the envelope C2·e^{−λ₂x}, so the fast carrier (Im λ₂ ≈ 0.96 per unit x) is never differenced.
- **Time convention.** The script uses λ or conj λ, whichever gives the smaller residual on the homogeneous k=1 row.
- **Outputs.**
  - Best b ≥ 0 and the relative residual for s = −2 (Galerkin) and s = +1 (325).
  - A free complex κ with its residual. The direction −κ/|κ| is the effective s: real negative means the Galerkin side.
  - A sliding 10-unit κ, which tests whether the coupling is x-independent, i.e. whether k=2 is slaved to k=1.
- **How to read it.**
  - If one real s has rel.res ≪ 1 and the sliding arg(−κ) is stable, that s is the answer.
  - If the free-κ rel.res is about 1, or arg(−κ) drifts across windows, k=2 is not slaved and neither real-s closure is physical at n_η = 1.

## 2. k=1 trace check (same script)
- **Table.** \|c10\| and phase/π at r = 240..R in steps of 5.
- **Smooth model.** A linear fit of log\|c10\| and of the unwrapped phase on [240, R−25].
- **Flag.** BOUNDARY-LAYER ARTEFACT is set if the last 25 units deviate by more than max(3σ_interior, 0.1) in log, or by more than 0.3 rad in phase.
- **Recommendation.** The script prints the largest r ≤ R−15 that is still on the smooth fit. The default expectation is 270–285, if the trace is clean.

## Plumbing (local /tmp/claude-0/sd/r300.npz, unconverged, \|c10\| ~1e-5)
- Run time is under 1 s.
- **Not a result: local orbit.** Neither λ convention fits k=1: the homogeneous residual is about 4.6. \|c10\| beats with a period of about 30, and the boundary flag is YES. The free-κ residual is 0.995, so the local orbit is not slaved, which is consistent with 339.

## Pod
```
cd /workspace && tar xzf sign79.tgz && cd cyl/prod/final_proof/scripts   # md5 360cb68c48660c7e7d34738f1bb1a757
GAL_R=300 OMP_NUM_THREADS=1 python3 a339/resid340.py $ORBIT_NPZ 240 300 8 0.5 | tee a339/resid340_R300.log
```
Status: the tooling is ready and the data verdict is pending the pod run. The 339 analytic result (−2, exact identity) is unchanged.
