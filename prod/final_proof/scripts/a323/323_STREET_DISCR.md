# 323 — Street discretisation: why it converged only algebraically, and a spectrally convergent replacement on [R₀, X]

Inputs: 312 (`street312.py`, §3), 319 (`street319.py`, §1.2). PIECE 3 of 5. Pieces 1–2 handle the far tail beyond X.
Scripts are in `scripts/a323/`. They use numpy float, so **every number is IND**. The couplings are **MODEL**: the 312/319 envelope rows at the model inputs A₁ 0.2228, A₂ 1.445e-3, A₃ 3.05e-5, γ₁ 3.962e-3 (R₀ 300, NXI 80).
Setting: the linear street rows (Q off, k = 1, 2, 3), which is exactly the 312 §3 / 319 §1.2 diagnostic setting.

## 0. Verdict
| item | result |
|---|---|
| Cause of the plateau | **A boundary wave emitted by the R₀ source cut, not a singularity.** The left BS integral L_q = ∫₀^s e^{(q+iθ_k)(s′−s)}g contains the homogeneous piece −e^{−(q+iθ_k)s}Λ_q(0), where Λ_q is the slow particular solution. Summed over the ξ-quadrature, this gives **e^{−iθ_k s} × (an algebraic, ~1/s envelope) × Y(0)**. Its amplitude is set by the trace Y(0), not by Y(s), so it does **not** decay with the street. Its period is 2π/θ₁ = 13.8 |
| Size (k = 1) | The wave channel reaches \|v\| = 2.9e-3 (1.3 % of A₁). At s = 1000, v is about 1.4e-4 while Y is about 5e-3 |
| Why Chebyshev loses it | On the 312 map s = 300(1+t)/(1−t), the node spacing passes the half-period 6.9 at s ≈ 300 for n = 320, and earlier for smaller n. Beyond that point the oscillation is aliased. The error peak moves outward with n (s = 298 → 326 → 600 → 1649 for n = 32 → 320) and decays only as the 1/s envelope allows (~n^{-0.5…-1}). This matches the reported "error at k = 1, s ≈ 748". **No algebraic map on [0, ∞) can fix this.** Resolving the wave in a single channel would need node spacing < π/θ out to wherever the 1/s envelope drops below tolerance, i.e. thousands of nodes |
| Candidates ruled out | **s = 0 end:** the BS output is smooth there (as 319 found). 312's log singularity hypothesis is wrong. **BS aux-mesh quadrature:** the discrete operator agrees with the continuous one to 2–4e-8 at the nodes (`d4.py`), five orders below the plateau. That is an n-independent P1 O(h²) floor, which caps the old scheme at about 1e-8 regardless, and it is also removed in the new scheme. **n_η:** in the linear rows the BS block is mode-blind and the higher η-modes carry no data, so n_η plays no role. **319's inner source** made the residual about 10× worse. That fits this diagnosis: the source cut moves to R₀ − 280, and the emitted wave is driven by y_in(−280), which is larger |
| Fix (`street323.py`) | A two-channel representation **Y = u + e^{−iθ_k s} v** on [0, S], S = X − R₀. Details are in §2 |
| Result | **Spectral convergence.** For k = 1, the self-convergence error at X = 5000 is 4e-5 / 4e-7 / 6e-9 / 7e-12 / 1e-12 for n = 16 / 24 / 32 / 48 / 64. The old scheme reached 1.5e-3 at n = 320. The true continuous-operator residual drops from a plateau of 2e-3–2e-2 to 4e-10 |

## 1. Diagnosis runs
- `d1.py`/`d2.py`: the true residual of the old solutions. It does not converge in n and is O(1e-4) between nodes everywhere.
- `d3.py`/`d4.py`: P1 operator consistency. The gap is 1e-5·\|ℓ\| for the 312 mesh and 2–4e-8 in the residual units. It is n-independent and is not the plateau.
- `d5.py`: the old n = 256 solution. Its Chebyshev coefficients flatten at 1e-5–1e-4. Y/base shows a ≈ 1 % wiggle with a period of about 14.
- `d8.py`/`d12.py`: the new scheme's sensitivity to the map parameter a, the GL panel width, the series order M and the tail closure.
- The diagnosis was confirmed through the fix itself. Before the fix, the only remaining limiter in the new scheme (§2, ~1e-8) was **cutting the wave-channel sources at X**. A tail closure removes it (`tail=0` vs `tail=1` in `d8.py`).

## 2. The new discretisation (`street323.py`)
- **u (slow channel).** Its BS term is applied in **singularity-subtracted local form**:
  - S_u − ℓ = Σ_q w_q Qx_q Σ_{m=1}^{M} κ_{m,q} ∂^m(P_q f/x′), with κ_{m,q} = ½[c′^{−m−1} − (−1)^m c^{−m−1}], c = q + iθ and c′ = q − iθ.
  - The m = 0 term is exactly ℓ_k, so it cancels analytically.
  - The derivatives of P_q/x are taken analytically (Leibniz). This makes it an order-M ODE with exact coefficient functions.
  - u lives on an affine Chebyshev grid on [0, S]. The series converges geometrically (ratio ≈ γ_k/θ_k, νq/θ_k), and M = 8 and M = 12 give identical results.
  - Beyond X, u enters only as its smooth continuation. This is exact up to e^{−γS}.
- **v (wave channel).** It is driven by the exact emission term ½ W C Σ_q w_q Qx_q e^{−qs} Λ_q[u](0). Λ_q(0) is a derivative functional of u at s = 0.
  - Its kernel is **non-oscillatory** (e^{−q\|s−s′\|}). It is applied by **product integration**: GL16 panels on the Lagrange basis, with exact exponential propagation between panel ends. This replaces the P1 aux mesh.
  - v lives on an **exponential map** s = a((1+S/a)^{(1+t)/2} − 1) with a = 2, because v has 1/q layers at s = 0.
  - v needs no boundary condition: D − iθ is well conditioned, with σ_min ≈ 0.02.
- **Trace condition:** u(0) + v(0) = a_k.
- **Tail beyond X (interface to pieces 1–2).** R′_q(X) = τ_q v(X), using the leading-order wave shape. This closure is what turns the ~1e-8 floor into ~1e-12.

## 3. Tables (`run323.py` → `run323.json`, `run323.log`)
Metrics:
- **K2N** is the 312 Y_K-type residual: the n-solution on the 2n discretisation, propagated by the diagonal.
- **ERR** is sup\|Y_n − Y_ref\| on [0, 4700]. The reference is NEW n = 96.
- **TRUE** is the sup of the pointwise residual of the continuous operator on [0, 4700]. It is computed with GL16 panels (h = 4), an exact scan, and sources to 2e4.

**Before (312/319 scheme), k = 1**
| n | 32 | 64 | 128 | 256 | 320 |
|---|---|---|---|---|---|
| K2N | 4.3e-3 | 2.7e-3 | 2.0e-3 | 1.5e-3 | — |
| ERR (at s) | 6.7e-3 (298) | 3.2e-3 (326) | 2.0e-3 (600) | 1.5e-3 (598) | 1.5e-3 (1649) |
| TRUE | 6.6e-3 | 2.0e-3 | 5.7e-3 | 2.0e-2 | 6.7e-3 |

**After (street323), k = 1**
| n | 16 | 24 | 32 | 48 | 64 | 96 |
|---|---|---|---|---|---|---|
| TRUE (S = 2e4) | 1.4e-5 | 1.7e-5 | 2.9e-6 | 7.2e-8 | 1.7e-9 | 4.2e-10 |
| K2N (S = 2e4) | 7.5e-4 | 4.5e-4 | 4.9e-5 | 5.8e-7 | — | — |
| self-conv X = 2000 | 4.4e-7 | 5.5e-9 | 6.1e-10 | 2.6e-12 | 6.0e-13 | ref |
| self-conv X = 5000 | 4.1e-5 | 4.4e-7 | 5.5e-9 | 7.2e-12 | 1.1e-12 | ref |

**k = 2, 3**
| | n = 32 | 64 | 128 | 256 | 320 |
|---|---|---|---|---|---|
| old ERR, k = 2 (A₂ = 1.4e-3) | 2.8e-6 | 1.9e-7 | 2.9e-8 | 1.0e-8 | 8.2e-9 |
| old ERR, k = 3 (A₃ = 3e-5) | 1.8e-7 | 9.4e-8 | 4.5e-8 | 2.5e-8 | 2.2e-8 (**7e-4 relative**) |

| new self-conv, X = 5000 | n = 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|
| k = 2 | 7.7e-5 | 4.1e-6 | 6.9e-8 | 8.5e-12 | 1.8e-15 |
| k = 3 | 6.6e-6 | 1.7e-6 | 2.7e-7 | 1.8e-9 | 1.8e-12 |

- **Cost.** About 10 s per k at n = 64 on this box. The v product integration dominates.
- **Tail-closure model error.** \|Y_{X} − Y_{X=2e4}\| on [0, S − 300] is 7e-9 / 3e-9 for k = 1 (X = 2000 / 5000), 1.5e-11 for k = 2, and 2.9e-9 for k = 3, which is **1e-4 relative**.

## 4. Consequences and what is owed
1. **For pieces 1–2.** The far tail beyond X is **not** purely e^{−γ_k s}. It carries the algebraically decaying wave e^{−iθ_k s}v(s), with v ~ 1/s. Pieces 1–2 must supply R′_q(X) for the wave channel. Here this is done by a leading-order closure. They must also bound the wave's tail, which is not exponentially small. This is a real MODEL feature, not a numerical artefact. Its source is the R₀ cut, and any inner-domain BS data term (305 §1.3) emits its own wave from its own cut. The scheme absorbs such a wave as another Λ(0)-type forcing on v.
2. **Nonlinear rows (not done).** Q_k with y = u + e^{−iθ s}v produces cross terms u_j v_l e^{−iθ_l s} in harmonic k ≠ l. So the channel set per harmonic must be {1, e^{−iθ_l s}} (and θ_j + θ_l at second order). u·u keeps the slow 312 phases, which have a detuning of order 1e-3 and are resolvable. The cross terms are of size β·A₁·3e-3. Wiring them into Newton, and the Z₁/Y constants, is the next step. Whether the 312 Z₁^proj plateau (2.7–3.1) disappears has **not** been shown yet. It is expected, since Z₁^proj measured exactly this unresolved component.
3. Everything above is float, so IND.

## Run
```
cd scripts/a323
python3 run323.py              # ~12 min, 2 cores: before/after tables -> run323.json/.log
K=1 S=4700 NS=16,32,64 python3 street323.py   # solver only
```

## Referee (v74, 2026-10-01) — ACCEPTED_WITH_NOTES
- The two-channel split is sound, and the diagnosis matches 321/322. Minor fix: the period is 2π/|θ₁| = 14.31, not 13.8.
- **The "1e-12" is self-convergence (n vs n = 96 reference) at fixed X and fixed tail closure, not accuracy.** The relevant numbers are:
  - the TRUE continuous-operator residual: 4.2e-10 at n = 96 and 1.7e-9 at n = 64;
  - the tail-closure model error: 3–7e-9 for k = 1 and **1e-4 relative** for k = 3.
  So the honest k = 1 figure is ~5e-9, which still sits inside 324's 1.6e-6 sub-budget.
- The leading-order R′_q(X) = τ_q v(X) closure ignores 321's 𝔅_k matching constant and the wave's non-exponential tail beyond X. That is why it is consistent with 321 only at leading order, and its error is not bounded.
- Linear, k ≤ 3, QOFF only. The nonlinear channel set {1, e^{-iθ_l s}, e^{-i(θ_j+θ_l)s}} is not wired, so the Z₁^proj claim is untested.
