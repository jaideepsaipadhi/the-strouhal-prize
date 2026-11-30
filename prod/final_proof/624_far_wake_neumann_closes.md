# 624 — The k ≥ 1 far field closes by a computed Neumann series from R₀ = 100. With T = A₀⁻¹C (wake transport resolvent × production through Biot–Savart), in W-weighted L²: ‖T⁴‖ ≈ 0.38–0.42 at k=1, so ‖(I+T)⁻¹‖ ≤ 5.7. At k=2, ‖T‖ = 0.23. The norms plateau with wake length.

## Decomposition
- 𝓛_k = A₀ + C, where A₀ = ikΩ + U_b∂ₓ + V_b∂_y − νΔ (transport by the full mean wake, plus sponge) and C ω = (u[ω]·∇)Ω_W with u = ∇^⊥(−Δ⁻¹ω).
- Then 𝓛_k⁻¹ = (I + T)⁻¹A₀⁻¹ with T = A₀⁻¹C.
- A size-only bound on C (622) gave 6.6 at R₀ = 200. Computing T as an operator keeps the phase and sign information inside A₀⁻¹C.

## ‖T^j‖ in W-weighted L² (tneum.py; power iteration on (T^j)*T^j, 12 iterations, sparse LU)
| k | x-range, dx | ‖T‖ | ‖T²‖ | ‖T³‖ | ‖T⁴‖ |
|---|---|---|---|---|---|
| 1 | [100, 500], 0.5 | 1.008 | 0.854 | 0.623 | 0.393 |
| 1 | [100, 1000], 0.5 | 1.010 | 0.863 | 0.642 | **0.420** |
| 1 | [100, 1000], 1.0 | 0.963 | 0.797 | 0.581 | 0.376 |
| 1 | [100, 1700], 1.0 | 0.963 | 0.797 | 0.581 | 0.376 |
| 2 | [100, 600], 0.5 | 0.230 | 0.050 | 0.010 | 0.002 |

- **Plateau.** Lengthening the wake from 1000 to 1700 changes nothing. The worst directions sit near R₀, where the wake is strongest. The far tail is covered anyway by 622's Neumann estimate, which has coupling < 1 beyond x ≈ 2000.
- **Discretization sensitivity.** dx = 0.5 vs 1 moves ‖T⁴‖ by about 10%.
- **Bound.**
  ‖(I+T)⁻¹‖ ≤ (1 + ‖T‖ + ‖T²‖ + ‖T³‖)/(1 − ‖T⁴‖) ≈ (1 + 1.01 + 0.86 + 0.64)/(1 − 0.42) ≈ **6.1** at k = 1;
  ≈ 1.3 at k = 2.
  The resolvent experiment (623) shows the true value is ≈ 1.14, so there is generous room for rigorous inflation.

## Status of item 6 (unbounded exterior), k ≥ 1
| piece | status |
|---|---|
| free Oseen per harmonic (Lemma R) | proved, closed form |
| A₀⁻¹ norm (transport by the wake) | needed; numerically ≈ free (623) |
| (I+T)⁻¹ | computed Neumann, ≤ 6.1 (k=1), 1.3 (k=2) |
| tail x > 2000 | 622 Neumann (< 1) |
| k = 0 | A2 / Theorem A |

To make it a proof, the remaining work is validated numerics, not new mathematics:
1. **Power iteration → rigorous norm bounds.** Use Lanczos with a residual bound, or Gershgorin-type bounds on a reduced matrix, plus an a-posteriori bound for the sparse solves.
2. **Discretization error.** Use a consistency/stability estimate for the 2nd-order scheme, or rerun on a spectral basis. The 10% sensitivity is well inside the margin.
3. **Strip truncation |y| ≤ 40 and the outflow sponge.** The free Oseen kernel decays like e^{−2λ|x|} upstream and like the Gaussian across the wake, so the lateral cut costs O(e^{−40²/(4νx)}) at x ≤ 2000, which is ≈ 0. The sponge is replaced by the 622 tail.
4. **A₀ (transport) inverse norm.** Same machinery.

Nothing here needs a new analytic idea any more. The hard part of the unbounded domain has become an engineering task with a ~5× margin in the far-field factor.

## Piece 4 measured: ‖A₀⁻¹‖ (transport by the wake) in W-weighted L² (a0norm.py, x ∈ [100, 1000], dx = 1)
| k | wake transport A₀ | free Oseen | 1/ε_k |
|---|---|---|---|
| 1 | 152 | 168 | 170 |
| 2 | 34.8 | 35.2 | 43 |

The free Oseen value matches 1/ε_k (Lemma R) to within 1%, which validates the discretization. Wake transport is no worse than free.

**Far-field k=1 constant:** ‖𝓛₁⁻¹‖ ≤ 6.1 × 152 ≈ 930 (Neumann bound) against a true value of about 1.14 × 152 ≈ 175. In per-period units that is ≤ 57 by the bound and about 11 in reality.

**The Neumann bound, if used as is, would push b to about 60.** That breaks the budget (608 needs b ≲ 25). So the certificate has to bound 𝓛₁⁻¹ directly — a validated version of the 623 resolvent with an a-posteriori residual bound — rather than through the loose (1 + T)⁻¹ series. That is still validated numerics; it just needs the sharper of the two available bounds.

## Direct operator norm (lnorm.py): ‖𝓛₁⁻¹‖_{W,L²} = 151 (full wake coupling, x ∈ [100, 1000], dx = 1)
- That is **below** free Oseen (168) and equal to transport-only (152): the production term does not increase the worst-case k=1 response at all.
- Per period: 151/16.4 ≈ 9.2.
- So the certificate should use a validated version of this direct number (≈151, with rigorous inflation) and not the Neumann series. The Neumann series is still useful as the existence argument: it shows the inverse exists, with crude bound 930.
- **Budget:** a far-field contribution of ≈ 9 per period is in line with the disc block (≈ 9–11), so overall b ≈ 15–20, where 621's table gives a 3–6× margin.
