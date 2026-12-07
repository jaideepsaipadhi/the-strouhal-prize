# 797 — Energy-dominant norm makes b worse, not better: b is ≳ 10² in every norm of the Gram family

Exact spectral complement (795), RANGEQ, balanced record weights, Y Gram = enstrophy + β·energy.
| β | forward ‖(I−M)⁻¹x‖ | adjoint ‖(I−M)⁻ᵀy‖ (unit y) | b lower bound |
|---|---|---|---|
| 0.1 | 2.4 → 604 (it 1, k=5) | 383 | ≥ 604 |
| 100 | 124.8 | ≈ 5.4e3 by k=10, still growing | ≳ 5e3 |

Mechanism, both ends of the family:
- vorticity-dominant norm: near-irrotational, energy-heavy inputs are cheap and grow ~17× per period (796);
- energy-dominant norm: vorticity-heavy, small-scale inputs are cheap and one period turns them into O(1) energy.
So b(β) has a minimum somewhere in between, but both ends are ≫ the budget's 29.8, and the β=0.1 value already ≥ 600.

Conclusion: with Y₀ ≈ 4e-5 (truncation-limited, 720–724) and Z₂ ≈ 118, the NK inequality on the one-period map
fails by ≥ 20× in this norm family. Closing requires Y₀·Z₂ down by that factor in the same norm — i.e. a finer
strip/far-field discretisation (Y₀) — or a formulation whose linear operator is less non-normal than the
one-period map (multiple shooting over sub-periods, where per-segment growth is ~17^{1/N}, with b of the
block-bidiagonal system measured explicitly).
