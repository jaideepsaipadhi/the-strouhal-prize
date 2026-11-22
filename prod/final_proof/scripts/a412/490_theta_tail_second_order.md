# 490 — the θ product tail is a coupling term, and it enters at second order

## Setup
- S = integrator space: Chebyshev degree ≤ N_r in r, Fourier |m| ≤ M_θ (M_θ = 42 at NT = 128).
- Π_S = projection onto S.
- The certificate's slow space satisfies P ⊂ S. The rest of S, together with all of S^⊥, belongs to the fast part Q of 468/478.

Earlier (489) I treated the tail (I − Π_S)(U·∇w + u(w)·∇Ω) of the product as a defect, and concluded it had to be padded into the representation. It does not.

## Argument
The integrator advances P-columns with the Π_S-projected operator L_S = Π_S L Π_S. Split the true flow on S ⊕ S^⊥ with Duhamel:
- S → S^⊥ leakage: E_S := ‖(I − Π_S) L Π_S‖ is the measured product tail.
- S^⊥ → S feedback: E_S′ := ‖Π_S L (I − Π_S)‖.
- The S^⊥ block contracts: its diffusion rate is ν m²/r² ≥ ν M_θ²/15² = 0.31 at the outer edge (larger inside), plus the radial part. Both exceed the fast-part rate δ′ ≈ 0.1 that 478 already uses.

The S-block of the true flow over a shot of length τ is therefore

  Φ_SS = Φ_S + ∫∫ Φ_S · E_S′ · Φ_⊥ · E_S · Φ_S,

so the tail changes the P-columns by O(E_S E_S′ τ²), which is second order. The first-order leakage Φ_⊥S is a fast-part quantity. It is exactly the coupling block that the Woodbury/Neumann structure of 468/469 already bounds through the per-step estimate ‖QΦ_τQ‖² ≤ e^{−2δ′τ} + ⅔κc²τ³E². So:

- No padding is needed.
- The certificate needs **rigorous bounds on E_S and E_S′** in the X/∂_t norm. These are tail sums of orbit θ-harmonics against |m| ≤ M_θ modes. The envelope files from 465/485 (strain, W, DTU, DTGU) already carry the needed coefficient sizes once they are split by θ-frequency.
- Size: E_S ≈ 5e-4 relative (489). The second-order effect is about 2.5e-7 × (growth over τ). This is negligible next to the 1e-8-per-step defect budget only after the τ³ factor is accounted for, so it must be checked per shot length. At K ≈ 13.4 periods it is the one place where the tail could matter.

## Orbit θ-spectrum on r < 15 (max over harmonics k and over r)

| field | m = 8 | 16 | 24 | 32 | 42 | 56 | 64 | 80 | 120 |
|---|---|---|---|---|---|---|---|---|---|
| U_r | 2.8e-2 | 5.6e-3 | 8.7e-4 | 3.0e-4 | 4.4e-5 | 2.6e-6 | 9.0e-7 | 1.7e-7 | 3.9e-8 |
| U_θ | 8.5e-3 | 1.1e-3 | 2.7e-4 | 5.7e-5 | 1.6e-5 | 1.4e-6 | 4.4e-7 | 7.1e-8 | 1.4e-8 |
| ∂_rΩ | 6.8e-2 | 4.4e-3 | 7.2e-4 | 3.1e-4 | 1.5e-4 | 2.2e-5 | 8.8e-6 | 2.0e-6 | 9.0e-7 |
| (1/r)∂_θΩ | 8.2e-2 | 9.5e-3 | 2.4e-3 | 1.4e-3 | 3.8e-4 | 3.9e-5 | 1.7e-5 | 4.7e-6 | 2.5e-6 |

- The fields decay like e^{−m/9} out to m ≈ 64, then flatten to a floor of about 1e-7 to 1e-6.
- The floor is probably the gal representation, not the physical orbit. It matters only for E_S′ at very high m, and it enters second order.
- The vorticity-gradient fields decay slowest. They dominate E_S through the coupling u(w)·∇Ω, not through advection.

## Consequences
1. Stage 3 is defect norms **plus** the two tail-coupling bounds E_S and E_S′. Both are rigorous tail sums; the work is a θ-split of the existing envelopes.
2. The trade-off between M_θ and the shot length is now explicit: E_S E_S′ τ² × growth has to stay below the per-shot budget. Raising NT from 128 to 192 (M_θ = 64) cuts E_S by about 20× at 1.5× cost.
