# Referee report on 390 (incl. §5) and 391, 2026-11-18

## 390(a) — ACCEPT
- The perturbation bound ‖I − C_b DF‖ ≤ z_b + s‖N_>‖ is correct. N_> is first order (ū_j·∇), and X is a graph norm containing the gradient (ASM §8.2), so N_>: X → Y is
  bounded with the existing Z₁-row constants. ✓
- The flop model (cost ∝ (2m+1)², memory ∝ 2m+1 for k-banded element blocks) is IND. The gain ×0.27 is IND.
- **R390-1 (tooling).** certinv2 certifies single-harmonic blocks only. A k-banded coupled certificate needs certinv_struct-type support for harmonic
  coupling inside element blocks (57 §3 sketches it). Book this as a build item.

## 390 §5 (b withdrawn) — ACCEPT (negative), with labels
- Potential part: in regions where the base flow is irrotational, the perturbation velocity is ∇φ plus Biot–Savart of decaying vorticity, so its decay is algebraic. ✓ Whether the
  leading term is a dipole or a 1/r circulation term, it is algebraic either way, so the conclusion holds. ✓
- The downstream obstruction (∇Ω does not decay along the street) is correct. ✓
- **R390-2.** The rejection of localised energy cut-offs uses ‖p‖ ≤ 2‖Uu‖ (Riesz transforms on ℝ²). In the exterior domain the pressure also has a
  harmonic boundary part, so this is a lower estimate of the cost. The "no gain" verdict is therefore IND, not PROVED.

## 391 — ACCEPT (negative)
- The exact block-diagonality about U_s and the Neumann criterion are correct. ✓
- **R391-1.** The independent check (θ ≈ 40–100, Round 6) came from the Sept 25 FD orbit. Its timing relative to the Λ fix (Sept 25) is unclear, so treat it as IND.
  The verdict has margin ×10², so it is unaffected.

## Series summary (382–391)
| doc | verdict |
|---|---|
| 382 slaving | AMENDED; orbit-stage only |
| 383 Y-discount | negative |
| 384 wall Hardy | negative |
| 385 per-k exterior | negative at Re 65 (reopens at Re 50) |
| 386 Re selection | IND decision support: Re 50 |
| 387 Lemma T′ | PROVED; k₀ 68 → 40–60 |
| 388 buffer Schur | PROVED identity; conditional |
| 389 complex-time decay (+§6) | PROVED; repairs 388's mechanism |
| 390 bandwidth truncation | PROVED; ×0.27 IND; (b) withdrawn |
| 391 Hopf anchor | negative |

Numbering note: the lost Oct 7 Re = 50 series (/root/cyl) also used 385–471. Renumber one series before any merge.
