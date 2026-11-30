# 614 — The coupled model's phase defect is 4.5% (G norm) and is an UPSTREAM outer-interface error. It is insensitive to NIT/NPER and grows with X1. Under the η=0.02 downstream weight it rises to 8.3%, which breaks the 613 budget. The defect has to be fixed before the weighted norm can be used.

## Defect ‖Ψφ − φ‖/‖φ‖ (phdef.py)
| NIT | NPER | X1 | defect (G) |
|---|---|---|---|
| 4 | 5 | 100 | **0.0453** |
| 7 | 5 | 100 | 0.0459 |
| 4 | 9 | 100 | 0.0452 |
| 4 | 5 | 200 | 0.0578 |

‖Ψφ‖/‖φ‖ = 1.006 at X1=100 and 1.012 at X1=200. The defect is **not** iteration convergence: it does not move with NIT or NPER. 595's 2.2% was a near-body measure.

## Where it is (dloc.py, X1=100)
- **By radius:** 65% of the defect energy is at 30<r<44 and 25% at 44<r<48. The local relative defect is 5–9% there, against 1.4–1.8% at 5<r<30 and 5–7% at r<5 (where there is very little energy).
- **By angle (outer part):** 62% upstream (|θ|>90°), 27% in the wake (|θ|<30°), 11% lateral.
- **By azimuthal mode:** m=0: 11%, m=1: 15%, m=2: 8%, **m=3–8: 42%**, m=9–32: 21%.
- **Weighted (e^{−2ηx}):** 4.0%, 5.5%, **8.3%**, 13.0% at η = 0, 0.01, 0.02, 0.03. The weight amplifies the upstream part and shrinks the phase mode's downstream mass.
- **X1=200:** the same structure (65% upstream, low m), about 25% larger everywhere.

## Reading
The upstream outer field is irrotational: the potential induced by the wake vorticity, entering through row A (Laplace DtN with ABC q_m = 2ψ_ind/v0p) and the DECOMP multipoles at R_c = 46. A low-m, upstream, outer error that **grows when more far wake is included** points to the **induced-potential bookkeeping of the periodic-exterior history**, not to missing far wake. The suspects:
1. **The mean-free modification of the emission record** (g ← g − mean, introduced to stop the m=1 log divergence of the first PERX attempt). Removing the per-period mean emission changes the induced potential at all m. Its error should scale with how much far wake is summed, consistent with X1=200 being worse.
2. The KH=180 history truncation of the periodic sum.
3. The DECOMP multipole hand-off at R_c, which uses disc multipoles for r<R_c and strip Biot–Savart outside.

## Budget consequence
- Unweighted (η=0): b ≈ 9 and the model term ≈ 9 × 0.04 ≈ 0.36. Combined with the 0.93 tail, Lemma 598 does not close in that norm (612).
- Weighted (η=0.02): b ≈ 10.5–15, but the model term ≈ 10.5 × 0.083 ≈ **0.87**. **Fails.**
- **So neither norm closes until the upstream interface defect drops to about 1%.** This is now the binding item, ahead of b.

## Next
Test suspect 1 directly. Replace the mean-free record by the exact periodic sum with the net shed circulation handled as the separate neutral direction (592's lemma: net circulation per period must be zero for convergence, so project that one direction out explicitly instead of demeaning the whole record). Then re-measure the defect and its upstream share. One Ψ application per test, about 16 min.
