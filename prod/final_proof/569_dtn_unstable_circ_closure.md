# 569 — The m≥1 DtN is unstable over long windows. The stable closure is "circ" (Kelvin for m=0, ψ(RO)=0 for m≥1). The monodromy moves by O(50%) under the m=0 fix.

## Long-window stability (c48 export, NST raised to 410, i.e. 2.5 periods, smooth data)
| closure | ‖u‖ at t=24.7 / 32.9 / 41.0 |
|---|---|
| old (integ6c: ψ(RO)=0, free circulation) | 19.8 / 25.7 / 32.0 |
| circ (m=0 Kelvin, m≥1 ψ(RO)=0) | — / 27.5 / 35.0 |
| dtn1 (m≥1 DtN, m=0 free) | — / 2.5e3 / 3.8e6 |
| dtn (DtN + Kelvin) | 19.8 / 76 / 6.2e4 |

DtN for m≥1 blows up once t ≳ 30. On the arnv60 export (m0free, H=0.04, M5K6) it blows up immediately. Adding the exterior KE (CVEC_ADDKE) does not cure it. The growing mode is low m (m≈4–6), localized on the last element dofs at RO.

The likely mechanism: with an irrotational exterior, u′_r ≠ 0 at RO, and the term u′_r·Ω carries base wake vorticity through RO without any exterior counterpart. The resulting boundary energy flux is unbalanced. The wall condition ψ(RO)=0 sets u′_r(RO)=0 and so kills this flux. DtN is therefore usable only on windows shorter than the time the dynamics need to reach RO (566/567, T/2). It is not usable on period maps.

## The circ closure
- m=0: ψ_r(RO)=0 (Kelvin). The 566 analysis and the strip (565) both show the free-circulation drift is spurious.
- m≥1: ψ(RO)=0 (as before).
- Error vs the dtn48 half-period reference on r<12: 1.4e-2 (RO24), 6.1e-3 (RO36), 3.4e-3 (RO48). This is algebraic, from the m≥1 wall reflection. The m≥1 exterior still needs the coupled (wake-carrying) treatment.

## Effect on the period map (arnv60: RO=60, MM=96, full period)
For Arnoldi vector V0, old vs circ: the final state differs by **51%** (coefficients), 91% of it in m=0. ‖Φ_T V0‖ goes from 1.06 to 1.54.

**So every monodromy-derived constant was computed with the spurious m=0 circulation and must be redone:** μ_a, the Arnoldi spectrum of 528–552 (|μ| 0.998 pair, 0.656, …), b, Z₁ and Γ.

A circ Arnoldi (13 vectors, arnoldi_c.py) is running.
