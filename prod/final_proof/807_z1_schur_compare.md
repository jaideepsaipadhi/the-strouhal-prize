# 807 — Retracting 806's alarm: compared as Schur maps, the two closures agree to ~1 %; Z₁ still O(1)-risky

806 compared E_lagged and E_inline on the same extended vectors. Wrong comparison: the two extended states carry
different record variables, so equal vectors mean different things. The comparable objects are the Schur maps
Ψ' = E_YY + E_Yc(I − E_cc)⁻¹E_cY (records slaved, 783), Y → Y. psimodel.py/psipost.py (records solved by fixed-point
iteration to 1e-4, 8–13 sweeps; unit D-norm Y inputs):

| h | ‖Ψ'h‖ | ‖ΔΨ'h‖ | rel | (Σσᵢ²(vᵢ·ΔΨ'h)²)^{1/2} |
|---|---|---|---|---|
| v₁ | 15.6 | 0.122 | 0.8 % | 1.40 |
| v₂ | 41.9 | 0.259 | 0.6 % | 2.24 |
| v₃ | 61.0 | 0.526 | 0.9 % | 5.02 |
| v₄ | 17.7 | 0.056 | 0.3 % | 0.27 |
| v₅ | 59.6 | 0.470 | 0.8 % | 4.79 |
| v₆ | 16.1 | 0.020 | 0.1 % | 0.53 |
| E 0.792 | 0.94 | 0.005 | 0.5 % | 0.055 |
| E −0.738 | 1.02 | 0.015 | 1.5 % | 0.072 |
806's O(1) disagreement is retracted.

But note the amplified inputs: Ψ' itself has gains 16–61 on v₁…v₆ (the one-period transient), so a 1 % relative
closure difference is 0.1–0.5 absolute, and through A's top directions up to ≈ 5 per unit input.

Z₁ estimate if the true closure defect were the size of this lagged–inline gap:
  Z₁ ≈ σ_{k+1}·sup‖Δh‖ + sup(σ-proj) ≈ 3·0.5 + 5 ≈ 6.5 — fatal.
If the lagged closure is 10× more accurate than the gap (plausible per 767–782, inline being the worse model):
  Z₁ ≈ 0.65 — still breaks (1 − Z₁)² (0.12 < 0.25 needed).
Closure needs the true defect ≲ 3 % of this gap (Z₁ ≲ 0.2).

Reading: the amplified directions are the ones that exercise the m = 0 edge closure hardest (gains 16–61), and the
two closures agree there only to ~1 %. A rigorous Z₁ therefore needs an a-posteriori bound on the edge-closure error
*along the amplified directions* at the 3e-4 relative level — ≥ 30× tighter than the spread between the two models
we have. That is the real remaining obstruction; Y and Z₂ are no longer the bottleneck.
