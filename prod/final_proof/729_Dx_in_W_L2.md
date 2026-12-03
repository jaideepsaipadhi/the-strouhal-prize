# 729 — D_x in W-L² without fibring the weight (owed item (b) of 726): closes, at ≈ 4.2× the unweighted transfer

726 found that attaching the W weight to 645's fibred D_x by a perturbation series fails: ‖𝓛⁻¹‖·‖P‖ ≈ 181·5e-3 ≈ 0.9 at low ξ.
The fix is to never invert I + 𝓛⁻¹P. Factor instead around the resolvents that are already bounded **in W-L²**.

## Setting
In W-L², with w = W′/W = ∂ₓr/(2(1+r)), the conjugated continuum and grid operators on L² are A + P and A_h + P_h. Here
P = −w(U+δ) + 2νw∂ₓ − ν(w² − w′), and the same holds for P_h up to the stencil. On x ≥ 100 (r ≥ 100):
|w| ≤ 4.95e-3, |w′| ≲ 5e-5, |U+δ| ≤ 1.02, and ν = 0.04.
Known W-L² resolvent bounds:
- continuum: ‖(A+P)⁻¹‖ ≤ 242 (646, transit lemma + Schur, computed directly in the weighted norm);
- grid: ‖(A_h+P_h)⁻¹‖ ≤ 158.2 (certificate, W-norm).

## Factorization (exact)
D_x^W = (A+P)⁻¹ E (A_h+P_h)⁻¹ = [(A+P)⁻¹A] · [A⁻¹ E A_h⁻¹] · [A_h(A_h+P_h)⁻¹] + (A+P)⁻¹(E_W − E)(A_h+P_h)⁻¹.
The middle bracket is 645's unweighted, x-translation-invariant transfer. It fibres in ξ legitimately and is ≤ 15 at h_x = 1.5 (unweighted
low-ξ factor 181). The outer brackets are I − (A+P)⁻¹P and I − P_h(A_h+P_h)⁻¹, so no inverse of I + A⁻¹P appears.

## The outer factors
- Zero-order part of P: 242·(4.95e-3·1.02) = 1.222.
- First-order part 2νw∂ₓ: this needs ‖∂ₓ(A+P)^{−*}‖. Weighted energy identity: Re⟨(A+P)u,u⟩ = ν‖∇u‖² + Re⟨Pu,u⟩, so
  ν‖∇u‖² ≤ (242 + 5.05e-3·242²)‖f‖² = 538‖f‖², giving ‖∇u‖ ≤ 116‖f‖. Contribution: 2·0.04·4.95e-3·116 = 0.046.
- The ν(w² − w′) term contributes ≤ 1e-3.
So ‖(A+P)⁻¹A‖ ≤ 2.27. The grid version, with 158.2 in place of 242 (‖∇u‖ ≤ 84), gives ‖A_h(A_h+P_h)⁻¹‖ ≤ 1.83.

## The conjugated-stencil remainder E_W − E
For a central stencil, W D_h W⁻¹ − D_h = −w·Σc_j j S_j + O(h(w² + w′)), and Σc_j j S_j = I + O(h²∂ₓ²). The continuum conjugation gives exactly −w.
So E_W − E = w·O(h²∂ₓ²) + O(h(w² + w′)). Fibrewise this is ≲ (w h²ξ²/6)‖(A+P)⁻¹‖·‖(A_h+P_h)⁻¹‖, with each factor ≤ the low-ξ bound or 1/(0.83|ξ| − 0.065):
- 4.95e-3·2.25·(0.1)²/6·242·158 ≈ 0.7 at the ξ = 0.1 crossover;
- ≤ 0.02 for ξ ≥ 0.1 (it saturates at w h²/(6·0.83²)).
Order bound ≲ 1. Frozen-w commutators are ~w′ ≈ 5e-5, negligible.

## Result
‖D_x^W‖ ≤ 2.27 · 15 · 1.83 + 1 ≈ **63** at h_x = 1.5. That is not the 23 that 646 used, and the transfer is the weakest link.

| certificate | ‖𝓛_h⁻¹‖_W | D_x^W | D_y (646) | prod. transfer | continuum k=1 |
|---|---|---|---|---|---|
| dx=1.5, dy=0.75 | 158.2 | 63 | 31 | ~2 | **≈ 254** |
| dx=2, dy=0.5 | 158.4 | 2.27·26·1.83+1 ≈ 109 | 13.8 | ~2 | ≈ 283 |

Per period: 254/16.4 ≈ 15.5, so b ≈ 15.5–19 against the ~25 ceiling. **Margin ≈ 1.3–1.6×. Still closes**, but the margin is now set by
the weight-slope factors 2.27·1.83, not by the discretisation.
The cheapest gain is a smaller weight slope on 100 ≤ x ≤ 300 only, or starting the W region later. Both factors scale like 1 + 242·w, so
w ≤ 2.5e-3 (W ~ x^{1/4} near the cut) gives a product ≈ 2.4 and D_x^W ≈ 37. This must be checked against 661's c_u use of W ≥ 14 at x ≥ 200.

Status of 646's owed list: (i) both commutators now handled (∂ₓδ in 726a, the W weight here). (ii)–(iv) are still open.

## Owed item (ii): the W weight in the y maximal-regularity identity (D_y)
Use the same factorization idea: D_y^W = (A+P)⁻¹E_y(A_h+P_h)⁻¹. That requires ‖ν∂_y²(A+P)⁻¹‖ in L², i.e. W-weighted maximal regularity in y.
Pairing (A+P)u = f with −∂_y²u gives 645's inequality plus the P pairing:
ν‖∂_y²u‖² ≤ (‖f‖ + p₀‖u‖ + 2νw‖∇u‖)‖∂_y²u‖ + T‖f‖²,
where T = c₁‖∇u‖² + c₂‖u‖‖∇u‖ (per ‖f‖²) collects the [∂_y, u_W·∇] and [∂_y, iκδ] commutators.
The constants c₁ and c₂ are fitted to the two values 645 and 646 report:
- 4.3 with (‖u‖, ‖∇u‖) = (181, 67);
- 5.14 with (242, 77.8).
The fit gives νc₁ ≈ 8.2e-4 and νc₂ ≈ 8.7e-4, with the c₂ term dominant. These two constants should be re-read from 645's
inputs (‖∂_yu_W‖_∞, κ‖∂_yδ‖_∞) for the interval version.
With s = ν‖∂_y²u‖/‖f‖: s² ≤ (1 + p₀‖u‖ + 2νw‖∇u‖)s + νT.
- Continuum, (‖u‖, ‖∇u‖) = (242, 116): s² ≤ 2.27s + 35.3, so **s ≤ 7.18** (646: 5.14).
- Grid, (158, 84): s² ≤ 1.83s + 17.3, so **s ≤ 5.17**.
D_y^W ≤ (h_y²/12ν)·7.18·5.17 = **77.4 h_y²**, i.e. 43.5 at h_y = 0.75 and 19.4 at h_y = 0.5.
The conjugated y-stencil remainder is ~w_y h² ξ_y² in the same fibre-free way as above, ≲ 1.

## Updated k=1 totals (both weight commutators included)
| certificate | 𝓛_h⁻¹ | D_x^W | D_y^W | prod. | total | per period |
|---|---|---|---|---|---|---|
| dx=1.5, dy=0.75 | 158.2 | 63 | 43.5 | 2 | **≈ 267** | 16.3 |
| dx=2, dy=0.5 | 158.4 | 109 | 19.4 | 2 | ≈ 289 | 17.6 |
| dx=1.5, dy=0.5 (not yet run: memory) | ~158 | 63 | 19.4 | 2 | ≈ 243 | 14.8 |
Against the ~25 ceiling the margin is **1.5×** (1.7× with the dx=1.5/dy=0.5 certificate). Items (i) and (ii) of 646 are now closed at the
order-bound level. (iii) production transfer and (iv) the 636 constants at x ≥ 100 remain.
