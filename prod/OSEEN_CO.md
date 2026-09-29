# OSEEN_CO — the weighted exterior Oseen constant C_O(R/ν)  (item oseen-CO, prefix oseco_)

Pure mathematics; no runs made; no MORNING_RUNS entry proposed (no small computation closes the gap, see §5).
Conventions from EXT_BUDGET.md: U∞=1, ν=0.04, D≈1.4, w(R)=D/√(4πνR), ‖A‖~150,
X-norm ‖u‖_X = sup_{r>R}(1+r)^{1/2}(1+s)^{1/2}|u|, s=r−x₁. Bilinear map B(u,v)=𝓛_O⁻¹div(u⊗v),
𝓛_O = −νΔ+∂₁ (+∇p, div=0).

## 1. Exact scaling (PROVED)
Put x=νy. Then −νΔ_x u+∂_{x1}u+∇_x p = −div_x(u⊗u) becomes −Δ_y u+∂_{y1}u+∇_y p = −div_y(u⊗u): ν drops out.
With the homogeneous weight ‖u‖_h = sup ρ^{1/2}σ^{1/2}|u| (ρ=|y|, σ=ρ−y₁) one has ‖u‖_{h,x} = ν‖u‖_{h,y}, hence
  C_O^{(h)}(R,ν) = C*(R/ν)/ν,
where C*(ρ₀) is the ν=1 bilinear constant on ρ>ρ₀. C*(ρ₀) ≤ C*_plane (extension of the source by zero,
restriction of the sup) — valid for the convolution part; the boundary/DtN part at r=R is separate.
The (1+r)(1+s) weight of EXT_BUDGET differs from the homogeneous one only where s≲1, by factors in [1, ν^{-1/2}];
it does not change the conclusions below.
=> C_O is at least of order 1/ν = 25 in physical units; it cannot be O(1).

## 2. Far-field (wake) limit is a scale-invariant parabolic problem (PROVED in the model)
For σ≪ρ, ρ≫1 the Oseen kernel reduces to the heat kernel in (X=y₁, Y=y₂): u_X = u_YY − (u²)_Y (Burgers wake model),
and ρ^{1/2}(1+σ)^{1/2} ≍ √X+|Y|/√2. The norm sup(√X+|Y|)|u| and the Duhamel map are both invariant under
(X,Y,u)→(λ²X,λY,u/λ), which maps {X>X₀} onto {X>λ²X₀} isometrically. Hence:
  (a) the model constant C*_par on {X>X₀} is independent of X₀: C*(ρ₀) → C*_par > 0, it does NOT decay in R;
  (b) explicit upper bound for the √X part, using ‖∂_YG(t)‖₁=(πt)^{-1/2}, ‖∂_YG(t)‖_∞ = e^{-1/2}/(t√(8π)) ≈ 0.121/t,
      ‖u²(X′)‖₁ ≤ 2M²/√X′, ‖u²(X′)‖_∞ ≤ M²/X′, split at X/2:
      |B(u,u)(X)| ≤ (0.684+1.596) M²/√X = 2.28 M²/√X.
      So C*_par ≤ ~2.3 for the centreline part [PROVED for the model; the |Y|-weighted part and the
      Oseen-vs-heat correction are ESTIMATED, not proved].

## 3. The decisive point: w(R) is not a smallness gain in this norm (PROVED in the model, ESTIMATED for full Oseen)
The (H_ext) form "C_O·w(R)" assumes the linearization B(ū,·) around the wake ū has size ∝ w(R).
But ū is itself self-similar: in y-units ū ≈ (D/ν)(4πX)^{-1/2}e^{-Y²/(4X)}, so
  ‖ū‖ restricted to {X>X₀} = (D/ν)(4π)^{-1/2}(1+√2e^{-1/2}) = 0.524·D/ν ≈ 18.3,   for EVERY X₀ (every R).
The local deficit w(R) decays like R^{-1/2}, but the weight (1+r)^{1/2} grows like R^{1/2}; they cancel exactly.
So the true contraction quantity K := ‖B(ū,·)+B(·,ū)‖_{X→X} is R-independent, and in EXT_BUDGET's notation
  C_O(R/ν) ≳ K/w(R) ∝ √(R/ν):  C_O MUST GROW like √(4πR/ν)·(K·ν/D), rate R^{1/2}.
Magnitude: K ≲ 2·C*_par·0.524·D/ν ≈ 2·2.3·18.3 ≈ 84 (upper, ESTIMATED); K>0 and O(D/ν) (scale argument; the exact
lower constant is not proved, but K cannot tend to 0 as R→∞ by the dilation invariance of §2).

## 4. Verdict on (H_ext): 4·C_O·w(R)·‖A‖ < 1
Equivalent to 4·K·‖A‖ < 1, i.e. K < 1/600, with K independent of R and of order D/ν (≈ tens).
(H_ext) FAILS AT EVERY R, including R/ν ≤ 5e4 and R→∞. (Even the naive reading with C_O=C*/ν, ignoring §3,
requires R ≳ 7e9, R/ν ≳ 1.8e11.) Status: failure for all R PROVED in the parabolic wake model; for the full
exterior Oseen problem ESTIMATED (rests on the standard reduction of the Oseen kernel to the heat kernel in the wake).

## 5. What remains / consequence
- Perturbing around the wake in the Farwig/Galdi norm cannot contract with ‖A‖~150: the wake nonlinearity is O(1)
  (Re_wake = D/ν = 35), not small. A viable exterior route must put the nonlinear wake (Burgers/self-similar profile,
  or the Oseenlet–Oseenlet term) INTO x̄ and linearize the exterior operator around ū, i.e. invert 𝓛_O + B(ū,·)
  (a Burgers-type linearized operator, whose inverse bound in the self-similar variables is a 1D spectral problem
  in η=Y/√X) — this replaces C_O·w by ‖(𝓛_O+B(ū,·))⁻¹‖, which is unknown.
- Not proved: sharp C*_par including the |Y| weight; Oseen–heat remainder; boundary (DtN) contribution at r=R.
- No computation proposed: none is certain to close the gap (the gap is structural, not numerical).
