# 176 — The transport lever: divergence-form ring decay replaces C̄ρ₁ (v29)

Scripts:
- scripts/ring_div.py → ring_div.log (mpmath, exact quadrature)
- scripts/hk_assembly4.py → hk_assembly4.log (float, IND; proxy sups as in 175)

## 0. Why the "wall-layer" lever of 175 §4 was the wrong idea
- ρ₁ ~ (νkΩ)^{−½} is not a wall effect. For rough core data f, ∇u is large wherever f is rough, including where |Ū| = C̄.
- So localizing Ū near the wall does not help in the worst case.
- What does help is structure. Since div u = div Ū = 0,
  Nu = (Ū·∇)u + (u·∇)Ū = ∇·G,  G := Ū⊗u + u⊗Ū,  |G|_F ≤ 2|Ū||u|.
- Transport is a divergence of a flux that involves u but not ∇u. The far pressure field of a divergence-form datum sees only ‖G‖ ≤ 2C̄ρ₀, never ρ₁.

## 1. Lemma 176-D (divergence-form ring decay) [PROVED; constants exact by quadrature]
Let g = ∇·G, where G ∈ L²(1 < r < s) vanishes on r = 1 (u = Ū = 0 there) and outside r ≤ s < ρ_c′. Then the ring piece T (174-A's ψ-conjugate plus q piece of the Leray pressure of g) satisfies
  ‖T‖_{L²(S₁)} ≤ A_div(s)‖G‖,  A_div(s) = sup_m N_m‖Hess h_m‖_{L²(1<r<s)}/(2π|W_m|).
Here:
- h_m = (r^m + r^{−m})e^{−imθ} is harmonic with Neumann data at r = 1;
- W_m = r(h q_m′ − q_m h′) is the (constant) Wronskian with q_m = r^{−m} + R₂^{−2m}r^m;
- N_m is 174-A's ring numerator;
- |Hess h|² = 4(|h_zz|² + |h_{z̄z̄}|²).
*Proof.*
- Green's identity on 1 < r < s′ (s < s′ < ρ_c′) applied to h and q: ∫hΔq = ∫h ∂ᵢ∂ⱼGᵢⱼ = ∫G:∇∇h. Boundary terms vanish because G = 0 at r = 1 and outside supp; the wall Neumann datum of q is (∇·G)·n = (Nu)·n = 0.
- The outer boundary gives 2πW_mβ_m.
- Summing over m (referee fix; per-m Cauchy–Schwarz followed by sup_m is not enough).
  - Since Δh = 0, the trace part of G drops out, and G:∇∇h_m pairs only the complex component Γ := G_xx − G_yy − 2iG_xy with F″ and conj-G″ of h = F(z) + G(z̄).
  - That means the θ-frequencies m + 2 and 2 − m of Γ.
  - Across ±m each frequency is used at most twice, and ‖Γ‖² ≤ 2‖G‖² for symmetric G.
  - With |Hess h|² = 4(|F″|² + |G″|²), this gives Σ_m|β_m|²N_m² ≤ A_div²‖G‖², constant-for-constant.
- The Hessian cross term vanishes POINTWISE: Hess F : Hess G = F″ conj(G″)(1 − 2 + 1) = 0.
- m = 0: ∫g = 0, so the exterior m = 0 pressure is constant (gauge 0).
- m-tail: A_div(m) ~ poly(m)(s/ρ_c′)^m → 0. It is computed for m < 400 at every s used, and at s = 36.6 up to m = 1300 (4.9e-10); the sup is at m = 1. □
**Far version.** For G supported in R_F ≤ r ≤ R₂ (u = 0 at R₂), use the dual h = r^{−m} + R₂^{−2m}r^m with q = r^m + r^{−m}: this gives A_far(R_F).

| constant | value | sup at |
|---|---|---|
| A_div(s) for every s ∈ {34.7, 35.0, 35.2, 35.5, 35.8, 36.2, 36.6} | **0.0670** | m = 1. The m = 1 Hessian integral saturates at the wall, so it does not depend on s (ring_div_s.log). At s = 36.8 the m-tail is too slow to certify, so 36.8 is not used |
| A_far(R_F = 90) | 0.0088 | m = 1 |
| A_far(60) | 0.032 | m = 1 |

Compare 174/175: the core-transport term was A·(C̄ρ₁ + Ḡρ₀), equal to 9.3 at k = 120. It is now A_div·2C̄ρ₀ = 0.015.

## 2. The cut (referee 176 (4): the sharp split is REJECTED; smooth-cut version)
Split Nu = ∇·(χG) + ∇·((1−χ)G), with χ = 1 on r ≤ s − w and a smooth ramp on [s − w, s], s = 36.6, w = 0.6. The ramp lies in the gap, outside supp f.
- **Core:** ∇·(χG) satisfies Lemma 176-D with support r ≤ s, so it contributes ≤ A_div(s)·2C̄ρ₀.
- **Outer:** ∇·((1−χ)G) = (1−χ)Nu − G∇χ, supported on r ≥ s − w. It is charged crudely as (1.5/ℓ)(‖Nu‖_{r>s−w} + 2C̄‖u‖_ramp/w).
  - ‖u‖_ramp ≤ (‖∇Φ‖ + ‖E‖)/|λ|, by the 175 identity on r > ρ_b.
  - ‖Nu‖_{r>s−w} uses 175's absorption with the weight height at s − w, h_out = s − w − ρ_b′ − δ, in place of h.

## 3. Assembled a_k (scripts/hk_assembly5.py → hk_assembly5.log; δ = 0.3 unless stated; per-k min with crude 119-U) — PROVISIONAL (IND sups, ρ^ω = ρ)
a_k ≤ A′ + 2A_div C̄ρ₀ + (1.5/ℓ)Π_S + (1.5/ℓ)(‖Nu‖_{r>s−w} + 2C̄‖u‖_ramp/w + ‖E‖) + 2A_far U₁ρ₀ + c_uρ₀ + c_gρ₁

| core threshold k₁ | 120 | 200 | 250 | 300 | 10³ |
|---|---|---|---|---|---|
| y (δ = 0.3) | 48.9 | 7.82 | 5.17 | **4.34** | 2.88 (δ = 0.5: 2.80) |
| R3 loss | 0.0015 | 0.041 | 0.076 | **0.097** | 0.164 / 0.169 |

- vs 175: at k₁ = 300, y goes 7.5 → 4.3 and the loss 0.043 → 0.097, about ×2.3.
- vs 138's assumed 0.42: the shortfall is ×4.3 at k₁ = 300 and ×2.5 at 10³.
- Cut placement scanned over (s, w) ∈ {(36.2, 0.4), (36.6, 0.6), (36.8, 0.5/0.8)}; the chosen (36.6, 0.6) is the best one with a certified m-sup.

## 4. What now binds
- **k ≥ 300:** the data term A′ ≈ 2.36. This is the 174-A geometry at S₁ = [37, 50]; only the layout lowers it.
- **k ≤ 200:** the outer region between the cut and the ring, where the weight has barely risen (h_out ≈ 0.4), and Lemma V's Src through the bootstrap ρ₂. Levers: a wider gap d, or a local H² bound near the cut.
- **Operating point:** route (c) with k₁ ≈ 300, y ≈ 4.3.

## Status
| item | status |
|---|---|
| Nu = ∇·G, \|G\| ≤ 2\|Ū\|\|u\| | **PROVED** |
| Lemma 176-D (divergence-form ring decay; Γ-projection sum over m; pointwise Hessian orthogonality; m-tail scanned) | **PROVED**; the m-sup is a scan (m < 400; m < 1300 at s = 36.6) with poly·(s/37)^m decay |
| Smooth-cut assembly | fixed per referee; the sharp split is withdrawn |
| y at the R₂ = 100 layout | **PROVISIONAL (IND)**: k₁ = 200 / 250 / 300 / 10³ → 7.8 / 5.2 / 4.3 / 2.9; R3 loss 0.041 / 0.076 / 0.097 / 0.164 |

## Referee log
- Round 1: (1) ACCEPT; (2) AMEND (sum over m, pointwise Hessian, m-tail, s = 35.2); (3) AMEND; (4) REJECT (sharp cut); (5) ACCEPT; (6) AMEND.
- All applied in v2 (§§1–3). v2 was not re-refereed.
