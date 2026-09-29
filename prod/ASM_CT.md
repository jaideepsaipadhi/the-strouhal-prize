# ASM_CT — rigorous upper bounds for ‖T‖_H and C_T (item asm-ct-analytic)

Setting (A_GROUP_PROOF §A2): H = L²(w dη), w = e^{η²/4}, G = e^{−η²/4}; Tg = Gg − G′I with I = ∫_{−∞}^η g;
L = ∂²+(η/2)∂+½ = ∂∘G∘∂∘w; D(f) = ⟨−Lf,f⟩ = ∫w z_f², z_f = f′+ηf/2; D̃(f) = D(f) + (∫f)²/(4√π); C_T = sup D̃(Tg)^{1/2}/D̃(g)^{1/2}.
Hermite basis φ_n = ∂ⁿG, ‖φ_n‖² = 2^{−n}√(2π)√2 n!, −Lφ_n = (n/2)φ_n, ∫_{−∞}^η φ_{n+1} = φ_n.

## 1. Two exact identities (integration by parts; boundary terms vanish on the Hermite core, then closure)
Since wTg = g + ηI/2 and G′ = −ηG/2:
  (I1) ‖Tg‖²_H = ∫G g² + ½∫G(η²−1) I²
  (I2) D(Tg)   = ∫G z_g² − ∫G g² + ¼∫G(η²−1) I²
(Checked numerically on a random Hermite polynomial, agreement to 1e-8.) The flux part: ∫Tg = 2∫Gg, so D̃(Tg) = D(Tg) + (∫Gg)²/√π.

## 2. Decomposition g = αG + cφ₁ + g₂ (g₂ has Hermite modes n ≥ 2)
Then I = αI_G + cG + I₂, with I_G = √π(1+erf(η/2)) and I₂ = Σ_{n≥2} c_nφ_{n−1}. The facts used are:
- ‖I₂‖² = Σ(2/n)|c_n|²‖φ_n‖² ≤ ‖g₂‖², and ≤ D(g₂) (since 4/n² ≤ 1 for n ≥ 2). I₂ has no φ₀ component.
- Pairings are killed exactly by parity or closed forms: ∫G²(η²−1)I_G = √π∫G²(η²−1) = 0; ∫Gφ₁ = ∫G²φ₁ = 0; Tφ₁ ≡ 0.
- Cross terms ⟨I₂,v⟩ ≤ ‖(I−P₀)v‖·(‖g₂‖ or √D(g₂)), and ⟨g₂,u⟩ ≤ ‖(I−P₀−P₁)u‖·(‖g₂‖ or √D(g₂)), because D ≥ ‖·‖² on n ≥ 2.
- ∫G(η²−1)I₂² ≤ sup[G²(η²−1)]‖I₂‖² = 2e^{−3/2}‖I₂‖².
- For C_T only: −∫G g² ≤ −(α√(2π)+e)²... we keep α exactly and use −∫Gg₁'² ≤ −e²/(2√π) (Cauchy–Schwarz) and ∫G z² ≤ (|c|‖√G z_{φ₁}‖ + √D(g₂))².
Each numerator (from I1 for ‖T‖, or from I2 plus flux for C_T) is then ≤ a quadratic form in (|α|, |c|, t) with nonnegative off-diagonals. The denominators are exact: ‖g‖² = 2√πα² + √πc² + ‖g₂‖², and D̃(g) = √πα² + (√π/2)c² + D(g₂). So each bound is the top eigenvalue of an explicit 3×3 generalized problem.

Closed forms used: A_G := ¼∫G(η²−1)I_G² = 2π^{3/2}/3 + √(4π/3) = 5.75887, obtained from (I2) at g = G (z_G = 0, D(TG) = ¼∫GI_G² = 2π^{3/2}/3). Also ∫G³ = √(4π/3), and ¼∫G³(η²−1) = −(1/12)√(4π/3).
The other entries are the explicit 1-D Gaussian/erf integrals in asm_ct_check.py: ‖v_α‖ = 2.9906, β = 0.52364, γ = 0.17929, and so on.

## 3. Results
  ‖T‖_H ≤ 2.0640      (Galerkin lower bound 1.99987, and my own 3000-point SVD also gives 1.99987: so ‖T‖ is NOT exactly 2, but 1.99987 ≤ ‖T‖ ≤ 2.064)
  C_T   ≤ 2.0657      (Galerkin lower bound 2.0353)
Both are below the provisional 2.1 margin. Threshold ε₀C_T < ½ with A = 2.065 gives R₀ > (2·2.065·2.0657)² = 72.8, which improves on 75.2. For ‖T‖ ≤ 2.064, ε₀‖T‖ < 1 needs only R₀ > 18.2. By ASM_VBC, T_s = P_eTP_e on H_even, so the same bounds hold for the symmetric V′ choice.
The spectral picture is confirmed: the SVD shows an isolated top value ≈ 2, with the rest ≤ 1 (the essential part is multiplication by G).

## 4. Status
- PROVED: identities I1 and I2, the decomposition inequalities, and the reduction to two explicit 3×3 eigenproblems. No Galerkin truncation and no tail: g₂ is handled in closed form by Hermite weights.
- VERIFIED-NUMERIC (not interval arithmetic): about 8 one-dimensional integrals of smooth Gaussian × erf-polynomial integrands, by mpmath quad at 25 digits. The margin is large: an eigenvalue of 4.267 against 4.41 for C_T ≤ 2.1 tolerates entry errors of order 0.1. An interval-quadrature re-run is optional hardening; no MORNING_RUNS entry is proposed.
- The ledger rows M1 (‖T‖/C_T) can move from OPEN to CLOSED, pending referee, with C_T ≤ 2.066 and R₀ > 72.8.
Files: ASM_CT.md, asm_ct_check.py (~2 s).
