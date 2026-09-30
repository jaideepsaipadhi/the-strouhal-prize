# 183 — v31 close-out: c_χ, X on m=0 data, δΩ on Π-data, items 4/6/7 (final form)

Setting: stream partition Π_i y = ∇^⊥(χ̃_iψ_y), ∇^⊥ψ_y = Py, ψ_y|_{r=1}=0 (105 v30 amendment). χ̃₁ = 1 − S(t), S(t)=3t²−2t³,
t = (log r − a)/(b−a), a = log 28.9, b = log 34.7. Log-polar s = log r, energy ‖∇ψ‖² = ∫∫(ψ_s² + ψ_θ²) ds dθ (conformal).

## 1. c_χ (rigorous)
Π₁y = χ̃₁Py + ψ∇^⊥χ̃₁, so ‖Π₁y‖ ≤ ‖Py‖ + ‖ψ∇χ̃₁‖, and ‖ψ∇χ̃₁‖² = ∫∫ χ̃₁′(s)² |ψ|² ds dθ.
‖χ̃₁′‖²_{L²(ds)} = 36∫₀¹t²(1−t)²dt/(b−a) = 1.2/(b−a). Fourier in θ, ψ = Σψ_m e^{imθ} (orthogonal in both norms):
- m = 0: ψ₀(0)=0 ⇒ |ψ₀(s)|² ≤ s∫|ψ₀′|², so ∫χ̃′²|ψ₀|² ≤ b·‖χ̃′‖²·∫|ψ₀′|².
- m ≠ 0: d|ψ_m|²/ds ≤ 2|ψ_m||ψ_m′| ≤ (|ψ_m′|² + m²|ψ_m|²)/|m| and ψ_m → 0 at ∞ (finite energy), so sup|ψ_m|² ≤ E_m/|m|.
Hence ‖ψ∇χ̃₁‖ ≤ K‖∇ψ‖, K = ‖χ̃′‖·max(√b, 1) = ‖χ̃′‖√b (b > 1), and
  **c_χ ≤ 1 + √(1.2 b/(b−a)) = 5.8239266224027 (interval, mpmath iv)**; per mode m≠0: 1 + 2.5614509/√|m|.
Same bound for Π₂ (χ̃₂′ = −χ̃₁′). Used only for Ŷ ↔ Y equivalence (ring blocks are measured on Π-data directly).

## 2. Lemma: X is defined and bounded on Π₂y (incl. m=0 data with non-decaying ψ)
Π₂y = χ̃₂Py + ψ∇^⊥χ̃₂. The first term is the old design's admissible exterior datum (χ̃₂·(L² solenoidal field), 105's Y_e).
The second is supported in [ρ_a, ρ_b] ⊂ 𝒪 = [ρ₀, ρ_c] and lies in L² with ‖ψ∇χ̃₂‖ ≤ 4.824‖Py‖ (§1), so it is admissible in Y_e's local-L² slot
(105: ‖f‖_{Y_e} = inf{Φ_SPLIT(n(f^flux)) + λ_𝒪Φ(‖f^loc‖_{L²(𝒪)})}). Therefore ‖Π₂y‖_{Y_e} ≤ ‖χ̃₂Py‖_{Y_e} + λ_𝒪Φ(4.824‖Py‖) (Φ nonlinear). Neither summand is solenoidal; admissibility uses Y_e's quotient/inf-decomposition, not the individual pieces, and X(Π₂y) is
defined exactly as X(χ̃₂y) was. Growth of ψ at ∞ never enters: only ψ on [ρ_a, ρ_b] appears. ∎
(Π₂y is not "net-force free": ∫χ̃₂Py over the ring is handled by 133 row 7 as before — unchanged.)

## 3. δΩ on Π-data (k = 1, phase border)
δΩ(y) = Ω-component of C(Π₁y). Exact functional norm via one adjoint solve: w = A^{-H}e_Ω, ‖δΩ‖ = ‖D G⁻¹(χ̃₁ G w_mid)‖/‖b‖
(b = Ω-column normalisation). N192, R_D=100, Ω = 0.4365431628: **‖δΩ‖ = 0.125 per unit ‖Py‖**; y₁(phase) = 14.8 in the same run.
The ζ column (ζ = X((1−χ₁)ikū)) does not depend on the partition; its ring terms (105 z_Ω) are unchanged.
FLOAT, discrete (not interval); grid check N96 pending; the value depends on the SP coordinate convention ‖q‖₂ = ‖Py‖. The code's adjoint uses G, G⁻¹ without conjugation — valid because G = DᵀD is real symmetric and χ̃₁ is real.

## 4. Item 4 — k=1 border (final)
No border lowers y₁: none 8.2 (N96) / 53.7 (N192) (resonance-sensitive), phase 14.3–14.9, eigenpair 15.8, 2-D border Gram cond 2e17 (Ω column ≈ eigenvector).
Same on Π-data (14.8). No border among {none, phase, eig, both} lowers y₁ below ≈14 (IND, N192); other borders not excluded. The unbordered value is grid-unstable (8.2 → 53.7) and is not a comparison point. CLOSED NEGATIVE in this scope; y₁ ≈ 15 → item 29 budget.

## 5. Item 6 — norm question (final)
Output: L² mod gradients (H⁻¹ output costs 5–10×). Data: stream partition (adopted). The 0.69/1.42 plateaus were the Leray tail of truncated
(field-cut) data; with Π-data the high-k values are y(16)=0.083, y(90)=0.047 (N192). CLOSED as a design decision + measurement.

## 6. Item 7 — direct x (final)
x on Π₂-data (N192): 31 / 13 / 2.0 / 0.0016 / 0.00027 at k = 0 / 1 / 2 / 16 / 90. Exact discrete norms (ring-reduced dense eigen,
matches Lanczos to 4 digits): x(16) = 0.001560, x(90) = 0.000274. Grid: x(16) 0.0011/0.0016/0.0018 (N96/192/384); x(2,3) grid-increasing
(N384: 2.67/0.90), explained by L_w wake eigenmodes at r ≈ 33–39 within 0.08–0.15 of 2iΩ, 3iΩ. Data-radius saturation (XRMAX 45/60/75/100):
k ≥ 1 changes < 2 %; k = 0 not saturated (I2). CLOSED (IND) for k ≥ 16; k = 1 IND; k = 0, 2, 3 OPEN → items I2/29.

Referee (v31): §1 ACCEPT (optional tightening K² = ‖χ̃′‖²·max(b,1/|m|)); §2 AMEND applied; §3 ACCEPT formula, value FLOAT; §4, §6 AMEND applied; §5 ACCEPT (IND tags).
