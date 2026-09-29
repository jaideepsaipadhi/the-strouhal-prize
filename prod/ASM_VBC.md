# ASM_VBC — V′ boundary condition and the forcing constant (asm-Vprime-bc; ledger rows M2, M3)
Pure mathematics. One tiny check (asm_vbc_check.py, ~3 s, Galerkin, so it gives lower bounds only) is used as a sanity check, never as proof.

## 1. Where the ambiguity comes from
u′ = x^{−1/2} f(τ,η), τ = ln x, η = y/√(νx), and V′_y = u′_x. Since u′_x = x^{−3/2}(f_τ − f/2 − ηf_η/2) and dy = √(νx)dη,
  V′ = √ν x^{−1}[ ∫_{a}^{η} f_τ − ηf/2 ] + (const in η),
because ∫(−f/2 − η f_η/2) = −ηf/2. Continuity fixes V′ only up to a function c(τ). Taking a = −∞ or a = 0 are two choices of c(τ):
  V′_{sym} − V′_{−∞} = −√ν x^{−1} ∫_{−∞}^{0} f_τ.
Also V′(+∞) − V′(−∞) = √ν x^{−1} d/dτ ∫f for either choice. This is the mass-flux change dQ_m/dx, which must be carried by the outer potential flow as a transverse outflow.

## 2. Lemma 1 (the operators and parity)
Put T_a g := Gg − G′∫_a^η g. Then the −∞ choice gives T = T_{−∞}, the referee's operator, and the symmetric choice gives T_s := T_0. The whole A2 derivation is linear in this term, so for either choice
  (I − εT_a)∂_τ f = Lf − εGf,   ∂_τ h = Lf − εGf + (ε/2)T_a f,  h = (I − εT_a)f.
(a) T_s g = T g + G′·∫_{−∞}^0 g. On even g this is T g + ½G′∫g.
(b) Parity. L, G and the weight e^{η²/4} are even. For even g, ∫_0^η g is odd and G′ is odd, so T_s g is even. So T_s leaves H_even = Fix(S)∩H invariant. T does NOT: for even g, the odd part of Tg is −½G′∫g, which is nonzero unless ∫g = 0.
(c) Consequence. With the −∞ condition, the linearized k=0 wake operator does not preserve the S-symmetric class, because an even f drives an odd component through ε·½G′·d/dτ∫f. The NK problem is posed in Fix(S) (ledger C5), where the mean deficit is even and the mean V is odd. So V′(0) = 0 is the only admissible choice there. **Decision: use the symmetry condition at η = 0 (T_s) on H_even.** The two choices agree exactly when d/dτ∫f = 0. Otherwise they differ by the outer-flow term in §4.

## 3. Lemma 2 (consistency with the border). PROVED
For any g ∈ H and any base point a ∈ [−∞, 0]: ∫T_a g dη = 2∫G g dη.
Proof. Put F = ∫_a^η g. F is bounded and G decays, so the boundary terms vanish and ∫G′F = −∫G g. Hence ∫T_a g = ∫Gg + ∫Gg. ∎
(Equivalently, T_a − T_b = c·G′ with ∫G′ = 0.) So for either condition ∫h = ∫(1 − 2εG)f, which is the linearized momentum flux, and
  d/dτ ∫h = ∫Lf − ε∫Gf + (ε/2)·2∫Gf = 0.
Referee-2 item 4 therefore holds verbatim with T_s. The border functional, Π₀h ≡ 0, and the identity ⟨h,Lh⟩ = −D̃(h) do not depend on the choice of V′ condition. The A1 border and scalar s are unchanged, since the border sees only ∫h. (Check: the flux identity holds on all 40 basis modes to 1.4e−6, which is quadrature error.)

## 4. Lemma 3 (constants do not get worse). PROVED
Let P_e be the orthogonal projection onto H_even. It is orthogonal because the weight is even. On H_even, T_s = P_e T P_e by Lemma 1(a),(b): the added ½G′∫g is exactly minus the odd part of Tg. Hence
  ‖T_s|_{H_even}‖ ≤ ‖T‖,
and −L̃ = −L + ½Π₀ commutes with P_e (Π₀ projects onto G, which is even). So S = (−L̃)^{1/2} commutes with P_e, and
  C_{T,s} := ‖S T_s S^{−1}|_{H_even}‖ = ‖P_e (S T S^{−1}) P_e‖ ≤ C_T.
The Neumann/energy steps of the A2 repair use only these two norms, the flux identity (Lemma 2) and the fact that D̃ commutes with parity. Every A2 constant (κ₁, c₂, Γ, the R₀ threshold) is therefore valid with T_s on H_even, using whatever rigorous enclosure is eventually proved for ‖T‖ and C_T (M1). With the provisional margin C_T ≤ 2.1, the threshold is still R₀ > 75.
ESTIMATED only (Galerkin N=40, a lower bound, asm_vbc_check.py): ‖T_s|_even‖ ≈ 1.566 and C_{T,s} ≈ 1.606 (vs 2.000/2.035). If these were enclosed rigorously, the threshold would drop to (2A·1.606)² ≈ 44. This suggests M1 should be attacked on H_even directly, which is also easier because only even Hermite modes are involved. Not claimed.

## 5. The outer-flow remainder of the V′ condition (feeds ε_ell, M4)
In Fix(S) the symmetric choice leaves V′(±∞) = ±½√ν x^{−1} d/dτ∫f. This is a symmetric line-source outflow that the potential flow must absorb. By Lemma 2, ∫f = ∫h + 2ε∫Gf, and ∫h ≡ 0 (border), so
  |d/dτ∫f| = |2ε(∫G f_τ − ½∫Gf)| ≤ 2ε‖G‖_{H*}(‖f_τ‖ + ½‖f‖),   where ‖G‖_{H*} := ‖G e^{−η²/4}‖_H = (∫e^{−3η²/4})^{1/2} = (4π/3)^{1/4} = 1.431 (since ∫Gφ = ⟨Ge^{−η²/4}, φ⟩_H).
So the source strength is O(ε) = O(A/√x) relative to f. It belongs to the step-6 elliptic correction at the same order as the streamwise-pressure term (relative size A/√x). It must be included in ε_ell (M4) as C_src = 2·1.431 = 2.862 times the ‖f_τ‖ + ½‖f‖ control. This is not closed here; it goes to M4.

## 6. The forcing-term constant (M3). PROVED, conditional only on M1's enclosures
Equation with data: (I − εT_s)∂_τ f = Lf − εGf + F on H_even, where F(τ,η) = x^{3/2} g_phys(x, √(νx)η) (similarity rescaling of the deficit-equation data). The border unknown Q absorbs ∫F (this is exactly A1's row). So Π₀h ≡ 0 requires the data to be taken as (I − Π₀)F, where Π₀F = G∫F/∫G is the flux part. Then
  ½ d/dτ‖h‖² ≤ −(1−κ₁)D̃(h) + εc₂‖h‖² + ‖h‖‖(I−Π₀)F‖.
Drop the D̃ term (κ₁ < 1). Then d/dτ‖h‖ ≤ εc₂‖h‖ + ‖(I−Π₀)F‖, which is standard; use √(‖h‖²+δ) and let δ → 0. Here ∫_s^τ ε ≤ 2A e^{−s/2} ≤ 2A/√R₀ for s ≥ τ₀ = ln R₀, and c₂ ≤ c₂(ε₀) = (‖T‖/2 + 1)/(1 − ε₀‖T‖). Hence
  ‖f(τ)‖_H ≤ Γ(R₀)‖f(τ₀)‖_H + Γ_F(R₀) ∫_{τ₀}^{τ} ‖(I−Π₀)F(s)‖_H ds,
  Γ_F(R₀) = exp(2A c₂/√R₀)/(1 − ε₀‖T‖),  and ‖I − Π₀‖ = 1 (orthogonal projection).
Values (arithmetic only; they inherit the M1 enclosure):
| R₀ | Γ_F with ‖T‖≤2 | Γ_F with ‖T‖≤2.1 (margin) | Γ (margin) |
|---|---|---|---|
| 75 | 11.8 | 14.2 | 21.3 |
| 100 | 7.0 | 7.9 | 11.3 |
| 200 | 3.22 | 3.42 | 4.47 |
Gaussian-localized data: if |F(τ,η)| ≤ K e^{−βτ} e^{−η²/(4a)} with 0 < a < 2, then ‖F‖_H ≤ K e^{−βτ}(4πa/(2−a))^{1/4}, since ∫e^{−η²(2−a)/(4a)} = (4πa/(2−a))^{1/2}; so
  ∫_{τ₀}^∞‖F‖ ≤ K (4πa/(2−a))^{1/4} R₀^{−β}/β.
(a=1: factor (4π)^{1/4} = 1.883; a=½, e.g. quadratic-in-G data: (4π/3)^{1/4} = 1.431.)
Flux-form (divergence) data variant, for Y₀ in flux form: if F = ∂_η Ψ, then ⟨h,F⟩ ≤ D̃(h)^{1/2}‖F‖_{D̃*} with ‖∂_η Ψ‖_{D̃*} ≤ ‖Ψ‖_H·sup_n √((n+1)/2)/√(max(n/2,½))... this route is NOT completed here. Only the H-data version above is claimed.

## CORRECTION to referee-2 note R2-3
R2-3 used c₂ ≈ 1.41 at R₀ = 200. From the file's own formula, c₂ = (‖T‖/2 + 1)/(1 − ε₀‖T‖) = 2/0.708 = 2.82, and that is the value the Γ = 4.2 row actually uses. So ε₀c₂ = 0.41 > (1−κ₁)/2 = 0.29, and there is NO net decay at τ₀ = ln 200. The optional improvement in R2-3 does not hold as stated. It holds only for larger τ, where ε(τ)c₂(ε) < (1−κ₁(ε))/2. The Γ_F above therefore does not use it.

## Status
- PROVED: the V′ ambiguity is exactly a constant c(τ). Lemma 2 (the border identity is independent of the V′ condition). Lemma 1(b)(c) (only V′(0) = 0 preserves Fix(S), so it is the chosen one). Lemma 3 (‖T_s‖ ≤ ‖T‖, C_{T,s} ≤ C_T, so no constant gets worse). The forcing constant Γ_F in closed form.
- ESTIMATED: ‖T_s|even‖ ≈ 1.57, C_{T,s} ≈ 1.61 (Galerkin lower bounds), which would give R₀ > 44 if enclosed.
- OPEN, moved on: M1 (rigorous ‖T‖, C_T; suggest proving on H_even); the outer-source term C_src to be added to ε_ell (M4); the flux-form data norm; the map from the NK Y₀ norm to ‖F‖_H (depends on the Y₀ redesign, C5).

## 7. Round 2 addendum (self-check before referee; pure math, nothing run)
- Lemma 1(a) re-derived: ∫_0^η g = ∫_{−∞}^η g − ∫_{−∞}^0 g, so T_s g = Tg + G′∫_{−∞}^0 g exactly. For even g, Tg = [Gg − G′∫_0^η g] − ½(∫g)G′; the bracket is even (G′ odd, ∫_0^η g odd) and −½(∫g)G′ is odd. So P_e T g = T_s g and P_o T g = −½(∫g)G′. Verified.
- Physical consistency: in Fix(S) the transverse velocity V is odd, so V(0) = 0 is forced. The −∞ condition puts all of the entrainment/outflow ∂_x Q_m on the η → +∞ side, which is asymmetric. The symmetric choice splits it ±½ between the two sides, and that is the line-source datum in §5. There is no conflict with the border: the border row sees only ∫h, and ∫T_a g is independent of a (Lemma 2).
- Lemma 2 hypotheses: g ∈ H (weight e^{η²/4}) ⇒ g ∈ L¹ by Cauchy–Schwarz, so F = ∫_a^η g is bounded and G F → 0 at ±∞. Verified for a ∈ {−∞, 0}.
- Invertibility: I − εT_s is invertible on H_even whenever ε‖T‖ < 1 (Neumann series, Lemma 3). This is the same condition as before, so ε₀ is unchanged.
- Γ_F recomputed by hand at R₀ = 200 with ‖T‖ ≤ 2.1 and A = 2.065: ε₀ = 0.1460, 1 − 2.1ε₀ = 0.6934, c₂ = 2.05/0.6934 = 2.956, exp(2·2.065·2.956/14.142) = 2.371, Γ_F = 3.42. Matches the table.
