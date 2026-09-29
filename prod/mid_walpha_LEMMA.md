# mid-walpha-tradeoff (prefix mid_walpha_) — effect of w_α ≥ C_H·w_e, symbolic admissible range

Status: pure bookkeeping mathematics, PROVED under hypotheses (H1)-(H3). No numbers of the forward team used; no runs.

## 0. Setting and hypotheses
X = X_r ⊕ ℓ¹_α with norm ‖h‖_X = N_r(h_r) + w_α‖α‖_ℓ¹, normalised w_e = 1 (put λ := w_α/w_e).
N_r includes every seminorm of the Lip(DF) monomial count (a,b,c,d,...) except e, which is DERIVED
(convention (a) of the mid-cylcorr-R25 referee): e(h) ≤ E_r(h_r) + C_H‖α‖_ℓ¹, C_H = 5.1011 (R=25, Lemma H), E_r ≤ N_r.
(H1) Lip(DF) ≤ L in the unweighted count when e ≤ ‖h‖ (ASM_THEOREM §10.2: L = 1, or 2 per MID_NORMS).
(H2) The I2 matching rows of F are affine in x (the exterior is the linear Oseen ansatz ω_P[g,D]+ω_c[α]).
(H3) Y = Y_r ⊕ Y_I2 with ‖y‖_Y = ‖y_r‖ + μ‖y_I2‖, μ > 0 free.
Operator norms on X are weighted column sums: ‖M‖ = max_j Σ_i (w_i/w_j)‖M_ij‖ (exact for ℓ¹-sum norms).

Symbols the forward team supplies (all unweighted, w_e = 1, λ = 1):
 a_r := ‖A_{r,·}‖ restricted to Y_r columns,  a_α := ‖A_{α,·}‖_{Y_r→ℓ¹} (α-row of A, non-I2 columns)
 y_r := N_r((AF(x̄))_r),  y_α := ‖(AF(x̄))_α‖_ℓ¹
 For M ∈ {I−AA†, A(DF(x̄)−A†)}, column blocks j≠α: z_j := Σ_{i≠α}‖M_ij‖ (weighted as in N_r), ζ_j := ‖M_αj‖;
 α-column: ξ := Σ_{i≠α}‖M_iα‖ (the I2-induced coupling into the non-α rows), ζ_αα := ‖M_αα‖.
 Z := Z0+Z1 uses the sums of the two M's entries.

## 1. Lemma W1 (scaling law) [PROVED]
 Y0(λ) = y_r + λ y_α.
 Z(λ)  = max( max_{j≠α}(z_j + λ ζ_j),  ζ_αα + ξ/λ ).
 Z2(λ) ≤ L·(a_r + λ a_α)·max(1, C_H/λ).
Proof. Y0, Z: weighted column sums with w_α = λ (row α gets ×λ, column α gets ×1/λ, diagonal block invariant).
Z2: ‖DF(x)−DF(x̄)‖_{X→Y} ≤ L·max(1,C_H/λ)‖x−x̄‖_X, because e ≤ E_r + C_H‖α‖ ≤ N_r + (C_H/λ)·λ‖α‖ ≤ max(1,C_H/λ)‖h‖_X
 and every monomial of the count is bounded by the corresponding product of ‖·‖_X factors. By (H2) DF(x)−DF(x̄) has
 ZERO I2 component, so only Y_r columns of A act: ‖A|_{Y_r}‖_{Y_r→X} ≤ a_r + λ a_α. ∎
Corollary (I2 rows): μ drops out of Z2 entirely, and of Y0,Z0,Z1 (A's I2 columns scale 1/μ, F's I2 rows ×μ).
 The I2 matching rows affect the certificate ONLY through y_α, ζ_j (α-row) and ξ (α-column). [PROVED]

## 2. Theorem W2 (optimal λ for Z2, and monotonicity) [PROVED]
 min_{λ>0} of the Z2 bound is attained at λ = C_H:  Z2* = L(a_r + C_H a_α).
 (λ<C_H: L C_H(a_r/λ + a_α), decreasing; λ≥C_H: L(a_r+λa_α), increasing.)
 Y0 and every column j≠α of Z are nondecreasing in λ; only the α-column term ζ_αα + ξ/λ decreases.
 Hence the optimal λ lies in [C_H, max(C_H, λ_eq)], where λ_eq is the root of
  ζ_αα + ξ/λ = max_{j≠α}(z_j + λζ_j)  (for the single binding column: λ_eq = [ζ_αα−z + √((z−ζ_αα)²+4ζξ)]/(2ζ)).
 If ζ_αα + ξ/C_H ≤ max_j(z_j + C_H ζ_j), then w_α = C_H w_e is optimal for ALL of Y0, Z, Z2 simultaneously.
 NB: "w_α ≥ C_H w_e costs nothing in Z2" is FALSE as stated: Z2 grows by L(λ−C_H)a_α beyond C_H; at λ = C_H the
 α-row cost is exactly L·C_H·a_α (not zero), which is the price the (1+C_B)-factor removal must beat:
 α-route better than Theorem C iff C_H a_α < C_B·(the e-row share of a_r)  (compare 5.10 a_α vs 18.10·a_e).

## 3. Admissible range (radii polynomial p(r)=Y0−(1−Z)r+Z2 r²/2) [PROVED, symbolic]
 λ is admissible iff all of
  (R1) λ > ξ/(1−ζ_αα)                         (α-column contraction; needs ζ_αα < 1)
  (R2) λ < min_{j≠α, ζ_j>0} (1−z_j)/ζ_j         (other columns)
  (R3) Q(λ) := (1−Z(λ))² − 2 L (y_r+λ y_α)(a_r+λ a_α)·max(1,C_H/λ) > 0.
 Explicit sufficient window: fix a margin δ ∈ (0,1). λ ∈ [λ_lo, λ_hi] with
  λ_lo = max(C_H, ξ/(1−δ−ζ_αα)),  λ_hi = min( min_j (1−δ−z_j)/ζ_j,  root of 2L(y_r+λy_α)(a_r+λa_α) = δ² )
  (positive root: λ = [−(y_r a_α+a_r y_α) + √((y_r a_α−a_r y_α)² + 2 y_α a_α δ²/L)]/(2 y_α a_α) ),
  is admissible whenever λ_lo ≤ λ_hi (then Z ≤ 1−δ and 2Y0Z2 ≤ δ² ≤ (1−Z)²). The (R3) root needs
  2L y_r a_r < δ² (the λ-free necessary condition).
 Necessary λ-free condition for the α route at all: 2L(y_r + C_H y_α)(a_r + C_H a_α) < 1 (evaluate at λ=C_H,
  where the Y0·Z2 product is minimal among λ ≥ C_H; for λ<C_H the Z2 factor C_H/λ >1 only makes it worse
  unless y_α-dominance: product L C_H (y_r+λy_α)(a_r/λ+a_α), check separately if y_α ≫ y_r).

## 4. Consequence of mid_gcyl Lemma 1 [PROVED given that lemma]
 mid-grad-cylfac proves ‖α‖_ℓ¹ ≥ e^{aR(1−cos θ)}|ω(R,θ)|, i.e. the α-row of A (which maps field residuals to α)
 has a_α ≳ e^{2aρ} (2.7e5 at ρ=0.5, 7.5e10 at ρ=1) for fields with sources at distance ρ outside r=R.
 By W2, Z2 ≥ bound L·C_H·a_α for EVERY λ ≥ C_H and ≥ L C_H a_α for λ<C_H too: no choice of w_α repairs this.
 The w_α lever can only trade within the window of §3; it cannot rescue an exponentially large a_α.
 So the admissible range is nonempty only if a_α is O(1)–O(10) (e.g. a_α ≤ (1/(2L Y0) − a_r)/C_H).

## 5. What remains
 - Numbers: a_α, y_α, ζ_j, ξ, ζ_αα from the forward team's A (plug into §3; one-line evaluation, no run needed here).
 - (H2) must be confirmed against ASM_THEOREM's actual I2 rows (if matching uses the nonlinear exterior, Z2 gains an
   I2 column term μ·Lip_I2·‖A_{·,I2}‖/μ = Lip_I2‖A_{·,I2}‖, μ-invariant; add it to a_r+λa_α).
 - All floating point; C_H = 5.1011 is the referee-checked float value.
