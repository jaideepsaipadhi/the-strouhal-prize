# mid-adj-check (mid_adjchk_) -- adjoint inf-sup for D* on the tail T

Setting/notation exactly as MID_L1H.md §0 (a = sup|U|, G = sup|∇U|_op, G_s = sup max(0,-λ_min S), S = sym ∇U,
Z := ‖q‖, Y := ‖∇q‖, 𝓗 as MID_L1H §0). Pairings are V'×V, q ∈ L²V ∩ Ran Q, ∂_t q ∈ L²V'.

## 1. The adjoint operator [PROVED]
For w ∈ V: ⟨PB w, q⟩ = ∫ q·(U·∇)w + ∫ q·(w·∇)U.
- div U = 0, q = w = 0 on the cylinder, q,w ∈ H¹, U ∈ L^∞: ∫ q·(U·∇)w = −∫ w·(U·∇)q (density in C_c^∞; the
  boundary term vanishes, and no decay of U is needed because U ∈ L^∞ and |q||∇w| ∈ L¹).
- ∫ q·(w·∇)U = ∫ w·(∇U)ᵀq, where ((∇U)ᵀq)_j = Σ_i q_i ∂_j U_i.
Hence B*q = P[ −(U·∇)q + (∇U)ᵀq ], and 𝒟* = Q(−∂_t + νA + B*)Q (A self-adjoint; (∂_t)* = −∂_t on periodic L²V).

## 2. The four terms with test −𝓗q [PROVED]
Sign convention check: harmonic k contributes ⟨−ikΩ q_k, i sgn(k) q_k⟩ = (−ikΩ)(−i sgn k)‖q_k‖² = −|k|Ω‖q_k‖².
So the adjoint's time term needs the test −𝓗q (equivalently: v − λ𝓗q, i.e. the task's sign is the correct one;
the forward MID_L1H uses +𝓗v). With test −𝓗q:
- Re⟨−∂_t q, −𝓗q⟩ = ‖|∂_t|^{1/2}q‖² ≥ k₀Ω Z².
- Re⟨νAq, −𝓗q⟩ = 0 (purely imaginary per harmonic, same computation as MID_L1H).
- |⟨B*q, 𝓗q⟩| ≤ ∫∫ (|U||∇q| + |(∇U)ᵀ|_op |q|)|𝓗q| ≤ (aY + GZ)·Z = aZY + GZ².
  Key point: |(∇U)ᵀ(x,t)|_op = |∇U(x,t)|_op pointwise (operator 2-norm is transpose-invariant), so G is
  unchanged; |U| is unchanged; ‖𝓗q‖ = Z. The Leray P is harmless because 𝓗q ∈ L²_σ.
  Time dependence of U: the bound is pointwise in (x,t) then Cauchy–Schwarz in space-time, using sup_t
  (identical to MID_L1H (H)); 𝓗 never has to commute with B*.
- |⟨f, 𝓗q⟩| ≤ φY.
Result: k₀Ω Z² ≤ (φ + aZ)Y + GZ², identical to MID_L1H (H).

## 3. Energy pairing [PROVED]
Re⟨−∂_t q, q⟩ = 0; ⟨−(U·∇)q, q⟩ = 0; ⟨(∇U)ᵀq, q⟩ = ⟨q, (∇U) q⟩ = ⟨q, S q⟩ ≥ −G_s Z².
So νY² ≤ φY + G_s Z², identical to MID_L1H (E) with the SAME G_s (only the symmetric part enters).
No separate ‖B*q‖₋₁ bound is needed. Theorem J existence uses only the a priori bounds (i)-(ii) for 𝒟* (injectivity of 𝒟* ⇒ dense range of 𝒟), plus the closed-range bound for 𝒟 itself. 𝒟* is bounded because it is the adjoint of the bounded 𝒟. [PROVED]

## 4. Consequence for Theorem J existence [PROVED, conditional only on the hypotheses Theorem J already carries]
Every estimate in the λ-weighted form (MID_COER_SCHUR (3.1)) is obtained from the four term bounds above plus (E);
all have identical constants (a, G, G_s, k₀Ω) for 𝒟* with test q − λ𝓗q. Hence 𝒟* satisfies the same inf-sup,
is injective, 𝒟 has dense and (by its own a priori bound) closed range: 𝒟 is onto. The referee caveat 3 of
mid-coer-schur is closed.
Caveat: the (H_W) / κ_W term of caveat 1 involves ∫∫ w·S̃w, symmetric in the adjoint too ((∇Ũ)ᵀ has the same
symmetric part S̃), so κ_W transfers verbatim. The X–Y cross term e: bounded via |∇Ũ|_op ≤ Σ, transpose-invariant.
Nothing else in (3.1) sees ∇U unsymmetrized.

Alternative check: time reversal R q(t)=q(−t) maps 𝒟* to ∂_t + νA + B̂*(−t) and satisfies R𝓗 = −𝓗R, which
reproduces the sign in §2.

No computation run. No MORNING_RUNS entry.
