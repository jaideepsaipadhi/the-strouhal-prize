# mid_k0conv — ASM-facing convention: the exterior k=0 vorticity is DERIVED (ω_P[g,D] + ω_c[α]), not an X unknown
Pure math. No computation and no MORNING_RUNS entry. Inputs: mid_cylcorr25_R25.md (§3–§4, awaiting referee), ASM_THM_EBLOCK (E1/E2), ASM_K0F, ASM_K0CYL, ASM_YNORM_K0DTN, ASM_THEOREM §2 and §10.
Notation follows mid_cylcorr25 §0. Ω_R = {r > R}, Γ = {r = R}, R = 25, L = the k=0 Oseen operator.

## 1. Convention (text to be adopted in ASM_THEOREM §2.2/§2.3)
**K0-CONV.** On Ω_R the k=0 vorticity is not a coordinate of X. It is the derived field
  ω₀^ext := ω_P[g, D] + ω_c[α],  ω_P := −∇Φ*g + DΦ*m,  ω_c := e^{ax₁} Σ_m a_m K_m(ar) e^{imθ}, α_m = e^{aR}K_m(aR) a_m,
where (g, D) are the k=0 flux and mass data on Ω_R and α ∈ ℓ¹(ℤ) is the X coordinate (|m| ≤ 24 finite, |m| > 24 tail). The X seminorm e = sup_{Ω_R} W|ω₀| is a **derived seminorm**: it is evaluated on ω₀^ext and is never an independent norm component. The k=0 exterior equation Lω₀ = ∇·g + (mass) on Ω_R is satisfied identically by construction (Lω_P = RHS, Lω_c = 0). It is therefore **not a residual row**. The only k=0 exterior rows are the matching rows I2 on Γ: ω₀^ext|_Γ = h (the interior trace), in Y4₀ = sup_θ Ŵ(R,θ)|·|.

**Lemma U (well-posedness of the convention) [PROVED].** For fixed (g, D), the map α ↦ ω_c[α] is injective, and every decaying solution of Lω = 0 on Ω_R with ℓ¹ I1 coordinates arises from exactly one α.
Proof: e^{−ax₁}ω_c solves (Δ − a²)φ = 0 on Ω_R and decays. Its Fourier coefficients in θ satisfy the modified Bessel ODE, so they are a_m K_m(ar). K_m(aR) > 0, so a_m, and hence α_m, is recovered from the Γ-trace of e^{−ax₁}ω_c. ω_P is a fixed linear function of (g, D). So the decomposition ω₀^ext = ω_P + ω_c is unique, and the linear map (g, D, α) ↦ ω₀^ext is well defined. ∎

**Equivalence with the unknown-ω₀ formulation [PROVED, linear algebra].** Take the old formulation, with ω₀^ext an unknown and the rows {L ω₀ = RHS on Ω_R, DtN/trace row on Γ}. Eliminating ω₀^ext through Lemma U is a Schur complement over the exterior L-block. That block is invertible on decaying fields: its inverse is ω_P plus the homogeneous part fixed by α. The zero sets of the reduced and full maps therefore correspond one to one. Z₀ and Z₂ for the reduced map are what §2–§3 below bound, and the e-seminorm is carried as a derived quantity. What does not change: the nonlinear j=0 monomial ω₀∇^⊥ψ₀ on Ω_R (ASM_THEOREM §10.2-R1, OPEN/BLOCKING) is exactly as open as before. The convention neither creates it nor removes it.

## 2. The e-row / α-column does not double-count [PROVED]
Take the mid_cylcorr25 §4 row
  e((Aξ)_{ω₀}) ≤ 1242.15·G(Aξ) + 8.06·|D(Aξ)| + 5.1011·‖A_α ξ‖_ℓ¹,
which is the triangle inequality e(ω_P + ω_c) ≤ e(ω_P) + e(ω_c). Each existing row or constant is checked below.
1. **K0F / K0O (C_ΦC_tot) and EBLOCK E1.** These bound e(−∇Φ*g) from G = sup W²|g| on the flux data. They depend only on g, which is exactly the first term of ω_P. **One use per row: no overlap.** Note that the K0F constant must be the R=25 value 1242.15, not 1234.4/1237.8.
2. **EBLOCK E2 (E_m = 8.06).** It bounds e(DΦ*m). This is the second term of ω_P. It depends only on D. **No overlap.**
3. **The homogeneous term.** ω_c is bounded ONLY by Lemma H (C_H = 5.1011) through α. Every other bound on the same homogeneous remainder must be DELETED from the e-row. That covers:
   - (a) the Dirichlet route (1+C_B)(…) + C_B d_int/(1+R) of mid_cylcorr25 §2 / mid_cylcorr Theorem C;
   - (b) the ASM_K0CYL Lemma C factor (1+C_D), and the P_ee value e₀ ≤ C_ΦC_tot(1+C_D) ≈ 4.95e6, which bounds h = ω − T(1_E g) (exactly ω_c, up to the mass term) by its Γ-trace;
   - (c) any EBLOCK "cylinder caveat" replacement via C_D (ASSEMBLY_LOG, asm-k0-cylinder).
   Keeping (a), (b) or (c) together with 5.1011‖α‖ would bound ω_c twice. That would be an over-estimate, so the result stays valid but is wasteful. It would also be a CONSISTENCY error in Z₀, because the trace h would enter both as data (d_int column) and through α. **Rule: in the α route, the columns d_int → e and C_D → e are zero.**
4. **Trace rows.** In the old DtN architecture, the Y4₀ row g₀ = ω₀(R,·) − Λ₀ω₀ − data is the trace condition. In the α route it is REPLACED by the I2 matching rows ω_P|_Γ + ω_c[α]|_Γ − h = 0, not added to them. The equation count stays square: one I2 row per mode m replaces one DtN row per mode, and there is one new unknown α_m per mode. Keeping both would make DF non-square (overdetermined), and A could not be a two-sided approximate inverse. **Rule: Λ₀ (the k=0 ω-DtN) is removed from the α-route row set.** ASM_YNORM_K0DTN's weight Y4₀ = sup Ŵ(R,θ)|·| carries over unchanged to the I2 rows.
5. **α-column into the e-row.** Its entry is w_e·C_H/w_α. This is the ONLY place α touches e. It is not also present through the I2 rows, because I2 outputs live in Y4₀, not in the e-component of X. With w_α ≥ 5.1011·w_e the entry is ≤ 1 (mid_cylcorr25 §4).
6. **Mass / D row (§2.1 option (a)).** F_D = D − 𝒟[ω₀] is evaluated on ω₀^ext, so the D-row gains the α-column −∂𝒟/∂α. Its m=0 mode deserves care: e^{ax₁}K₀(ar) ∝ Φ, so α₀ carries mass/drag content of its own. This is **not** a double count with the E2 column. In E2, |D| is the mass component of the Y DATA, which is the source of ω_P. α₀ is an X coordinate of the homogeneous remainder, whose source lies inside r < R. They are different slots, one data and one unknown, and ω₀^ext is linear in each separately. But the D-row derivative MUST include the α₀ entry, or 𝒟 is evaluated on ω_P alone, which is wrong. The value of ∂𝒟/∂α₀ depends on the definition of 𝒟, which is still unfixed in ASM_THEOREM §2.1. [ALGEBRA PROVED; numeric value MISSING.]

Conclusion: under K0-CONV, each of the three pieces g, D and α of ω₀^ext is bounded by exactly one constant (1242.15, 8.06, 5.1011). The DtN/C_D/C_B bounds of the same pieces are removed. **No double counting**, provided the four deletions of item 3 and item 4 are made.

## 3. ASM_THEOREM leaves that change (exact list)
| location | change |
|---|---|
| §2.2 X, k=0 line | "sup W\|ω₀\|" becomes the derived seminorm on ω₀^ext (K0-CONV). Add the coordinate α ∈ ℓ¹ with weight w_α ≥ 5.1011·w_e, plus the gradient weight w_m ≈ 12.2 + 1.08\|m\| (mid_cylcorrgrad) if W²\|∇ω₀\| stays in X. |
| §2.3 F, far-field closure bullet | At k=0: "exact Oseen DtN at r=R" becomes the I2 matching rows ω_P\|_Γ + ω_c[α]\|_Γ − h = 0. The k=0 exterior vorticity equation is removed from the residual rows because it holds identically. k≠0 is unchanged. |
| §2.3 F_D | 𝒟 is evaluated on ω₀^ext, and the α-column (incl. α₀) is added to the D-row. |
| §10.2-R1, "e-row output" bullet | The constant is 1242.15 (R=25), and the term + 5.1011·‖A_α ξ‖_ℓ¹ is added. The (1+C_B)/C_D factors are deleted. |
| §10.2-R1, "Exterior coupling" bullet (L_ext) | Unchanged in form: L_ext uses only C_ΦC_tot, i.e. the g-column. Re-evaluate at R=25 if R=25 is adopted. |
| §10.3 Lip | Unchanged as an inequality. e is now derived, but it still enters the monomials a_h e_k as before. The j=0 monomial stays OPEN. |
| §10.4 Z₂ / §10.5 table | ‖A‖ now includes the α-rows and the α-column entry w_eC_H/w_α ≤ 1. There is no (1+C_ω) or (1+C_D) factor. |
| ASM_K0CYL (P_ee, Lemma C) | Off the proof path in the α route. It remains a fallback only. |
| ASM_YNORM_K0DTN | Its row Y4₀ is re-labelled from "k=0 ω-DtN row" to the "I2 matching rows" (same weight). |
Unchanged: EBLOCK E1/E2, K0F/K0O constants (except the R value), the k≠0 rows, and the tail block (it must carry Σ|α_m| for |m|>24, plus Σ|m||α_m| for the gradient row).

## 4. Status
- PROVED: Lemma U, the Schur-complement equivalence, and the no-double-count audit (items 1–6), given mid_cylcorr25 §3–§4.
- MISSING/OPEN: the numeric α-rows of A (forward team); ∂𝒟/∂α₀ (needs a definition of 𝒟); the j=0 monomial; the k≠0 analogue of K0-CONV (Lemma HK exists, but no sup-W envelope yet); the gradient rows.
- Conditional on mid_cylcorr25 being accepted (it is still awaiting referee).
