# ASM_R1ADOPT: R1 adopted as the definitive k = 0 norm, with an audit of every capped-Ŵ use on k = 0 (item asm-k0-r1-adopt, prefix asm_r1adopt_)
Round 1, awaiting referee. Pure math. The only computation was a <1 s arithmetic evaluation of the closed forms quoted below. No MORNING_RUNS entry.
Inputs: ASM_THEOREM §9.2-R1 and §10.2-R1 (accepted with caveats, log "asm-r1-adopt"), ASM_K0CAP/K0CX2 (capped k = 0 inverse unbounded, accepted), ASM_NORM_RB, ASM_WNORM, ASM_YNORM_K0DTN, ASM_RBWA, ASM_K0G (C_u), ASM_N57 C_I ≤ 176 (accepted), ASM_K0CYL, ASM_CDWL, ASM_THM_EBLOCK, ASM_KW, ASM_A1LW, ASM_U0S2/ASM_Y0R.
Notation: W² = (1+r)(1+d), d = r − x₁; Ŵ = Ŵ_h with h = 1; V = (1+r)^σ with σ = 1/4; κ_R := sup_{r≤R} W/Ŵ = √((1+2R)/(1+tanh 2R)) = 7.11 (R = 50), 10.02 (R = 100), 14.16 (R = 200).

## 1. The definitive X/Y (supersedes the k = 0 lines of ASM_NORM_RB §1–2)
The rule is block-consistent weighting. Every k = 0 row and every k = 0 X-component uses the UNCAPPED W, and every k ≠ 0 row and component keeps the R-b weights Ŵ, V. Cross-block terms carry explicit factors (§3).
- Y0 (k = 0 vorticity row): inf{ sup W²|G| : g₀ = ∇·G } ⊕ ℝ(mass). There is no Hölder part. [Reserved slot: the wake-scale Hölder row [G]_{W²} of ASM_Y0R, which is needed for the j = 0 monomial (§3 row L1). It is NOT adopted here, because its A-bound is ESTIMATED.]
- e = |ω₀|_{C^α_W}, the primary component (uncapped W).
- a₀ = |∇ψ₀|_{C^α} with weight 1. This is a CHANGE from the Ŵ in NORM_RB. Under R1, a₀ in Ŵ is undeliverable (ASM_K0G) and a₀ in W is false (ASM_RBWA §3). Only weight 1 is delivered: C_u = 29.22 (R = 50), 26.69 (R = 200). **[v51, final_proof 213 §3]** Companion row a₀^W = sup_{1≤r≤R₀} W|∇ψ₀| (uncapped, Fix(S), truncated domain): C_u^W(200) ≈ 61 (IND). On r ≥ 1 unbounded it is not deliverable, with or without the V-a moment rows (V-a NOT adopted); Y5₀ stays weight 1.
- Y4₀ (k = 0 ω-DtN trace row): weight W(R,θ), following the rule that a row carries the X-weight of its field. Y5₀ (k = 0 ψ-DtN row): weight 1, the a₀ weight.
- k ≠ 0 (a₁, b, d, Y1, Y4/Y5 for k ≠ 0): unchanged from R-b (ASM_KW decision).
- Discrete similarity (ASM_WNORM §2): (D_Y)_ii = W(z_i)^q on k = 0 rows (q = 2 for flux rows, 1 for the trace row). (D_X)_jj = W(z_j) on ω₀ columns and 1 on ψ₀ columns. The Ŵ values stay on every k ≠ 0 row and column.

## 2. Why this does not violate ASM_WNORM §2/§3 [PROVED]
WNORM §3's ~1e3 inflation comes from measuring ONE block in X_W while it was built consistently in X_Ŵ; the lower bound uses a d-bump at k ≠ 0. Under §1 each block is internally consistent: all k = 0 entries use W, and all k ≠ 0 entries use Ŵ. The only mixing is between blocks, through the coupling operators. Those are bounded explicitly below (factors ≤ 1, Ŵ/W ≤ 1, and the ASM_KW L_ext constant), so no uncontrolled (W/Ŵ)^p factor appears. The WNORM rule "one shared weight" is therefore restated as "one shared weight per Fourier block".

## 3. Audit: every lemma that used capped Ŵ on k = 0

| # | Lemma / constant | Old (Ŵ on k = 0) | Under R1 | Status |
|---|---|---|---|---|
| Y1 | Y0 row norm | sup Ŵ²\|G\| | sup W²\|G\|. The mass direction is a direct summand again, so NORM_RB §5(iii) LAPSES and the D-border is structural again | PROVED (accepted §9.2-R1) |
| Y2 | NK Y-bound: ‖F(x̄)‖ on the k = 0 flux row | Ŵ² | Stricter by (1+d)/(1+s_h(d)) ≤ κ_R² = 50.5 (R = 50), 200.5 (R = 200) upstream, and 1 on the wake axis. The working target 1e-9 (§11) now means sup W²\|G_res\| ≤ 1e-9. Equivalently, the Ŵ²-measured flux residual must be ≤ 1e-9/κ_R² ≈ 5e-12 upstream at R = 200 | RE-DERIVED (arithmetic). Data admissibility (N2) is still MISSING |
| Y3 | Y-bound, direct ‖A F(x̄)‖_X | e in Ŵ | e in W: grows by at most κ_R on the interior. a₀ unweighted: can only shrink | RE-DERIVED (bound). There is no number to transfer, because the old one was never certified |
| Z1 | Z₀ = ‖I − A DF(x̄)‖_{X→X} | Ŵ | Not invariant, because the X weights of e and a₀ change. The crude transfer factor is cond(D) ≤ κ_R·Ŵ_max ≈ 284 (R = 200), which is useless. **Z₀ must be certified directly in the §1 D_X/D_Y.** Nothing is lost, because no certified Z₀ existed | FLAGGED (MISSING, as before) |
| Z2 | ‖A‖ on the k = 0 block, sup parts | ∞ under Ŵ (K0CAP, K0CX2) | e: sup W\|ω₀\| ≤ C_ΦC_I·G ≤ 18.19·176·G = 3.20e3·G (whole plane). Exterior: C_ΦC_tot = 1234.4 (R = 200), 1237.8 (R = 50). a₀: C_u = 29.22 (R = 50), 26.69 (R = 200). [v51] a₀^W (r ≤ R₀): C_u^W ≈ 61 (R₀ = 200, IND, final_proof 213 §3) | PROVED (accepted inputs); C_u^W IND |
| Z3 | ‖A‖, k = 0 Hölder parts (e and a₀) | MISSING | MISSING, restated in W (e) and weight 1 (a₀). Log-Lipschitz, so they hold for α < 1 with no constant | FLAGGED |
| Z4 | Y4₀ DtN trace-row rescaling (YNORM_K0DTN §3–4) | Ŵ(R,θ) ∈ [√(1+R), √(2(1+R))] | W(R,θ). The ratio W/Ŵ on r = R lies in [1, κ_R]. **Correction: YNORM_K0DTN §4 says "factor ≤ 1"; the correct factor is ≥ 1, up to κ_R** (same as the log 848 correction). Z₀ and Z₂ are invariant. The direct ‖AF‖ is invariant. The crude ‖A‖‖F‖ on that block costs ≤ κ_R = 14.16 (R = 200), 7.11 (R = 50) | RE-DERIVED (PROVED, elementary) |
| Z5 | Y5₀ ψ-DtN row | Ŵ | weight 1. This is a diagonal rescaling by 1/Ŵ(R,θ), so the same invariance argument applies | RE-DERIVED |
| Z6 | e-row mean-flow loop (THM_EBLOCK (ii)) | E_g ≈ 96 INDICATIVE | Rigorous E_g = C_ΦC_I ≤ 3.20e3, so E_gμ ≤ 6.3e3 ≫ 1 with μ ≈ 1.97. The Neumann loop fails harder. F1/F2 (ū₀ inside the inverse) is REQUIRED, as before | FLAGGED (it was already NEG; now quantified) |
| Z7 | Cylinder/Γ constant C_D | CDWL Ŵ_L-variant: C_D^L ≤ 128.7 (R = 50), 237.1 (R = 200); e₀^L ≈ 1.18e5, 2.17e5 | CDWL bounds Ŵ_L\|h\|, not W\|h\|, so it is NOT admissible for e in W. Revert to Lemma C (W): C_D = 2.00e3 (R = 50), 4.01e3 (R = 200). e₀ ≤ C_ΦC_tot(1+C_D) = 2.48e6 (R = 50), 4.95e6 (R = 200) | RE-DERIVED (arithmetic). CDWL is DEMOTED to a remark. Sharp C_D ~ ln R is ESTIMATED |
| L1 | Lip, k = 0 row, j = 0: ω₀∇^⊥ψ₀ | Ŵ²\|ω₀∇ψ₀\| ≤ e·a₀ (but undeliverable) | W²\|ω₀\|\|∇ψ₀\| ≤ W·e·a₀, which is unbounded in the wake | **[v51] REDUCED** on r ≤ R₀: W²\|ω₀\|\|∇ψ₀\| ≤ e·a₀^W (constant 1), conditional on C_u^W ≈ 61 (IND; final_proof 213 §3) and on the DtN architecture (interior r ≤ R₀). On unbounded r ≥ 1 still OPEN (a₀^W undeliverable there). Previous candidate: ASM_Y0R Hölder row (Lip coefficient ≤ 25.3 at R = 50, 22.3 at R = 200; C_A MISSING) |
| L2 | Lip, k = 0 row, j ≠ 0 | ≤ d·a₁ | W² ≤ 2(1+r)², so the factor is 2(1+r)^{-1} ≤ 1 (r ≥ 1): ≤ d·a₁ | PROVED (accepted asm-r1-patch) |
| L3 | Lip, m ≠ 0, l = 0 flux ω₀∇^⊥ψ_m | exact, e·a₁ | Ŵ³V\|ω₀∇ψ_m\| ≤ (Ŵ/W)(W\|ω₀\|)(Ŵ²V\|∇ψ_m\|) ≤ e·a₁. Hölder: multiplier q′ = Ŵ/W, L_{q′} ≤ π (RBWA §1) | PROVED |
| L4 | Lip, m ≠ 0, j = 0: ∇^⊥ψ₀·∇ω_m | pointwise, a₀·b (a₀ in Ŵ) | With a₀ unweighted the pointwise form loses a factor Ŵ. Instead write it in FLUX form ∇·(ω_m∇^⊥ψ₀), placed in G_m: Ŵ³V\|ω_m\|\|∇ψ₀\| ≤ (Ŵ³V\|ω_m\|)·\|∇ψ₀\| ≤ d·a₀ (\|m\| ≥ 1). The weight match is exact and the Hölder constant is 1. b drops out of this monomial (as in A1LW) | PROVED (new, pure algebra; ∇·∇^⊥ψ₀ = 0) |
| L5 | Lip, (a₁,b) and (c,d) | ≤ (1+θ_H L_q) | unchanged (k ≠ 0 only) | PROVED |
| L6 | Interior Lip total | 1 + θ_H L_q ≤ 2.53 | The monomial pairs (d,a₁), (e,a₁), (d,a₀), (a₁,b), (c,d) are distinct. So Lip_int ≤ 1 + θ_H·max(L_q, π) = 4.14 (θ_H = 1), 1.31 (θ_H = 0.1); [v51] with the pair (e, a₀^W) added, L1 is included on r ≤ R₀ (factor 1) | PROVED, conditional on C_u^W (IND) and the truncated-domain setting |
| L7 | L_ext (exterior coupling v̄₁ω_h + hω̄₁ into Y0) | mixed 130.8/366.9 or KW form | KW form: data W², output e in W, k ≠ 0 in R-b. L_ext ≤ 8C_ΦC_tot(1+R)^{-1/2-2σ}ā₁ = 49.13ā₁ (R = 200), 194.2ā₁ (R = 50). Already R1-consistent | UNCHANGED (accepted structure; ā₁ MISSING) |
| L8 | E₀ₙ, θ₀ₙ (K0CYL §5) | — | Uses W: ≈ 1.97e5ā₁ (R = 200), 3.88e5ā₁ (R = 50) (KW). θ₀ₙ ≫ 1 | UNCHANGED (NEG verdict stands) |
| O1 | Lemma P / b₀ | off path | Holds under W (C_ω ≤ 7.5), but b₀ is undeliverable. It stays off the path | UNCHANGED |
| O2 | THM_OMEGA (ω₀ → 0), BOUT flux lemma, K0N/K0O/K0F/K0G/K0PM1 | already stated in W² data | consistent. K0PM1 caveat 2 (v̄₁ω₀ in the Y1 weight) is still open | UNCHANGED |
| O3 | A1LW l = 0 row with e_L | e_L in Ŵ(1+ℓ)^{-1} | e in W dominates e_L, since W ≥ Ŵ ≥ Ŵ/(1+ℓ) | UNCHANGED (still closes) |

## 4. Result
- PROVED: R1 is written as a block-consistent X/Y (§1–2). Every k ≠ 0 and cross-block Lip monomial closes with coefficient ≤ 1 in sup and interior Lip ≤ 1 + θ_H π, EXCEPT the j = 0 monomial L1. New in this item: a₀ must be unweighted under R1, and the m ≠ 0, j = 0 monomial must then be taken in flux form (L4), which gives d·a₀.
- RE-DERIVED: the upstream residual strictness is κ_R² = 50.5 (R = 50), 200.5 (R = 200). The DtN rescale factor is κ_R (this corrects YNORM_K0DTN §4). C_D and e₀ revert to 2.00e3/4.01e3 and 2.48e6/4.95e6. E_gμ ≤ 6.3e3.
- FLAGGED / MISSING: L1 (blocking; needs the Y0R Hölder row plus C_A), the k = 0 Hölder constants, a Z₀ certified in the new D_X/D_Y, N2 admissibility in W², F1/F2, and ā₁.
- ESTIMATED: sharp C_D ~ ln R; the Y0R A-bound.
