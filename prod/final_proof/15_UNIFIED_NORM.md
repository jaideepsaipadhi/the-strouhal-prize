# 15 — Unified X/Y norm, interior row change (e + d½), Lip(DF), and the 06 repairs

2026-09-27. x̄-free. The work is pen-and-paper. The only computation was one Python snippet of under 1 s, which evaluated κ_R, sup_{D_R}|∇W|, C_R,α and the residual arithmetic. No other file was edited.

Parameters: ν = 2/65, R₁ = 100, W(x)² = (1+|x|)(1+s(x)) with s = |x| − x₁ (UNCAPPED, as in 07/12 and ASM §12), 0 < α < 1, 0 < θ_H ≤ 1, ρ ≥ 1.

Inputs: 02 (v3 List I #2, #3, #8), 06, 12, 13, REFEREE_LOG 2026-09-27b, ASM_NORM_RB §1–§5 and §7, ASM_THEOREM §3, §8.1–§8.3, §9.1 and §12.

Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN.

## 0. Verdict

| item | status |
|---|---|
| **I-1.** Interior row change d → e + d½, with Hölder-flux Y, the Ω-term in flux (Ω-class) form, and the ASM_NORM_RB §4 table redone (§2–§3) | **CLOSED (PROVED)**. Every interior monomial has coefficient 1 except L1 (κ_R). No Hölder bookkeeping factor (1+θ_H L_q) or (1+θ_H π) survives. |
| Hölder product rules H1–H3 (§1) | PROVED, with explicit constants: H1 constant 1; the path factor π/2; |∇W| ≤ 1.71 on r ≥ 1 |
| C_R,α (§1, H4) | PROVED for the whole plane with the global Hölder seminorm: C_R,α = (2^α+3^α)/α + 2^{3+α}/(1−α) + 2, which is 30.92 at α = ½. **It is an ‖A‖ constant and does not enter Lip** (§1.4). The weighted, walled version is OPEN and belongs to ‖A‖/G3. |
| **I-2.** Unified X/Y over interior + exterior + weak transmission rows (§2), and Lip(DF) re-derived (§4) | **CLOSED (PROVED)**. **Lip = 2κ_R + 14 = 298.96** under the adopted convention (X max, Y sum). Under X sum it is **κ_R = 142.48**. |
| **I-3a.** Cut-off term ∇χ·G | **CLOSED (PROVED)**. It does not occur in F under domain-local weak rows. The sharp flux-level cut-off costs 0 in the flux norm; its by-product is a linear interface single layer, which is A-side (§5.1). |
| **I-3b.** Gluing at R₁ = 100 to the exterior momentum-flux norm | **CLOSED for Lip (PROVED)**. Y is a sum of domain-local row norms and the transmission rows are linear, so there is no gluing constant in Lip. The A-side trace constants stay under IFACE-REG, which remains OPEN (§5.2). |
| **I-3c.** Mass and Hölder components of Y0 for L1 | **CLOSED (PROVED)**. Mass component = 0 (exact representation). Hölder component = none in the adopted Y0. If a Hölder Y0 is imposed, the L1 coefficient becomes κ_R + 2.68θ_H (§5.3). |
| New residual target | ‖F(x̄)‖_Y < **5.7e-11**, using the conservative ASM §3 radii polynomial and ‖A‖ = 3.82e3 (INDICATIVE). It is 1.15e-10 with the exact-quadratic ½ (§6). |

---

## 1. Hölder product rules and C_R,α

Notation (as in ASM_NORM_RB): |F|_{C^α_w} := sup|wF| + θ_H[wF]_α, where [·]_α is taken over pairs with |x−y| ≤ 1, and the weight sits inside the difference.

### H1 (Leibniz, constant 1) [PROVED]
For any weights w₁, w₂ and any θ_H > 0:

  |FG|_{C^α_{w₁w₂}} ≤ |F|_{C^α_{w₁}} · |G|_{C^α_{w₂}}.

*Proof.* Put A = w₁F and B = w₂G. Then [AB]_α ≤ sup|A|[B]_α + [A]_α sup|B|. So

  sup|AB| + θ[AB] ≤ sA·sB + θ(sA[B] + [A]sB) ≤ (sA + θ[A])(sB + θ[B]),

since the dropped term θ²[A][B] is ≥ 0. ∎ The same argument gives the three-factor version with constant 1.

### H2 (path lemma on the annulus D_R = {1 ≤ r ≤ R}) [PROVED]
If x, y ∈ D_R and |x−y| ≤ 1, the geodesic distance in D_R is at most (π/2)|x−y|.

*Proof.*
- If the segment misses the unit disc, the segment itself is admissible; the outer disc is convex.
- If it meets the unit disc, replace the chord inside the disc by the shorter unit-circle arc. The ratio arc/chord is φ/(2 sin(φ/2)) ≤ π/2 for φ ≤ π. ∎

Hence [f]_α ≤ (π/2)·sup_{D_R}|∇f| (using |x−y|^{1−α} ≤ 1), and

  [wf]_α ≤ (π/2)(sup w|∇f| + sup|∇w||f|).

### H3 (the weight W) [PROVED; numeric check]
On r ≥ 1, with |∇s| = √(2s/r) and s ≤ 2r:

  |∇W| = |∇W²|/(2W) ≤ ½√((1+s)/(1+r)) + ½√((1+r)/(1+s))·√(2s/r) ≤ ½√2 + 1 < **1.71**.

The float grid on D₁₀₀ gives 1.429, consistent with the bound. Hence [W]_{α,D_R} ≤ (π/2)·1.71 ≤ **2.68**, and |W|_{C^α(D_R)} ≤ κ_R + 2.68θ_H with κ_R = sup_{D_R} W = √((1+R)(1+2R)).

### H4 (C_R,α: second-order Riesz / Biot–Savart∘div on Hölder) [PROVED, whole plane]
Let T G := ∇Δ⁻¹∇·G. Its kernel is ∂_i∂_jΦ = p.v. K + ½δ_ij δ, with K(z) = −(2π)⁻¹ Re/Im(1/z̄²) in matrix form. Then:
- the operator norm is |K(z)| = 1/(2π|z|²);
- since 1/z̄² is antiholomorphic, |∇K(z)| ≤ 2/(2π|z|³) = 1/(π|z|³);
- K has zero mean on circles.

Let H(G) := sup_{x≠y}|G(x)−G(y)|/|x−y|^α. Then

  sup_{x≠x′} |TG(x)−TG(x′)|/|x−x′|^α ≤ **C_R,α** H(G),  C_R,α := (2^α + 3^α)/α + 2^{3+α}/(1−α) + 2.

*Proof.* Put d = |x−x′| and B = B(x, 2d). Then

  TG(x) − TG(x′) = ∫_B K(x−y)(G(y)−G(x)) − ∫_B K(x′−y)(G(y)−G(x′)) + ∫_{B^c}[K(x−y)−K(x′−y)](G(y)−G(x)) + (∫_{B^c}K(x′−y)dy)(G(x′)−G(x)) + ½(G(x)−G(x′)).

The truncations at infinity are by concentric balls. The discrepancy between balls centred at x and at x′ is a shell of area O(Ld) where |K| = O(L⁻²), so it vanishes.

The five terms are bounded as follows.
- **Term 1:** ≤ H(2d)^α/α.
- **Term 2** (B ⊂ B(x′, 3d)): ≤ H(3d)^α/α.
- **Term 3:** on the segment the distance is ≥ |x−y|/2, so |ΔK| ≤ 8d/(π|x−y|³). Hence the term is ≤ 16dH∫_{2d}^∞ r^{α−2}dr = 2^{3+α}Hd^α/(1−α).
- **Term 4:** by the mean-zero property, ∫_{B^c}K(x′−·) = −∫_{B∖B(x′,d)}K(x′−·). Its absolute value is ≤ (2πd²)⁻¹·3πd² = 3/2.
- **Term 5:** ½. ∎

At α = ½, C_R,α = 30.92.

For the local seminorm, H(G) ≤ max([G]_α, 2 sup|G|).

**Where C_R,α enters.** It enters the inverse, in the row flux G → e (13 §2 velocity identity: |k|Ω sup|u_k| ≲ C_R,α|G_k|_{C^α}). It does NOT enter Lip; see §1.4.

**What remains OPEN.** Three extensions are needed:
- the weighted version (the commutator [W, T]);
- the sup part, which needs the decay |G| ≤ W⁻²: T is not bounded on L^∞;
- the no-slip wall correction (G3).

All three are ‖A‖ constants.

### 1.4 Why 13's "Lip ≤ 1 needs C_R,α" dissolves [PROVED]
ψ is an unknown, tied to ω by the affine graph-norm row F_ψ = Δψ + ω (ASM §9.1). So u_k = ∇^⊥ψ_k is measured directly by the seminorm e, and no Biot–Savart or Riesz step occurs inside a product. The only product rule Lip needs is H1. H2 and H3 are needed only for the optional Hölder-Y0 variant (§5.3).

---

## 2. The unified norms

### 2.1 X (one list of seminorms)
Interior, on D := D_{R₁}:

| seminorm | definition | origin |
|---|---|---|
| a₀ | \|u₀\|_{C^α}, weight 1 (u₀ = ∇^⊥ψ₀) | R1, unchanged |
| e₀ | \|ω₀\|_{C^α_W} | R1, unchanged |
| **e** | Σ_{k≠0} ρ^{\|k\|} \|k\| · \|u_k\|_{C^α_W} | NEW (replaces a₁ and the \|k\| on d) |
| **d½** | Σ_{k≠0} ρ^{\|k\|} \|k\|^{1/2} · sup_D W\|ω_k\| | NEW (13 X-fix); sup only |
| b | Σ_{k≠0} ρ^{\|k\|} sup_D W²\|∇ω_k\| | R-b b, with the weight set to W², sup only, no V |

Exterior, on E := {r > R₁}:

| seminorm | definition |
|---|---|
| v | Σ_k ρ^{\|k\|}(1+\|k\|) sup_E W\|v_k\| (12 X_ext; the k = 0 slot is 07's N) |

Global: c = |h_Ω|, |D|, and the affine graph and wall terms (ASM §8.2).

V is dropped (σ = 0). V existed only for a₁'s r^{−1−σ} decay (ASM_NORM_RB §5(ii)). a₁ is gone, and on the bounded set D every polynomial weight is harmless. Circulation at k ≠ 0 is handled by Lemma SV (12 §4).

**Convention (adopted).** ‖x‖_X := max of the seminorms above, and ‖y‖_Y := sum of the row norms below. Under this convention, ‖A‖_{Y→X} is the largest single (seminorm, row-block) constant, which is how the INDICATIVE ‖A‖ values in 06 and 12 are quoted. The sum-X alternative is recorded in §4.2.

### 2.2 Y (sum of domain-local row norms)
Every row is posed weakly on its own domain. The interior vorticity rows are tested against φ ∈ C^∞(D̄) vanishing near r = R₁ (no condition at the wall). The exterior momentum rows are tested against C^∞_{c,σ}(E). Each infimum below runs over representations **on that domain only**.

| row block | norm |
|---|---|
| Y0: interior, k = 0 | inf{ sup_D W²\|G\| + \|μ\| : g₀ = ∇·G + μ m₀ } (R1). No Hölder part (R-b §2; see §5.3). |
| Y1: interior, k ≠ 0 | Σ_{k≠0} ρ^{\|k\|} inf{ sup_D W²\|f_k\| + \|G_k\|_{C^α_{W²}} + \|k\|·\|m_k\|_{C^α_W} : g_k = f_k + ∇·G_k + ik·curl m_k, div m_k = 0 } |
| Y_ext: exterior, all k | Σ_k ρ^{\|k\|}(1+\|k\|) inf{ sup_E W²\|G_k\| + sup_E W\|m_k\| : f_k = ∇·G_k + ik m_k mod single-valued ∇p } (12 §2.2) |
| Y_T: transmission | LINEAR rows only (§2.3) |
| ψ, wall, phase and D rows | affine (ASM §2.3 and §8.2) |

**Interior Ω-class.** The component ik·curl m_k in Y1 is 12's Ω-class written in vorticity form. It is the flux form of the Ω-term: ik h_Ω ω_k = ik·curl(h_Ω u_k). The weight W together with the explicit |k| is exactly what the 13 §4 inverse table needs. Its three rows scale as follows:
- **→ e:** u ≈ m/Ω, so |k|u needs |k|m;
- **→ d½:** N₁|k||m|/√(νΩ);
- **→ b:** a Calderón–Zygmund bound in C^α.

This deviates from REFEREE_LOG 09-27b in two places. First, the Ω-term goes into an Ω-class slot rather than into G; putting it in G with weight W² would cost a factor κ_R. Second, Y0 keeps no Hölder part.

### 2.3 Transmission rows are linear [PROVED, design choice]
At Γ = {r = R₁} the rows are the Dirichlet-type jumps [u] = 0 (equivalently the traces of ψ and ∂_rψ), together with [ω] = 0 and [ν∂_nω] = 0. They are imposed weakly (conormal), in overlap form as in 08. All of them are linear in x.

The nonlinear part of the vorticity conormal flux, (u·n)ω, and the Bernoulli part of any pressure/traction matching are deliberately NOT used.

**Equivalence at zeros.** Suppose every row vanishes. Then u and ω are continuous across Γ, so (u·n)ω is continuous. With div u = 0 on both sides, ∇u is continuous. So the glued ω is a weak solution of the vorticity equation across Γ. The pressure is recovered and single-valued by 12 Lemma SV plus the wall identity. So the zero set is that of NS. ∎

*Consequence:* the transmission rows contribute **0** to D²F.

*Not claimed:* that these rows are bounded X → Y_T. The traces of ω and ∂_nω are not controlled by sup W|v|. This is IFACE-REG (List I #4), which stays OPEN.

---

## 3. Monomial table (replaces ASM_NORM_RB §4 and the 06 Lip paragraph) [PROVED]
Let B(h,k) = J(ψ^h, ω^k) + h_Ω ∂_s ω^k in the interior, and the 12 §3 terms in the exterior. Use u·∇ω = ∇·(ωu) (div u = 0) per monomial, as convenient: Y is an infimum. Wiener sums are handled by ρ^{|j+l|} ≤ ρ^{|j|}ρ^{|l|} and by Σ_j A_{−j}B_j ≤ (Σρ^{|j|}A_j)(Σρ^{|j|}B_j) for ρ ≥ 1.

| # | row | monomial | slot | pointwise weight identity | pair | coeff |
|---|---|---|---|---|---|---|
| 1 | Y0 | ∇·(ω₀u₀) (L1) | G, μ = 0 | W²\|ω₀\|\|u₀\| = W·(W\|ω₀\|)\|u₀\| ≤ κ_R·e₀a₀ | (e₀, a₀) | **κ_R** |
| 2 | Y0 | Σ_{j≠0} ∇·(ω_{−j}u_j) (Reynolds) | G, μ = 0 | (W\|ω_{−j}\|)(W\|u_j\|); \|j\|^{1/2}·\|j\| ≥ 1 | (d½, e) | 1 |
| 3 | Y1, row m | ∇·(ω₀u_m) | G_m, C^α | W²ω₀u_m = (Wω₀)(Wu_m), H1 | (e₀, e) | 1 |
| 4 | Y1, row m | u₀·∇ω_m | f_m | W²\|u₀\|\|∇ω_m\| ≤ \|u₀\|·W²\|∇ω_m\| | (a₀, b) | 1 |
| 5 | Y1, row m | u_j·∇ω_l, j,l ≠ 0 | f_m | W²\|u_j\|\|∇ω_l\| ≤ (W\|u_j\|)(W²\|∇ω_l\|) (W ≥ 1) | (e, b) | 1 |
| 6 | Y1, row m | ik h_Ω ω_k = ik·curl(h_Ωu_k) | m_k, C^α | \|k\|·\|h_Ωu_k\|_{C^α_W} = \|h_Ω\|·\|k\|\|u_k\|_{C^α_W} | (c, e) | 1 |
| 7 | Y_ext | ∇·Σ v_j⊗v_{k−j} | G | 12 Lemma Q′ | (v, v) | 1 (diagonal, so 2 in D²F) |
| 8 | Y_ext | ik h_Ω v_k | m | 12 §3 | (c, v) | 1 |
| – | Y0 | (Ω∂_s)₀ | – | ≡ 0 | – | – |
| – | Y_T, ψ, wall, phase, D | – | – | linear | – | 0 |

Notes on the table:
- Row 3 is the only product that needs Hölder, and it uses H1 with constant 1, because W² = W·W is an exact weight match.
- Rows 4 and 5 use the sup-only pointwise slot, so no L_q or θ_H factor appears. This is where the old 1 + θ_H L_q ≤ 2.53 and 1 + θ_H π disappear.
- d½ appears only in row 2. It needs no Hölder part, because Y0 has none.
- Every datum is represented with μ = 0, which proves the mass part of §5.3.

---

## 4. Lip(DF) under the unified norm [PROVED]
F is exactly quadratic (ASM §8.1), so DF(x) − DF(y) = D²F[x−y, ·] and D²F[h,k] = B(h,k) + B(k,h). By §3,

  ‖D²F[h,k]‖_Y ≤ Σ_{unordered p≠q} C_pq (p_h q_k + q_h p_k) + 2 v_h v_k,

where C_pq is the coefficient from the §3 table. The last term comes from the one diagonal pair (v,v), row 7.

### 4.1 Adopted convention: X max, Y sum
Put every seminorm ≤ 1. Each off-diagonal pair then contributes ≤ 2C_pq, and (v,v) contributes 2:

| block | contribution |
|---|---|
| Y0 (rows 1, 2) | 2κ_R + 2 |
| Y1 (rows 3–6) | 8 |
| Y_ext (rows 7, 8) | 2 + 2 = 4 |
| **Total** | **Lip = 2κ_R + 14 = 298.96** (R₁ = 100, κ_R = 142.48) |

Compared with before:
- 06 as corrected by the referee gave 2κ_R = 285. That figure omitted the Reynolds pair.
- 06 originally gave 146.6 under an implicit sum convention.
- If Y were also taken as a max over blocks, the result would be 2κ_R + 2 = 286.96. But then ‖A‖ becomes a sum over blocks, which is not adopted.

### 4.2 Sum-X alternative
All unordered pairs in §3 are distinct except (v,v). So ‖D²F[h,k]‖ ≤ max(κ_R, 2)·‖h‖‖k‖, and **Lip_S = κ_R = 142.48**.

The price: ‖A‖_{Y→X_sum} is bounded by the SUM over output seminorms of the row constants. Since ‖A‖ enters the closing condition squared, this is worse unless the output rows are very unequal. Recorded, not adopted.

### 4.3 Structural remark
Apart from L1, every coefficient is 1: 13's "Lip ≤ 1" structure holds for every non-L1 monomial, now PROVED with H1. The whole excess is the single κ_R of L1. Shrinking R₁, or moving the k = 0 interior velocity weight from 1 to W, would reduce it. The second option is NOT done here, because it changes the R1 k = 0 inverse (a₀ with weight W was declared undeliverable on the whole plane; on D it would cost ≤ κ_R in ‖A‖ instead of in Lip).

---

## 5. The 06 repairs

### 5.1 ∇χ·G [PROVED]
- **In F.** With the domain-local weak rows of §2.2, each quadratic datum is bounded by its own flux G on its own domain (the table in §3). No cut-off is applied, so **no ∇χ·G term arises in F or in Lip**.
- **Monotonicity.** ‖g|_D‖_{Y0(D)} ≤ ‖g‖_{Y0(ℝ²)}, since the restriction of a global representation is a local one. So any global bound transfers.
- **In A.** A cut-off appears only when a whole-plane kernel is used inside A.
  - Use the SHARP flux-level cut-off G̃ := 1_D G. Then sup W²|G̃| = sup_D W²|G|, so the flux norm is unchanged.
  - Distributionally, ∇·G̃ = 1_D g − (G·n)δ_Γ. The by-product is a single layer on Γ, which is linear in the datum, with density |G·n| ≤ W(Γ)⁻²·‖G‖. Here min_Γ W² = 1 + R₁ = 101.
  - That layer is the conormal transmission datum. Its cost belongs to IFACE-REG and EXT-BDRY-k (A-side, OPEN).
- **Smooth cut-off comparison.** A smooth χ would instead give a pointwise datum ∇χ·G. Its mass is |μ| ≤ 2πR₁·‖G‖/(1+R₁−δ) ≈ 6.3‖G‖, and a zero-mass remainder would still need a flux representation. **So do not smooth.**

### 5.2 Gluing to the exterior momentum-flux norm at R₁ [PROVED for Lip]
The interior k = 0 row (scalar vorticity flux, W²) and the exterior k = 0 row (tensor momentum flux, W², 07) are separate summands of Y. Their unknowns are separate seminorms (a₀, e₀ versus v). The only link is the linear rows of §2.3.

So Lip gets no gluing constant. The k = 0 quadratic term is covered on D by rows 1 and 2, and on all of E = {r > R₁} by 12 Lemma Q′ with coefficient 1. That is 12's Option E: F is posed on the whole exterior.

If 08's overlap annulus (98 ≤ r ≤ 99) is shared, both rows count it. That is additive and changes no coefficient, since each row is bounded by its own-domain seminorms.

Observation for the referee: this also appears to cover the **Lip** part of N4-k0a (List I #7, the region 100 < r < 200 and the non-wake part). What remains of #7 is the A-side 07/08 inverse on E. It is NOT claimed closed here.

### 5.3 Mass and Hölder components of Y0 for L1 [PROVED]
- **Mass.** L1 and the Reynolds term are exact divergences on D, with G = ω₀u₀ and G = ω_{−j}u_j. The representation (G, μ = 0) is admissible, so the mass component is 0. ASM_NORM_RB §5(iii)(a) says the same; R1 made mass a direct summand, which does not change this.
- **Hölder.** The adopted Y0 has none (R-b §2): e₀'s C^α is delivered by the log-Lipschitz property of ∇Φ∗L^∞. The constant for that is an A-side item that is still OPEN (R-b §5(iv)). So the Hölder component is empty.
- **If a referee insists on a Hölder part in Y0** (uniform Y_int as in REFEREE_LOG), the costs are:
  - **L1** (H1 + H3): |W²ω₀u₀|_{C^α} ≤ e₀·|W|_{C^α(D)}·a₀ ≤ (κ_R + 2.68θ_H)e₀a₀, which is 145.2 at θ_H = 1.
  - **Reynolds** (H1 + H2 + H3): [Wω]_α ≤ (π/2)(b + 1.71 d½). The coefficient of (d½, e) becomes ≤ 1 + θ_H(1 + 2.69), and a new (b, e) coefficient π/2·θ_H appears in Y0.
  - **Total** (X max, Y sum, θ_H = 1): Lip ≤ 2(145.2) + 2(4.69) + 2(1.571) + 8 + 4 ≈ 314.9.
  - **Recommendation:** keep Y0 without a Hölder part.

---

## 6. New residual target (arithmetic PROVED; inputs INDICATIVE)
The conservative radii polynomial (ASM §3), with Z₀ = 0 and Z₂ = ‖A‖·Lip, requires ‖F(x̄)‖_Y < 1/(4·Lip·‖A‖²).

For F exactly quadratic, the sharper form p(r) = ½Z₂r² − (1−Z₀)r + Y₀ is also PROVED, because T(x̄+h) − x̄ = −AF(x̄) + (I − ADF(x̄))h − ½AD²F[h,h]. Its root r₀ < 1/Z₂, so it contracts. It requires ‖F‖ < 1/(2·Lip·‖A‖²).

| Lip | ‖A‖ (INDICATIVE) | target, ASM §3 form | target, exact-quadratic form |
|---|---|---|---|
| **298.96 (adopted)** | **3.82e3** (12 flux class; max block) | **5.7e-11** | 1.15e-10 |
| 298.96 | 3.2e3 (06, k = 0 only) | 8.2e-11 | 1.63e-10 |
| 142.48 (sum-X) | 3.82e3 | 1.20e-10 | 2.40e-10 |

The binding ‖A‖ is now the exterior flux class, 3.82e3. That is ~200× loose through Lemma C (12 R7). The interior k ≠ 0 inverse constants in (e, d½, b) are not known at all (OPEN), so the true ‖A‖ may be larger. **Working target: ‖F(x̄)‖_Y ≤ 5e-11** in the conservative form, relaxable to 1e-10 with the ½.

---

## 7. Adversarial self-referee

| # | attack | outcome |
|---|---|---|
| S1 | Row 5 routes u_j·∇ω_l through b (sup W²\|∇ω\|, no k weight). Is b deliverable k-uniformly? | 13 §4 table: pointwise → b ≤ N₁/√(νkΩ); flux → CZ(α); wall ~ O(1/ν). All k-uniform. The CZ constant is OPEN (A-side). Lip is unaffected. **Survives.** |
| S2 | The pointwise slot in Y1 has weight W² but no Hölder part. Does some inverse row need Hölder of f? | → e: Biot–Savart of L^∞ (log-Lipschitz). → d½, b: resolvent kernels in L¹. None needs [f]_α. **Survives.** |
| S3 | Diagonal pairs. Did I miss a repeated seminorm inside the interior? | Rows 1–6 pair distinct seminorms. The only diagonal is (v, v) in the exterior. Row 5 (e, b) and row 3 (e₀, e) are distinct. **Survives.** Under sum-X, Lip = κ_R holds exactly because of this. |
| S4 | Row 2 Wiener step at k = 0: Σ_j sup W²\|ω_{−j}\|\|u_j\| ≤ d½·e? | Yes: ω_{−j} = conj(ω_j), weights \|j\|^{1/2}, \|j\| ≥ 1, ρ ≥ 1. **Survives.** |
| S5 | Is the interior Ω-class legitimate, or a loophole like 12 R1? | m = h_Ω u_k is div-free and W-bounded, and the inverse scaling is in 13 §4. Arbitrary vorticity data are not of the form ik·curl m with \|k\|\|m\|_{C^α_W} small. The Y1 norm is a genuine norm: an infimum over three slots, each a norm. **Survives**, but the interior Ω-class → (e, d½, b) constants are OPEN. |
| S6 | Linear transmission rows: is the zero set right? | §2.3 argument: continuity of u and ω gives continuity of the nonlinear flux. It needs enough regularity for traces, which is IFACE-REG. **Survives conditionally.** Boundedness of these rows X → Y_T is OPEN, not Lip. |
| S7 | ∇χ·G "does not occur": is this just relabelling a cost? | Partly, and honestly so. It is moved from Lip, where it would multiply ‖A‖², into A as a linear single-layer datum. That is where it belongs: the NK Lip must be a property of F, and F has no cut-off. **Survives. The A-side constant is OPEN.** |
| S8 | Max-X with INDICATIVE ‖A‖: are the quoted ‖A‖ really (seminorm, row) maxima? | 12's 3.82e3 and 1.85e3 are per-class constants. 06's 3.2e3 is a k = 0 sup constant. The coupled A has off-diagonal blocks (x̄ coupling C3, transmission), so ‖A‖ ≥ max block. **The target is optimistic if the coupling is large. Flag.** |
| S9 | Is dropping V and a₁ safe? | a₁ served circulation control, now Lemma SV (12 §4). On the bounded D no decay is needed. 10 A.2 used R-b traces and must be re-checked (it is already on List I #10). **Survives.** |
| S10 | H4 constant: is term 4 right? | ∫_{B^c}K(x′−·) = −p.v.∫_B K(x′−·) = −∫_{B∖B(x′,d)}K(x′−·), because B(x′,d) ⊂ B(x,2d) and there is zero mean on circles about x′. The bound is (2πd²)⁻¹ × 3πd². **Survives.** |
| S11 | H3: sup\|∇W\| bound 1.71 vs grid 1.43 | Consistent: the bound ≥ the grid value. **Survives.** |
| S12 | 06's old "(1 + θ_Hπ)" row: where did it go? | It came from R1's Hölder quotient in the flux form of u₀·∇ω_m (d·a₀). That row is now pointwise with (a₀, b) (row 4), with no Hölder, so coefficient 1. **Survives.** The cost moves to requiring b in X, which R-b already had. |

What survived: all of §3–§6 as PROVED statements.

What did not survive, or was not attempted:
- the weighted and walled C_R,α (OPEN);
- every interior k ≠ 0 inverse constant (OPEN);
- transmission-row boundedness (IFACE-REG, OPEN);
- the certification of ‖A‖ (INDICATIVE only).

## 8. Proposed ledger lines (for 02; not edited here)

| List I item | new status |
|---|---|
| #2 Interior row change | CLOSED (15 §2–§3). Lip coefficients: 1 except L1 = κ_R. C_R,α whole-plane PROVED (30.92 at α = ½); weighted/wall version → A-side, OPEN |
| #3 Unified X/Y | CLOSED (15 §2, §4). Lip = 2κ_R + 14 = 298.96 (X max, Y sum); κ_R under sum-X |
| #8 06 repairs | CLOSED for F/Lip (15 §5). Its A-side remainders (single-layer datum, Y0 log-Lipschitz constant) fold into IFACE-REG / EXT-BDRY-k |
| List II #5 residual target | ≈ **5.7e-11** (ASM §3 form, ‖A‖ = 3.82e3 INDICATIVE); 1.15e-10 with the exact-quadratic ½ |
| #7 N4-k0a | Lip part covered by Option E plus 12 Q′ (15 §5.2); inverse part unchanged. Referee to confirm |
