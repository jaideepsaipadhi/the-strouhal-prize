# 285. Lemma 276.2(b) proved (corrected slot), θ_𝒪 fixed, 105 stale lines

**v68 (316): DTN edge (311). `sweep276.py 1.93 30.6462` rerun: K* 1.5175·10⁶ / 2.3658·10⁶; slot 3.670e-3 / 2.936e-3; Δw_ee^tail 0.1476 / 0.1296 (λ_𝒪 0.4). Body = 0F values.**

Inputs: 276 (+ Referee v60 R4/R5), 105 §2–§4, 260 §2, 12 (uniqueness of N-finite Oseen solutions).
Scripts: none new. The numbers come from `scripts/sweep276.py 1.93 30.6462` (float, IND, as in 276).
105 edits: backup `105_PARAMETRIX.md.bak_v62`. `diff` is exactly 2 lines (157, 170), see §4.

## 0. Verdict
| item | result | status |
|---|---|---|
| Slot | Corrected to s_k(G) := C₄(k)‖WG‖_{L⁴}/M₀ + **2λ_𝒪‖∇·G‖_{L²(R²)}** (§1) | definition |
| θ_𝒪 | **θ_𝒪 := νλ_𝒪M₀ = 30.646** at λ_𝒪 = 0.4 and M₀ = 2.49e3 (§2) | FIXED |
| 276.2(a) | Unchanged: ‖Xf‖_{X_e} ≤ M₀s ≤ Ms | PROVED |
| **276.2(b)** | Row-by-row check of every Y_e consumer (§3). The only consumer that does not go through X_e is the pressure p₂∇χ₂ in E_ce. It is dominated by the loc class through the global L² route | **PROVED**, with one proviso (§3, P) |
| 276.2(c) / 105-K / NK quotient | Re-proved via (a) and uniqueness. 276's "s = 0 ⇒ G = 0" was the wrong argument, because the inf need not be attained | PROVED |
| Flux slot at K* | **3.83e-3 (W2) / 3.07e-3 (W0)** [v68 DTN: 3.670e-3 / 2.936e-3]. Before: 1.25e-4 / 1.00e-4 at the unjustified θ_𝒪 = 1 | REDUCED (IND, S1W) |
| Δw_ee^tail at K* (λ_𝒪 = 0.4) | **0.1566 (W2) / 0.1376 (W0)** [v68 DTN: 0.1476 / 0.1296]. Before: 0.1529 / 0.1346 | REDUCED |
| K* | **1.394·10⁶ (W2) / 2.170·10⁶ (W0), unchanged.** [v68 DTN: 1.5175·10⁶ / 2.3658·10⁶] The x·y gate is c-row × core, and the slot is e-row only (sweep276 re-run) | REDUCED |
| 105 lines 157 and 170 | Fixed. Line 169 (E_ce, 1_{r<ρ_b}) was already correct | DONE |

## 1. Corrected slot
On harmonics 7680 ≤ |k| < K, the new class is f = ∇·G. Its cost is
  s_k(G) := C₄(k)‖WG‖_{L⁴}/M₀ + max(2θ_𝒪/(νM₀), λ_𝒪)·‖∇·G‖_{L²(R²)},
with ℓ² aggregation and SPLIT weights. The band lies above K_E, so the ℓ² regime applies.

- The max is the only change from 276. The λ_𝒪 floor makes the slot at least as expensive as a global L² (loc-type) datum. §3 needs this.
- With θ_𝒪 = νλ_𝒪M₀ (§2), the max equals 2λ_𝒪, which gives the formula in §0.
- (a) By Lemma 276.1, ‖Xf‖_{X_e} ≤ C₄‖WG‖ + θ_𝒪(2/ν)‖∇·G‖ ≤ M₀s. Since M₀ ≤ M (83-I), this is ≤ Ms.

## 2. Fixing θ_𝒪
- **Choice.** θ_𝒪 := νλ_𝒪M₀. Then 2θ_𝒪/(νM₀) = 2λ_𝒪, and the slot's L² coefficient is 2λ_𝒪 whatever REG-𝒪 turns out to give.
- **This is no loss for any θ_𝒪 (remark, standard).** Take high-frequency div-free data concentrated in the interior of 𝒪. The symbol (1+|ξ|²)/|λ+iξ₁+ν|ξ|²| tends to 1/ν as |ξ| → ∞. So the true ‖X‖_{loc→X_e} is at least θ_𝒪/(νλ_𝒪), for any H²_A norm that dominates ‖∇²u‖.
  - Hence M ≥ θ_𝒪/(νλ_𝒪) for every θ_𝒪. The normalised coefficient θ_𝒪(2/ν)/M is then ≤ 2λ_𝒪 for every θ_𝒪.
  - So 276's s ∝ θ_𝒪 with M₀ fixed was an artefact: it paired θ_𝒪 with an M that ignores the H² part. Referee R5 is resolved.
  - θ_𝒪 = 30.6 is consistent with M₀: the lower bound gives M ≥ θ_𝒪/(νλ_𝒪) = M₀. What REG-𝒪 (OPEN) must still prove is an upper bound on ‖X‖ at this θ_𝒪; that bound enters Z₂, not Δw.
- **Propagation.** s = C₄F₄/M₀ + 2λ_𝒪F₂, so Δw_ee^tail/λ_𝒪 = Δw_loc/λ_𝒪 + 2F₂ + O(1e-7).

| K | F₂ | s | Δw_tot (λ_𝒪 = 0.4) |
|---|---|---|---|
| 7680 | 6.93e-2 | 5.54e-2 | 0.953 |
| 1.23·10⁵ | 1.63e-2 | 1.31e-2 | 0.334 |
| 10⁶ | 5.66e-3 | 4.53e-3 | 0.173 |
| **1.394·10⁶ (K* W2)** | 4.79e-3 | **3.83e-3** | **0.1566** |
| **2.170·10⁶ (K* W0)** | 3.83e-3 | **3.07e-3** | **0.1376** |
| 10⁷ | 1.78e-3 | 1.43e-3 | 0.0893 |

- K* is unchanged, as `sweep276.py` prints, because the gate does not read the e-row.
- The e-row budget (1 − w_ee − Δw_ee − Z₁^e) loses a further 0.0037 / 0.0031 against 276.

## 3. Lemma 276.2(b), row by row [PROVED, proviso P]
A datum y ∈ Ŷ is used only through Π₁y and Π₂y. Adding a class changes only the second term of ‖y‖_Ŷ, and only lowers it. Every consumer of Π₂y in 105 is listed below.

| consumer (105) | how it uses Π₂y on the band | via X_e only? | slot bound |
|---|---|---|---|
| A: u₂ = X(1−Q)Π₂y | the output | yes | (a) |
| A: X_A QΠ₂y (tail, in L²) | Q kills the band (Q is diagonal in k) | n/a | 0 |
| δΩ, C(Π₁y), E_cc, E_ec | Y_c only | n/a | unchanged |
| E_ce ring: [L, χ₂]^ψu₂ | u₂ in H²(S₂) ⊂ H²(𝒪), from the X_e H² part; ψ₀ = ∫₁^r u_θ,0, from N(u₂) (the whole-plane output) | yes | (a) |
| E_ce: p₂∇χ₂ | the **pressure**, which is not in X_e | **no** | see (P) below |
| E_ce/E_ee: χ₂B_wu₂ (|k| < K), z_ee (Lemma Q′ × ‖X‖) | the flux form ∇·(Ū⊗u₂ + u₂⊗Ū), which needs N(u₂) only | yes | (a) |
| E_Ω, ζ | a fixed field, times δΩ (Y_c) | n/a | unchanged |
| z_ce H² / REG-𝒪, L_𝒪, Z₂ (‖A‖) | X outputs | yes | (a) |
| high-k e^{−κg} (R-κ, OPEN) | not used: the slot enters z_ce through the global H² bound (conservative) | yes | (a) |
| LOOP-d (|k| ≤ K_d), FORCE (k = 0) | the band is disjoint | n/a | 0 |
| Y₀, B(a, b), and all E outputs measured in Ŷ | output side: an inf over more classes only lowers the norm | n/a | lowered |
| 105-K, NK quotient (T descends) | (c) below | yes | — |

**(P) Pressure.**
- X's pressure solves Δp₂ = ∇·f, so ∇p₂ = (I − P)∇·G and ‖∇p₂‖_{L²(R²)} ≤ ‖∇·G‖_{L²}.
- By 105-P and Poincaré on the annulus S₂, ‖p₂∇χ₂‖ ≤ ‖∇χ₂‖_∞C_P(S₂)‖∇·G‖_{L²} ≤ ‖∇χ₂‖_∞C_P(S₂)/(2λ_𝒪)·s.
- This is **half** of what the same route gives a unit-cost loc datum, namely ‖∇χ₂‖_∞C_P/λ_𝒪, because that route uses only ‖f‖_{L²(R²)} and not supp f ⊂ 𝒪.
- **Proviso.** z_ce is still OPEN. If its final loc pressure bound uses a sharper, support-dependent route, the slot's term ‖∇χ₂‖_∞C_P(S₂)/(2λ_𝒪)·s must be carried explicitly in z_ce, as a formula rather than a new item.
- The slot data sit on r ≥ 45 > ρ₀′, so p₂ is harmonic on S₂, and any kernel or sup route is at least as good.

**(c) The kernel.** Suppose ‖f‖_{Y_e,new} = 0.
- By (a), N(Xf) = 0, so Xf = 0.
- X is well defined on sums of classes: each class output is N-finite, since N(Xf⁽⁴⁾) ≤ C₄‖WG‖ < ∞, and 12's uniqueness of N-finite Oseen solutions applies.
- The class identities L_ext Xf = f − ∇p_f therefore add up, and f = ∇p_f.
- p_f is single-valued. For the slot part p = −R_iR_jG_ij ∈ L⁴, because G ∈ L⁴ (W ≥ 1).
- Hence 105-K's step 1 and NK's step 5 (Az = 0 on the kernel) hold. ∎

## 4. 105 edits (bak_v62)
| line | now |
|---|---|
| 157 | The stale "e-row/Y_e slots of z_K … not yet bounded" now points to 260 §2.2–2.3 and 276/285, with θ_𝒪 := νλ_𝒪M₀; status REDUCED |
| 170 | E_ee = χ₂B_wu₂·1_{r≥ρ_b}, with support r ≥ ρ_b. It was 1_{r≥ρ_a}, which overlapped E_ce on [ρ_a, ρ_b] |

Line 169 (E_ce ∋ ·1_{r<ρ_b}) was already correct. 276's "158" is the old number of line 157.

## 5. Honest status
- 276.2(b): **PROVED**, with proviso P. That is an explicit extra term only if z_ce later adopts a support-dependent loc pressure bound.
- θ_𝒪: **FIXED** at 30.646. It is justified as θ-invariant by the §2 remark, which is a standard symbol argument written as a sketch. The fix itself does not depend on the remark.
- Flux slot: **REDUCED**, 3.83e-3 / 3.07e-3. It still rests on the IND constants C₄, q₁ and F₂ inputs (pol_k16 Λ₀^out, Λ₀′^out), on S1W, and on M ≥ M₀ (83).
- K*: 1.394e6 / 2.170e6, **unchanged, REDUCED** (v68 DTN: 1.5175e6 / 2.3658e6).
- REG-𝒪 (an upper bound on ‖X‖ at θ_𝒪 = 30.6) remains OPEN and now has a concrete θ.

## Referee (v62)
**ACCEPTED_WITH_NOTES.**
- The choice θ_𝒪 := νλ_𝒪M₀ is legitimate as a definition, and it makes the slot coefficient 2λ_𝒪 identically.
- The §2 symbol remark (|λ + iξ₁ + ν|ξ|²| ~ ν|ξ|²) correctly shows that ‖X‖ ≥ θ_𝒪/(νλ_𝒪), so the old θ-scaling was an artefact.
- Be clear about what this does **not** buy: M₀ = 2.49e3 is a lower-bound-consistent value, not an upper bound. REG-𝒪 must still prove ‖X‖ ≤ M at θ_𝒪 = 30.6, and that M feeds Z₂. If REG-𝒪 yields M ≫ M₀, the slot itself is unaffected (it is normalised by M₀ and uses M₀ ≤ M), but Z₂ is.
- Proviso P is accepted as stated. The bound ∇p₂ = (I−P)∇·G with ‖·‖ ≤ ‖∇·G‖ is correct. The doc should keep that term as an explicit formula in z_ce rather than rely on its being dominated.
- Row-by-row 276.2(b): I found no missed consumer. (c) is accepted: the kernel argument goes via N-finite uniqueness, not via attainment of the inf.
- K* unchanged: accepted, since the gate reads the c-row only.
