# 87 — Collar edges e←t (C_TA) and e←g (E_x): re-derivation, lossy steps, sharper bounds, restructure (item A3, round v22)

2026-09-27. Inputs: 78 §§2.3, 6, 8; REFEREE 78–79; 66 §3; 79 §1 (route (ii), Λ_R(k), Λ_c(k)); 41/43/52 (collar kernels); 62/63 (gluing, ‖A‖); 72 (pairing); 73; 83 + `scripts/extnorm_choice.json` (SPLIT, s = α = 1, K_E = 290).
No other doc and not the ledger was edited. Owned files: `87_COLLAR_EDGES.md`, `scripts/collar2_*.py`.

| script | output | content | time |
|---|---|---|---|
| `collar2_LamS.py` | `.log/.json` | true single-layer constant Λ_S(k) (only used to show what 78's layer term cost) | ~1 min |
| `collar2_ramp.py` | `.log/.json` | k = 0 sub-collar kernel constants Λ_R over [98,99], [99,100], … | 8 min |
| `collar2_edges.py` | `.log/.json` | per-harmonic ledger (78 design, α = ½), route (i) vs (ii), 78 NK what-if | 4 min |
| `collar2_split.py` | `.log/.json` | both edges under 83's SPLIT norm (α = ½, ¾, 1), the own-energy-slot (graph norm) row, harmonic-resolved slot split, C_TA(0) sub-collar | 3 min |

Labels: PROVED, IND (float kernels of 79 and the 66/79 collar plug-ins v̄ = 0.25, G_A = 0.15). **No number here is arb.** The proofs are algebraic identities and do not need arb. Every constant they feed is a 79 float kernel table.

## 0. Verdict

| edge | 78 value | 87, per harmonic | 87 under SPLIT (83) | ≲ 10? |
|---|---|---|---|---|
| **e←g (E_x)** | 254 (α = ½); 83: 5.29e3 (α = 1) | **2.10** (g-norm, α = ½); **0.46** (own energy slot) | **40.2** (g-norm, α = 1); **5.29** (own energy slot, α = 1) | **YES with the energy slot** (IND) |
| **e←t (C_TA)** | 97.6 (per harmonic); 83: 1.61e4 | **23.5** (k = 0) | **1.07e4** | **NO.** Not reachable by any collar estimate (§4) |

What changed:
1. **Lemma 87-G.** The r = 100 single layer of 78 §6 is an artefact of splitting the residual. With route (ii) applied to Ê it cancels exactly, and Δv, a₂ and kΩv leave the e←g row altogether. This removes 97% of 78's E_x.
2. **Lemma 87-F.** The transport coefficient is v̄, not 2v̄.
3. **The Ê column gets its own energy-norm slot**, normed by ‖wPL_gg v‖ (Lemma 87-N).
4. **C_TA's SPLIT value is structural.** It is an ℓ²_k → ℓ¹(1+|k|) aggregate over 579 harmonics. The Perron criterion needs only C_TA ≲ 100, not 10 (§5). The minimal missing input is the per-harmonic decay of z_ce(k).

## 1. Re-derivation and ledger of lossy steps

### 1.1 e←g (78 §6: E_x = Λ_R(K)ρ_R + Λ_Sντ_tr = 190 + 65)
| # | step in 78 | loss | fix | E_x after (α = ½, K = 290) |
|---|---|---|---|---|
| L1 | T = −𝔈∗(χR_g) ∓ 𝒮[ν∂_nv]: the residual taken pointwise and the jump booked as a separate layer | the layer (65) **plus** νc_Δa₂/w = 5.7 of ρ_R = 7.07 (a₂ = 556 because λ = 1e-4) **plus** the kΩ‖v‖ term | **Lemma 87-G: layer, Δv and λv all cancel** | 254 → 70.2 (78 constants) |
| L2 | Λ_R(K) from Plancherel, W_max·‖𝔈_K‖_{L²(ℝ²)} = 26.8 | whole-plane mass | 79's true kernel, Λ_R(256) = 18.2 ≥ Λ_R(290) | → 35.9 → (with L3) |
| L3 | C_U = 1.75 and G = 12 (global sups) in R_g | route (ii) only sees supp χ ⊂ [98,100] | collar plug-ins v̄ = 0.25, G_A = 0.15 (66/79) and coefficient v̄ (87-F) | **2.10** |
| L4 | column norm ‖·‖_g, with a₁ = ν^{-½} = 5.70 (level 1 is controlled only through ν) | factor 7.3 against the true response y = 0.775 | **own energy slot** (87-N) | **0.46** (graph) |
| — | Λ_S "flat estimate" 344 | ×2 (true value 171, `collar2_LamS`) | moot after L1 | — |

### 1.2 e←t (78 row 12: 66 route (i), Λ_R(k)(kΩ/Λ² + 1/Λ + ν + 2v̄/Λ + G_A/Λ²), max at k = 290)
| # | step | loss | fix | C_TA(k) |
|---|---|---|---|---|
| T1 | route (i) keeps λu_t = ikΩu_t | kΩ/Λ² grows with k | 79 route (ii) (PROVED there) | 97.6 → 39.8 (sup at k = 0) |
| T2 | ‖∇·F‖ ≤ 2v̄‖∇u‖ + G_A‖u‖ | ×2 on the largest term | 87-F | → **27.6** |
| T3 | ramp terms (u∂₁χ, ∇χ·∇u, u/r, δ₉₈, δ₉₉) charged with Λ_R over the whole collar [98,100] (292.5) | they live on A = [98,99] | Λ_R(A) = 182.8 (`collar2_ramp`, k = 0) | → **23.5** (k = 0) |
| T4 | floor: F-transport Λ_R v̄/Λ = 12.1, circles 2.3, Laplace 0.9 | plug-in v̄ and global Poincaré Λ_P | — | 23.5 is the per-harmonic floor with these inputs |
| T5 | **aggregation ℓ²_k (tail, 47) → ℓ¹(1+\|k\|) (SPLIT low range)** | √Σ_{\|k\|<290}((1+\|k\|)C(k))²: **×390** | not a collar estimate (§4) | **1.07e4** |

**Collar width and cutoff (T3 lever, `collar2_edges.log` [1b]).** Moving the ramp outward (support [99,100], [99.5,100], …) makes C_TA(0) *worse*: 49.8 / 70.5 / 118 (cv = 2). The ramp derivatives grow like 1/d and 1/d², while Λ_R(A) falls only like d^{0.3}. The tail's collar content is controlled only globally (Poincaré), because Hardy from r = 100 gives 2dC_D ≫ 1/Λ. **The current [98,99] ramp is the right one.**

## 2. Proofs

**Lemma 87-G (route (ii) for Ê; the layer cancels) [PROVED].**
*Setting.* Let v ∈ Ê (|k| ≥ K_E) be a velocity-only column (design H: the pressure lives in the P̃ block, so the Ê column carries none). v ∈ H²(D) and div v = 0. v = 0 on r = 100, while ∂_rv ≠ 0 there. Let ṽ be its zero extension, F_v the transport flux (Ū − e₁)⊗v + v⊗(Ū − e₁), and χ 08's ramp (0 for r ≤ 98, linear on [98,99], 1 for r ≥ 99).

*Claim.* On |x| ≥ 100,

  **T[v] = ∇N∗(∇χ·v) + 𝔈_k∗(v∂₁χ − 2ν(∇χ·∇)v − νvΔχ + χ∇·F_v),**

with Δχ = 1_A/r + δ₉₈ − δ₉₉. This expression contains no single layer on r = 100, no Δv and no iΩkv.

*Proof.*
1. Lemma 3′ (66 §3.1, and 78 §6 for Ê) says T[v] = −𝔈_k∗f on |x| ≥ 100. Here f := χ·[(λ + ∂₁ − νΔ)ṽ − ∇·F̃_v] in the sense of distributions. 78 writes f as the pointwise part χR_g plus the layer ν(∂_rv)δ_{r=100}, which comes from −νΔ acting on the jump of ∂_rṽ. f is exactly that sum.
2. Near r = 100 we have χ ≡ 1, so χ is smooth wherever ṽ is singular. ṽ is smooth wherever χ has kinks (r = 98, 99). The Leibniz rule therefore holds distributionally:
   χ(λ + ∂₁ − νΔ)ṽ = (λ + ∂₁ − νΔ)(χṽ) − [ṽ∂₁χ − 2ν(∇χ·∇)ṽ − νṽΔχ].
   No term of the bracket charges r = 100.
3. ṽ is continuous across r = 100 (v = 0 there). Hence F̃_v has no jump, ∇·F̃_v has no layer, and χ∇·F̃_v = χ∇·F_v·1_{r<100}.
4. The symbol identity (λ + iξ₁ + ν|ξ|²)𝔈̂_k = P̂ gives 𝔈_k∗((λ + ∂₁ − νΔ)g) = Pg for every compactly supported distribution g. Take g = χṽ ∈ H¹, which has compact support.
5. On |x| ≥ 100, g = 0, and Pg = g − ∇Δ⁻¹div g = −∇N∗(div g). The field g is continuous, so div g = ∇χ·v (using div v = 0) carries no layer.
6. Substituting 2–5 into T = −𝔈_k∗f gives the claim. The layer ν(∂_rv)δ₁₀₀ in f is exactly the layer contained in −νΔ(χṽ), and step 4 absorbs it. ∎

*Bound.* Use ‖v‖_{L²(C_ρ)} ≤ √(100 − ρ)‖∇v‖ (from v(100) = 0) and |(a·∇)v + (v·∇)a| ≤ |a||∇v| + |∇a||v| (87-F). Then

  W|T[v]| ≤ Λ_R(k)(v̄‖∇v‖ + G_A‖v‖) + Λ_R^A(k)(‖v‖ + 2ν‖∇v‖ + ν‖v‖/98) + νΛ_c(k)(√2 + 1)‖∇v‖ + Λ_h‖v‖,

with all norms on the collar. Only levels 0 and 1 of v enter.

**Lemma 87-F (transport coefficient) [PROVED].** For a := Ū − e₁ with div a = 0 and div v = 0: ∂_j(a_jv_i + v_ja_i) = (a·∇)v_i + (v·∇)a_i. Hence |∇·F_v| ≤ v̄|∇v| + G_A|v| pointwise. 79 used 2v̄. The same holds for the tail column. ∎

**Lemma 87-N (own energy-norm slot for Ê) [PROVED as bookkeeping].**
- Norm the Ê component of X by ‖v‖_𝔤 := ‖w P L_gg v‖_{Y_E} (the graph norm).
- Then ‖w∇v‖ ≤ y‖v‖_𝔤 and ‖wv‖ ≤ z‖v‖_𝔤, where x_A, y, z are 78 §2.3's exact ellipsoid maxima (operator constants; float).
- In this slot (Σ̂⁻¹)_gg costs 1/(1 − s_gc) in place of Γ̂_E.
- The price: every row that 78 wrote with a₀, a₁, a₂ or c_∞ must be rewritten with the responses. That covers the §7 Lip rows and ℓ_tg^g (ℓ^Y_tg already uses them), and it is **not done here**.

**Lemma 87-X (absorbing e into the Schur elimination) [PROVED; no gain].**
- Enlarge S from 78 §4.1 to S = (c, e, ℓ, P̃) and eliminate T̂ exactly: A = [[B + BL_{ST̂}Σ̂⁻¹L_{T̂S}B, −BL_{ST̂}Σ̂⁻¹], [−Σ̂⁻¹L_{T̂S}B, Σ̂⁻¹]].
- Then I − AL has zero T̂ columns, **so e←t and e←g vanish identically**. This is the referee's re-derivation of 78 §4.1 with S enlarged.
- The e-row of the c-columns, however, becomes (BL_{ST̂}Σ̂⁻¹L_{T̂c}R)_e ≈ ε(C_TA A_t + E_x A_g), and A's (e, T̂) block has norm ≈ C_TA g_T d.
- The Z₀ cycle c→e→c then has weight ε(C_TA A_t + E_x A_g)z_ce. That is the old cycle c→t→e→c (εA_t·C_TA·z_ce). **The Perron root is unchanged.** The only change is that θ_T no longer inflates the (T, ·) rows of ‖A‖.
- A slot split e = e_c ⊕ e_T (tail image in its own weighted-ℓ² slot) likewise multiplies the forward and reverse costs: 683 × r_c(24.1) = 1.6e4 ≥ 1.07e4. **The binding quantity is the composite c←t through the exterior, ‖diag(z_ce(k)C_TA(k))‖_{ℓ²→ℓ¹(1+|k|)}, not C_TA alone.**

## 3. Numbers (`collar2_split.log`)

**e←g under SPLIT: sup_{k≥290}(1+k)E(k), with the per-harmonic g-norm design of 78/83 (q ≈ 0.744, λ ≈ 1.0e-4).** Beyond k = 400, Λ_R is extrapolated as k^{-½} (79 fit, IND).

| α | A_g | route (ii), g-norm | same with 78's (cancelled) layer | own energy slot |
|---|---|---|---|---|
| ½ | 63.9 | 688 (grid sandwich; the point values are 612 at k = 290 and 610 at k = 564) | 2.75e4 | — |
| ¾ | 278 | 166 | 5.2e3 | — |
| **1** | 1201 | **40.2** (k = 290; the F-term is 69%) | 1.24e3 | **5.29** (k = 290); 3.15 / 1.78 / 0.94 / 0.42 / 0.16 at k = 400 / 600 / 1e3 / 2e3 / 5e3 |

**e←t:** per-harmonic C(k) (cv = 1) = 27.6, 22.9, 20.8, 16.1, 10.8, 7.1, 5.0, 3.8, 3.0, 2.4 at k = 0, 1, 2, 4, 8, 16, 32, 64, 128, 256; 23.5 at k = 0 with the sub-collar ramp.

| slot for the tail image | C_TA |
|---|---|
| SPLIT ℓ¹(1+\|k\|), \|k\| < 290 | **1.07e4** (83: 1.61e4) |
| weighted ℓ², s = 1 / ¾ / 0 (per-harmonic sup) | 683 / 166 / 27.6 (each pays the reverse r_c, Lemma 87-X) |
| composite with z_ce(k) ∝ (1+k)^{-β}, β = ½ / ¾ / 1 / 1.5 | 841 / 269 / **110** / 47 (× z_ce(0)) |

## 4. Why C_TA ≲ 10 is not reachable by collar estimates
- The per-harmonic floor is 23.5. Its largest term is Λ_R v̄/Λ_P = 12.1, and the kernel term Λ_R ≈ 292 carries the exterior weight W ≈ 144 at the collar.
- Under SPLIT, any per-harmonic bound is multiplied by (Σ_{|k|<290}(1+|k|)²C(k)²/C(0)²)^{½} ≈ 390, because the tail norm is unweighted ℓ²_k (47) and the low exterior range is ℓ¹(1+|k|) (83, forced by r_c = 1). Getting to 10 would need per-harmonic C ≲ 0.03.
- **No collar-width, cutoff or kernel improvement reaches that** (§1.2 T3–T4).

## 5. Effect on Z₀ (83's 5×5 Perron, α = 1, K_E = 290, A_c/A_t/A_g from `extn_scan.json`)

| (C_TA, E_x) | Perron at ε = 1e-6 | ε* (Perron = 1) |
|---|---|---|
| 83: (1.61e4, 5.29e3) | 0.916 | 1.4e-6 |
| 87 C_TA only: (1.07e4, 5.29e3) | 0.873 | 1.7e-6 |
| **87: (1.07e4, 40.2 g-norm / 5.29 energy slot)** | **0.733 / 0.732** | **4.2e-6** |
| C_TA = 1e3 / 300 / 100 / 10 / 0 (E_x = 5.29) | 0.497 / 0.438 / 0.410 / 0.393 / 0.391 | 3.4e-5 / 7.2e-5 / **1.0e-4** / 1.3e-4 / 1.3e-4 |

**The real target is C_TA ≲ 100, not 10.** Below 100 the ε threshold saturates at about 1.3e-4, where the (l, g, c) placeholders bind. E_x is already harmless at 40, and the 5.3 of the energy slot only matters for Z₂.

## 6. Status

| item | status | evidence |
|---|---|---|
| e←g: remove layer, Δv, a₂, kΩv (Lemma 87-G) | **CLOSED (PROVED)** | §2 |
| transport coefficient v̄ (87-F) | **CLOSED (PROVED)** | §2 |
| e←g value ≲ 10 | **REDUCED**: 5.29 under SPLIT α = 1 in the own energy slot; 40.2 in 78's g-norm. Float kernels, collar plug-ins, and Λ_R extrapolated beyond k = 400 | §3, `collar2_split.log` |
| energy-slot re-plumbing of the Ê Lip rows / ℓ_tg^g (87-N) | OPEN (bookkeeping, not done) | §2 |
| e←t per harmonic | REDUCED 97.6 → 23.5 (IND); ≲ 10 not reached | §1.2 |
| e←t under SPLIT | **OPEN, structural**: 1.07e4. The Z₀ requirement is ≲ 100 | §§4–5 |
| absorbing into the core / Schur (87-X) | CLOSED (PROVED): the edges vanish but the Perron root is invariant, so there is no gain | §2 |
| arb certification | NOT DONE: everything rests on 79's float Λ_R(k), Λ_c(k) and the plug-ins v̄, G_A | — |

**Minimal missing inputs.**
- **(a)** z_ce(k) per harmonic. With decay ≥ (1+|k|)^{-1}, the composite c←e←t is ≤ 110·z_ce(0) and ε* ≈ 1e-4. Otherwise ε* = 4.2e-6.
- **(b)** A C-R Λ_R(k) and Λ_c(k) (79 §1 path), and certified collar sups v̄ and G_A of Ū.

## 7. Self-referee
- **87-G assumes the Ê column carries no pressure.** If design H attaches a pressure extension p̃ to Ê, the term 𝔈∗(p̃∇χ) is added (supported on A). It is bounded by Λ_R^A‖p̃‖_{L²(A)}, which is again level ≤ 1 via the Q_D block. Not computed. The referee accepted the same hypothesis for the tail column (79).
- **G_A and v̄ are plug-ins (66/79), not certified.** The F-term is linear in v̄ and dominates both edges.
- **The energy-slot value 5.29 is the sampled sup** at k ∈ {290, 400, 600, 1e3, 2e3, 5e3}. It decreases monotonically on the samples; there is no cell-wise sandwich. The g-norm sup uses a sandwich on a 60-point geometric grid.
- **The Perron numbers use 83's placeholders** (z_ce = z_ec = 0.05, L_ℓg = 0.1, …). The "≲ 100 suffices" conclusion inherits them.
- **78 NK what-if** (`collar2_edges.log` [3], per-harmonic frame, not SPLIT): even with the new C_TA = 39.8 and E_x = 8.96, only θ_e-free P5 passes (target 1.6e-12). This frame is superseded by 83.
