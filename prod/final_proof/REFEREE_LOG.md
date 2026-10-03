# Referee log

## 2026-09-26 (session referee pass)

### Accepted
- **FreeFEM force.** Cd = −∮σN, with N outward from the fluid; the normalisation is ½ρU²d = 1.
- **ψ solve in export.edp.** ∂ₙψ = −u₂Nₓ + u₁N_y on the outer boundary, ψ = 0 on the cylinder. The weak-form signs are correct.
- **Proof-model conventions.** ψ = y(1 − 1/r²) satisfies G to 1.5e-8 at N = 72. The advection sign (1/r²)(ψ_θω_ξ − ψ_ξω_θ) matches u = ψ_y, and the time convention τ = Ωt matches.
- **Snapshot indexing.** The times are exact multiples of dt, and the count is 121.
- **Re = 65 re-certification patch.** With env unset, it reproduces Re = 50 exactly (A = 2.14392041748147).
- **R₀ scan.** Summarised in 03.

### Corrected / withdrawn
- **"k₀ ≈ 50–55" is WITHDRAWN.**
  - It used an overstated wall vorticity (~8; the radius-unit value is ~2–2.5).
  - It was proved around the mean flow only, but the operator linearises around the time-periodic x̄.
  - Replaced by 04 Lemma T, which uses the time-Hilbert pairing and sups over 𝒟 × 𝕋, giving k₀ ≈ 25–30 INDICATIVE.
- **"~10× better conditioning at Re = 65" is DOWNGRADED to a heuristic.** Landau saturation at 2σᵣ holds only near onset. To be measured (ffgaps.py) and then certified (N5.1).
- **Run C's pass window is widened to St 0.163–0.170**, because of the 5% blockage.
- **Hardy-layer refinement of Lemma T: examined and rejected as a gain.** The strain just outside the wall layer is still O(1) (potential-flow shoulders).

### Referee check of Lemma T (04)
Each step was checked:
- H is skew, isometric on range Q, and commutes with P and ∇.
- The viscous term vanishes in the Hilbert pairing.
- P drops out because Hu is divergence-free and vanishes on the wall.
- The quadratic solve in √x was re-derived.

Verdict: **PROVED in L²**. The conversion to X (B4) is still pending.

### Flags for the next session
1. N4-k0 is RESOLVED as a split, not a contradiction:
   - LIP_K0_RESOLUTION (later, 14:35) dissolves the EXTERIOR term.
   - ASM §12's OPEN item is the INTERIOR j=0,k=0 monomial, which LIP does not touch.
   - It stays OPEN and BLOCKING as leaf N4-k0i.
2. The drag-row formula against C_d. Check it with ff2seed on run D.

### 06 L1-int (2026-09-26)
- **L1 reclassified** from OPEN/BLOCKING to PROVED, with a finite coefficient κ_R = √((1+R)(1+2R)) = 142.48 at R = 100. The proof is geometric: W is bounded on the bounded disc.
- **Budget consequence.** The residual target tightens to about 1.7e-10. This uses the INDICATIVE ‖A‖ ≈ 3.2e3.
- **New leaf N4-k0a.** The k = 0 quadratic term outside r = 100 and away from the far wake is not covered by 06 or by LIP. It must be posed in the exterior DtN leaf.

### x̄-free sweep (2026-09-26)
- **T2 is found already written and refereed** (ASM_T2REG). Its only gap is §3.4(c), u → e₁ at k = 0, which is the same leaf as N4-k0a.
- **B4** is an explicit function of ν and the orbit sups (B_REDUCTION round 2). Nothing to re-certify before x̄.
- **06 optimism withdrawn.** The sector vorticity weight fails with an accumulation loss of √(r/ν), from the heat-kernel integral ∫|∇Φ| ≈ 2√(ρ/(πν)).
- **N4-k0a is the only remaining x̄-free leaf.** Candidate route: Farwig anisotropic velocity weights.

### 07 exterior k=0 in velocity form (2026-09-26)
- **Diagnosis.** The obstruction is the vorticity-flux data class: the Lamb vector is a non-divergence forcing, which gives an O(1) wake-axis velocity (N57V). Momentum flux ∇·(v⊗v) avoids it.
- **Status of the pieces.**
  - Lemma Q: PROVED.
  - Lemma C: the model constant stays bounded, ≈ 10.9 at L = 1e4 and converging, with a grid check. INDICATIVE, and the analytic plan is outlined.
  - Lemma E: INDICATIVE.
- **New flag C3.** The linear coupling to x̄'s own Oseenlet, v̄⊗v + v⊗v̄, is O(1), not small. It must sit inside the inverse.
- **Verdict:** ROUTE ACCEPTED, with sub-items C1 and C2 (x̄-free) and C3 (needs x̄).

### 07 §6 C1/C2 (2026-09-26)
- **Explicit 2-D Oseen tensor.** Derived, and checked divergence-free to 1e-10.
- **Constants** (INDICATIVE, float quadrature): c_E = 8.35, c₀ = 0.175, and the direct inverse bound C_lin ≈ 15.7. The wake-axis values saturate: 13.5, 15.2, 15.65, 15.60.
- **Accepted as strong numerical evidence**, not a proof. For COMPUTED-RIGOROUS, arb quadrature with the asymptotic tail is still needed.

### C2a certificate (2026-09-26)
- **c_E ≤ 8.40 is COMPUTED-RIGOROUS** (branch and bound on 1 ≤ r ≤ 1e4, with a compactified tail ≤ 4.646). The inputs are DLMF 10.40(ii) and arb ball arithmetic.
- **Minor.** The w ≥ 7 tail coefficients were rounded to 30 digits (terms of size ~e^{-49}). Fix by compiling the coefficients exactly.
- **Remaining x̄-free items:** c₀ (the |z| < 1 local constant) and the Lemma C sup-over-x.

### 07 §8 Lemma C (2026-09-26)
- **PROVED** analytically: C_c ≤ 266.5. The ingredients are subadditivity of s, the exact circle average, the parabola bound and Lorentzian integrals.
- **Honest cost.** It is 24× looser than the float value (≈ 11), so the rigorous exterior inverse bound is ≈ 2.2e3 plus the local term.
- **Next.** Certify c₀ analytically (the Stokeslet limit plus a remainder). Sharpen C_c only if the Z-budget requires it.

### 07 §9 (2026-09-26)
- **c₀ ≤ 0.20 certified.** Exact form on [0.1, 1]; small-r cancellation form on (0, 0.1].
- **§7 tail coefficients now exact.**
- **Rigorous exterior inverse ≤ 2.49e3.** It is 160× loose against the float value (15.7).
- **All x̄-free items are now closed or certified.** What remains is sharpening, which is budget-dependent.

### Full-corpus referee pass (2026-09-26, three independent referees)
- **The final_proof certificates were reproduced and spot-checked.**
  - c_E ≤ 8.40: ACCEPT.
  - Lemma C: ACCEPT.
  - Oseen tensor: ACCEPT.
  - c₀ ≤ 0.20: ACCEPT-WITH-NOTES. Pad x₀ downward by 1e-15; compare against the target in arb, not float; the margin is zero at 4 digits.
  - Lemma T: ACCEPT-WITH-NOTES (surjectivity; the sign convention of H).
- **REJECTED as labelled: 07 §9 '‖Oseen⁻¹‖_{ext} ≤ 2.49e3'.** It is a whole-plane bound only. The boundary potential is missing, and C3 makes Oseen-about-e₁ the wrong operator. Relabelled. My earlier line 'all x̄-free items closed' was FALSE; it is retracted here.
- **06:** the factor-2 convention (target 8.5e-11), the Y0 localisation, and the mass/Hölder components.
- **New gaps** are recorded in 02: EXT-BDRY, N4-Ω, WHC, ANNULUS, IFACE-ROWS, B4-wall, T-surj, T2-readG, GALDI, RERUN-65.
- **Superseded** (35 documents): mid_k0F*/Fx*/k0grad/cylcorr*/k0envk/EXT_DEBYE×2/lamb(optional)/N57/K0PLAN/G0LB, ASM_BOUT/ETACOUP*/EXT_BUDGET/PSI_ROW_NORM, MID_COER_SCHUR/HW_FULL/schurk/tailmw/kpin/vtmono/vtrace/bmir, wxi, wk2, h1acc, MACHINERY.

### Attack round 2026-09-27 (four agents, each self-refereed; not yet cross-refereed)
- **08 EXT-BDRY:** closed in overlap form, constants 25 / 19.5.
- **09:** T-surj proved. The B4 gap is enlarged, and a new blocking x̄-free obstruction NORM-a₁ was found. The T2 reading is decided: the code is reading D, and the theorem needs G.
- **10:** aliasing confirmed; N4-Ω is real under reading D.
- **11 WHC:** no contraction is needed (Gronwall), R₀ = 300 recommended.
- **Architectural decision pending:** ARCH-E (F on the whole exterior). Both 09 and 10 recommend it independently.
- **Caveats:** the agents' claims have NOT yet been cross-refereed. 10's flux-term sign was not checked against Theorem M. 11 uses float Hermite N = 20 with no convergence check. 08's B&B is float-interval, not arb.

### 2026-09-27b cross-referee of 12 (NORM-a₁) and 13 (B4 L∞)
- **Spot checks reproduced:** c_M = 13.41, μ₁ ≈ 1481–1487, N₀, N₁, K*, q(26). Submultiplicativity holds for W with c_w = 1.
- **Consistency:**
  - **Exterior:** 12's velocity norm is 13's e-row, so the two agree.
  - **Interior:** 12 kept the d-row, which is invalid by 13 S2. The interior must switch to e + d½.
- **Proposed unified norm:**
  - **X_ext** = Σρ^|k|(1+|k|)sup W|v_k|.
  - **X_int** = R-b at k = 0, plus e = Σρ^|k||k|(sup+[·]_α)w_u|u_k|, plus d½ = Σρ^|k||k|^{1/2} sup w|ω_k|.
  - **Y_ext** = Σρ^|k|(1+|k|)·inf(sup W²|G_k| + sup W|m_k|).
  - **Y_int** = Σρ^|k|·[pointwise part + C^α flux part], with the Ω-term in flux form.
  - **Transmission rows:** weak (conormal).
- **Dominant x̄-free gap:** the tail window up to ~1e3 on both the interior and exterior sides.

### 2026-09-27c referee of 14–17 (adversarial, one referee)
Reruns (<60 s each): `N01_mu_cert.py` μ̄₁ = 1842.874137 ± 4e-15 (Ω = 0.45), μ̄₄₄ ≤ 7.76052, crude bound k ≥ 45 ≤ 321.506; N₁ at h = 2e-3 ∈ [2.38911, 2.39112]. All match 17. WHC logs `whc_N20/40` reproduce 17 §3's R = 300 rows.

**15 (unified norm)**
- I-1 row change e + d½, monomial table: **ACCEPT-WITH-NOTES.** Recount: Y0 (e₀,a₀)κ_R + (d½,e); Y1 (e₀,e),(a₀,b),(e,b),(c,e); ext (v,v) diag + (c,v) ⇒ 2κ_R+2+8+2+2 = 2κ_R+14 = 298.96, κ_R = √(101·201) = 142.48. No missing interior monomial found. Note: the Hölder-free Y0 is legitimate only if A delivers e₀'s C^α from a sup-flux datum (∇Δ⁻¹∇· of L^∞ is log-Lipschitz, so ω₀ is Hölder). That is an A-side constant and it is OPEN.
- "Factor ½ because F is quadratic": **ACCEPT.** T(x̄+h)−x̄ = −AF(x̄) + (I−ADF(x̄))h − ½AD²F[h,h] is exact. p(1/Z₂) < 0 iff 2Z₂Y₀ < 1, and any r ∈ (r₀, 1/Z₂) gives both invariance and contraction. 5.7e-11 / 1.15e-10 re-evaluated.
- I-2 "unified X/Y, CLOSED": **REJECT-AS-LABELLED.** 298.96 is Lip only for 15's own architecture: a sharp domain split, linear transmission rows, no n_v, no collar weight. 16 adopts a different one: 08's nonlocal T with overlap χF, n_v ∈ X_int, a Bernoulli P-REC with a quadratic monomial ≈ 2.6e2 (≈ +5.2e2 to Lip), and ϖ_k. So 15 and 16 do NOT use the same X/Y, and Lip ranges between 298.96 and ≈ 8.2e2 depending on the choice. New item ARCH-RECON.
- I-3a ∇χ·G: **ACCEPT-WITH-NOTES.** Moving it to A is a legitimate relocation, not an unbounded cost hidden by relabelling, because F has no cut-off. The single layer with L^∞ density is a bounded datum for Δ⁻¹-type inverses; its constant is OPEN. It conflicts with 16 §2, which uses 08's smooth χ (G = χF − 2νv⊗∇χ); 15 says "do not smooth". This is part of ARCH-RECON.
- I-3b gluing: **ACCEPT-WITH-NOTES** (Lip only, and conditional on the transmission design). I-3c mass/Hölder: **ACCEPT.** H4 C_R,α (whole plane): **ACCEPT-WITH-NOTES**. Term 4 was checked; it is not load-bearing.

**16**
- N4-k0a closed by citation: **ACCEPT-WITH-NOTES.** 07 Lemma Q is pointwise with no domain restriction, so it covers 100<r<200 and x₁<R₀ in 15's Y_ext and in 16's. The n_v row is NOT in 15's X, which gives a coefficient of 20301 without it; this goes to ARCH-RECON. The inverse rests on 08 constants that are not yet arb (see 17 §2) and on C3 (List II).
- T2 §3.4(c): **ACCEPT.**
- EXT-BDRY-k: **ACCEPT-WITH-NOTES.** The structure is PROVED; c_M0, J, C_ζ and C_P are float.
- P-REC: **ACCEPT-WITH-NOTES** in form. Its quadratic monomial contradicts 15 §2.3 ("Bernoulli part NOT used", transmission Lip 0); see ARCH-RECON. The k=0 wall-flux row c₀ = 0 in spec_core is unverified.
- IFACE-REG "no interface constant left": **REJECT-AS-LABELLED → REDUCED.** ϖ_k changes X/Y. 16 claims "same ϖ, coefficient 1", but 15's rows 4/5 put b (ϖ²) into the pointwise slot, so the Y weights per slot must be specified and checked. The ϖ-weighted Schauder constant is OPEN.
- G3: **ACCEPT-WITH-NOTES.** The exact disc multiplier is fine. The |R_n−κ₀| bound and the K-ratio ≤ 1 are float/point-arb. The drift-in-layer is OPEN, and the n=0 log mode is a choice.

**14 Lemma GP: ACCEPT-WITH-NOTES as a REDUCTION, not a closure.**
- The identity is exact.
- The remainder is bounded by G₀M₂/(|k|Ω) in the same sup-w |k|^{1/2} row, and I checked this. W is submultiplicative with c_w = 1 (both 1+|x| and 1+s are subadditive).
- q(K) is proved modulo the monotonicity of M_i in γ (NUM) and float M_i.
- Gaps:
  - tables are for w = 1 or (1+|z|)³, not W;
  - the OUTER cut-off at r ≈ 100 is untreated: R3 handles only the wall, and 15's d½ lives on D, not R², while its commutator needs ∇ω exactly where 16's ϖ² kills b;
  - existence is only SKETCHED.
- The exterior "may close at k₀" is properly unclaimed.

**17: ACCEPT.**
- N₀, N₁ and μ̄_k are COMPUTED-RIGOROUS, reproduced above.
- Note: `cert/N01_mu_cert.log` is STALE. It still shows the buggy crude bound 160.753, and its "sup ≤" line is a max over the chunk only. Regenerate it.
- 08 arb excess 1e-4: ACCEPT (08 is not yet an arb fact).
- c_M NOT CERTIFIED: ACCEPT as labelled.
- WHC non-convergence for k ≥ 2: ACCEPT (reproduced, plausible).
- Parity typo, RERUN: ACCEPT. 10 A.2: ACCEPT-WITH-NOTES (the ψ convention in spec_core is unchecked).

## 2026-09-27d referee of 18–22

Reruns done here (each < 60 s):
- `cert/cM2_arb.py c0 0.21` on chunk [0,1): CERTIFIED ≤ 0.20994, 157 boxes, 5 s. On chunk [22,40): CERTIFIED ≤ 0.21000, 758 boxes, 27 s. These reproduce 22 §1.2.
- `scripts/g3_bessel_cert.py`: ALL PASS. B_{3/4} = 8.81880913…, B_{0.9} = 6.20066505…
- By hand: Riccati, recurrence and bootstrap algebra of 21 §3.1–3.2; Lip sum of 18 §3; parity of 21 §1.2; the Lip/residual arithmetic below.

### 18 ARCH-RECON
- **Design H choice: ACCEPT-WITH-NOTES.** Moving P̃ into X and C_P into A is legitimate. "‖A_H‖ ≈ ‖A_16‖" is argued, not proved (S7).
- **Lip = 303.67: REJECT-AS-LABELLED.**
  - The arithmetic holds for 18's own X/Y. One note: the closed form printed in §0, 2κ_R + 18 + 5.5/√99, is wrong; the correct form is 2κ_R + 18 + 7/√99. The number 303.67 itself is right.
  - The label is the problem. With 18's weights (b = ϖ²W²|∇ω|, m-slot weight W), 20 F1 shows the m→b block of A costs κ_R ≈ 142 extra. I checked the bump example at x = (−99, 0) and accept it.
  - So the pair (18's X/Y, bounded A) does not exist at the claimed size.
  - Re-weighting b to ϖ²W|∇ω| changes row 4 from 2 to 2κ_R (W²|u₀||∇ω| ≤ κ_R·a₀·b_W). Row 5 stays at 2.
  - **Reconciled Lip_H = 303.67 − 2 + 2κ_R = 586.6.** This is 20's 582 transported to design H. With the σ_b rescale, the whole b-dependent part scales by 1/σ_b.
- **Residual 1.13e-10: REJECT-AS-LABELLED.**
  - That target used ‖A‖ = 3.82e3, which is now 3.88e3 by 22 (c_M 13.60, c₀_M 0.21), and it is not the max block (20 F2).
  - The honest statement: ‖F(x̄)‖_Y < 1/(2·Lip·‖A‖²), which **cannot be fixed until the core blocks and the wall layer are known**.
  - Planning bracket with Lip = 587:
    - 5.7e-11 at ‖A‖ = 3.88e3;
    - 8.5e-12 at 1e4;
    - 2.6e-12 at 1.8e4 (the crude G→b block).
  - **Working target ≤ 1e-12** until List II #3 is done.
- **IFACE-REG F-side "CLOSED": ACCEPT-WITH-NOTES.** Every quadratic monomial is velocity-level on [99, 100] and bounded. A-side (a)–(d) remain OPEN, correctly labelled.

### 19 TAIL GP2
- **§1 W-majorant: ACCEPT.**
- **§4.1 sup over γ replacing monotonicity: ACCEPT.**
  - γ_k ≤ γ_K and ℓ_k ≤ ℓ_K for k ≥ K, and the prefactors decrease, so q(k) ≤ q̂(K) with no monotonicity needed.
  - `tail_gp2_cert.py` covers c ∈ [0, c_K], c_K = C₀/(2√(νKΩ)), which I checked.
- **§4.4 enclosures: ACCEPT-WITH-NOTES.** They are C-R only at the assumed sups and at 2 values of K. python-flint defect handled. An independent re-implementation is advised.
- **§3 existence by continuity: ACCEPT-WITH-NOTES.**
  - The graph-space setting and the τ-uniform a-priori bound (τ scales C₀, C_osc and γ ⊂ [0, γ_K]) are correct.
  - Note: Y_K here uses weight W on f and G, while 15/18 Y1 uses W². That is fine because W² data imply W data, but the tail block's constants D_pt and D_fl are then for weaker data and must be stated in 18's ϖ-weighted slots (see compatibility).
- **§2 exterior collar: REJECT-AS-LABELLED (incompatible with design H).**
  - It assumes 15's rows [ω] = 0 and [ν∂_nω] = 0 and a glued vorticity across Γ.
  - Design H drops those rows (16 §4.1 proved them uncontrollable), and X_ext has no vorticity, so Ξ has no home.
  - The idea that survives is 19 §3.3: A_tail is a parametrix and the cut mismatch goes to Z₀.

### 20 INTERIOR INVERSE
- **F1: ACCEPT.** It forces the re-weighting above.
- **F2** (b-from-flux is O(1/ν)): **ACCEPT** in order; the constants are crude.
- **F3** (α > ½; take α = ¾): **ACCEPT.**
- **W-sup, W-Höl, LL: ACCEPT-WITH-NOTES** (formulas). The D-integrals come from 130 float sample points (INDICATIVE).
- **Parametrix / reflection design: ACCEPT-WITH-NOTES.**
  - R2 (div-free extension of m via the stream function, E_α possibly ×2) is unresolved.
  - "ϖ collar NOT NEEDED" is **REJECT-AS-LABELLED**. 18's Y1 carries ϖ², ϖ and ϖ^{1+α} weights on the data, so data may blow up like (100−r)^{-2} at r = 100. 20's constants are for unweighted data, so they do not apply to 18's Y. The needed estimate is the ϖ-weighted (GT |·|*) one that 20 §2.1 only sketches.
- **§4.2 ω₀ Hölder (35.6 / 168): ACCEPT-WITH-NOTES.** I checked the P1 fixed point: C_Uρ/ν = ¼ gives M ≤ 4S + ½M. The wall strip is OPEN.

### Compatibility of 18 ϖ, 19 exterior collar, and 20 reflection at r = 100
**NOT compatible as written.**
- 18 uses the interior collar ϖ = min(1, 100−r) in Y, plus velocity-only transmission.
- 19 uses an exterior collar that needs vorticity transmission.
- 20 uses reflection with unweighted data.

**Reconciled design (binding from now on):**
- (i) Keep 18's ϖ in X and Y.
- (ii) Both the interior block of A (20) and the tail block (19 §3) are parametrices built on R² from the ϖ-weighted data, extended by reflection or by zero.
- (iii) Their outputs are measured with ϖ weights on D. This needs one ϖ-weighted local Schauder/Lemma-GP estimate: 18 (a) = 20 §2.1.
- (iv) The whole r ≈ 100 mismatch, for interior and tail alike, is **one** Z₀ transmission entry, Z₀^{Γ}. It needs x̄ and the T-row of 08/18.
- 19 §2's c_Γ·Ξ accounting is withdrawn.

### 21 BDRY / G3 / constants
- **|R_n − κ₀| ≤ 2(|n|+1): ACCEPT-WITH-NOTES.**
  - (Rec) and (Ric), zR′ = R² − 2mR − z², are re-derived and correct.
  - The g-equation s g′ = 2zg + (g+p)(g+½−m) checks: the z-coefficient 2p − 2m − 1 = 0.
  - The bounded-solution / no-gap-jump argument is valid, since G is finite by (Asy) and the gap widens in s.
  - Note: for n = 0, p = −½, so (G+p) must read (G+|p|). R₀ is in fact handled via z²/R₁, so nothing breaks.
  - The §3.3 disc induction constants (1.0534, 3.1804, …) were not re-derived line by line. The float slack grid (min 1.7e-4) is consistent.
  - The cert reproduces (ALL PASS).
- **K-ratio ≤ exp(−(√2/3)|κ₀|(r−1)): ACCEPT.**
- **B_α: ACCEPT.**
- **C_P ≤ 132.15: ACCEPT-WITH-NOTES** (not rerun here; the monotonicity in θ of W and 1/W was checked).
- **Crude J-family: ACCEPT** as proved-but-unusable.
- **c₀ = 0 via Fix(S): ACCEPT-WITH-NOTES.**
  - S(x₁, x₂, t) = (x₁, −x₂, t+T/2) is the correct space-time symmetry of the von Kármán orbit. It is reflection plus half-period shift, **not** pure reflection. Shedding breaks the pure reflection but preserves S, and the Hopf orbit from the symmetric wake is S-invariant.
  - Vorticity is a pseudo-scalar, so ω(x₁, −x₂, t+T/2) = −ω(x₁, x₂, t). This gives ω_k(r, −θ) = −(−1)^k ω_k(r, θ): k even is odd in θ, and k odd is even in θ. So k = 0 is odd, and c₀ ≡ 0 on Fix(S). **Parity statement correct.**
  - Posing NK on Fix(S) is legitimate for **existence of an S-symmetric orbit**. Uniqueness is only within Fix(S); 00_THEOREM must say so.
  - Obligations:
    - (a) the certificate unknowns are `indep_modes`;
    - (b) F, A and the phase and drag rows are S-equivariant, i.e. the phase functional must be S-invariant (a time translation commutes with S, but the chosen phase functional must be checked);
    - (c) Fix(S)-invariance of T.
- **Drift-in-layer: ACCEPT as REDUCED.** Note that the INDICATIVE 0.46 supersedes 13 §7's 0.19, and 20 §3.2's Z₀ estimate must use 0.46.

### 22 CERTS2
- **c₀_M ≤ 0.2100: ACCEPT** (2 of 7 chunks reproduced).
- **c_M: ACCEPT as SCRIPT READY.** Lemma FF and the far field 7.625 are ACCEPT-WITH-NOTES; not rerun.
- **08 boxes: ACCEPT** as partial C-R; the pod finishes shell 20 block 0 and shells 21–22.
- **WHC-TR bracket: ACCEPT.**
  - Compressions make μ^N nondecreasing, and strong convergence gives μ^N ↑ μ.
  - I checked the majorant symbols: sup 2/kt and 1/kt.
- **"11's μ₂–μ₆ are 13–43% low": ACCEPT-WITH-NOTES.**
  - Relative to μ^∞ at R = 300, the shortfall is 12.6% (μ₂) to 35% (μ₆). The summary row's "up to 50%" is the ratio μ^∞/μ^{20} − 1 (54%). Mixed convention; the substance is the same.
  - Impact on 11: the Perron root is 0↔1 dominated, and μ₀ is exact while μ₁ is −3%. So the contraction thresholds R₀ ≈ 380/485 shift by a few percent upward: INDICATIVE, not recomputed.
  - Lemma W's G(R₀) and the rowmax terms (k ≥ 2) must be recomputed with `--mu=nys`.
  - 11's numbers were already non-transferable (WHC-NT input direction FAILS, 22 §5.1). That is the binding problem, not N.
- **WHC-NT: ACCEPT** (output direction REDUCED, input FAILS).
- **ψ convention: ACCEPT.**
- **agrp patch: ACCEPT.**
- **N01 regeneration: ACCEPT.**

## 2026-09-27e referee of 23–26

### 25 (wall layer) — REJECT-AS-LABELLED for the Γ_slip conclusion; ACCEPT-WITH-NOTES for c_P and the re-route
- **The ℓ_k^{−α} loss is an artefact of the route, not of the problem.** The loop S_L → F → ω_d → β^d → S_L′ is closed through the *isotropic* whole-plane CZ Hölder seminorm [∇u_d]_α. ω_d lives on scale ℓ_k only in the *normal* direction; β^d is a function of θ alone, and its tangential regularity is set by the angular content of F (i.e. of τ(θ)·ω_L), not by ℓ_k. Measured mode-by-mode (β^d_n from the explicit 1-D radial resolvent), the layer forcing of size ℓGS_L, thickness ℓ, gives |β^d| ≲ ℓ²G S_L/ν = G S_L/(|k|Ω) — the Γ = 0 scaling with an O(1) constant. So "Γ_slip ≳ 1.3e4(|k|Ω/ν)^{3/8}" is PROVED only as "the §3.5 Hölder route loses ℓ^{−α}", not as a property of the wall drift. Relabel §2 "route cost", and 23's "q_k = 0.49, still < 1" line is stale (contradicted by 25 either way; strike).
- **Prefactor arithmetic checked:** 2·8.8188·13.28·61.10·2.9/π = 1.32e4; thresholds kΩ/2.451 = 0.171 (k=1), 4.46 (k=26). OK.
- **Wiener fix (§4.2) is the right route** for |k| ≥ k_w. Notes: (i) U is time-periodic, so τ couples k → k+j as well as n → n+m; the datum is the space–time Wiener norm ‖τ‖_{A(θ,t)}, not a θ-norm; (ii) the O(y²) curvature remainder of U must be carried (it is O(ℓ) relative, fine for k ≥ 26).
- **"In-model shear" does not help here.** Only a θ-constant shear keeps the parametrix Fourier-diagonal (Airy layer λ + i n τ̂₀ y − ν∂²_y). For the cylinder, u_θ ≈ τ(θ)(r−1) with τ odd under θ → −θ (upper/lower halves) and vanishing at stagnation/separation points, so τ̂₀ ≈ 0 (exactly 0 for the S-symmetric time mean) and ‖τ − τ̂₀‖_A ≈ ‖τ‖_A: nothing is gained. A θ-dependent Airy model (local-in-θ, critical layers at y_c = −kΩ/(nτ), degenerate at τ = 0) is a new pseudo-differential parametrix — not quick. **Verdict: Wiener route for k ≥ k_w ≈ ⌈4.9‖τ‖_A/Ω⌉ (q ≤ ½), resolved core for k < k_w.** With ‖τ‖_A ≈ 2–10 this is k_w ≈ 26–120, below K_GP ≈ 287, so it costs nothing extra: the core must be resolved at the wall anyway. Wall drift is NOT fatal; it moves into List II #4 (core) and a new x̄ datum.
- c_P = 3.27 form: ACCEPT (c₁ sweep INDICATIVE, as labelled). §2 "trace constant 4.6e3 / wall block 3.7e6" inherits the same isotropic-Hölder loss: flag as route cost, re-derive in the Wiener/tangential class.

### 24 — ACCEPT-WITH-NOTES
- e-block: root of cθ² + (a−h)θ − b′ = 0 with (a,b′,c,h) = (171, 15.1, 4.37e4, 3.9e3) gives θ* = 0.0892, both branches 4069 = 4.07e3. Reproduced.
- σ* = E/B = 3.634, Lip = 380.6, target 7.93e-11. Reproduced. Minimisation argument correct (σ* independent of L₀, L₁).
- **Arithmetic inconsistency:** L₀ + L₁ = 301.66 + 286.96 = 588.62, not 586.6; 24's "588.6 − 2 = 586.6" subtracts row 5 a second time. Either L₀ = 2κ_R + 14.7 or Lip_H = 588.6. Effect on target ≤ 0.4 %; fix the label.
- "20's e-block too low": ACCEPT (floor h = 3.9e3 at α = ¾ is independent of θ).
- ‖A‖ ≈ 4.07e3: INDICATIVE, excludes wall/core; label is correct. A8 (𝓜⁰ vs 𝓜¹) remains open.

### 23 — ACCEPT-WITH-NOTES
- Rerun (sandbox, 3.3 s): PPL_OM=0.42, k = 1..2: μ̄₁ ≤ 2264.60, μ̄₂ ≤ 576.27. At Ω = 0.45: μ̄₁ ≤ 1842.87. Consistent with monotone decrease.
- Monotonicity proof is correct *provided* every Ω-dependence of the certified U_k enters through α, κ in the stated monotone way (e.g. no |α|, arg α or oscillatory factor); state that explicitly with a line reference to N01_mu_cert.py.
- Group A monotonicity in D: structural, not re-proved — keep as labelled. §3 rescales INDICATIVE, fine.

### 26 — ACCEPT-WITH-NOTES
- Diagnosis correct: with NT odd, an alias k+NT → k carries (−1)^{k+NT} = −(−1)^k, so the half-period shift anticommutes with the aliased part. A 3/2-padded product then truncation to |k| ≤ K commutes with (−1)^k exactly (products preserve k₁+k₂ parity). Fix is correct; the truncated |k| > K product must be carried as a Y-tail/residual term in the certificate.
- A_S = ½(A + SAS): equivariant, ‖A_S‖ ≤ ‖A‖, ‖I − A_S DF(x̄)‖ ≤ Z given S isometric and SDF(x̄)S = DF(x̄). Correct; Z₂ bound needs DF equivariance only on B ∩ Fix(S). Weight invariance check (W depends on r, x₁; ϖ on r) OK; still verify the drag/phase rows' norms are S-invariant.
- Uniqueness restricted to Fix(S): correctly stated.

## 2026-09-27f referee of 27–28

**27_ERRATA_LIP: ACCEPT-WITH-NOTES.**
- Lip recount checked against 18 §3 rows 1–8, T1, T2, P1, P2 (sum 2κ_R + 18 + 7/√99 = 303.67; 18 §0's "5.5/√99" label is wrong, value right, as E1 says). Row 4 → 2κ_R per 20 F1(i) (row 5 unchanged under the b_W bound, consistent with 20 l.231). Lip_H = 4κ_R + 16 + 7/√99 = 586.630. L₁ = 2κ_R + 2 = 286.963, L₀ = 2κ_R + 14.70 = 299.667; σ* = 4069/1120 = 3.633; Lip(σ*) = 378.65; target 7.975e-11. All reproduced. 24's 16.70 error diagnosed correctly (REF 27e option 1). Consistency: 20 F2's 15-design L₀ = 2κ_R + 10 plus H's extra 4.70 gives 14.70 ✓.
- N01_mu_cert.py line numbers 3, 59–60, 65, 66, 69–71, 72, 75, 77, 83–85, 95, 100 all verified. Monotonicity is correct: α = Re√(A² + ikΩ/ν) and κ are increasing in Ω; the integrand is ≥ 0 and depends on Ω only through e^{−κz}; the pref factor goes as α^{−1/2}; the crude tail decreases in y and in 1/Ω. So Ω = 0.42 is the worst endpoint.
- Errata spot-checks: E1, E11 (24 l.19/170), E12 (l.172), E14 (02 l.226 "18.7"), E10 (l.3). All match the sources.
- Note: 20 l.231/366 "4κ_R + 12 = 582" is the design-15 figure. It is not an error, but it could be listed alongside E2 for traceability.

**28_DEALIAS_PATCH: ACCEPT-WITH-NOTES.**
- The patch touches only the wake flux line (−1/+2 at l.327). `patch -p0 --dry-run` and the apply are clean on a temp copy, and the result is byte-identical to scripts/spec_core_patched.py.
- Sandbox, local copies only (path loop stripped): equivariance before 4.770e-8, after 8.981e-15; J·S before 1.306e-6, after 4.944e-11. Band-limited (|k| ≤ K/2, |m| ≤ Np/4) patched − original = 0.0 in both modes; generic 2.77e-8 (seed 2; 28's 4.35e-8 is from its own seed). The symmetrise.py sys.path caveat is confirmed.
- NOTE (required before use in the certificate): 28 itself does not say that the truncated product must be carried in Y. That is recorded only in 02 v6 List item 6 and REF 27e. Also, `prod` pads and truncates in φ as well as τ, so the discarded |m| > (Np−1)/2 part of the flux product is a second Y-tail term. It is not only |k| > K.
No rejection; ledger unchanged.

## 2026-09-27g referee of 29–31

**29_ARB_WALL_INTERIOR: ACCEPT-WITH-NOTES.**
- Rerun (sandbox, 0.2 s): `c1_arb.py 0 2` gives sup c₁ ≤ 2.2119403936 on h ∈ [0,1e-12], tail 0.0861321; matches c1_arb_A.log. B log (boxes 260–528) ≤ 1.78259. c_P = (1+(2.21195/0.75)^{1.6})^{0.625} = 3.26584 ✓ (25's formula, 2/(2−α) = 8/5).
- Oseen k = 26 chunk logs (o26_*) re-summed: mass 4.1463, W² 12.764, grad-W² 18.956 → the printed bounds hold. N-table matches int_inv_arb_N042.log. N monotone in ℓ (W_b increasing) makes Ω = 0.42 worst for N: PROVED. For the Oseen masses it is INDICATIVE, as labelled.
- NOTE (derivation error, harmless): the h ≥ 10 tail uses |N| ≤ (r+1)², but N = (r²+1)u²/2 − h² with u ≤ 2 only gives |N| ≤ 2(r²+1) ≥ (r+1)². The correct bound is 2^{11/4}(h²+2h+2)h^{−15/4}, which is 0.292 at h = 10 and still decreasing. That is < 2.21, so sup c₁ is unchanged. (The float values of c₁ are 0.020 / 0.0066 at h = 10 / 20.) Fix the comment and line 5 of §1.

**30_WALL_WIENER: ACCEPT-WITH-NOTES.**
- W2 re-derived. Multiplying by f̄ and integrating gives −f′(1)/f(1) = P + κ₀²Q, and AM–GM with −n(|f|²)′ gives P ≥ n. Every w = κ₀t has w² ∈ iℝ, so |E_n| is nonincreasing and |g_n| ≤ r^{−|n|}. PROVED ✓.
- W3: r^{−|n|} is harmonic and L g_n = 0, so L(D_n/λ) = r^{−|n|} and D_n(1) = 0 ✓. The shifted-index weight reduction to 1/(|k′|Ω) is correct. τ = ∂_r u_θ = wall vorticity at no-slip, and it must be taken in physical θ because the coupling is a θ-convolution ✓.
- u_r does need ‖∂_θτ‖_A, since û_r carries a factor |m| ✓.
- Rerun `wall_wiener_q.py 0.42` (47 s): the c-table, sup c_θ = 4.357, and k_w = 41/100/198/392 (q ≤ ½) are reproduced. The factor is 2·4.36/Ω = 8.7‖τ‖/Ω ✓. Formulas PROVED and constants INDICATIVE, labels correct.
- NOTE: §6.1 "cannot be Neumann-summed in ANY sup-weighted class" is labelled PROVED, but it is an argument against specific schemes (common weight, two-weight, δ-cut), not an impossibility theorem. Also, U itself is bounded; the real obstruction is the Péclet/derivative loss. Relabel it as a structural argument. The architectural conclusion is unaffected.
- NOTE: §7.3's "‖A‖ budget ≈ 4.07e3" is stale; it is 4.68e3 after 31.

**31_EBLOCK_COLLAR: ACCEPT-WITH-NOTES.**
- (a) Symbol lower bound ‖kernel‖₁ ≥ sup|symbol| = 1/√(2ν|λ|) ✓. Values: 1.220 (k = 26, Ω = 0.42) and 1.096 (Ω = 0.52) ✓, so 𝓜¹ is required at k = 26. **Error:** "≥ 1.09 for every |k| ≤ 31" is false. At k = 31 the value is 1.117 (Ω = 0.42) and 1.004 (Ω = 0.52). The 1.09 bound holds only for |k| ≤ 26 at Ω = 0.52, and for k near 31 at Ω = 0.52 the margin over 1 (≈ 0.004) is eaten by ε. The conclusion at k = 26 stands.
- e-block recomputed: a = 194.97, scale 1.15036, θ* = 0.08926, e = 4685 ✓. Masses INDICATIVE, as labelled.
- (b) Path lemma ✓: the monotone majorant is worst-placed at 0, and the W-variation term 3·0.0403 = 0.121 ✓. C_cmp = 1.0418·1.0102·1.0204·1.0051 = 1.0794 ✓. D₂ and T₂ are float and labelled INDICATIVE ✓.
- The 𝓜¹ collar is a ratio heuristic and is honestly labelled OPEN in §0/§2.3. However, "≤ 1.9e3" and the "ratio ≤ 0.04" are not bounds; read both as INDICATIVE.
- (c) Lip = 2(142.48) + 14.70 + 2(143.48)/4.18 = 368.31. Target 1/(2·368.31·4.68e3²) = 6.20e-11 ✓.

## 2026-09-28 overnight referee of 33–38

Sandbox reruns (each ≤ 60 s). lowk_test used a scratch dir holding spec_core + the 28 patch; it is byte-identical to scripts/spec_core_patched.py. Note: `lowk_test.py` does not import unless SPEC_CORE_DIR is set or the dir contains spec_core.py; scripts/ has neither.

**33_RESOLUTION_REDESIGN: ACCEPT-WITH-NOTES (design study).**
- (a1), (a2) and (c) stand as INDICATIVE.
- (d1): the sign is wrong under spec_core's convention (see 35). It is harmless inside res_redesign's own model.
- (b′): the threshold is wrong for the sup/Wiener X (see 37). The S3 cost is ~10× optimistic (see 38). The A-block sizing by x̄ counts is invalid (35 §4, 37 §4).

**34_SPEC_CORE_SE: ACCEPT-WITH-NOTES.**
- Rerun t1 gives |rA−rB| = 0.0 in both modes at N16/K2 and N24/K3. Prolong error 3.2e-9, round trip 6.2e-9 ✓.
- t3 equivariance 1.1e-15 for all three maps ✓.
- t4 Newton: 1.6e-4 → 1.1e-8 → 6.1e-11, |x−x*| = 9.2e-10 ✓.
- NOTE: t4 is a time-independent / manufactured state. 'harmse' is time-mean, so it is expected to stall on the real orbit like 'harm'. It should be paired with DEF-m (36), not used alone.
- NOTE: the interface ∂_ξ rows are unscaled (34 §5.3). They must be scaled before certinv weights are chosen.

**35_STREET_PHASE: ACCEPT.**
- Sign re-derived. f(x−ct) = Σa_n e^{in(2π/λ)(x−ct)}, so the coefficient of e^{ikτ} is ∝ e^{−ikΩx/c}. Hence S < 0 downstream ✓, and 33's S = +2πx₊/λ doubles the wavenumber on spec_core data ✓.
- Rerun `phase_street.py test`: T1 2.4e-11 / 8.1e-13, T5 against CONJ(Φ = −S) 5.6e-15 / 4.9e-15. ALL PASS ✓.
- Norms:
  - sup slots equal ✓;
  - Hölder factor 1 + θ_H·2^{1−α}(|k|g_S)^α ✓;
  - b cross term |k|g_S·sup W²|w_k| ≤ g_S κ_R|k|^{½}·(|k|^{½} sup W|w_k|) = 0.514·142.5·5 = 366 at K = 25 ✓.
- "Keep X/Y physical, modulated Galerkin basis" is correct and costs no NK constant. §4, that the A-blocks need the physical ball, is correct.

**36_LOWK_COUPLING: ACCEPT-WITH-NOTES.**
- Retiring ρ = 1.97 is justified: it is not reproducible and it used the wrong blocks.
- Rerun N24/K3 (r₁ = .044, r₂ = 1, dec .45; folded BJ): forward check 1.9e-8. BJ ρ = 4.02, within 36's folded range 3.5–4.0. DEF m = 8/16/32 gives 0.69/0.36/0.19. That is **better** than the table's 0.54/0.24 at m = 16/32, so the table row is not reproduced digit-for-digit; the conclusion holds.
- Rerun POW at N16/K3: ‖E‖₂ = 6e4–1.7e5 (unit) and 1.7e6–5.5e6 (colscale). ‖E¹⁶‖ = 1e-17–7e-11 at m = 32/64 ✓. The non-normality is confirmed.
- NOTE: ‖E²‖^{½} ≈ 20–100 already. The p = 1 spike is essentially a low-rank ψ-wall → ω direction, which suggests deflating the top singular pair of G as well (both-sided deflation) to cut p.
- NOTE: ρ_BJ grows with N (2.4 → 10 from N24 to N32). DEF uniformity is shown on 2 grids only, and on non-zero synthetic states.

**Certification (item 3 of the brief).**
- The brute-force ‖E^p‖_X is blocked. Any rigorous induced sup/ℓ¹ norm of an unstructured operator needs n row (or column) applications of E^p. Here that is n × p × (2 coupled BJ solves + J), about 3e18–8e18 flop. The suggested "coarse + block-Jacobi Neumann series with a posteriori residuals" is exactly DEF-m, and computing its ‖(I−AL)^p‖ hits the same n-application floor.
- A feasible variant exists, but only structurally. Keep per-harmonic certified inverses (38) and split in k:
  - For k ≥ k₀ = 4, the k₀-principal BJ contraction (< 0.5 measured) is bounded blockwise. The blocks are M_k·(coupling), and row sums of |M_k| come free from certinv's rows of A.
  - For k < k₀, and for the cross terms, certify E^p restricted to the k ≤ 3 subsystem only: rows of that subsystem only, ~4·n_k rows.
  - Cost is then ~(4n_k)·p·8 block solves ≈ 10⁴–10⁵ core-h at n_k = 9e4. That is borderline but not absurd.
  - Test first whether the blockwise majorant (the K×K matrix of ‖[E^p]_{kq}‖) has max column sum < 1 in the sandbox. If it does not, the non-normal cancellation is essential and the route is blocked.
- Status: OPEN, not blocked-in-principle.

**37_SPATIAL_TAIL: ACCEPT-WITH-NOTES.**
- Identity re-derived. L_x ω + ∇·((Ū−Ū(x))ω) = Ū·∇ω (div Ū = 0), and K_x*(L_x ω) = H_Λω holds exactly because the frozen coefficients are frozen at the output x. One integration by parts gives T L = H + R ⇒ I = S + TL − R ✓. (The sign convention inside R is immaterial to ‖R‖.)
- Scaling K = ν⁻¹K̃(Λ·) gives ∫|∇K| = f₁/(νΛ) and ∫|∇K||z| = f₂/(νΛ²) ✓. Also 2.25/(ν·0.25) = 292 ✓.
- The C_osc objection to 33 (b′) is correct. U_j ω_{k−j} does not vanish at x, so it gains only 1/Λ; and the product of a smooth U_j with tail content stays in the tail.
- The energy route's coercivity is standard ✓. It needs a div-free (Leray) tail space, a mixed L²/sup gluing with the W ≤ 142 factor in κ, and a norm change. All of these are OPEN.
- Constants are float and the local sups are ASSUMED, as labelled.

**38_CERTINV: ACCEPT-WITH-NOTES.**
- Rerun `selftest rand` against arb: δ ≤ 9.1e-13 true, ratio 1.000000, RIGOROUS ✓. `selftest cond`: ratio 1.000000 ✓.
- The rounding model is rigorous for any summation order, BLAS blocking or FMA:
  - γ_p holds because exact-zero summands add no error;
  - the subtraction and nonneg sums are covered by (1+u)^{n+p+16} with γ doubled;
  - an absolute floor of 1e-280·w_max/w_min dominates underflow/FTZ.
  - α/(1−δ) is standard.
- The proof must still supply the Lrad enclosure of the exact block, including the unscaled interface rows (34).
- The cost of ~2 h/harmonic at n = 9e4 is plausible. It scales as n·nnz(factor), so the 37 sup-route sizes (×10²–10³ n) are infeasible.

**Synthesis.** The route is NOT yet coherent end-to-end. The x̄ side is coherent: SE basis, street phase, and DEF-m preconditioning. The certificate side hinges on one decision. Under the sup/Wiener X, 37 forces A-blocks 10²–10³× larger than 38 can certify. Under an energy tail component, the sizes match 33, but X, Lip and the gluing must be redone. Separately, the Z₀ of the low-k coupling is open (non-normal E^p). No rejections.

## 2026-09-28 referee of 39–40

Hostile referee pass on 39_WALL_BLOCK_SPLIT.md and 40_WALL_DRIFT2.md against 30, 19, 24, 26, 31, 02 v8–v11. The scripts were rerun on this sandbox at Ω = 0.42: wallblock_repro, _check, _fslot, _parseval, _hybrid (k = 26 and k = 3000), drift2_bound, _thresh and _model. Every run finished in under 10 min.

### Reproduction
All quoted numbers reproduce to the printed digits:
- 39: repro coef_H 3496 / coef_S 11981 (k = 26); FD/quadrature kernel checks ≤ 3.5e-5; f slot 65…59 (d½), 293…231 (b); Parseval pieces (229, n = ±1: 24, of which 7 at y > 1).
- 39 hybrid: b(G) = 16687 (k = 26) and 18050 (k = 3000); b(m) = 76046 and 72303; d½(m) = 905 and 2142. These are all at N_c = 512, and the G b-row optimum is at the scan edge.
- 40: δq(287) = 1.18 / 7.15 / 29.0 / 76.8; K₂(½) = 403 / 918 / 2080 / 3827; model sup|a₂|(KΩ)² = 0.207 / 0.204; a₂/a₁² = 2.70; solver self-test 7.5e-5.

### 39 — verdict: ACCEPT-WITH-NOTES
Checked and correct:
- Lemma K, including the IBP with g = ∇·F.
- The dyadic Bernstein: sin² ≥ ½ on B_j; with ± modes the count is 2^{j+1}, giving β_j as stated; Σβ_j = (π/2)^{3/4}/(1−2^{−1/4}) = 8.8188.
- Theorem S: the vector Cauchy–Schwarz and Parseval step is legitimate. The split changes only the bound on A, not A itself, so it is legitimate per k.
- L1: needs κ₀² purely imaginary, which holds.
- L5: sup_θW ≤ √6r.
- The σ*/target arithmetic: L₀E² + L₁BE recomputed, 8.07e9 → 6.2e-11 and 3.24e10 → 1.5e-11.
- The polar-frame constant π^{1/4} is safe; the true sup of 2sin(x/2)/x^{3/4} is ≈ 1.01.

Corrections:
1. **E1 is not an erratum. Withdraw it.** 30 W3 uses g = −∇·F (30 l.94). With that convention its line ∫ĝD r dr = ∫rF_rD′ − in∫F_θD is correct. 39 uses g = ∇·F, so the "sign slip" is a convention change. The combined kernel in 39 is internally consistent, because both the Dirichlet and trace parts were checked in the same convention.
2. **The target headline must use the m-slot b.** The row norm is the max over data slots (24 l.121). So B = max over slots of (interior + wall), and the m slot is always present.
   - The "1.5e-11 (G-slot)" and "1.2e-11 (m, r > 1 part only)" rows are not bounds. The second drops the Piola shell, which is part of the operator.
   - The current valid figure is **4.5e-12, or 4.3e-12 with 24's near-wall 6.34e3**.
   - So the margin over 1e-12 is ×4.3, not "×4–14". The b-row overrun is accounted for in the formula; only the headline selection is wrong.
3. B_int = 1.12e3 is at Ω = 0.45 and was not rescaled to 0.42 (31 l.158). This is minor against 7.6e4, but it should be stated.
4. The b(G) optimum is at the N_c = 512 scan edge. The value is still a valid bound, since every N_c gives one. The "≤ 10% more" remark is speculation.
5. b-row weights c_n are float sups over r ∈ [1, 1+80/s], and the n = 1 weight is not covered by the L5 majorant (n ≥ 2). An arb version needs an explicit n = 1 (and n = 0) bound.
6. k-uniformity of d½ is OPEN, as stated. The b row is flat on k ∈ [3, 3000] but is also not proved uniform. Add it to the OPEN list.
7. Not checked here: that the m-slot |k| factor is absorbed consistently in the b row (24's cancellation). The b(m) values are k-flat, which is consistent with that.

### 40 — verdict: ACCEPT-WITH-NOTES (as a negative / obstruction result)
Checked and correct:
- The resolvent identity and factorisation (F).
- The sup+Lip → Wiener lemma: Σ_{n∈Z}(1+n²/N²)⁻¹ = πN coth πN, then N = B/A gives √(2πAB).
- Ξ is attained at k′ = K.
- The no-slip remark |∇U| = |τ| at the wall.

Corrections:
1. **The √s loss is not the dominant loss at the headline point.** At K = 287 the best choice is η = 0, and there Dir = 19.0 while trace = 7.3 (G_A = 10). The dominant cost is non-localisation of ω₁ in y (the Dirichlet part, ~1/(νs)), not the √s sup→Wiener passage. Reword the bottom line.
   - The √s trace loss is unavoidable given only the θ-sup class of ω₁: a bounded ω₁ with random phases over ~s modes attains it. So "unavoidable in this route" is accepted.
   - R2's "sharp up to constants" is proved for the lemma only. It is not shown that the set of ω_f produced by this map saturates it.
2. **The model comparison is fair in form but weaker than stated.** For a rotation-invariant (diagonal) model, sup_n per-mode gain equals the ℓ¹ → ℓ¹ norm, so sup_n is the right quantity. But:
   - the model contains no j ≠ 0 or m ≠ 0 coupling, which is exactly what generates the angular oscillation that the sup→Wiener loss prices;
   - it uses 𝒢 for L₁.
   It therefore shows that the rotation-invariant leading term is small. It does not show that the ×1.6e4 is entirely route cost. Downgrade "the excess is route cost" to "consistent with route cost".
3. **G_A = 11.22 is the contaminated N96 ‖τ‖_A.** 02 v11 confirms a spurious wall mode at k ≥ 2: wall |ω_3| is 0.117 at N96 against 5.9e-4 in FreeFEM. The 11.22 row and K₂ ≈ 2.1e3 must be marked provisional until the wall-fixed orbit is available.
   - The negative verdict is robust anyway: δq(287) = 1.18 > 1 already at G_A = 2.
4. **The G₀ remark is correct in direction.** At a no-slip wall ∇U has the single entry ∂_r u_θ = τ, so G₀ = sup|∇Ū| ≥ sup|τ₀| (19 takes the sup over a domain whose closure includes the wall). Hence K_GP(G₀ = 2.5) is optimistic.
   - But "plausibly 5–11" is unmeasured. The upper end is the contaminated Wiener sum ‖τ‖_A, which is ≥ sup|τ|, not the sup of the mean.
   - The file also mixes G₀ = 2.5 (in q̂, D_fl) with G_A = 11.22 in the same table, so its K₂ values are internally inconsistent. This is flagged in R1, but it should also appear in the §4 table caption.
5. Monotonicity of Λ in s is checked only on the 4-point grid. It stays INDICATIVE, as the file labels it.

## 2026-09-28 referee of 42

**Verdict: ACCEPT-WITH-NOTES.** Kernel constants accepted as COMPUTED-RIGOROUS; §3.6/§8 "Λ≈220 vs 117" line must be corrected (N1).

**(a) Representation / triangle.** Exact: 37's K̂ is the scalar vorticity multiplier φ/(ν|ξ|²+iσ+iV·ξ); no Leray/Oseen-projection enters (drift is frozen into the symbol; ∇·(U_j ω) handled in R, not K). Re Q=|η|²>0 gives 1/Q=∫e^{-tQ}, e^{-ist} unimodular, e^{-iptη₁} is a translation: K=∫e^{-ist}A_t(z−pte₁)dt, Fubini fine (‖∇A_t‖₁~t^{-1/2} at 0, t^{-5/2} at ∞). f₀,f₁,f₂ are all L¹ (integral) norms, so Minkowski in t is valid; |z|≤|z−pte₁|+pt gives f₂≤F2a+pF2b. Scalings K_x=K̃(Λz)/ν, f₁/(νΛ), f₂/(νΛ²), f₀/(νΛ²), b_V/(ν²Λ³) re-derived ✓. t-truncations: [0,t₀] closed forms (‖∇H_t‖=½√(π/t), ‖|z|∇H_t‖=2, E|Z|=√(πt)) ✓; left sums on [t₀,T] justified by L¹-contractivity of the heat semigroup, M1 increment √(πδ)N1 ✓; [T,∞) 4th-order Taylor with vanishing moments 1–3 of s, 1/24 remainder, Hermite C–S constants, and all four tail integrals ✓.

**(b) Rigour of st_arb.py.** Every quantity feeding a bound is arb: series (J₀ expansion ✓), m_{2j+1} via Tricomi U + backward recurrence m_{2j−1}=(t m_{2j+1}+2m_{2j+3})/j (re-derived ✓, positive terms), majorant tail with decreasing ratio (t- and t=0 majorants re-derived, Gautschi ✓), cell rule (linear envelope of |g| + B/2(r−a)(b−r) ✓, sup_cell|g''| ≤ max endpoint + (h/2)sup|g'''| ✓), heat-kernel radial Hermite formula, HESUP constants (2.98, 9.58, 25.3≤40 ✓), Hdect monotonicity ✓, semigroup B via ‖A_{t/2}‖ from earlier octave ✓, outer tails HT0/HT1/HT2/HTm0 re-derived ✓. Floats occur only in grid construction and K choice (cannot break rigour; a failed rho<1 crashes rather than silently passes) and in st_rows' zK/zKV sums (only the OPEN b-outer row). Not independently re-derived: the n-dependent constant in contour_Cn (used only at r>48 / as a min with other bounds) — low risk, note.
Run: `st_arb.py --eps 0.05 --workers 2` 342 s: F0 2.100277, F1 2.906442, F2a 8.19898, F2b 4.09622, fS 1.516524 — reproduces 42 §2.4 row 2 exactly; all 10 float points enclosed. st_arb_sandbox.json (eps 0.02) holds F0 2.06991, F1 2.86454, F2a 7.85304, F2b 3.97944, fS 1.51652 = claimed. Independent float Hankel check of N1(t) at t=0.15, 1.7, 19.8: arb bound above float by 0.1–0.4% ✓.
Note: 37's printed f_S = 1.52 is *not* ≤ 1.5166; the enclosure is of the float 1.5152. 37/02 must cite f_S ≤ 1.517.

**(c) f₃ at k=0.** Parabolic-scaling argument re-checked (K̃~L^{-5/2}, |∇K̃|~L^{-3} on area L^{3/2} ⇒ ∫|z|²|∇K̃| grows L^{1/2}/shell). Divergence correctly labelled INDICATIVE (the t-integrand divergence is only of an upper bound). Replacement q_sup (§3.1) PROVED: inner G_loc|z|w_loc, outer (1/ρ+1.5)f₂ with 2C₀+C_osc,glob, osc term uses the full-space F₁^w with C_osc,loc (double-counts the outer osc part: conservative) ✓. b-inner ✓ (uses 2C₀ where G|z| would do; conservative), constant-Λ assumption must be carried as a hypothesis.

**(d) Λ≈220 — CORRECTION (N1).** Arithmetic reproduces q_sup(220)=0.239 (0.019/0.173/0.047). But the comparison "220 vs 37's 117" is not like-for-like: 37 required q_osc≤0.25 *and* q_mean≤0.15 separately; 42 requires the *sum* incl. the new localisation charge ≤0.25. Like-for-like (osc term ≤0.25 with rigorous F₁^w≈2.93): Λ≈152, i.e. ×1.3 from rigour, the rest from the tightened budget and the outer charge. Also: with ρ_loc=1.5 the ball around a near-body point (r≥1.5) reaches r<1.5 where 37 assumes G=5, so G_loc=1 is inconsistent near the inner edge; and 37 §3 already says q≲0.05–0.08 is needed after the Π₂ factor ≈11, so 0.25 is the wrong target. Ledger line should read: "rigorous constants raise the osc threshold ×1.3 (117→~152 at 37's budget); the binding target q≲0.05–0.08 needs Λ~10³ near body at the assumed sups (INDICATIVE)".

**Other notes.** (N2) st_arb pod estimate printed 8.8 min on this box vs 5–8 min stated: fine. (N3) §0 #2 lists f₂ ≤ 7.854+3.980p but §8 writes 7.86 — harmless rounding up. No REJECT-level defect found.

## 2026-09-28 referee of 41, 43

**Verdicts: 41 ACCEPT-WITH-NOTES. 43 ACCEPT-WITH-NOTES.** No REJECT-level defect. All numbers are INDICATIVE (float), as both files say.

### Reruns
| script | result | vs doc |
|---|---|---|
| collar_m1_check.py | tr 1.05e-4/1.50e-4, ∇tr 3.3e-4/9.6e-5, div 4.5e-12/9.6e-12 (k=26/100) | ✓ |
| collar_m1_aux.py (k=26, 80×37 table) | masses 371.9/261.7, e_sup 992.2/982.3, T₂ 160.0/132.4, D₁dir 1.0766, D₂free 1.0404, far ρ 1.0005 | ✓ |
| collar_m1_EH.py (k=26, 4 β, 30 s) | E_H 1145.9 (β=0), **1210.7 (90°)**, 1207.3 (180°); Γ(1e-4…3)=1279/667/362/106/395 | ✓ (doc 1205 after fine-t post) |
| eblock_vel_kernel.py 0.42 26 2048 (70 s) | E_int O 99.2 (δ*=0.19, e₁), S 72.9, W_b 163.1, O/S mass 333/223=1.49 | ✓ |
| eblock_vel_assemble.py | A: 1552/1557/1580/1576; B rows | ✓ exactly |
| mpmath ∫|K₀(e^{iπ/4}ρ)|ρdρ | 1.738594 | ✓ M∞ |
Kernel tables were not regenerated (existing production npz reused; 2-core box under load 8); the k=100 E_H and the grid-convergence rows of 41 §2.3 were not re-run.

### 41 — math
- §1.1 heat representation: 1/D = ∫e^{−sD}, Re D = ν|ξ|² > 0 ✓; e^{−isξ₁} ↔ shift z−se₁ ✓; rψ′ = −(1−e^{−r²/4τ})/2π ✓; ∂_aψ = −x_aF(q)/(8πτ) (q/r² = 1/4τ) ✓; P e^{τΔ} = gI + ∇²ψ (sign ✓); endpoint bounds s→0 (Newtonian, bounded for z≠0) and s→∞ (O(s^{−2−j}), integrable with |e^{−λs}|=1) ✓. PROVED stands.
- IBP tail: identity ✓; remainder not bounded (admitted, R1). Majorant f^{(m)} = O((S−|z|)^{−2−j−m}) ✓ since |z−se₁| ≥ s−|z|.
- Path lemma / functional: same formulas as 31; S-model reproduces 31 (817/819, 1856/1857) ✓.
- **N1 (C_cmp mismatch).** Doc C_cmp = 1.116 = D₁dir·1.0357; collar_m1_aux.py prints C_cmp = D₂free·1.0357 = 1.078. Doc value is the conservative max(D₁dir, D₂free) form it states; the script's printed line is a different formula. Fix the script's print or the text.
- **N2 (superseded downstream line).** "Nothing downstream changes: ‖A‖ = 4.68e3, target 6.2e-11 stand" and "collar not binding (ratio ≤ 0.045)" are statements about the **CZ route only** (collar vs interior c). Under 43's velocity route the collar is the binding velocity region. Rephrase: "not binding against the CZ interior entry".
- **N3.** R10 "E_H grows ~√k": 41's own data give 1.36e3→2.12e3 (k^{0.33}) and sure 1.75e3→2.28e3 (k^{0.20}). Only two k; the large-k behaviour is not computed.
- N4. Total 1.36e3 includes the W-variation term 120 (=0.121·e_sup). Whoever feeds 41 into 43's V_col must use the circle E_H **without** it (1240 / 1998; sure 1626 / 2159), because V_col adds 0.121a itself.

### 43 — math
- §1 (e-slot is velocity-Hölder only): checked against 18 §2 line "e | Σ_{k≠0}ρ^{|k|}|k|(sup W|u_k| + θ_H[Wu_k]_α) | weight 1". The only ω-Hölder in X is e₀ (k=0). ✓ PROVED.
- Lemma 2.1: subadditivity of |x| and |x|−x₁, (1+a+b) ≤ (1+a)(1+b), min W² = 2 at (1,0) ✓. Lemma 2.2: dist(0,segment) ≥ √3/2 ✓; |∇s| = 2sin(φ/2), 2u/(1+2ru²) ≤ (2r)^{−1/2} ✓; ½(1/1.866 + 1/√1.732) = 0.648 ✓; e^{0.648}−1 = 0.912 and monotonicity ✓.
- Prop 2.3 decomposition ✓. **N5:** the summary's "No Hölder datum is used (h = 0)" is too strong: the sup datum a·s + b′H carries the Hölder datum through b′ (the doc concedes this in R9). Reword "h = 0, b′ retained".
- Prop 2.4: each class is bounded by each route, so by their min; one θ chosen after ✓. (The phrase "sup min ≤ min sup" is not the inequality actually used; the argument is simply "a quantity bounded by two bounds is bounded by their min".)
- **Prop 2.5 (divergence).** Conclusion correct; E_int ~ ℓ_k^{−α} ~ k^{3/8} is consistent with the table (99→174). The limit argument (bounded route bounds ⇒ ‖ℙ‖_{L^∞→C^α} < ∞) needs weak-* lower semicontinuity to be stated; acceptable as PROVED-with-sketch. Floor: min_θ max(70.2 + 16030θ, 5.52/θ + 1431) → θ = 0.0888, **1493** ✓; a∞, b′∞, c∞, h∞ recomputed from M∞ ✓. The floor is a property of these entries (which are back-solved in 31 §1.4, INDICATIVE) — wording in R11 is correct.
- §4 arithmetic: Lip = L₀ + L₁/σ reproduces 368.3 (σ=4.18), **506.1** (1.39), 510.7 (1.36) ✓; L₀E² + L₁BE = 1.231e9 ✓; target **4.06e-10** ✓; 31 row 8.07e9 / 6.2e-11 ✓. σ* = E/B is the minimiser of (L₀+L₁/σ)max(E,σB)² ✓.
- **Wall claim.** With ‖A‖ = max(E, σB, W_blk) and W_blk σ-independent: for σ < W/B the product (L₀+L₁/σ)W² decreases, above it increases, so the optimum is (L₀ + L₁B/W)W², independent of E ✓. 4.86e-12 (1.8e4), 1.07e-12 (3.9e4) ✓. PROVED **conditional** on the wall block having no σ_b-scaling b-row part (v8 says those constants are OPEN; 43 flags this — keep the flag in the ledger). θ moves 0.089 → 0.087, so wall Hölder-datum entries change by ~+2%, not "unchanged".
- §3.4 "V_col(k=26) ≈ 3.3e2": recomputed max(195·1.0105 + 0.087·1.25e3, 17.3/0.087 + 2.1) = **3.06e2** (3.15e2 with 41's 1.36e3). Cosmetic.

### Reconciliation 41 ↔ 43 (the collar number)
- 43's assembly uses E_col = r_OS × 31's drift-free circle (840 @26, 1900 @100): r_OS=1.49 gives 1.25e3 @26 and **2.83e3 @100**, then k^{0.61} beyond. 41 gives circle (no W-var) 1240 @26, **1998 @100** (sure 1626/2159). So 43's collar is right at k=26 and **conservative by ~1.3–1.4× at k=100**; its growth on [26,100] (k^{0.61}) is steeper than 41's (k^{0.35}).
- What enters the e-block: only the collar values at the crossover k ≈ 1e3–4e4, i.e. **beyond 41's range** — entirely an extrapolation in both files.
- Re-assembled with 41's numbers (patched Ecol; scratch var.py): circle, growth k^{0.354} → **1508** (θ .088, worst k 3.9e4); circle k^{0.61} → 1541; sure k^{0.61} → 1544; sure k^{0.75} → 1563; sure k^{1.0} → 1594 (θ .078). **1.56e3 survives with 41's numbers** (it is conservative for growth ≤ k^{0.75} beyond k=100). If collar growth beyond k=100 were unbounded, the crossover falls to k=100 and the scheme gives ≈ CZ(100) ≈ 2.1e3; that is the hard cap given only 41's computed k.
- Recommend the ledger carry: "e-block 1.56e3 (floor 1.49e3), conditional on collar E_H(k) ≤ ~2.0e3·(k/100)^{0.75} for 100 ≤ k ≲ 5e3; not computed. Otherwise ≤ 2.1e3."

### Required corrections
1. 41: rephrase §0 #10 / §3 / Net effect as "non-binding against the CZ interior; under 43 the collar binds the velocity route"; drop "target 6.2e-11 stands" (superseded by 43 and, in any case, by the wall block: target set by W_blk, 4.9e-12–1.0e-12).
2. 41: fix the C_cmp print in collar_m1_aux.py (or text) — 1.078 vs 1.116.
3. 43: "h = 0" → "h = 0; b′ retained"; V_col(26) 3.3e2 → 3.1e2; "wall Hölder entries unchanged" → "change ≤ 2%".
4. 43: state the 1.56e3 as conditional on large-k collar growth ≤ k^{0.75} (reassembly above), since the binding k lies outside every computed collar value.
5. Next item that actually moves anything: a collar E_H at k ≈ 1e3 (41's code, direct), and the wall block (unchanged binding; working target 1e-12).

## 2026-09-28 referee of 47

**Verdict: ACCEPT-WITH-NOTES. The recommendation (energy tail, option E) survives.** Two corrections (C1, C3) are real mathematical gaps that 47 either did not list or mislabelled. Neither changes the ×10²+ size margin.

### Reruns
| script | result |
|---|---|
| d1_bridge.py | byte-identical to log ✓ |
| d1_sizes.py (+json) | byte-identical ✓ |
| d1_glue1d_scan.py (+ zm) | identical ✓ (Λ-scan and zero-mean rows match 47 §5.3) |
| d1_glue1d.py | first 12 rows identical; the last 4 rows (R=20 M/R=6, R=100) were not reproduced in the window, because the background job was killed. Logged values used |

Hand-checked: Agmon π^{−½} (Fourier split, ‖f̂‖=2π‖f‖) ✓; Hölder C_α derivation ✓; I_W = 1.584, ‖W⁻¹‖ = 8.52, κ_R = 142.48, 80.4 = κ_R·0.564 ✓; C_t = 288·Σ0.3^d = 123, and 2.2e3 at ρ = 1.01 ✓; Lip products 147 / 8.2(1+C_∇/4) / 39c_E ✓; dense cost (n/3.8e4)³ ✓; ‖K_287‖₂ = 0.180 ✓; K_E ≈ 98 (a = 18.9) ✓; the no-crossing condition K_E ≥ 13 ✓; the gluing algebra I − AL = (I − TL)(I − CL) and Z₀ = ε + max(κ_ct/θ_T, ‖S‖) ✓.

### Corrections
- **C1 (gap, not in D1-b): conformity and the outer boundary.**
  - (a) The H²-bubbles (1−ξ²)²P_n^{(2,2)} have ψ″(±1) ≠ 0. Across elements, ψ ∉ H³, so ‖Δu_t‖_{L²} = ∞. The tail must be H³-conforming: (1−ξ²)³ bubbles, or the ψ/ω pair of 34. The same applies to the C¹ angular tail 𝔄_e.
  - (b) At r = R₁ the tail has no boundary condition. Two boundary terms then appear: Re⟨iΩku, −Δu⟩ picks up ∮ū∂_nu, and transport gives ½∮(U·n)|∂_nu|² with U·n ≠ 0. That term is a Péclet-type term, about C₀/(νΛ) ≈ 8 at Λ = 4, which destroys q₂ < 1 in the far element.
  - Fix: impose ψ = ψ′ = ψ″ = 0 at r = R₁ on the whole tail. Then u = ∇u = 0 there. The fix is cheap (+2 degrees), but it must be stated, and §2.1's "only the wall is OPEN" is wrong.
- **C2 (G_tot definition).** The term ⟨(u·∇)U, Δu⟩ needs sup|∇U| (the full gradient), not sup|sym∇U| (47 §7, P10-2 line). Only the ⟨(∂_iU·∇)u, ∂_iu⟩ term sees sym. Correct form: q₂ = (G_sym/Λ₂² + G_full/(Λ₁Λ₂))/ν. At the wall (shear) G_full ≈ 2G_sym, so q rises ×1.5, Λ ×1.22 and n ×~1.5. Not decisive.
- **C3 (c_E; "√2 for a flat wall" is FALSE).**
  - Odd reflection is H² only if ∂_n²u = 0, and no-slip does not give that. A Hestenes/Seeley 3-term reflection is needed.
  - On top of that, ‖D²u‖ ≤ C‖Δu‖ on a NON-convex domain (the exterior of the disc) needs a curvature term. A second extension is needed at r = 100.
  - A realistic c_E is O(5–30), not √2. This scales the interface bridge (20·c_E per unit ‖Δu_t‖ → up to ~600) and the tail×tail row (39c_E/θ_T).
  - The window κ_ct < θ_T ≲ 10³/C_∇ must be re-checked with c_E included. OPEN with teeth: D1-b must bound c_E before sizing θ_T.
- **C4 (label).** "Level 1 PROVED" is proved for u ⟂ P_N. The actual tail is spanned by ψ-bubbles, so u_θ = −∂_rψ is not ⟂ P_N in L². Moreover, polar Δ couples r and θ.
  - Relabel as INDICATIVE for T.
  - A route to a proof: ψ″ of the bubble ∝ Legendre P_{n+2}, so run Poincaré on antiderivatives.
- **C5 (1-D gluing overstated).** "‖S‖ 2–4× below the sup Z₀" compares the *exact* ‖S‖. At R=20, M/R=6 the ratio is 1.5× (0.56 vs 0.82). The *certifiable* coercivity bound (1.8–9.0) is **worse** than the sup-route Z₀ (0.82–5.6) on every O(1)-variation row. Also, the test is level 1 (H¹), not the recommended level 2. Row 7 should read: "exact ‖S‖ 1.5–4× below; certifiable bound not better on high-Pe rows".
- **C6 (Schur rule).** At zero mean, Λ = ΔU/(2ν) gives a bound of 0.64, not ≤ 0.5. Use Λ_θ ≥ ΔU/(1.6ν). The Np of the ring-Fourier row then rises ×~1.25.
- **C7 (size table asymmetry).** The two routes are sized with different rules:
  - sup: the 37 band-resolution rule (1.2Λ per unit length, M = 2.44Λr);
  - energy: Poincaré/Jackson (≈ 0.5Λ per unit length, M = Λr).
  - About ×5 of the n-ratio is rule asymmetry, not mathematics.
  - Only sup gets the k-reduction, which is conservative for E.
  - After normalising, E is still ≥ 10²× smaller in n at every sup variant. The survival claim holds.
- **C8 (bookkeeping).** A now contains the off-diagonal −L_tt⁻¹L_tc C. Its norm must enter ‖A‖ in the Y-bound and in Z₂; §4.1 uses ‖A_tt‖ only. The tail×tail Lip row omits the factor 2 from the symmetric B (both orderings).
- **C9 (H² gap, time tail).** Confirmed: ∇K ∉ L² (log), so the b-row is unbounded at level 2.
  - GP-E is the right exit to evaluate first.
  - K_E ≈ 100 omits the Re⟨i·sgn·(U·∇)v, v⟩ term beyond the C₀ bound, and omits the core↔GP-E Schur term.
  - GP-E also needs C1(b) at r = R₁.
  - Stays INDICATIVE. D1-e is correctly listed.
- **R4 (ρ ≤ 1.01)** is confirmed as a real constraint on the tail-touching slots of 19/26.

### Status
- D1 = E is accepted.
- Add C1(a,b) and C3 to D1-b. Replace "√2" with "OPEN, O(5–30) plausible".
- Relabel C4.
- Rewrite row 7 per C5.
- Apply C2 in P10-2.
- None of these requires re-editing 02 beyond 47 §7's list plus these notes.

## 2026-09-28 referee of 45–46

Hostile referee. Reruns: `gpw_expand.py 0.42 287 2 5 11.22` (reproduces §3.2 exactly: 0.01203 / 1.130 / 19.78; self-test 1.0000); `ktail_gp.py` (reproduces 287/377/473/571/680 and 143/189/237/285/338); `ktail_struct.py` (reproduces K_E and the struct/dense tables). Two scratch drivers (cap sensitivity; Lemma E factor, uncapped envelope, q̂ at G₀ = G) were run in the sandbox and are not committed. `ktail_drift.py` was not rerun (25 min); its log `cert/ktail_drift_fast.log` was checked against 46's rows. `certinv.py model` was evaluated at the 46/47 block sizes.

### 45_GP_WIENER — ACCEPT-WITH-NOTES

**Checked and correct.**
- (R): L₁𝒢g = (L₀+P)𝒢g = g + P𝒢g ⇒ L₁⁻¹g = 𝒢g − L₁⁻¹P𝒢g. ✓
- (E_N) signs and indices. ✓ The terminal split uses 40's left identity. Summing the n = N explicit piece gives (B_N): Σ_{n=1}^N Slip(f_n) + M·Ξ_N. ✓ N = 0 reduces to 40 η = 0. ✓
- Lemma S: the max over pieces is legitimate, because each c_ℓ is used once (rotation equivariance). ✓
- Divergence heuristic: gain 2.39·G·t/(KΩ), using νs² = KΩ. It matches the observed optimal N: 3 at G = 5 (t* ≈ 10), and N = 1 at G = 11.22 (KΩ/(2.4G) ≈ 4.5 < t of f₁). ✓ INDICATIVE, as labelled.
- The 3.95 crossing: 0.490 at 3.95 in the rerun, so the crossing is ≈ 3.96. ✓
- q = 4.36G/(KΩ) arithmetic. ✓ The near/far split gives no gain (far pieces are 0 at the optimum). ✓

**N1 (proof gap, Lemma E, capped envelope).** Σ_m min(a_m, b_m) ≤ min(Σa, Σb) bounds the flux pointwise. It does not put the flux in the class (min(G_W y, C_W)e, A).
- The class needs |F̂_{kℓ}(r)| ≤ c′_{kℓ}·f(r) with a single f.
- Factoring out min(G_W y, C_W) costs κ = Σ_{jm} w_{jm}·max(G_{jm}/G_W, C_{jm}/C_W) ∈ [1, 2] per P-step, so up to 2^N over the chain.
- With κ = 2 the table collapses: q + δq(287, G = 2) = 0.20, and 2.39 at G = 3.95.
- **Fix:** use the UNCAPPED envelope f_n = G_W y·𝒞f_{n−1}. It factors exactly (c′ = Σ w(G_{jm}/G_W)c), and M keeps its sup-class C_A. Rerun:
  - K = 287: identical to 4 digits (the cap is never active near the wall), so **the G_W ≲ 3.95 threshold survives.**
  - G = 11.22: q + δq = 0.58 at K = 728 and 0.27 at K = 900, so **K₃(½) ≈ 760, not 728.** The G = 20 row rises similarly and should be rerun.

**N2 (R1 is backwards: the proxies are NOT conservative).**
- G_W = Σ_{j,m} w_j sup_r|∂_rÛ_{jm}| (all r, the vector (u_r, u_θ), with weight (1 + √(|j|/K)) ≈ 1.3 at |j| = 25) satisfies G_W ≥ ‖τ‖_A. So G_A = 11.22 is a **lower bound** for G_W, not a proxy. R9's statement "if ‖τ‖_A ≈ 3–4, the term closes" is necessary, not sufficient.
- C_W: the free stream alone gives |(Û_r, Û_θ)_{m=±1}| → √2/2 each, so C_W ≥ √2 > 1.3. The claimed "total 1" is wrong.
- Sensitivity:
  - C_W = √2: threshold ≈ 3.94; q + δq(728, 11.22) = 0.53.
  - C_W = 2: q + δq(287, 3.95) = 0.54, so the threshold is ≈ 3.8.
- The decision number must be the measured G_W and C_W, not ‖τ‖_A.

**N3 (R2 quantified).** M uses q̂(K; G₀ = 2.5).
- If G₀ = G_W: q̂(287) = 0.58 at G = 3.95, and q + δq = 0.548, so the threshold is **≈ 3.85**.
- State the threshold as "G_W ≲ 3.95 given G₀ ≤ 2.5; ≈ 3.85 if G₀ = G_W".

**N4.** The P-step weight (|k|/|k−j|)^{1/2} ≤ 1 + √(|j|/K) needs |k−j| ≥ K, i.e. a tail-projected L₁. Say so explicitly.

**Corrected ledger line.** "I#1 δq: IMPROVED, CONDITIONAL. Closes at K = 287 iff measured G_W ≲ 3.95 (≈ 3.85 if G₀ = G_W; ≈ 3.8 if C_W ≈ 2). K₃(½, G_W = 11.22) ≈ 760 (uncapped Lemma E). Lemma E to be restated with the uncapped envelope or with the factor κ."

### 46_KTAIL_COST — REJECT (the feasibility verdict); numeric sub-results accepted with notes

**Verified.**
- K_GP table: exact rerun. ✓
- K_E = (2G + C₀√(2G/ν))/Ω matches 47 §6(ii). The values 60/98/125/156/190/233 are ✓.
- Struct and dense arithmetic (K × h/harm). ✓
- K₂ rows match `cert/ktail_drift_fast.log`. G₀ does not move K₂ at bisection resolution. ✓

**Notes.**
- (a) "K₂ ≈ 250·G_A": the ratio falls 251 → 224 over G = 2.5–15. Use ≈ 230·G_A (or 145 + 215G).
- (b) Row 3 is **stale after 45**. The sup-route tail is max(K_GP(G₀), K₃(G_W)) ≈ 377–1050, i.e. ≈ 760 at G = 11.22, not 2566. That is 3.4× fewer harmonics.
- (c) "K_E ∝ √G" is loose: the linear term is 20–41% of K_E. Over G 2.5 → 20, K_E grows ×3.9, not √8 = 2.8.
- (d) The G = 5 row uses K_E(5.5) = 98; K_E(5) = 93.
- (e) Doc date 09-27 but it cites 47 (09-28).

**Fatal: the cost model under the actual 71 GB cap (02 v13).**
1. **Dense.** n_max = 1e5·√(65/193) ≈ 5.8e4 for storage alone (02 v13 uses an operational ≈ 2.5e4 with workers). Only the N96 orbit block (3.8e4, 28 GB) fits. Everything else is infeasible, as 46 said; the verdict is unchanged.
2. **Structured.** 46 used 47's fine-element 5.5 h/harm. That figure counts factorisation only. 38 §3 states that a tight weighted norm costs ≥ n·nnz(factor), and gives the measured rate 2.5e-9 core-s/nnz. With `certinv.py model` (element n_e = 6000 as in 33(c)):

   | block | n | memory | core-h/harm | h/harm on 128 cores |
   |---|---|---|---|---|
   | 33(c) | 9e4 | 40 GB | 135 | 1.1 |
   | largest in-core | ≈ 1.4e5 | 62 GB | — | — |
   | x̄ floor | 3.5e5 | **155 GB** | 2.0e3 | ≈ 16 |
   | energy sectors | 1.2e6 | **531 GB** | 2.4e4 | **≈ 190** |
   | energy sectors, 47's n_e = 2e4 | 1.2e6 | 1.7 TB | 8e4 | ≈ 625 |

   - Even the factor alone at 1.2e6 is 173 GB > 71 GB.
   - The BLAS-3 target of 38 improves this only ≈ 1.25× (≈ 150 h/harm).
   - So 5.5 h/harm is optimistic by ≈ 30×, outside the claimed ×10 bracket. The block does not fit in-core under 71 GB; out-of-core is not implemented.
3. **Redone totals** (150–190 h/harm; in-core impossible):

   | route | G | harmonics | pod-h |
   |---|---|---|---|
   | energy tail | 5.5 | K_E = 98 | 1.5e4–1.9e4 |
   | energy tail | 11.22 | 156 | 2.3e4–3.0e4 |
   | energy tail | 15 | 190 | 2.9e4–3.6e4 |
   | sup tail (45-corrected K) | 11.22 | ≈ 760 | ≈ 1.1e5–1.4e5 |

   Energy tail ≈ 2–4 pod-years.

**Corrected verdict.**
- The ordering energy ≪ sup survives (×4–5 in harmonics at equal block).
- **Neither route is feasible on the 71 GB pod with the current certinv**, including the x̄-floor block.
- GP-E becomes viable only with all three of:
  - (i) out-of-core or memory-lean factor storage (drop |L| and transposes: 48 B → 0 per nnzL);
  - (ii) a certification cheaper than n² inverse entries, e.g. element-local/interface Schur norm bounds instead of full A;
  - (iii) n reductions: Fix(S) gives n/2, i.e. cost /4 under the n·nnz model; fewer DOF per element.
- The claim "≈ 5e2–1e3 h, 3–6 weeks" must be withdrawn.

**Corrected ledger line (replaces 02 v14 row "46 K_tail cost").** "K_GP 287…680 ✓; K_E 60…233 ✓. The sup tail start is superseded by 45 (≈ max(K_GP, K₃) ≈ 760 at G = 11.22). Under the 71 GB cap and 38's measured n·nnz certification rate, the energy block n ≈ 1.2e6 needs ≈ 530 GB and ≈ 150–190 h/harm, i.e. 1.5e4–3.6e4 pod-h: INFEASIBLE as designed. New D-items: out-of-core/lean certinv; sub-n² certification; Fix(S) block halving. REJECTED (46 verdict 3)."

## 2026-09-28 referee of 48–49

Reruns (loaded 2-core box, patched core `scratchpad/pcore`, RDEALIAS asserted):
- `d2p_struct.py 10 3 16` (raw): ‖G‖ = 8.94e2, ρ(G) = 1.344, ‖I−Π‖ = 1.93e9, ‖E‖ = 1.22e5, ρ(E) = 0.1296; r_k-split ρ(M(G_s)) 545 → 122 (r_k = 4). Galerkin/LSQ tables = `d2p_logs/lsq_n10k3.log` digit for digit ✓.
- `d2p_cost.py` defaults: 178 core-s per column-apply, certinv 3542 core-h, E⁸ all/q≤3 = 9.26e5 / 1.42e5 core-h ✓.
- Referee script (dense eig of G = I − P_BJ⁻¹J_b, raw state): N10K3 ρ(G) = 1.344, 2 eigenvalues > 1, |λ₁₇|² = 0.130; **N16K3 ρ(G) = 19.03, 99 eigenvalues > 1, |λ₁₇|² = 7.239**.
- `st_rows2_arb.py st_rows2_nearbody.json` (6 s) and `st_rows2_scan.py … 1000,1500` (50 s): reproduce q_b 12.72/0.080/0.040, q_hol_k 4.06/0.127/0.083, q_hol0 3.11/0.120/0.074, e/C_BS 10.25(single-ρ run; scan 10.06)/0.695/0.451 ✓.
- Closed forms checked by quadrature: t‖|∇²H_t|_F‖₁ = 0.955 ≤ HESS0 = 1.707 ✓; √t‖|z||∇²H_t|_F‖₁ = 2.276 ≤ HESS1 = 3.912 ✓ (valid, 1.7× loose); ‖ΔH‖ = 2/(eδ) ✓; 4(6/e−1) ✓; M2p = 3√(πd)N₀ + 4M₀ + ½√(π/d)M₂s re-derived from |x+y|² expansion with E U^{3/2} = 3√π/4 ✓.

### 48_D2_EP — ACCEPT WITH CORRECTIONS (negative conclusions stand; D2 OPEN)

1. **N16 K3 raw row explained (and now a theorem).** If Z spans a G-invariant subspace, G(I−Π)G acts on the quotient V/span Z as the induced G², for **any** projector Π with range Z. So spec(E)∖{0} = {λ_i(G)² : i > dim Z}, independent of Galerkin vs LSQ. That is why ρ is 0.1296 for both. At N16 raw, BJ has 99 eigenvalues > 1 (ρ_BJ = 19.0); m = 16 deflates 16, leaving 99 − 16 = **83** (matches exactly), and ρ(E) = |λ₁₇(G)|² = 2.691² = **7.24** ✓. The same state at N10 has only 2 BJ eigenvalues > 1, so the count is resolution-driven, not just r₁-driven. Correct reading 3: "m is set by #|λ(G)| > 1 on the real orbit **at the production N**" (36 already showed ρ_BJ grows 2.4 → 10 from N24 → N32). The N10 raw row is not evidence that m = 16 suffices anywhere.
2. **X-proxy.** The formula matches 36 §4's proof X with ρ = 1 (w_k = 1+k) up to √2 (nodal vs pair coordinates) and the continuous-vs-nodal sup. 36 §4 defines Z₀ in X, so X (not ‖·‖₂) is the relevant norm and the 60–130× gap is real (√n ≈ 29–45 plus the W range). It changes p (6 → 8–9) and hence costs by ~4/3. It does not change any verdict. Under 47 the core norm is X_S, the same form, so this carries over.
3. **Perron claim overstated for X.** inf_D ‖DED⁻¹‖_∞ = ρ(|E|) is exact for weighted-ℓ∞ norms. X is ℓ¹ over k of block sups, which only gives ‖E‖_X ≥ ρ(|E|)/(K+1). The sandbox numbers are ≥ 2.2e3 (N10) and ≥ 4e2 (N16); at production K = 25 the lower bound shrinks by 26×. Replace "no diagonal rescaling gets ‖E‖ below ~1.7e3" with "≥ ρ(|E|)/(K+1) ≫ 1 in X; ≥ ρ(|E|) in any weighted sup". The verdict (route (i) refuted) stands.
4. **"Source of non-normality = Galerkin projector": partly right.** ‖I−Π‖ = 1.9e9 is mostly the scale of J (Z is G-invariant, not J-invariant) and is largely cancelled by the outer G's (‖E‖ = 1.2e5 ≪ ‖G‖²‖I−Π‖). LSQ removes 60×, and what remains (‖E‖ = 2e3, ‖I − JP⁻¹‖ = 2.1e3) is the BJ smoother itself. Wording: "the Galerkin projector contributes ~60×; the rest is G". **The LSQ recommendation is ACCEPTED.** Algebra: Π_L² = Π_L, J(I−Π_L) = (I−QQᵀ)J ✓, and ρ is unchanged by item 1. Add that the NK coarse inverse becomes a certified n×m least-squares solve (interval QR of JZ), not "m×m interval LU: trivial" (36 §4).
5. **Cost model.** The arithmetic is ✓, but two points are missing:
   - (a) 38's 2.5e-9 rate was measured with chunk-256 multi-RHS, so self-referee item 5's "3–10× from blocking" is already spent. Delete it.
   - (b) Memory: one E application needs all 26 block factors resident (≈ 26 × 40 GB ≈ 1 TB at n_k = 9e4). That is far above the 71 GB cap (02 v13, REFEREE 46), so routes (ii) and (iii-a) are infeasible on memory before core-hours.
   The core-h figures are otherwise ✓ as lower bounds.
6. **Low-rank (iii-a).** The telescoping identity and B_p ✓. The observation that "all-column ‖R‖, ‖R²‖" is the snag is correct and decisive.

Corrected ledger line: "48: D2 OPEN; the core-norm Z₀ = ‖E^p‖_X has no pod-feasible certificate (diagonal rescaling refuted: ‖E‖_X ≥ ρ(|E|)/(K+1) ≫ 1; column-count 1e5–1e6 core-h AND ~1 TB resident factors vs the 71 GB cap). ρ(E) = |λ_{m+1}(G)|² exactly; m must equal #|λ(G)| > 1 on the production-N orbit (raw state: 2 at N10, 99 at N16). ADOPT LSQ coarse correction (‖E^p‖ ÷5–10). INDICATIVE, refereed."

### 49_ST_ROWS — ACCEPT WITH NOTES (off critical path; conditional on E)

1. **IBP in t (§1.3, R1–R2): correct.** The boundary term at ∞ vanishes under the capped weight, the bound is monotone in |s| for fixed τ and hence after min over τ, and k = 0 uses only the triangle bound ✓. The honest gain at the b-row's s₁ (×1–2) is confirmed by the table.
2. **R3 closed.** HESS1 and M2p are valid, see the reruns above. HESS1 is 1.7× conservative; the exact value 2.276 is a free tightening of hol0 and b_out_V.
3. **R4 accepted as a hypothesis.** G_loc must be a sup over B(x, 1+ρ); the G5 scan brackets it. **R5**: the +1.71·q_sup,mean fix must be added to the script before any number is quoted as a bound (≤ 0.005 at Λ ≥ 1000, so no verdict changes).
4. **§2 wording.** "The ∂_V piece dominates" holds at Λ ≤ 700 only. At Λ = 1000 the split is b_in 0.050 vs b_out_V 0.027, and at 1500 it is 0.029 vs 0.008, so b_in dominates where the row closes. Also, the optimal ρ sits on the grid edge (q_sup at 1.5, q_b at 0.05). Extend the ρ grid; a small gain is possible.
5. **e-row "√k·q_sup → 24".** The arithmetic is ✓: 0.4·7.06/√(ν·0.437) = 24.3. But it is an arb **upper** bound, so it proves only that this method's bound does not decay. Non-closure is structural *for the method* (the resolvent gradient genuinely has ‖∇(s−Δ)⁻¹‖_{L¹→L¹} ~ s^{−½}, and C_osc enters at unit Péclet), not a proved obstruction. Reword "unclosable" to "does not close in the ℓ¹-Wiener |k|-vs-|k|^{½} weighting; reweighting needed". Minor: the worst-k cell top (296) exceeds K_GP = 287 (conservative).
6. **"None of the rows is needed under E": correct as a conditional.** It is consistent with 47 §7 and with the |k| ≥ K_GP GP rows being a separate object. But REFEREE 46 rejected E's feasibility as designed (71 GB, 1.5e4–3.6e4 pod-h), so the fallback probability is not small. State: "not needed **if** the energy tail is realised; 49 is the fallback record, and the fallback needs Λ ~ 1.5–2e3 plus a reweighted e-slot."

Ledger: take 49 §8's lines with "does not close" in place of "unclosable", and add "R3 checked ✓ (HESS1 1.7× loose); R5 fix pending in script".

## 2026-09-28 referee of 58, 59, 61

Read against 47 (+ its referee C1–C9), 54, 02 v14–v15. `poinc_bubble.py` RERUN (27 s): 112/112 cert=True, output identical to the committed log. `ttail_KE.log` matches 59's K_E table.

### 58 (c_E) — ACCEPT WITH NOTES
- Theorem §1 checked line by line: (i) algebra, (ii) Laplace/Mercer, (iii) p_D ≤ (4πs)⁻¹, then 2/(4παβ) = 1/(2π√ab), min_{a/b} = √(XY)/π. **Correct; c_E = 1.** Domain: any u ∈ H¹₀(D) with Δu ∈ L² is in Dom(Δ_D) componentwise (Cartesian components), for any open D; H² is not even needed. Tail u = ∇^⊥ψ with ψ = ψ′ = 0 at r = 1, 100 is in H¹₀ ✓; ψ ∈ H³ holds for T_B ((1−s²)³ bubbles are C², 61 §1) ✓; ψ″ = 0 at 100 not needed ✓.
- Hölder bridge unused: CONFIRMED. 47 §3 "which rows receive tail input" = interface (sup), GP (L²/H¹ data), Q-rows (L²); 54 §(t,t) and T→interface use sup only; 59 deletes the GP rows on D for |k| ≥ K_E and uses sup (Agmon) only in Z₂. 47's table row "[u]_¾ ≤ 0.866c_E…" should be marked UNUSED.
- **C58-1 (correction).** The bridge is GLOBAL: ‖u‖_∞ ≤ π^{-½}‖u‖^{½}‖Δu‖^{½} with global norms, so Λ_P must be the global Λ of 61 P4 (min over elements, incl. angular M/100 and radial p/(C_P·4) on the h = 4 elements). 47 §3 item 1 / 58's "Λ_P ≈ 4 local at r ≈ 100 → 20.1" is not justified by §1; either use global Λ or localise with a cutoff χ (then ‖Δ(χu)‖ picks up χ′∇u, χ″u terms — uncomputed). At global Λ = 4 one needs M ≥ 400 and p ≳ 17 on the far elements.
- **C58-2.** 58's window "θ_T ≲ 10³/C_∇" is stale: 54 §6 gives κ_ct < θ_T ≲ min(3.6e3/C_∇, 22/κ_tc). Update the status table; with c_E = 1 the 54 rows become 52/θ_T and 1901/θ_T.

### 59 (time tail) — ACCEPT WITH NOTES (option A stands)
- Level 0 re-derived: pairing with w²(v − sHv), ‖v − sHv‖ = √(1+s²)z because H is skew ✓; m(s), c(s), s* and c* = G + C_U√(G_s/ν) ✓; no-crossing needs K_E > 12.5 ✓. Correct for α = 0; for α = ½ the §2.3 commutator must enter the formula (label PROVED holds only with it included).
- Lemma ‖D²v‖ ≤ ‖Δv‖ + 2‖∇v‖: CORRECT (Grisvard radial check 2πw′(1)², div(e_r/r) = 0 trace, e_r·D²v·e_r ≤ |D²v|, quadratic solve).
- **C59-1 (pressure structure over-claimed).** "‖Δv‖² = ‖Av‖² + ‖∇h‖², ‖∇h_m‖² = 2π|m||ω_m(1)|²" is the exterior-of-disc formula. On 1 < r < R₁ with h = ω on r = 1, h = 0 on R₁ (ω(R₁) = 0 since ∇v = 0): factor (1+R₁^{-2|m|})/(1−R₁^{-2|m|}) for m ≠ 0, and for m = 0, ∇^⊥(log r) is div-free, tangential, NOT a gradient, hence in H: the identity fails for the m = 0 mode unless ω₀(1) is handled separately. Relabel "PROVED for m ≠ 0 (annulus factor); m = 0 OPEN". D1-b stays OPEN anyway; R4's K_E risk (+~200) is the real exposure.
- Z₂ weight: the ℓ¹ sum needs Σ|k|^{-(1/2+2α)} < ∞, i.e. **any α > ¼**, not "only ½". ½ is fine; claim should read "α > ¼". c_E in §4.4 is now 1 (58; V_E ⊂ H¹₀).
- E→interface via zero extension of χv: correct in principle, but ‖Δ(χv)‖ ≤ ‖Δv‖ + cutoff terms — constant not given; state it.
- K_E values INDICATIVE, reproduced from log ✓. Option B rejection ACCEPTED (level-3 compatibility Δv·n / PΔv|_wall is a genuine obstruction; B keeps all sup-GP OPEN items).

### 61 (Poincaré) — ACCEPT; consequences for 47/54 are MAJOR
- P1 COMPUTED-RIGOROUS confirmed: relaxation direction, high-block (K′−1)K′, exact band zero test, arb Gershgorin congruence all check; rerun certifies.
- P2, P3, P4 PROVED ✓ (polar-frame mode orthogonality of ‖∇u‖²_e is correct; Cartesian cross-terms are not an issue since |∇u|² is frame-invariant). Note P3's M/b_e (Cartesian shift) supersedes 47 §2.2's (M+1)/r_max.
- P5 counterexample VALID (χ r^m e^{imθ}, |m| > M, harmonic on e ⇒ Δu = 0, ∇u ≠ 0). L-W identity re-derived ✓.
- **C61-1 (consequence, MAJOR).** 47 §2.1's q₂ = max_e 2G_e/(νΛ_e²) is unproved for the angular tail. Without L-W sizing only the global q₂ = 2G_max/(νΛ²) with Λ = min_e is proved; at G ≈ 11.2, ν = 2/65, q₂ = 0.3 this needs Λ ≈ 49, i.e. M ≈ 4900 and p ≈ 190 on the h = 4 elements — infeasible. So the L-W sizing (D1-b) is on the critical path and 54's q₂/Λ-dependent rows (Λ = 4 at r ≈ 100) are conditional on it.
- **C61-2.** Radial Λ for T_B is ≈15% below 47's; resize 47/54 with the §4 table. P6 scope (P_T onto T_B, keep −L_tt⁻¹L_tc in A) agrees with RC-28 C8 ✓.

Ledger (for owner): 58 c_E = 1 PROVED (global form); 59 A accepted, pressure-structure m = 0 caveat, α > ¼; 61 P1–P4 accepted, element-local L2 FALSE → weighted L-W sizing is now critical (D1-b).

## 2026-09-28 referee of 56–57

**Reruns (sandbox, 1 thread).**
- `certinv2.py selftest synth|arb|se|fixs`: every number in 56 §4.3 reproduced digit for digit. arb n=204: +9.73e-14, RIGOROUS True. se k=0: ×1.5305 / ×1.5224. k=1: ×1.0001 / ×1.0005. k=2: ×1.0000 / ×1.0002. fixs: 1.703152e4 ≤ 4.277778e4, ×1.00000. Total < 3 min.
- `d2z_test.py 10 3 16 r,h` (R1=0.044, rdeal core = /tmp/rd/spec_core.py over a scratch copy of /root/cyl/prod): the [r] row reproduces 57 §1 exactly (Z₀ ≤ 1.52e-6, 5.9651e5, ratio 1.000002, certinv loss 4.7×). The hybrid rows (kc = −1…2) have ‖E‖_X 6e3–1.6e4 and Perron ≥ 10. kc = K gives 1e-7. 57's "every partial scheme dead in one step" is confirmed at K3.
- The `certinv2.py model --n … --s …` CLI printed `null` for the three ad-hoc sizes I tried. The costs below were recomputed by hand from 56 §5.1's flop formula.

### 56_CERTINV2: ACCEPT WITH NOTES

1. **The theorem was checked line by line and holds.**
   - Lemma V: the g-weighted ∞-norm argument ✓.
   - Lemma R: all three bullets ✓. The difference bound uses F_u ≤ c·u componentwise. The Y-version is valid for any Y, including the pass-2 W̃ ≠ pass-1 W̃.
   - The block-inverse rows are ✓.
   - The identity R*W* − RW̃ = Q*ρ_W + (R*−R)W̃ ✓ (expand Q*ρ_W = R*W* − R*W̃).
   - H − G̃ = HF_S ✓.
   - The Theorem 1 G-row and I-row bounds regroup exactly as |ΔX|·v with v = w_G + Σ(|Q̃|+|ΔQ|)w ✓.
2. **The code matches the theorem.**
   - Schur radius. Mrad covers 2γ|R||W̃| + Rrad|W̃|. The Q*ρ_W part is bounded via u ≤ max(u/w_G)·w_G, which feeds the yA from Lemma V. Assembly rounding is U|S̃| per add. ✓
   - F_v includes the residual |fl(I−S̃G̃)|v plus 2γ_{3b+2}|S̃||G̃|v plus Srad|G̃|v plus |Q*||ρ_W||G̃|v. The last term uses |ΔQ|t ≤ max(t/w_e)·dq ✓.
   - Every float product in the rows carries its own γ term, including the two-level fl(W̃·fl(G̃Q̃)) in the refinement ✓.
   - The skip filter is sound (R1) ✓.
   - Pass-1/pass-2 mixing is sound: S* and H are exact objects, and each perturbation bound uses the objects of its own pass ✓.
   - The SHA1 check on G̃ is necessary and sufficient ✓.
3. **Rounding.**
   - up(x,d) = (1+u)^{d+6}x + (d+6)·TINY is valid for nonnegative sums in any order, and gradual underflow is covered.
   - fixs_reduce: 2u|L₊| covers the single addition. Lrad·(1+4u) ✓. The orbit sign convention matches Px = x ✓.
   - **The rounding bounds are rigorous.**
   - Minor: `Elem.beta` is computed and never used. Delete it.
4. **Fix(S) (Lemma F) ✓.** It holds as stated, given a P-invariant w (the code asserts this) and exact equivariance of the discretised L*. That equivariance belongs to the proof's Lrad (R6 caveat stands). The lemma gives ‖(L*|Fix)⁻¹‖ only, which is what 26 §4 needs; it gives no statement about L* on the full space.
5. **k = 0 ×1.53 is rigorous but costs 1.53× in ‖A‖** (Y₀, Z₂) wherever a per-harmonic k = 0 block is used. It matters more for 57: the coupled core contains k = 0 and the wall modes, so the R3 looseness will likely reappear there. R3 (|F_S Q̃_f| directly) stays OPEN. Test it on the coupled core first, not on k ≥ 1.
6. **Cost, recomputed from the §5.1 terms.** At n = 3.75e5, s = 954, E = 45 (my arithmetic, not the CLI):
   - elements 3.8e14, interface 2.4e14, z 2.4e14, rows 1.9e14, refinement 1.07e15·ρ;
   - that is 1.05e15 + 1.07e15ρ flop, i.e. 2.7–4.5 h at 0.13 TF;
   - RAM 24 GB, disk 23 GB ✓.
   The claim is ∝ n²b, and **it is not sub-quadratic**. 56 says so honestly (R7).
7. **Corrections.**
   - (a) **56 does NOT meet the 55 §3.3 target.** That target is 3–5 h at n = 1e6 without Fix(S). 56 reaches 3–5 h only on the 7.5e5 ring-variable block. The uniform-Np block is 15–23 h and needs unimplemented trims. The q₂ = 0.15 block is ≥ 74 h and ≥ 151 GB ✗. The ledger must name the block.
   - (b) R9 says "55_COST_71GB, which does not exist" and 57 says "there is no 56_CERTINV2". Both statements are stale now that both files exist. Fix the cross-references.
   - (c) The campaign figure 3e2–9e2 pod-h is INDICATIVE only until the §5.2 step-2 calibration is run and ρ is measured at E ≈ 45.

Ledger: take 56 §8 with "on the ring-variable 7.5e5 block only; the uniform-Np and q₂ = 0.15 blocks do not meet the 55 target" appended.

### 57_D2_Z0: REJECT AS WRITTEN (algebra ACCEPTED; cost and "D2 solved" REJECTED)

1. **Z₀^{c←c} = 0 with A := J_c⁻¹ is correct, and trivial.** Entries 1, 2 and 4 of 64 §2.3 vanish, the θ_T window loses its upper bound ✓, and A never has to be applied numerically.
   **But the burden moves to β ≥ ‖J_c⁻¹‖_X. It does not disappear.** A tight weighted-norm bound on an inverse needs all n² row-sum contributions (56 §1 (ii)). So the inverse still has to be *certified* on every row and column-block, at cost ∝ n²·b, even though it is never applied.
   Y₀ (one solve plus residual) ✓. κ_ct via Ŵ needs one solve per band column of L_ct plus the X-norm of Ŵ over all its entries, as in 47/62. That is not "nothing to compute".
2. **The "1.0026×" tightness is against ‖|J⁻¹|‖_X, not the true induced ‖J⁻¹‖_X.** `Xnorm = Xnorm_abs(|A|)`. For signed matrices in the ℓ¹(k)-of-sup norm, the true induced norm can be up to (K+1)× smaller. As a statement about the certified quantity it is fine: bound/(float majorant) ≤ 1 + δ/(1−δ) ✓. It is also a *monolithic dense* certificate. The structured composition on the coupled operator is untested (§6.1 concedes this). 56 now gives ×1.0000–1.0005 at k ≥ 1 but ×1.53 at k = 0, which the coupled core contains.
3. **The X-norm is not a weighted-∞ row-sum norm.** certinv2 must accumulate T per (row, column-harmonic q), i.e. K_c+1 = 26 accumulators, and the skip filter must run per q. This is not implemented. The (K+1) loss otherwise stays at 1.8–6.2×.
4. **§4 cost is REJECTED.** 57's model counts only element LU (4.7Ne³) and the interface Schur (5S_c³). It omits the global row-sum work that 56 shows is unavoidable.
   Using 56's own terms with b = S_c = 1.48e4 (optimistic; certinv2 uses both copies, 2S_c), at n_k = 9e4, n_e = 1500, K_c = 25 (n = 2.3e6, E = 43, n_G = 6.2e5):
   - elements 9e16, interface 1.0e17, z 8.5e16, rows 6e16, refinement 3.1e17·ρ;
   - total **3.4–6.5e17 flop ≈ 700–1400 pod-h (0.9–1.8e5 core-h)**, against the claimed 26 h / 3.3e3 core-h (×30–50 under).
   - Memory: a single G̃ interface row block is b × n_G × 8 B = **73 GB**, over the cap by itself. The dense tridiagonal S̃ is 220 GB, which matches 57's "220 GB". RAM formula ≈ 1.3 TB.
   - "Recursive Schur" alone does not fix this. It needs column-chunked G̃ rows plus out-of-core S̃, and even then the flops stay ~1e3 pod-h.
   - At the x̄ floor n_k = 3.5e5 (n = 8.9e6), refinement alone is ~4.7e18ρ flop, i.e. ~1e4 h: **infeasible**.
   - The n_e = 800 rows make it worse: n_G grows past n/2.
5. **Open coupling that 57 does not address.** 57's own §2 shows that leaving even the top harmonic uncoupled gives ‖E‖_X ≈ 4e3 (rerun: kc = K−1 at K3 gives 6e3). The truncation K_c = 25 → harmonics 26…K_E (per-harmonic / energy tail) is exactly such a boundary. Before claiming completeness, one of two things must be shown:
   - the c↔g entries (64 #13/14, plus the 36 §4 "k > K_core" contribution) are small at K_c = 25, measured in the sandbox as K_c vs K_c+Δ with the top harmonics uncoupled at large K; or
   - K_c must be raised until they are, which multiplies the cost by K_c².
6. **What survives.**
   - Route (a) is the right *formulation*. The dead-ends are correct and useful: a-light 1e169+, hybrids, LSQ as preconditioner only.
   - Porting the X-block readout to certinv2 is a correct and necessary item.

Corrected ledger line: "57: D2 reformulated. A := J_c⁻¹ gives Z₀^{cc} = 0 exactly (entries 1, 2, 4 vanish); D2 becomes a certified β ≥ ‖J_c⁻¹‖_X on the coupled k ≤ K_c operator (radial-element structure preserved). Cost with 56's n²b row-sum model: ~0.7–1.4e3 pod-h at n_k = 9e4, K_c = 25, and it does NOT fit 71 GB as designed (G̃ row block 73 GB, S̃ 220 GB); infeasible at the x̄ floor n_k = 3.5e5. Needs: X-block (per-q) accumulation in certinv2, chunked/out-of-core interface, a coupled-core tightness test (k = 0 ×1.53 risk), and a measurement of the K_c-truncation coupling (57 §2 shows ‖E‖ ~ 1e3 for one uncoupled harmonic). D2 OPEN; INDICATIVE, refereed."

## 2026-09-28 referee of 55, 60, 63–65

Hostile pass. Read against 56, 57 (written concurrently), 02 v14–v15 and the cited docs. Scripts run: `Aw_Bw.py consts`, `z0z2_assemble.py` (reruns below), `defect_cert.py selftest` (passes). No proof file other than this log was edited.

### 55 COST_71GB — ACCEPT WITH CORRECTIONS (totals superseded)
- Arithmetic ✓ (dense 2n²·8 + workers; struct 12·nnzLU + 48·nnzL = 44 GB at 1e5; §6(ii) 300–950 + 280 + 60–160). The worker-limited wall time (R2) is a correct and new point.
- C1. The 0.13 TF "measured" rate is ≈1 GF/core, which is implausibly low for 128 cores. 56 §4 also flags it. Every certification line in 55 and 56 scales as 1/rate, so re-measure GEMM per thread count before quoting any total.
- C2. The §3.3 target is phrased as "without forming all n² entries". 56 does **not** deliver sub-n²: its flops stay ∝ n²·b. It meets the h/harm target through Fix(S) and a small interface b instead. The target was met on the ring-variable block (3.75e5 after Fix(S): 2.9–4.8 h, 25 GB). It was **not** met on the uniform-Np block (6.1e5: 15–23 h, 59 GB > 55, OPEN).
- C3. Harmonic count: with 60's G_tot ≈ 7–8, K_E ≈ 110–125, not 98–190.
- C4. **The D2 line is replaced by 57, but 57's cost model is inconsistent with 56.** 57 §4 counts element LU (≈4.7 N_e³) plus a recursive Schur, but not the exact row-sum evaluation. 56 §1/§5 shows the row sums are the dominant ∝ n²·b term for a tight weighted norm, and they are needed for the X-norm of J_c⁻¹. Scaling 56's model to the coupled core (n_c = (K_c+½)·n_k, b_c = (K_c+½)·s, Fix(S)) gives:
  - ≈ 4e2–7e2 pod-h at n_k = 9e4;
  - ≈ 8e3–1.3e4 pod-h at the x̄ floor.
  - Compare 57's 8–100 pod-h (1e3–1.3e4 core-h).
  - The memory terms m·b_c² and b_c·n_G of 56 also reach 70–165 GB. That contradicts 57's "≤ 47 GB" unless everything is streamed.
  - My estimate is INDICATIVE, but it is the honest order.
- **Recomputed total:**
  - Newton + resolution + arb: 60–160.
  - Certification (56, ring-variable, K_E 110–125): 3.2e2–6e2. Uniform-Np: 1.6e3–2.9e3.
  - D2 (57 route, 56-consistent cost): 4e2–1.3e4.
  - **Total ≈ 0.8e3–1.4e4 pod-h.** The lower edge matches 55 (ii). The upper edge is set by coupled-D2 at the x̄ floor.
  - **D2 cost, not per-harmonic certinv, is now the largest unbounded line.**

### 60 GW_ESTIMATE — ACCEPT (direction), values INDICATIVE
- The Cd_f normalisation is checked: (4/Re_D)∫₀^π ζ sinθ with ζ in μU/a units ✓.
- The literature value is consistent with what I can reconstruct. Dennis–Chang Re 40 steady gives Cd ≈ 1.52 with a friction part ≈ 0.52 (≈ 34%). Scaling by Re^{-1/2} to 65 gives ≈ 0.41, and the mean Cd ≈ 1.35–1.40 at Re 60–70 (Henderson) puts friction at ≈ 30%. So Cd_f ≈ 0.40–0.45 is plausible.
- Consistency check: ∫ζ sinθ = Cd_f·Re_D/4 ≈ 6.5–7.3, which requires sup ζ ≈ 6–7 for a single-hump profile, as claimed. I could not re-source the numbers here, so they remain UNVERIFIED but self-consistent.
- The conclusion G_W ≳ 3.8 impossible is robust: it needs Cd_f < 0.27. G_W ≈ 10–12 is INDICATIVE.
- C1. The FreeFEM k ≥ 1 amplitudes (0.330 …) must be confirmed to use the same a-based vorticity units. If FreeFEM used D = 1, they are ×2 off. This is immaterial to G_W (the k = 0 term dominates) but not to C_W or G_A.
- C2. **Consequence the other docs ignore:** K_GP = 287 is dead. 63 (E-i), 64 (τ_A = 11.22, K = 287 plug-ins) and 65 (target from 39, K_GP = 287) must be restated at K_GP ≈ 410–750, or dropped in favour of E-ii/GP-E.

### 63 NORM_A — ACCEPT WITH CORRECTIONS
- Lemma M is PROVED ✓: ‖A‖ = max_{ij}(s_i/t_j)‖A_ij‖ for X = max and Y = sum, and equality holds by concentrating y on one row block. The blockwise Z₂/Y₀ forms ✓.
- A8: C_flux = 13.60·266.5 + 6·2π·0.21·32.5 = 3.88e3 ✓.
- 43's error is confirmed. B = 1.12e3 reproduces 4.06e-10 at E = 1.56e3, and E = 3.88e3 gives 8.68e-11. E-i gives 5.6e-12 ✓.
- C1. **𝔅_w^J crude bound misses the band sum.** 𝔅_w sums over k′ ∈ 𝒦 (2K_x̄ = 50 harmonics, ρ = 1), while d½ is ℓ^∞ in k. The unit X-ball can load every band harmonic at once. So the crude bound is ≤ 50·19.8 ≈ 1e3, not 19.8, and a sharp 𝔅_w ≲ 0.45–1.4 needs per-harmonic trace constants ≲ 1e-2–3e-2. **E-i closure through Z_ct is far less plausible than stated.** The per-harmonic single-mode value is 1/√2.
- C2. The E-i numbers are at K_GP = 287, τ = 11.22, which 60 kills. `consts 750` with τ = 10 gives a Z_ct coefficient of 0.143 per unit 𝔅_w and μ₁ = 3.9e-3. Restate §3.4 there, together with C1.
- C3. `Aw_Bw.py`: mu_p uses the ∫₀^∞ integral as "an upper bound", but in aw_sharp it appears in the denominator ratio μ₁/μ_p. Either define μ_p with ∫₀^∞ consistently in §3.2, or it is not an upper bound. Also the default --K-GP is 287.
- C4. R3 (the κ_Q b-slot at ~5e6) and R8 (A0 σ_min 1.84e-7 → 5e6) remain the real ‖A‖ risks. 3.88e3 is a floor, not an estimate.

### 64 Z0_Z2 — ACCEPT algebra; plug-in verdict to be restated
- §2.2 (the inexact-core t←c entry, the θ_T window) is PROVED ✓. **57's exact coupled core removes it:** A_† = J_c⁻¹ gives ‖E^p‖ = 0, so entries 1, 2 and 4 vanish, the window's upper edge goes to ∞, and ‖A_†‖ = β. **Caveat:** that holds only on the harmonics that are exactly coupled.
  - 57 couples only k ≤ K_c = 25.
  - 64's core runs to K_c = K_E ≈ 110–125. The per-harmonic blocks on 25 < |k| < K_E still leave a c←c defect from the x̄-coupling k ↔ k ± j.
  - 57 §2 itself shows that uncoupled harmonics give one-step ‖E‖_X ~ 1e3. That was at low k; at k > 25 it is unmeasured.
  - **So ε_core = 0 is proved only if K_c(57) = K_c(64).** Otherwise it is OPEN, and the D2 cost above grows by ((K_E+½)/(25.5))³ in the element term.
- C1. **A_SS omits the exterior flux block A8 = 3.88e3**, the same omission 63 found in 43 (A_ext is plugged in as 1500). Under use_supGP = 0 it also *includes* the sup-route wall blocks b_wall = 7.7e4, W_blk and E_nw, which 63 says leave A under E-ii. The bookkeeping is inconsistent both ways.
- **Reruns** (--indicative, Ep_X = eps_round = 0):

  | scenario | Z₀ (binding row) | Z₂ | target |
  |---|---|---|---|
  | as-is | 0.72 (g) | 5.4e8 | 5.8e-15 (was 1.3e-15) |
  | bridge row off | 0.72 (g) | 2.7e7 | 1.1e-13 (was 2.6e-14) |
  | bridge off, A_ext = 3880, sup-wall blocks removed (consistent GP-E) | 0.78 | 3.3e6 | **7.5e-13** |
  | same, with z_gg = 0.1 | 0.62 | — | 1.3e-12 |

  The binding terms are now **placeholder** rows (z_gg, z_cg, κ_ct) and A_TS·bridge. The verdict "FAIL" is an artefact of plug-ins plus the bookkeeping error. The honest label is INCOMPLETE. The residual target sits at ~1e-12 in the consistent scenario.
- C2. The tail-trace gap (§2.4) is **confirmed real**. The T-row reads ω, ∇ω and P̃ on [98, 99], and level 2 gives only H¹ for ω_t. The "tail-free last element" remedy is not free: the core resolves only |n| ≤ M_e there, so the angular tail still needs the level-3 local bridge. It is one gap with two names, and it BLOCKS as stated.
- C3. The time-tail entries 7, 8, 13 and 14 (R8) have no derivation, and after 57 they bind Z₀. They are now the top Z₀ item.

### 65 DEFECT — ACCEPT method; target and R1 corrected
- Exact integer-product evaluation, no aliasing, time tail exactly 0 above 2K_x̄: ✓. Selftest passes.
- **R3 closed:** 1/cos(πM/n_t) is valid for real trig polynomials (van der Corput–Schaake: t(x) ≥ ‖t‖cos(M(x − x*))).
- **But three code issues:**
  - `ehlich_zeller(p−1, nr)` uses 2·nr where the Lobatto grid of nr points is a 2(nr−1) circle grid. Use sec(π·deg/(2(nr−1))). The factor is currently slightly too small, so it is not rigorous.
  - `grid_max = |V.real|` is valid only for Hermitian C. Assert it, or use |V|.
  - The float error term u(log₂n + 3)‖C‖₁ assumes pairwise summation, which einsum does not guarantee. Use γ_n.
- C1. **Wrong target.** Y_tgt = 3.5e-7(1−Z₀)² is taken from 39's sup-route ‖A‖ = 7.74e4. On the energy route, Y_tgt = (1−Z₀)²/(2Z₂) with 64's Z₂ = 3.3e6–5.4e8, i.e. **1.5e-7 down to 9e-10 ×(1−Z₀)²**, up to ×400 tighter. Redo every §4.2 budget from 64.
- C2. **Precision:** the "direct route needs no dd" argument is sound for Y_S. It is **not** shown for the (I−Q)L C F_S part of Y_T, where the Newton-step noise (‖y‖ ~ u‖x̄‖) is pushed to high degree by the advection products. My estimate is ~1e-11–1e-10 at the wall element, which is comparable to the tightened ‖F_T‖ budget. The X-norm of y also carries derivative/weight amplification (p²/a·W), so ‖Jy‖_X ~ 1e-11–1e-9, not 1e-14. Measure both; dd may be needed after all at the tight target.
- C3. **R1 correction of wording, same severity.** Demodulated J plus physical T is generically still a direct sum. But it is badly oblique: e^{ikS}J has large high-polynomial content, so ‖P_T‖ ~ 1/sin∠(J, T) ≫ 1. That is the real defect, and it kills both C F_T = 0 and ‖P_T‖ = 1. The w-frame fix loses Poincaré for |k| ≳ Λ_P/g_S ≈ 8 in the far elements. **This BLOCKS 47's tail coercivity** until D1 chooses between a non-demodulated core and a re-sized Λ_P.
- C4. §3.2(c) "L C F_S ≤ 75 < K_GP": under E-ii this needs K_E > 75. That holds at G_tot ≈ 7–8 (K_E ≈ 110–125) but not at G = 2.5 (60).

### Overall: what genuinely blocks
1. **The tail-trace/bridge gap on A = [98, 99]** (64 §2.4). It needs a level-3 local bridge, whichever remedy is chosen. Structural.
2. **The w-frame vs physical tail (65 R1).** This is a coercivity or obliqueness failure of the energy tail itself. Structural, and it must be decided in D1.
3. **D2 is only half-solved.** 57 removes the Z₀ obstruction on k ≤ 25, but:
   - (a) its coupled certinv is unbuilt, and its cost is under-modelled by ×10–100 against 56;
   - (b) the 25 < |k| < K_E band still carries an uncoupled defect.
4. **Undefined time-tail coupling entries** (64 R8). They now bind Z₀.
5. **Unknown A0/A1** (σ_min 1.84e-7; κ_Q b-slot ~5e6). Either can dwarf 3.88e3.

Not blocking, only a correction: 55's arithmetic, 60's direction, Lemma M, and 43's omission. **The 1e-12 working target is neither met nor excluded:** the consistent GP-E plug-in run gives 7.5e-13–1.3e-12.

## 2026-09-28 referee of 44, 50, 52, 54, 62
Reruns (all float unless stated; each < 3 min): `brow_target.py 810 363` (reproduces 5.45e-11 / 3.08e-11), `brow_c01.py` (arb, reproduces c₀/c₁ table), `etail_gamma.py` (γ_m² = m/(3m−4) to printed digits, flat 1/3), `wallblock_arb.py --k 3 --nout 200 --ncex 200` (arb: G 134.6, m 631.59, f 66.058, matches 50 §3.1), `glue2d_schur.py 1d` (matches 62 §4.3 rows). Own checks: flat-wall γ² = 1/3 by hand (ω = (1−2y)e^{−y}, E = 3, ‖∇π‖² = 1) ✓; MP test for complex U (200 random 8-mode fields, r ∈ [1,4]): sup r|∇U| / max_{|z|=1}|∇U| = 1.000 ✓.

### 44 (wall b row) — ACCEPT formulas with one proof repair; numbers INDICATIVE; headline target REJECTED as stated
- B1 (proof gap, fixable). Lemma MP's proof treats f = ∂ₓU − i∂ᵧU as carrying |∇U|; that holds only for real U. ω_k is complex. Repair: U = h₁ + conj(h₂), |∇U|² = 2(|h₁′|² + |h₂′|²), and |zh₁′|² + |zh₂′|² is subharmonic and → 0 at ∞, so the max principle still gives sup r|∇U| ≤ max_{|z|=1}|∇U|. The statement survives (numerically confirmed); the written proof must be replaced.
- B2. The tail extrapolation |A_n − M_n| ≤ 2ε₀(N)(N/n)env_n is **not a bound**. ε₀ is measured on 8 modes, and the check shows ratios up to 1.37 (asymptotic) and 26 (pre-asymptotic). "×2 safety" is a heuristic. Until the O(s²/n) remainder of Lemma M is written, every |n| > NP tail is INDICATIVE. At NP = 1024 and k = 3000 the tails are > 50% of b, so this is not "low leverage" off the converged runs.
- B3. The sup over r_e ∈ {1, 1+0.3/s, 1.5} is **not a bound**. R is not harmonic, and the dense grid was run only at k = 26, NP 256. Needs a Lipschitz-in-r_e grid.
- B4. **Headline 5.4e-11 is not valid.** B = B_int + b_wall needs B_int = sup of the interior b, including near the wall. 24's near-wall 6.34e3 IS that near-wall interior value, and it is OPEN, not a separate "worst case". The consistent (still INDICATIVE) number is **3.1e-11**. Also, 44 uses θ* = 0.0893 while 52 adopts 0.087 (b(m) at k = 26 → 828).
- B5. E(i) needs k ≥ K_GP → ∞. The computed range is s ≤ 202; §4 is a mechanism, not a proof. Correctly labelled OPEN.
- Verdict: route N is sound and a real improvement (×50–100 on b). Ledger as "REDUCED, INDICATIVE, target 3.1e-11 (not 5.4e-11)". Fix the MP proof.

### 50 (wall/drift arb) — ACCEPT as C-R per k, with qualifiers; the threshold claim must be downgraded further
- A1. "C-R" is too strong in three places:
  - (i) R2's elementary majorants are numpy/glibc with a 1+1e-9 margin. The margin is ample (worst error ~1e-12 relative), but glibc is not certified. Label it "float-with-margin". A 20-point arb spot check is cheap and should be done.
  - (ii) R9: the Gronwall derivative sups and the outer tail-disk constants are unreviewed. **An independent line-by-line pass is still required.** The k = 3 rerun reproduces the numbers, which only shows reproducibility.
  - (iii) 45 R7 (all harmonics evaluated at K) is inside the δq chain, so δq is not C-R even given G_W and C_W. Call it "C-R modulo 45 R7".
- A2. Large k: the d½ slots are OPEN beyond K_max, and §1.6(c) shows the only cheap route grows like √k. Correctly stated. This is a hard gap under any framework that keeps d½ at large k.
- A3. **δq gap (0.80 vs 0.50 at G_W = 3.95).** 50 says the pod will cut the GP excess to ≈ 3%. But the chain alone (float M substituted) is already ×1.16: 0.356·1.16 + q (0.143) ≈ **0.556 > 0.5 even with an exact GP stage**. So the pod run at the listed grids is **not** expected to certify 3.95. The envelope/cell spreading (13–32%) must also shrink, or the certified threshold will be below 3.95. Plan the pod G_W list with that in mind (the listed 3.8/3.95/4 scan is fine, but expect the cut near 3.5–3.8).
- A4. Runs are at Ω = 0.42 and not at Ω̄, and there is no Ω-interval mode (R10). Every C-R number is per-(k, Ω) point only.
- Verdict: good engineering. Λ's sup over k ≥ K is a genuine PROVED improvement. Label everything else "C-R per (k, Ω), float-with-margin in elementary majorants, pending §1.2 review".

### 52 (collar large k, e-block under E) — ACCEPT the k^{7/8} rate (as sketch) and the recommendation, conditionally
- The exponent is right: |k|ℓ_k^{1−α}/ν ∝ k^{(1+α)/2} = k^{7/8}. The decreasing E_H/k^{7/8} (34.7 → 30.9) is consistent. 43's k^{0.75} proviso is correctly killed.
- The k-range argument is correct **given GP-E**. For |k| ≥ K_E the D-component leaves the sup framework, so there is no e-slot collar. But GP-E is INDICATIVE (C9), and 65 R1 (w-frame/obliqueness) currently **blocks** the energy tail's coercivity. So 3.94e2 is conditional on two open structural items; the fallback 1.57e3 is the number to carry until D1 is decided.
- The log-linear interpolation is conservative, because the log slope rises (0.35 → 0.80 → 0.84), so it is convex in log-log. ✓ (R8 can be upgraded from "≲ 3%" to "upper estimate").
- θ = 0.087 is justified by "while the wall block (1.8e4–3.9e4) binds". After 44 the wall b row is ≤ 8.1e2 (INDICATIVE), so that premise is stale. The θ choice should be re-optimised jointly with 44 (the ~1e2 at stake is minor).
- Verdict: ACCEPT (INDICATIVE). Ledger the e-block as "3.94e2 conditional on GP-E and 65 R1; else 1.57e3".

### 54 (energy-tail fixes) — ACCEPT −PΔv coercivity; two omissions; §6 is superseded
- The −PΔv test is correct: ⟨iΩku, −PΔu⟩ is purely imaginary; ν‖PΔu‖² = ν(‖Δu‖² − ‖∇π‖²); the pressure drops. Checked by hand: γ² = 1/3 in the flat limit. The sup over m > M_w relies on the observed m/(3m−4). The 4×4 system is symbolic-feasible, so do it.
- E1 (omission, numerically tiny). q_π omits the transport-pressure term **outside** the wall element: |⟨(U·∇)u, ∇π⟩_{r>1.5}| ≤ sup|U|·leak·γ‖∇u‖‖Δu‖ with sup|U| ≈ 1, not G(r−1). At M_w = 263 the leak is ~1.5^{−263}, so it is negligible, but the formula must include it.
- E2. κ = 0.4655 = 0.7(1 − γ²) is correct arithmetic (‖T‖ = 69.8 ✓). But it rests on the INDICATIVE Λ₁ = Λ₂ (doc 61), on the ASSUMED G_full = 2G_sym, and on the wall Λ = 175. It is not a bound yet.
- E3. N1 (r = 100 trace lift) is a real hole created by C1(b). It is correctly flagged, and it must be costed before X_E is a complete space.
- E4. **Inconsistency with 62.** 54 §6's A-blocks (A_TS = −T L_tc C_S, so 3.53e4·θ_T·κ_tc and the cap θ_T ≲ 22/κ_tc) are written for 47's parametrix gluing. 62 replaces that with the Schur block inverse, where the off-diagonals are ‖L_tc C‖/γ_Σ and κ_ct/γ_Σ and there is no θ_T > κ_ct condition. The 3.53e4 row and the θ_T window must be **recomputed** in 62's blocks. As written, they are obsolete. The C6 "1.05ν" rule is likewise moot under 62.
- Verdict: ACCEPT §1–§3 (with E1 added); §4 sizes INDICATIVE; §6 SUPERSEDED pending recomputation.

### 62 (gluing) — identity CORRECT, but the stated requirement is misplaced; a real conflict with 54
- G1. **Re⟨Σu, u⟩ = Re⟨Lx, x⟩ holds for any direct sum J ⊕ T**, as long as all blocks come from one sesquilinear form b(x, y) = ⟨Lx, test(y)⟩ and C is the exact L_cc⁻¹. H²-orthogonality is **not** needed for the identity. It is needed only to pass from Re b(x, x) ≥ γ‖Δx‖² to γ‖Δu‖² (‖Δx‖ ≥ ‖Δu‖). With an oblique tail you lose a factor sin²∠(J, T), which is exactly 65 R1's defect. So R2 should be restated: "identity always; coercivity transfer costs sin²∠". With certinv's approximate C there is an extra term Re⟨(I − L_cc C)L_ct u, z⟩ = O(ε κ_ct²)‖u‖². It is small but must be booked in γ_Σ̃.
- G2. **Conflict with 54.** Lemma (a) uses 47's ⟨·, −Δ·⟩ energy identity. 54 moved the tail to the −PΔ test because of the wall pressure. With −PΔ, graph coercivity needs ν‖PΔx‖², and x contains the core component z = −C L_ct u. Low-m core modes have γ_m² up to 0.86 (m = 2), and ⟨Δu, Δz⟩ = 0 does not give ⟨PΔu, PΔz⟩ = 0. So (a) does not transfer to 54's pairing without cross terms ‖∇π_z‖·‖∇π_u‖. Either prove (a) in the −PΔ pairing, or rely only on the computed form (b), γ_T − λ₊(sym P), with γ_T from 54 **and** P built in the same −PΔ pairing.
- G3. The sector retraction (§2) is sound: a local basis does not commute with ∂, so the coupling is |U|Λ. Constant-U Fourier ‖S‖ ~ 1e-27 vs splines 7–8 confirms it. Recommending sectors again under the Schur route (E2) is consistent, but E2's 5.2e5 rests on an ASSUMED wake geometry and ×1.25 overhead.
- G4. Models: pressure-free, k = 0, 128 × 12. γ_Σ ≥ γ_T on every row is encouraging, not evidence at Pe ~ 10 with a wall.
- Verdict: ACCEPT the Schur-coercivity construction as the gluing (a genuine fix; it removes the Péclet² contraction). The requirements to ledger are G1's restatement and the G2 pairing reconciliation with 54 (BLOCKING for lemma (a), not for (b)).

### Net
Nothing here closes a structural gap. 44 and 62 are real improvements. The valid wall-b target is **3.1e-11 (INDICATIVE)**, not 5.4e-11. The G_W = 3.95 drift threshold is **not certifiable at the current envelope grids even with a perfect GP stage**. 54 and 62 must be re-reconciled (pairing and A-blocks).

## 2026-09-28 referee of 68–70
Reruns done (<10 min): `ttail_coupling.py` (reproduces the ttail_coupling.log values exactly: glue design G12 K290 Γ_E 0.684, c_∞ 3.14, β_gc 1.38, ‖S_g‖ 1.16, ℓ_cg 0.024); `z0z2_assemble.py z0z2_inputs_a4.json --indicative` (Z₀ = 74 row g, Z₂ = 1.06e9, Y₀ = 9.9e-8 ✓); log checks of d2b_logs and a5/sD.log (s_D values ✓, bordered σ_min 3.19e-7 at N20 ✓). Hand checks: c_∞ closed form (3.144 incl. ±k ✓), Lemma 69-G identity and polar boundary term ✓, Lemma 69-T pairings ✓, cutoff constants ✓, Lemma B algebra ✓.

### 68 (D2 banded) — ACCEPT the DEAD verdicts and the measurements; the extrapolation and cost are optimistic
- Majorant DEAD ✓. The Perron argument is valid: min over positive diagonal D of ‖D⁻¹|E|D‖ ≥ ρ(|E|), so ρ(|E|) > 1 excludes every diagonal weighting. Caveat: this kills block-majorants only; ρ(E) = 0.02–0.39 says a computed-product (non-majorant) certificate is not excluded — that is route (a).
- Coupling decay and ‖(J⁻¹)_kq‖ decay: logs present, consistent.
- Z₀(B) law ✓: per-harmonic ratios from the N10 K16 row are 0.40–0.55 (mean ≈ 0.46). But **the stated B formula applied to the stated inputs gives B ≈ 19.8–20.4 in the sandbox (doc: 17–19) and B ≈ 29.8–33.2 at pod (cond ×1e2–1e3, ρ = 0.5; doc: 25–32).** The lower end B = 25 is not supported by the doc's own inputs; W ≈ 67–73, not 57–71.
- **Cost model understated (~7×).** §4 keeps K·W² and drops the K/c window factorisations ∝ W³ it itself names. With c rows per window of width c + 2(B+3), cost ∝ (K/c)(c+a)³, minimised at c ≈ a/2: K = 290/B = 25 → 2.8–5.7e5 pod-h; K = 340/B = 32 → 0.5–1.0e6 pod-h (doc: 0.4–1.5e5). Banded then beats dense (1.1–3.5e6) by only ~3–4×. Unless factorisations are shared across sliding windows (not shown), "0.4–1.5e5" must be withdrawn.
- The raw-orbit run in §7.1 was "launched" but not reported.
- **Suggested next test (energy bound for L_k(Ū)⁻¹, oscillatory coupling only): PROMISING as a measurement, lukewarm a priori.**
  - It is cheap and decisive: it is per-harmonic, so k up to 300 is reachable in the sandbox, which contradicts §7.2's "needs dense K ≥ 100".
  - Against it: J_kk in 68 *is* L_k(Ū) + ikΩ, and J_{k,q≠k} *is* the oscillatory coupling. So 68's own ‖J_kk⁻¹J_{k,k±d}‖₂ ≈ 4–9 (k ≤ 16) is already the ℓ² version of the test, and it fails at k ≤ 16. An analytic energy c* with Ū instead of U barely moves (C̄_U ≈ C_U, Ḡ ≈ G). Only a *numerically certified* per-k ‖L_k(Ū)⁻¹‖_E can help, and the cylinder mean-flow resolvent is strongly non-normal; L₁(Ū) is near-marginal (mean-flow marginality), so low k stays coupled regardless.
  - For it: the Neumann condition needs roughly C_osc/√(νkΩ) + G_osc/(kΩ) < 1, i.e. kΩ ≳ 8, so k ≳ 20–50 — IF the certified resolvent reaches its 1/(kΩ) regime there.
  - Do it as a composite ‖L_k(Ū)⁻¹Π_osc‖ in the E/g-norm (not a norm product), on the rdeal Ū, for k = 1…300. The E↔X interface mismatch (69's κ_Q^B, heuristically ∝ √k) must be carried in the same test.
- Verdict: ACCEPT §0–§3 (INDICATIVE). §3's B values should be corrected (sandbox ≈ 20, pod ≈ 30–33) and §4's cost withdrawn/recomputed. A3 OPEN ✓.

### 69 (time-tail coupling) — formulas ACCEPT; the doc is written in the superseded pairing and gluing
- Lemma 69-G ✓. Checked: the null-Lagrangian identity, R₁e_r·(u·∇)u = −|u|² + u_θ∂_θu_r − u_r∂_θu_θ after using div u = 0, the cross terms ≤ M_e∫|u|², and the value 0.523 + 0.132 = 0.655 ✓.
- Lemma 69-T ✓: the viscous terms are imaginary under H, the transport IBP is valid given U = 0 at r = 1 and u_t = ∇u_t = 0 at r = 100, and the N₀ pairing is pressure-free. Γ_E, c_∞ (α > ¼) and the cutoff constants are ✓. The Fourier-Agmon ½ remark is correct (the optimal weighted C–S gives ½); it is unusable at the wall, as stated.
- m = 0 pressure ≡ 0 ✓ (the same content as 72 P3). Nit: the annulus factor at m = 1, R = 98 is 1.00021, not ≤ 1.0002.
- The NK rerun reproduces (Z₀ 12.6–74; best 0.98). Two notes:
  - Even case E1 fails Z₂ by ~10⁹ (2Z₂Y₀ ≈ 20 against a target Y₀ of 4.6e-17). "Marginal" understates it.
  - θ_T* = 0.1 and θ_g* = 1e3 sit on the scan-grid edges (A1, H1).
- **Inconsistencies with 72 (Stokes pairing), BLOCKING for the labels:**
  - (i) 69 uses the −Δ pairing (tests −HΔu, the g-norm in ‖wΔv‖, "PROVED given D1-b"). 72 fixes A = −PΔ everywhere, and the E level-2 pressure is then exact with no D1-b residue. 69's Γ_E, Lemma 69-T and §6 Lip rows must be re-derived in ‖wAv‖.
  - (ii) Agmon then costs ‖Δv‖ ≤ 5.26‖Av‖, so **c_∞ ×2.29 (3.14 → ~7.2)**, together with every Lip row carrying c_∞ or a₂.
  - (iii) ‖T‖ = 46.4 (69) against 68.8 (72) / 69.8 (75). The Lemma 69-T outputs grow with X, so S_g and ρ_TE get worse (S_g > 1 at Λ_P = 4, and likely ≈ 0.9 at 6.03).
  - (iv) There are two different "PROVED" cutoff constants: 69's cubic χ with ‖Δv‖, and 72's quintic χ with 1.0999‖Av‖. Keep 72's.
- **Inconsistencies with 75 (Schur window):**
  - (v) 69 glues with 47's parametrix (A = C + B(I − LC), with ‖S‖, E^p and κ_ct/θ_T entries). 75 adopts 62's exact Schur block, where c←t = t←t = 0 and there is no ‖S‖, but the core defect must satisfy ε ≲ 5e-3. 69's requirement list (‖S‖ ≲ 0.3, ‖E^p‖ ≲ 0.01, the "t→c→g→t loop") is therefore stated in a superseded gluing. T⊕E must be re-glued as one Schur block with the same C.
  - (vi) The "global" Λ_P main row is 4 (61) in 69 and 6.025 (54) in 75.
  - (vii) 75's θ_T window edges are set by the 64 placeholders 13/14, which 69 now replaces (e.g. t←g ≥ 1.43θ_T/θ_g). The window [1.25, 49.7] is stale.
- Verdict: ACCEPT Lemmas 69-G and 69-T, Γ_E, c_∞ and the m = 0 claim as mathematics. Values INDICATIVE. **Re-derive in the A-pairing and the Schur gluing before ledgering.** The NK FAIL stands.

### 70 (border / core) — ACCEPT Lemma B and the ill-posedness claim; minor fixes
- Lemma B ✓ (checked by hand): EM = M̂ uses e_φᵀC = 0; Pu = We_Ω; VWe_Ω = −Ŝe_Ω, so the field←border block is −WŜ⁻¹ and the border←border block is Ŝ⁻¹ + e_Ωe_φᵀ.
  - Item 5's "Â invertible iff M and Ŝ are" is misstated: M invertible does not imply Â invertible. The proof establishes only the sufficient condition (dim ker A = 1, φ·t ≠ 0, ℓ·u ≠ 0, index 0), which is what is used.
  - Status item 6 says the (Ω, phase) entry is "exactly 1"; the lemma gives −1.
  - Observation: u = −∂_τω̄ ∝ t, so ℓ·u ≠ 0 ⇔ algebraic simplicity of Floquet multiplier 1. The measured |ℓ·u|/|u| ~ 1e-4 enters ‖Â⁻¹‖, so it must be tracked in the certificate.
- 63's A0 Schur being ill-posed at an orbit: ✓ PROVED by the kernel alone. The 1e13–1e14 float numbers are rounding artefacts of an exactly singular A′ and should not be quoted as values.
- Fill remainder u_hiφᵀ: "small" is unsupported. With raw ‖L_k⁻¹‖ ~ 1e4–1e5 and |u_k| ~ k·0.45^k, ‖P_hi u_hi‖ is O(1e2–1e3) unless k_c ≳ 15–20. Recommend an exact Sherman–Morrison fill on the full block-diagonal P (one extra solve, scalar 1 + φᵀPu) instead of splitting the fill.
- k = 0 drag loop: data reproduce (s_D passes through 0 between N18 and N20). A real sandbox risk ✓, but "discretisation, not physics" is not established: the states are non-orbits (|F| up to 9e4) that are prolonged differently per N. Keep it INDICATIVE until it is rerun on the rdeal orbit (R1).
- A1 spec ✓ in structure.
  - q_j = ‖−Δv_j‖ is valid (conservative) under 72, since ‖Av_j‖ ≤ ‖Δv_j‖, but certinv must run on the A-pairing rows (72 §1.3).
  - The "collocation rows: data scale" option is not a bound on L² data (point evaluations are unbounded) and should be deleted.
  - The ℓ²_k Cauchy–Schwarz composition ✓, given ℓ² data in k.
- Verdict: ACCEPT (Lemma B PROVED, after fixing the item-5 wording and the sign). A1 values OPEN ✓. The new k = 0 risk is ledger-worthy as INDICATIVE.

### Net (68–70)
No blocker closes. A3: the banded route costs ~3–10e5 pod-h, not 0.4–1.5e5; the energy-resolvent test is the right next measurement. A4: the entries are derived but must be redone in the Stokes pairing and the Schur gluing, and the NK fails by far on Z₂ as well. A5: Lemma B replaces 63 A0, and the k = 0 drag loop is the live risk.

## 2026-09-28 referee of 74–76

Reruns (this session, 2 cores): `certinv2 selftest split/synth/arb/se` PASS and reproduce 74 (split worst 0.036; arb +7.88e-14; SE k=0 ×1.0009 (w=1) / ×1.0027 (random w), each ≈ 3–19 s). `selftest par` **FAILS under default BLAS threading** (see 74-P1); it passes with `OPENBLAS_NUM_THREADS=1`. Bundle `cert/pod_bench_bundle.b64` decodes byte-identical to the current 4 files ✓. `b12_theta_window.py` reproduces the 75 log. `defect_cert.py selftest` PASS (3.1 s, not "40–50 s").

### 74 (certinv2 v2) — ACCEPT Lemmas S and N; three fixes
- **Lemma S ✓ line by line.** (i) A₁ is on the grid 2^{σ−a} ⊇ ulp(A_il), so A₂ is exact. (ii) The integers are ≤ 2^a·2^b, and k ≤ 2^{lk} gives partial sums ≤ 2^53 quanta, so exact in any order, with or without FMA, for a classical GEMM. (iii) The error decomposition is correct: γ_k|A₁||X₂| ≤ γ_k·ra₁⊗2^{τ−b−1} and γ_k|A₂||X| ≤ 2^{σ−a−1}⊗cx. Three roundings are absorbed by (1+4u), and |B−P₁| ≤ |aa|/(1−u) is covered.
  - **S-1 (edge hole, minor).** `_split` clips the scale at −1070. For a row or column with max < 2^{a−1070} (≈ 2^{−1045}), the actual grid is 2^{−1070}, so |A₂| ≤ 2^{−1071} > 2^{σ−a−1}, and the majorant `si`/`tj` understates it. The −1020 guard is on σ+τ−a−b, not on σ−a and τ−b separately. Fix: also fall back when min(σ)−a < −1070 or min(τ)−b < −1070. It cannot trigger on SE data.
  - The split loses to the classical bound at a dynamic range ≥ 1e30 (median ×1e-3 at 1e30, ×1e9 at 1e100). The 1e-7 to 2e-5 figure in §1.1 holds only for ranges ≤ 1e8. Wording only.
- **Lemma N ✓** (standard Neumann series in the operator norm on ℓ^∞_w). The code rounds ρ and θ upward, and the θ ≥ ½ fallback is right. The docstring says the default is "outer"; the code default is "both". Fix the text.
- **74-P1 (parallel determinism, overstated).** On this box, W=1 (parent BLAS = 2 threads) and W=2 (workers at 1 thread) give the same bound but **different c_F (2.0788e-15 vs 2.0567e-15) and deltaD_max**. That is the element-float dependence that S4 already allows. So item 8's "c_F, S̃, … bitwise identical" holds only at equal BLAS thread counts, and `selftest par` asserts c_F equality and fails. Rigour is unaffected, since each run is rigorous and G̃ is hash-checked. Fix: compare bounds only, or pin the parent's BLAS threads to `blas` inside `certify2` (the W=1 path ignores `--blas`). pod_bench stage 1 runs at `thr 1`, so it passes there.
- **pod_bench safety.**
  - Default LIMIT=60 with 0.5 s PSS sampling on a 60 GB pod gives the kernel OOM a head start. A single `np.eye`/`Z@C` allocation can add GBs within one sample. **Set the LIMIT default to 50** (and `--mem` = 0.8·LIMIT = 40).
  - Stage 2b (128 processes × numpy ≈ 20–30 GB) has no guard. That is acceptable, but note it.
  - If `os.setpgrp()` fails, the swallowed exception makes `killpg(getpgrp())` kill pod_bench.sh itself. Make that a hard error instead.
  - BIG=1 at 3.75e5 has no lower value (skipped above 2.5e5) ✓.
  - Otherwise the bundle, stages, summary and kill-guard are correct. The script is **safe under 60 GB with LIMIT ≤ 50**.
- S5(e) stands: ×1.0009 has only been shown at E = 6. The pod rate is still OPEN.
- Verdict: **ACCEPT (Lemma S, Lemma N PROVED)**. Apply the S-1 guard and the P1 test fix before stage 1 runs on the pod, and set the LIMIT default to 50.

### 75 (θ_T window) — ACCEPT the block algebra; numbers stale/placeholder
- **Block algebra ✓ by hand.** Using C L_cc = I − R and Σ = L_tt − L_tc C L_ct with the same C:
  - (AL)_ct = C L_ct − C L_ct Σ⁻¹Σ = 0;
  - (AL)_tt = Σ⁻¹Σ = I;
  - (AL)_cc = I − R − C L_ct Σ⁻¹L_tc R;
  - (AL)_tc = Σ⁻¹L_tc R.
  - So the c←t and t←t entries are exactly 0. Row c = ε(1 + κ_ct g β), row t = θ_T g β ε ✓.
  - The 62 §4.1 correction is right: β = ‖L_tc‖, not ‖L_tc C‖, because R sits to the right. **Apply it to 62.**
  - R1's C̃-vs-C term must be booked in the script. The script's row c omits it.
- **Units.** 75's "target" is (1−Z₀)²/(2Z₂‖A‖), a residual level. 76's Y_tgt is a Y₀ level. They differ by ‖A‖ ≈ 4e3, so do not compare them directly (see 76-C).
- **Status items 4 and 7 are inconsistent.** Z₀ < 1 is non-empty for ε < 5.2e-3 (the table's row at 5e-3 is non-empty). "ε ≲ 3e-3" is the condition for target ≥ 1e-12. State both.
- **κ_R vs κ_R².** Not a real discrepancy: 58's 20.1 = κ_R·0.564/Λ with **Λ = 4** is the per-unit constant, and the Lip entry in the κ_R-weighted Y_S carries a second κ_R. **κ_R² is correct.** But 75 evaluates B_I with Λ_P = 6.025, while 47/58/64 use the local Λ ≈ 4 on [98, 100]. So B_I = 5.7e3·c_E, not 3.8e3 (×1.5), and the lower soft edge becomes ≈ 11. (The 69 referee's item vi is the same issue.) Also, per the 69 referee (vii), the window edges come from superseded 64 placeholders.
- **ε ≲ 3e-3 against 68.** 68 gives Z₀(B) ≈ Z₀(2)ρ^{B−2} with Z₀(2) ≈ 3e4–3e5 and ρ ≈ 0.45–0.5.
  - Reaching 3e-3 instead of 1 needs about 8 more bands: B ≈ 25–29 in the sandbox, so W = 2B+5 ≈ 55–63. At pod conditioning, W ≈ 73–87 against 57–71.
  - Cost rises ×1.7–2.4 on top of 68's (already corrected) 3–10e5 pod-h at K_E ≈ 290–340.
  - **So under Schur gluing, the core must be a coupled inverse accurate to 3e-3 on every harmonic < K_E. That is unaffordable unless K_E is lowered analytically.** This hardens A3/BLOCKER 3; it is a program-level blocker, not a 75 defect.
- R3 (β possibly ≫ 1) is the right worry. β must enter D1-c now.
- Verdict: **ACCEPT §1–§2 algebra (PROVED); §3–§4 numbers INDICATIVE and stale** (Λ, the 64 placeholders, and the 72 pairing for g). Ledger lines 1, 3, 4 and 5 of §7 are OK. Line 2's "OPEN discrepancy" → resolved to κ_R² with Λ = 4.

### 76 (defect v2) — ACCEPT B1–B4 and the precision verdict; the 76-D finding is a structural blocker
- **B1 ✓.** EZ on {cos(jπ/n)}_{0..n} with d < n gives sec(dπ/(2n)). n = nr−1 and d = p−1 match the call.
- **B2 ✓.** sup|P| = sup_φ Re(e^{−iφ}P), which has the same degrees.
- **B3 ✓.** γ_{N+16} relative to ‖C‖₁ overcovers the three-stage complex contraction (each stage ≤ γ_len + √2γ₂). The coefficient-conversion error u‖C‖₁ is absorbed only by the 1.01 margins. Make it an explicit term.
- **B4 ✓** (centre p_a + p_b).
- **The double-precision failure measurement ✓ in logic.** x̄ is exact dyadic, so evaluation is fine. What fails is the size of F(x̄) for a double-stored iterate. Both noise models and the ×5–20 production factor are INDICATIVE, but the conclusion is robust: the white model is ×15 over at sandbox resolution, and the X-side gives 5e-8 against 2.9e-9.
- **Extended precision plus refinement is sound in outline.** Store in dd, evaluate QF exactly, solve in double, contract by ~κu per step. Two caveats:
  - (a) κ(QLJ) ≤ 1e10 is assumed, not measured (57's ‖J⁻¹‖ ≈ 1e6 × ‖J‖).
  - (b) Refinement drives **QF**, not F_T. The tail slot then relies on the resolution rule (ε_top ≈ 1e-14).
- **76-C (targets).** §3 is computed in 64's direct/parametrix gluing (A_TT = θ_T/(ν(1−q₂)), θ_T = 3.16). 75 moved to Schur gluing (a_TT = θ_T g ≈ 82θ_T, θ_T* = 12–31). Redoing the slot with 75's rows gives 0.2·Y_tgt/(gθ_T) ≈ 2e-12 (z_gg = 0.5) to 2e-11 (z_gg = 0.1). That is the same order as 9.9e-12, so the conclusion stands, but **the numbers must be restated in one gluing.**
- **76-B, cleared-row cancellation ✓.** Q does not commute with multiplication by the non-polynomial Th³e^{2ξ}. The ×30 counterexample is valid, and the ‖F‖² − ‖QF‖² route is correct.
  - It requires rigorous ‖F‖². That is exact moments on SE (1/r^k), but on the sine-map core the weight 1/(Th⁶e^{4ξ}) has no closed form and needs arb quadrature with an error bound.
  - The digit loss is ~2·log₁₀(‖F‖/‖F_T‖), which is fine in arb.
- **76-D, collocation ≠ continuum at O(1): implications.** Beyond the refinement, this hits Z₀ and certinv, not only Y₀.
  - Every NK quantity is taken on the continuum operator. The core block entering R = I − C L_cc, and the matrix L certified by certinv (38/56/74: `se_block` is the nodal PcHarmSE / spec_core collocation Jacobian), must be the **Galerkin (continuum-projected) matrix of the continuum operator**, or be linked to it with a rigorous radius.
  - On the sine-map core that radius is O(1) relative. Lemma N's θ = β·‖Lrad‖ ≫ 1, and 75 needs ε ≲ 3e-3. So a collocation C/L is **fatal there**.
  - Answer to the question: **yes, the certified core must be Galerkin, or collocation must be shown to agree with the Galerkin rows to ≪ 3e-3 relative**. For example, polynomial cleared SE rows with de-aliased/over-integrated nodes, where collocation of a polynomial of degree < node count is exact interpolation. The difference would then be booked in Lrad.
  - The solver may stay collocation for producing x̄ only if it is followed by the Galerkin refinement of §2.3.
  - **Required next measurement:** the collocation-vs-continuum row gap and ‖I − C_coll L_cc^Gal‖ on the SE core (a₀ = 0). Until then, the 38/56/74 certinv outputs certify the inverse of the *wrong operator* for NK purposes. **New BLOCKER (A6).**
- Wall traces 1.5e-13 / 1.6e-11: TODO-1 is correctly kept OPEN. 65 R1 still blocks.
- Verdict: **ACCEPT B1–B4 (PROVED + tests) and "double DISPROVED; dd + Galerkin refinement required"**. §3 must be redone in 75's Schur gluing. §4.4 escalated to a blocker on the discretisation of every certified core block.

### Net (74–76)
- Certinv2 v2 is sound and tight at k = 0.
- Schur gluing's ε ≲ 3e-3, together with 68, makes the all-harmonic coupled core a cost blocker.
- 76's collocation gap adds a new structural blocker: the certified operator must be the continuum/Galerkin one.
- No leaf closes.

## 2026-09-28 referee of 71–73

Reruns (all byte-identical to committed logs): a6_level2.py (run from scripts/; needs cwd for poinc_bubble.json), a7_pressure.py (~3 min), a7_glue.py, a7_ktail.py (~4 min). a6_galerkin.py (116 s, float, non-proof) not rerun.

### 71 (Theorem 71-L2) — ACCEPT-WITH-NOTES
- Step 1: g ≥ G_e on e; |rg′| ≤ 2g; sup gr² = max G_e b_e² (inward branch gives G_e r⁴/a_e² ≤ G_e a_e²). ✓
- Step 2: both IBPs carry ψ_i as boundary factor; E = ∫∇ψ·(ΔψI − D²ψ)∇g, ‖adj H‖_op = ‖H‖_op ≤ |H|_F. ✓ **ψ″(100) genuinely not needed**; only ψ = ψ′ = 0 at both ends plus H³ (C² quintic Hermite is H³). ✓
- Step 3: ∂_iψ modes ≥ M, circle Poincaré (r/M)², w r² = g(rg′/g)² ≤ 4g ⇒ |E| ≤ (2/M)X. ✓ Step 4 (M+1), no BC. ✓ Conclusion c_M = M/(M−2). ✓ |∇u| = |D²ψ|_F, |Δu| = |∇φ|. ✓ T2 (G_full) ✓.
- P5 not contradicted (global RHS). ✓
- N71-1 (erratum, cosmetic): "√c_M loss absorbed by the +1" is false: (M+1)²(M−2) − M³ = −3M−2 < 0, so (M+1)/√c_M < M always (262.995 at 263; 602.998 at 603). Relative loss ≈1.5/M², immaterial.
- N71-2 (real inconsistency): 54/72 use M_w = 263 on the wall element (Λ_w = 175.3, γ_T for m > 263, (MB)), while 71 §2/§4 assume a global M = 603 (Λ_w "402"). That is the ring-variable case T6. It is satisfiable: if the r = 1.5 nodal dofs of modes 264–603 belong to the core (as 72 (MB) reads), the wall-tail functions of those modes are clamped at 1.5 and T6's hypothesis holds with c = 263/261. Must be stated as a basis requirement; "402" must be withdrawn or M_w raised to 603.
- N71-3: T5 Q = 0.2157 at certified p (not 0.188) propagates to 72's headline: κ_T = 0.4445, ‖T‖ ≤ 73.1 (not 68.8) until the [4,28] radial item closes.

### 72 (Stokes pairing) — ACCEPT-WITH-NOTES
- P0 annulus identity (all m) reproduced to 1e-11/2e-17; m = 0: (Δv₀)_r = 0 ⇒ π₀ const, Δv₀ ∈ H. **59's m = 0 "failure" was bookkeeping (Dirichlet h), confirmed.** ψ₀(R₁) flux correction to 59 V_E: correct (ψ₀(R₁) = 0 is a spurious codim-1 constraint).
- P1(b) ⟨Au,Az⟩ = ⟨Δu,Δz⟩ − ⟨∇π_u,∇π_z⟩ verified by expansion; disjointness needs (MB) AND ω(R) = 0 (holds in 𝒱). ✓ P1(c) ✓. P2 IBP ✓ (x = 0 on ∂D makes the boundary term vanish regardless of U); op = F/√2 needs real π (S6 correct).
- γ_m table reproduced; note m/(3m−4) fails at m = 2 (1.0 vs 0.8615) — the doc states it only for m ≥ 4. ✓ Sup over m still INDICATIVE (54 S1 symbolic proof not done).
- "−Δ fails outright / every row": overstated. ⟨∇p,−Δy⟩ = ∮p̄∂_θω_y is nonzero only for y with ω_y(1) ≠ 0 (ψ″(1)-nodal and wall-tail rows, rank ≤ 2M_w+1 per harmonic — §1.3 itself says so), and p is a Leray functional of x, not "unknown"; −Δ rows of the *projected* PLx equal the A-pairing. Decision is right; the rationale should read "the p-free −Δ rows are wrong on the wall-trace rows".
- Cutoff: χ′ = 0.0390625, χ″ = 10/(√3·48²) = 2.506e-3, +χ′/50 ⇒ 3.287e-3 ✓; ℓ = 0.0999 ✓ (m = 1); 0.86 ✓.
- K_E unchanged on all rows (reproduced). "59 R4 retired" accepted as an optimiser statement (S7).
- Requirements confirmed as load-bearing and unverified: (MB) against 34's code; (R-100) enlarges N1; certinv must run on L_cc^A and 48/56/57 Z₀ numbers are stale (S4). ε_b ≤ ε‖L_ct‖κ₂ mixes coefficient/function norms — state the norms.
- (a′) algebra ✓; its uselessness (κ_π) accepted; route (b) is the gluing.

### 73 (wall block under E-ii) — ACCEPT-WITH-NOTES
- 63 §2: A5, A6 are explicitly E-i only; 59/47 §6: no D sup slots for |k| ≥ K_E; 63 §1.2: at |k| < K_c = K_E, S-slots are C_{S,j} (certinv), T has no sup slot (47 l.238). So **no wall-layer entry survives at any k under E-ii**. ✓ (conditional on GP-E; 65 R1 open).
- Gap: A13 is not simply "E-i only": 63 l.119 says under E-ii 𝔄_w, 𝔅_w are *replaced by the time-direction Schur terms of 47 §6 (OPEN)*. 73 must carry that replacement item.
- **52-vs-63 resolved: 63 governs.** 52 conflates 31's wall collar with 47/63's interface collar [98,100]. At every |k| < K_c (under E-i too, where K_c = K_GP), the D-part is J ⊕ T and the e-slot is C_{e,j} (A1 Φ_k constants), never a 43 parametrix functional. 52's e-block 3.94e2 (26 ≤ k < K_E) enters no block of A; retract 52 rows 0/5/6. The fallback value (E-i, |k| ≥ K_GP) 1.57e3 stands.
- Target ≤ 1.1e-10 (63 E-ii) INDICATIVE; b-row risk moves to 63 R3 (core b-slot). ✓

### Net
No blockers introduced. Open: M_w vs global-M statement (71/72 must agree), Q = 0.2157 into 72's ‖T‖, A13 replacement terms under E-ii, 52 retraction, (MB) vs 34 code, certinv on L_cc^A.

## 2026-09-28 referee of 66–67

Reruns (float, all < 6 min, parallel): a1_weak (Λ_R = 292.501 at R=100, θ=1.41; refinement 292.1–292.3; Λ_G = 1190), a1_flat (1/ν ≈ 32.5; Dirichlet lift 111.61 at κ=6.03 outflow), a1_z0z2 (ρ(Z₀) 0.636/0.708/0.870/1.21/1.72; S0 6.03e-15, S1 7.51e-13, S2 2.47e-15; S2(k=100) and S3 FAIL), a2_cost, a2_wframe, a2_angle: every number quoted in 66/67 reproduced.

### 66 — verdict: ACCEPT (structure), numbers IND; 4 minor items
- **L1 (option c invalid): accepted, but "PROVED" overstates the last step.** The identity-theorem step is fine per mode (x* would be polynomial in r on (1,100) for |m|≤M_e and ≡0 for |m|>M_e). The contradiction is argued against *the orbit* ("wall layer, far-field decay"); the lemma needs it for *any* zero of F (any true periodic solution in X_c). Needs one sentence: a finite-mode, r-polynomial field cannot meet the exterior Oseen matching (T-row) with decay, e.g. via the k=0,m=0 drag/circulation mode. Downgrade to PROVED-modulo-that-line. Conclusion (c invalid) stands regardless: S1 is a target for a Galerkin problem.
- **L2: correct.** Counterexample η x₁ loglog(e/|x|) checked: D²ω ~ 1/(|x| log(1/|x|)) ∈ L², ∂₁ω unbounded. Option (a) C_TA cost is order-of-magnitude only; FAIL verdict robust (ρ = 1.72).
- **L3′: correct.** Step 1 needs only u_t ∈ H² with u_t = ∇u_t = 0 at r=100 (zero extension in H²) and p̃(100)=0; Step 2 Liouville as 08 Thm 1. Note: as a column of DF the tail direction carries no pressure (pressure is its own column), so p̃ = 0 is admissible and the bound ‖R_t‖ ≤ ‖L_k u_t‖ is immediate; the Q_D/p̃(99)=0 construction matters only for A·DF (R1 of the doc) — agreed load-bearing. The k≠0 "verbatim" claim is fine for the identity; the constant Λ_R(k) is the OPEN item and correctly flagged as largest.
- **Λ_R = 292.5: reproduced**, but "far wake tends to ≤ 57" is the asymptote, not yet reached: log gives 12.0/21.5/41.1 at R=1e3/1e4/1e5 (still growing). Harmless (< 292.5) but the C-R branch-and-bound must carry the tail argument, not a grid.
- **C_TA arithmetic checked** (121.4 / 83.0 at k=0). k=100 uses Ω = 0.42 plug-in; orbit Ω ≈ 0.436 elsewhere in the dossier (+4% on the k-term). Irrelevant while the k=0 kernel is used.
- **Trace-lift equivalence (Thm 2 carry-over): accepted.** For |m|>M_far the last-element tail is all of H³ with ψ=ψ′=ψ″=0, so C_c^∞ tests are included. Caveat: the Dirichlet/transparent inverse (32.5/111.6) is for the flat continuous model; the c-row basis is a single narrow Hermite ℓ₂ (δ ≤ 0.018), whose discrete inf-sup is not what the flat model computes. Lift inverse remains OPEN as stated.
- **Assembler scaling (θ_e): legitimate** (Perron root = inf over diagonal scalings of max row sum, irreducible nonneg matrix — standard). But it is a change of the X-norm; R6 is real: only 18 rows 7–8 rescaled, 12's exterior Lip not. S2's θ_e* = 0.1 makes the target sensitive to exactly that. Must be redone with the full exterior Lip before 2.5e-15 is quoted. No valid scenario meets 1e-12 in any case (as doc says).

### 67 — verdict: ACCEPT decision (b′); one MAJOR omission in the cost claim
- **x̄ ∉ J: legitimate.** NK needs x̄ ∈ X; X = J ⊕ T_B (physical direct sum) contains x̄ with x̄_T ≠ 0. DF(x̄) is well defined; A is any bounded operator built from blocks of DF(x̄). Y = ‖AF(x̄)‖ is rigorous provided C·QF is *evaluated* (not bounded) — which 67 does via the phase transfer.
- **MAJOR (cost, not validity): the core row's price of losing C F_T = 0 is not booked.** 65 R1 anticipated "C F_T ≠ 0, κ_T enters". 67 avoids κ_T by computing C·QF directly, correct, but then Y_S = ‖C Q(e^{ikS} f̃)‖ with Q the PHYSICAL projection. After a w-frame Galerkin polish, Q_w f̃ ≈ 0 but QF ≠ 0: by 67's own §3.2 (e^{ikS}J nearly parallel to T_B, sin ≤ 6e-4 at k=4) the demodulated top band projects heavily onto physical J, so ‖QF‖ ~ ‖f̃_top‖ and Y_S ~ ‖C‖_{Y→X}‖f̃_top‖. The "≤ √2 vs 65, ≈1 with polish, certinv +0" claim covers Y_T only. Either (i) polish with physical tests (then Q_w f̃ ≠ 0 and Y_T carries the full ‖f̃‖), or (ii) quantify Y_S with the A_core plug-in. Must be added before §2.3's "no cost" stands.
- **‖e^{ikS}f̃‖ = ‖f̃‖: correct in the norm actually used.** The tail datum is ℓ_T(v) = ⟨f, −PΔv⟩ normed in (T, ‖Δ·‖)*, bounded by ‖f‖_{L²}; f is the L² momentum residual, so only L² is needed and no derivative of S appears. It would be FALSE for an H¹/H² norm of f (∇(e^{ikS}f̃) = e^{ikS}(∇f̃ + ik∇S f̃)); if any Y-slot is H^s or sup of derivatives of F, the identity does not transfer there — sup slots are fine (pointwise |·| invariant). Where ∇S enters is the evaluation of f̃ itself (derivatives of x̄ = e^{ikS}w̄), already in 65's w-form.
- **Oblique angle: reproduced** (sin² 0.928 small m; 0.774 at p=16,m=20; 0.029 at m=100; Lt-converged). Remark: the chain has half-width-4 elements [4,12],[12,20],[20,28]; the "h=4" in the table is the half-width — consistent. Booking: if 62 uses form (b) (γ_T − λ₊(sym L_tc C L_ct)) the angle is already inside it; sin²_min is needed only for form (a). [4,12] rule is from one chain with r_min=4 (S5), must be rerun on the real layout; "split [4,12]" is a sensible fix, not yet a verified one.
- (a)/(c) rejections: reproduced (Λ_w 3.77→1.99→0.51; sin 5.7e-4 at k=4). Λ_w at k=50 (4.69 > Λ₀−κ) is truncation looseness, direction correct (upper bound). Robust.

## 2026-09-28 referee of 82

Reruns: `scripts/gal/defect_dd.py` selftest PASS (5.4 s): dd vs arb 4.15e-33 abs (4.7e-32 rel), FFT path 3.0e-32, dd-FFT vs mpmath 2.3e-31. All reproduced. **But** `[cmp] R_float64 − arb = 6.24e-2 (rel 0.71)`, not 82 §3.7's 4.95e-17. Arithmetic spot checks of §2 are fine: Y_tgt 2.85e-8 / 8.6e-8; row T 9.9e-12; row-S cap 0.05Y/(κ_ct g) = 8.3e-12.

### Verdict: §1 REJECT as the E-ii architecture (superseded by 78); §2 targets STALE; §3 plan ACCEPT-WITH-CORRECTIONS; prototype does NOT mirror production gal_core

- **BLOCKER (defect_dd ≠ gal_core).** gal_core.momentum (mtime 20:26, after defect_dd 19:32) now uses the TOTAL vorticity Z = ζ + ζ_base in both the products and the viscous term (the "INTEGRATION FIX"). DDResidual.residual and arb_residual both use the perturbation ζ only. If I zero ζ_base in gal_core, float64 vs dd drops to 3.5e-17. So the 4.7e-32 agreement is dd against its own arb mirror of a stale formula. It is not the production residual. Fix: add bz, bz1 to Z, Z1 in DDResidual and arb_residual, and add a selftest assert |R_float64 − arb|/max|R| < 1e-13 so drift fails loudly.
- **BLOCKER (§1.2 premise).** "59 §2 proves L_EE is an isomorphism with an exact inverse" is the claim that 78 F1 PROVES false: E with strong rows is over-determined, so L_EE⁻¹ does not exist. That kills the graph norm and ‖L_EE⁻¹‖ = 1. 78 replaces E by Ê and glues T̂ = T ⊕ Ê in **one Schur block**. There, t←g, g←t, g←g and c←g are 0 in Z₀. That is exactly 82's S2 "full Schur" option, and it was already adopted. §1's GS algebra is correct as algebra, but it applies to a superseded architecture. The A13 replacement must be restated as 78's entries: g←c = θ_g ε A_g, κ_cg inside A_c, and ρ̂. 63's A6′ and A13 rows must be re-pointed to 78 §4, and the "L_EE⁻¹ exact (59)" cell deleted.
- **Tail-side factor.** "Global Λ_P = 6.025 ⇒ loop ≥ 1" is right as arithmetic. Element-local 0.05–0.22 is **not available** as an operator norm. 71 T3 restores element-local q₂ for T_B, but f_t is a sup over all of T, so it is governed by min_e Λ_e = Λ_P. Local Λ helps only inside a weighted estimate (61 L-W / 71 T1), which 82 does not set up. The legitimate route is 78's Lemma 78-T: band-recursive, Y₀ = 4.71, m_gt = 24.3, PROVED given κ_P^B (PLACEHOLDER). That supersedes both the "kΩ route" (whose Σ-coercivity OPEN item it also addresses) and the local-Λ column. Also, K_E values 193–336 must be 78's 206–349 / main 290.
- **f_c ≲ 1e-3.** The requirement is valid only in the GS frame. In 78's joint Schur it reappears inside ρ̂ / A_c through κ_cg and λ_gc (PLACEHOLDER 1). It is still a certinv band output and still OPEN.
- **§2 targets STALE.** They use 75's Z₀ and Z₂ (2.56e6) with ε = 1e-6. 78's NK rerun FAILS (best Z₂ 3.5e7, target 3.1e-14) and PASSes only if C_TA, E_x ≲ 10 and ε ≲ 3e-4 (target 3.5e-12–1e-11). The tail slot 8.3e-12/2.5e-11, the exterior 2.6e-12, and "76's precision verdict unchanged" must be recomputed from 78 §8's assembly. They are conditional at best. The qualitative verdict (dd + Galerkin refinement required) only gets stronger.
- **§3.4 rigour (a-priori dd bounds instead of intervals).** Legitimate in principle as standard RN error analysis, provided the bound itself is evaluated with directed or arb arithmetic. The following are not covered and must be booked:
  - (i) dd_mul variant vs JMP (82 admits this);
  - (ii) dd_recip and dd_const errors;
  - (iii) FFT twiddle error ε_tw, stated but not quantified; the ‖a‖₁ bound is fine;
  - (iv) Ozaki exactness: slice width must satisfy 2·bits + log₂(n) ≤ 53 including the complex add, and must survive BLAS FMA and reordering (exact slices do, but assert it);
  - (v) **quadrature nodes and weights are float64 roundings of Gauss nodes**. "Exact by fiat" makes the rule a perturbed rule, so the degree-4p+11 exactness and ATAP 19.3 do not apply verbatim. A node/weight perturbation bound, or arb-computed nodes, is needed;
  - (vi) S9 test-field representation error.
  
  §3.6's ‖(P−Q)F‖ ≤ ‖F − ∇g‖ is correct. The ≲1e-24 total claim is unproven until (i)–(vi) are implemented.
- **Minor.** §3.7 timings do not reproduce exactly: FFT ×200–318 (doc 320–430) and pointwise ×88 (doc 123). Cost is still order-correct.
- **63 edits:** A6′ and A13 match 82 §1.2–1.3 verbatim (κ_ct g, f_t g) and nothing else was touched. The 63 edits need the same re-pointing to 78.

Required before acceptance: fix defect_dd's base vorticity and rerun; rewrite §1 in 78's T̂ gluing; recompute §2 from 78 §8; book (i)–(vi).

## 2026-09-28 referee of 80–81

Reruns: bl_poinc_ext.py i (p=72/80/96, h=4) and ii (h=2 split), bl_level2_Q.py: all byte-identical to committed logs (timings aside); committed .json restored. qf_jump.log / qf_layout_gen2.log read against qf_oblique.py / qf_layout.py source (not rerun). Lemma B′ items 3 and 5 checked on a random 12+3 bordered instance (‖𝒜M_BD − I‖ = 6e-15; Ŝ_{φΩ} = −β/γ to 1e-16).

### 80 (QF / oblique) — ACCEPT-WITH-NOTES; one cross-doc MAJOR (with 81)
- **Lemma QF: PROVED ✓.** ⟨e^{ikS}f̃,t⟩ = ⟨f̃,e^{−ikS}t − τ⟩ for τ ∈ W (sesquilinear pairing, S real), and η ≤ 1 by unimodularity. The norm in which ‖t‖ = 1 must match the J* norm used by C (t = −Δφ or −PΔφ, ‖t‖_{L²} = the level-2 norm). State this.
- **Arithmetic ✓:** 3.88e3·9.9e-12 = 3.84e-8 = ×13.2 over 2.9e-9; η ≤ 7.55e-3 / 5.86e-6; g = 69.8/0.738 = 94.6; Σp = 132+1088+284 = 1504; n = 1504·1207 = 1.815e6; 28 elements; row 9: need = 603/4 = 150.75, Λ_r = 153.3 ✓. **Budget caveat:** the 2.9e-9 / 9.9e-12 slots are 76's. 82 re-derived the Schur-gluing defect targets (Y 2.9e-8–8.6e-8, exterior 2.6e-12), so "×13" is stale and could be ×1–4. The conclusion (no-margin route W does not fit, route P needed) survives on the κ_Q branch and on A_core unless the new Y_S slot is ≥ 4e-8. Recompute against 82.
- **Route P "QF → refinement floor":** correct, but tautological (a converged physical Galerkin x̄ has QF = 0 by definition). The whole cost moves to Y_T = ‖(I−Q)F(x̄_G)‖ ≤ 9.9e-12 (or 82's 2.6e-12), and that is **unmeasured** (S8). This is the OPEN load-bearing item, not a "check".
- **M-jump collapse: real for this J/T_B bookkeeping, not a test artefact.** The mechanism is structural. For m > M_low, all of mode m on the low element is T, including its low bubbles. J's nodal function (max rule), or J's bubbles facing T's nodal function (min rule), then differs from a T-vector only by node boundary layers. Both rules and both orientations degenerate, and it already happens at m = M_e+1 on 71 (0.671 → 1.2e-4). So any jump kills it, not only large ones. Given uniform M, M = 603 = 100·6.03 is forced by the far ring. **Caveats:** (i) "forced" is conditional on T_B being the hierarchical bubble/nodal complement. An energy-orthogonal tail would have sin² = 1 by construction but would move the cost into the tail norm equivalence, and 80 does not rule that out; say so. (ii) Code docstring says truncated-T sin² is "NOT a bound in either direction", but §2.1/S2 say upper bound. S2 is right (min over a larger T can only decrease), so fix the docstring.
- **μ law:** IND and acceptable, but not strictly universal (1.24 → 0.587, 1.30 → 0.607 is non-monotone; spread about ±0.03). gen2 verification samples only m ∈ {0,302,452,603}. "Every minimum sits at m = M" is not checked between those samples.
- **Layout:** the row-1–3 text says "p ≈ 64 on [1,28]" but those rows are p = 44. The b/a formula is ✓ (h is the half-width). 8 untabulated p and 28 new ρ make 61 P1 mandatory: Λ_r is extrapolated from C_P, not certified.
- **MAJOR (cross-doc):** 80 withdraws M_w = 263 and ring-variable M. **81's L3/L4/(R1)–(R2) are built on exactly that jump at r = 1.5 and on 71's elements**, which 80 shows give sin² ≈ 1e-4 (ring) / 1.5e-3 (global M). Ledger v19 carries both ("global M REQUIRED" and "keep layout, p = 72"). One must yield. On the evidence, 80 governs.

### 81 (border / level 2) — ACCEPT §1 (B′, §1.2); §2 ACCEPT constants, REJECT the layout decision as superseded by 80
- **Lemma B′ ✓.** (1) needs e_φᵀC = 0 ✓. (2) SM + det lemma ✓. (3) M_BD⁻¹ = M̂_BD⁻¹E: X₁₁u = Ŵe_Ω − ŴŜ⁻¹Ŝe_Ω = 0 and X₂₁u = e_Ω give the +e_Ωe_φᵀ ✓ (numerically 6e-15). (4) Z₀ = ‖𝒜_{·f}A_off‖ ✓. (5) φᵀP̂u = β/γ, so Ŝ_{φΩ} = −β/γ → −1 ✓. (6) corrected item 5: ℓ-pairing ⇒ φ·x = 0 ⇒ x ∈ span t ⇒ 0, and rank-one perturbation keeps index 0 ✓. β = φ₁ᵀL₁⁻¹u₁ is valid because φ is k = 1-only (u may live on all k) ✓. **γ is not computed** (S2): it is a required enclosure, OPEN.
- **§1.2 ✓:** C′ = [[0,1],[0,0]] has C′e_Ω = 0 and e_φᵀC′ = 0, and C[φ,D] = 0. `--border` Theorem-1 extension is SPEC, unproved.
- **Drag loop: ACCEPT as INDICATIVE only.** Zero-flow s_D = 1.0002 and o40 range [0.74,1.33] are credible. The o24 swing (−7.64 vs −0.02) confirms 70's crossing is a coarse-state artefact. But no state is an orbit (|F|∞ up to 9e4), and zero flow itself has σ_min/next = 3. "Discretisation-driven, not physics" is not established: it rests on non-convergence of non-orbits. Read it as **unresolved**. The isolated σ_min(L₀) ~ 6.9e-8, D-orthogonal (≤ 3e-6), is correctly re-scoped as the live k = 0 risk. The acceptance test (isolation < 10, ‖(L₀^D)⁻¹‖_w ≤ 10× k = 1) is reasonable.
- **P1 extension: COMPUTED-RIGOROUS ✓ (rerun).** Λ_r(70) 18.03, (72) 18.54–18.56, h = 2 p = 36 18.29–18.30.
- **Q = 0.1877026581 ± 3e-11 ✓ (rerun).** The far-element margin is 6.030 vs 6.025 (0.08%) ✓, and the Q-margin 0.16% ✓. (M+1)/√c_M = 262.99428 / 602.99751 ✓, 401.998 ✓. The binder (far element, M = 603, b = 100) is layout-independent. Under 80's global M the wall becomes Λ_θ = 402 ≫ 175.3, so **Q ≤ 0.188 plausibly survives 80, but only after P1 is certified on 80's 28 elements** (none of 81's certificates apply there except as C_P evidence).
- **Theorem 71-L2′:** the proof is fine as a statement conditional on (R1)–(R3). (R2) (M_w = 263 wall class W) is precisely the M-jump 80 kills for γ_Σ. Either restate it with the single class M′ = 603 (c = 603/601, which is simpler and already covered by the 402 line) or show the γ_Σ collapse is avoided. L4 "keep 61 layout, p = 72" is **withdrawn** in favour of 80 §3.4.

### Net
- **Proved:** B′, §1.2, Lemma QF.
- **Rigorous:** P1 to p = 96, Q = 0.18770.
- **Superseded:** 81 L4, 81 (R2)/wall class W, and the ledger's "keep p = 72".
- **Open:** P1 on 80's layout; γ enclosure; Y_T for route P (unmeasured); 80's budget vs 82; the isolated L₀ mode; the `--border` proof; the cost rerun at n = 1.82e6.

## 2026-09-28 referee of 78–79

Reruns (all match committed logs apart from timing lines and RuntimeWarnings): a4b_schur_check (PASS 200/200), a4b_pressure_DA, a4b_ttail, a4b_assemble, a1b_farwake, a1b_z0z2. a1b_kernel and a1b_lift were not rerun because they take more than 10 min; their logs were read. Independent checks: c_Δ = 1/√(1−γ₁²) gives 5.2568 / 5.6926, and √5.6926 = 2.386. c_∞ = 14.0 by hand with ν = 2/65, and a₂ = 556. A_t = 182.6 and A_g = 63.9 by hand. 1/(A_tC_TA) = 5.6e-5 and 1/(A_gE_x) = 6.2e-5. C_s(s=1) = 2.140 and C_s(¾) = 2.90 (79 has 2.89; negligible). The route (ii) and route (i) k = 0 values 67.7 / 121.4 were recomputed by hand.

### 78 — ACCEPT structure (F1, Schur zeros, A-formulas, Lemma 78-T); two corrections; numbers SUPERSEDED by 79 bookkeeping
- **Schur zeros ✓ (re-derived).** A_D is the exact inverse of L′ = [[C⁻¹, L_cT̂], [L_T̂c, L_T̂T̂]]. So I − A_DL = A_D(L′ − L) = A_D·diag(C⁻¹ − L_cc, 0), and the T̂ columns vanish identically. This needs Σ̂⁻¹ to be applied **exactly** in A, and bounded in the same C (75 R1). The ‖(Σ̂⁻¹)_··‖ bounds follow from the two Schur-complement factorisations ✓. The check script tests only spectral norms and small random blocks: it is a sanity check, not evidence for the mixed Y_T/Y_E norms (the algebra does not depend on the norm, so this is fine).
- **ε-amplifications ✓.** The row t/g/c entries of −Σ̂⁻¹L_T̂cR and CL_cT̂Σ̂⁻¹L_T̂cR give exactly the A_t, A_g, A_c formulas. **Minor:** the doc says ℓ_cg = 0.0295 and κ_cg = 27, but the code uses κ_cg = κ_Q^B·min(ℓ_tg^g, ℓ_cg^b), which is 27, i.e. ℓ_cg ≈ 0.027. Make the text match the code. The value 2111 is reproduced.
- **F1 ✓.** The codimension-1 count per (k, m) is correct: 𝒱 ⊂ D(A) has codimension 1 and A: D(A) → H is a bijection. Ê is the right fix. The λ ≈ 1e-4 / c_∞ = 14.1 consequence is reproduced (λ = 1e-3 gives q = 1.074). **Consistency flag:** BASIS_SPEC (79) classifies node E q = 2 (ψ″(100)) as LIFT for every k, and the m = 0 flux dof as CORE. 78 puts both in Ê at |k| ≥ K_E. BASIS_SPEC §2.1 must say so explicitly.
- **g←e_ext = 0 ✓.**
- **g←P̃ = 0: CORRECTION (MAJOR as written).** Q_D gives q ∈ H¹(A) with q(99) = 0 only. Its zero extension is not in H¹(D), because it jumps at r = 98. Let q̃ be q on A and 0 elsewhere. Then 1_A∇q = ∇q̃ + q(98,·)nδ₉₈. So ⟨1_A∇P̃, Av⟩ = ∮_{98} P̃ (Av)_r ≠ 0 in general. The "Dirichlet at 99 is load-bearing" remark is also misplaced: ∂D-terms vanish for any H¹(D) pressure because Av ∈ H. The problem is at the inner edge. There are two fixes. (a) Impose q(98) = 0 as well (Q_DD), and re-check that 66's Lemma 3′ and P←t = 0 survive. (b) Book g←P̃ = Γ̂_E d·sup|∮_{98}P̃(Av)_r|/‖·‖, a trace constant. Until then g←P̃ is OPEN.
- **Lemma 78-T ✓ given κ_P^B.** The H-test, the vanishing of the viscous imaginary part, and the band range of 25 are all fine. ρ̂ = 0.519 is reproduced, together with its fragility (κ_P^B ≥ 0.8, c_nn ≥ 2.5, λ_tc^B ≥ 1.8, pessimistic ρ̂ = 3.75). **The joint block is not certified.** It rests on the c_nn heuristics, and the norm-product fallback gives s_gc = 11.
- **θ_T window / NK:** the numbers reproduce exactly. **However, they are superseded.** 78 uses a per-harmonic C_TA = 97.6 (route (i)) and a per-harmonic E_x = 254. Under 12's exterior norm Σρ^{|k|}(1+|k|)N(v_k):
  - C_TA is the ℓ²→ℓ¹ aggregate from 79: 4.9e3 at Λ = 6.03 and K = 100, and 1.6e4 at the real tail range K = K_E ≈ 287.
  - E_x becomes Σ over |k| ≥ K_E (infinitely many harmonics) of (1+k)Λ_R(k)k^{½−α}, taken in the ℓ²→ℓ¹ sense. It is finite only for α > 3/2. **At α = ½ it is infinite.** F3's "α > 1" ignores the (1+|k|) weight.
  - "Closure iff C_TA, E_x ≲ 10" is therefore unreachable under 12. It can be reached only after the exterior-norm decision (79). Route (ii) at Λ = 6.03 gives a per-harmonic C_TA of ≤ 39.7, so 78's 97.6 is itself stale.
- **Verdict:** accept §§1–4, §5.2 and §7 as formulas. §5.1 needs the P̃ correction. §8 is superseded and must be re-run after the 79 norm decision.

### 79 — ACCEPT kernel/route (ii)/lift/far-wake as IND; the mismatch finding CONFIRMED; the weighted-ℓ² switch is LEGITIMATE for 12's inverse but NOT free
- **Λ_R(k):** read, not rerun. It is monotone and ≤ Λ_R(0). It is consistent with 78's Plancherel bound (26.8 at 290 ≥ 18.2 / 14.8 at 256 / 400) ✓. The far wake reruns byte-for-byte, and its asymptote √(a(100²−98²)/2) = 56.72 ✓.
- **Route (ii) ✓ (re-derived).** χ(∂₁−νΔ)u = (∂₁−νΔ)(χu) − u∂₁χ + 2ν(∇χ·∇)u + νuΔχ, and −P(χu_t) = +∇N∗(∇χ·u_t) on |x| ≥ 100. The signs match the stated T[u_t], and Δχ = 1_A/r + δ₉₈ − δ₉₉ ✓. This is valid at k = 0 for the tail column only (p̃ = 0), as S1 says.
- **ℓ²_k → ℓ¹(1+|k|) mismatch ✓, and it is sharp** (ℓ² duality with per-k extremisers). Z₀ = 2.78 and Perron 1.26 / 1.59 (K = 100 / 287) are reproduced. **Corrections:**
  - (i) The time tail T lives on |k| < K_E ≈ 290, not 100. The operative row is K = 287: Perron 1.59 for ℓ¹, and **0.971 for s = 1**, not 0.877. The "Perron 0.76–0.88" headline is K = 100 only.
  - (ii) 12's X_ext carries ρ^{|k|}, which 79 drops. With ρ > 1 everything worsens, so state ρ = 1.
  - (iii) All C_TA values are at Λ = 4. Use the global Λ_P = 6.025, which roughly halves them.
- **Weighted-ℓ² exterior: is it legitimate for 12?**
  - **The inverse holds.** Theorem N / 08-overlap is k-diagonal, with k-uniform constants (C_flux 3.82e3, sup_k μ̄_k = μ̄₁ 1.85e3). So ‖𝓛⁻¹‖ in ℓ²_{(1+|k|)^s} equals sup_k‖𝓛_k⁻¹‖, the same bound. Lemma SV (circulation) is per-k and unaffected.
  - **Lemma Q′ loses coefficient 1.** It becomes C_s (2.14 / 2.90), which is reproduced. The x̄-coupling is fine by weighted Young.
  - **Two costs 79 does not book:**
    - (a) **The reverse edges e→c and e→t.** Exterior data read into ℓ¹(1+|k|) core and T-row slots pay the mismatch in the other direction, √Σ_{|k|<K}(1+|k|)^{2(1−s)}: that is √(2K−1) ≈ 14 at s = 1, and more at s = ¾. z_ce and c_ΓΞ must be re-derived.
    - (b) **Compatibility with 78.** e←g per harmonic scales as (1+k)^s·k^{−½}·k^{½−α}, so a sup-type bound needs α ≥ s ≥ ¾. **78's α = ½ is then inadmissible.** 78 §7.4 shows that A_g·E_x is roughly α-invariant, so α = ¾ to 1 is the consistent choice, and c_∞ and E_cc must be re-run at that α.
  - Verdict: a valid design option with those two amendments. It is not adopted, which is correct.
- **Lift 108.7 / 127.8:** read only. Convergence in Nm and N is convincing. The model defects (∇Ω̄ term, U₀e₁) are correctly labelled IND.
- **BASIS_SPEC:** consistent with 72 (R-100, MB, flux dof), 66 (δ = 1/128 < 0.0148 ✓) and 71 T6. The two code departures are real. **Add:** the |k| ≥ K_E classification of ψ″(100) and ψ₀(100) into Ê (78 F1). **Add:** 80's withdrawal of M_w = 263 (REFEREE 80–81 MAJOR) makes the (MB)/wall-element rules provisional.

### Net
- **Proved:** Schur zeros, F1, route (ii), and the mismatch bookkeeping.
- **Corrected:** g←P̃ (the r = 98 trace); E_x = ∞ under 12 at α = ½; K_T = 287, not 100; ρ, Λ = 6.025.
- **Open, blocking:** the exterior-norm decision (with the e→c, t reverse cost and α ≥ s); the joint-block composites from certinv; the ℓ←g trace; g←P̃.
- **Ledger v19 lines 700–701:** amend "Perron 0.76–0.88" to "0.88 (K = 100) / 0.97 (K = 287) at s = 1", and add the α ≥ s condition.

## 2026-09-28 round v21 — 92

Referee (hostile) on 92_DD_BOUNDS.md, dd_bounds.py, cert/dd_bounds.log.
- Rerun `dd_bounds.py all`: reproduces the log (1.8e-22 arithmetic, Ozaki worst-case oracle pass@rho/fail@rho+1, FFT ratios 0.01). OK.
- leggauss claim INDEPENDENTLY CONFIRMED (mpmath 50 dps Newton): max rel weight err 8.4e-14/6.4e-14/3.5e-14/3.0e-13 at n=18/22/26/30 (5.6e-13 at n=49); node err ≤8e-17. Caveat: worst relative error is at the tiny endpoint weights; sum(w) is off by only ~3e-16. So the "300–2700 u" figure overstates the weighted effect. The measured ΔR still stands.
- "Wrong rule": this is a REAL rigor problem, not just a definitional one. You could declare the float rule to be the discrete problem, but then the degree-2n−1 exactness that 82 §3.3/ATAP relies on fails. The Gauss→continuum bound then picks up a Σ|Δw||H| term ~1e-13·T_R, which is ≫ ρ_stop. The dd/arb rule fix is required.
- Lemma O: the sufficiency proof is correct (unit × integer ≤ n·2^{2ρ} ≤ 2^53, independent of order). "iff" is overstated. Necessity is only shown for the worst case, so write "sufficient; sharp in the worst case".
- The log contains only ONE nodepert row (ratio 37). The 40/232 rows in §4 are unlogged. Either log them or cite 37–? only.
- Confirmed: kΩ is formed in float64 (defect_dd.py:327), so Ω_lo is dropped.
- T_R is still calibrated circularly (R3), so it is OPEN. The combined bound is INDICATIVE.
Verdict: (i)–(iv) ACCEPT (one wording fix). (v)/(vi) blocker CONFIRMED. The production number stays open until run-time T_R exists.

## 2026-09-28 round v21 — 91

Scope: 91_A13_V2.md, 63_NORM_A_patch.md, scripts/a13b_fc_kp.py against 78, 82, REFEREE "82", 63, 69. 02 and 63 not edited.

Rerun: `a13b_fc_kp.py` (<1 s) output is byte-identical to the committed log. Spot checks: f_c(290) = 0.125·0.6555 + 1·0.0322 = 0.1141 ✓; ℓ_gc^X = 17.03·0.1141 = 2.02 ✓; A_g = 2.08·0.588·(50.2+2.02) = 63.9 ✓ (f_c share 3.9 % ✓); 78-T at κ_P^B = 0.1 reproduces Y₀ 4.71, m_gt 24.3, κ_gct 25.9, ρ̂ 0.519 ✓; ρ̂ 0.583 / 1.151 ✓; thresholds 0.965 / 0.662 / 0.530, σ_ct < 1.164, c_nn < 2.324 ✓; λ_tc^B heuristic 1.113 ✓; crude σ_ct = 290·0.42/6.025² + ν = 3.386 ✓; pure loop 0.121 ✓.

- **§1 repointing: ACCEPT.** The dictionary matches 78 §4.1/§4.3 (the c←g, t←g, g←t, g←g zeros; A_g/A_t/A_c; ρ̂). It answers the REFEREE "82" blocker.
- **§2.1/§2.3(a) f_c: ACCEPT.** Lemma 69-G is applied correctly. ℓ_gc^X enters only through the ε-rows (78 l.35–36), so the crude bound is sufficient.
- **§2.2 "82's condition could never have held": AMEND the label.** The c = 1 energy bound is an *upper* bound. The only lower bound offered is the whole-plane symbol (c = ½), and it is not proved for the bounded Galerkin core. Keep this as IND and drop "could never".
- **Lemma 91-T: MUST-FIX (norm mismatch).** λ_tc^B (78 l.173) acts on **L²** data. The transport part of the datum is correctly bounded in L². σ_ct, however, is defined with the **Y_S (A-dual)** norm (§3.1, and the ⟨·,Ay⟩ formula in §3.4). "Y_S ≤ L²" goes the wrong way to feed an L²-input composite. Two ways to fix it:
  - (a) Define σ_ct in L². Then the crude kΩ‖u‖ term is still 3.39, and a Stokes-orthogonal tail does **not** make it 0, because it kills only the A-pairing and not the L² datum.
  - (b) Redefine λ_tc^B on Y_S data. Then r₁, r₀, the 1.11 heuristic and the §3.3 thresholds all have to be redone.
  
  Until one of these is done, "PROVED given λ_tc^B, σ_ct" and the §3.4 lever are unsupported.
- **Minor.** 91's λ_tc^B (band-restricted input and output) is ≤ 78's λ_tc^B. The script uses a single value for both roles, which is conservative. State this explicitly.
- **Minor.** The Y_{n+2} index is correct for b_C = 0 (L_tc shift 25 plus transport shift 25). The b_C > 0 case is IND (S3), as 91 already says.
- **63 patch: correct as text.** Lines 4/99/106/120 match the current 63, and the numbers match 78/91. Change 3's label "Lemma 91-T PROVED given λ_tc^B, σ_ct" must carry the norm caveat above.

**Verdict: AMEND.** Must-fix: (1) reconcile the σ_ct and λ_tc^B norms (L² vs Y_S), and restate the Stokes-orthogonal lever accordingly; (2) relabel the §2.2 "unattainable" claim as IND; (3) carry (1) into patch Change 3. The substantive conclusion stands: with σ_ct = 0, ρ̂ = 1.15 at the Stokes-scale λ_tc^B, so the joint block is **not closed**.

## 2026-09-28 round v21 — gal core/bc/basis
Tests: test_core ALL OK (6.6s), test_jac ALL OK (31.7s), test_bc 26/26, test_basis ALL PASS (doc80 E=29 n=1452; lift quad/cond ok).
- Base vorticity: VERIFIED. f=r-2+1/r: f''+f'/r-f/r^2 = 2/r^2, so Δψ_base = 2 sinθ/r^2; with u=(ψ_y,-ψ_x), ω=∂x v-∂y u=-Δψ ⇒ ζ_base=-2 sinθ/r^2 (gal_core.py:172-174, gal_bc.py:11 consistent). Total-vorticity nonlinearity + ν curl(ζ_base) kept: correct.
- Ω in boundary rows: gal_bc.boundary_rows (gal_bc.py:244-246) now raises if Ω unset — good. BUT gal_jac.py:316-317 still silently falls back to Ω=0.44 when Omega_current is None and _rows_use_omega() is False → Jacobian trace blocks can be evaluated at a different Ω than the residual. MUST-FIX: raise instead of default (mirror gal_bc).
- m=0 flux row: consistent between gal_bc.py:261 and gal_jac GA[M]=0. OK.
- Row B "exact DtN infeasible": OVERSTATED. Conjugation by e^{λR cosθ} mixes m only via Jacobi–Anger (coeffs I_n(λR), super-exponentially decaying); the exact map is a dense but exactly computable (2M+1)^2 operator. The 3.9e-4 at k=0 is truncation in M of that product, not an infeasibility. Also at k=0 λ is real ⇒ the Oseen kernel e^{λx}K_m(λr) is the standard exact exterior; smaller R shrinks I_n(λR) tails. Demand: convergence of row-B residual vs M (and vs R) before accepting the claim.
- Lift element: conditioning test passes; no issue found.

## 2026-09-28 round v22 — 83/84

Referee (hostile). Reran `extn_final.py`: [A]–[C] reproduce to all printed digits (the Perron 0.916 and the z_ce sweep; the W_K rows are 5.58e8). I did not rerun `extn_scan.py` or `r78_*`, so their numbers are taken as logged.

**83 — AMEND.**
- **Lemma 83-I is OK.** 12 Theorem N is a per-harmonic bound N(u_k) ≤ C_flux·sup W²|G_k| + μ_k·sup W|m_k|, uniform in k, and the x̄-coupling sits in A, not in 𝓛. Any solid Φ inherits the bound. Needed: say explicitly that n(f_k) dominates both data pieces with the constant max(·), as in 12 l.138.
- **Lemma 83-A is OK. Every piece re-derived:**
  - L∗H→low: count ≤ |j|, r ≤ 1/w_j, sup √j/(1+j) = ½;
  - H∗H→low: Σ_{|k|<K} w_k = K²+K−1;
  - H∗H→high: ‖b_H‖₁ ≤ √(2/K)‖b_H‖.

  The brute-force 1.5017 (and 1.60 at K = 5) comes from an upper estimator (`algebra_const` sums per-slot sup bounds). It is not a lower witness, so it does not contradict the lemma. Say so in the text.
- **MUST-FIX 1.** C_TA must be updated to 99's 2.35e4 (rigorous kernel; Perron 0.916 → 0.966, ε* 1.15e-6). The 87 value 1.07e4 is lower and disagrees with 99 at the same norm and Λ_P. The owners must reconcile which per-k formula is valid; 87's value is not an admissible substitute until then.
- **MUST-FIX 2.** Remove the K_E = 160/200 Perron entries or mark them VOID. They borrow the K = 290 amplifications, and 84 §3 shows ρ̂ ≥ 1 at K = 200 and no Ê form at K ≤ 140 (confirmed by 84 S6).
- **MUST-FIX 3.** The headline "Perron 0.916 ⇒ Z₀ < 1" rests on the z_ce = 0.05 placeholder, and the threshold is z_ce ≲ 0.07. It must stay REDUCED. Fine as labelled.

**84 — AMEND.**
- **§5.2 is re-derived and correct.**
  - X(a∗a) ≤ 2‖wa‖₁‖a‖₁ ≤ 2·Mt0·√(2K−1). The ratio to C_alg·Mt0² is 126 ✓.
  - Mixed: (1+√(2K))(Mt0 + √(2K)·Mg0) under ‖b‖₂ ≤ 1 and supp b ⊂ {|l| ≥ K} ✓.

  S2's normalisation check remains OPEN.
- **Lemma 84-α.** "α ≥ s" (from E_x) plus "α ≤ s" (from the Ê-weight/P̃-weight ratio sup k^α/ω_k) gives α = s. 98 removes the *pin*, not the weight ratio: 98's own bound carries sup √k/ω_k, which at α = 1 becomes sup k/ω_k. So **α = s remains forced**, and more strongly than 84 claims, because 98 rejects option (a) (Q_DD loses representability). **Amend §2:** delete "option (a) only requires α ≥ s" as an escape. Replace the "trace c_P" model with 98's Lemma 98-1 (no trace, ‖P(1_A∇q)‖ ≤ C_tr sup W|∇q|, C_tr = 0.6649 arb).
- **MUST-FIX 4 (new, possibly blocking).** 98's G_P = 0.0389 is computed at α = ½ (w_k = √k). At the chosen α = s = 1 it becomes G_P = C_tr·sup k/(1+k) → **0.665 (×17)**. That gives g←P̃ ≈ Γ̂_E·d·G_P = 0.376·2.21·0.665 ≈ 0.55·θ_g/θ_P. If P̃ sits in the e group (98: "P̃ slot in the e group"), 84's θ-free condition Γ̂_E·d·M_P·c_P·E_x < 1 with c_P = C_tr needs **E_x < 1.8**. 87's best value (5.29, own energy slot) violates this by 2.9×; the g-norm value (40.2) by 22×. The joint owners (84 + 98) must re-book this with the exact P̃←g entry, or show that P̃ has its own θ_P decoupled from E_x.
- **MUST-FIX 5.** Update the §4/§8 inputs to the v22 values (C_TA 2.35e4 per 99; E_x 5.29/40.2 per 87) and restate the verdict. The conclusion is unchanged: NK FAILS; F* ≲ 2e-14 ceiling set by the T-row Lip rows (S_gt, S_gg). 84's E_x = 1343 (route (ii) for Ê, IND) is superseded by 87's Lemma 87-G.
- The 84 FAIL verdict and K_E ≤ 200 = dead are ACCEPTED as IND negatives.

**Verdict:** 83 AMEND (MF1–3), 84 AMEND (MF4–5; MF4 may reopen Z₀ even at small ε).

## 2026-09-28 round v22 — 97/89
Reruns: p1_level2_Q28.py, p1_doc80.py (104 s) reproduce Q = 0.187702658133 ± 2.1e-13, all 29 P1 certified; tailsplit_small.py reproduces B sin² 9.1e-4 vs perp 1.
**89 (arb rigour):** poinc_bubble.certify is sound: exact fmpq S = λD − N − Schur(high), float Cholesky only builds X, PD of X·S·Xᵀ by arb Gershgorin (PD ⇒ X nonsingular ⇒ S PD by congruence); λ is exact rational. Q arithmetic in arb, zone constants entered as exact decimals. Python max() on arb is harmless (margin 1.6e-3 ≫ 1e-13). Residual trust: the Legendre level-1 high-block bound whi/((Kp−1)Kp) is cited from 61, not re-derived here. Status stands: CLOSED only conditional on 54's ASSUMED G_sym (and G_full = 2G_sym); 0.16% margin, so the condition is live.
**89 vs 97's L80f: INVALIDATED if L80f is adopted.** (i) Q uses one angular class M = 603 on every element; L80f has M_e down to 80 — the angular term must be redone with M_e (and, for m ≤ M_e, it is not an angular bound at all). (ii) P1 certifies the bubble tail T_B above p_e on doc80's p (up to 64); L80f changes p (9–44) and the tail is T⊥ ≠ T_B, so 61 P2/P1 do not bound it (97 §4 admits this). Nothing from 89 carries over except the certify() routine itself. 89 must say "certificate for the T_B/doc80 route only".
**97:** (a) T⊥ is computable: the a- (or a_P-) orthogonal projector depends only on J/layout and m — not on x̄, not on k — per-mode banded solve. OK. (b) sin² = 1 is in the a-pairing only; the k-dependent block is not orthogonal (σ_ct(T⊥) = 0.70 at k = 290, IND), so "g 94.6 → 69.8" must be restated as the a-angle part of 75's g, not the full coupling. (c) All S2/S0 are Ritz LOWER bounds on sups — wrong direction for a proof; the 0.6 drop rule is calibrated on two drops and 21 sampled modes. (d) Q budget "unchanged" is asserted from S2 ≈ T_B, not recomputed; the 89-style Q on L80f is absent. (e) Y_T on ×5 smaller J not measured. Verdict: 97 REDUCED is correct; nothing CLOSED except the definitional sin² and the Leray rank-one formula. Adopting L80f currently reopens B7a (P1+Q).
Minimal missing input: per-mode certified λ₁(a/B_w | T⊥_m), m ≤ 603, both weights (interlacing + Lehmann–Goerisch, arb, pod), then Q recomputed on L80f with per-element M_e.

## 2026-09-28 round v22 — 92v2/93/95
**92 §9–13 (dd tables, defect_dd, runtime_bound).** Ran `scripts/gal/tests/test_defect_dd.py`: 21/21 PASS (22.5 s); dd vs arb 7.4e-31 (rel 8.0e-31), ≤1e-3 of the run-time bound elementwise; flush path 2e-2 of T_flush. Table rigor: `to_dd_table` books |hi+lo−v| in arb including radius; zero-containing inexact balls give rel = inf and trip the 1.5u² assertion (safe). Accepted. The 4–7e-15-of-max|R| float sync is explained adequately: it is 15–40 u·T_R, while an omitted term would be O(1). But it is a smoke test, not a proof of formula agreement, and S1 correctly says so (the arb reference shares the graph with dd). **ssrc treated as exact IS a gap**, though correctly labelled REDUCED. It is a definitional input of the certified discrete operator, so its error vs the true Oseen wake integral (scipy quad 1e-11/1e-9 plus the u>200 asymptotic tail) must be booked in the closure-model/tail error. The dd bound cannot absorb it. At 1e-9 relative it may exceed ρ_stop by orders. Also REDUCED/OPEN: the production T_R (pod run), the dd pipeline at production scale, and the L hand count (S2).
**93.** The qf2_budget.log SUMMARY matches the §0/§1 tables: F_T^max 1.7e-14…5.1e-11, route-W ×0.66–2.4, η ≤ 0.069–0.085. Defects:
- (i) **§4 is stale.** `qf2_model_pess.log` HAS finished and gives K ≥ 25/28/28/29 for B = 5e-11/5.2e-12/3.4e-12/1.9e-12, and K ≥ 33 at 3e-14. So "budget K = 28" fails at scenario G, and ~26–27 at q = 0.35 is an underestimate. Recommend K ≥ 29, or K ≥ 33 for derived targets.
- (ii) The spatial "need M≈270, Σp≈450" and the ×2–3 margin come from a model whose R_sp is floor-dominated: it rises with dp. The per-share B/√336 at B = 1.9e-12 is ≈1e-13, which is below the 4e-13 floor. So the margin is not resolved at the tighter targets and should be marked unresolved there, not "×2–3".
- (iii) Everything rests on a synthetic orbit; the only real orbit is Re = 50 and unresolved.

Status REDUCED/IND is correct. A0's norm (Z₀ = 16.7, no window) remains the blocker.
**95.** Ran the selftest (`FIX_SELFTEST=1`, from cert/): 6/6 overlaps with arb. My independent check vs mpmath besselk (60 digits) at |z| = 20–224, arg up to ~π/4, n = 0,1: all enclosed. Checks:
- The DLMF 10.40.10/11 use is correct: χ(ℓ) and a_j match, V ≤ 1/|z| for |ph z| ≤ π/2 is enforced by the Re z > 0 assert, ℓ = 24 ≥ ν−½, and the remainder uses a lower bound on |z| over the ball.
- Kball's box ⊇ disc is fine.

Minor rigor nits:
- (a) `float(arb(rem).upper())` and `float(arb(R).upper())` round to nearest, so they can undershoot by 1 ulp. Use the arb radius directly, or ×(1+2⁻⁵⁰).
- (b) **More substantive:** int_inv_arb.run_OS prints `v.str(5, radius=False)`, i.e. MIDPOINTS. The tail term (c0·tail, via real `bessel_k` at xL) and the λ factors are balls, so the printed value is not an upper bound if any radius is large. The merge's ×(1+1e-4) covers only print rounding. Print `.upper()`, or assert rad/|mid| < 1e-6 per chunk.
- (c) The p29fix_bessel.py docstring says |z|~60–150; the doc says 60–230.

Verdict: the p29 fix is CLOSED (code) after (a)–(b). Masses stay REDUCED pending the pod rerun+merge.

## 2026-09-28 round v22 — 99/91 (hostile referee)

Reruns (sandbox): kn0_lift, kn0_rows, sigct_selftest, a13b_rho_v3 reproduce every quoted number (C_TA 2.354e4; 108.539/132.948 at M=3000, first coercive M=2300; (J,t)+(c,t) 1.959e5, (t,t) 1.67e5; ρ̂ 3.382/2.115, 1.026/0.840 cross-removed; thresholds). kn0_kernel reproduced for k ≤ 80 (identical table) before the sandbox cap.

### 99
1. **Far region: float is NOT acceptable for a CLOSED label; needs arb.** Λ_R(k) = min_{R_n} max(near, far). The optimiser drives R_n to where far ≈ near (k=16: 160.9 vs 162.1, 0.7 %; k=40: 84.8 vs 85.4; k=5,10,12,24 likewise), so *every* Λ_R value — including those where "near binds" — is valid only if the float far value is a true upper bound. The claim "large-k constants are arb-certified" (§1.6, §0 item 4, self-referee) is false: at k ≥ 290 the far term (22.8 vs 26.6) is load-bearing through the max. Three unenclosed steps (h̄ grid suffix-max with 0.1 %, estimated quadrature error, observed-not-proved ℓ₁ monotonicity between grid radii) mean C-R(f) is IND-plus, not C-R. Λ_c is float everywhere. Required: acb.integral ℓ₁ with interval h̄ (doc's own "mechanical" upgrade) before C_TA, sup_{k≥290}Λ_R ≤ 26.57, or E_x may be cited as certified. Relabel item 4/5/6/§4 rows REDUCED until then.
2. Lemma 99-L: fine as stated (C-R given U_out, U_all, G_Ω). But 108.5 is contingent on the design change M_L=3000; nothing covers 604 ≤ |m| ≤ 2300 now. 83's 127.8 must not be replaced by 132.9 until the core extension is adopted in BASIS_SPEC. Plug-in U_out=1.25 is an x̄ sup and must be enclosed from x̄.
3. Lip rows: bookkeeping ok; inherit issue 1 (Λ_R) and plug-ins v̄, G_A. ×3300 drop in (t,t) rests entirely on Λ_R(k) decay — i.e. on issue 1.

### 91 (+63 patch)
4. **σ_ct ≥ 0.990 is a lower bound on a sup; it can bound nothing above.** It can only certify FAIL if it exceeds a threshold; 0.99 < 1.16, so it certifies nothing. Usable only as a sanity check on an eventual upper bound. **63 Change 2 still lists "basis-only σ_ct (91 §3)" as an A6′ input — must be struck** (σ_ct enters only as an upper bound in κ_c ≤ λσ, where a lower bound is inadmissible). Lemma 91-N/91-E/91-T′ OK as proved.
5. **ρ̂ = 0.84 is optimistic, likely FAIL.** The row keeps T_B's ρ₁, ρ₀; 91 §3.6 itself says they "roughly double" on T*. With ρ₁,ρ₀ ×2: κ_c ≈ 1.75·0.068 + 12·0.0038 ≈ 0.16 → threshold (a13b [3], interpolated) λ_tc^B < ≈0.78, vs λ_tc^B = 0.86 → ρ̂ > 1. The "only passing design" does not pass on its own proxy. Also r₁ is at the Stokes energy bound (attained), so no slack.
6. **91's T* vs 97's T⊥: incompatible; only one tail can be chosen.**
   - T⊥ (97) is energy/a-orthogonal (⟨Δt,Δy⟩=0): kills only the ν-part of the cross. 91 shows λ^S is the ikΩ⟨∇·,∇·⟩ part (ν-part ≤ 0.05), so T⊥ leaves λ^S ≈ intact → ρ̂ ≈ 3 (proxy FAIL). 97's own σ_ct(T⊥) = 0.70 at k=290 (A-pairing, L71f) is ≠ 0.
   - T* (91) is k-dependent and oblique: 97 measured the (forward) Stokes-orthogonal T_k at sin² = 0.24 (k=290); the adjoint version is its complex conjugate constraint, same angle. That destroys 97's sin²=1 premise (62 R2 identity, ring-variable M, n 1.82e6→3.64e5) and inflates g_T by ~2, which feeds ρ̂ via Y₀/m_gt — unaccounted in 0.84.
   - Norms differ too: 97's σ_ct is A-pairing, 91's is Y_S (L²-datum); 97 §5 already flags the Y_S version OPEN. The numbers 0.70 and 0.99 are on different layouts and norms and must not be compared.
   - Net: under T⊥ the joint block fails (λ^S); under T* 97's savings and angle are lost and ρ̂ likely >1 (item 5). A13/E-ii joint block remains OPEN with no demonstrated passing design. Owner must decide; the minimal missing input is a proxy run of a13b on T* with recomputed ρ₁, ρ₀, g_T (sin²) and Y₀ — or a λ^S-killing mechanism compatible with a-orthogonality (none known; two-sided orthogonality impossible, 91 §3.6).

Verdicts: 99 — REDUCED (far/Λ_c need arb; lift conditional on M_L design). 91 — lemmas PROVED; ρ̂<1 OPEN, "(a)+(b) passes" withdrawn to "untested"; 63 Change 2 σ_ct input to be removed.

## 2026-09-28 round v22 — gal_bc/newton
I reran everything here: test_bc gives 33/33 PASS (66 s). `gal_bc.py mrstudy` reproduces the table exactly. I also ran an independent check script, /tmp/claude-0/xchk.py.

**Exact DtN math: VERIFIED independently.**
- Derivation. Write ω = e^{λx}W with λ = 1/(2ν), for the harmonic e^{ikτ}. Then ikΩω + ω_x = νΔω becomes νΔW = (λ/2 + ikΩ)W, i.e. μ² = λ² + 2λ·ikΩ. This matches `mu_of`, and the code takes the branch Re μ > 0, so K_n(μr) is the decaying branch.
- Jacobi–Anger. e^{λR cosθ} = Σ I_j e^{ijθ} gives Φ_mn = I_{m−n} K_n. For the radial derivative, ∂_r e^{λr cosθ} = λ cosθ·(…), and the cosθ factor shifts the index by ±1: λ/2 (I_{m−n−1} + I_{m−n+1}). This matches the code.
- Recurrences and scaling. K_{n+1} = K_{n−1} + (2n/z)K_n and K'_n = −(K_{n−1} + K_{n+1})/2 are correct. The exp-scalings are constant factors and cancel in X.
- Direct trace test (n up to 80). Decaying branch at M = 384: k = 0 error 1.9e-11, k = 1 error 1.3e-12, k = 2 error 6e-13. The growing branch I_1 is rejected with relative error 1.0 (correct).
- At M = 256 the k = 0 error is 1.2e-3, which confirms the claim that M ≳ 350 is needed.
- Minor: the 4.5e-13 figure holds only for low n. At n = 80 the error is 1.9e-11. ‖X‖ is 3.6 at M = 384, not the stated ~2. The rank is 58 of 769, so upstream traces are treated as ω_r = 0. This is fine for the row, but it must be stated.

**M/R study: CONFIRMED.**
- The symbol error is flat in M once M ≥ 256. It scales as 1/R at k = 0 and as 1/R² at k = 1. It is the symbol remainder, not truncation.
- Caveat: only m ∈ {0, 1, 4} are probed. The remainder grows like m⁴, so the table says nothing about high m.

**gal_jac Ω fallback: FIXED** (it now raises instead of defaulting to 0.44).

**test_newton: FAIL** (test_real_galerkin_quadratic).
- Residual history: 2.9e-4 → 3.8e-8 → 1.3e-11. The last step's rate is 1.46, below the 1.5 threshold, because it lands on the roundoff floor.
- This is a flaw in the test, not evidence against quadratic convergence. Must-fix: exclude steps where h[i+1] < 1e-9.

**run_gal.sh s3 memory: MUST-FIX.**
- `memest` gives 52.9 GB for 54.4M unknowns (GMRES basis plus grid). That is under the 55 GB cap, but it leaves out the preconditioner and the Jacobian workspace.
- gal_pc.production_estimate gives at least 1350 GB even with bm = 0 (model), and the planner reports "no plan under cap".
- Consequence: make_pc raises MemoryError, and s3 falls back to the IDENTITY preconditioner, with only a warning. An unpreconditioned GMRES at this size will not converge.
- Also, GAL_PC_CAP_GB defaults to 40 GB on top of the 52.9 GB, and 93 GB is more than the 71 GB cgroup.
- Required: memest must include the PC, and s3 must stop (not fall back) when no plan fits the cap.

**Verdict:** gal_bc ACCEPT with the minor wording fixes. gal_newton: AMEND (the test fix). run_gal.sh s3: BLOCKER (as configured, production has no feasible preconditioner).

## 2026-09-28 round v22 — 85/96
Reruns: ke_threshold.py, ke_local.py (coarse+fine npz), kb_onset.py, kb_cost.py reproduce their logs exactly; kb_resolvent.py N10 K12 at k=12,200 reproduces n10k12_kx4.log bitwise (needs SPEC_CORE_DIR=rdeal core with spec_newton; not documented in 96). ke_local with (Uff,gff)=(1.05,.1),(1.2,.1): K_E moves ≤1.

**85 — verdict: Thm 1, Lemma 2, Lemma 3/3L ACCEPT as mathematics (for the Dirichlet-at-R₁ model operator). K_E numbers INDICATIVE; the "CLOSED" row for K_E-lowering is premature.**
- Lemma 3L: checked line by line. Re-part: transport skew needs div Ū = 0 exactly and v|∂D = 0 (✓, any Ū·n at R₁). S real-symmetric ⇒ v̄ᵀSv real, W real-skew ⇒ v̄ᵀWv imaginary, |W|_op = |ω̄|/2 ✓. Pointwise Young then sup_x of the bracket is legitimate: sup of sum ≤ sum of sups, and the integral inequality only needs the pointwise bound ✓. ρ₁ via max_z(az − mz²) = a²/4m ✓. Fredholm/invertibility ✓. Monotone in |k| at fixed (s,ε) ✓ — certification must fix (s*,ε*) at K_E (scripts optimise per k, harmless given monotonicity, but §6 must certify at the chosen pair, and ρ₀/ρ₁ use DIFFERENT optimal (s,ε) in ke_local: two sups, as §6 allows).
- Lemma 2 ✓ (Re part, Ḡ_s z² + ‖g‖z).
- Thm 1: time-periodic structure handled correctly as a Fourier-in-t convolution; weight ratio (1+J/K)^α ✓; Minkowski over j with |(U_j·∇)v| ≤ |U_j||∇v|_F for complex U_j ✓; P a contraction, pressure never paired ✓; A-bootstrap ✓. Scope limits (MAJOR, not errors): (i) it inverts the E↔E block of a Dirichlet-at-R₁ operator only — the real E-block carries the interface/DtN rows (IFACE-REG, §5.3), so "CLOSED" means closed for a model operator; (ii) the Ω-border column and phase row are outside; (iii) the conj-chart caveat (§6) is real if production runs CONJ on.
- MAJOR: sharpness evidence (§4, "within ×1.15") is for ρ₀ only; ke_resolvent computes no ρ₁, yet C̃ρ₁ is ≈80% of θ. Whole-plane Oseen symbol gives ρ₁ ≈ U/(νkΩ)·O(1) ≈ 1.07 at k = 87 vs Lemma-3L ≈ 1.3, so ≈ ×1.2 — plausible but unmeasured. Label accordingly.
- MAJOR: C̃ is the load-bearing unknown and §5.1's sanity argument is wrong in form: C̃ = Σ_{j≠0} sup_x|U_j| ≥ sup_{x,t}|Ũ| (triangle, sups at different x), not "= peak oscillation speed"; the v′_rms 0.25–0.3 figure is uncited and looks like Re≈100 data. Ledger holds NO orbit sup of |U_j| (only wall |ω_k|: 0.330, 1.2e-2, 5.9e-4 FreeFEM v11 ⇒ wall part of G̃ ≈ 0.68 ✓). Supercritical scaling √((65−47)/(100−47)) ≈ 0.6 of Re-100 amplitudes suggests C̃ ≈ 0.3–0.45 ⇒ K_E(½) ≈ 105–150; G̃ interior "1–2" is unsupported. Design K_E ≈ 125 stands only as INDICATIVE until FreeFEM harmonic sups are computed (cheap; do it before anything else).
- MINOR: all ke_/kb_ scripts use Ω = 0.42 (ledger convention); true Ω = 2π·St/2 ≈ 0.438 ⇒ K_E conservative by ≈4%. Say so.
- MINOR/INCONSISTENT: R6 cites 75's ε ≲ 3e-3; 78 supersedes with ε ≲ 3e-4 (78 l.386/399). R6's "cost ∝ K ⇒ ×0.3–0.45" contradicts 96 §4 (dense coupled core ∝ K_low³, 2.4e6 pod-h at 25). Retract that sentence.
- Proxy is the STEADY flow, not the time mean (acknowledged R7); sup at shoulder insensitive (checked).
- Orphans: scripts/ke_schrod.py/.json/.log and ke_split.py (21:38–21:48, before 85's own scripts) are NOT referenced by 85. They implement an earlier "Lemma 85-A/B/C" design (Schrödinger/Hardy β(a) on SYNTHETIC Thwaites-model fields with an oscillation lobe A_o, 71 GB cap) that the final 85 does not contain. Not load-bearing for 85, but 96 cites them and "85 Lemma C". Owner (85 prefix) must delete or label them SUPERSEDED.

**96 — verdict: Lemma 96-G, 96-B and §2.3 ACCEPT; conclusions INDICATIVE and partly stale.**
- 96-G: all four block bounds rederived (cb = −Σ_c⁻¹P(D+N)⁻¹; bb = δ/(1−c)·(1+μ/(1−μ))) ✓; ab + c < 1 ⇔ μ < 1 ✓ ("necessity" is only for this majorant route — reword). §2.3: I − C_mL = (−E)^m, θ-norm row sums (a/θ, θb + c) ✓; m ≥ 12 at q = ½ gives 2.4e-4 ≤ 3e-4 ✓. 96-B Schur test ✓; the masked-weight certinv2 flag is OPEN as stated.
- MAJOR (stale inputs): written before 85 existed — K_E ∈ {130,200,290} vs 85's 87–160; relies on "85 Lemma C: δ_k ≤ √2/√(kΩ)" which is not in 85 (85's ρ₀ ~ 1/(kΩ), ρ₁ ~ 1/√(νkΩ·…)); kb_onset's β_d ≤ |Ũ_d|/√ν + |∇Ũ_d|/√(kΩ) is a model, not derived. §3 energy onset table must be redone with 85 Lemma 3L + Thm 1; note that 85 Thm 1 with C̃,G̃ IS the band onset, so K_on ≡ K_E(85) and the band is empty by construction — the §3/§5 conclusion ("K_low ≈ K_E") then holds rigorously-in-form, not just by model.
- MINOR: sandbox synthetic state has Ω = 0.332, so the "k" axis of §3 is k·0.332/0.438 ≈ 0.76k at true Ω ("k = 400" ≈ 303). Conclusions unaffected (flat c_X).
- The discrete ℓ^∞_w/ℓ² onset failure (c_X 1e3–1e4, c_ℓ² 25–110, linear in amplitude) is reproduced; resolution-dependence (1/σ_min growth) correctly flagged as N10 under-resolution, so it condemns certinv2's norm, not the continuum. Accept.
- Cost: model extrapolation (56/74) ×10⁴ in n; INDICATIVE. The headline 2–5e4 pod-h is for K_low ≤ 4, which §3 itself forbids; state the operative figure (dense core up to K_E ≈ 90–160 ⇒ ≥ 1e8 pod-h by the ∝K³ model) as the verdict: A1 part 2 is DEAD in the frequency-domain certinv2 architecture, not "OPEN/REDUCED".
- Program-level: 85 + 96 together say lowering K_E does not rescue the coupled core; only a time-domain/Floquet core or an energy-norm certified core remains. Escalate.

## 2026-09-28 round v22 — 87/88/98
Reruns (sandbox): collar2_split, collar2_LamS, lift_product_form, lift_defect, gpt_ptilde — all reproduce the doc numbers to printed digits (E_x 40.21 / 687.6 / 165.8; graph slot 5.291; C_TA(0) 23.48; Λ_S(290)=171.2; ‖Δℓ₁‖=664; sup D=0.0561; C_tr=[0.664861026800±2e-13], G_P=0.038908). collar2_edges/ramp not rerun (time); their outputs enter only T3/[1b].

**87 (collar edges).**
- Lemma 87-G VERIFIED. Signs checked: χLṽ = L(χṽ) − [ṽ∂₁χ − 2ν∇χ·∇ṽ − νṽΔχ]; 𝔈∗L(χṽ) = P(χṽ) = −∇N∗(∇χ·v) off supp; div(χṽ) has no r=100 layer because v|₁₀₀=0. The r=100 layer, Δv, λv cancel exactly — an identity, no numerics. Hypothesis "Ê column carries no pressure" is load-bearing (self-referee admits); consistent with 72's A-pairing (rows ‖Pf‖), accepted.
- Lemma 87-F VERIFIED: ∂_j(a_jv_i+v_ja_i) = (a·∇)v_i+(v·∇)a_i given div a = div v = 0; Ū−e₁ linearisation correct, so v̄ not 2v̄.
- MINOR: Poincaré step ‖v‖_{L²(C_ρ)} ≤ √(100−ρ)‖∇v‖ stated without the r-weight (circle L² vs annulus measure, factor √(100/ρ) ≤ 1.01). Harmless but state it.
- MAJOR (verdict wording): §0 "e←g ≲ 10: YES with the energy slot" is not earned. 5.29 requires 87-N, whose re-plumbing of every a₀/a₁/a₂/c_∞ row (Lip, ℓ_tg^g, Γ̂_E) is OPEN; the only value valid in the current architecture is 40.2 (SPLIT α=1). Also 5.29 is a 6-point sampled sup, no sandwich. Status must read REDUCED/conditional, not YES.
- C_TA: 23.5 per harmonic and 1.07e4 under SPLIT reproduced; "≲100 suffices" rests entirely on 83's placeholders (z_ce=0.05, L_ℓg=0.1 — the latter now shown wrong by 88). Not a result.
- All constants float (79 kernels, plug-ins v̄=0.25, G_A=0.15); Λ_R extrapolated k^{-½} beyond 400. Nothing CLOSED numerically.

**88 (lift edge).**
- §1 product-form death VERIFIED (664 per unit ψ′ trace reproduced); L_ℓg=0.1 placeholder in 83/87 Perron runs must be removed.
- Lemma 88-S (flat, U≡e₁): proof correct in the model.
- MAJOR (flat→real): lift_defect.py integrates the source f=(v̄·∇)u_τ over the WHOLE half-plane y>0, not χ(y)f. By 78-3′ the T-row sees only χ·R. For small m the potential part e^{−κy}, κ=m/100, extends to y~100/m — i.e. through the whole disk for m=1, where U−e₁ is O(1) (cylinder, wake), not |v̄|≤0.25. So (i) the computed D is not the defect of the defined operator, and (ii) the "V_W on [98,100]" input list is inconsistent with the source actually used. Fix: rerun with χ-truncated source (y∈(0,2), linear ramp) — expected smaller, but must be computed; plus the u_τ vs disk-solution difference must be shown not to enter (R2 argues it via η, but the script does not implement η).
- MAJOR: E≈59 for the Oseen-adapted lift uses η-commutators "O(|τ|/kΩ)". Unjustified: u∂₁η and ν∇η·∇u on [97,98] carry the potential part ~|τ|e^{−2κ}≈|τ| at small m with no 1/kΩ gain; with w_K=17 this alone gives E ≳ Γ̂_E d·17. E and hence row g's 3.3θ_g/θ_ℓ are unsupported.
- Also: "T[ℓ]=0 since supp ℓ⊂{χ=1}" false for ℓ=ηu_τ (η cut on [97,98], χ=1 only r≥99); the conclusion survives because ℓ=u_τ on supp χ, but say so.
- R5 (A_ℓg ∝ L_ℓg ~10³ in ‖A‖/Z₂) remains a live cost; not computed.
- Status D<0.97: REDUCED (IND) accepted only after χ-truncated rerun.

**98 (g←P̃).**
- Lemma 98-1 VALID in the Stokes pairing: 72 rows are b=⟨Lx,Ay⟩, Ay∈H, datum norm Y_E=‖w_kPf‖_{L²(D)} with w_k spatially constant, so ‖P‖_{L²→L²}=1 applies exactly; ⟨1_A∇q,Ay⟩=⟨P(1_A∇q),Ay⟩. It would FAIL if any row carried a spatial weight (e.g. W) inside Y — check Y_T for F-2.
- C_tr arb VERIFIED (∫dθ/(1+r−r cosθ)=2π/√(1+2r) correct; W² factorisation correct). Weight-ratio monotonicity for s≥¾ correct.
- Withdrawal of "g←P̃ = 0" and F-1 (99 pin) accepted.
- F-2 is the real item: 119θ_T/θ_P is not small; T-row owner must answer (Leray-projected T rows kill P̃ only if P̃ is globally H¹ — it is not, jump at 98/99). Treat as OPEN MAJOR until shown absent or booked; θ_P ≥ ~10³θ_T would be needed otherwise, which inflates c←P̃=1.443/θ_P's companion rows.
- Entries REDUCED (78 plug-ins), agree.

## 2026-09-28 — 101 WEIGHTED_TAIL (self-referee, main session)
ACCEPT (L101-1, L101-2 elementary, checked). L101-3 AMEND-level caveats: inherits 85's model-operator limitation; K_E cost ×~1.8 via C̃_w; 93 targets must be redone in ℓ²(w). Numbers recomputed from kn0_rows.json: C_TA 2.35e4→681, S_R ×38, T_L ×79. Not a closure of C_TA≲100.

## 2026-09-28 — 101 independent referee
Rerun (kn0_rows.py functions, Λ=6.025, K_E=290): C_TA 2.354e4→680.8 (×34.6); β=1.25/1.5: 511/406; S_R 1.385e5→3.69e3 (×37.5); T_L 3.22e6→4.06e4 (×79.3); S_H 1.53e4→26.6; (c,t) row 1.76e5→1.76e3 (not reported in 101; it was the largest row); full (J,t) 1.96e4→474, (t,t) low part 1.54e5→1.94e3. Arithmetic CONFIRMED.

**Verdict: REJECT L101-3 as written; L101-1/L101-2 ACCEPT (elementary, sharp); headline gains NOT usable until the tail inverse is redone.**
- FATAL (L101-3 wrong object). 85 Thm 1 and 59 GP-E are inverses of the Ê block |k| ≥ K_E; they work because kΩ ≥ K_EΩ dominates (ρ₀~1/(kΩ)). Slot t is 47's SPATIAL tail at |k| < K_E (incl. k=0), whose inverse is g_T = ‖Σ_tt⁻¹‖ = 86 (71 N71-3/78 §1), an energy/Poincaré bound with no kΩ gain. 47 §1 l.72 states explicitly that unweighted ℓ²_k is REQUIRED because a time weight breaks the space-time structure by Σ_j(w_k/w_{k−j}−1)sup|U_j|. With w=1+|k|: w_k−w_{k−j} ≤ |j|, max ratio at k−j=0, so the commutator in Y_T is ≤ (C'/Λ_P + G'/Λ_P²)‖Δu‖, C'=Σ|j|sup|U_j|, G'=Σ|j|sup|∇U_j|. At C'≈0.25, G'≈1: g_T·(0.0415+0.0275) ≈ 5.9 ≫ 1. The Neumann perturbation of Σ_tt fails; no tail inverse in ℓ²(1+|k|). Also "K_E rises ×1.8" is misattributed: Ê's norm is unchanged, so K_E is untouched; the cost lands on g_T instead, and is fatal there.
- Fix route: w_k = 1+|k|/M (still submultiplicative). Commutator ≤ 5.9/M·(1+…) ⇒ M ≳ 40 for ≤0.15 slack. Recomputed C_TA (ℓ¹(1+|k|) exterior ← ℓ²(1+|k|/M) tail, ratio (1+k)/(1+k/M)): M=10: 2573, 25: 4422, 50: 6628, 100: 9608. Gain ×2.5–9, not ×35. Must be certified with 71's g_T proof redone in the weighted norm (P_T k-diagonal ⇒ commutes, Poincaré per k ⇒ commutes; only the x̄ convolution commutator is new).
- MAJOR (edges not checked in 101): every t-edge that is a CONVOLUTION with x̄ (not k-diagonal) pays ratio ≤ 1+|j|: t←c via β/L_tc (core ℓ¹(w) → t ℓ²(w) is factor 1 only for k-diagonal maps), core×tail→Y_T Lip row. The Ê↔t band edges ℓ_tg, ℓ^Y_tg (78 l.133-134, divided by w₋ because t was unweighted) scale by (1+k_band)/w_g(k): ×≈1 if Ê carries α=1 (83), ×≈17 at 78's α=½. This propagates into A_t = d g_T(β + ℓ^Y ℓ_gc^X), t←ℓ (1.56θ_T/θ_ℓ), t←P̃ (98: 0.0719). ρ̂ = m̂_gt·ℓ^Y is similarity-invariant (OK), but A_t, t←ℓ, t←P̃, E×E→Y_T (2c_∞a₁/w₋) must be recomputed in one α convention.
- Checked OK: P_T (energy-orthogonal spatial projection) and tail Poincaré are per-k and commute with w; tail×tail→Y_T keeps √(2K−1); tail→sup bridges IMPROVE (Σw_k⁻² finite). Structural Schur zeros (78 item 7) unaffected.
- MINOR: defect scaling: F(x̄) has |k| ≤ 50, so the new weight costs ≤ ×51 on the tail residual, not ×290; redo 93 targets accordingly.
- MINOR: 101 omits the (c,t) row (×100 gain) — the biggest Lip-row win; report it.
Status: L101-1/2 PROVED; L101-3 FALSE for slot t; C_TA reduction REDUCED to ×2.5–9 conditional on weighted g_T.

## 2026-09-28 — 103/104
Reruns: pt_slot.py (7 s) and cta2_scan.py reproduce every printed number (κ_ext 99.0/49.5/1.0097; Perron 0.619/1.21/2.56, ε* 5.39e-6; E_x thresholds 2103/54.9; F* 1.69e-18; Φ 5402/4129/2584/708/476/73). Referee scripts: scripts/ref103_llg.py, scripts/ref103_cta.py.

**103 — Thm 103-1 ACCEPT; Thm 103-2 algebra ACCEPT; Perron/ε* claims REJECT (an edge is missing, and the C_TA input is void).**
- Structural zero: genuine. 72 l.45 defines H with f·n = 0 on all of ∂D, R₁ = 100 included. (R-100) moves the r = 100 traces into ℒ, so ⟨∇π, Ay⟩ = 0 for any π ∈ H¹(D). There are no boundary, trace or collar leftovers in the D rows. 78 l.223 ("Q_N would leave ∮₉₉P̃Av·n ≠ 0") concerns only the zero-extension booking, which 103 correctly drops. REQUIREMENT stands: the x̄ D residual must be evaluated in velocity form.
- Lower-triangular A is consistent with 78's zeros. κ_ext formula checked: Green identity, extremal = harmonic.
- **MAJOR (missing edge).** ℓ←g (78 l.247) is the r = 100 trace of 𝔈∗(χR_g) with the *same* collar residual R_g. Under Q_N it carries the same ∇E(q(99)) term, so L_ℓg ×99 by 103's own chain. 103 left it at the 0.01 placeholder. Result: Perron **3.44–3.53 at every ε** (the loop Γ̂dG_ℓL_ℓg ≈ 1.02 with 0.01, and ≈ 10 with 78's 0.1). The effective threshold is L_ℓg < 0.069 at ε = 1e-6, i.e. base < 7e-4, and **none** at 1e-5. 103's ε* = 5.4e-6 is void until ℓ←g is booked.
- **MAJOR.** All §3 rows use C_TA = 681, which is the w = 1+|k| value that 101-referee showed is FALSE. With honest C_TA (Φ·1.42 = 1.0e3–1.3e4) and L_ℓg at 0.01, Perron at ε = 1e-6 is 0.62–0.71 and ε* is 3.2–5.4e-6. That is insensitive, but it must be restated.
- ×99 on E_x: E_x^eff = 3980 is honest under the chain. Perron at 1e-6 survives (0.62); the target worsens to 1.7e-18.
- Lever not mentioned: collar width. κ_ext(1) = 70 / 31 / 10 for r₂ = 101 / 110 / ∞ (extension to 0 at r₂). If Lemma 3′ allows p̃(r₂) = 0 with r₂ > 100, this is the cheapest fix, and it applies to both edges.

**104 — ACCEPT the negative verdict. REJECT the "rigorous" label and the plug-ins.**
- Submultiplicativity of min(e^{d|k|}, 1+|k|): proof correct; numerically max w(a+b)/(w(a)w(b)) = 1 for d ∈ {0.02, …, 0.2}. ρ_j ≤ e^{d|j|} is OK, and the J50 convexity bound is OK.
- C′ = 0.25 and G′ = 1 are unjustified, and G′ is almost certainly low. The sandbox orbit (qf2_orbit_decay.log, Re = 50) has max|ω_k| = 4.9 / 6.0 / 2.4 at k = 1 / 2 / 3, so G′ = Σ|j|sup|∇U_j| ≳ 17. Also |ω₂| > |ω₁|, so the "shedding-dominated" J1 profile is optimistic. At G′ = 5 / 17: κ = 15.4 / 43.8; Φ(B, J1) = 4390 / 8963; float Φ = 1631 / 4619; floor Φ = 229 / 1030. The floor no longer passes even with the exp weight.
- "Best rigorous 2584" is mislabeled: the inputs are rigorous Λ_R, but the plug-ins are float. Call it IND.
- Must-fix: measure C′, G′ with gw_cw.py on the Re = 65 orbit; rerun with J-profile from data.

**Exterior coupling item: OPEN, and worse than 102 stated.** Z₀ fails at every ε once ℓ←g carries the Q_N trace price. The C_TA route via time weights is dead (Φ ≥ 10³ realistically). What remains: (i) an m-resolved trace bound that beats κ_ext at m ≲ 10, or a wider extension collar; (ii) a proved L_ℓg ≲ 7e-4; (iii) the z_ce(k)-decay route (104 §4.2).

## 2026-09-28 — 107 deletions
Hostile read of 107 against 70/74/81/90/67/80/93/98/103, REFEREE 103/104 and v22 gal_bc, gal_bc.py, gal/defect_dd.py, defect_cert.py. No numerics rerun.

**B9 — DELETE WITH AMENDMENT.** Soundness: agreed. No lemma on the proof path assumes a gap. 74/56 invertibility is a certificate output, 81 B′ items 1–4 use certified A_BD/γ/Ŝ, and item 6 is only a sanity statement. A near-singular L₀ can only inflate T/‖𝒜‖ or fail B8.
- Amend §1.2(a). The "collocation artefact" branch is weaker than stated. 81 table l.79 shows σ_min(L₀) = 4.39–4.48e-8 at **zero flow, flat over N = 16…40**. That is converged, not erratic. 81 l.91 localises the mode to the ring/DtN closure rows. It is therefore plausibly a property of the closure model at k = 0, and it may **change under item 4's switch to exact X**, which has rank 58/769 via a pseudo-inverse.
- B8 must report σ_min / ‖(L₀ᴰ)⁻¹‖_w **with GAL_DTN=exact**. The 81 acceptance test becomes a named B8 gate, not a footnote.

**B13 — DELETE WITH AMENDMENT (route P).** Logic accepted: QF has no Z entry, and under route P it is a measured part of F(x̄_G).
- Amend: defect_cert.py l.454–477 computes the ‖QF‖ / ‖(I−Q)F‖ split with a float64 Gram/Cholesky (`cho_solve`), not arb. The split is not certified.
- B12 must either certify the projection (arb Gram, or an enclosed Q) or use the rigorous full ‖F‖ in both Y_S and Y_T (valid, since ‖QF‖, ‖(I−Q)F‖ ≤ ‖F‖ in the Q-orthogonal norm, but then state the norm).
- Also require R2 explicitly: no Y assembly may set QF = 0.

**98 F-2 + G_P — ACCEPT DELETE.**
- Thm 103-1 holds as a column statement. The P row, lift and exterior entries are covered by 103-2 (P̃ column identically 0 under Q_N; ℓ←P̃ = e←P̃ = 0 by A_PP∇ = I).
- The residual pressure entering the P row itself (B(u) on A) is P̃'s own slot, not G_P.
- Spot check: gal/defect_dd.py D rows test against Ay (Stokes part + arb pressure harmonic, l.638–648), with no P̃/1_A term. So the velocity-form requirement looks met in the dd defect. B12 still owns the formal π-invariance test and the P̃-free A_D rebuild.
- Caveat (not a reject): the deletion is exact only under **Q_N**. If anyone reverts to 66's Q_D, F-2/G_P do not come back, but P̃←P̃ = 1 does.

**Row-B symbol error — DELETE WITH AMENDMENT.** The 3.9e-4 item is superseded. The pipeline actions (gal_bc.py l.239 default `symbol`; defect_dd.closure_rows l.657–694 still the symbol form `q2/tsin/Rm`, a must-fix sync) are correct. The frozen-X argument is sound **only for the discrete operator**. The continuum problem uses the true DtN, so the NK zero is a zero of the wrong map unless the gap is booked, and 107 books it in Y only. Amendments:
- (i) X − X_true is a *linear operator* on traces. It enters **DF**, so a Z₁-type term ‖𝒜‖·‖R(X − X_true)‖_{trace→row} over the whole Newton ball is needed, not only ‖(X − X_true)ω̄‖ in Y.
- (ii) The 1.9e-11 figure is for m ≤ 80 on decaying exteriors. Perturbation traces in the ball are arbitrary up to m = M, and the remainder grows like m⁴, so a high-m bound (or a restriction of the trace space) is required.
- (iii) The rank-58 pseudo-inverse sends upstream traces to 0. Justify this with e^{−2λR}-type smallness in the true problem, or book it.
- If the B12 owner shows the r = 100 closure rows are absent from the final F (lift/Ê carries the interface), (i)–(iii) are moot. That determination is a precondition of the deletion, not an optional note.

**Net:** 1 ACCEPT, 3 DELETE WITH AMENDMENT, 0 REJECT. EXTERIOR COUPLING (×99 on e←g, ℓ←g) is unchanged and stays OPEN.

## 2026-09-28 — 105/106

Hostile referee, round v22. Reran `p105_wake.py` (reproduces 2.190, 10.4/12.6/14.0/14.3; the X=6400 row timed out in sandbox but matched the log), `px_wake.py` (reproduces the symbol table and the 1-D axis radii 0.205/1.2/1.58/0.065 at R₁=100). New scratch check `scripts/ref105_aniso.py` (float, IND, ~2 min).

**105 verdicts.**
- Thm 105-NK (right-parametrix, exact-quadratic, (1−Z₀−Z₁)² > 2Z₂Y₀): ACCEPT. Standard; r₋ root algebra checked.
- Pressure cost M_χ ≤ 1+2π, deletions (collar, lift, P̃×99, Ê interface rows, DtN-model rows): ACCEPT as bookkeeping, *conditional* — they are deleted by moving the cost into z_ec/z_ce/𝐌, which are OPEN; no deleted item may be marked CLOSED in 02 until 𝐌 has numbers.
- "Gluing exponentially small for |k|≳5–10": IND only, not checked here.
- w_ee blocker: ACCEPT as a finding against the Oseen-about-e₁ reference in the isotropic W-norm. Honest un-hiding of eps_ext=0 (R6) CONFIRMED: `z0z2_inputs*.json` eps_ext = 0 "exact inverse". 12 §C3 did flag the term as O(1) "inside A, not Neumann" — so 12 is not silent; 79 §200 and every z0z2 run are (they booked an inverse no doc constructs). 66/83/99 do not touch it (66/79 use U₀e₁ base flow with a 0.1 defect, near field only). Earlier Perron values 0.62–0.92 are VOID as closure evidence.

**106 verdicts.** Numbers reproduce the mechanism; W|v̄₀| → F/√(4πν) = 2.19 is correct arithmetic. But the claim "structural: no choice … makes (c) small" is OVERSTATED at k=0:
- Split of p105's monomial (ref105_aniso): ∂₁-flux part 1.29/1.13/1.03, **∂₂-flux part 11.8/13.2/13.5** (X = 400/1600/6400). >90% is the transverse term ∂₂(ū₁u₂). If u₂ is carried with the wake gain √(ν/x) (true of the Oseen wake part of E₂₁, since u₂ ~ (y/x)u₁ there), that part becomes 0.13/0.08/0.04 and DECAYS. The isotropic W treats u₂ like u₁; that is a norm artefact. Classical asymptotics agree: the linearisation about the 2-D wake differs from Oseen by relative O(x^{-1/2}) in wake scaling.
- The remaining ∂₁ part (≈1, scale-critical in |·|) is streamwise transport ū₁∂₁; the 1-D axis model gives radius 0.2 at k=0 after sign structure. Not small enough to call closed, not an obstruction.
- **k ≠ 0 is different and genuine**: the deficit Doppler-shifts the oscillating wake; accumulated phase kΩ·δ·(decay length 1/(νk²Ω²)) ≈ 14.8/k at R=100. That is a ∂₁ transport effect, no reweighting removes it. Remedy must put e₁+ū (at least ū₁ transport) into the exterior reference for |k| ≲ 10–50, or R₁ ~ 10⁴.
- Unverified in the anisotropic route: that X (Oseen inverse) is bounded in the anisotropic norm (potential part gives u₂ ~ 1/r, i.e. W√(x/ν)|u₂| ~ ν^{-1/2} ≈ 5.7 — bounded but not small). Must be computed before relying on it.
- Oscillating-harmonic "→∞" rows are an L²-at-k=0 artefact (106 itself says L² is unusable at k=0); discard those rows.

**Overall.** Exterior wake is NOT a structural obstruction for all architectures: at k=0 it is mostly a weight artefact (anisotropic wake weight is the fix); at low k≠0 it is a genuine obstruction for any architecture whose exterior reference is Oseen-about-e₁ — which includes ALL architectures so far (old A with eps_ext=0 placeholder, and 105). Minimal missing input: exterior inverse with ū₁-transport (W1) in an anisotropic wake norm, k ≤ ~50.

## 2026-09-28 — 108–112

Hostile referee, round v22. Reran `rc_loop.py` (reproduces 112 §5 tables exactly: k=1 Π_c 0.153 at (20,1e4), 671 at (20,1e3); k=0 best 5.66e3). Read logs of `wkn_ref` k=16/32/64/100 (finished: ρ_A 0.74/0.38/0.20/0.15, ρ_B ≤ 0.001 — 111 §4 "runs in progress" is stale, update). Did not rerun rc_ring (3.5 min, log consistent), wk0_rho, ke2_*, px13_* (logs consistent with docs on spot checks).

**111 — ACCEPT mechanism, REJECT as closure evidence.**
- The ρ_A column (Oseen-about-e₁ reference: 3.55/3.11/2.31/1.37 at k=1/2/4/8) independently confirms the 106 obstruction. Good.
- ρ_B ≈ 0.01 rests on nilpotency of B (u₂→u₁ via ∂₂ū₁ large, u₁→u₂ "return path O(x⁻²)"). That return path is small **only because the model has no pressure**. With Leray, E₁₂ = −∂₂Φ − ν∂₂G₀ is an O(1/r) potential coupling: it is exactly 110's K₂₁ (0.2–1 at γ=0, 20 at γ=1). Nilpotency is a model artefact; the true ρ is ~√(K₁₂K₂₁)-type, and 110 shows that product is O(1)–O(10) in majorant. 111 self-referee R2 flags this; it is decisive, not a caveat.
- One-way marching drops upstream ellipticity and replaces the core overlap by u(R₁)=0 — i.e. it deletes precisely the E_ce/E_ec coupling 112 studies. Not faithful for the loop.
- ρ vs norm: NK (Thm 105-NK) needs ‖Z‖<1 in the fixed norm. ρ<1 with one-step gain 0.17–0.48 (log-growing in X) is acceptable ONLY if converted: either an explicit renormed space (certified) or a K^m parametrix whose ‖K^m‖ is certified. Neither is supplied. Lemma 111-P (parabolic, k-uniform, C_ref=e^G/ū_min) ACCEPT as proved for the model.
- k=0 reconciliation with 110: not a contradiction. 111's 0.013 = signed dynamics + no pressure + L¹_xL²_y + spectral radius; 110's 5.4/3.0/1.6 = absolute majorant + pressure-carrying Oseen kernel + sup norm + 2×2 ρ. Neither certifies anything; the gap between them is exactly (pressure return path) × (cancellation). The next computation must be signed AND with Leray.

**110 — ACCEPT.** Correct refutation of my 105/106 "0.04–0.13" (I counted K₁₂ only; diagonal reweighting is a similarity, K₁₂K₂₁ invariant). Proposition 110-B qualitative only. Remaining routes (stream-function norm; signed kernels; ū-reference) correctly identified.

**112 — ACCEPT lemmas, REJECT the "Π_c 0.08–0.15" as evidence of closure.**
- Lemma 112-C (only ∇u; 105 §4 corrected), 112-Ψ, 112-P, 112-W, 112-L: ACCEPT.
- 3rd/odd-order parametrix A_m = A Σ_{j<m}(−E)^j: LEGITIMATE in Thm 105-NK — it is a right parametrix with DF·A_m = I − (−E)^m; Z₀ becomes ‖E^m‖-type, and the price ‖A_m‖ ≤ ‖A‖Σ‖E‖^j enters Y₀ and Z₂ (with ‖E‖ ~ √48 at k=1 that is a ×~50–100 in Z₂; must be booked in the target, 109 has not).
- The k=1 jump 671 → 0.15 between R₂=1e3 and 1e4 is driven by the gap/decay-length (≈1/(νΩ̄²)≈170) exponential and the proxy C = whole-plane Oseen about e₁ **with no Ū**. At R₂=1e4 the core disk contains the whole wake out to 1e4 — the very region where 111 shows Oseen-about-e₁ has ρ_A ≈ 3.5 at k=1. The proxy C is therefore unfaithful exactly where the number is made. Π_c must be recomputed with the ū₁-transport core, not asserted.
- K_Y (4.4–5.2) omitted from tables pushes k=1 to w ≲ 0.005; with pressure (111 R2) w is not known to be < 1. k=0 FAILS in L² (1e4), intrinsic — ACCEPT §6.
- 105 §6.2 retraction (pressure/potential floor a≈0.72–0.93): ACCEPT.
- R₂=1e4 is a hard cost conflict with 108/109 (D₂ Galerkin, certinv, ‖C‖=3000 placeholder all implicitly at R₂≈100–300).

**108 — ACCEPT with flags.** Thm 1 on D₂ with Dirichlet at R₂: ACCEPT (skewness of transport with v|∂D=0 is correct). Per-harmonic BC mixing: ACCEPT. K_E ≈ 126 (84–173): IND, rests on C̃ as a scaling, not a sup. P4 (high-k smallness of E_ec) correctly declared OPEN and now contradicted in form by 112 (floor, not decay). c_A must be redone at the R₂ actually chosen (1e4 if 112 stands).

**109 — REDUCED, not closed.** ρ̂ = 0.86 is conditional on g_T(T*) ≤ 1.16 g_T, an unproved oblique-tail bound; naive 1/sin gives 1.89 (FAIL). Target 3e-11 depends quadratically on the placeholder ‖C‖=3000 and ignores the m-th order parametrix factor from 112 and R₂=1e4. Treat as a sensitivity table only.

**Must-fix.** (1) 111: signed marcher WITH Leray/pressure (at least potential return path) and the core overlap instead of u(R₁)=0; report ‖K^m‖ in a fixed norm, not ρ. (2) 112: rerun Π_c with a Ū-carrying core proxy; apply K_Y; book ‖A_m‖ in Y₀/Z₂. (3) Weighted k=0 core norm (REQUIREMENT K0). (4) Layout consistency: one R₂ across 108/109/112; c_A, ‖C‖ at that R₂. (5) 109: prove g_T(T*) ≤ 1.16 g_T or drop ρ̂<1. (6) 111 §4 stale "in progress".

**Overall.** CLOSED this round: algebraic/bookkeeping lemmas (105-NK, 112-C/Ψ/P/W/L, 108 Thm 1 on D₂, 111-P model inverse). Nothing numeric in the exterior coupling is closed. Decisive open items: exterior inverse about ū with pressure in a fixed norm (all k ≤ ~50, incl. k=0); core-side loop with a faithful C and weighted k=0 norm; P4/high-k floor; g_T(T*); ‖C‖ on the chosen D₂.

## 2026-09-28 — 113–122

Hostile referee, round v22/v23. Reran (reproduce docs exactly): `k0n_cancel.py 512` (XY/‖y‖ 1.9e-6/1.6e-5/2.9e-7/3.9e-8 at δ=0; δ=1e-3 gives 0.17 / 4.3 (k=0) / 0.025 (k=1)), `pxo_nk.py`, `lr_loop.py`, `hk_bound.py`, `hke_majorant.py`. Logs of wknp_*, wk0sf_*, hke_kernel/wake, lr_near/ring, tsb_*, hs_fd_sups, r2_* read, not rerun.

**117 — ACCEPT Lemma 117-T (important), with conditions made explicit.** It is the exactness of overlapping multiplicative Schwarz with exact subdomain solvers; algebra, supports and E³=(PQ)P=0 check out. The spectral test is a check of the cut/gauge algebra only (C=X literally the same FFT), not of any real solver. Consequences:
- 112 §5–6 Π_c, **115's 4.1/1.10/0.88/0.69**, and **121's R₂=1e4 rationale** are all majorants of an identically-zero operator: 115's setting (C_true = whole-plane inverse about Ū, exterior L_w = L on r ≥ ρ_b) is also transparent. Retract as loop evidence. 121's decision must be re-derived from (R) and cost; R₂ may come down (saves the ×3–12 on k ≤ 2).
- "Transparent" requires: (T1) L_w = L on r ≥ ρ_b **for the full harmonic-coupled operator** (any part of B_w deferred to an exterior Neumann remnant breaks it); (T2) C's edge condition = exact DtN of L_w (variable coefficient; not computable); (T3) uniqueness for L_w (cited for Oseen, not proved for the wake operator; k=0 needs it — S2 is a real debt). The **certified** C (Dirichlet at R₂) is not transparent, and X̂ realised as S·A_m (113's ‖K⁶‖ parametrix) is not exact either. So the real quantities are (i) 117-R reflection ρ_R and (ii) the diagonal defects δ (exterior parametrix residual ‖K^m‖, Z₁^c) entering through words D·YX with the P₀/k=0 amplification (117 §2: δ=1e-3 → 4.3 at k=0). Heuristic (ρ_c/R_e)² is one-mode only; b_S1 is still a lossy majorant. OPEN.
- What 115 still contributes: ‖C_true‖/‖C_prox‖ = 8–18 at k=1, K_Y, floor — these now enter ‖A‖, P₀, σ_m (Z₂), and amplify ρ_R and δ. Not loop numbers.

**115 — ACCEPT computations as IND, REJECT verdict (superseded by 117).** Bordered inverse: the (Ω, phase) border removes exactly the neutral Floquet direction ∂_t x̄ of the *orbit* linearisation — yes, that is the mode 115 sees as near-resonant (steady-flow pair at 0.04 is its proxy). It does **not** remove the amplitude (Landau) Floquet direction, exponent ≈ −2σ(Re) = O(0.05–0.2) at Re=65, so a ×5–20 conditioning may remain; it must be measured on the bordered k=0,1,2 block. Also: this forces a coupled k∈{0,±1,±2} core, not per-harmonic C_k. Deflation result (§2.3) ACCEPT.

**113 — ACCEPT (IND).** Signed, elliptic, with Leray: the right computation. ‖K‖ < 1 at R₁=100 all k; R₁=30 k=1 needs m=5–6 (‖K⁶‖=0.33; Richardson drift 3–6% unresolved). Flags: L² window, not the 12/83 NK norm; inflow u=0 still replaces core overlap; Oseen-wake plug-in; R₁=30/100 vs the layout's wake onset ρ_a (state which). Parametrix residual is a δ for 117 (above).
**122 — ACCEPT Thm 122-N and the refutation of 106's k≈64** (resolved kernel h<δ; majorant rerun reproduces c*→3.2–3.4). Consistent with 113: 113's ref A (plain e₁) gives ‖K_A‖ 4.8/2.7 at k=1/4; plain Oseen failing until k₁≈1.1e3 (sup norm, R_w=100, steady wake) is the same obstruction in another norm. Gap: 113's ref B works in L², 122's norm is weighted sup; nothing covers **k < k₁ in the NK norm**, including the 83 tail band 290 ≤ k < 1.1e3 (k₁ ≈ 7.6e3 with oscillating wake).

**114 — ACCEPT.** §4(i) flux monotonicity is correct for any positive data weight (a bounded reference gives a supersolution with LΨ ≥ 0 ⇒ nondecreasing strip flux ⇒ log-divergent Biot–Savart majorant). It dooms **positive-weight/absolute-value vorticity sup norms**, not k=0: the true operator has the zero-circulation-per-station cancellation. Needed: divergence-form ω (or ψ-weighted) norm plus a reference bound on divergence data — no comparison principle for that; nontrivial.

**116 — ACCEPT Thm 116-1 (σ_m² in Z₂; Y₀ untouched) and Lemma 116-F (floor structural, a ≥ 0.087).** Closed forms ζ_m in Π_c are superseded by 117: with transparency E³=0, so m=3 suffices and ζ₃ = reflection+defect terms; the NK loss becomes τ ≈ (1−ζ₃)²/σ₃², σ₃ ≈ 1+‖E‖+‖YX‖ still ~P₀-driven (3e3 unfixed at k=1). Moment bordering (116-B) remains worthwhile for σ; its side costs OPEN.
**119 — ACCEPT; consistent with 116.** P4 false is the same floor as 116-F. Note 116's moment fix acts on q_f (multipoles) only; 119's dominant bound piece is π (wall/edge-vorticity pressure, a ≤ 6–28, reproduced), untouched by bordering. Now only a σ-cost, not a loop condition.

**118 — ACCEPT as REDUCED** (route A proved but useless ×4.3; route B needs q* ≤ 0.15, not shown). 109's ρ̂ stays conditional.
**120 — ACCEPT with RED FLAG:** no Re=65 orbit exists in the sandbox; C̃, G̃ are Landau-scaled from an under-resolved Re=50 FD orbit (×2.4 extrapolation). Not sups. Every constant depending on x̄ at Re=65 is unanchored until the Re=65 orbit is produced.
**121 — ACCEPT c_A, ‖C‖ proxy tables; REJECT the rationale** (void by 117). Recompute layout from (R) + cost + 113's R₁.

**Closed this round:** 117-T/T′ (exact loop cancellation), 117-R form, 116-1, 116-F, 114-R, 114 §4 (positive-weight no-go), 122-N structure, 119-N/S, 118-A. All numeric exterior items remain IND.

**Decisive remaining (priority):** (1) Re=65 orbit x̄ (all constants unanchored). (2) Bordered k∈{0,1,2} core inverse about x̄: conditioning after phase border (amplitude mode). (3) k=0 exterior: divergence-form/ψ norm + reference inverse + (T3) uniqueness — no route currently closes. (4) Low/mid-k exterior (k < k₁≈1e3) in the NK norm with pressure: port 113's ref B to the 12/83 sup norm, certify ‖K^m‖. (5) Reflection ρ_R certificate (117-R) and defect words δ·‖YX‖, then fix R₂. (6) σ₃ reduction (moment bordering, π-term); (7) q* ≤ 0.15 (118).

## 2026-09-29 — Galerkin pod readiness

**Verdict: GO** (S0–S2; S3 GO with the caveat below). Independent referee, from a fresh decode of cert/gal_bundle.b64 (runbook §1 method; decoded tree byte-identical to source).
- Smoke (runbook §2 verbatim): test_dns/test_newton/test_pc PASS; `gal_pc memory 16,14,160,16` = 22.186; `GAL_SMOKE=1 GAL_S3=1` end-to-end exit=0, status PASS, all 7 stamps, checks NO-GO as expected at tiny sizes (6.4 min, 2 cores).
- Full suite: 12/12 test files PASS (basis, bc 53/53, core, defect_dd 29/29, dns, fourier, jac, manufactured, newton, pc, seed_ff, seed_spec).
- run_gal.sh: sizes match runbook table; Newton memcheck = PC + Krylov model vs MEMCAP 55 (S2_k16 ≈ 30 GB); threads Newton 64, DNS S0 8×16, S2 32×4, S3 120×1 (clamped ≤ nproc); exit codes/resume/SIGTERM path consistent with §5; S3 is DNS-only (no Newton), checkpoint has Re, Omega, St, D (Cd), size_spec.
- Sanity: validated 16,10,48 St 0.14051, Cd 1.3909 — within literature (Williamson fit at Re 65 gives St ≈ 0.141; Cd ~1.35–1.40).
- FIXED (source + rebundled, sha256 prefix 9913df9fab5210b0): (1) gal_dns.package now records meta.dtn_anchor (grid anchor of Ω if exact DtN, else None) — S3 checkpoint previously lacked it. (2) POD_RUNBOOK: chunked method now says `rm -f /tmp/gal_bundle.b64` BEFORE the first chunk; anchor note corrected (gal_newton records an unused grid value at S1/S2, not None).
- Not fixable here / risks: S3 at M=603 (memory 4.6 GB, 4–6 h) is modelled, not measured — no memory pre-check guards DNS stages; watch memory.current during the first S3 hour. The exact-DtN anchor branch was only unit-checked (smoke runs in symbol mode). Cosmetic: `gal_pc.py memory … | head -1` prints a BrokenPipe traceback after the correct value.

## 2026-09-29 — 124/126/127

Hostile referee. Reran: `k0e_crit.py` (identical: 2.7801/2.7798/2.7796), `er_rowA.py` (identical 0.70–0.97), `er_budget.py` (identical; Dirichlet R_e/ρ_c ≥ 10.4 at k=0), `s3w_sigma.py` and `s3w_wallp.py` (byte-identical to logs), `s3w_orbit.py` (reproduces; 127-P wall check 2.2e-4 vs 1.74e-4 at k=1, 2.59e-15 vs 2.45e-15 at k=16). k0e_run/er_box/er_amp not rerun (heavy); logs read.

**124 — AMEND.** Accept §1 (L²u = Ḣ⁻¹ω identity; trivial but correct) and §2 (L³ closed form reproduced; energy-pair no-go). Reject the reading of §3 as exterior evidence:
- (a) **Reference inverse is unbounded in this pair on any unbounded domain.** Data ∇·G, G∈L² → u: multiplier ~|ξ|/|iξ₁+ν|ξ|²| ~ 1/(ν|ξ|) along ξ₁=0, |ξ|→0. Windows are bounded only via Poincaré in the Dirichlet box, with Y = 4√(4ν(R₁+L)) (k0e_run.py l.18) growing with L. The observed ‖K‖ growth in L is at least partly ‖S‖ growth from the box, not the wake; nothing shows K = S·B stays bounded as L,Y → ∞. ‖K²‖^{½} flat over ×30 is IND and does not rescue this without a mechanism (the doc's SR5 admits this).
- (b) **Class incompatibility.** Newton corrections at k=0 carry a Stokeslet/Oseenlet (drag change): |u|² ~ x^{-1} over width √x in the wake plus r^{-1} potential ⇒ ∫|u|² diverges (√L and log). So L²u cannot hold the k=0 unknown; 12/83's W-sup can. A route needs an explicit Oseenlet (drag/lift) border with the L² norm on the remainder, plus the L²→W lift. Not stated.
- (c) Signed W-sup "fails 2.4–18" is sampled rows without Leray and maximal at the Dirichlet outflow: an artifact of truncation, not a verdict on 12's norm.
- (d) The base-flow claim "pol_k16 missing" is **false now**: /root/cyl/dnsval/pol_k16.npz exists (16:19, used by 127). Rerun with the real mean flow; F=1.39 and the Gaussian-only wake miss the near wake at R₁=30.
- (T3): the reduction is fine as a statement, but it is conditional on exactly the open window-free contraction. Status REDUCED is right; "the norm that works" is overclaimed.

**126 — AMEND.** Accept §2 (the 1e-3→4.3 decomposition: 44 % relative defect × gain; relative-ε bookkeeping Π ≤ G·κ·(ρ_R+ε)) and §1's Dirichlet reflection laws as IND (square box, ρ_c=12, Oseen-e₁ proxy). k=0 first-order drag law is plausible and consistent with the flux argument.
**The decisive claim fails as stated: the gal_bc edge is the exact DtN of Oseen-e₁, not of L_w (T2).** At r=100 the steady wake deficit is ≈ F/√(4πνx) ≈ 0.2 over width ≈ 3.5, i.e. an O(0.2) coefficient perturbation in the wake sector. 124's own ref-A number at R₁=100 (‖K_A‖=0.65, ‖K_A²‖^{½}=0.33) says the Oseen-e₁ vs L_w mismatch at r≈100 is O(1) in the wake. "The remnant moves to the exterior diagonal" does not cancel: the core's DtN edge and an exterior solver using L_w disagree on exactly those modes, which is a reflection of relative size ~‖K_A‖-type, not 1e-2. Combined with row A's 0.7–0.96 residual on wake families (reproduced), ρ_R ≲ 1e-2 is not supported; the 8e-3 is a Dirichlet, Oseen-e₁, ρ_c=12 proxy extrapolated ×4 in scale on the one family the doc says is not scale-free. κ₀ unmeasured and G₀ unconverged ⇒ Π₀ unbounded. k=1 needs ε ≤ 1e-3 with κ₁ ≤ 18: open.
Decision R₂=100 is **provisional**. It stands only if (i) row A is completed with the exterior Biot–Savart term AND the edge uses L_w's wake (not e₁), or (ii) the exterior k=0 solver starts at R₁ with ref-A-compatible data. Keep the Dirichlet R_e ≥ 10.4ρ_c fallback costed.

**127 — AMEND.** Accept §1.1 (S₃ = unique inverse of I+E; ordering is no lever) — CLOSED. Accept Lemma 127-A identity A₃ = C^T(c−Xe)+A_e e (form, under T1–T3) and the recommendation to drop REQUIREMENT B on route R3. Accept Lemmas 127-P and 127-T as PROVED for the stated Neumann-annulus model (proofs checked; √m loss removal correct).
Must-fix:
- **Layout contradiction with 126.** All numbers use (ρ_c′, ρ_c) = (2885, 10⁴), i.e. 121's R₂=10⁴, which 126 replaces by R₂=100, ρ_c=50, ρ_c′≈37. At that layout: (ρ₀/ρ_c′)² ≈ 0.29, so 127-Y's r ≈ 3.5e-5 becomes r ≈ 0.3·y·ρ_R′ (σ₃ gain no longer automatic); Π_wall grows ×78 and Π_edge ×~9 (R_D=100 ⇒ ρ_c/R_D=0.5, factor 0.05): at k=120, Π_S ≈ 0.07+0.13 ≈ 0.2, not 1.5e-2. Re-tabulate at the chosen layout.
- 127-P's edge condition ∂_rπ = νR_D⁻¹∂_θω is the Dirichlet-edge (119-S) model; with 126's DtN edge the pressure edge condition differs. Re-derive the edge term for the DtN edge.
- Orbit check verifies the wall term only; at ring (40,100) the full value (1.2e-3, k=1) is 7× the wall-only bound and the edge bound was not compared. Add it.
- R3's 0.29 uses the placeholder ρ_R′=1; with 126's finding that the edge is not transparent, add the d-words explicitly.

**Genuinely closed this round:** 124 §1 identity, §2 L³ criticality + energy no-go; 126 defect-amplification explanation and relative-ε bookkeeping; 127 §1.1 σ₃ uniqueness, 127-A identity (form), 127-P/127-T (Neumann model).
**Must-fix (priority):** (1) consistent layout across 126/127 and recomputed Π_S, σ₃; (2) transparency of the r=100 edge for L_w (wake coefficients), not Oseen-e₁; (3) k=0 exterior: Oseenlet border + L² remainder + bounded reference on the exterior (not windows), with the real mean flow pol_k16; (4) ρ_R′, κ₀, G₀ converged.

## 2026-09-29 — 134–137

Hostile referee. Reran: `we_table.py` (reproduces 134 §2 tables; fy edge-ring k=1 = 1.45e-2 at R₂=100), `db_budget.py` and `am_relax2.py` (both byte-identical to logs). we_solve, db_near, bcr_core, am_floquet not rerun (heavy; am_floquet.log confirms it never completed).

**134 — AMEND (REDUCED stands, "REFUTED" withdrawn).** Accept the TRUE/HYBRID construction (mask-exact curl, common box) and the numbers as IND (reproduced). The O(1) far-ring mismatch vs small S₁ return is physically plausible and resolves the *coefficient* part of the 126 objection. Must-fix:
- (a) **ρ_R is an operator quantity; 134 measures two right-hand sides** (Gaussian drag/lift at the origin). 124's ‖K_A‖=0.65 at R₁=100 is a sup over data; 2e-3 on two forcings does not bound it. Need the sup over outgoing traces on S₁ (e.g. power iteration on the HYBRID−TRUE map restricted to S₁-supported data), or an argument that core output lies in a low-dimensional span.
- (b) Mean-flow linearisation only (SR1): the k=1 wake oscillation at r≈100 (O(0.1–0.2) of the deficit) couples k↔k±1 in exactly the region switched off. Unmeasured; this is the referee's original O(1) in a different guise.
- (c) The "mechanism" (zero circulation ⇒ dipole) is a heuristic; slope −1.9 on four points with a model mean beyond r=100 (SR2). Label IND, not a reason.
- (d) Edge-ring reflection at R₂ is 1.4e-2 (k=1, fy); state which ring 117-R actually consumes.

**135 — AMEND.** Accept κ₀=1.07 and raw κ₁=14.2 (coarse, IND) and the budget arithmetic (reproduced). Must-fix:
- (a) **Inconsistency with 137.** Theorem 137-F(i) gives a lower bound ‖M⁻¹‖ ≥ ‖a_φ‖/(|λ₂|‖Ea‖), 1/|λ₂|≈75. A per-harmonic time-mean model cannot contain the amplitude (k=0↔±1) mode, so bordered κ₁=2.6 is blind to it. Budget κ must be the harmonic-coupled bordered norm; the ε₀ ≤ 9.6e-3 requirement is optimistic until then.
- (b) The mean-flow eigenvalue −0.0073+0.4376i is *not* the time-translation mode (that is exactly neutral in the Floquet problem); the Ω-border removing it is a model coincidence to be checked. Note its damping 0.0073 equals am_relax2's 2-exp λ₁ = −0.0073/−0.0079 — possibly the same slow mode as 137's λ₂.
- (c) Fine grid unrun; proxy moved ×3.6 on refinement.

**136 — ACCEPT as OPEN (no numbers).** m-flatness is **not** a coefficient-norm artifact: 140 (shell X-shares 5.4→3.9 %, located at r>40, 1e-9 near wall) and 141 (×0.63/m decay at r<3.2, flat pile-up at r>56) confirm it is the unresolved far wake, consistent with the Gaussian-width estimate. Hence it supports 136 §4's radial split and kills band-truncated core inverses only on r ≳ 10. Script copying of gal_jac.block unverified (BCR_VERIFY never reached).

**137 — AMEND.** Theorem 137-F (i),(ii),(iv): statements correct. **Proof of (ii) step 1 is circular as written** (the displayed identity is 0=0); replace with ℓ₂ᵀAt = −λ₂ℓ₂ᵀEt and At=0 ⇒ ℓ₂ᵀEt=0. Measurement: λ₂ is **not** robust — same log gives −0.0134 (1-exp, tail rms 1.3e-6 ≈ signal at window end, A_inf co-fitted), −0.0153, and −0.0073/−0.0079 (2-exp). Range 1/|λ₂| ≈ 65–140; "75" is a point in it. C1 (|R|=5e-3 perturbation, up to 40 %) and the lagged-D filter make Landau-group numbers unreliable. κ̂₂ unmeasured. Lemma is PROVED; the number is IND at factor 2.

**Closed this round:** 137-F algebra (after proof fix); 134 coefficient-reflection numbers for the two forcings (IND); 136 m-content fact with its physical cause.
**Must-fix (priority):** (1) harmonic-coupled bordered κ at k≤2 including the amplitude mode (am_floquet + bcr_pod on pod) and feed into 135/126 budgets; (2) operator-norm ρ_R^wake (sup over S₁ data) and the k±1 wake-coupling term; (3) reconcile −0.0073 (135) with λ₂ (137).

## 2026-09-29 — 138–141
Reruns (4 threads, all rc 0, all numbers reproduced to the digit): s3r_press 37 50 100 (Π_S 4.898e-2 … 4.738e-3; 127-formula sum 0.208; orbit bound/π ratios 1.03–5.4), s3r_sigma on M24 json (σ₃(k=1) 43.8 / 60.5 at y = 0.736 / 1.032), qsr_rho (ρ̂ 0.860 … 7.01), trr_target (full grid), res_model (time K 27/28 raw, angle M_need 291/224/182/146, radial refined doc80 3.4e-10 / 2.1e-9). Expensive solves (s3r_rhoR, qsr_run/lever, trr_core, res_embed) not rerun.

**138 — ACCEPT §1 (Lemma 138-P) as PROVED form; ACCEPT §2.1 correction of 127-Y; ρ_R′ numbers IND only.**
- 138-P: mode formula and γ = √(1−(37/50)²) = 0.673 check (max of μρ_c′²(ρ_c′^{−2μ}−ρ_c^{−2μ}) at μ = 1 is correct since the map is decreasing in μ for ρ_c′ > e^{1/2}). Robin edge from Δp = 0 beyond R₂ is correct *for the model exterior*; the certified C (140) is Dirichlet-edge, so Π_S = 4.9e-2 applies only to a DtN-edged C. **Inconsistency flagged:** 140 measures ‖C‖ with a Dirichlet edge at r = 100 while 138 books Π_S with the DtN edge. One edge must be chosen for both.
- ρ_R′(k=1) = 6.5–57 is **unbordered, time-mean, M_s = 24 with ±25 % refinement drift**. It must not be used; see the k = 1 synthesis below. The σ₃ ≈ 61 row is therefore a model warning, not a regression of 127.
- c_A on Ω_e not re-measured (S2) — remains a hole in Π_S.

**139 — ACCEPT q* negative and route-B closure (IND, three layouts). ACCEPT Lemma 139-L (algebra verified: E^H L[:,J] = −L_tc + L_tc = 0; C^H L_cc C = L_tc C).**
- Caution on the reading of "ratio 1.00": span(J ⊕ T*_L) = span(J ⊕ T_B), and the Schur matrix is identical to S_B; only the tail Gram changes. The lever is thus a *norm choice on an unchanged space*, not new information; the obliqueness is moved into ‖C‖ (≤ 1.66e4 of 109), which 140 shows enters F* quadratically. ρ̂ = 0.860 is fine, but the Z₂ price of ‖C‖ must be booked in the same ledger line.
- ρ̂ is linear in the ratio (0.860·ratio, rerun confirms); nothing more is learned from the table than g_T.
- (C3) outer tail correctly identified as the minimal missing input.

**140 — ACCEPT k ≥ 2 ‖C_k‖ (converged 1–3 %), weighted k = 0, S_∞; REJECT the operative budget column as stated.**
- The operative column uses σ₃ = 49.9 (y = 0.736), but 138 established y ≥ 1.032 at this layout, giving σ₃ = 60.5 (r-based) / 69.1 (P₀). τ falls ×1.5–1.9; the budget drops to ≈ 1.6e-14 … 2.2e-11 (Y). Fix.
- Dirichlet vs DtN edge (above).
- S2 verdict "≳ 1e-4" is **angular only** (wake Gaussian at M = 160). It ignores the radial defect that 141 finds dominant.

**141 — ACCEPT the (a)/(b) negative (norm-independent ×1e10). doc80 verdict is MODEL-FRAGILE; target is STALE.**
- res_model prints two radial models; the doc reports only the "REFINED" one (region amplitudes, doc80 3.4e-10–2.1e-9). The unrefined global-amplitude model on the same calibration base gives **doc80 = 3.4e-7–1.8e-6** and p_need 105–117 on uniform16. The refined model is 10³–10⁴ smaller *with a larger calibration* (1.5–1.8 vs 0.79–0.91), so the gain comes entirely from the region amplitudes of an unresolved root (which the doc itself says are contaminated). The doc80 "borderline, +4–6 degrees" claim is not supported at better than ×10³. State both.
- The target 3.4e-12 / 1e-12 is 93/121's (τ = 1, L = 454 norm). 140 replaces it by 1.6e-14 … 2.2e-11 in the Y norm (after the σ₃ fix). 141's defects are raw pairings / dual-H² proxy, neither is Y. **Comparison is apples-to-oranges.**
- 3 TB memory figure reproducible from gal_pc; the conclusion "no polishable size meets any target on the pod" is robust regardless.

**Reconciliation 140 (S2 ~1e-4) vs 141 (S2 ~1e-1).** Not a contradiction but not the same quantity: (i) different directions — 140 counts only the angular tail (exp(−(Mσ)²/2) = 3.4e-4 at M = 160, σ = 0.025, reproduced; both use ν = 2/65, so δ = 3.5 and σ agree), 141's 1e-1 is radial (p = 14 on 16 geometric elements) and is absent from 140; (ii) different norms — 140 multiplies a relative tail by ‖x̄‖_X in the ζ-L²/projected-L² Y pair, 141 uses raw Galerkin pairings (which grow like p⁴/h⁴) or a Δ-scaled proxy. The scaled radial 0.23 at p 10→14 is the closest to a Y-type quantity. Net: S2 fails by ≥ 10⁶ in either account; the magnitude should be quoted as "≥ 1e-4 (angular, Y) and ≈ 1e-1 (radial, dual-H² proxy)". A single Y-norm evaluation of the p 10→14 embed residual (trr_ynorm on res_embed's padded x) settles it cheaply.

**k = 1 near-resonance (135, 137, 138, 140) — one phenomenon, two directions.**
- 135: time-mean k = 1 block has an eigenvalue 0.008 from iΩ; 138: ρ_R′ peak at ω = Ω, half-width 0.04; 140: diagonal k = 1 block 802 → 9389 with M. These are all the **time-mean shadow of the Hill-replicated trivial Floquet exponent** (exponent 0 ≡ iΩ in the k-shifted spectrum). In the exact coupled Jacobian this is the exact null ∂_τx̄, which the phase/Ω border removes. Evidence: 135's model border built from the orbit's own ψ₁ drops κ₁ 14.2 → 2.6.
- But the border does **not** remove everything. 137 (Theorem 137-F) shows the bordered inverse retains κ̂₂/|λ₂| with λ₂ = −0.0134 (the Landau/amplitude mode, ≈ 75×). The residual distance 0.008 in 135 and |λ₂| = 0.013 are of the same order; the post-border remnant in 135 (2.6, not O(1/|λ₂|)) is the per-harmonic model, which cannot see the amplitude mode's k = 0/2 content.
- 140's coupled M ≤ 6 blocks (border inactive, maximiser not ∂_τx̄) are no evidence either way: the truncated x̄ is not an orbit there.
- **Verdict:** 138's 6.5–57 and 140's divergent diagonal block should not be used as k = 1 numbers; the correct object is the coupled |k| ≤ 2 block about an orbit of the *same* truncation, with a **two-dimensional border (phase + amplitude, 137 Lemma B)**. Required check (cheap once the pod block exists): overlap of the top singular vector of the bordered coupled block with the λ₂ eigenvector; if high, the 2-D border closes k = 1.

**Must-fix (priority):** (1) pick one edge (Dirichlet or DtN) for C, Π_S and ρ_R′; (2) 140 operative column with y ≥ 1.032; (3) 141: report both radial models and restate the target in the 140 Y norm; (4) pod: `trr_core.py coupled 16` with 2-D border, plus top-singular-vector/λ₂ overlap; (5) am_floquet λ₂ confirmation (137).
**Genuinely closed this round:** 138-P (form), 127-Y correction; 139 route-B negative, 139-L; 140 k ≥ 2 ‖C_k‖, S_∞, S3 negative; 141 (a)/(b) negative, K ≈ 25–28.

## 2026-09-29 — 130–133

Hostile referee, round v27. Spot reruns: `u131_energy.py` reproduces the log byte-for-byte. `k0b_chk.py` reproduces 59.578 ≤ 69.0 + 107.0 and the point-sampling artefact of 251–257. `el2_bridge.py` reproduces (a)–(d), including ×11.8 / 6.0 / 3.2 / 1.9 and |∇log W| = 0.0403 at R = 100. `ek1_highk.py` reproduces all majorant rows (23 s). The big k0b / ek1 window runs were not rerun because this box has only 2 cores.

Hand-checked:
- Lemma R: I_ν = 2π asinh ν/ν², giving c_ν = 2.274.
- Thm U-k: the real and imaginary parts are split correctly, and w = ½ sup|curl| is right.
- Ladyzhenskaya with constant ½, and the Agmon constant 1/(2√π β).
- Submultiplicativity of W, since s is subadditive.
- The formula for |∇log W|.
- A = F/√(4πν) = 2.24.

**130 — ACCEPT as a negative result, with the labels downgraded.**
- Lemma R and Lemma Z are correct.
- §3 is "PROVED" only conditionally. It rests on 83's c_M majorant, which is IND, and on a cited Stein–Weiss inequality on homogeneous groups. Relabel it CONDITIONAL.
- The bordered-inverse claim needs ‖K E_ℓ‖ < ∞, which is not converged (0.20 → 0.48 and still rising). Mark it as open.
- The R₁ ≳ 3e3 crossing is extrapolated from a Gaussian-only wake, and the real far wake is wider (F_fit 1.466, x₀ ≈ −60 per 132). Its direction is unknown.
- Versus 124: consistent. The box walls at |y| ≈ 24 exclude the mode found at R₁ = 100, whose lateral s.d. is 82. 124's 0.34–0.69 is superseded.

**131 — Thm U-k CORRECT. Thm U-2 CORRECT but trivial.** "Uniqueness free" means only that uniqueness adds no cost beyond an r(SB) < 1 certificate. 130, 132 and 133 show that no such certificate exists in any class yet. Must fix:
- (a) U-k is stated in H¹₀. The NK class in 12/83 (W-sup) admits r⁻¹ tails, which are not in L². A decay lemma is needed: a homogeneous X_k-solution has Γ = 0 (Lemma SV), then r⁻², then H¹.
- (b) Cor U-2′ allows "Oseenlet border ⊕ remainder". That alternative is refuted by 130 §6: W⁻²-flux data give profile families outside X₀.
- (c) Ω and F are stale (0.436271 and 1.39, against 0.441435 and 1.466). I rechecked that k_* is unchanged.
- (d) g at ρ₀ = 20 comes from the model wake, not pol_k16.

**132 — ACCEPT numbers (IND).** It is confirmed that 113 is per-k diagonal, so the j = ±1 coupling is genuinely missing there. Must fix:
- (a) §0/§3 say "calibrated < 1 for k ≳ 10". But the calibrated k = 16 value is 4.65 × 0.242 = 1.13 > 1. k = 16 passes only on the window value (0.48).
- (b) In `ek1_highk.py`, C0 = NaN at k = 16 (exp·kv overflow).
- (c) "j = ±2 ≤ 3e-3" holds only at R₁ = 100. At R₁ = 50 it is 0.53 at k = 16.
- (d) The claim that the k = 1 window value is a lower bound is heuristic. Label it.

**133 — the bridge counterexample is CORRECT, but its premise is stale.** "124 rules out L² at k = 0" is superseded by 130's X₀ = span{E_d, E_ℓ} ⊕ L². Y₀ accepts L¹ ∩ L² flux, and Reynolds stresses of L² harmonics lie there (‖v⊗v‖₁ ≤ ‖v‖², and L² via Ladyzhenskaya). So the obstruction holds only against the sup-W k = 0 row. "Necessary and sufficient" is overclaimed. Re-audit against X₀, noting that X₀ carries K_rr ≈ 2 and that X₀ ↔ W-sup is negative both ways. Ω̄ is stale.

**Cross-consistency:** the four docs use three different k = 0 spaces (W-sup, Z₀, X₀) and two different Ω values. The ledger must choose one k = 0 space before any of these certificates are pursued.

## 2026-09-29 — 142–145

Hostile referee. Reruns (outputs in scripts/referee_142_145/): `ka_selftest.py` (ALL PASS, identical); `ka_kernel.py 256` in a scratch copy (grid_LR 91.5616, Lc 9.7289/18.0573, tail 2.1430: byte-identical to ka_out/ka_k256.json); `gs_Q.py` on stored jsons (Q = 0.101747631377, identical; radius is ±4e-13 as stated); **144 pass 1 rerun** (current gs_sup.py, 36 s, not 8 min) and pass 1 on **pol_k8**; `gsc_cert.py 603 D` (0.7387 CERT, identical) and a **new −PΔ sweep m = 504…603** (100/100 CERT, min 0.7385 at m = 603).

**142 — ACCEPT with amendments.** Lemma F checked (tr(M)I − M = [[M₂₂,−M₁₂],[−M₁₂,M₁₁]]; Frobenius equal). Half-plane Plancherel checked: ∫_H|e+o|² = ½‖e‖² + ½‖o‖² + 2Re∫_H⟨e,o⟩ ≤ ½P² + ‖e‖‖o‖; correct. Must-fix:
- (a) **Ω̄ is a point value.** The NK ball has Ω ∈ [Ω̄ ± r_Ω]. B_k is monotone in μ = kΩ, so take Ω_lo for B and the staircase. Q_k/P_k (X, c₁, c₂ depend on μ) are not shown monotone: evaluate them on the Ω-interval (arb ball input) or prove monotonicity.
- (b) Label honesty: "C-R" is arb transcendentals plus a-priori-slacked IEEE float, plus libm acos (one-cell widening). This is acceptable, but it is not "arb-certified end to end". Replace acos by arb (cheap, R4) and stop calling it arb.
- (c) Only nodes 1, 16, 256 exist; the staircase C_TA 3.12e4 is unusable, as the doc says. The pod table is the deliverable. k = 0's far tail is OPEN; k > 1100 still rests on 99.
- (d) The ×1.5 target is missed at k ≤ 64 (×1.75–1.82; Λ_c ×3.5–40). REDUCED is right.

**143 — AMEND.** Lemmas 143-I, 143-S and 143-L are accepted as PROVED. For L, I checked the three-IBP orthogonality of bubbles to ker Δ³ and the trace-matching ℓ ∈ V⁺ (r = 1 end: ℓ matches ψ″(1)). Must-fix:
- (a) Q_m ≤ 0.1863 is IND **in the unsafe direction**: Ritz on V ⊂ V⁺ is a lower bound on S_V. It rests on 4 sampled modes, with a 0.8 % margin. Not closed.
- (b) **Stale G.** 143 still uses 54's zone G values, which 144 refutes: G_sym on (28, 55] is larger (×1.6); on e24–e29 it is smaller. So the T⊥ Q_V/S_W weights, and "m > 603: Q = 0.18770 RIG", must be recomputed with per-element measured G on the **L80f** elements. 144's numbers are per doc80 element and do not transfer mechanically. The 0.18770 is correct arithmetic on refuted inputs.
- (c) ρ̂ ≥ 1.026 on doc80 far p; 0.841 is not an L80f statement (R4). OPEN.
- (d) The S_V certificate (§5) is spec only, not code.

**144 — AMEND. It is certified only for the pol_k16 trigonometric polynomial.**
- Rerun of pass 1 (current Chebyshev-coefficient Lipschitz form): every element is tighter than the stored Markov-form json (e.g. e28 0.0557 vs 0.0886, e18 0.171 vs 0.228). pass1 + far gives Q = 0.101747631377 (identical); pass 1 alone gives 0.13816. The stored json was valid-but-loose, as R5 says. The overwritten log is now regenerated (referee_142_145/gs_pass1_rerun.*). The §2 table's e18 value comes from the old version and should be replaced.
- pol_k8 vs pol_k16: per-element G agrees to 4 digits (Q 0.138158 vs 0.138158), so **the time resolution is converged**. Both runs share the spatial size (16 elements, p = 10, M = 48), so spatial convergence is **untested**.
- (a) **Is G_sym from the M = 48 orbit a valid bound for production x̄? No.** It is an exact-ish sup of a *different function*. The NK linearises at the production x̄ (and Z₂ must cover the ball). The certificate is transferable only by rerunning gs_sup on the production x̄ (the §4 pod command). The 1.847× margin argument is a plausibility statement, not a bound. Also say explicitly whether Q must hold on the whole ball x̄ + B(r*). If it must, add sup|∇u| over the ball (a sup-norm embedding) or confirm that Z₂ carries it.
- (b) **Rigour gap: the "exact polynomial" claim is false for the base part.** ψ_base = (r − 2 + 1/r)sinθ gives r²e_rθ ∋ 2 − 4/r and r²ω ∋ rational terms. P_km is therefore not a polynomial at |m| = 1, k = 0, and the ×10 a-posteriori defect "slack" is a sampled check, not a bound. Fix: evaluate the base contribution in closed form in arb (it is trivial) and interpolate only the Galerkin part. For the Galerkin part, confirm that Bs is polynomial in r on the orbit elements, or interval-evaluate the basis.
- (c) Q equals max_e Q_e, and the Q_e are nearly flat on e24–e29 (0.089–0.102). So the 1.847× factor is uniform, not a single-element artefact. Good.
- G1 and G2 (field definition; |∇U|_op = |S| + |ω|/2 exact in 2-D): accepted.

**145 — ACCEPT (CERT) for its stated scope.** Reran m = 603 (identical). **−PΔ now CERT on m = 504…603** (it was 11 samples; min 0.7385, binder unchanged); the remaining m ≤ 503 is ~10 min on 2 cores. Lemmas 1, 1′, 2 and 3 were read and accepted.
Caveats:
- (i) Scope: this is T_B/doc80, which 143 demotes to fallback. On 143's T⊥, sin² = 1, so 145 matters only if the fallback is used.
- (ii) g = 94.5 is not CERT, because ‖T‖ = 69.8 is uncertified.
- (iii) The p_e of BASIS_SPEC are provisional; rerun if they change.
- (iv) The convective part of γ_Σ remains OPEN (certinv).

**Closed this round:** 142 Lemma F, Q_k half-plane, far region C-R at nodes 1/16/256; 143-I/S/L (proofs); S_W RIG; 144 G1/G2 and G3 for pol_k16 (log regenerated); 145 viscous sin² ≥ 0.7387 (D, all m), ≥ 0.7385 (P, m ≥ 504).
**Must-fix (priority):**
1. gs_sup on the production x̄ plus a spatial-convergence pair, and the ball question.
2. The arb base-flow term in gs_sup.
3. 143 Q recomputed with measured G on L80f elements, and the S_V PD certificate.
4. 142's Ω-interval and the pod table.

## 2026-09-29 — 147/148/patch (hostile referee, round v27)

**Reruns:** test_defect_dd 37/37 PASS. test_pcmf 5/5 PASS. test_dns 18/18 PASS. side_bundle sha256 ca24207d30449369 (matches the doc), and its gal/ copy is byte-identical to scripts/gal for the defect files. gal_patch_v27.tar.gz: b64 decodes identically, sha 3be20e9114ed4e2d, and all 4 files equal the tree. `gal_pcmf.py memory doc80,{270,28|603,25},L1` reproduces the 148 table (22.7/50.6 GB per k, 658/1317 GB total, 2.5e12/5.6e12 flops).

### 147 (defect side)
- **ssrc CLOSED:** accepted, as far as the tests reach.
- **QF split:** accept REDUCED. The honest statement stands: Y_T needs a certified continuum ‖F‖, which is missing. The rows bound QF only.
- **B12e OPEN:** confirmed. No certified number for the real orbit.
- **side_run.sh, sandbox dry run** (stage A with P29 missing, CPUs 0-1): pinning works, and stage A reports FAIL cleanly.
- **Defects found in side_run.sh:**
  - **S1 (cap violation).** The ≤15 GB side cap is not enforced. The watchdog trips on the pod-wide cgroup at 66 GB, so it allows the side tree about 36 GB above a 30 GB Galerkin run. Stage B runs with LIMIT=50 GB by design, and the runbook line 5 exempts it. That breaks the context rule. Fix: a per-tree RSS/PSS watchdog at 15 GB, plus BENCH_LIMIT ≤ 15.
  - **S2 (watchdog may not kill).** `kill -TERM -$$` assumes the script leads its own process group. Under `nohup bash side_run.sh &` from a non-interactive shell it does not, so the group kill fails silently. Fix: `exec setsid`, or kill by pgid read from `ps`.
  - **S3 (CPU collision).** The side tree is pinned to 96-127, but run_gal S3 defaults to S3_WORKERS=120 and is not pinned. If S3 overlaps the side stages, the two compete for 152 of 128 cores. The runbook's "check pinning" note does not cover this.
  - **S4 (false done stamps).** p29.done and bench.done are written even after FAIL or non-zero exit, so a resume skips a failed stage.
- **p29 outward rounding:** fup = nextafter(float(upper), +inf) is correct and outward. The print substitution is asserted unique.
  - **Minor:** the region tests `float(abs(z).lower()) >= ZA` use round-to-nearest of a lower bound, which can admit a point up to 1 ulp inside ZA. Use `arb(ZA) <= abs(z)` or round down.
- **Status:** 147 stays REDUCED/OPEN as it declares. The side bundle is **not** cleared to launch until S1–S3 are fixed.

### 148 (PCMF inner solver)
- The numbers are reproduced.
- **Inconsistency.** The memory and cost table assumes overlap 1 + m-coarse 4, but k=0 was never measured in that configuration (the table shows "–"). The only k=0 results are 124 iterations (overlap 1) and 77 (overlap 2 + coarse 8, which is a wider block with more memory). The "~40 inner" figure behind the 5 min per outer iteration therefore understates k=0 by 2–3×.
- **Unmeasured.** p=64 and k≥2 are untested. p-robustness is exactly where p² fill is the objection.
- The verdict (infeasible at M=603, marginal at M=270) is accepted. "Marginal" is if anything optimistic.
- **Status:** CLOSED (demo) / OPEN (production) is correct.

### Patch v27 / Z14 DNS pre-check
- **cp + mv install:** sound, since the rename gives a new inode and the live bash keeps the old one.
- **Defects found in the patch runbook:**
  - **P1 (not fail-closed).** RUNBOOK §7 ships a literal `<SUM>` placeholder, and a checksum mismatch only echoes. The next line runs regardless, so a corrupt patch would install. Fix: `|| exit 1`, and publish the sum (3be20e9114ed4e2d).
  - **P2 (live run imports the new code).** The running job's later stages import the new gal_dns.py. "No behaviour change" is asserted but was not diffed against the running version here.
- **dns_memory_gb "≈2× conservative":** calibrated only at 0.24 and 0.61 GB, where the 0.06 GB/worker constant dominates. At doc80,603 with 120 workers, the model is 16.3 GB unmargined, of which 7.2 GB is the worker constant and about 9 GB is LU + state. The 2× claim is an **extrapolation** and could flip to under-prediction when LU dominates.
  - `--verify` (the gal_core residual at doc80) is excluded from the model and is not checked at all.
- **Status:** patch acceptable to apply after P1 is fixed. The pre-check is a guard, not a bound.

## 2026-09-29 — gal_checks St/drag window
Verdict: ACCEPT WITH CAVEATS. Selftest OK (expected FAIL set only).
- Williamson 1989 fit St=0.2175-5.106/Re (49<Re<178, parallel shedding) gives 0.13895 at Re=65; his experimental scatter is ~1% and it is a 3D-experiment fit, not a 2D-numerics benchmark (recalled from memory, not re-verified). Post-hoc concern: window was moved after the result (0.138956) was seen; centre-on-fit is defensible only because it is independent of our data.
- Tolerance: window +-0.5% PLUS --st-tol 5e-4 (0.36%) gives effective +-0.87% (0.1377-0.1401). Double-counting; M=48 (0.14051) still fails, barely. Use one mechanism: keep st-tol, state it.
- Drag 1.34-1.40 plausible for 2D Re 60-70 (Cd ~1.35-1.4); M=160 1.3635 inside; M=48 1.391 also inside, so drag does not discriminate resolution.
- FF_ST default 0.1394-0.1397 (FreeFEM) excludes 0.13896: plausibly finite-outer-boundary blockage raising St, unverified here. Do NOT change default to the Williamson window; label it as domain-specific and add a domain-size note.
  - Amendments applied (main session): window ±1% = [0.1375,0.1403] with --st-tol 0 (single mechanism); drag labelled sanity-only; FF_ST default labelled domain-specific. CLOSED. Note: window chosen after seeing the result — it is a sanity check, not evidence.

## 2026-09-29 — side bundle v28 (sha dbe9ab2bfb23c7a5)
Blockers 147/148/patch: 15 GB cap now enforced (ulimit -v + PGID RSS watchdog), kill via setsid -PGID, no pinning (SIGSTOP on S3), stamps only on rc=0, p29 region test certified (arb, ZA compare) -- all CLOSED.
ulimit -v 24 GB: tested numpy+BLAS(16 thr)+flint under RLIMIT_AS 24 GB -- OK. Risk only if a stage needs >24 GB virtual.
p29 region test: outward/certified now (abs(zz) >= arb(ZA); azl = arb lower). OK.
NEW BLOCKER: gal_newton MemGuard reads cgroup memory.current - inactive_file (pod-wide, not own RSS), trips at 0.90*55 = 49.5 GB. Newton ~37 + side 15 = 52 > 49.5 -> side jobs could abort Newton. Set SIDE_GB=8 (BENCH_LIMIT=7, VMEM 16); 37+8=45 leaves ~4 GB slack.
NIT: SIDE_RUNBOOK.md is stale v27 (taskset SIDE_CPUS, LIMIT=50, WATCH_GB=66) and contradicts side_run.sh; rewrite before shipping.
Verdict: ACCEPT script with SIDE_GB=8 pinned as default; fix runbook.
  - Amendments applied (main): SIDE_GB 8, BENCH_LIMIT 7, SIDE_VMEM_GB 16; SIDE_RUNBOOK rewritten for v28. CLOSED.

## 2026-09-29 — p29 merge clipping + ZA
Read local cert/int_inv_arb.py run_OS. (1) rlo>=L (rlo>0, so no small-disc piece): rg=[rlo], `while rg[-1]<top` false, zip empty, area exactly 0; nothing else added. Inf chunk rlo=8>L adds only the tail from L (independent of rlo). OK. (2) [1,3] clipped to [1,L]; [0,1] covers to 1; [3,5.5],[5.5,8] zero; tail from L once. No gap/double count. (3) small-disc piece only if rlo==0, once. (4) no other term. Zero chunks print fup(0)=5e-324 < 1e-300 threshold: passes. NIT: log prints L to 2 decimals, so Lf is rounded; only a chunk starting inside [L_true, L_print) could skip the zero-check (harmless, area still 0). Conversely rlo slightly < true L is just clipped. Merge change ACCEPTED.
POD: confirm with grep -n "top = min(rhi, L)\|while rg\[-1\] < top\|if rlo == 0\|if rhi == float('inf')" cert/int_inv_arb.py and md5sum vs local; run_OS line numbers differing is fine only if these four hold.
ZA: wrapper is rigorous for any ZA (certified region test, DLMF 10.40.10 remainder, valid at |ph z|<=pi/2); larger ZA only shrinks the remainder, arb enclosures are rigorous whenever finite, and Kball asserts |v|<1e3. So ZA=50 chunk is legitimate (arb dead zone reported ~60+). NaN source NOT identified from code: BK/fup assert finiteness (would raise, not print NaN), so NaN likely came via float(up(rad)) in orig Kball/Kbox on a ball straddling ZA=20 (Hankel at center, arb real BK(1,xmin) at xmin<20) or arb acb bessel_k at 20<|z|<60 phase 0.47. Rerun ZA=20 with traceback to pin; not needed for acceptance.

## 2026-09-29 — DNS saturation criterion (item 36)
Verdict: ACCEPT with caveats. saturated(): nper+2 crossings -> nper+1 periods -> nper diffs, no off-by-one; units consistent (time); crossings() O(window) every 50 its, negligible. pytest tests/test_dns.py 18 passed; bash -n OK. Amp tol 1e-4 is a modest seed change (Newton converged from residual 0.19 before); risk low but verify S1/S2 Newton on first real run. sat_T_tol=1e-6 (~1.4e-5 abs on T=14.39) is marginal: linear-interp error is smooth so cancels in period differences, but any residual drift or lift noise near 1e-6 could stall it until t_end. Recommend SAT_T_TOL=1e-5 default fallback; T_ok is required only when >0, so SAT_T_TOL=0 disables. Note: amp_ok uses the first flag only after last[-1]>=1e-3.
  - Amendment applied: SAT_T_TOL default 1e-5. CLOSED.

## 2026-09-29 — 154/161

Hostile referee, reading-focused (about 15 min). Reran `bud_budget.py` and `bud_levers.py`: every number in 161 §0 reproduces (Y_core 2.06e-14, M 299/276/270, lever gains ×58.6/148/32.9/1339/10). I also hand-checked the 154 §3 I10 arithmetic (ε₀ ≤ 1.53e-2, ε₁ ≤ 2.46e-2) and the Ω ratios in §2.2 (1.0124, 1.025).

**154 — AMEND.**
- **I1 ("forces all-Hilbert").** The conclusion is probably right, but the stated reason is incomplete and contradicts 130.
  - 130 §6 says k ≠ 0 Reynolds stresses "decay exponentially downstream, so fine". 154 says W⁻² is not L¹. Both cannot stand. The hybrid (k = 0 in X₀, k ≥ 1 in W-sup) is not refuted by the Reynolds-stress argument alone.
  - The real obstruction is the reverse coupling. ũ ∈ L² ∩ L^∞ has no W-decay (130 §6, first bullet). So the data ũ⊗v_k and aE⊗v_k land in W-sup data only if a weight is available, and none is shown. 154 never checks this. It must do so, or downgrade "FORCED" to "DECISION, hybrid unrefuted". Coupling bounded across norms is not excluded, only unchecked.
  - The list of "void" constants (83, 102, 122, 132, 142) is void only if the hybrid fails.
- **r ≈ 29.** Consistent with 138 (ρ_a = 28.9, ρ_b = 34.7) and with 130's R₁ = 30 (2.13). But 154 §1.1 also writes R₁ = ρ₀ = 20, and the two values need reconciling. The exterior coefficients are active only from 28.9, while the parametrix χ₂ starts at 20. The smooth χ_w gives an effective R₁ of about 32, so the 2.13 value is roughly right. State it.
- **2-D border.** CORRECT. 137-F(i) is an exact identity M(a_φ, 0) = (−λ₂Ea, 0). Adding an unknown σ along Ea plus the row ℓ₂ᵀ does bound the inverse, but σ = 0 is not automatic, unlike the phase case. Recovering σ = 0 brings the 1/λ₂ back. Deflation only.
- **Ω.** The new pod root at M = 160, Ω = 0.4365432 (St 0.138956), sits at the low end. The trend is monotone in M and not converged. Recentre to about [0.4355, 0.4375] (or keep Ω_lo = 0.436) and re-derive the anchor count, which drops to about 2. Keep the wide interval until the M ≥ 350 root exists.
- **I4 vs 161.** 161 needs M = 257–299, but the exact DtN needs M ≥ 350. The docs must agree.
- **I8 (108 Thm 1)** must be re-proved for the DtN edge: agreed.

**161 — AMEND.**
- **Formula.** Correct as a re-derivation. It is 105's condition in AF form, (1−Z)² > 2Z₂Y_A with Z₂ = L‖A‖. Then Σ(G_bY_b)² ≤ T² and G_bY_b = w_bT give 161's Y_b^max, which reproduces 2.06e-14. It does not literally follow from 105's Y₀ = ‖F‖ (Z₂ = L‖A‖²).
- **Missing factor.** It needs ‖A₃‖ ≤ ‖A‖(1+‖E‖), i.e. Z₂ ×(1+‖E‖)² for A₂, which is unbooked (105 §5.3).
- **Z = 0.5 is assumed.** Z is not derived from σ₃.
- **Norm.** ℓ²-across-bands conflicts with 154 §1.8, which keeps the ℓ¹(1+|k|) time norm below K_E. With ℓ¹ the shares are linear, not squared.
- **Void inputs.** It was run without 154 (X = ζ-L², Y = L², Dirichlet-edge ‖C_k‖, L = S_∞ = 5.56 discrete). Under 154's H⁻¹ core norm, L, ‖C‖ and the 0.0173 conversion are all void. C_core = 1.72e4 is a placeholder.
- **K = 19–22.** This is below 141's 28 and 154's 25–28. It rests on the low gain of the k > K bands, which is unsupported for the exterior.
- **Lever.** σ₃(k = 1) is confirmed as a lever only within this model.

## 2026-09-29 — ozaki rescale
Verdict: CONDITIONAL. test_defect_dd 37/37 pass.
OK: ldexp scaling exact where it matters (entries that underflow are <2^-1074 < 2^-420 and are flushed, counted in the flush bound); flush bound per component 4n*2^-420*2^(ex_i+ey_j) valid (dropped <= t(1+2^-53), other operand <=1); unscale bound 2^-1073 valid; emin check still guards slice exactness (computed post-flush).
GAP: the flush error is relative to rowmax_i(X)*rowmax_j(Y), not to T_R = sum|x||y| propagated abs-sum. If maxima sit at different k, T_R << rowmax product, so T_R*1e-110 is NOT a proof-level cover. stats.flush_abs is computed but never added to the bound. Also the 2^-1070 term is not scaled by 2^(ex+ey) propagation through later linear ops.
FIX: add oz.flush_abs (times downstream linear gain/ chain count) to `up`, or bound flush via rowmax scale. Until then cert is conservative-heuristic, not rigorous.

## 2026-09-29 — ozaki exact split
**VERDICT: ACCEPT with one AMEND.** tests/test_defect_dd.py: 37/37 passed.
1. Exact. big/small are complementary masks per component, so X=Xb+Xs, Y=Yb+Ys, and Xb Yb^T + Xs Y^T + Xb Ys^T = X Y^T identically. The pieces partition the product terms, so sum|piece| <= sum|x||y|.
2. Terminates. Each tiny part has rowmax <= 2^-420 rowmax(parent), and the depth cap (5) raises rather than dropping mass, so it is fail-safe. Both operands can shrink, so the range 2^2098 may need up to ~10 interleaved levels; a spurious raise is possible but never unsound. The docstring "depth <= 4" is inaccurate.
3. Sound. nterms is a global max plus one increment per recursive add, and the increment lands after the inner rec(), so it is never lost. Piece errors are relative to their own abs values, which sum to <= the total, so coef_u2 is valid (overcounting is conservative).
4. AMEND. The 2^-1070*nterms term is absolute on the ozaki OUTPUT. contract/pair outputs are multiplied afterwards by m, m^2, nu, ri, W and by the test fields Ar/At (r^|m|-type growth), so the absolute error is amplified. Book 2^-1070*nterms*G, with G an explicit bound on those downstream factors. Numerically G << 2^500, so the effect is negligible, but the current statement is not proven as written. Also note that sub-2^-1022 results are recorded only in unscale_abs, which is not used in the bound; the always-added term does the covering.
  - Amendments applied: absolute term 2^-570·nterms (G≤2^500); depth cap 12. CLOSED.

## 2026-09-29 — 154 v29 edits (item 40)
AMEND, 8 fixes, all applied:
- anchor count is 2 on I_Ω and 7 on the wide interval (lines 61, 178, 181);
- leftover "FORCED" changed to DECISION (lines 21, 277);
- I1 "void" clause reworded;
- open question 1 rewritten around the reverse coupling;
- Stein–Weiss condition added on the cross term (I7 row, status row);
- dℓ coefficient 1.06 vs ring 0.043 explained;
- v28 profile text struck through as a record block;
- R₁^eff ≈ 30–32 in line 101.
ACCEPT: Ω recentre, R₁ reconciliation, I4, I8. Backup: 154_ARCH_SPEC.md.bak_v28.

## 2026-09-29 — 171 (c_A under the DtN edge, item 10)
Maths ACCEPT. AMENDs applied:
- the m = 1 rate is O(L⁻²);
- analytic proofs added for m = 1, 2;
- results scoped to the H-DtN/Ω_e frame;
- (E′)-D₂ c_A left OPEN;
- the Oseen-class claim marked as a conjecture;
- 170's (E′) route suspended for |k| ≥ K_E.

## 2026-09-29 — dd_tables FLUSH 2^-500 → 2^-448 (fixes side stage C RangeError on S2, M=160)
ACCEPT. The bound stays rigorous: the flush error is booked as abs in T_flush, and caches are keyed on FLUSH.
The referee's hardening note on conv_fft_dd's `p = fa*fb` is already covered: fa and fb are CD, so CD.__mul__ runs _chk.
Tests 37/37. Side bundle rebuilt, sha256 prefix 90f0c6d8ad19890b.

## 2026-09-29 — 172 (items 9 + 18)
- Edge split: ACCEPT.
- Full-D(A) Dirichlet c_A = 5.693: ACCEPT.
- Π_S table: ACCEPT.
- AMENDs, all applied: κ₁ labelled IND; ε₁ recomputed to 1.0e-2 at R_e = 1000; left-inverse wording; item 9 downgraded to DECIDED (the Π_c recheck is open); c_A 5.69 marked as a directive.

## 2026-09-29 — 173 (item 9 recheck)
- Item 9: CLOSED (IND). The edge split changes a_k by ≤ 1.8 %, so item 11 is not needed.
- NEW GAP confirmed: y must cover |k| ≥ 120. There, 119-U gives 9.7–48.9, against the 1.03 floor 138 used.
- AMENDs applied: IND labels; stated conventions; script/log fixed; the ψ-piece caveat.

## 2026-09-29 — 174 (route a, ring decay)
- Lemma 174-A ACCEPT: A = 2.34 at [37, 50], 1.08 at [37, 90], recomputed independently.
- AMEND:
  - Lemma V's advective decay was wrong (phase, not amplitude); corrected to diffusion of the phase along the wake.
  - Lemma V′ (transport of the potential field) added.
  - The headline y includes Π_S: y ≈ 3.5, loss ≈ 0.14.
  - The 1.03 floor is IND only.
  - Scope limited to Dirichlet-edged harmonics.
  All applied.

## 2026-09-29 — 175 (Lemmas V, V′; high-k assembly), two rounds
- Round 1 REJECTed V_k (the ψ_harm gap) and flagged the missing outer q_N.
- v2 introduced the exact identity λu = ∇Φ + E.
- Round 2 AMENDed that identity (q_N non-harmonic; moved q_N^out to E), REJECTed the 3‖E‖ model (now a plateau weight to R_F = 90 plus a far term), required Gaffney √2 and nested absorption, and asked for the logged route (c) table.
- All applied in v3. Outcome: route (a) fails at k ≲ 150. With route (c), k₁ = 200 / 300 / 10³ gives y = 11.4 / 7.5 / 4.5 and R3 loss 0.022 / 0.043 / 0.093 (vs the 0.42 assumed in 138).

## 2026-09-29 — 176 (divergence-form transport)
- (1) ACCEPT.
- (2) AMEND: sum over m via Γ-projection; pointwise Hessian; m-tail.
- (4) REJECT the sharp core/outer split, which is replaced by a smooth cut inside the divergence with the G∇χ term charged.
- All applied in v2; not re-refereed. Provisional result: y = 4.3 (k₁ = 300), loss 0.097; y = 2.9 (k₁ = 10³), loss 0.164.

## 2026-09-29 — 177 (items 9, 10, 11)
- A1 REJECTED as proved. A₃ is not banded (E², coupled C_core), and ζ enters first-order (ρ_R·y at k ≥ 120).
- Items 9 and 11 DOWNGRADED to REDUCED.
- Item 10 CLOSED after amend (all E uses take 5.693).
- A5 sharpened: 161's σ₃ plug-ins rest on the floor y = 1.03, so 161's budgets are not upper bounds.

## 2026-09-29 — 178 (low-k y at R₂ = 100)
- Gap CONFIRMED: 138/161 had no upper bound on y at R₂ = 100; the proxy Schur upper bounds are 40–150 at k ≤ 2.
- AMENDs applied: history; logs; the ζ majorant wording; options E and F added; VOID changed to UNSUPPORTED.
- Recommendation: (A) a direct measurement with the real mean-flow core.

## 2026-09-29 — 179 (direct y measurement)
- Method ACCEPT: the curl identity and adjoint are verified.
- AMEND: the solenoidal-vs-full norm (ζ words, the X₀ border); L² vs H⁻¹ data biases y low; the grid claims; k = 1 is a lower value only.
- Items 9 and 11 stay OPEN (the ζ(k ≥ 120) majorant is 0.69 > 0.5 with the proxy x).
- The new gap is sized at ≥ ×28 on Y_core.

## 2026-09-29 — 180 (items 27, 28)
- 27a ACCEPT/AMEND.
- C3 "fails" REJECTED: q < 1 is only sufficient, and k = 289/Lt 8 gives 0.905 (a ×10 loss). Now OPEN.
- 28: ρ̂(L80f) = 0.879 at ratio 1; the L80f threshold ratio is ≈ 1.14; the measured ratios 1.00–1.18 are unconverged and taken at mismatched k. Now MARGINAL.
- All amendments applied.

## 2026-09-29 — 181 (ρ̂ on L80f, follow-up)
- The K-scan is REJECTED: a13b_rho_v3 had frozen K = 290, so only the K = 290 row is valid (ρ̂ ≈ 0.81–0.96, marginal).
- The tail ratio is not converged in Lt or Mq.
- Whether 154 keeps the joint T⊕Ê block is OPEN.
- All amendments applied.

## v30 — doc 182 (items 4–8)
- Q-quotient implementation + adjoint: ACCEPT (code read). Stream-function partition exact: ACCEPT; normalisation ψ(1)=0 required: AMEND.
- c_χ ≈ 1.95: REJECT (m=0 worst: 2.40 R_D=100, 3.06 R_D=400, ≈4.3 whole plane). Majorant 9/11 still ≈2e-4 (conditional). y₁ under partition 35–62.
- Item 5 PARTIAL, item 7 measured IND: ACCEPT.
## v30b — stream-partition adoption (105 amendment, 154 §1.1, 182 §7)
- SP implementation/adjoint ACCEPT. 105 body updated to Π_i. New OPEN lemma: X on non-decaying m=0 data. Kernel claim only mod single-valued gradients.
- 9/11: conditional (rigorous k=16 bounds, monotone k≥120, R_D truncation). x(k=2,3) grid-sensitive (N96 vs N192) — open.
## v31 — doc 183 (c_χ, X on Π₂, δΩ, items 4/6/7 final)
- §1 c_χ ≤ 5.8239 ACCEPT (recomputed). §2 AMEND: Φ(·) nonlinear; admissibility via inf-decomposition. §3 δΩ adjoint + /‖b‖ ACCEPT, value 0.125 FLOAT (N96 check pending). §4 AMEND scope (tested borders only). §5 ACCEPT (IND). §6 AMEND: closed for k≥16 only; k=0,2,3 → I2/29.
## v32 — doc 184 (gluing spectrum, budget) — two referee rounds
- 184-1: loop2 model/adjoint ACCEPT; ρ(E)≳1 claim REJECTED (ρ(E₀)≈0.32; ρ(E₁,bordered)≈0.998 = missing ζ column); k=0 diagnosis REJECTED; FILT = discarded modes; TB 'stale' → 'not established'.
- 184-2: ZETA column formula + adjoint ACCEPT (ρ(E₁)≈0.25 with ζ). σ₇ use AMEND (116-1 for odd m; σ_core ≤ 24). Residual-gap wording AMEND. BM sign vs 105 §4 unchecked.
## v33 — doc 185 (residual measure, I2 H⁻¹ data)
- strongres3.py ACCEPT (matches Core.momentum; weak pairing correct; nested-hat lower bound, NS=500 check 0.1124/0.2708/6.98e-8). Fixes: √(2π) factor, r^a weight, m=0 harmonic, r=100 closure not included (check r≤50 tail).
- 140/161 Y blind to truncation: true by construction (AMEND wording). 'K≈20 dissolved' REJECTED → untested at budget level. I2: grid non-convergence first (AMEND). Certified value = lower bound only.
## v34 — doc 186 (residual bracket, I2 box)
- Upper-bound LS math ACCEPT; Gap A (m=0 harmonic e_θ/r between lower/upper), Gap B (no extension beyond RMAX) → 'certifiable in principle; not certified'. Factor fix ACCEPT. RMAX=50 '90%' claim WITHDRAWN (nonlocal projection). I2: box argument AMEND — +4/log r growth may be genuine Stokes-paradox divergence, i.e. evidence AGAINST X̂₀ bounded in this norm pair.
## v35 — doc 187 (I2 hybrid design)
- Code ACCEPT. §1 saturation REJECTED as evidence (trivial for any α>0). §2 cost REJECTED (≈1e4–1e5, not 85; drag flux ⇒ physical k=0 data likely NOT in r¹ class without an explicit drag/flux border). Lemma list AMEND (+H8 X^{(0)}/C¹, H9 drag mode, H10 α, H11 certificate). Status 're-posed, not closed' ACCEPT.
## v36 — doc 188 (I2: H9/H10/H4/H6)
- H9 REJECTED as closed: ψ(1)=0 leaves m=0 constant and m=±1 r^{-1} tails ⇒ 3-mode border needed for any α; quadrupole count 2 (trace has no tail). H10 AMEND. H4 exact weighted-Riesz constant 1.6963 ACCEPT (structural). H6 ACCEPT (adjoint 6e-12), comparison to unweighted WITHDRAWN. H1 blocks R₀=200 (mean flow ≤100) → EXT-XBAR first.
## v37 — doc 189 (EXT-XBAR code path, I2 reduction)
- GAL_R code ACCEPT; defect_dd hard-coded 100 in the m=±1 source FIXED (T["R"]), tests 37/37. Weights not cosmetic (×14–200 on quadratic terms; trace/cutoff terms). H9 parity ACCEPT but sinθ/r is the doublet, not the flux mode → H9 OPEN (1-mode doublet border). M=160 fine for H1 linearisation; production at R=200 needs M≈380.
## v38 — doc 190 (H9 doublet border)
- Green's function, c(f), constant 0.50463 ACCEPT; IBP boundary-term reasons AMEND; decay needs G=o(r^-1), ∇G=o(r^-2). |m|≥2 correction constants ACCEPT (√6 conservative; distributional reading AMEND). 'CLOSED' REJECTED → REDUCED (m=1 1-D bound, citation, X̂₀f_b open). Wall: lab-frame flux required (ũ₀ = −e₁ on wall).
## v39 — doc 191
- m=1 Hardy bound ACCEPT (constants 1 + 0.8 = 1.8); combined tail-free map √(4.48²+1.8²)=4.83 on G̃ (carry border factor). §2 'α=0 inside removes losses' REJECTED: losses moved (log growth inherited through the R₀ edge, Poincaré constants); weighted route stays live; measure inner-inverse R₀-dependence on the R=200 orbit.
## v41 — doc 192 (tier-2 close-out)
- §1 AMEND (inequalities fixed; uniform m=7 is a choice; S7 border-commutation unverified). §2 ACCEPT w/ amend (assumptions + OM1 convention). §3 ACCEPT. §4 AMEND: not closed; k=120 grid ‖E‖ 0.008/0.013/0.014 converging but Stokes layer unresolved; 119-F lower bound applies to field partition only. §5 REJECTED: v∉L² at k=0 (Oseen wake), near-field sup open.
## v42 — doc 193
- S7 kernel invariance ACCEPT (+ E maps Y→Y, no ∇θ, to state). Stein–Weiss: Oseenlet formula verified, sup ≤ A=2.4927 reproduced (IND); downgraded to IND+deferred (grid sup, kernel u vs ∇u, group-A tail, √log R₀ norm match). High-k resolution merged into 9/11 ACCEPT. k=0 σ PENDING ACCEPT.
## v43 — doc 194 (high-k decay lemma)
- Steps 1–3 structure ACCEPT/AMEND (wall term, f∈H¹). Step 4 REJECTED: c_eq=∞ in the solenoidal dual norm (harmonic kernel) ⇒ no decay proved; ζ≤9e-3 claim rejected; exterior version hits Stokes paradox. Gaps G1′,G2 (norm change),G4,G5,G6 added. Status: decay rate UNPROVEN.
## v45 — doc 195
- Literature: no 2-D exterior large-data decay theorem (ACCEPT, wording of 2312.10878 Thm 1.5 fixed). Lemma 195-I (integrability ⇒ boundary terms vanish on a common sequence) ACCEPT; ∇ bound part of H4′ → reduced, not closed. Trace/extension Ladyzhenskaya ACCEPT, tightened to 2.828 + 7.348/R₀. Group-A summary AMEND: Theorem A conditional; Biot–Savart 0.80 conditional; Γ₁-dependent b0_A/Z2_00 flagged.
## v46 — doc 196 (H4′)
- Product/decay estimates AMEND: wall extension of ∇v missing (Gap 1), ū⊗v terms missing (Gap 2) → REDUCED. Price estimate ×≈6–12 order-of-magnitude (×2 uncertain); R=200 pins k=2 not k=1. Honest blocker table ACCEPT.
## v47 — doc 197 (H4′ gaps, A-i)
- Gap 1 (wall reflection) CLOSED, C_L ≤ 3.89. Gap 2 AMEND: need sup r^{1/2}|∇u₁| (ω₁ not a proxy), r ≤ 100 only → OPEN. A-i REJECTED as closed: margin must pay similarity cost p (m≈0.21 for φ, M-factor≈4.8; p=½: 0.71/1.44); Re=50 constants (f₀, C_τ, C_mv, η_b, skew weight) must be redone at Re=65; BS loop to redo → A-i OPEN (structure accepted).

## 198 (A-i)@Re65 with p, BS loop, sup r^½|∇u₁|
ν = 2/65 confirmed. f0/φ0/C_τ/C_mv at Re65 = 1.931/2.007/2.04/10.0 (drift 0.94 carried over). Margin with p = 1: m = 0.163, M-factor 6.13 at
η_b = 5.48. η_b = 6.5 REJECTED because it worsens b0 ~3×. (A-i): margin positive, constants open. BS loop 0.734 (conditional on LkJ).
sup r^½|∇u₁| ≈ 0.66 IND, r ≤ 100; far wake unconverged.

## 199–204 (two referees)
199 ACCEPTED (C_mv 8.465; loop ≤0.71; η_b REDUCED). 200: uncapped W ACCEPTED; E_int 7.9e-4 REJECTED for b0 (trace part), 0.176 ACCEPTED_WITH_NOTES; A-ii OPEN; A-iv REDUCED; A-v CLOSED IND. 201: Hardy CLOSED; C_Y 11.1 IND; SW REDUCED; H9 trick ACCEPTED_WITH_NOTES. 202 ACCEPTED (1.69950 arb). 203 ACCEPTED_WITH_NOTES (lemma REDUCED; 9/11 OPEN). 204 ACCEPTED_WITH_NOTES (gap 3.7–8.7 orders; tail gain 66 vs 135 depends on Y norm; row claim overstated).

## 205–210 (two referees)
205: Grönwall lever ACCEPTED_WITH_NOTES; ε_ell ACCEPTED_WITH_NOTES; δ_p row REJECTED (wrong D_p); uncapped-W spec ACCEPTED. 206: loop 0.6943 ACCEPTED (conditional on inputs); slice lemma ACCEPTED (analytic). 207: C_free IND; E_int binding ACCEPTED; Fix(S) ACCEPTED; cancellation scope k=0/even only. 208: Ladyzhenskaya 198.1 CLOSED; m=1 CLOSED; Y L² ⇒ 66 CLOSED; C_Y REDUCED. 209: G3 PROVED; constants CERTIFIED (pol_k16); Lemma P large m downgraded REDUCED. 210: identity PROVED; band [120,~156] OPEN under certified g_f 8.26; free-flux gauge correct; pod210.sh shift bug.

## 212–215
212: D_p ACCEPTED; δ_p OPEN; C_τ chain REDUCED; ε_ell REDUCED; C_T̃/Z2 2.66e3 ACCEPTED (overturns 205). 213: k=1 E_int conditional; C_free 0.0327 IND; m₂ parity slip ACCEPTED; C_u^W 61 IND; assembly edits ACCEPTED_WITH_NOTES; w_c ACCEPTED. 214: Lemma P + constants CLOSED; exterior REDUCED; 105 diff ACCEPTED. 215: CLOSED.

## overnight 211, 216–224 (3 referees)
211 ACCEPTED (band [120,156] CLOSED IND; beats 216). 216 lemmas ACCEPTED; Lemma M gap for N_U. 217 ACCEPTED. 218 REDUCED (×4.7 PLAUSIBLE). 219 ACCEPTED (trace lemma). 220 C_free CLOSED arb. 221 c_r ACCEPTED, BINDING; BX conditional; β/exponent flag (β=10 vs 13 to reconcile). 222 ACCEPTED (thresholds IND; Π₂ leakage OPEN). 223 CLOSED (gradient cert). 224 selftest reproduced with omissions; pod-command bug fixed; k=1 BINDING stands.

## 225–232
225 Lemma PROVED; band R200 3-zone OPEN to K≈143. 226 CLOSED at grid pts (x·y ≈1.43 in 225 framework). 227 numbers ACCEPTED; headline REJECTED — Neumann step fails/marginal at all t (normalisation settled). 228 ACCEPTED_WITH_NOTES (ln B < 57.76). 229 math ACCEPTED; cuw_pod.py 4 fixes before run. 230 REDUCED; c1 depends on 0F convention (1.342 vs 5.52). 231 REDUCED; add leakage. 232 Lemmas CONFIRMED for production centre only; relabel q1; pod cmd needs [100,200].

## 234–243
234 finding ACCEPTED, REDUCED (IB fix doubtful; signed remainder needed). 235 REDUCED (use (C); completion needed). 236 CLOSED (relative to inputs). 237 REDUCED; drift error CONFIRMED in 205/212/228. 238 Lemma PROVED; C¹-cut finding CONFIRMED ⇒ mid-k chain OPEN until C² cut or Y_c pairing. 239 CLOSED (conditional on CUT=3 inputs + cut caveat). 240 c₁ CLOSED; 105 edit incomplete (z_K). 241 REDUCED; K* = 3.11e6 applies. 242 linear REDUCED; M′ downgraded; Θ OPEN (b₁ guess). 243 a₀^W CLOSED formula; e_α/G REDUCED; σ=0 headline unjustified.

## 244–252
244 Lemma PROVED, m=0 CLOSED; band B REDUCED (thin), D OPEN ≤142. 245 CLOSED m≥1 + lifting; m=0 superseded. 246 REDUCED; t at R₀ unmeasured. 247 ACCEPTED (Z2 ≈1780). 248 Z1=0 downgraded REDUCED; C_mv defect confirmed. 249 c_z CLOSED; 105 markup fix. 250 M″ CLOSED as lemma; negative-finding reason corrected. 251 bookkeeping answered (Reynolds stress in group-A data; N0 ~ A₁²). 252 window ACCEPTED; D point-value flag CONFIRMED (blocking).

## 253–262
253 ACCEPTED (loop R=7 rescue 0.941 after T/Zn fix; R=7 consumers OPEN). 254 REDUCED. 255 δ_skew-only verified; loop scaling REFUTED (direct 1.150); Z1_Mr likely fatal (OPEN). 256 E0_D CLOSED, DL ACCEPTED, c0 needs a line. 257 C_g/G_V REDUCED; u_*=0.80 right. 258 CLOSED; combined band B 1.544 / D OPEN ≤137. 259 CLOSED (ext m≥1 now binds). 260 constants CLOSED; flux slot r≥50 OPEN blocking. 261 dipole CLOSED; a_U needs N0 ≲ 0.018. 262 edits verified.

## 263–265
263/264: Neumann route for core Z1 FATAL at R0=200 (IND); (b) R0≈400 reproduced; (c) rejected. 265: Grönwall fold ACCEPTED in structure (REDUCED); conditions: rigorous c_d ≲ 1.8, POD f_r rows, sup|ηb| row, honest frozen-a loop rerun, Z-reassembly.

## 266–268
266 c_d 1.451 CLOSED; X convention PLAUSIBLE. 267 frozen fail confirmed; grid sup slightly low. 268 Schur-rate correction CONFIRMED; table reproduced (0.681/0.356/0.170 finer grid). Verdict: min safe R0 300, robust 400; R0=200 needs real rows ≤ 0.45× stand-ins.

## 269–271
269 L3 PROVED (conditional). 270 CONFIRMED; label "float/monotone"; QT REDUCED; R0=300 robust, R0=200 OPEN. 271 REDUCED: G2/U/P CLOSED; model-operator scope; c_N 7.47 row missing; U′ pod enclosure required.

## 272–278
272 ACCEPTED (R0=200 ε_ell fails with planning quad row; φ→k factor IND). 273 CLOSED items C_g/G_V/c0/H1 (new: convexity of d). 274 REDUCED; Lemma NL OPEN; U′ skeleton calibration blocking. 275 ACCEPTED (script scale-factor bug). 276 REDUCED (276.2(b)). 277 ACCEPTED (w̃ transfer; exponent −1/18). 278 CLOSED.

## 281–287 (v62)
- 281 ACCEPTED: d = r − x is convex, so 273 R1 is PROVED.
- 282 ACCEPTED_WITH_NOTES: κ ≤ 1.2666 and Lemma M are proved. The flux flag is real: d₂'s ‖k′‖ ≤ s1g‖Lk‖ applies the gap bound to the non-flux-free k, so it is OPEN (repair via ‖k′‖ ≤ ‖φ′‖ + ε‖(T₀φ)′‖). Loop 0.302 is REDUCED.
- 283 ACCEPTED_WITH_NOTES: the refutations of R4 and of Lemma NL (ball form) are confirmed. NL′ is correct. N1 is confirmed: 271 C_{j,l} uses |λ_l| for ∂ₓ on unknowns. U′/U′-NK are CLOSED abstractly. c_nl, N1 and C_reg are OPEN, and Route 1 is the next item.
- 284 ACCEPTED_WITH_NOTES: the double /(x√ν) is confirmed in the code (bs() l.56 vs l.84); selftest PASS. c_J,eff exceeds 0.15, so 274's A₁* rows are unconfirmed. IND.
- 285 ACCEPTED_WITH_NOTES: θ_𝒪 = νλ_𝒪M₀ is a valid definition. REG-𝒪 still needs an upper bound on M. Proviso P is to be carried explicitly in z_ce.
- 286 ACCEPTED_WITH_NOTES: Lemma 286.1 is correct. The (∇U)ᵀ term is the one paired, the boundary term vanishes by div u = 0 and u·n = 0, and N_g drops out. bound286 rerun reproduces 1.3243 / 0.8170 / 0.4702. D is REDUCED.
- 287 ACCEPTED (bookkeeping).

## 288–295 (v63)
- 288 ACCEPTED: Lemma F is correct. It is superseded by 293 for (G1)–(G3).
- 289 ACCEPTED_WITH_NOTES: Lemma C and N1′ are accepted as structure. n′₁ = 6.2 is lossy: the a_nd·G_W(=1/γ₁) term charges the gaugeable deficit phase and the 1/x term. The gauged estimate is ≈1.3, which is still not < 1. The non-causal core is a real structural blocker. K_c ≈ 10 is IND.
- 290 ACCEPTED: (A)/(B) are PROVED arb. The flux-class counterexample is correct (divergence-form data only reach H¹), so REG-𝒪 as posed is FALSE. Check whether an H¹ slot suffices before adopting the ‖∇·G‖ repair. Z₂ ×39.4 is an upper bound. BLOCKED pending the repair.
- 291 ACCEPTED_WITH_NOTES: the a_U figure is 0.0633 (292) and b0_A is 19.37 (293), so a rerun is owed.
- 292 ACCEPTED_WITH_NOTES: the glue decision is CLOSED. a_U ≤ 0.0633 is NOT PROVED. ε_ell is REDUCED (t* ≈ 25).
- 293 ACCEPTED_WITH_NOTES: L is w-symmetric iff w′ = (η/2)w, i.e. w = e^{η²/4}. The cross term vanishes on the Gaussian part unconditionally, since ⟨v, G′⟩_w = −½f(v) and f(Lu) = 0. Only the r8c outer-tail (|η| > 7) correction is owed. Loop 0.3216.
- 294 ACCEPTED_WITH_NOTES: O7/O8 are stale. 117-T gives XY ≡ 0, so they should read OPEN (117-R reflection), not FAILS. The A₃ σ₃² price is known from 116 (k = 1 σ₃² 3.1e3). New: arb e ≤ 0.2071 against 291's 0.640. The structural blockers are the street q′ and σ₃/YX.
- 295 ACCEPTED: the lever was already spent in 249. K* is reproduced.
- Pod: the jcheck Jacobian is consistent at (23,14,48,2), R = 300, to ≤ 1e-9. The stall persists at η = 1e-3. The leading hypothesis is angular under-resolution (M = 48 vs R100's M = 160). Quota is 15.3 cores.
- v64 296 ACCEPTED_WITH_NOTES (B1 mis-sized, B5 reroute fails → REQUIRED, B2 conditional on U′); 297 ACCEPTED_WITH_NOTES (item 3 REDUCED, k=0 loc tightened 76.51→5.771 M₀ via rego_k0_ref.py, Ω-class OPEN; item 4 ε=0.0196 confirmed, Q′ flag real/OPEN; item 6 OPEN, window-only sup not valid w/o hybrid fold).
- v65 298 ACCEPTED_WITH_NOTES: Lemma 298-1 is correct, and omega_h1.py reproduces μ_Ω 171.43 and 5.275 M₀ (rigorous B&B and tail). Route (b) failing is confirmed. The claim "μ non-increasing in k" is unproved (unused; reword). 105 is still stale at l.192 (H¹(𝒪)) and l.210 (z_ce "Ω-class OPEN"). The L-entry, the Y₀^e recertification and Theorem N uniqueness are owed.
- v65 300 ACCEPTED_WITH_NOTES (CONDITIONAL): the weighted Agmon inequality is correct (w nondecreasing, H¹_w ⊂ H¹ gives decay, oddness gives the factor ½), and agmon300 is reproduced. n₀ and n₁ are b0A outputs of the level-2 chain that 299 refutes, so the numbers are conditional on 301 (n₁ is Q-type; margin ×4800). C_mv entered only through K₀, but 255 row (a)'s F₀ʳC_∂τ in Z1_Mr is still unaccounted for. "All Z1 budget free" is PLAUSIBLE.
- v66 305 ACCEPTED_WITH_NOTES: summary305 reproduced byte for byte. r = 0.576 at K_c 8 EXCLUDES Z₁^{proj} (≈5) and Z₁^{∞} (≈1.1), so it is not a closure; §0 "CLOSES" must be qualified. The amplitudes are provisional and everything is IND. The NK gap (Y_w ≲ 4e-6) and the loop 1.9–13.6 FAIL stand. Theorem 305 is accepted as a template.
- v66 307 ACCEPTED_WITH_NOTES: ag307 N21 arb reproduced, symchk exact, check307 reproduced. A3K ≤ 2.98477 and κ ≤ 1.19172 are CERTIFIED conditional on the r8c-C2 H→w template (not re-derived). The η > 60 TINY is asserted, not enclosed; that is a one-line arb fix and is owed. Stale κ label in check307.log; misleading float K1 line in chkform. Item 4 OPEN.
- v66 309 ACCEPTED_WITH_NOTES: all cheap reruns match. Lemma 309-1 and c₁ 1.41260 accepted. Production symbol row-B k=0 defect is confirmed NOT small, so certify with exact M ≥ 603. The θ_Ê ≤ 0.0334 grid is IND, and the quoted Q_∞ (0.027789) exceeds all computed Q, so the closed-form limit or the monotonicity claim is wrong. N_A is coarse IND. The provenance flag (ladder300 0F, no meta bc_m0) is OWED.
- v66 310 (gal_dns resume) ACCEPTED_WITH_NOTES: functionally tested on a small case. Caveat: when t_resume ≥ t_min, saturation re-fires immediately and T uses pre-resume crossings (about 1 period of extension), so the "re-measured after resume" comment is false. orbit300 is safe while t_min > the previous stop. Meta still lacks bc_m0.
- v67 311 ACCEPTED_WITH_NOTES: sweep260 DTN row reproduced (K* 1.5175e6/2.3658e6). Downstream K* docs not rescaled; m=0 free-edge constants (211/239/244) are owed; 249 m=0 c_z is unverified under DTN.
- v67 312 ACCEPTED_WITH_NOTES: summary reproduced. The fold is genuine for the MODEL: Ĝ goes 8 → 1e3–6e3 at λ*, and the fold persists with k=0 off (A₁* 0.29). B̂ does not enter the solve, and the s=0 log affects Y/Z₁ rather than the fold. The cause is most likely the quadratic e_kl / n_η=1 model. Owed: the fold location at n=96 and with the inner source.
- v67 313 ACCEPTED: ref 1.7–3.1e-12, tests ALL PASS, jcheck 1.5e-15. Re-polish under GAL_DTN_K0=arb required. r_trunc,0 near the band edge is the live orbit term.
- v67 314 ACCEPTED_WITH_NOTES: arb parts accepted. The FAIL rests on R=100 stand-ins with 7× tail guesses, so read it as planning-grade only. The 0.257× requirement is borderline-plausible at x≥300 (x^{-1/2}..x^{-1} scaling gives 0.58..0.33). The finding that M≳610 / exterior rows are required stands.
- v67 315 ACCEPTED: the 308 vorticity/velocity mixup is confirmed. The verdict reproduces κ(1)=0.33597, T=0.08149 (FAIL vs 0.0633), and C_S(1)=0.1323.
- v74 321 ACCEPTED_WITH_NOTES: the mechanism matches 322/323. Only the leading Watson amplitude is arb. R_SI is heuristic. The matching constants 𝒜_k/𝔅_k are unused downstream.
- v74 322 ACCEPTED_WITH_NOTES: 322 and 323 are two unreconciled interior schemes. The 4e-9 interface figure is against 322's own interior. A single pipeline is owed.
- v74 323 ACCEPTED_WITH_NOTES: "1e-12" is self-convergence. TRUE is 4e-10, the tail-closure error is 3–7e-9 (k=1) and 1e-4 relative (k=3), and the closure ignores 321's 𝔅_k. The period is 14.31.
- v74 324 ACCEPTED_WITH_NOTES: 4.7e-6 is conditional on the guessed B̂_ω=44.5. Weighting can inflate B̂ by up to 1/a₀≈11, which would give a ~4e-8 target. Measured weighted block norms are owed.
- v74 325 ACCEPTED_WITH_NOTES / fold-as-physics REJECTED: the null vector sits on the top retained mode at every n_η, the renormalised T-ratios grow like √m against m/(2x) damping, and n_η=1 is not n-converged (0.295 vs 0.260). It is a closure/truncation artefact. Owed: un-renormalised triples, a top-mode sink, n=96.
- v74 326 ACCEPTED_WITH_NOTES: logs reproduce. N_A is coarse. c_S₂ arb, defect_dd KNZ and the pod runs are owed.
- v74 327 THD ACCEPTED; LOOP 0.6247 REJECTED: ext327 ignores k0.rel=0.50, which is ≈ an x_v≈430 equivalent. The rerun gives a₃ 1.27 FAIL (proxy). Owed: an unweighted / ETA-wider rel and higher-mode carry.
