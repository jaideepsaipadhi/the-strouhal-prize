# 21 — EXT-BDRY-k / P-REC constants, the k = 0 wall-flux row, Wall G3 inputs (02 v4 List I items 5, 6)

2026-09-27. Re = 65, ν = 2/65, Ω ∈ [0.4524, 0.5215], W² = (1+|x|)(1+s), s = |x| − x₁, A = {98 ≤ r ≤ 99}.
Inputs: 16 (§3, §5), 08, 12, 02 "REMAINING ITEMS v4", REFEREE_LOG 2026-09-27c, `/root/cyl/prod/spec_core.py` (read only).
New scripts: `scripts/g3_bessel_cert.py` (arb, < 1 s), `scripts/cp_cert.py` (arb, ~3 s). Logs: `cert/g3_bessel_cert.log`, `cert/cp_cert.log`. No other file was edited.
Labels: PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE / OPEN.

## 0. Verdicts

| item | verdict |
|---|---|
| **|R_n − κ₀| ≤ 2(|n|+1)**, all n, all \|k\| ≥ 1 | **PROVED + C-R.** No Bessel evaluation anywhere. Riccati bootstrap (large s), exact disc recurrence (n ≤ 7, s ≤ 60, arb covering with an ODE box bound), hand-proved disc induction for n ≥ 7. Certified max of \|R_n − κ₀\|/(n+1) for n ≤ 7 is 1.21; for n ≥ 7 the bound is 2n − 1 + 3 (§3) |
| **\|K_n(κ₀r)/K_n(κ₀)\| ≤ 1**, r ≥ 1 | **PROVED + C-R**, in the stronger form ≤ exp(−(2/3)Re κ₀ (r−1)) (§3.4) |
| **B_α** | **PROVED** (16's proof re-checked) and **C-R**: B_{3/4} ∈ [8.81880913, 8.81880913], B_{0.9} ∈ [6.20066505, 6.20066506] |
| **Drift in the wall layer** | **REDUCED.** PROVED: whole-plane resolvent constants ‖(λ−νΔ)⁻¹‖_{∞→∞} ≤ 2/\|λ\| and ‖(λ−νΔ)⁻¹∇·‖_{∞→∞} ≤ π/√(ν\|λ\|), plus the proved decay above. Result: first drift correction ≤ 2.451·G/(\|k\|Ω)·S_L, where G = sup\|U\|/(r−1) is x̄-data. The no-slip re-correction of the drift field is again C_R,α (item 3). INDICATIVE number 0.46 at k = 26 (§3.5) |
| **C_P** (P-REC path constant) | **C-R: C_P ≤ 132.14** (16's float value 132 confirmed) |
| **J, J₂, J_98, J_99, J_N, C_ζ** | **PROVED crude bounds only**: J, J₂ ≤ \|A\| = 619.2; J_98 + J_99 ≤ 1237.8; J_N, C_ζ ≤ 159.3. The sharp values (23.8 / 3.75 / 2.87 / 3.5) remain **OPEN**. There is no certificate script (§2.2) |
| **c_M0** | **OPEN** (float 2.58). Same obstruction as c_M in 17 §1.3 (it needs the small-u series). Not attempted |
| **Q_q^k, Q_v^k** | Crude PROVED form with float c_M0, c_M: Q_q^k ≤ 1.6e3, Q_v^k ≤ 2.4e3. Compare INDICATIVE 61 / 71. **Not usable for the NK margin**; certifying the sharp J-family is required |
| **c₀ = 0 row (spec_core)** | spec_core does **NOT** carry it as a row. It **is not needed** on the NK space, however: on Fix(S), ω₀ is odd in θ, so c₀ ≡ 0 identically for **every** x (not only at the zero). This is **PROVED, conditional** on X ⊂ Fix(S) (00_THEOREM). Without Fix(S), the exact row to add and the unknown it pairs with are given in §1.3 |

## 1. The k = 0 wall-flux / single-valued-pressure condition c₀ = 0

### 1.1 What spec_core imposes (read of `spec_core.py`, `Spec.resid`)
- Wall rows: `G[:,0,:] = psi[:,0,:]` (ψ = 0 at every φ and τ) and `F[:,0,:] = psx[:,0,:]` (ψ_ξ = 0).
- Ring G row: `GL = pxLh + pLh @ Lam.T − NT·fs` (in harmonic 0). I checked numerically that Lam annihilates constants (‖Lam·1‖ = 6e-13) and that fs has zero φ-mean (the sin θ_L part and s_src both have zero mean, to 1e-13). So the k = 0, m = 0 ring row reads ∮ψ_ξ = 0, i.e. it prescribes the k = 0 ring circulation. ψ_wall = 0 is then a pure gauge, because ψ ↦ ψ + const leaves every other row invariant.
- Ring F row: an Oseen–Robin row for ω, with a θ-dependent symbol q2(θ). It is not a statement about the m = 0 flux.
- The WAKE block (k ≠ 0 only) sets the m = 0 ring ψ-flux to F_k/(2πikΩ), with F_k the ring vorticity flux (convective − diffusive). Combined with the annulus-integrated vorticity equation, this is the k ≠ 0 wall-flux balance. I read this off the code and did not run it: INDICATIVE. It is also not needed, since 16 §3.3 routes k ≠ 0 through the Ω-class.
- Drag row and amplitude row: unrelated.

**Conclusion: no row of spec_core imposes c₀ := (1/2π)ν∮_{r=1}∂_rω₀ dθ = 0.** At an exact zero of F, c₀ equals the k = 0 ring vorticity flux (integrate the ω-equation over the annulus and take the time mean). No row forces that flux to vanish either.

### 1.2 Why it is not needed on Fix(S) [PROVED, conditional on X ⊂ Fix(S)]
00_THEOREM poses the problem on Fix(S), with S(x₁,x₂,t) = (x₁,−x₂,t+T/2). By ASM_R7_PARITY (P), which the code's `sym_project` enforces, every k-even harmonic is odd in θ, and in particular ω₀(r,−θ) = −ω₀(r,θ). Hence ∂_rω₀(1,·) is odd, and c₀ = ∮ odd dθ = 0 **for every x ∈ Fix(S)**. That includes the general x of the NK ball, which is where DF needs it (16 §3.3).

The discrete version holds as well. The grid φ_j ↦ −φ_j is a symmetry of the nodes (Np odd, φ_j = 2πj/Np), θ = φ − a sin φ is odd in φ, and Th = 1 − a cos φ is even. So the quadrature Σ_j (ω₀)_ξ(0,φ_j)·Th(0,φ_j)dφ vanishes exactly on symmetric grid functions. It follows that the k = 0 pressure is single-valued on all of X, and P-REC's k = 0 branch holds with no extra row.

Two obligations follow:
- (i) The certificate must actually be posed on Fix(S): the unknowns are the independent modes of `symmetry.indep_modes`, not the full spec_core vector. spec_core itself does not project. This is a line for ARCH-RECON / List II #1.
- (ii) The fixed-point operator T = x − AF(x) must map Fix(S) to Fix(S). 00_THEOREM already lists this ("Fix(S) invariance") as a structural lemma.

### 1.3 The exact row, if Fix(S) is ever dropped
Pair a new scalar unknown γ₀, the k = 0 ring circulation offset, with the new row. In `resid`:
- In the ring G row, add `GL[0] -= NT*γ₀*ones(Np)/Np`. This frees the k = 0, m = 0 ring circulation. Lam kills constants, so γ₀ enters only the m = 0 component.
- Append the scalar row

  **c₀ := ν·mean_τ Σ_j omx[τ, 0, j]·Th[0, j]·dφ = 0**

  that is, ν∮_{r=1}∂_rω₀ dθ = 0. At r = 1, ∂_r = ∂_ξ|_θ, ds = dθ = Th dφ, and `omx` = Dxh(ω) (the CONJ term −Φ_ξ∂_τ has zero time mean). This is the classical ψ–ω single-valued-pressure condition on a doubly connected domain. The weight is the same `Th[0]*dphi` quadrature as the drag row, with `sin th0` replaced by 1.

The square system stays square (one unknown, one row). On Fix(S) both the row and γ₀ vanish identically, which is consistent with §1.2.

## 2. EXT-BDRY-k / P-REC constants

### 2.1 C_P [C-R]
Definition (16 §3.2): C_P = sup_{y∈A} W(y)∫_{γ(y)} ds/W. The path γ(y) runs radially on θ = π from ρ = 98.5 to r(y), then along the arc of radius r(y). The certificate `cp_cert.py` uses:
- symmetry θ → −θ;
- W increasing in r and in θ ∈ [0, π], so 1/W(r,·) is decreasing, and left Riemann sums of the arc integral are upper bounds;
- per (r,θ)-box, the bound W(r_hi,θ_hi)·[|r − 98.5|_max/W(98,π) + r_hi·S_{θ_lo}(r_lo)].

Results:
- 20000 × 20 boxes: **C_P ≤ 132.1415** (logged).
- 40000 × 40 boxes: ≤ 132.0890, so the true value is ≈ 132.0.
- The maximum sits at r ≈ 99, θ ≈ 0.37π.

Consequences, with the other inputs unchanged:
- P-REC quadratic monomial C_q·C_P/√99 ≤ 19.51·132.15/9.9499 = **259.1** (×2 for Lip). It is C-R modulo C_q, which is 08's arb run (List I #7).
- n_q^{lin} ≤ 132.15·[|k|Ω̄ n_v + |k| sup_A W|m| + sup_A W|ω| + ν sup_A W|∇ω|] + n_v.

### 2.2 The J-family, C_ζ [PROVED crude; sharp values OPEN]
By (W1), W(x) ≤ W(x−y)W(y), and W ≥ 1. This gives:
- **J ≤ |A| = π(99² − 98²) = 619.20**, and **J₂ ≤ 619.20** (the extra factor W(x−y)⁻¹ ≤ 1).
- The circle versions satisfy J_ρ ≤ 2πρ, so **J_98 + J_99 ≤ 1237.8**.
- J_N and C_ζ: from W(x)/W(y) ≤ W(x−y) ≤ √2(1+|x−y|) (because 1+s ≤ 2(1+|z|)) and |∇N(z)| = 1/(2π|z|):

  C_ζ, J_N ≤ (√2/2π)(|A| + sup_x∫_A dy/|x−y|) ≤ (√2/2π)(619.20 + 2√(π·619.20)) = **159.3**.

  Here the bathtub (rearrangement) bound sup_x ∫_A 1/|x−y| ≤ ∫_{disc of area |A|} 1/|y| = 2√(π|A|) = 88.2.

These bounds are 25–60× above the float values. Plugging them into 16 §3.5 with float c_M0 = 2.58 and c_M = 13.40 gives:
- Q_q^k ≤ 1.60e3;
- Q_v^k ≤ 1.0003·1598 + ν·2.58·1237.8 + 2ν·13.40·619.2 + 159.3 ≈ **2.37e3**;
- Ω-class ≤ 160.3 μ_k.

**Assessment: the crude bounds are useless for the NK margin.** 08's k = 0 values are 25 / 19.5, and the Lip/Z budget was built on ~70. A real certificate of the sharp J-family is needed. It is a 2-D integral with a sup over x ∈ ℝ², with the maximum near |x| = 100. That needs polar boxes in x, (W1) only for |x| ≥ R_far, and a far-field decay lemma. I did not write it: OPEN, no pod command yet. c_M0 is OPEN for the same reason as c_M (17 §1.3: small-u series).

## 3. Wall G3: the multiplier R_n = κ₀K_n(κ₀)/K_{n−1}(κ₀)

Notation: z = κ₀ = s e^{iπ/4}, with s = √(|k|Ω/ν) ≥ √(0.4524·32.5) = 3.834 > S₀ := 3.83. For n ≥ 0, R_n(z) = zK_n(z)/K_{n−1}(z) (K_{−1} = K₁); negative n uses |n|. Set p = n − ½ and m = n − 1.

### 3.1 Three exact facts [PROVED]
- (Rec) R_{n+1} = 2n + z²/R_n. This follows from K_{n+1} = K_{n−1} + (2n/z)K_n.
- (Ric) s dR_n/ds = z dR_n/dz = R_n² − 2mR_n − z², valid for all n ≥ 0 (m = −1 at n = 0). It follows from K_ν' = −K_{ν−1} − (ν/z)K_ν = −K_{ν+1} + (ν/z)K_ν. It was checked by hand, and it reproduces R_n − z → p (DLMF 10.40.2).
- (Asy) R_n(z) − z → p as s → ∞ on the ray.

### 3.2 Bootstrap for large s [PROVED]
Let g := R_n − z − p. Then s g' = 2z g + (g+p)(g+½−m), and g → 0. Since dg/ds = 2e^{iπ/4}g + h/s, the bounded solution is g(s) = −∫_s^∞ e^{−2e^{iπ/4}(t−s)}h(t)t⁻¹dt, and |e^{…}| = e^{−√2(t−s)}. Hence G(s) := sup_{t≥s}|g| satisfies G ≤ (G+p)(G+q)/(√2 s), with q = |n − 3/2|.

When (√2s − p − q)² > 4pq, the admissible set is [0,G₋] ∪ [G₊,∞). G is continuous, non-increasing, and G(∞) = 0, so it cannot jump the gap, which gives **G(s) ≤ G₋(s)** = [(√2s−p−q) − √((√2s−p−q)² − 4pq)]/2. This is decreasing in s. For n = 1 the gap exists for all s ≥ 3.83, and G₋ ≤ 0.0574 there. For n ≤ 7 it exists for s ≥ 60, where G₇ ≤ 0.495.

### 3.3 Disc induction for n ≥ 7 [PROVED by hand]
Let c_n := p + √(p² + z²) (principal root, arg ∈ [0, π/4]). Then z²/c_n = c_n − 2p, so 2n + z²/c_n − c_{n+1} = √(p²+z²) − √((p+1)²+z²) =: −δ_n.

Claim: R_n ∈ D(c_n, 3) ⇒ R_{n+1} ∈ D(c_{n+1}, 3) for every n ≥ 7 and s ≥ 3.83. By (Rec), it suffices that |δ_n| + 3s²/(|c_n|(|c_n|−3)) ≤ 3. The lower bounds used are:
- All roots have arg ∈ [0, π/4], so |a+b|² ≥ |a|²+|b|²+√2|a||b|.
- B := (p⁴+s⁴)^{1/4} ≥ max(p,s).
- |c_n| ≥ L₀ := √(p²+s²+√2ps) ≥ p > 3.
- |δ_n| ≤ (2p+1)/(√(2+√2)·max(p,s)).

Case s ≥ p. The claim needs L₀(L₀−3)(1−|δ|/3) ≥ s². The left side is ≥ X − 3(s+p) − X|δ|/3, with X = s² + √2ps + p². Also X|δ|/3 ≤ (s + 2.4143p)(2p+1)/5.5433. The difference to s² is ≥ s(1.0534p − 3.1804) + p(0.1289p − 3.4355) ≥ p(1.1823p − 6.6159) ≥ 0 for p ≥ 5.6.

Case p ≥ s. Here |δ| ≤ (2 + 1/p)/1.8478 ≤ 1.166, so 1 − |δ|/3 ≥ 0.611. Also L₀² ≥ (2+√2)s² and (L₀−3)/L₀ ≥ 3.5/6.5. So the left side is ≥ 0.611·0.5385·3.414 s² = 1.12 s² ≥ s².

Conclusion: |R_n − z| ≤ |c_n − z| + 3 ≤ p + |√(p²+z²) − z| + 3 ≤ 2p + 3 = **2n + 2**. This uses |√(p²+z²) − z| = p²/|√(p²+z²)+z| ≤ p.

The float sanity grid in the script (n ∈ [7, 400), s ∈ [3.83, 6e4], with the proof's own lower bounds) has minimum slack 1.7e-4 > 0. The slack decays like 1/s at fixed n, consistent with the hand bound s(1.05p − 3.18) > 0.

### 3.4 The certificate `g3_bessel_cert.py` [C-R] and the K-ratio
- **s ∈ [3.83, 60].** At 2800 exact nodes s_i, start from D₁ = D(z + ½, G₋^{(1)}(s_i)) (§3.2). Propagate D_{n+1} = 2n + z²/D_n exactly (the Möbius image of a disc is a disc), for n ≤ 7, and take D₀ = z²/D₁. Each box [s_i, s_i + 0.02] is then covered by the a-priori ODE barrier: if |R(s_i) − c| ≤ r and h·sup_{|u−c|≤r+ε, s∈box}|u² − 2mu − z²|/s_i ≤ ε, then R stays in D(c, r+ε) on the box. ε = 0.05 sufficed everywhere.
- **Checks (all passed, 0 fails):**
  - (a) |R_n − z| ≤ 2(n+1) for n = 0..7 (worst ratio 1.207, at n = 7);
  - (b) Re R_{n+1} − n > 0 (min 3.10);
  - (b′) Re R_{n+1} − n ≥ (2/3)Re z (min ratio 1.010);
  - (c) R₇ ∈ D(c₇, 3) (max 0.970).
- **s ≥ 60.** The same checks hold via §3.2. Every bound is monotone in s, so it is evaluated at s = 60: |R₇ − c₇| ≤ G₇ + p²/(s√(2+√2)) ≤ 0.875, and |R₀ − z| = s|R₁ − z|/|R₁| is handled the same way.
- **n ≥ 7, all s.** By §3.3, Re R_{n+1} − n ≥ ½ + max(n+½, Re z) − 3 ≥ (2/3)Re z. This uses Re√(p²+it²) ≥ max(p, t/√2).

**K-ratio [PROVED].** d/dr log|K_n(zr)| = Re(n − R_{n+1}(zr))/r, from w K_n'/K_n = −w²/R_n − n and (Rec). With (b′) at w = zr (same ray, |w| ≥ s), this is ≤ −(2/3)Re z. Hence **|K_n(κ₀r)/K_n(κ₀)| ≤ exp(−(√2/3)|κ₀|(r−1)) ≤ 1** for all n ≥ 0 and r ≥ 1. 16 §5.2's bound

 sup|ω_L| ≤ (|κ₀|+2)(|β̂₀| + B_α[β]_α) + 2B_α[∂_θβ]_α

is now PROVED, given the Wiener-norm inputs. Its residual input is still C_R,α.

### 3.5 Drift inside the layer [REDUCED]
The layer operator 16 §5.1 uses is ikΩ − νΔ. The true operator adds the drift U·∇ = ∇·(U ·), with U = 0 at the wall. Let G := sup_{r>1}|U|/(r−1). This is x̄-data (List II #8); 13 §7 quotes 2.2 as INDICATIVE.

PROVED:
- (i) For Re w > 0, K₀(w) = ∫₀^∞e^{−w cosh u}du and K₁(w) = ∫₀^∞e^{−w cosh u}cosh u du, so |K_j(w)| ≤ K_j(Re w).
- (ii) Hence ∫_{ℝ²}|G_λ| ≤ 2/|λ| and ∫|∇G_λ| ≤ π/√(ν|λ|) for λ ∈ iℝ∖0. This uses ∫₀^∞K₀(t/√2)t dt = 2 and ∫₀^∞K₁(at)t dt = π/(2a²).
- (iii) By §3.4, sup_θ (r−1)|ω_L| ≤ (3/(√2 e|κ₀|))·S_L = 0.780 ℓ_k S_L, where S_L := Σ_n|R_n||β_n| is the Wiener sum that bounds sup|ω_L|.

So the whole-plane drift correction ω_d = −(λ−νΔ)⁻¹∇·(Uω_L) satisfies

 **sup|ω_d| ≤ π·0.780·G ℓ_k²/ν · S_L = 2.451·G/(|k|Ω)·S_L.**

This is uniform in n and k-decaying. It is INDICATIVE 0.46 at k = 26 with G = 2.2 and Ω = 0.45, which is somewhat worse than 13 §7's 0.19 heuristic, because the constants are now honest.

What remains: ω_d violates no-slip. Its slip trace goes back through the layer map (§3.4), with the Hölder/Biot–Savart constant of the trace. That is C_R,α (item 3) again. So the drift closes as a Neumann series iff q_k := 2.451G/(|k|Ω)·(1 + Γ_slip) < 1 on the |k| where the layer parametrix is used. Γ_slip is OPEN; it is the same constant as 16's residual input.

## 4. Self-referee (adversarial)
- **"The bootstrap assumes g → 0 and continuity."** Both are true: DLMF 10.40.2 holds for |arg z| < 3π/2, and R_n is analytic on the ray because K_{n−1} has no zeros in Re z > 0. The variation-of-constants formula picks the unique bounded solution. SURVIVES.
- **"The ODE barrier uses c from the node, but z² ranges over the box."** Mx is evaluated with the z² ball over the box and |u − c| ≤ r+ε, so it is an upper bound of the true speed. SURVIVES. The first version propagated discs with s as a ball; that blew up through the dependency problem (withdrawn, not used).
- **"The (U) slack → 0 as s → ∞."** Only as O(1/s) at fixed n, while the hand inequality has a positive O(s) margin. The float grid is a sanity check, not the proof. SURVIVES.
- **"Is R₀ covered?"** Yes: D₀ = z²/D₁ in the covering and s|R₁ − z|/|R₁| in the tail. The worst ratio is 0.57.
- **"Does c₀ ≡ 0 on Fix(S) hide a gauge issue?"** No. ψ₀ is also odd, so the k = 0 circulation is 0 on Fix(S). That is consistent with the ring row prescribing zero m = 0 flux. The condition is conditional on the NK space actually being Fix(S), which spec_core does NOT enforce (§1.2 (i)). **Flagged.**
- **"Crude J bounds."** They are PROVED but make Q ~ 2.4e3. I label them not usable. EXT-BDRY-k constants are therefore still effectively OPEN.
- **Not done:** c_M0 certificate; sharp J-family certificate; Γ_slip; G (x̄).

## 5. Proposed ledger lines (for 02; not edited here)

| leaf | status |
|---|---|
| G3 multiplier \|R_n−κ₀\| ≤ 2(\|n\|+1) | **CLOSED** (21 §3; PROVED + C-R `g3_bessel_cert.py`, < 1 s) |
| G3 K-ratio ≤ 1 | **CLOSED**, stronger: ≤ exp(−(√2/3)\|κ₀\|(r−1)) (21 §3.4) |
| B_α | **CLOSED** (C-R) |
| G3 drift-in-layer | REDUCED to q_k = 2.451G/(\|k\|Ω)(1+Γ_slip) < 1; G is List II; Γ_slip = C_R,α (item 3) |
| C_P | **C-R ≤ 132.15** (`cp_cert.py`); P-REC monomial ≤ 259.1 modulo C_q |
| J, J₂, J_ρ, J_N, C_ζ | PROVED crude (619.2 / 1237.8 / 159.3), unusable; sharp certificate OPEN (script not written) |
| c_M0 | OPEN (with c_M, 17 §1.3) |
| k = 0 row c₀ = 0 | NOT in spec_core; **not needed on Fix(S)** (c₀ ≡ 0, PROVED). NEW obligation: the certificate must be posed on Fix(S) (indep_modes). Fallback row in 21 §1.3 |
