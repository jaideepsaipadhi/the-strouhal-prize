# 16 — IFACE-REG, EXT-BDRY-k + P-REC, Wall G3, N4-k0a (x̄-free; 02 "v2" items 3–5 = "v3" List I items 4–7)

2026-09-27. Re = 65, ν = 2/65, a = 1/(2ν) = 16.25, R₁ = 100, Ω ∈ [0.4524, 0.5215], W² = (1+|x|)(1+s), s = |x| − x₁.
Architecture: Option E (F on the whole exterior; DtN only inside A). Nothing here needs x̄. No other file was edited.
New scripts (all in `scripts/`): `extbdk_ratio.py` (float, ~10 s), `g3_ratio_arb.py` (arb point values, ~10 s smoke). Two scratch float checks (C_P, C_ζ, J-integrals; < 5 s each) are reproduced inline in §3.5 as formulas; they are INDICATIVE.
Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN / CITED (= closed by citation of an already-accepted result).

## 0. Verdicts

| item (02 v3, List I) | verdict | what it rests on |
|---|---|---|
| **N4-k0a** (k = 0 quadratic term on 100 < r < 200 and on r > 100, x₁ < R₀) | **CLOSED BY CITATION** of 07 Lemma Q + 12 Lemma Q′ (k = 0 slot): Lip ≤ 2 in (X_ext, Y_ext) on *all* of r > 100. The inverse it needs is 07 §9 (2.49e3, PROVED/C-R) + 08 overlap (25 / 19.5, C-R mod A5) + P-REC (§3.2 here). One design condition: the overlap row n_v (08 §5.1) must be in X_int on 98 ≤ r ≤ 100, else the coefficient is 2·20301 | 07, 08, 12 |
| **T2 §3.4(c)** (u → e₁ at k = 0) | **CLOSED BY CITATION** (07 §4(3), 08 §3 uniqueness): |v₀(x)| ≤ N(v₀)/W(x) ≤ N/√(1+|x|). Holds for the NK zero x* because x* ∈ X | 07, 08 |
| **EXT-BDRY-k** (08 at k ≠ 0) | Representation + gluing + uniqueness **PROVED** (§3.1, §3.6). Constants **INDICATIVE**, k-uniform: Q_v^k ≲ 71, Q_q^k ≲ 61 (vs 25 / 19.5 at k = 0); Ω-class overlap term ≤ μ_k(1 + C_ζ), C_ζ ≈ 3.5 | 12 Thm N / Lemma M, 08 Thm 1 |
| **P-REC** (k = 0 and k ≠ 0) | **PROVED** in form (Bernoulli route, §3.2): the pressure is reconstructed from v, ω, ∇ω only — no ∇v, no ∂₁v. Path constant C_P ≈ 132 (INDICATIVE, 1-D integral, trivially certifiable). The k ≠ 0 multivalued part is routed through the Ω-class **exactly** (explicit circulation solution, no μ_k), §3.3. At k = 0 the multivalued coefficient c₀ must be a row (the wall vorticity-flux condition) — **referee check needed** that spec_core carries it | 12 §2.3, Lemma SV |
| **IFACE-REG** | **REDUCED, not closed.** PROVED: (i) the obstruction is a genuine one-derivative mismatch (§4.1); (ii) with the 08 velocity-level transmission row and a collar weight ϖ_k on the interior derivative rows (§4.2), *no* regularity has to cross r = 100 and the transmission rows are bounded X→Y with 08/§3 constants, k-uniformly. What remains is the weighted local Schauder constant near the collar, which is the **same object as item 2's C_R,α** (specialised to E_λ, Galilean drift removed). No interface-specific constant is left | 08, 13 §2, §3 here |
| **Wall G3** | **Curvature commutator: ELIMINATED** — exact disc multiplier R_n(κ₀) = κ₀K_n(κ₀)/K_{n−1}(κ₀) replaces the flat layer (PROVED, §5.1). **Hölder remainder: PROVED in form** via Wiener norm on the circle + explicit Bernstein constant B_α = (π/2)^α/(1 − 2^{1/2−α}) (§5.2). Multiplier bound |R_n − κ₀| ≤ 2(|n|+1): **INDICATIVE** (arb point values for n ≤ 60, |κ₀| ≤ 200: max 1.891; float n ≤ 400: 1.965). Residual input: C^{1,α} of the whole-plane slip trace = item 2's C_R,α. Drift-in-layer (13 §7, 0.19) not addressed here | 13 §3 S2, §7 |

Bottom line: **N4-k0a and T2 §3.4(c) are shut by citation.** EXT-BDRY-k/P-REC are shut in structure with k-uniform INDICATIVE constants (certification = scripts). IFACE-REG and G3 collapse onto **one** remaining analytic constant, C_R,α (item 2), plus two float→arb certifications. Nothing new is x̄-dependent.

---

## 1. What is being assumed (the Option E layout)

- Interior 1 ≤ r ≤ 100: vorticity/stream rows, row set of 13 §4 (e = Σρ^{|k|}|k| sup w_u|u_k|, d½ = Σρ^{|k|}|k|^{1/2} sup w|ω_k|, b, R-b at k = 0).
- Exterior r > 100: momentum rows in the 12 §2.2 norms (X_ext = Σρ^{|k|}(1+|k|)N(v_k), Y_ext = flux ⊕ Ω-class).
- Transmission: the 08 Theorem 2 nonlocal Dirichlet row v_int|_{r=100} = T[v_int, p_int, F]|_{r=100}, at every k (§3.6). The overlap annulus A = {98 ≤ r ≤ 99} is inside the spectral disc.
- 08 §5.1's overlap velocity row n_v := sup_{98≤r≤100} W|v| is part of X_int (it is "X_ext continued inward"). §2 shows why this matters.

## 2. N4-k0a and T2 §3.4(c): closed by citation

**The claim of 06's flag.** The k = 0 quadratic term on {100 < r < 200} ∪ {r > 100, x₁ < R₀} needs a norm pair in which (a) it is Lipschitz with a finite coefficient and (b) the k = 0 linear exterior operator is boundedly invertible.

**(a) CITED.** 07 Lemma Q: W²|v⊗w| ≤ N(v)N(w) *pointwise*, so on the Y_ext = sup_{r>100} W²|F| side the coefficient is 1 (Lip ≤ 2) on the whole of r > 100 — the lemma has no domain restriction, so both sub-regions of the flag are covered, and so is the annulus 100 < r < 200 that 03 listed as "MISSING". 12 Lemma Q′ adds the k≠0×k≠0 → 0 Reynolds stress with coefficient 1 (exact weight match).

**(b) CITED.** Whole-plane k = 0 Oseen convolution ≤ 2.49e3 (07 §9, PROVED/C-R) plus the overlap boundary term (08: C_v ≤ 25, C_q ≤ 19.5, C-R modulo A5), with n_q supplied by P-REC (§3.2). This is the operator about e₁; the coupling to v̄ (C3) is List II and stays inside A.

**Overlap strip (design condition, PROVED).** The χF term of 08 Thm 1 uses F on 98 ≤ r ≤ 100, i.e. the interior's v⊗v. With the n_v row in X_int, W²|v⊗w| ≤ n_v(v)n_v(w): coefficient 1. Without it, only a₀ = sup|∇ψ₀| (weight 1) is available and the coefficient is sup_{r≤100}W² = 101·201 = 20301 per factor pair. So n_v on 98–100 is required, as 08 §5.1 already stipulates.

**Far wake.** x > R₀ is LIP_K0_RESOLUTION's (group A). If X is the max of X_ext and the group-A norm on x > R₀, Lemma Q still holds there (pointwise), so the two bounds coexist; nothing to reconcile at the level of Lip.

**T2 §3.4(c) CITED.** For the NK zero x* (which lies in X by construction, ‖x* − x̄‖_X ≤ r*, x̄ ∈ X is a List II deliverable): |v_k(x)| ≤ N(v_k)/W(x) ≤ N(v_k)(1+|x|)^{−1/2} → 0 for every k, in particular u → e₁ at k = 0. Uniqueness of the decaying exterior solution is 08 §3.

**Residual (not in scope):** C3 (x̄-coupling), 06's localisation/gluing items (item 8). Note that under Option E + 08 the "∇χ·G" localisation term of 06 *is* 08's G = χF − 2νv⊗∇χ, already bounded by 07 §9; item 8 can cite this.

## 3. EXT-BDRY-k and P-REC

### 3.1 Theorem 1_k (representation at λ = ikΩ̄, k ≠ 0) [PROVED]
Hypothesis (H_k): on r > 97, λv + ∂₁v − νΔv + ∇p = ∇·F + ik m, div v = 0, p single-valued (see §3.3 for the general-x case), sup_{r≥98}W|v|, sup W²|F|, sup W|m| < ∞.
Then for |x| ≥ 99, with χ, G, f, h exactly as in 08 §2,

  v(x) = [∇E_λ ∗ G](x) + [E_λ ∗ f](x) + [∇N ∗ h](x) + ik[G_λ ∗ (χm − ∇ζ)](x),  ζ := N ∗ (χ′ m_r).

Proof = 08 Thm 1 line by line, with three changes:
1. λ commutes with χ, so the commutator sources G, f, h are *unchanged* (no λ-dependent source appears).
2. The Ω-class source ikχm is not divergence-free (div χm = χ′m_r). E_λ ∗ g = G_λ ∗ (Leray g), and Leray(χm) = χm − ∇ζ. The pressure of 08 is λ-independent (∇N), so the p-part of 08 carries over verbatim (12 §6.2).
3. Liouville is replaced by 12 Theorem N uniqueness: at λ ≠ 0 the symbol λ + iξ₁ + ν|ξ|² never vanishes, so any tempered solution of the homogeneous system is 0 (no decay argument needed).
The pressure-constant argument of 08 (flux of div-free columns) holds for E_λ (div E_λ = 0). ∎

### 3.2 P-REC via the Bernoulli function [PROVED]
08 §5.2 proposed reconstructing p from ∇p = ∇·F − ∂₁v − ν∇^⊥ω, which needs ∂₁v (not controlled pointwise by any interior row) and ∇·F (a derivative of the data). Both disappear:

- 2-D identities (div v = 0, ω = ∂₁v₂ − ∂₂v₁, ∇^⊥ = (−∂₂, ∂₁)):
  ∂₁v = ∇v₁ + ωe₂,  (v·∇)v = ∇(|v|²/2) + ωv^⊥,  Δv = ∇^⊥ω.
  Polarised: ∇·(v_j⊗v_l + v_l⊗v_j) = ∇(v_j·v_l) + ω_jv_l^⊥ + ω_lv_j^⊥; the same for the x̄ coupling v̄⊗v + v⊗v̄.
- Put P := p + v₁ + ½Σ(v·v)-terms (the Bernoulli function of the perturbation, harmonic-polarised). Then on r > 97

  **∇P = −λv + ik m − ωe₂ − Σ ω_j v_l^⊥ (Lamb terms) + ν∇^⊥ω.**

  Every term is pointwise in (v, ω, ∇ω, m): these are the interior rows e (|k|u), d½ (ω), b (∇ω) and the Ω-class data. (At k = 0: λ = 0, m₀ = 0.)
- Reconstruction: fix y₀ = (98.5, θ = π) (upstream, where W is largest), P(y₀) := 0 (constants are free, 08 §2). Path: radial to ρ, then along the arc. With g := sup_A W|∇P|,

  sup_A W|P − P(y₀)| ≤ C_P·g,  C_P := sup_{y∈A} W(y)∫_{γ(y)} ds/W ≈ **132** (INDICATIVE; one-dimensional elementary integral, trapezoid on 4001 nodes; the crude W_max·arc-length would be 1.55e4).
- Then n_q = sup_A W|pI − F| ≤ C_P·g + sup_A W(|v₁| + ½|v|² + |F|).

**Linear part of n_q** (enters DF, hence Z₀ through A, not Lip):
 n_q^{lin} ≤ C_P[|k|Ω̄·n_v + |k|·sup_A W|m| + sup_A W|ω| + ν sup_A W|∇ω|] + n_v.
The |k| factor is exactly the e-row / Y_ext (1+|k|) weight, so after weighting the bound is **k-uniform**.
**Quadratic part** (enters Lip): with W_min(A) = √99 = 9.95, sup_A W|ωv| ≤ (sup_A W|ω|)·n_v/9.95, so the new monomial has coefficient C_q·C_P/9.95 ≈ 19.5·13.3 ≈ **2.6e2** (k = 0; ×2 for Lip), comparable to 06's 289. INDICATIVE through C_P.

### 3.3 Multivalued part: Ω-class at k ≠ 0, a row at k = 0 [PROVED]
For a general x in the NK ball, P built by path integration may be multivalued: c := (1/2π)∮_ρ ∇P·τ ds ≠ 0. (At a zero of F, p is single-valued — 12 Lemma SV item 1 — so c = 0 there. The issue is only DF on general x.)

- **k ≠ 0.** Write ∇P = ∇P_sv + c_k∇θ. The field v_c := (c_k/(ikΩ̄))∇θ solves (λ + ∂₁ − νΔ)v_c + ∇π = c_k∇θ exactly with the single-valued pressure π = −(c_k/(ikΩ̄))∂₁θ, because λv_c = c_k∇θ, Δ∇θ = 0 and ∂₁∇θ = ∇(∂₁θ) with ∂₁θ = −sinθ/r single-valued. So v − v_c satisfies (H_k) with single-valued pressure and Theorem 1_k applies to it. Cost (no μ_k!):
  |c_k| ≤ (1/2π)∮_{99} ds/W · g = (11.332/2π) g = 1.804 g  (08 §4.3 circle integral, increasing in ρ),
  N(v_c) ≤ sup_{r≥98}(W/r)·|c_k|/(|k|Ω̄) ≤ 1.425·1.804 g/(|k|Ω̄) = **2.58 g/(|k|Ω̄)**.
  Since g ∋ |k|Ω̄ n_v this is ≤ 2.58 n_v + (lower-order terms)/|k|: k-uniform. This is precisely "routing −λφ through the Ω-class" (12 §2.2: ∇θ ∈ Ω-class, m = ∇θ/(ik)), done with the explicit solution rather than Lemma M.
- **k = 0.** m₀ ≡ 0, so ∇θ is *not* admissible data. Compute 2πc₀ = ∮_ρ(ν∂_rω − u_rω) ds (using e₂ + v^⊥ = u^⊥, u^⊥·e_θ = u_r). For x satisfying the interior k = 0 vorticity row this equals the wall flux ν∮_{r=1}∂_rω ds. So c₀ = 0 is the classical single-valued-pressure condition of the ψ–ω formulation on a doubly connected domain. **It must be a row of F** (it fixes the unknown wall value of ψ₀). I could not verify from the files read that spec_core/ASM carries it; flagged (R4 below).

### 3.4 Ω-class overlap correction [PROVED form; constant INDICATIVE]
The term ikG_λ ∗ ∇ζ of §3.1. μ_k's proof (12 §5.1) uses only (W1) and sup W|·| of the argument, so
 sup W|ikG_λ ∗ ∇ζ| ≤ μ_k sup_{ℝ²} W|∇ζ| ≤ μ_k C_ζ n_m,  n_m := sup_A W|m|,
 C_ζ := sup_y W(y)∫_A |∇N(y − y′)| W(y′)^{−1} dy′ ≈ **3.5** (INDICATIVE, float midpoint rule, max at the ring upstream).
Total Ω-class contribution: μ_k(sup_{r≥98}W|m| + C_ζ n_m) ≤ 4.5 μ_k·sup_{r≥98}W|m|, with μ₁ ≤ 1.85e3 (12, INDICATIVE).

### 3.5 Constants for the flux/commutator part (INDICATIVE, k-uniform)
Majorants for λ ∈ iℝ (|e^{−λt}| = 1): |E_λ| ≤ M⁰(z) := ∫₀^∞|K(z − te₁, t)|_F dt, |∇E_λ| ≤ M(z) (12 §5.2, c_M = 13.40).
- **M⁰ does NOT inherit Φ₀'s off-wake exponential decay** (`extbdk_ratio.py`: M⁰/Φ₀ reaches 274 at r = 1e4 just off the axis — the static part of K, transported along the axis, gives a ~1/|z₂| ridge). So 08's certificate cannot be rescaled by a ratio. What does hold: **c_M0 := sup_{|z|≥1} W·M⁰ ≈ 2.58** (float, 40×90 polar grid, max at r = 1 on the axis).
- Then with J := sup_x W(x)∫_A W(x−y)^{−1}W(y)^{−1}dy ≈ 23.8, J₂ (same with W(x−y)^{−2}) ≈ 3.75, J_N := sup W∫_A|∇N|W^{−1} ≈ 2.87, circle versions ≈ 24.0 (all float, max at |x| = 100):
  **Q_q^k ≤ c_M0·J ≈ 61**, **Q_v^k ≤ (1+ν/98)Q_q^k + ν c_M0(J_98 + J_99) + 2ν·13.40·J₂ + J_N ≈ 71**.
  (By (W1), J ≤ |A| = 619 is a PROVED fallback, giving Q_q^k ≤ 1.6e3 once c_M0 is certified.)
- Certification path (script-sized, x̄-free): (i) certify c_M0 like 12's c_M (the t-integral has elementary enclosures: heat part = the scalar Oseen kernel exactly; static part |∂∂Ψ_t| ≤ min(1/(2π r²), 1/(8πνt))); (ii) rerun 08's `extbd_cert.py` with Φ₀ → c_M0/W, Φ₁ → c_M/W². Pod: `python3 extbdk_ratio.py 400 720` for the float sup; the certificate script is not written (OPEN).

### 3.6 Theorem 2_k (gluing and injectivity) [PROVED]
08 Thm 2's proof uses only: T is a homogeneous solution in r < 98, its sources in 98 ≤ r < 100 match L(χv_int) + ∇(χp_int), and Dirichlet uniqueness on B₁₀₀. At λ = ikΩ̄: Re⟨(λ + ∂₁ − νΔ)Y, Y⟩ = ν‖∇Y‖² (λ imaginary, ∂₁ antisymmetric), so Y|_{∂B} = 0 ⇒ Y ≡ 0. Exterior uniqueness is 12 Theorem N. ∎

## 4. IFACE-REG

### 4.1 What the item actually is [PROVED]
The interior X has derivative-level rows (d½: ω; b: ∇ω; Hölder parts of e), the exterior X only velocity sups. An interface row at velocity level (08's T, or any weak form whose exterior side is integrated onto test functions) has DF bounded X→Y, but then A must turn velocity-level interface data into *unweighted* ω up to r = 100, which is false: for Stokes in the disc of radius R with boundary velocity g = e^{imθ}e_θ (sup 1), ψ = c₁r^{m+2} + c₂r^m matched to g gives ω(R) ~ 2(m+1)/R, unbounded in m. The same holds for the resolvent/Oseen operator at fixed k as m → ∞ (−νΔ dominates at angular scale R/m). So either X_ext must carry C^{1,α} near r = 100 (and then 𝒮 must deliver it: a Schauder estimate for E_λ ∗ with Hölder data), or the interior derivative rows must be relaxed at the interface. Both routes end at the same Schauder/CZ constant; the second is cheaper because it needs no new exterior norm.

### 4.2 The collar weight [PROVED as a design; its inverse constant is item 2]
Define ℓ_k := √(ν/(|k|Ω)) (ℓ₀ := 1) and the collar weight ϖ_k(x) := min(1, (100 − r)/ℓ_k). Weight the interior derivative components by ϖ_k (ω, flux data), ϖ_k^{1+α} (Hölder of ω), ϖ_k² (∇ω) — the Gilbarg–Trudinger interior norms |·|*_{k,α} with the distance measured in ℓ_k units. Velocity-level rows (e sup part, a₀, n_v) stay unweighted up to r = 100.
Consequences:
1. **Nothing crosses r = 100 above velocity level.** The interface row is 08's T (k = 0) / §3's T_k (k ≠ 0); its DF-bound uses n_v, n_q, sup W²|F| on 98 ≤ r ≤ 100. P-REC uses ω, ∇ω only on A = [98, 99], where ϖ_k = 1 for every k (ℓ_k ≤ ℓ₁ = 0.26 < 1; at k = 0 the collar is [99, 100]). So the transmission rows are bounded X→Y with the constants of 08 and §3, k-uniformly.
2. **Quadratic monomials in the collar keep coefficient 1**: ϖ multiplies exactly one factor of each flux product ωv, and Y_int's flux component carries the same ϖ.
3. **What A must deliver** is the weighted interior estimate "velocity sup + ϖ-weighted data ⇒ ϖ-weighted ω, ∇ω, Hölder" in balls B(x, ϖ_kℓ_k/2). That is a local Schauder estimate with no boundary — i.e. item 2's C_R,α, localised.

### 4.3 k-dependence [PROVED at the level of scaling]
In a ball of radius ρ = ℓ_k·min(1, ϖ/2), the operator λ + U·∇ − νΔ rescales to i + (ρU/ν)·∇ − Δ. Two facts make the constants k-uniform:
- the λ-term is O(1) at scale ℓ_k, and the e-row (|k| sup|u|) and d½ (|k|^{1/2} sup|ω| = const·ℓ_k^{−1} sup|ω|) have exactly the ℓ_k scaling (13 §4);
- near the interface U = e₁ + O(N(v̄)/W) and the uniform part e₁ is carried *exactly* by E_λ (Galilean removal), so the relevant Péclet number is |U − e₁|ℓ_k/ν, not |U|ℓ_k/ν. At r ≈ 100, |U − e₁| ≲ N(v̄)/10, so this is < 1 for all k once N(v̄) ≲ 1 (INDICATIVE; N(v̄) is x̄-data). This is the difference from the tail-window obstruction of 13 §6 (Péclet ≈ 2.5 with |U| ≈ 1 in the interior).
**Status: REDUCED.** No interface-specific constant remains. The item merges into item 2 (C_R,α, now needed with the ϖ weight) and item 3 (the unified norm must adopt ϖ_k).

## 5. Wall G3

### 5.1 Exact disc layer: the curvature commutator is not needed [PROVED]
Let ψ_f be the stream function of the whole-plane drift-free resolvent solution (data extended by 0 into r < 1). The wall correction ω_L solves (ikΩ − νΔ)ω_L = 0 in r > 1, with ψ_L = ψ_f-cancelling no-slip data. Per angular mode n, with κ₀ = √(ikΩ/ν) (Re κ₀ > 0, |κ₀| ≥ √(0.4524/ν) = 3.83):
 ψ_L = −(A/κ₀²)K_{|n|}(κ₀r) + B r^{−|n|};  ψ_L(1) = −ψ̂_{f,n}(1), ∂_rψ_L(1) = −∂_rψ̂_{f,n}(1).
Using κ₀K_n′ + nK_n = −κ₀K_{n−1}:

 **ω_L(r, n) = β_n R_{|n|}(κ₀)·K_{|n|}(κ₀r)/K_{|n|}(κ₀),  R_n(z) := zK_n(z)/K_{n−1}(z) (K_{−1} := K₁),  β_n := −(∂_r + |n|)ψ̂_{f,n}(1).**

(n = 0: the log r mode is set to 0 — no circulation from the layer; the circulation is fixed globally by Lemma SV. Flag R6.)
β_n annihilates the exterior-harmonic part of ψ_f, so it is the slip relative to potential flow. The flat formula of 13 §7 is the |κ₀| → ∞ limit: R_n = κ₀ + |n| − ½ + O(n²/|κ₀|) (float: |R_n − κ₀ − (n − ½)| ≤ 0.49(1 + n²/|κ₀|)). The "curvature commutator" is the −½ and the O(n²/κ₀) term; with the exact multiplier it never has to be estimated.

### 5.2 The Hölder remainder [PROVED form; one INDICATIVE input]
On the circle, sup_{r≥1,θ}|ω_L| ≤ Σ_n |R_{|n|}(κ₀)||β_n|·sup_{r≥1}|K_n(κ₀r)/K_n(κ₀)|.
- sup_{r≥1}|K_n(κ₀r)/K_n(κ₀)| ≤ 1: INDICATIVE (float, n ≤ 200, |κ₀| ∈ {3.8, 10, 50}).
- |R_n(κ₀) − κ₀| ≤ 2(|n| + 1): INDICATIVE (arb point values `g3_ratio_arb.py 60 200 200`: max 1.891; float n ≤ 400, |κ₀| ≤ 400: max 1.965, approaching 2 as n → ∞, as the flat symbol does: |κ(n) − κ₀| ≤ |n| is PROVED for the flat case since |κ − κ₀|² ≤ |κ + κ₀||κ − κ₀| = n² when both args lie in [0, π/4]).
- Hence **sup|ω_L| ≤ (|κ₀| + 2)‖β‖_A + 2‖∂_θβ‖_A**, ‖·‖_A = Wiener norm on the circle.
- **Bernstein, explicit (PROVED):** for α > ½, Σ_{n≠0}|ĝ_n| ≤ B_α[g]_{C^α}, B_α = (π/2)^α/(1 − 2^{1/2−α}). (Dyadic blocks 2^j ≤ |n| < 2^{j+1}, shift h = π/2^{j+1}: |e^{inh} − 1| ≥ √2, Parseval, Cauchy–Schwarz on 2^{j+1} terms, geometric sum.) B_{3/4} = 8.82, B_{0.9} = 6.20.
- So **sup|ω_L| ≤ (|κ₀| + 2)(|β̂₀| + B_α[β]_α) + 2B_α[∂_θβ]_α.**
k-scaling: β is a velocity trace of the whole-plane resolvent solution, β = O((|k|Ω)^{−1})·(static operator) by 13 §2's identity, so |k|^{1/2} sup|ω_L| ≤ const/√(νΩ) + O(|k|^{−1/2}): k-uniform, consistent with 13 S2.
**Residual input:** [∂_θβ]_α, i.e. C^{1,α} of the whole-plane velocity trace — a *whole-plane* CZ–Hölder constant (no boundary), item 2's C_R,α. Not in scope here: the drift inside the layer (13 §7's G/(|k|Ω) ≈ 0.19 at k₀) — still INDICATIVE.
Certification of the two INDICATIVE inputs: flint's acb.bessel_k gives uninformative enclosures on ball arguments (radius 1e-2 → ±0.25) and loses ~|z| bits, so the covering certificate needs a per-box derivative (Lipschitz) bound plus a Debye-asymptotic tail for n > N, |κ₀| > S. OPEN, script-sized. Pod (point values only): `python3 g3_ratio_arb.py 2000 3000 20000`.

## 6. Self-referee (adversarial; what survived)

- **R1 "N4-k0a closed by citation is too cheap."** The flag in 06 asked for a *norm* in which the term is finite and the inverse bounded; 07 supplies both on all of r > 100, and 08 supplies the boundary part. The only hidden cost is the overlap strip (n_v row, §2), now explicit. SURVIVES. It does *not* close C3, which is x̄-dependent.
- **R2 "Theorem 1_k needs E_λ ∗ (χm) to converge."** It is never formed: the Ω-class part goes through G_λ (exponential decay κ_k > 0) after the Leray split. ∇ζ = ∇N ∗ (compact source) is bounded, O(|y|^{−1}) in general and O(|y|^{−2}) if ∮m·n = 0; since W(y) ≤ √2(1+|y|), W|∇ζ| is bounded either way (C_ζ is a sup over ℝ²). SURVIVES.
- **R3 "The Bernoulli route hides derivatives."** ∇P contains ∇^⊥ω (b-row) and ω (d½); no ∇v and no ∇F. v₁ + |v|²/2 are pointwise. The polarisation identity was checked componentwise. SURVIVES.
- **R4 "c₀ at k = 0."** Genuine. If the interior formulation does not carry the wall-flux row ν∮∂_rω = 0, then for general x the reconstructed k = 0 pressure is multivalued and ∇θ is not admissible data at k = 0. The fix (one scalar row, which the classical ψ–ω formulation has anyway) is cheap, but I could not confirm it is implemented. OPEN CHECK.
- **R5 "Q_q^k ≈ 61 is a product of two sups."** Yes: c_M0 is attained at |z| = 1 on the axis and J at |x| = 100 at θ ≈ 1.26; they are never simultaneous, so the true value is smaller. The number is INDICATIVE anyway; the PROVED-structure fallback is c_M0·619.
- **R6 "n = 0 layer mode drops log r."** At k ≠ 0 circulation is admissible (12 §2.3) and its amplitude is set by Lemma SV, not by the layer. Setting B′ = 0 in the layer and letting the global inverse carry circulation is a bookkeeping choice; it does not change the wall bound. SURVIVES with this note.
- **R7 "IFACE-REG reduced is not closed."** Correct, and labelled so. What is PROVED is that the interface adds *no* constant beyond C_R,α once ϖ_k is adopted; what is not proved is the weighted Schauder constant itself.
- **R8 "Collar weight vs 13's S2 wall result."** ϖ_k weights only the *outer* collar at r = 100, not the cylinder wall; the S2 Stokes layer at r = 1 is untouched and is exactly what §5 bounds.
- **R9 Floats.** Every number in this file except B_α, 1.425, 1.804, 11.332 (08, C-R) and W-geometry constants is float. C_P, C_ζ, J, J₂, J_N come from < 5 s scratch quadratures; they should be recomputed in the certificate scripts, not trusted beyond two digits.
- **Withdrawn during self-review:** an initial attempt to transfer 08's certificate by the pointwise ratio M⁰/Φ₀ (fails: ratio 274); an attempt to prove |R_n| ≤ |κ₀| + 2n by induction on the recurrence R_n = z²/R_{n−1} + 2(n−1) (needs a lower bound |R_{n−1}| ≥ |z| that I could not prove; R₀ violates it).

## 7. Proposed ledger lines (for 02; not edited here)

| leaf | status |
|---|---|
| N4-k0a | CLOSED (cites 07 Lemma Q, 12 Lemma Q′, 07 §9, 08; 16 §2). Requires n_v on 98–100 in X_int. C3 remains (List II) |
| T2 §3.4(c) | CLOSED (cites 07 §4(3), 08 §3) |
| 03 "annulus 100<r<200 MISSING" | DISSOLVED under Option E (16 §2) |
| EXT-BDRY-k | STRUCTURE PROVED (16 §3.1, §3.6). Constants INDICATIVE, k-uniform: Q_v^k ≈ 71, Q_q^k ≈ 61, Ω-class ≤ 4.5μ_k. Certify c_M0 (script-sized) |
| P-REC | PROVED in form (Bernoulli, 16 §3.2); C_P ≈ 132 INDICATIVE; k≠0 circulation routed exactly (N(v_c) ≤ 2.58 g/(|k|Ω̄)); **k = 0 needs the wall-flux row c₀ = 0 — check spec_core** |
| New Lip monomial | overlap pressure ωv: coefficient ≈ 2.6e2 at k = 0 (INDICATIVE) — add to the Lip sum |
| IFACE-REG | REDUCED → item 2 (C_R,α with collar weight ϖ_k) + item 3 (adopt ϖ_k). No interface constant left |
| Wall G3 | curvature commutator ELIMINATED (exact disc multiplier); Hölder remainder PROVED in form with B_α; |R_n − κ₀| ≤ 2(|n|+1) INDICATIVE (certify); residual input = whole-plane C_R,α |
