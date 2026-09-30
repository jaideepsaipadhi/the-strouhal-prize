# 247. Group A: potential completion of the f_σ column (W-sup, tail, η > 57); the pressure-transport piece of 𝒩 (Riesz slice identity); Z2_par and Y update

Parameters as 227/235: Re 65, ν = 2/65, D = 1.3635, R₀ = 200, ε₀ = 0.1550518, c_φ = 2.48069, a(η) = (1+νη²/2)^{−1/2}, γ = 3.6 (λ₀ 0.15), Z2_par = 1417, Z2 = 1440, b = 260 (DtN) / 69 (Neumann). W² = (1+r)(1+r−x) (uncapped, 200 §2).
Script: scratchpad `a247/comp247.py` (float + mpmath quad, 3 min single-thread; OMP_NUM_THREADS=1). Run: `cd a247; python3 comp247.py`. It reproduces the source-norm check 1031.83 (205/219).
Rigour: the bounds are proved by hand (§1.2 lemma). They are evaluated on a log-polar grid (r ∈ [R₀, 1e9], 120 × 400 points) with a 2% interpolation margin on the η-tail. So the numbers are **IND**, not arb.
Per-unit-ball rows from 235 §2: m = sup|μ_lin| ≤ 0.61125, m′ ≤ c₁(2t+1), c₁ = ε₀J_a/2√π = 0.15281.
New row: **m″ ≤ c₁(2t₂ + 2t + ½)**. It comes from 𝓑″ = 2ε∫Gf_ττ − 2ε∫Gf_τ + (ε/2)∫Gf, with t₂ := sup|f_ττ|/a. Like t, t₂ is a solution row: **POD/OPEN**, same family as δ_p/D_τ.

## 1. The completion. Status: construction **CLOSED** (exact Oseen); endpoint log **CLOSED** by rerouting; W-sup and tail constants **CLOSED (IND)** given (t, t₂); ψ_loc remainder **REDUCED**

### 1.1 Construction (exact)
The right completion of the scalar column is the Oseen force-column completion:

  U_σ := (u_σ, 0) + ∇ψ,  Δψ = −∂ₓu_σ,  p_σ := −∂ₓψ − ν∂ₓu_σ.

- div U_σ = 0.
- (∂ₓ − νΔ)U_σ + ∇p_σ = σδ_axis e₁ exactly: (∂ₓ − νΔ)∇ψ = ∇(∂ₓψ + ν∂ₓu_σ).
- So the completed column is **exact Oseen**, and it adds **no Z1 defect**. 227's ε_ell accounting is unchanged.
- ∇ψ = −R R_x u_σ (Riesz). The lateral part is R_yR_x u_σ, with symbol ≤ ½. That bound holds in L², not in W-sup, so it is used below only structurally.

Split ψ = ϕ + ψ_loc.
- **ϕ** is the line-source potential: ϕ = −(1/2π)∫q(s) log|z − s e₁| ds.
- The density is q = F′ on s ≥ R₀, because the slice mass is ∫∂ₓu_σ dy = Ψ′ = F′ exactly (227 §1.1).
- **ψ_loc** := −Δ^{−1}(∂ₓu_σ − qδ_axis) has zero slice mass and zero first y-moment at every x.
- Inside the wake, ∂_yψ_loc = v_σ + (q/2)sgn y + O(ν/x) =: v^dec. This is Gaussian-localised (erfc profile) and replaces 235's non-decaying v_σ.
- Outside the wake: the second moment is M₂ = ∂ₓ∫y²u_σ ≤ 2ν(F̄ + x|F′|) ≤ 4νS(m + m′). So |∇ψ_loc| ≲ M₂/(π|y|²) on the region the tail uses (|y| ≥ 6√(νx)). That is ≤ 1e-3·(m + m′)/√x there, below 3% of the ϕ rows. **REDUCED** (estimate, not in the script).

**Endpoint log singularity (new, found here).** If q(R₀) = F′(R₀) = 2S μ′(τ₀)/R₀ ≠ 0 (S := √(πν) = 0.31091), then ∂ₓϕ ~ (q(R₀)/2π) log|z − R₀e₁| at the ray's end. Since W(R₀,0) is finite, **sup W|∇ϕ| = ∞ as written.** μ′(τ₀) ≠ 0 in general.
- **Reroute.** Continue the density into the interior disc as a C² smootherstep ramp q = F′(R₀)χ((s − R₀ + ℓ_r)/ℓ_r) on [R₀ − ℓ_r, R₀], with ℓ_r = R₀/2. The maximum slope is (15/8)q(R₀)/ℓ_r.
- q is then continuous and Lipschitz, so there is no log.
- The ramp injects the flux c_r = q(R₀)ℓ_r/2 = S m′/2 (per ‖v‖) inside r < R₀. That is a **known column times μ′(τ₀)**, i.e. a linear functional of the unknown at the border. It goes to Q/A1 exactly like c_σ (227): a constant flux plus a harmonic exterior field with its source inside the disc.
- Its exterior field is included in the bounds below, through Q̄.
- The Q/A1 row entry itself, c_r = 7.1e-2·(2t+1)/3 per ‖v‖, is **REDUCED**: it enters the border 2×2 and is not computed there.

### 1.2 Lemma (pointwise bound; proved)
Notation:
- Q(s) := ∫_{R₀−ℓ_r}^s q, the cumulative flux, with Q(R₀ − ℓ_r) = 0 and |Q| ≤ Q̄ := 2Sm + c_r;
- |q(s)| ≤ 2Sm′/s and |q′(s)| ≤ 2S(m″ + m′)/s² on s ≥ R₀ (from F = 2Sμ(log s)).

For every z = (x, y):

  |∇ϕ(z)| ≤ min{ (Q̄/2π)·(π/2 − atan((s₀ − x)/|y|))/|y|,  min_L [ |q(x)|/2 + L·sup_{|s−x|≤L}|q′|/π + 2Q̄/(πL) ] },  s₀ = R₀ − ℓ_r, x − L ≥ s₀.

- The first entry is integration by parts against Q (the dipole form, |∂_sK| = |z − s|^{−2}).
- The second splits off a symmetric window. The constant part q(x) gives |∂_y| ≤ |q|/2 and ∂ₓ = 0 by symmetry. The Lipschitz remainder gives ≤ L sup|q′|/π. The far part is integrated by parts: two boundary terms plus the bulk, together ≤ 2Q̄/(πL).
- Neither form has a log, and the bound is scale-invariant at large r. That is the referee's O(√ν) behaviour.

### 1.3 Constants (IND, `comp247.py`)
| (t, t₂) | m′ | m″ | c_r | Q̄ | **C_W^ϕ = sup_{r≥R₀} W\|∇ϕ\|** (argmax) | ℓ_tot(6) = sup_x √x\|∇ϕ\| at η 6 | ℓ_tot(57) | 235's ℓ |
|---|---|---|---|---|---|---|---|---|
| (1, 1) | 0.4584 | 0.6877 | 0.0713 | 0.4514 | **0.1607** (r 336, θ 0.18) | 6.38e-2 | 2.12e-2 | 1.01e-2 |
| (1, 4) | 0.4584 | 1.6045 | 0.0713 | 0.4514 | 0.1644 | 7.05e-2 | 2.14e-2 | 1.01e-2 |
| (2.5, 2.5) | 0.9169 | 1.6045 | 0.1425 | 0.5226 | 0.1987 | 9.76e-2 | 2.49e-2 | 2.02e-2 |
| (2.5, 10) | 0.9169 | 3.8967 | 0.1425 | 0.5226 | 0.2078 | 1.14e-1 | 2.51e-2 | 2.02e-2 |
| (8.5, 8.5) | 2.7506 | 5.2721 | 0.4276 | 0.8077 | 0.3480 | 2.18e-1 | 3.90e-2 | 6.05e-2 |

- **C_W^ϕ is finite and O(√ν) (0.16 to 0.35 per ‖v‖).** This closes 235's "sup W|v_σ| = ∞" (IND). It is the X-row constant of the f_σ column's velocity part, i.e. the b0/membership entry under (T). ∇ϕ is irrotational, so it adds **nothing** to the W|ω| rows.
- It is dominated by the far-flux term 2Q̄/(πL), i.e. by m (the size of the flux itself), not by m′. So the completion row is only weakly t-dependent. This is the opposite of 235's lateral row.
- The argmax is at r ≈ 1.3–1.7R₀ just off the axis (θ ≈ 0.1–0.18). There the window must be short (x − L ≥ s₀), so 2Q̄/(πL) is largest. A larger ℓ_r lowers this but moves more flux (c_r) to the border.

### 1.4 Contribution to Z2, reading (C)
Tail η ∈ [6, 57]. Replace 235's lateral g_σ = ℓ by the completed field. Both components are now nonzero (∂ₓϕ enters |f_σ|), and |u| + |v| ≤ √2|∇ϕ|, so the source piece is 2c_φa·√2ℓ_tot(η). The Gaussian parts μG, μG′ are kept from 235. v^dec is Gaussian and is ≤ 1.2e-4 relative on η ≥ 6: dropped (noted).

| (t, t₂) | tail norm | **ΔZ2 σ×rest, tail** (was 235: 63.9 / 127.8 / 383.5 at t 1 / 2.5 / 8.5) | κ (core) | ΔZ2 core (ball scaling, 235 §3.2) |
|---|---|---|---|---|
| (1, 1) | 220.6 | **302.9** | 0.611 | 36.7 |
| (1, 4) | 225.7 | 310.0 | 0.611 | 36.7 |
| (2.5, 2.5) | 268.1 | 368.1 | 0.611 | 36.7 |
| (2.5, 10) | 274.3 | 376.7 | 0.611 | 36.7 |
| (8.5, 8.5) | 432.2 | 593.6 | 0.611 | 36.7 |

- 235's tail row was an **under**estimate at small t, by about 4.7× at t = 1. The dropped piece is the ∂ₓϕ far-flux term ~ Q̄/(πx) (both components, √2). It is not small because m = 0.611 is O(1) per ‖v‖.
- At t = 8.5 the new row (593.6) is 1.55× 235's 383.5. The completed field is **not** larger than the (infinite) uncompleted one; the change comes from the m-driven far term.
- Core: κ stays m = 0.611, since √2ℓ_tot/a + ℓ ≤ 0.35 on |η| ≤ 6 at every (t, t₂) listed. ΔZ2_core is 36.7 as in 235, still a **ball-scaling** bound (REDUCED).

**η > 57 tail.**
- Beyond 57 the rest×rest source is not in Z2_par's norm. It is handled by the skew kill (199 §5: uniform on η ≥ 31.6, max exponent −117.94).
- The σ×rest source there is ≤ 2c_φa·√2ℓ_tot. Its ratio to the rest envelope 2c_φa² is √2ℓ_tot/a ≤ √2·0.039·√(ν/2)·η·(1 + ν/η²)^{1/2} ≲ 7.6e-3·η at t = 8.5. That is polynomial in η (|∇ϕ| ≤ Q̄/2|y| gives ℓ_tot ~ 1/η for |y| ≳ x, so the ratio is bounded by O(η) everywhere).
- Hence the η > 57 σ×rest contribution is ≤ (skew-kill factor e^{−117.9}) × O(η_max) ≤ 1e-45: **negligible, REDUCED**. This holds provided the skew-kill lemma applies to any source dominated by (polynomial)×(rest envelope). That is how 199 §5 states it (kernel decay, not source shape), but I did not recheck it line by line.

**Z1.** Nothing new: the completed column is exact Oseen (§1.1), and its linear action is the φ-leak already in a (227 §1.4, structural).

## 2. The pressure-transport piece of 𝒩. Status: log divergence **removed** (Riesz slice identity, proved at symbol level); exterior μ_quad **REDUCED to 0 + two border scalars**; 235's |𝒩| ≤ 3.582 **superseded**

### 2.1 Riesz slice identity
Let T_ij be the time-averaged quadratic stress (Reynolds stresses of the k ≠ 0 modes included), and p_q := R_iR_j T_ij the whole-plane Poisson pressure: −Δp_q = ∂_i∂_jT_ij, so p̂_q = −ξ_iξ_jT̂_ij/|ξ|².
- On the slice mode ζ = 0 (∫dy) the symbol is ξ_iξ_j/|ξ|² → δ_i1δ_j1. The R_xR_y entry ξζ/|ξ|² ≤ ½ vanishes there, and R_yR_y does too.
- Hence, as distributions in x,

  **∫(T₁₁ + p_q)(x, y) dy = P(x),  with supp P̂ ⊂ {0}, i.e. P is a polynomial.**

- Needed: T(x,·) ∈ L¹(dy). Under the X rows, |u_iu_j| ≤ W^{−2} and W ≥ |y|/√2 at large |y|, so this holds.
- If x ↦ ∫T₁₁dy and x ↦ ∫p_q dy are bounded on x ≥ R₀, then P is constant.
- So the quadratic part of the integrated x-momentum is constant in x, and it **cancels** in 2√πμ = 𝓑(τ) − 𝓑(τ₀).

Consequences:
- No η-moment ∫η f g appears, so **there is no log divergence**. The pressure-transport term √ν e^{−τ}∂_τ∫ηfg of 218/235 comes from the y-momentum (Lamb-form) identity ∫p_q = −∫v² + ∂ₓ∫yuv. That identity drops the solenoidal remainder of ∂_iT_ij + ∂_jp_q, which is balanced by linear terms. Here it is not needed.
- The u² + v² bound |𝒩| ≤ 3.582 (235 §3.3) is not a bound on the exterior quadratic 𝒩 either. Under the identity that part is **identically constant**.

### 2.2 What remains (border subtraction, as in A_ROUND4 round 4c)
The true exterior pressure is p_q[T·1_{r≥R₀}] + p_h, where p_h is harmonic in r > R₀. p_h is fixed by the traces at r = R₀ and by the interior stress. Expand p_h = c₀ log r + Re Σ_{k≥1} c_k z^{−k}. Its slice integrals on x ≥ R₀ are:
- k ≥ 2: 0 (contour closure, O(y^{−2}));
- k = 1: π Re c₁, a constant, which cancels;
- **c₀ log r: ∂ₓ∫ = 2πc₀, which grows linearly.** So c₀ must vanish, or it is carried as a border moment. c₀ = (1/2π)∮_{R₀}∂_r(p − p_q) is one scalar linear functional of the border traces (the moment subtraction). It goes to Q/A1. **REDUCED** (row not computed).

**Decay lemma (OPEN, needed for "P constant").** Needed: sup_{x≥R₀}|∫p_q dy| < ∞. A sufficient condition is |p_q| ≤ C log(2+|y|)/(1+|y|)² slice-uniformly, and the X rows suggest this (T ≲ W^{−2}). It is not proved here. If only |∫p_q dy| ≤ C(1+x) holds, then P is affine and its slope is one more border scalar. Either way no η-moment enters.

Net: **ΔZ2_μq(exterior) = 0**, conditional on the decay lemma and on c₀ being routed to the border. 235's 9.0 / 17.1 / 112 is kept below only as the fallback if §2 is rejected.
- The f₂-part of μ is linear and unchanged.
- There is no μ_quad completion column, because μ_quad = 0.

## 3. Z2_par and the Y requirement (DtN: Y ≤ 6.68e-7·(1440/Z2)·(1−Z1)²(1−η); Neumann: 2.52e-6·(1440/Z2)(1−Z1)²)
Z2 = 1440 + ΔZ2_tail(§1.4) + ΔZ2_core 36.7 [+ 235 μ_q fallback]. σ×σ ≤ 1.5e-3 (235), not included.

| (t, t₂) | Z2 (§2 accepted) | **Y_max DtN** | factor vs 6.68e-7 | K_tr (Y_int 3.3e-7) | Neumann | Z2 (fallback, +μ_q) | Y DtN (fallback) |
|---|---|---|---|---|---|---|---|
| (1, 1) | **1780** | **5.41e-7** | 0.809 | 1.64 | 2.04e-6 | 1789 | 5.38e-7 |
| (1, 4) | 1787 | 5.38e-7 | 0.806 | 1.63 | 2.03e-6 | — | — |
| (2.5, 2.5) | 1845 | 5.21e-7 | 0.781 | 1.58 | 1.97e-6 | 1862 | 5.17e-7 |
| (2.5, 10) | 1853 | 5.19e-7 | 0.777 | 1.57 | 1.96e-6 | — | — |
| (8.5, 8.5) | 2070 | 4.65e-7 | 0.696 | 1.41 | 1.75e-6 | 2182 | 4.41e-7 |

- Against 235's (C) numbers (6.21e-7 / 5.93e-7 / 4.88e-7 at t = 1 / 2.5 / 8.5), the completion costs a further **13% / 12% / 5%**.
- The f_σ column now costs **19–30%** of the Y budget in total. C3's Y_int = 3.3e-7 still passes with K_tr ≤ 1.4–1.6.
- It is still not the binding item, but it is no longer "1–11%".
- The cost is m-driven (flux size), so it does not vanish at small t. The levers are:
  - ℓ_r (trades the argmax against the c_r border row);
  - a sharper far-flux bound that uses the sign structure of F′ (the lemma uses only |Q| ≤ Q̄);
  - (T) reading: if f_σ is counted in the total-field X rows, the tail row moves to b0 as C_W^ϕ ≈ 0.16–0.35 per ‖v‖ and leaves Z2.

## Summary
| item | status | key numbers |
|---|---|---|
| completion construction | **CLOSED** (exact Oseen: U = (u_σ,0) + ∇ψ, Δψ = −∂ₓu_σ, p = −∂ₓψ − ν∂ₓu_σ) | no Z1 defect; ∇ψ irrotational (no ω rows) |
| endpoint log at (R₀,0) | **new finding; CLOSED by reroute** | C² ramp on [R₀/2, R₀] inside the disc; flux c_r = S m′/2 = 7.1e-2 (t 1) → Q/A1 (row REDUCED) |
| sup W\|∇ϕ\| | **CLOSED (IND)** given (t, t₂); lemma proved | C_W^ϕ = 0.161 / 0.199 / 0.348 at t = t₂ = 1 / 2.5 / 8.5 |
| ψ_loc remainder | REDUCED | ≲ 3% of the ϕ rows on the tail (second-moment estimate) |
| ΔZ2 tail [6,57] (C) | **CLOSED (IND)** given (t, t₂) | 302.9 / 368.1 / 593.6 (235's 63.9 was an underestimate) |
| η > 57 tail | REDUCED (skew kill × polynomial ratio) | ≤ 1e-45 |
| core | REDUCED (ball scaling) | 36.7 |
| pressure transport / μ_quad | **log divergence removed**; exterior μ_quad = 0 **REDUCED** to the decay lemma (OPEN) and the border log-moment c₀ (→ Q/A1) | Riesz slice identity ∫(T₁₁ + p_q)dy = const; 235's \|𝒩\| ≤ 3.582 superseded |
| Z2, Y (DtN) | REDUCED (t, t₂ rows POD; IND grid) | Z2 = 1780 / 1845 / 2070; **Y ≤ 5.41e-7 / 5.21e-7 / 4.65e-7**·(1−Z1)²(1−η); Neumann 2.04e-6 / 1.97e-6 / 1.75e-6; K_tr ≤ 1.64 / 1.58 / 1.41 |

Remaining:
- the rows t and t₂ (POD);
- the decay lemma for ∫p_q dy;
- the c₀ and c_r border rows in the Q/A1 2×2;
- the ψ_loc estimate done properly;
- arb re-enclosure of the grid sup (the lemma is monotone in the pieces, so an interval grid is mechanical);
- the core Z2_00 rerun with f_σ.

## Referee 247/248/249
Checks: arithmetic re-done by hand; `pi1zk249_arb.py 5 600` rerun (all four modes certified, c₁ ≤ 12.885114 ± 1.4e-5, tail 8.675: reproduced); `comp247.py` read (ramp slope 15/8·q(R₀)/ℓ_r does enter the window sup, line 26).

**247.**
- (a) Completion: div U = 0 and (∂ₓ−νΔ)∇ψ + ∇p_σ = 0 are correct. "Exact Oseen" holds only relative to the equation u_σ itself satisfies. If u_σ is the parabolic (∂ₓ−ν∂_y²) column, the ν∂ₓ²u_σ defect is 227's ε_ell. The doc says so; the label "no Z1 defect" should read "no NEW Z1 defect". ACCEPT.
- (b) Endpoint log: the finding is correct. The reroute is correct: c_r = q(R₀)ℓ_r/2 = Sm′/2 = 0.0713, and Q̄ = 2Sm + c_r = 0.4514 checks. A C¹ ramp would already suffice, so C² is harmless.
- (c) Lemma §1.2: the window split and the IBP constant 2Q̄/(πL) (Q̄/πL from the boundary terms + Q̄/πL from the bulk) check out.
  - Gap: ψ_loc is defined via slice mass, and the slice mass is only matched for x ≥ R₀. Exterior points with x < R₀ (|y| large) are not covered by the "zero slice mass" statement. Minor: add it to the ψ_loc REDUCED item.
- (d) Z2 = 1440 + 302.9 + 36.7 = 1779.6 and Y = 6.68e-7·1440/1780 = 5.40e-7: both check. The 4.7× rise over 235 is plausible (m-driven far flux). Status CLOSED (IND) given (t, t₂) is fair.
- (e) Riesz slice identity: I checked the sign and the symbol. p̂_q(ξ,0) = −T̂₁₁(ξ,0), so ∫(T₁₁+p_q)dy has x-FT supported at 0. This is **correct**, and it does not contradict 218/235.
  - The Lamb-form identity holds for the TRUE pressure. Its extra ∂ₓ∫yT₁₂ / η-moment is balanced by the linear y-momentum terms; it is not a genuine quadratic source.
  - Two points must be stated:
    - (i) ∫ c₀ log r dy diverges. So the "∂ₓ∫ = 2πc₀" statement needs a regularised (differenced) slice. c₀ = 0 must be imposed or subtracted **before** slicing.
    - (ii) The decay lemma is correctly marked OPEN. ΔZ2_μq = 0 stays REDUCED; keep the fallback.
- Verdict 247: accepted as REDUCED/IND as labelled.

**248.**
- (a) Putting M[f₀[x̄]] in A†'s tail block is legitimate: A† is any injective bounded operator. But "Z1 contribution 0 by construction" holds for the **diagonal tail block only**. The following are Z1 terms and are not accounted:
  - core↔tail coupling of M[f₀] across the η_b interface;
  - the cut-off commutator with the drift b∂_η;
  - the boundary datum at |η| = η_b fed by the core.
  Demand: an off-diagonal row. Status: REDUCED, not FIXED.
- (b) Numbers check:
  - B_tail/B_lin = 3.40;
  - skew −117.1 + 2·9.49 = −98.1 and −117.1 + 2·34.08 = −48.9;
  - κ_d = e₀B₀ (0.0943; 1.64 with 6.42·3.62 = 23.24);
  - εβ∂_τd ≤ 1.140·E₀.
  The missed ∂_τΨ term is real. The E₀ row is correctly OPEN.
- (c) C_mv = (1.70854 + 0.44664·(4/3)·1.68241)e^{1.25} = 9.460 checks. The 3.0 value reproduces 8.465. The latent defect is **confirmed**: 199's plateau |η| ≤ 3 does not reach η_b = 5.58, so 199's b0 used 8.465 where 9.851 was needed. It is still covered by 2.03e4.
- (d) B_lin scales linearly with C_mv (1.1176 = 3882.5/3474), which is consistent. The C_g threshold (2 lnB < 133.9 − 1 − ln 58.6 → 64.41) checks. C_g is IND.

**249.**
- The reduction is correct:
  - the Leray single-valued q gives ψ₀ ≡ 0 on [1,20];
  - the tail bound h_m ≤ (r/20)^m and 200/(m+1) ≤ ρ_b²/m both verified;
  - modes are orthogonal, so sup_m is legitimate.
- c_z = 12.8852 is **CLOSED** (arb reproduced).
- K*: the float sweep is REDUCED, and the doc correctly flags that c₁/T1–T3 are C¹-cut values.
- 105 diff: consistent with the doc. Cosmetic issue: the §4 insert splices into a bold sentence (the "**…restricted to |k| < K.** **[v55 …**" run-on); fix the markup.
- The Y_e slots of z_K remain OPEN, as stated.
