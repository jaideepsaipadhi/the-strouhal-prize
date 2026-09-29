# WTL.md: weighted tail lemma (item "weighted-tail-lemma", prefix wtl_)

Addresses NK_ASSEMBLY.md gaps G1, G2 and G4. All work is by hand. The only code is wtl_consts.py, which evaluates closed-form constants and one 2D quadrature in about 1 s; it does no solve.
**No MORNING_RUNS entry is proposed.** No small run is certain to close what remains (see §6).
Tags: [PROVED], [PROVED given X], [INDICATIVE], [MISSING].

Notation:
- Domain D = {0.5 ≤ r ≤ R = 100}, with cylinder radius 0.5 (assumed: diameter 1, so ν = 1/Re).
- s := r − x₁ ∈ [0, 2r]. W = √(1+r)·√(1+s).
- Tail unknown: the vorticity ω, in ψ–ω form. There is no pressure. See §2 for why the velocity form is abandoned.

## 1. The weight and its logarithmic gradient [PROVED]
- ∇W/W = ½(∇r/(1+r) + ∇s/(1+s)).
  - |∇r| = 1, and |∇s| = √(2s/r).
  - max_s √(2s/r)/(1+s) is attained at s = 1, which gives 1/√(2r).
  - Hence **|∇W/W| ≤ g(r) := ½(1/(1+r) + 1/√(2r))**, and |∇log W³| ≤ 3g(r).
- On all of D: sup |∇log W³| ≤ 3g(0.5) = **2.5**. This is NOT small near the cylinder, and it is the key obstruction for the plain W³ weight (§3).
- **Capped tail weight.** V := max(W, W_c)³, with W_c² := (1+r₋)(1+2r₋).
  - W² ≤ (1+r)(1+2r), so {W ≥ W_c} ⊂ {r ≥ r₋}.
  - Hence γ := ess sup |∇V/V| ≤ 3g(r₋), and ∇V = 0 on {W < W_c}.
  - V is Lipschitz. Only ∇V ∈ L^∞ is used below: every identity is in weak H¹ form, so ΔV, which is a measure on {W = W_c}, never appears.
  - V ≥ W³ everywhere, and V = W³ on {W ≥ W_c}. The cylinder lies in {W < W_c} as soon as W_c > √3, so V is constant (= W_c³) near the cylinder.
  - The choice r₋ = 0.5 gives V = W³ exactly, with γ = 2.5.

## 2. Weighted tail norm (G1 and G4)
For the time-periodic tail ω (harmonics |k| ≥ k₀, all spatial modes), with L² taken over D × period:

  ‖ω‖_t := ‖Vω‖ + ‖V∇ω‖ + ν‖V∇ω‖_{graph}, where the graph part is ‖VΔω‖ controlled through the equation (§3, step 4).

- This is exactly the weighted-L² analogue of the s-norm rows: sup W³|ω_k| and sup W³|∇ω_k| for k ≠ 0.
- Why vorticity and not velocity: in the velocity form, pairing with V²∂_t v leaves ⟨p, ∇V²·∂_t v⟩ ≠ 0, a pressure commutator with no available bound. The ψ–ω tail has no pressure.

## 3. Weighted Lemma 1 (tail coercivity)
Tail equation: ∂_tω + U(t)·∇ω + Kω − νΔω = f.
- U = x̄ velocity, with sup_{t,x} |U| =: U∞ (1.18 indicative).
- Kω := u_ω·∇Ω̄ is the Biot–Savart coupling term.
- Pairings are in L²(D × period). X := ‖Vω‖, Y := ‖V∇ω‖, T := ‖V∂_tω‖, F := ‖Vf‖.

**Step 1: ∂_t-pairing with V²∂_tω.**
- ν⟨∇ω, ∇(V²∂_tω)⟩ = (ν/2)·d/dt‖V∇ω‖² + 2ν⟨V∇ω, (∇V/V)·V∂_tω⟩.
- The first term integrates to 0 over a period.
- The advection term is NOT integrated by parts: |⟨VU·∇ω, V∂_tω⟩| ≤ U∞·Y·T. So there is no advective commutator.
- Result: **T ≤ F + (U∞ + 2νγ)·Y + κ_K·X**, where κ_K := ‖VKV⁻¹‖_{L²→L²}.

**Step 2: energy pairing with V²ω (real part).**
- ν⟨∇ω, ∇(V²ω)⟩ = νY² + 2ν⟨V∇ω, (∇V/V)Vω⟩ ≥ νY² − 2νγXY.
- Re⟨U·∇ω, V²ω⟩ = −∫(U·∇log V)|Vω|² + (boundary flux) ≤ γ_U·X², with γ_U := sup|U·∇log V| ≤ U∞γ.
- Result: **νY² − 2νγXY ≤ Γ·X² + F·X**, where Γ := γ_U + κ_K.
- Hence Y ≤ Λ·X + F/(2νσ), with σ := √(γ² + Γ/ν) and Λ := γ + σ.

**Step 3: tail frequency.** V is time-independent. For |k| ≥ k₀, Parseval gives T ≥ k₀Ω·X. Combining:

  **(k₀Ω − Y₀ʷ)·X ≤ (1 + (U∞ + 2νγ)/(2νσ))·F**, with **Y₀ʷ := (U∞ + 2νγ)·Λ + κ_K**.

Therefore, with μʷ := k₀Ω − Y₀ʷ > 0:
- ‖Vω‖ ≤ d_X·‖Vf‖, where d_X = (1 + (U∞ + 2νγ)/(2νσ))/μʷ;
- ‖V∇ω‖ ≤ Λ·d_X·F + F/(2νσ).

For γ = 0 this reduces to the unweighted Lemma 1: Y₀ = U∞·√(Γ/ν) + κ_K.

**Step 4: graph part (G4).**
- From the equation: ν‖VΔω‖ ≤ F + T + U∞·Y + κ_K·X.
- The weighted H² row, with 2D elliptic commutator [V, Δ] = 2∇V·∇ + ΔV, is taken in weak form: ‖V∇²ω‖ is not needed, because X₀ carries only ∇ω.
- Hence: **‖𝓛₀𝒟⁻¹‖_{L²_V} ≤ 1 + (1 + U∞Λ + κ_K)·d_X + U∞/(2νσ)** (explicit). [PROVED given κ_K and the boundary sign (B)]
- This settles G4 **inside L²_V**. The "not bounded H¹ → sup-Y" issue of G4 is moved entirely into the embedding E_ts^fin of §4.

**Hypothesis (B) [MISSING].** The boundary terms at r = R must be non-positive after multiplication by V².
- The advective flux ½∫(U·n)|Vω|² is ≥ 0 on outflow. On inflow it needs ω = 0 or a bound.
- The viscous term ν∫∂_rω·V²ω̄ has no pointwise sign. This is the G7 issue (DtN rows under the weight) and is shared with the finite block.
- At the cylinder V is constant, so the terms there are identical to the unweighted Lemma 1.

**The cost of the weight [INDICATIVE].**
- Calibration: unweighted √(Γ₀/ν) = 8.1 and Y₀ = 12.8, as in ROUTE_B docs. γ_U ≤ U∞γ is added to Γ.
- Values from wtl_consts.py:

| r₋ | γ | Y₀ʷ (ν = 0.02) | k₀ needed | Y₀ʷ (ν = 0.0433) | k₀ needed | W_c³ |
|---|---|---|---|---|---|---|
| 0.5 (pure W³) | 2.50 | 25.4 | 67 | 23.3 | 61 | 1.8 |
| 5 | 0.72 | 16.7 | 44 | 15.7 | 41 | 536 |
| 10 | 0.47 | 15.4 | 41 | 14.6 | 39 | 3.5e3 |
| 20 | 0.31 | 14.5 | 38–39 | 14.0 | 37 | 2.5e4 |
| 50 | 0.18 | 13.8 | 37 | 13.5 | 36 | 3.7e5 |

- **Verdict: the plain W³ tail weight (G1's "cheap" fix) is NOT cheap.** Near the cylinder, |∇log W³| = 2.5 raises Y₀ from 12.8 to about 25, so k₀ goes from 36 to about 67.
- With the capped weight V (r₋ ≈ 10–20), k₀ rises only to 37–41. The price is moved into the embedding constants, which grow like W_c³.
- (The ν-calibration inconsistency in the docs is noted: √(2.84/0.02) = 11.9, not 8.1. Both ν are shown.)

## 4. Embeddings, per harmonic (G1 and G2) [PROVED, with explicit constants]
**(s → t), G2.** For a field h with sup W³|h| ≤ S:
- ‖Vh‖_{L²(D)} ≤ S·‖V/W³‖_{L²(D)} ≤ S·E_st.
- E_st := (π(R² − 0.25) + W_c⁶·I₆)^{1/2}, where I₆ := ∫_D W⁻⁶ dA = **0.49092** (quadrature, 1e-10 absolute tolerance).
- The same constant applies to the ∇ row. Over harmonics, ℓ¹_ρ → ℓ²: Σ_k‖·_k‖² ≤ (sup_k ρ^{−|k|})²(Σ ρ^{|k|}·)².
- E_st = 177 (pure W³), 415 (r₋ = 5), 2.5e3 (r₋ = 10), 1.8e4 (r₋ = 20).

**(t → s): there is NO embedding** from weighted H¹ into weighted sup in 2D (H¹ ⊄ L^∞; for ∇ω, one would need H^{2+}).
- An embedding exists only on the finite (P) space, i.e. in the direction ℬ needs. For g ∈ span{P-modes}, N_fin := number of spatial modes per harmonic:
  - sup W³|g| ≤ (W_max³/W_c³)·√(N_fin/λ_min(G_M))·‖Vg‖ =: E_ts^fin·‖Vg‖.
  - G_M is the L²(D) Gram matrix of the spatial basis, and W_max³ = ((1+R)(1+2R))^{3/2} = 2.8925e6.
  - W_max³/W_c³ = 1.6e6 (pure W³), 5.4e3 (r₋ = 5), 8.2e2 (r₋ = 10), 1.1e2 (r₋ = 20).
- λ_min(G_M) is a closed-form Chebyshev×Fourier Gram quantity. [MISSING: its number. It is a finite formula, not a solve.]

## 5. b, c and θ
- x̄ has harmonics |j| ≤ K. ℬ (tail k → finite l = k − j) and 𝒞 (finite l → tail l + j) are supported on the band B := {k₀ − K ≤ l < k₀} × {m ≤ M}, plus the spatial cut m > M.
- Wiener factors ρ^{∓j} cancel in the product b·c, consistent with θ being κ-invariant.

Formulas, in L²_V on the tail:
- **b ≤ E_ts^fin·ρ^{k₀}·Σ_{1≤j≤K} ( sup|ū_j|·1 + sup(V|∇ω̄_j|)·C_P/W_c³ )·(1 + Λ)**, with C_P ≤ R/j₀,₁ = 41.6 for the Biot–Savart map ‖u‖ ≤ C_P‖ω‖.
- **c ≤ E_st·Σ_{1≤j≤K} ρ^{−(k₀−j)}·( sup|ū_j|·(1+ρ⁻¹) + sup(W³|∇ω̄_j|)/W_min³·C_P )** + (spatial part: x̄ coefficients beyond M − N_x̄, super-geometric).
- **θ = a·b·c·d < 1**, with d = d_X·(1 + Λ) + 1/(2νσ).

**NEW STRUCTURAL GAP G9 (found here; it contradicts NK_ASSEMBLY §2 line 50).**
- 𝒞 is NOT "super-geometrically small" across the HARMONIC cut. The coupling from l = k₀ − 1 to k₀ goes through x̄₁, which is O(|ū₁|) ≈ 0.2–0.4.
- The super-geometric smallness holds only for the SPATIAL cut m > M.
- Hence b·c = O(|ū₁|²·Λ²·E_ts^fin·E_st) ≫ 1, and θ = a·b·c·d with a ≈ 75 **cannot be < 1 in the scalar Schur form**. This is true even without embeddings (pure L²: ≈ 75·(0.37·8)²·1 ≈ 650).

Remedy (mathematics, not yet executed): replace a by the band block of the finite inverse.
- Since ℬ writes only into B and 𝒞 reads only from B: **θ = ‖𝒟⁻¹𝒞·P_B𝒜⁻¹P_B·ℬ‖ ≤ a_B·b·c·d**, with a_B := ‖P_B𝒜⁻¹P_B‖.
- Take a_B in L²_V directly. Then E_st and E_ts^fin drop out of the loop entirely.
- a_B is the part of the finite certificate's inverse on K harmonics × M modes. It can be bounded from the same LU as a row/column block.
- With a Lemma-1-like behaviour a_B ≈ 1/(k₁Ω − Y₀ʷ) at the cut, closure needs k₁Ω − Y₀ʷ ≳ β := |Ũ|∞Λ (the cross-cut coupling). The indicative requirement is k₁ ≈ 45–60.
- This is [MISSING]: it needs the band inverse certified, and possibly a buffer of harmonics beyond k₀.

## 6. Status
- PROVED:
  - the |∇W/W| bound, and the capped-weight construction;
  - weighted Lemma 1 in vorticity form with explicit Y₀ʷ and d_X [given κ_K and (B)];
  - the graph-norm bound (G4 inside L²_V);
  - E_st with I₆ = 0.49092;
  - the t → s non-embedding and the finite-space E_ts^fin formula;
  - the b and c formulas.
- INDICATIVE: every table number (U∞, Λ₀, ū_j come from the FD orbit or the ROUTE docs; the ν convention is ambiguous).
- MISSING:
  - κ_K (weighted Biot–Savart coupling) replacing the velocity-form G_s. Y₀ = 12.8 was derived in the velocity form and must be re-derived in the vorticity form;
  - hypothesis (B) = G7;
  - λ_min(G_M);
  - **G9: the scalar Schur closure fails. It needs the band inverse a_B (in L²_V) and probably k₁ > k₀.**
- No computation is proposed: none is certain to close G9 or (B). The x̄ inputs need the spectral orbit, which does not exist yet.
