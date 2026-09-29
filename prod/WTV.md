# WTV.md: the wall term in the vorticity-form tail lemma (item "wall-term-vorticity", prefix wtv_)

All work is by hand. The only computation was a <1 s evaluation of the closed-form constants in §4, from the inputs quoted in WTL.md and SCHUR_TIMECUT.md. No wtv_ code file was written.
**No MORNING_RUNS entry is proposed.** Nothing in this note needs a run to close. The remaining numbers are base-orbit sup constants, which need the verified orbit first.
Tags: [PROVED], [PROVED mod (B)], [INDICATIVE], [MISSING].

Notation follows WTL.md:
- D = {0.5 ≤ r ≤ R}, Γ = {r = 0.5}.
- Tail equation: ∂_tω + U·∇ω + u·∇Ω − νΔω = f, with u = ∇^⊥ψ, −Δψ = ω, and ψ = ∂_nψ = 0 on Γ.
- U and Ω are the base-orbit velocity and vorticity at time t. The tail has harmonics |k| ≥ k₀.
- V = max(W, W_c)³, and γ = ess sup|∇V/V|.
- (B) is the outer-boundary hypothesis at r = R, which is unchanged here.

## 1. Route (a) is impossible: no k-uniform bound on the wall term [PROVED]
Wall term: J(ω) := ν Re∫_Γ V² ω̄ ∂_nω, with n the outward normal of D (so n = −e_r on Γ). V = W_c³ on Γ.

**Claim.** No bound of the form |J| ≤ θ·νY² + C·X² with θ < 1 and C independent of k holds on the admissible class. Any valid C must satisfy C ≥ (1−θ)·kΩ·(1 − o(1)).

**Proof.**
- Take the m = 0 (radial) mode. For m = 0, the wall conditions ψ(½) = ψ′(½) = 0 are just initial data for ψ″ + ψ′/r = −ω. So every ω is admissible at the wall.
- If the outer row forces zero circulation, add a far-field correction of size O(1/a). It changes X² and Y² by a relative o(1) and leaves J unchanged.
- Choose ω_a = χ(r)·e^{−λ(r−½)}, with λ = (1+i)a, a = √(kΩ/2ν), and χ a fixed cutoff with χ = 1 near Γ. This is the Stokes-layer profile at harmonic k.
- Then, with V constant near the wall:
  - J = πν·W_c⁶·Re λ = πνW_c⁶·a;
  - Y² = ‖V∇ω‖² = πW_c⁶·|λ|²/(2a)·(1+O(1/a)) = πW_c⁶·a·(1+O(1/a));
  - X² = πW_c⁶/(2a)·(1+O(1/a)).
- So J/(νY²) → 1. Moreover Re⟨−νΔω, V²ω⟩ = νY² − J = o(νY²): the Stokes layer has **zero** vorticity-form coercivity.
- The claimed inequality would need (1−θ)πνW_c⁶a ≤ C·πW_c⁶/(2a). That gives C ≥ 2ν(1−θ)a² = (1−θ)kΩ. ∎

**Step-1 analogue.** The wall term there is ν Re∫_Γ V² ∂_tω̄ ∂_nω. On ω_a it equals πνW_c⁶·kΩ·a, which is √(νkΩ)·T·Y·(1+o(1)). It grows with k relative to T·Y.

**Consequences.**
- No trace or Biot–Savart argument that uses only X and Y can do better.
- A matching upper bound would also need ∂_nω in H^{−1/2}(Γ), which means ‖Δω‖ (graph norm), which is O(T/ν).
- Even if such a bound held, the k-gain degrades to kΩ ≳ U∞√(kΩ/ν), which gives k₀ ≳ U∞²/(νΩ) ≈ 180 at ν = 0.02.
- **Route (a) is abandoned.**

## 2. Route (b): hybrid estimate with no wall term and no pressure [PROVED mod (B)]
Take r₋ > 0.5, so that W_c > √3 ≥ sup_Γ W. Set η := V − W_c³ ≥ 0. Then:
- η is Lipschitz, and η = 0 on {W ≤ W_c}, which is a neighbourhood of Γ;
- |∇η| = |∇V| ≤ γV = γ(η + W_c³) on supp η;
- V ≤ η + W_c³.

Unknown quantities:
- a = ‖u‖, b = ‖ω‖, T_u = ‖∂_t u‖;
- X_η = ‖ηω‖, Y_η = ‖η∇ω‖;
- Z := ‖(∇η)ω‖ ≤ γX_η + ζ, with ζ := γW_c³·b.

All norms are L²(D × period). For the forcing:
- f_* := sup ⟨f, ψ⟩/‖∇ψ‖. This dual norm satisfies f_* ≤ C_P^{(B)}·‖f‖ (see §3).
- F_η := ‖ηf‖.

Base-orbit constants (WTL/SCHUR notation):
- U∞ = sup|U|;
- G_s = sup max(0, −λ_min(sym∇U));
- s = sup|∇U|;
- k_η := sup_{t,x} η|∇Ω| (new; finite on D).

**Key identities.** Let φ ∈ {ψ, ∂_tψ, Hψ}, where H is the time Hilbert transform. Each such φ satisfies φ = ∂_nφ = 0 on Γ. For ω ∈ H¹ with Δω ∈ L², apply Green's formula twice:
- ⟨−Δω, φ⟩ = ⟨ω, −Δφ⟩;
- the Γ terms ∫(ω∂_nφ − φ∂_nω) vanish exactly.

For the advective part:
- U·∇ω + u·∇Ω = curl(U·∇u + u·∇U), and ⟨curl g, φ⟩ = ⟨g, ∇^⊥φ⟩.
- So the ψ-level pairings ARE the velocity-form pairings. There is no pressure term, because the curl annihilates gradients, and no wall term.
- The Kω term is absorbed into ⟨u·∇U, ·⟩. **κ_K is not needed.**

**(E1) ψ-pairing, energy:** νb² ≤ G_s·a² + f_*·a. Hence b ≤ β·a + c₁·f_*, with β = √(G_s/ν) and c₁ = 1/(2√(G_sν)).

**(T1) ∂_tψ-pairing** (this is WTL Step 1 at velocity level):
- The viscous term gives (ν/2)·d/dt‖ω‖², which integrates to 0 over a period.
- This gives T_u ≤ f_* + U∞·b + s·a (using ‖∇u‖ = ‖ω‖ for u = 0 on Γ, mod (B)).
- With T_u ≥ k₀Ω·a: **(k₀Ω − Y₀^vel)·a ≤ (1 + U∞c₁)·f_***, where **Y₀^vel := U∞√(G_s/ν) + s**.
- This is exactly the unweighted velocity Lemma 1, now justified in ψ–ω variables.

**(E2) η²ω-pairing.** η vanishes near Γ, so there is no wall term:
- νY_η² ≤ 2νY_η·Z + U∞·X_η·Z + k_η·a·X_η + F_η·X_η.
- Hence Y_η ≤ Λ·X_η + 2ζ + √(X_η·σ_s/ν), with Λ = γ + √(γ² + U∞γ/ν) and σ_s := U∞ζ + k_η·a + F_η.
- The inequality √((γX+ζ)² + cX²) ≤ √(γ² + c)·X + ζ is used.

**(H2) replaces the ∂_t-pairing at the ω level.** The ∂_t-pairing would need ‖(∇η)∂_tω‖ on the transition band, which nothing controls. Instead pair with −η²Hω, where H is the time Hilbert transform. H is unitary and commutes with time-independent spatial operators, and Re⟨∂_tω, −η²Hω⟩ = Ω·Σ|k|·‖ηω_k‖² ≥ k₀Ω·X_η². This gives:
- k₀Ω·X_η² ≤ νY_η² + 2νY_η·Z + U∞·Y_η·X_η + k_η·a·X_η + F_η·X_η.
- Insert (E2): k₀Ω·X_η² ≤ 4νY_η·Z + U∞·X_η·Z + U∞·Y_η·X_η + 2k_η·a·X_η + 2F_η·X_η.

**Result (triangular).** Collect the X_η² coefficients, and use Young with any ε > 0 on the X_η^{3/2} terms:
- (k₀Ω − Y₀^η − ε)·X_η² ≤ p·X_η + q, where p and q are explicit linear and quadratic forms in (ζ, k_η·a, F_η).
- **Y₀^η := U∞(Λ + γ) + 4νγΛ.**

The velocity level (E1/T1) does not involve η, so the system is lower-triangular:
- a and b come first from f_*;
- then ζ and k_η·a are sources for X_η and Y_η.

**The closure condition is k₀Ω > max(Y₀^vel, Y₀^η).** Recovering the WTL norm: ‖Vω‖ ≤ X_η + W_c³·b, and ‖V∇ω‖ ≤ Y_η + W_c³·‖∇ω‖_{supp∇η}. On the {W ≤ W_c} part, ∇ω enters only through the graph row (Step 4, below).

**Graph row (WTL Step 4) under the hybrid.**
- ν‖ηΔω‖ ≤ F_η + ‖η∂_tω‖ + U∞Y_η + k_η·a. The term ‖η∂_tω‖ is read directly from the equation and is not needed as an input.
- Near Γ, ∇ω and Δω are controlled only through the equation row, as for the finite block. The tail norm near the wall is therefore the velocity H¹ norm plus the graph norm. This is a norm change from WTL's ‖V∇ω‖ on {W < W_c}, and it must be carried into the a_B / embedding bookkeeping of WTL §5. [MISSING there, not here]

## 3. κ_K = ‖VKV⁻¹‖, where Kω = u_ω·∇Ω [reduction PROVED; number MISSING]
- **In the hybrid, κ_K is not used** (§2). Its roles are taken by:
  - s and G_s at the velocity level;
  - k_η = sup η|∇Ω|, which enters only lower-order source terms, so it affects d_X but not k₀.
- For WTL's original scheme:
  - |Kω| ≤ |∇Ω|·|u| gives ‖VKω‖ ≤ sup(V|∇Ω|)·‖u‖.
  - ‖u‖ ≤ C_P^{(B)}·‖ω‖ ≤ C_P^{(B)}·W_c⁻³·‖Vω‖.
  - Hence **κ_K ≤ C_P^{(B)}·sup_{t,x}(V|∇Ω|)/W_c³**.
- C_P^{(B)} is the L² Biot–Savart (Poincaré) constant, with ‖u‖² = ⟨ψ, ω⟩ ≤ ‖ψ‖‖ω‖.
  - WTL's R/j₀,₁ = 41.6 is valid only if ψ = 0 at r = R as well.
  - With ψ free at R (DtN), the mixed Dirichlet–Neumann annulus gives a larger constant, of order R·√(ln(2R)/2) ≈ 160 [INDICATIVE].
- **This cannot be reduced to WBS.md.** WBS bounds a weighted SUP constant from N₃ = sup W³|ω|, and L²_V does not embed into that (WTL §4, t→s).
- On {W < W_c} the factor V/W_c³ = 1, so κ_K ≥ C_P·sup_wall|∇Ω|. The boundary-layer gradient |∇Ω| is O(10–50) [INDICATIVE, not read from data]. That makes κ_K ≳ 10³, far above Y₀ ≈ 13.
- **Conclusion:** the κ_K route is not viable, and the hybrid removes it.

## 4. Change to Y₀ʷ and k₀ [formulas PROVED; numbers INDICATIVE]
- Inputs: U∞ = 1.18, G_s = 2.84, s = 3.175, Ω = 0.38249.
- These are grid maxima of the mean flow, not sup_t, and not verified.
- The ν convention is still unresolved: 0.02 for radius 0.5 and Re = 50; 0.04 in SCHUR/FF_CONSTANTS.

| r₋ | γ | Y₀^η (ν=0.02) | Y₀^η (ν=0.04) | WTL Y₀ʷ (ν=0.02, needed κ_K) |
|---|---|---|---|---|
| 0.5 (not allowed: needs r₋ > 0.5) | 2.50 | 23.5 | 21.0 | 25.4 |
| 5 | 0.72 | 9.9 | 7.8 | 16.7 |
| 10 | 0.47 | 7.6 | 5.9 | 15.4 |
| 20 | 0.31 | 5.9 | 4.5 | 14.5 |

Velocity level:
- Y₀^vel = U∞√(G_s/ν) + s = **17.24** at ν = 0.02, giving k₀ = 46.
- Y₀^vel = **13.118** at ν = 0.04, giving k₀ = 35 (this reproduces SCHUR_TIMECUT).

**New k₀ = ⌈max(Y₀^vel, Y₀^η)/Ω⌉.**
- For any r₋ ≥ 5, Y₀^η < Y₀^vel, so **the weight costs nothing in k₀**.
- k₀ = 35 (ν = 0.04) or 46 (ν = 0.02). This is the unweighted velocity value.
- This replaces WTL's 37–44, which also relied on the undetermined κ_K.
- At r₋ ≤ 0.5 there is no hybrid: the wall sits in supp∇V.

**Replacement for WTL's Y₀ʷ:** Y₀ʷ ← max(U∞√(G_s/ν) + s, U∞(Λ+γ) + 4νγΛ), with Λ = γ + √(γ² + U∞γ/ν).

## 5. Status
- **PROVED:**
  - §1 negative result: the Stokes-layer family shows the vorticity-form wall term has no k-uniform bound in X and Y, and zero coercivity. This settles (a).
  - §2 hybrid lemma: every wall term vanishes identically, and there is no pressure and no κ_K. The closure condition k₀Ω > max(Y₀^vel, Y₀^η) is explicit.
  - The WTL (B′) gap is closed modulo (B) at r = R, which is unchanged.
- **PROVED reduction:** κ_K ≤ C_P^{(B)}·sup(V|∇Ω|)/W_c³. It is not reducible to WBS, and it is not needed.
- **INDICATIVE:**
  - all table numbers (unverified inputs, ν convention);
  - C_P^{(B)} ≈ 160;
  - the size of the wall |∇Ω|.
- **MISSING:**
  - (B) at r = R;
  - the verified sup_t constants U∞, G_s, s, k_η;
  - the explicit p and q of §2 written out numerically (straightforward);
  - propagating the near-wall norm change (velocity H¹ + graph) into WTL §5's a_B and embeddings, i.e. G9.
- Standing rule: no computation is handed over. No small run closes any of the MISSING items: they need the verified orbit, or they are mathematics.
