# wall_LEMMA1_FIX.md — Lemma 1 with the wall handled rigorously (item wall-term-energy, Sept 25)
Mathematics only. The only computation was a few seconds of arithmetic on numbers already printed by tail_fieldsups.py.
No MORNING_RUNS entry was proposed (see §6).

Notation. D = R² \ B̄₁ (the full exterior domain, Γ = {r=1}). ν = 2/Re = 0.04, Ω = 0.38249. The orbit velocity is
U(t,x) = e₁ + w, with div U = 0 and U|_Γ = 0. L²_σ is the closure in L² of C_c^∞(D) divergence-free fields, and
V = closure of the same set in the norm ||∇·||. P is the Leray projector, with ||P||_{L²→L²} = 1.
Pointwise constants (sup over t and x ∈ D):
- U_∞ = sup|U|.
- G = sup|∇U| (operator norm).
- σ = sup λ_max(sym ∇U). In 2D, tr sym∇U = 0, so the eigenvalues are ±σ(x) with σ = ½√((∂₁U₁−∂₂U₂)² + (∂₂U₁+∂₁U₂)²).
- W = sup|ω_U|.
A subscript 0 (U₀, σ₀, W₀) means the same quantity for the mean flow alone.

## 1. Why the vorticity version is not a proof (the dropped term)
Pairing −νΔζ with ζ, or with ∂_tζ, leaves −ν∫_Γ ζ ∂_nζ (respectively −ν∫_Γ ∂_tζ ∂_nζ). In ψ–ω form with no-slip, ζ|_Γ is
not prescribed: ψ = ∂_nψ = 0 is imposed and the wall vorticity is fixed nonlocally (Quartapelle: ζ ⊥ harmonic functions).
On a no-slip wall ν∂_nζ = −∂_τ p, so the wall term equals ∫_Γ p ∂_τζ. That is unsigned.
**Option (ii) fails at the energy level.** A trace inequality controls ||ζ||_{L²(Γ)} by ||ζ||^{1/2}||∇ζ||^{1/2}. But ∂_nζ|_Γ
needs H^{3/2+} regularity, which the energy does not control. No explicit constant can close it without losing a
derivative. **So option (i) is the right one.** It is also the same statement in other words: the vorticity equation
with the Quartapelle constraint is equivalent to the velocity equation, and its natural energy is ||u||² = ||∇ψ||², not ||ζ||².

## 2. Lemma 1′ (velocity formulation, single harmonic k ≠ 0) — PROVED
Operator: L_k v = ikΩv + P(U₀·∇v + v·∇U₀) + νAv on L²_σ, where A is the Stokes operator with Dirichlet BC.
L_k v = f. Pair with v ∈ V ∩ D(A).
- The wall term ν∫_Γ v̄·∂_nv vanishes because v|_Γ = 0.
- The pressure drops out because v ∈ L²_σ.
- <U₀·∇v, v> is purely imaginary. U₀·∇ is skew because div U₀ = 0, U₀|_Γ = 0 and U₀ ∈ L^∞. This holds on C_c^∞ and extends by density.
- Write v = a + ib and M = ∇U₀. Then Re<v·∇U₀, v> = ∫(aᵀSa + bᵀSb) ≥ −σ₀||v||², where S = sym M.
  Im<v·∇U₀, v> = ∫aᵀ(M − Mᵀ)b. Since M − Mᵀ = ω_U J, this gives |Im| ≤ ½W₀||v||², using |a||b| ≤ ½(|a|² + |b|²) pointwise.
Real part:  ν||∇v||² ≤ σ₀||v||² + ||f|| ||v||.
Imag part:  kΩ||v||² ≤ ||f|| ||v|| + U₀||∇v|| ||v|| + ½W₀||v||².
Insert the real part, using √(x+y) ≤ √x + y/(2√x):
  **α_k := ||L_k⁻¹||_{L²_σ→L²_σ} ≤ c_α / (kΩ − Y_v),   Y_v = ½W₀ + U₀√(σ₀/ν),   c_α = 1 + U₀/(2√(σ₀ν))**
  **β_k := ||∇L_k⁻¹||_{L²_σ→L²} ≤ √((σ₀α_k² + α_k)/ν)**,   valid for kΩ > Y_v.
Surjectivity: the adjoint −ikΩ − U₀·∇ + (∇U₀)ᵀ + νA satisfies the same estimate with the same σ₀, W₀, U₀. So L_k is
invertible, not just injective. This replaces brec §1: there is no η, and G₀ is replaced by (σ₀ in the energy line, ½W₀ in the Imag line).

## 3. Lemma 1″ (time-dependent, ROUTE_B round 7) in velocity form — PROVED
QLQ v = f on the harmonics |k| ≥ k₀, with L v = ∂_tv + P(U(t)·∇v + v·∇U(t)) + νAv, T-periodic. Pair with ∂_tv. We have
<νAv, ∂_tv> = (ν/2) d/dt||∇v||², which integrates to 0 over a period. There is no wall term, because ∂_tv|_Γ = 0, and
no pressure term. Q commutes with ∂_t, so projections drop out of every pairing. Energy (pair with v; U·∇ is skew
pointwise in t):  ν||∇v||² ≤ σ||v||² + ||f|| ||v||  (norms in L²(0,T; L²)). With ||∂_tv|| ≥ k₀Ω||v||:
  **||(QLQ)⁻¹|| ≤ c_f / (k₀Ω − Y),   Y = G + U_∞√(σ/ν),   c_f = 1 + U_∞/(2√(σν)).**
Here the antisymmetric trick is NOT available, because <v·∇U, ∂_tv> is not a quadratic form in v. So the full G stays.

## 4. Norms in the ψ–ω code, and the functional setting for G₀ and g_m — PROVED
(a) For v ∈ V: ||v||_{L²} = ||∇ψ||_{L²}. Also **||∇v||_{L²} = ||ζ||_{L²} exactly**, because ||∇v||² = ||div v||² + ||curl v||²
    holds for H¹₀ fields with no boundary term. So β_k bounds the L² norm of the vorticity. X = {ψ: ∇ψ ∈ L², Δψ ∈ L²}.
(b) **Exterior Hardy inequality.** For v ∈ V, ||v/(r log r)||_{L²(D)} ≤ 2||∇v||_{L²} = 2||ζ||_{L²}. Proof: set s = log r,
    f(s,θ) = v. Then the 1D Hardy inequality ∫|f|²/s² ds ≤ 4∫|f_s|² ds holds because f(0) = 0, and ∫|∇v|² ≥ ∫∫|f_s|² ds dθ.
    This is the weighted space in which the no-slip Biot–Savart map K*: ζ ↦ v is bounded:
    **K*: L²(D) → L²(D; (r log r)⁻² dx) with norm ≤ 2**, and K*: L² → Ḣ¹ is an isometry.
    Without the weight it is false: when ∫ζ ≠ 0, v ~ x^⊥/|x|² ∉ L² near infinity, and log r is necessary in 2D.
(c) **In the velocity setting no K* is needed at all.** The coupling C_m v = P(u_m·∇v + v·∇u_m) satisfies
    ||C_m||_{V→L²} ≤ ||u_m||_∞ (on ∇v) + g_m (on v), with **g_m = sup|∇u_m|**: a multiplication operator, bounded by its sup, with P of norm 1.
    G₀ is replaced by σ₀ and ½W₀, which are also plain sups. The block-Neumann criterion of brec §2 is unchanged in form:
    θ(k) = Σ_{m≠0}(||u_m||_∞ β_{k−m} + g_m α_{k−m}).
(d) If the vorticity data norm is kept (brec's g_m on L²(ζ)), then by (b):
    |<(K*ζ)·∇ω_m, φ>| ≤ 2||ζ|| · sup_D|r log r ∇ω_m| · ||φ||, so **g_m^{vort} ≤ 2 sup_D r log r |∇ω_m|**.
    This is finite for m ≠ 0, since the harmonic wakes decay viscously like exp(−ν(mΩ)²x/U³·U²…). That last claim is an ESTIMATE, not proved.
    For m = 0 it is probably infinite: in the mean Gaussian wake |∇ω₀| ~ 1/(√ν·x), so r log r|∇ω₀| grows like log r.
    That is a further reason to drop the vorticity data norm.
(e) Data conversion. The code's residual r_ζ (vorticity equation) corresponds to f with curl f = r_ζ. Then
    ||Pf||_{L²} = sup_ψ <r_ζ, ψ>/||∇ψ|| ≤ **2||r·(1 + log r)·r_ζ||_{L²(D)}** (Hardy, with ψ gauged to 0 on Γ).
    So the NK residual must be measured with the weight 2r(1 + log r).

## 5. k₀ recomputed — ESTIMATES
Inputs are FD grid values of the old K=3 orbit (tail_fieldsups.py): U_∞ = 1.381, G(int) = 4.621, G_s = 3.099, sup|ω_wall| = 6.82, mean
sup|ω₀| = 6.797, mean sup|u₀| = 1.099, Σ||u_m||_∞ = 0.418, Σ g_m = 2Σ sup|∇u_j| = 0.262. At the wall ∇U is rank-one, so
G ≥ |ω_wall| and σ ≥ ½|ω_wall|. I use G = 6.82 and σ = 3.41 (lower bounds used as sups; the wall is under-resolved).
- **Time-dependent (Lemma 1″):** Y = 6.82 + 1.381·√(3.41/0.04) = 19.57 and c_f = 2.87. This gives **k₀ = 52**. Resolvent 9.0 / 1.96 / 0.85 at k = 52 / 55 / 60.
  This reproduces the tail-numbers figures, so those were in effect already velocity-form numbers. They now stand with a proved wall treatment.
- **Single harmonic (Lemma 1′):** σ₀ = 3.40, W₀ = 6.797, U₀ = 1.099 give Y_v = 3.40 + 10.13 = 13.53 and c_α = 2.49, so **validity k ≥ 36**.
  With brec's U₀ = 1.18: Y_v = 14.28, k ≥ 38. (brec had Y₀ = 12.2 and k > 32; the correct wall term raises it slightly.)
- **Block Neumann θ(k)** in velocity norms, using α at k−3: 45: 4.6 | 60: 1.7 | 80: 1.06 | 100: 0.82 | 150: 0.57 | 200: 0.46.
  So **k₁ ≈ 85–90**. brec's conclusion is unchanged: use Lemma 1″ for the tail and the Schur recursion below it.

## 6. Status
PROVED: §1 diagnosis; Lemmas 1′ and 1″ on the full exterior D, conditional on the sups U_∞, G, σ, W being rigorous; the ||∇v|| = ||ζ||
identity; the Hardy constant 2; the K* weighted boundedness; the data weight 2r(1 + log r).
ESTIMATED: every number in §5 (grid sups, wall lower bounds used as sups, R = 100 and nothing beyond it); decay of g_m^{vort} for m ≠ 0.
OPEN:
(1) Rigorous sups on the NK center, including r > 100.
(2) The truncated annulus with Oseen DtN at r = R adds unsigned outer terms: ν∫v·∂_rv, ∫p v·n, and ½∫(U·n)|v|², the last of which is negative on the inflow side.
    Lemma 1 is proved on D, not on the discrete truncated operator. Relating them needs the exterior truncation bound (audit N-items).
(3) The code's NK norms must be switched to L²_vel = ||∇ψ||, and the residual to the weight 2r(1 + log r).
MORNING_RUNS: no entry. No tiny run closes any of (1)–(3): the grid sups are not certificates.
