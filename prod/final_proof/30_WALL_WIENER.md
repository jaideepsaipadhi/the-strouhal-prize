# 30 — Wall drift in the Wiener layer class (02 v7 List I #1) and the wall trace constant / wall block of ‖A‖ (List I #2)

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-27g, 2026-09-28 (39–40)). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. W3 IBP sign: 39's 'Erratum E1' against this file is **WITHDRAWN**. This file uses g = −∇·F (l.94) and its line is correct in that convention; 39 used g = ∇·F.
> 2. §6.1 'cannot be Neumann-summed in ANY sup-weighted class' is a **structural argument** against the specific schemes tried (common weight, two-weight, δ-cut), not a PROVED impossibility theorem. The real obstruction is the Péclet/derivative loss (U itself is bounded).
> 3. §7.3 / table row #2: the ‖A‖ budget is **4.68e3** (after 31), not 4.07e3.

2026-09-27. Re = 65, ν = 2/65, Ω ∈ [0.42, 0.52]; worst case Ω = 0.42 unless stated. α = ¾, B_α = 8.81880913 (21, C-R).
Inputs: 02 v7, REFEREE_LOG 27d/27e, 25 §2 §4, 21 §3, 20 §3.2 §4.4, 16 §5, 19, 26.
New scripts (sandbox, each < 60 s):
- `cert/wall_wiener_q.py [Ω]` — checks Lemmas W2–W3 against exact complex Bessel K; evaluates the loop kernels and the thresholds (§2–§5). About 35 s. Float: INDICATIVE.
- `cert/wall_trace_A.py [Ω]` — the wall trace constant and the d½ wall block (§7). About 15 s. Float, except M₁ which is also evaluated in arb.
- `cert/tau_wiener.py ORBIT N Np K [ρ]` — the x̄-datum ‖τ‖_{A(θ,t)} from a spec_core state (§5.3). Needs the converged orbit, so it is a pod job.

Labels: PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE / OPEN. No other file was edited.

## 0. Verdict

| item | result | label |
|---|---|---|
| τ, the wall shear, is the **wall vorticity** ω̄(1,θ,t); ‖τ‖_{A,ρ} = Σ_{j,m}ρ^{\|j\|}\|ω̄̂_{j,m}(1)\| in the **physical angle θ**, not the grid angle φ | exact | PROVED (§1) |
| (a) Mode-by-mode layer response to y·f and y²·f data. Four lemmas: the slip-moment identity; an energy identity Re(κ₀²/R_n) ≥ 0, which gives \|K_n(κ₀r)/K_n(κ₀)\| ≤ r^{−\|n\|} and \|1 − E_n\| ≤ Q_n; the dual Dirichlet solution; rotation-equivariant whole-plane mode bounds. **No CZ, Hölder or Bernstein step anywhere in the loop.** | all formulas PROVED | PROVED (§2) |
| (b) Coupling across (k,n) through τ̂_{j,m}. It is a Wiener convolution. The shifted index enters only as 1/(\|k′\|Ω), where k′ = k − j is the **source** harmonic. This is uniform over the output k, which the §3 table checks for k/k′ ∈ [0.026, 115]. Small \|k′\| never occurs inside the tail loop | structure PROVED; kernel sup INDICATIVE | §3 |
| (c) Remainders. The u_r part costs ‖∂_θτ‖_{A,ρ}, with coefficient ≈ 10.2/s_K. The O(y²) profile remainder costs C₂^A, the Wiener sup of ∂_r²u_θ on 1 ≤ r ≤ R₁. **There is no curvature remainder**, because the model is the exact disc model and only 1/r ≤ 1 is used | PROVED form; coefficients INDICATIVE | §4 |
| (d) **q(K) ≤ [4.36‖τ‖_{A,ρ} + (10.2/s_K)‖∂_θτ‖_{A,ρ} + (6.4/s_K)C₂^A + (16.5/s_K²)C₂,₁^A]/(KΩ)**, with s_K = √(KΩ/ν). The 4.36 splits as 2.4521 = 3π/(√2e) (exact, the trace part) plus ≤ 1.91 (the Dirichlet part, float sup). k_w(q ≤ ½) = **41 / 100 / 198 / 392** for ‖τ‖_A = 2 / 5 / 10 / 20 | formula PROVED; constants INDICATIVE | §5 |
| (e) The core (\|k\| < k_w) must deliver two wall-class numbers, 𝔄_w and 𝔅_w. With them the core–tail wall couplings are explicit Z₀ entries. **The free near-wall field cannot be iterated in any sup-weighted class** (moment hierarchy, §6.1). The tail free inverse must therefore carry the drift (L₁ of 19), and the layer loop alone is Neumann-summed inside A | PROVED (structure); one cross constant OPEN | §6 |
| **#2** Wall trace constant, now in the Wiener/tangential class. S_L ≤ (νs)⁻¹[162·[W²G]_α + 556·sup W²\|G\|] at k = 26, nearly k-uniform. **The d½ wall block is 3.5e3·[W²G]_α + 1.2e4·sup W²\|G\|**, i.e. **3.9e4** at θ = 0.0892 and **1.8e4** at θ = 0.19. This replaces 25 §2's 3.7e6 (×95–200 lower). It is still the binding interior block (‖A‖ budget ≈ 4.07e3) | formulas PROVED; numbers INDICATIVE | §7 | **[RC-28: budget 4.68e3]**
| ‖τ‖_A from the orbit files present in the sandbox | **unusable.** orbit65_N40_Np49_K3.npy carries Re = 50 in its header and non-decaying harmonics; the ffseed file has ω = 0 at the wall. The datum must come from the N72/K8 orbit: pod command in §5.3 | — |

**Bottom line.**
- #1 is closed for the **layer loop**: q(K) ∝ ‖τ‖_A/(KΩ), with an explicit near-4 constant and no ℓ^{−α} loss. 25's Γ_slip was a route cost, as the referee said.
- Whether k_w ≤ K_GP holds depends on ‖τ‖_A, which is not yet known. If ‖τ‖_A ≲ 14, then k_w(½) ≤ 287. The sup of the mean wall vorticity alone is probably ~5–15 at Re 65, and the Wiener norm is larger than the sup, so **G = 2.2 (13 §7) should not be used as a proxy.**
- #2 gains two orders of magnitude, but the wall block still exceeds the ‖A‖ budget by ×4–10. Its largest piece is identified: the n = ±1 dipole moment of far data (§7.3).

---

## 1. Setting [PROVED]

**Harmonics.** Harmonic k ≠ 0 has λ = ikΩ, s := |κ₀| = √(|k|Ω/ν) = 1/ℓ_k and κ₀ = s e^{±iπ/4}. Also |λ| = νs². Layer modes are g_{k,n}(r) := K_{|n|}(κ₀r)/K_{|n|}(κ₀), and R_n := κ₀K_{|n|}(κ₀)/K_{|n|−1}(κ₀). The layer field is ω_L = Σ_{k,n} a_{k,n}g_{k,n}(r)e^{inθ+ikΩt}, with a_{k,n} = β_{k,n}R_n (16 §5.1).

**Norms.**
- The wall rows see the layer only through d½: |k|^{1/2}sup W|ω_{L,k}| ≤ √6·|k|^{1/2}S_{L,k}, where S_{L,k} := Σ_n|a_{k,n}|.
  - c_L = √6 = sup_{r=1}W. Here W²(r,θ) ≤ (1+r)(1+2r) is log-concave in r with slope 0.58 at r = 1, and 21 §3.4 gives the decay e^{−(√2/3)sy}; so the sup sits at y = 0 once (√2/3)s > 0.58.
  - This replaces 20 §3.2's INDICATIVE c_L ≈ 2.45 by a PROVED value.
- The **layer norm** is 𝔖 := Σ_k ρ^{|k|}|k|^{1/2}S_{L,k}. It dominates the layer's d½ contribution, up to √6.

**The shear datum.** At a no-slip wall u = 0, so ω = ∂_ru_θ + u_θ/r − ∂_θu_r/r = ∂_ru_θ. Hence the wall shear is **τ(θ,t) = ω̄(1,θ,t)**.
- Near the wall, with y = r − 1: u_θ = τy + ρ_θ, where |ρ̂_{θ;j,m}(r)| ≤ ½c2_{j,m}y² and c2_{j,m} := sup_{1≤r≤R₁}|∂_r²û_{θ;j,m}|.
- From ψ = ∫_1^r u_θ (with ψ(1) = 0) and u_r = −r⁻¹∂_θψ: |û_{r;j,m}| ≤ |m|(|τ̂_{j,m}|y²/2 + c2_{j,m}y³/6).
- **Orbit data:**
  - ‖τ‖_{A,ρ} := Σρ^{|j|}|τ̂_{j,m}|;
  - ‖∂_θτ‖_{A,ρ} := Σρ^{|j|}|m||τ̂_{j,m}|;
  - C₂^A := Σρ^{|j|}c2_{j,m};
  - C₂,₁^A := Σρ^{|j|}|m|c2_{j,m}.

  All Fourier coefficients are in θ. spec_core's φ has θ = φ − a₀ sin φ with a₀ = 0.75 at ξ = 0, so φ-coefficients are **not** admissible (§5.3).

**The loop.**
- A layer ω_L′ of harmonic k′ carries amplitudes a′. Its drift defect is d = −∇·F with F = Uω_L′, which vanishes at r = 1.
- The free re-solve is ω_d = 𝒢_k∗d (whole plane, drift-free).
- ω_d violates no-slip. Its slip generates the new layer amplitudes a_{k,n} = R_nβ^d_n.
- The loop map is 𝒯: a′ ↦ a. This is exactly the route of REF 27e: "S_L → F → ω_d → β^d → S_L′, measured mode by mode". §6 explains why only this loop, and not the free field, may be iterated.

## 2. (a) Mode-by-mode lemmas [PROVED]

**W1 (slip-moment identity).** Let ω_f be a whole-plane field with stream function ψ_f (regular at 0, decaying), and β_n := −(∂_r + |n|)ψ̂_{f,n}(1). Then:
- β_n = −∫_1^∞ ω̂_{f,n}(r) r^{1−|n|} dr for n ≠ 0;
- β₀ = −ψ̂′_{f,0}(1) = −(2π)⁻¹∫_{r<1}ω_f dx.

*Proof.* Apply Green's identity on r > 1 against the decaying harmonic r^{−|n|}. The boundary term at ∞ is O(r^{−2|n|}). For n = 0, use Stokes on the disc. ∎

Consistency check: with ∫_1^∞ g_n r^{1−|n|}dr = K_{|n|−1}(κ₀)/(κ₀K_{|n|}(κ₀)) = 1/R_n (from (r^{1−n}K_{n−1}(κ₀r))′ = −κ₀r^{1−n}K_n(κ₀r)), the free field plus the layer a_n = R_nβ_n has zero moment, which is the no-slip condition.

**W2 (energy identity).** For every n ≥ 0 and every κ₀ with κ₀² ∈ iℝ∖0:

  κ₀²/R_n(κ₀) + |n| = P + κ₀²Q,  with P ≥ |n| and Q > 0.

Hence **Re(κ₀²/R_n(w)) ≥ 0 on the whole ray w = κ₀t, t ≥ 1.**

*Proof.* Let f = K_n(κ₀r). Multiply (rf′)′ = (κ₀²r + n²/r)f by f̄ and integrate over [1, ∞). This gives −f′(1)/f(1) = P + κ₀²Q, with P = ∫(r|f′|² + n²|f|²/r)/|f(1)|² and Q = ∫r|f|²/|f(1)|².
- AM–GM: r|f′|² + n²|f|²/r ≥ 2n|f′||f| ≥ −n(|f|²)′, so P ≥ n.
- The recurrence identity gives −f′(1)/f(1) = κ₀²/R_n + n.
- Since κ₀² is imaginary, the real part is P − n. ∎

Consequences, with E_n(r) := r^{|n|}g_n(r), for which E_n′/E_n = −κ₀²r/R_n(κ₀r):
- **|E_n| ≤ 1**, i.e. **|g_n(r)| ≤ r^{−|n|}**. This is new; 21 §3.4 gave only e^{−(√2/3)sy}.
- **|1 − E_n(r)| ≤ Q_n(y) := s²∫_1^r t dt/ρ_n(t)**, where ρ_n(t) is a lower bound for |R_n(κ₀t)|:
  - for |n| ≥ 1, ρ_n(t) = |n| − 1 + (√2/3)st. This is 21 (b′), C-R for n ≤ 7 and PROVED for n ≥ 7.
  - for n = 0, ρ₀(t) = s²t²/(st + 4), from R₀ = w²/R₁ and |R₁ − w| ≤ 4.
  - Both are in closed form.
- Checked against exact complex K (scipy kve, s ∈ [3.9, 200], n ≤ 500): max |E| = 1.000 and max |1−E|/Q = 0.982.

**W3 (dual Dirichlet solution; layer amplitude from the data).** Set D_n(r) := r^{−|n|} − g_n(r) = r^{−|n|}(1 − E_n). Then Φ := D_n/λ solves L_{k,n}Φ = r^{−|n|} with Φ(1) = 0, where L_{k,n} = λ − ν(∂_r² + r⁻¹∂_r − n²/r²).

Split the whole-plane ω_f on r > 1 as p + ω̂_{f,n}(1)g_n, with p the Dirichlet solution. Self-adjointness in r dr then gives, for data g on r > 1 and n ≠ 0:

  **a_n = −(R_n/λ)∫_1^∞ ĝ_n D_n r dr − ω̂_{f,n}(1).**

For flux data g = −∇·F, integrate by parts. The boundary term vanishes because D_n(1) = 0, so F need **not** vanish at the wall; this matters for #2. The result is

  ∫ĝ_nD_n r dr = ∫ rF̂_{r,n}D_n′ dr − in∫F̂_{θ,n}D_n dr.

Also |D_n| ≤ Dm_n := r^{−|n|}min(2, Q_n), and |D_n′| ≤ Dpm_n := (|n|/r)Dm_n + min(e^{−(√2/3)sy}, r^{−|n|})·s²r/ρ_n(r). Float check: ratio ≤ 0.984. And |R_n| ≤ s + 2|n| + 2 (21; check ratio 0.988).

**W4 (rotation-equivariant whole-plane mode bounds).** 𝒢_k commutes with rotations, so the mode-n part of 𝒢_k∇·F is 𝒢_k∇·F^{(n)}. Here F^{(n)} is the mode-n part of F, in polar components, and |F^{(n)}(x)| = |F̂_n(r)|. Hence:
- |ω̂_{f,n}(r)| ≤ (π/(νs))·sup_r|F̂_n(r)|, using ‖∇G_λ‖₁ = π/(νs) (21);
- for the vector potential, |(𝒢F^{(n)})| ≤ (2/(νs²))sup|F̂_n|.

The conjugated mass is **∫|∇G_λ|e^{c|z|} = (2/(νs))M₁(√2c/s)**, where M₁(c) = ∫_0^∞uK₁(u)e^{cu}du = (pF)′|_{p=−c} and F(p) = arccos p/√(1−p²). It is closed form and arb-evaluated in the script; M₁(0) = π/2.

**W5 (y-weights of the input layer).** Here b′ := (√2/3)s′, and 21 §3.4 gives |g_{k′,n′}| ≤ e^{−b′y}. The sups are:
- sup y e^{−b′y} = 3/(√2e s′) = **0.7805/s′**;
- sup y²e^{−b′y} = 2.437/s′²;
- sup y³e^{−b′y} = 12.84/s′³.

**Proposition A (the radial resolvent on y·f and y²·f data, in the wall-row norm).** Data enter from harmonic k′ through a unit τ̂_{j,m} and a unit layer amplitude a′_{n′}. The θ-flux is F_θ = y·g_{k′,n′} and the r-flux is F_r = |m|(y²/2)·g_{k′,n′}. The output layer amplitude at (k, n = n′+m) is then bounded by

- θ part: **K^θ(n) = (π/(νs))·0.7805/s′ + ((s+2|n|+2)/(νs²))·|n|∫_0^∞ y e^{−b′y}Dm_n dy**
- r part (per |m|): **K^r(n) = (π/(νs))·1.2185/s′² + ((s+2|n|+2)/(νs²))∫_0^∞(1+y)(y²/2)e^{−b′y}Dpm_n dy**

For n = 0, use W1 (disc circulation) and W4: K(0) ≤ 2(1+2/s)(0.7805/s′ + 1.2185|m|/s′²)/(νs). This is below the n ≠ 0 trace term for every s ≥ 3.83.

The first term of each line is the trace term −ω̂_{f,n}(1). The second is the Dirichlet term of W3. PROVED.

## 3. (b) Coupling over (k,n) and the shifted index

**Wiener convolution [PROVED].** The flux mode n collects Σ_{m}τ̂_{j,m}·(the n′ = n−m layer). So

  S_{L,k} ≤ Σ_{j,m,n′}|τ̂_{j,m}||a′_{k−j,n′}|·[K^θ(n) + |m|K^r(n)],

and taking sup_n under the sum:

  S_{L,k} ≤ Σ_j [sup_n K^θ·‖τ_j‖_A + sup_n K^r·‖∂_θτ_j‖_A]·S_{L,k−j}.

**Weights.** In 𝔖, ρ^{|k|} ≤ ρ^{|j|}ρ^{|k′|}, and the output/input weight ratio is (|k|/|k′|)^{1/2} = s/s′. Normalise c := νss′K. Each contribution to the 𝔖-norm of 𝒯 is then

  **(s/s′)·K = c(s,s′)/(νs′²) = c(s,s′)/(|k′|Ω)**, with k′ = k − j the **source** harmonic.

So the shifted-index question reduces to one check: **is c(s,s′) bounded uniformly in the output s at fixed s′?** Table (Ω = 0.42; c_θ multiplies ‖τ‖_A, c_r·s′ multiplies ‖∂_θτ‖_A/s′):

| k \ k′ | 26 | 100 | 287 | 1000 |
|---|---|---|---|---|
| 26 | 4.357 / 9.87 | 3.892 / 10.14 | 3.384 / 9.06 | 2.931 / 7.20 |
| 100 | 4.232 / 7.76 | 4.198 / 9.09 | 3.905 / 9.55 | 3.366 / 8.71 |
| 287 | 4.016 / 6.61 | 4.169 / 7.75 | 4.132 / 8.78 | 3.784 / 9.26 |
| 1000 | 3.817 / 5.87 | 3.958 / 6.48 | 4.098 / 7.36 | 4.088 / 8.57 |
| 3000 | 3.721 / 5.58 | 3.785 / 5.84 | 3.917 / 6.36 | 4.085 / 7.41 |

**sup c_θ = 4.357** (at k = k′ = 26) and **sup c_r·s′ = 10.14**. Of c_θ, 2.4521 is the exact trace part; the rest (≤ 1.91) is the Dirichlet part.

Both directions are uniform:
- **Wide input, fine output (k ≫ k′).** The Dirichlet term is set by D ≈ 2 for y ≫ ℓ_k. That gives c_D ~ s′(s+2n)n/s·∫y e^{−b′y}·2e^{−ny} ≲ 1 at n ≈ b′, bounded as s/s′ → ∞.
- **Narrow input, coarse output (k′ ≫ k).** Q_n ≈ s²y/(n + 0.47s) takes over and c decays like s/s′.

That the sup is attained near k = k′ is INDICATIVE: float quadrature on the grid above plus these two asymptotic regimes. It is arb-certifiable, being 1-D elementary integrands with a sup over n handled by monotone tails; that run was not done.

**Small |k+j| [PROVED as structure].** Inside the tail loop both k and k′ have |·| ≥ k_w, so 1/|k′| ≤ 1/k_w. Opposite signs of k and k′ are harmless, because every bound uses only |κ₀|. A source |k′| < k_w is a **core** field; it never enters 𝒯 and is the core→tail entry of §6.2. There is no j = 0 exception: τ̂_{0,m} (steady shear) is included.

## 4. (c) Remainders [PROVED form; coefficients INDICATIVE]

- **u_r (normal velocity).** u_r = −r⁻¹∂_θψ = O(|m|τ̂y²). It costs ‖∂_θτ‖_{A,ρ} with the kernel K^r. Its trace part is **3.828|m|/s′**, relative to 2.452 for the θ part. By incompressibility this term is of the same order as the shear term when |m| ~ s′. It is small for the physically relevant |m| ≪ s′ (s′ = 18.8 at k′ = 26, 62.6 at 287).
- **O(y²) profile.** Replacing τy by ½c2y² in F_θ and |m|τy²/2 by |m|c2y³/6 in F_r gives the coefficients c₂θ ≤ 6.40/s′ (multiplying C₂^A) and c₂r ≤ 16.4/s′² (multiplying C₂,₁^A). The orbit sups are C₂^A = Σρ^{|j|}sup_{1≤r≤R₁}|∂_r²û_{θ;j,m}| and C₂,₁^A (the same with |m|).
- **r > R₁.** The input layer there is ≤ e^{−99b′} ≤ e^{−1.8e3} at k′ ≥ 26, times sup_{r>R₁}|U| (≤ 1 + N(v̄)). Negligible, and stated explicitly.
- **Curvature.** None. The model is the exact disc layer (Bessel K, R_n); D_n, Q_n and E_n are exact disc objects. The only geometric step is 1/r ≤ 1 in u_r and in the θ-derivative (in/r). The flat symbol √(κ₀²+n²) is never used.

## 5. (d) Neumann condition, k_w, and the datum

### 5.1 The condition [formula PROVED, constants INDICATIVE]

  **q(K) := ‖𝒯‖_{𝔖, |k|,|k′| ≥ K} ≤ [c_θ*‖τ‖_{A,ρ} + (c_r*/s_K)‖∂_θτ‖_{A,ρ} + (c_{2θ}*/s_K)C₂^A + (c_{2r}*/s_K²)C₂,₁^A] / (KΩ),**

with c_θ* = 4.36, c_r* = 10.2, c_{2θ}* = 6.4, c_{2r}* = 16.5 and s_K = √(KΩ/ν). The kernels decrease slowly in s′, so K is the binding source index, and **k_w(q_t) := min{K : q(K) ≤ q_t}**. The leading term gives

  **k_w ≈ ⌈4.36·‖τ‖_{A,ρ}/(q_tΩ)⌉ · (1 + 2.34·m̄/s_{k_w}),**  with m̄ := ‖∂_θτ‖_A/‖τ‖_A.

### 5.2 Numbers (Ω = 0.42; θ part, with c recomputed at k_w)

| ‖τ‖_{A,ρ} | 2 | 5 | 10 | 20 |
|---|---|---|---|---|
| k_w (q ≤ ½) | 41 | 100 | 198 | 392 |
| k_w (q ≤ 1) | 21 | 51 | 100 | 198 |
| q at K = 287 | 0.069 | 0.172 | 0.344 | 0.688 |

Corrections to the table:
- The r-part adds a fraction 2.34m̄/s_K. At K = 100 (s = 37) that is +6% per unit m̄.
- The C₂ terms add ≲ 1.5C₂^A/(s_K·‖τ‖) relative.

Other Ω: q ∝ 1/Ω times the mild s-dependence of c, so Ω = 0.42 is the worst end.

Comparison with 25 §3's Γ = 0 column. The honest constant is 4.36, not 2.451: the Dirichlet part adds ≤ 1.91 to the exact trace part. So k_w ≈ 1.8× the 25/REF 27e estimate "⌈4.9‖τ‖_A/Ω⌉·…", which used 2.451·2 = 4.9 at q = ½. For q = ½ the correct factor is 8.7‖τ‖_A/Ω.

### 5.3 How to bound ‖τ‖_{A,ρ} rigorously from x̄ [route PROVED; value OPEN]
- τ = ω̄ at ξ = 0, which is `om[:,0,:]` in spec_core (E2 = 1 there).
- The θ-coefficients are not the φ-coefficients. **Rigorous bound:** Cauchy–Schwarz with Σ_{m≠0}m⁻² = π²/3 gives
  ‖τ_j‖_{A_θ} ≤ |τ̂_{j,0}| + (π/√3)‖∂_θτ_j‖_{L²(dθ/2π)},
  and ‖∂_θτ_j‖² = (2π)⁻¹∫|∂_φτ_j|²/(1 − a₀cos φ) dφ.
  - |∂_φτ_j|² is a trig polynomial.
  - 1/(1 − a₀cos φ) = (1−a₀²)^{−1/2}Σ_m r₀^{|m|}e^{imφ} with r₀ = (1 − √(1−a₀²))/a₀.
  - So the integral is an exact, absolutely convergent series, arb-evaluable from the stored coefficients.
  - For ‖∂_θτ‖_A, apply the same argument to ∂_θ²τ.
  - |τ̂_{j,0}| = |(2π)⁻¹∫τ_j(1 − a₀cos φ)dφ| is exact.
- C₂^A is obtained the same way from ∂_ξ² of the Chebyshev series (∂_r = e^{−ξ}∂_ξ).
- `cert/tau_wiener.py` computes the float θ-Wiener sums, the Sobolev bound and sup|τ|.
- **Pod:** `cd /workspace/orbit65v5 && python3 /root/cyl/prod/final_proof/cert/tau_wiener.py orbit65v5_FF2_N72_K8.npy 72 ${NP} 8` (Np as stored).
- **Sandbox files are unusable.** orbit65_N40_Np49_K3.npy has header Re = 50 and Ω = 0.388; its wall harmonics j = 2, 3 exceed j = 1, which is unphysical and suggests a pre-v5 layout. Its output (‖τ‖_A = 110, sup 19) is **not** evidence either way. orbit65v5_ffseed_D_N24_K3.npy has ω ≡ 0 at the wall (seed).

## 6. (e) Core–tail structure and Z₀

### 6.1 Why only the layer loop is iterated [PROVED]
Could the free correction ω_d (and its drift) also be Neumann-summed in some sup-weighted class? Multiplication by y is unbounded in any weighted-sup class N_w(ω) = sup w|ω|:
- a common weight cancels;
- a two-weight scheme (e^{ηy} → e^{η′y}, with η′ < η) loses ε = η − η′ per step, at a cost of 1/(eε);
- so the m-th iterate costs Π1/ε_i with Σε_i < η, which grows super-geometrically.

Cutting the drift at y ≤ δ makes the loop close only with q ∝ δ/ℓ_k; with δ = O(1) this is the C_osc-Péclet obstruction that sets K_GP (19).

Hence the free near-wall field must be solved by a drift-inclusive free inverse: L₁ of 19 for |k| ≥ K_GP, or the resolved core below. The layer loop is closed because its input is always an exact Bessel layer, so the y factor pairs with e^{−b′y} (W5) and never with the output.

**Tail wall block of A.** A_t g := L₁⁻¹Eg + 𝓛(I − 𝒯)⁻¹𝔰(L₁⁻¹Eg), where 𝔰 is the slip functional (W1, W3) and 𝓛 the layer map. This is well defined for q(K_GP) < 1, and ‖(I−𝒯)⁻¹‖_𝔖 ≤ 1/(1−q).

§2–§5 bound 𝒯 with the drift-free 𝒢 in the re-solve. The true loop uses L₁. The difference 𝒯 − 𝒯₀ = 𝔰(𝒢B L₁⁻¹d), with B = ∇·(U·), is **second order**, O(q·q̂_GP) times a trace ratio. **Its constant is OPEN.** It needs the slip of a non-rotation-invariant solve, i.e. the §7 trace constant applied to the localized flux Uω₁ with ω₁ = L₁⁻¹d.

### 6.2 Core ↔ tail wall entries [formulas PROVED; the core numbers are what it must deliver]
Split A = A_c ⊕ A_t by |k| < k_c := K_GP versus ≥ K_GP, and note k_w ≤ K_GP is required. The near-wall drift B_w adds the following to Z₀ = ‖I − A DF(x̄)‖:

1. **tail layer → core rows**, Z_tc ≤ 𝔄_w·‖τ‖_{A,ρ}·0.7805·ℓ_{K_GP}·(1/√6)·(1 − q)⁻¹·Γ_t.
   - 𝔄_w := sup{‖A_c∇·F‖_X : ‖F‖_w ≤ 1} is the **core inverse on the wall-flux class**, with ‖F‖_w := Σ_{k,n}ρ^{|k|}sup_y|F̂_{k,n}(y)|/y.
   - Γ_t is the tail wall trace ratio (§7).
   - **The core must deliver 𝔄_w.** For a spectral core it is a dual computation: the rows' adjoint test functions φ, through Σ_n sup_y y|∂φ̂_n|. That is cheap once A_c is certified.
   - Measuring this data in Y instead costs [W²F]_α ~ ℓ^{−α}·sup. Numerically that is ≈ 23‖τ‖ at K = 287 (INDICATIVE), which does not close. **𝔄_w must be computed, not bounded through ‖A_c‖_Y.**
2. **core near-wall field → tail layers**, Z_ct ≤ Σ_{k≥K_GP} c(s_k, s_{k′})/(|k′|Ω)·‖τ‖_{A,ρ}·𝔅_w, with |k′| < K_GP.
   - 𝔅_w := sup_{‖x‖≤1}Σ_{k′,n′}ρ^{|k′|}|k′|^{1/2}sup_y e^{b_{k′}y}|ω̂_{k′,n′}(y)| over the **layer part** of the core's wall field.
   - The core's non-layer near-wall field enters as the standard interior coupling of 20 §3.5 / 14 R8, not as a wall term.
   - Note the source index: 1/|k′| ≥ 1/K_GP, so this block is **not** small by k_w. Its smallness must come from ρ^{|j|} with |j| ≥ K_GP − |k′|, or from 𝔅_w. **The core must deliver 𝔅_w and the ρ it certifies.**
3. **tail–tail**: 0 at first order (Neumann-summed); second order as in §6.1 (OPEN constant).

## 7. #2 — wall trace constant and wall block in the tangential class

### 7.1 Formulas [PROVED]
Data are the Y1 slots at harmonic k (15/18). The parametrix free part is ω_f = 𝒢_k(Eg) (20 §1). The layer amplitudes follow from W1 and W3:

- **Flux slot** (g = ∇·G; S := sup W²|G|, H := [W²G]_α), n ≠ 0:
  a_n = −(R_n/λ)[∫rĜ_{r,n}D_n′ − in∫Ĝ_{θ,n}D_n]dr − ω̂_{f,n}(1).
  For n = 0, |a₀| ≤ |R₀|·|(2π)⁻¹∮(𝒢EG)·n| ≤ (s+2)S/(νs²), using W² ≥ 2 on r ≥ 1.
- **Trace term, without CZ, E_α or ℓ^{−α}.** Rotation equivariance of 𝒢 gives
  [ω_f(1,·)]_{α,θ} ≤ ∫|∇G_λ(x−x′)|h(|x′|)dx′,
  where h(r) := sup_φ|EG_pol(r,θ+φ) − EG_pol(r,θ)|/|φ|^α is a **tangential** seminorm. Kelvin reflection preserves θ, so E costs nothing here.
  - For G: h(r) ≤ r^α(H + 3.42S)/(1+r). The chord is ≤ r|φ|; W² ≥ 1 + r; and |∇W^{−2}| ≤ 3.42 W^{−3}, used crudely.
  - Localise with e^{−(r−1)} (c = 1) and use W4's conjugated mass.
  - Bernstein then gives Σ_{n≠0}|ω̂_{f,n}(1)| ≤ B_α(νs)⁻¹M₁(√2/s)(H + 3.42S).
- **Dirichlet term.** Per circle, Σ_{n≠0}|Ĝ_n(r)| ≤ B_αh(r). So the term is ≤ B_α∫ sup_n[w_n^θ + w_n^r](r)·h(r)dr, where w^θ_n = |R_n|n·Dm_n/(νs²) and w^r_n = |R_n|r·Dpm_n/(νs²).
- **Pointwise slot** (S_f = sup W²|f|, no Hölder part in Y).
  - The trace uses Lipschitz interpolation, [ω_f]_α ≤ (2 sup)^{1−α}Lip^α = 1.668·S_f s^{−5/4}/ν.
  - The Dirichlet term uses Cauchy–Schwarz plus Parseval per circle (no Bernstein).
- **d½ row:** |k|^{1/2}·√6·S_L, with |k|^{1/2}/(νs) = 1/√(νΩ). **The row is k-uniform for flux data and decays like s^{−1/4} for f data.**

### 7.2 Numbers (Ω = 0.42) [INDICATIVE, float quadrature]

| k | trace (per H) | Dirichlet (per H) | S-coef. | **d½ block: ·H** | **·S** | f slot (·S_f) |
|---|---|---|---|---|---|---|
| 26 | 15.3 | 147.0 | 556 | **3.50e3** | **1.20e4** | 482 |
| 100 | 14.6 | 139.3 | 527 | 3.32e3 | 1.14e4 | 432 |
| 287 | 14.3 | 137.5 | 519 | 3.27e3 | 1.12e4 | 405 |
| 1000 | 14.1 | 138.0 | 520 | 3.28e3 | 1.12e4 | 381 |

(Trace and Dirichlet columns are in units of (νs)⁻¹; the block columns are the d½ block.)

With the Y1 flux norm S + θH, the block is max(coef_S, coef_H/θ):
- **3.9e4 at θ = 0.0892** (27's θ*);
- **1.8e4 at θ = 0.19** (20).

**Against 25 §2: 3.7e6 → 1.8e4–3.9e4.** Where the difference comes from:
- 25's route (CZ C_R,α·E_α·(1+C_H,α) ≈ 4.6e3, times ℓ^{−α}) is replaced by tangential Hölder and a kernel L¹ mass (π/(νs)), with B_α ≈ 8.8.
- The layer factor √6/√(νΩ) = 21.5 replaces 20's ≈ 8e2.

### 7.3 What dominates and how to cut it [INDICATIVE]
- The Dirichlet term is 90% of the H coefficient. Breakdown at k = 26 (float): y < ℓ: 14; ℓ < y < 1: 58; **1 < y < 100: 79.**
- The far part is the n = ±1 dipole moment (D_{±1} → 2/r, h ~ r^{α−1}), i.e. the slip induced at the wall by the dipole moment of distant vorticity. It is genuine, not a route cost.
- Three cheap improvements, none done:
  - (i) treat n = ±1 exactly: a 2-dimensional functional of the data, whose weighted L¹ mass can be computed rather than majorised by sup_n × Bernstein;
  - (ii) use the angular average of W^{−2} (the downstream-axis min W² = 1 + r is pessimistic for most θ);
  - (iii) replace the crude 3.42 S-conversion.
- Expected: ×3–5 on the far part. **The block stays above the ‖A‖ ≈ 4.07e3 budget unless the S coefficient (1.2e4) is cut too.** List II #3 must plan for ‖A‖ ~ 1–4e4, i.e. a residual target 1/(2·379·‖A‖²) ≈ 1.3e-11 (‖A‖ = 1e4) down to 8e-13 (‖A‖ = 4e4).
- **b row** (not computed here). The layer gives W²|∇ω_L| ≤ 6Σ(s + |n| + 2)|a_n|. By W3, for |n| ≫ s, |a_n| ≲ 2|Ĝ_n|/(ν|n|), so Σ|n||a_n| ≲ (2/ν)Σ|Ĝ_n| ≤ (2/ν)B_αh. The block is therefore finite and O(1/ν)·B_α, the same order as 20 F2's b-from-flux. **Constant OPEN.**
- **m slot** (weight W). Same formulas with W: h ~ r^{α−½}. The far dipole part grows by ≈ ×2–3. OPEN numerically.

## 8. Adversarial self-referee

| # | attack | outcome |
|---|---|---|
| R1 | Shifted-index uniformity: is c(s,s′) bounded as k/k′ → ∞ or 0? | The two asymptotic regimes (§3) both give bounded c, and the grid spans ratios 0.026–115. The sup is attained at k = k′ = 26. The sup is INDICATIVE; the structure (a weight ratio that cancels to 1/\|k′\|) is PROVED. **Survives, labelled.** |
| R2 | y-weight bookkeeping: the loop multiplies by y twice (drift, then the next drift) | No. The loop iterates **amplitudes a**, whose fields are exact layers g_{k′,n′}. The y from U always pairs with e^{−b′y} of an exact layer (W5). The free ω_d is never re-multiplied by y inside 𝒯 (§6.1). **Survives. The cost is the OPEN second-order cross term.** |
| R3 | "u_r = O(y²) is a remainder." | Wrong as stated in the task. u_r∂_rω_L ~ \|m\|τy²·s is the same order as τy·n. It is kept as a separate datum ‖∂_θτ‖_A with its own kernel (§4). **Caught and handled.** |
| R4 | W2 at n = 0: K_{−1} = K₁, P ≥ 0 | f′ = −κ₀K₁, and −f′/f = κ₀K₁/K₀ = κ₀²/R₀ ✓. **Survives.** |
| R5 | W3 needs Φ = D/λ with p(1) = Φ(1) = 0 and decay | p decays exponentially (k ≠ 0, compact data); Φ = O(r^{−\|n\|}). The boundary terms vanish. For n = ±1, Φ ~ 1/(λr), so ∫pΦ r dr converges because of p. **Survives.** |
| R6 | IBP boundary term at r = 1 for flux data not vanishing at the wall (#2) | It is −[rF̂_rD]₁ = 0 because D_n(1) = 0. **Survives.** |
| R7 | W4's rotation argument for vector fields | Rotations act on polar components by θ-shift. 𝒢 and ∇· commute with the induced action R_φF(R_{−φ}x). Kelvin reflection preserves θ and polar components. **Survives.** |
| R8 | Bernstein is on the arc metric of the unit θ-circle, but h uses chord ≤ r\|φ\| | Consistent (25 R5). The r^α factor at large r is paid inside h. **Survives.** |
| R9 | Using 𝒢 (drift-free) in the loop while the architecture uses L₁ | This is exactly the OPEN second-order term (§6.1). q(K) is the first-order loop constant, not ‖I − A DF‖. **Flagged.** |
| R10 | Float kernels, and a max over n truncated at 6s + 60 (loop) or 8s + 400 (trace) | For n ≫ s the integrands decay like 1/n (loop) or n²r^{−n} (trace). The truncation is safe in float, but that is INDICATIVE. An arb version needs monotone-in-n tails and interval quadrature, which is cheap. **Labelled.** |
| R11 | Is ‖τ‖_A ≈ G? | No. ‖τ‖_A ≥ sup\|τ\| = sup\|ω̄_wall\|, and G ≥ sup\|τ\| as well. 13 §7's G = 2.2 is likely below sup\|ω_wall\| at Re 65 (plausibly 5–15 in U/R units; not measured here). **Flag: the thresholds are quoted for ‖τ‖_A ∈ {2, 5, 10, 20}, and the value must come from the pod (§5.3).** |
| R12 | c_L = √6: is the sup of W·(layer) at y = 0 for every k? | Needs (√2/3)s > 0.583, i.e. s > 1.24, while s ≥ 3.83 always. PROVED. |
| R13 | The new 4.36 vs REF 27e's "k_w ≈ ⌈4.9‖τ‖/Ω⌉ for q ≤ ½" | REF 27e used 2.451 (trace only). The Dirichlet part is real (it is the no-slip re-correction of the free re-solve). The corrected leading factor is 8.7‖τ‖_A/Ω at q ≤ ½. **Recorded (§5.2).** |

## 9. Proposed ledger lines (for 02; not edited here)
- **I#1 wall drift: CLOSED as a first-order loop** (30 §2–§5, PROVED formulas).
  - q(K) ≤ [4.36‖τ‖_{A,ρ} + 10.2‖∂_θτ‖_{A,ρ}/s_K + 6.4C₂^A/s_K + 16.5C₂,₁^A/s_K²]/(KΩ); constants INDICATIVE, arb-certifiable in 1-D.
  - k_w(½) = 41 / 100 / 198 / 392 at ‖τ‖_A = 2 / 5 / 10 / 20 (Ω = 0.42).
  - No curvature remainder.
  - NEW OPEN: the second-order cross constant 𝒯 − 𝒯₀ (L₁ vs 𝒢 in the re-solve), 30 §6.1.
- **I#2 wall trace / wall block: REDUCED.**
  - d½ block ≈ 3.5e3·[W²G]_α + 1.2e4·sup W²|G| (k-uniform); f slot ≈ 4.8e2 → 3.9e4 (θ = 0.0892) / 1.8e4 (θ = 0.19). Replaces 25's 3.7e6.
  - Still above the ‖A‖ budget: the n = ±1 far-dipole part is identified (§7.3).
  - b-row and m-slot constants OPEN.
- **II#11 datum:** ‖τ‖_{A(θ,t)} = Wiener norm of the **wall vorticity** in θ (not φ), plus ‖∂_θτ‖_A, C₂^A and C₂,₁^A. The rigorous route is Sobolev plus the Poisson expansion of 1/(1 − a₀cos φ). Script: cert/tau_wiener.py (pod, on the N72/K8 orbit).
- **II#7 core must deliver:** 𝔄_w (the core inverse on the wall-flux class) and 𝔅_w (the layer part of the core wall field, exponentially weighted Wiener-sup), with its certified ρ. Z_tc and Z_ct are as in 30 §6.2.
- **Architecture:** A_t = L₁⁻¹E + 𝓛(I − 𝒯)⁻¹𝔰L₁⁻¹E. Only the layer loop is Neumann-summed; the free near-wall field cannot be (30 §6.1).
- **Supersedes:**
  - 25 §2's Γ_slip, 4.6e3 and 3.7e6 (route costs);
  - 20 §3.2's c_L ≈ 2.45 INDICATIVE (now √6, PROVED);
  - REF 27e's k_w factor 4.9 (now 8.7 at q ≤ ½).
