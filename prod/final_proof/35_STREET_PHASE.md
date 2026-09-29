# 35 — Street phase removal: exact transformation, norm accounting, measurements

2026-09-27. This file responds to 33 (d1). It makes the phase-removal idea precise and records its cost to the proof.

- **Scripts:**
  - `scripts/phase_street.py` holds the definitions, the converters and the transformed rows. `python3 phase_street.py test` runs 6 tests in 1.6 s, and all pass.
  - `scripts/phase_street_exp.py` runs the street-model counts. Its parts are `row` (under 1 s) and `twod` (about 55 s).
- **Scope:** no other proof file was edited.
- **Labels:** PROVED means pen-and-paper and short. MEASURED means sandbox model fields only, and counts are INDICATIVE.

## 0. Verdict

| item | result | label |
|---|---|---|
| Choice of S | S(x) = −(Ω_S/c_s)·g(x₁). g is an **entire** erf-ramp. S depends on x₁ only and is real. \|∇S\| ≤ g_S := Ω_S/c_s (0.514 at c_s = 0.85) | DEFINITION |
| **Sign** | Under spec_core's convention (f = Σ f_k e^{ikτ}), a street f(x₁ − ct) has f_k ∝ e^{−ikΩx₁/c}. So S must be **negative** downstream. 33 wrote S = +2πx₊/λ_s. That is self-consistent only inside `res_redesign`'s own model; applied to spec_core data it **doubles** the wavenumber | PROVED; T5 checks against spec_core |
| **Prior art** | This is exactly spec_core's `CONJ` (`PHASE_CONJ.md`, Re = 50) with Φ = −S. The one change: the y-cutoff χ(y) is dropped (§1.3) | T5: rows agree to 5e-15 |
| Exact equivalence, bijection, reality, Fix(𝒮), wall, drag and phase rows | All exact (§2) | PROVED; T1–T5 |
| Sup-type slots (d½, the sup parts of every row, k = 0 slots) | **Invariant** (equal, not just equivalent) | PROVED; T3 |
| Hölder and derivative slots (e, b, the Hölder part of G in Y1, the Ω-class m) | **NOT invariant.** Factors are (1 + θ_H√(2\|k\|g_S)), plus cross-slot terms up to g_S·κ_R·\|k\|^{1/2} ≈ 366 at k = 25. The w-frame norm is **not** equivalent to X uniformly in k | PROVED (§3) |
| **How to use it** | The proof stays in the **physical** X/Y. Phase removal is a change of Galerkin basis: V_k = e^{ikS}·(r-elements ⊗ Fourier). Every norm is evaluated on physical functions, and D_k makes that exact. Lip, the Y definition and ‖A‖ as an operator are unchanged. No NK constant changes | PROVED |
| **Caveat for file 34 / A-blocks** | Demodulation shrinks x̄. It does **not** shrink the Galerkin space the certified inverse needs, because the spatial-GP threshold is a *physical* wavenumber ball (§4) | PROVED (symbol argument) |
| Resolution gain (model street) | Growing cores: 2-D N_tot goes from 145–311 to **118–176**; along the street row, from 85–299 to 60–139 (up to ×2.2). Frozen cores (worst case): from 253–1030 to 207–222 (×4.6 at k = 25). **Np is unchanged** | MEASURED |
| Sensitivity to c_s | ±1%: no measurable change for growing cores. ±5%: at most +25% (frozen cores, k = 25). An accelerating street c(x) demodulated with a constant c costs +5–10% | MEASURED |

## 1. The phase S

### 1.1 Definition
The phase uses two inputs: u = (x₁ − x_on)/w_d, and the ramp

  g(x₁) = w_d·[u(1 + erf u)/2 + e^{−u²}/(2√π)].

Its derivatives are g′ = (1 + erf u)/2 ∈ [0, 1] and g″ = e^{−u²}/(w_d√π). The phase is then

  **S(x) = −(Ω_S/c_s)·g(x₁)**,  with defaults Ω_S = Ω̄ = 0.437, c_s = 0.85, x_on = 4, w_d = 1.5.

Its derivatives are:
- ∇S = −(Ω_S/c_s)·g′·e₁, so |∇S| ≤ g_S = Ω_S/c_s = 0.514. At c_s = 0.70 this is 0.624.
- ΔS = −(Ω_S/c_s)·g″, so |ΔS| ≤ g_S/(w_d√π) = 0.193.

Upstream, g = O(e^{−u²}): S ≈ 4e-4 at the cylinder. Downstream, g = x₁ − x_on + O(e^{−u²}).

### 1.2 Why this form
- **Entire.** A C^∞ bump such as spec_core `_S` is only Gevrey-2. It would make w_k non-analytic and cost Chebyshev modes (e^{−c√n}). This S is entire, so w_k is as analytic as ω_k.
- **arb.** erf is available in arb, so S, ∇S and ΔS can be enclosed rigorously.
- **Constants.** Ω_S and c_s are fixed constants of the *definition*, rounded to dyadics. Ω_S is not the unknown Ω, so S is frozen, as in CONJ. Nothing requires Ω_S = Ω.
- **No radial cutoff at r = 100.** The ring and interface rows act on physical ω_k = e^{ikS}w_k through a diagonal unimodular phase (spec_core `_ringphase`), so no cutoff is needed.

### 1.3 No y-cutoff
The induced potential part of ψ_k, of size ~e^{−2πk|y|/λ}, travels with the street. A y-cutoff χ(y), as in PHASE_CONJ, would re-modulate ψ̃ off the wake. S = S(x₁) has three advantages:
- it is exactly even in y;
- it demodulates both rows at once, because the λ/2 stagger of the two rows *is* the half-period part of 𝒮;
- it avoids χ's transition band.

### 1.4 λ and Ω must agree
The period ties λ = 2πc_s/Ω. With Ω = 0.437 and c_s = 0.85, λ = 12.2 radii = 6.1 D. The "4.5–5 D" in the task corresponds to c_s ≈ 0.70 (λ = 10.1). Both cases were run.

## 2. Transformed equations and exact equivalence [PROVED]

Convention: ω = Σ_k ω_k e^{ikτ}, τ = Ωt, u = ∇^⊥ψ = (ψ_y, −ψ_x), Δψ = −ω. Define

  ω_k = e^{ikS}w_k,  ψ_k = e^{ikS}ψ̃_k  (M_k := multiplication by e^{ikS}),  D_k := ∇ + ik∇S.

The chain rule gives ∇(e^{ikS}f) = e^{ikS}D_k f. From this:

- **Laplacian:** Δ_k f := D_k·D_k f = Δf + 2ik∇S·∇f + ik(ΔS)f − k²|∇S|²f.
- **Poisson:** Δ_kψ̃_k + w_k = 0.
- **Vorticity:** ikΩ w_k + Σ_{j+l=k} (D_j^⊥ψ̃_j)·(D_l w_l) − νΔ_k w_k = 0.

The advection term expands as

  (D_j^⊥ψ̃_j)·(D_l w_l) = ∇^⊥ψ̃_j·∇w_l + il w_l ∇^⊥ψ̃_j·∇S + ij ψ̃_j ∇^⊥S·∇w_l.

The (ij)(il) term vanishes because ∇^⊥S ⊥ ∇S.

Each transformed row equals e^{−ikS} times the physical row, identically, because the phases add: e^{ijS}e^{ilS} = e^{ikS} for j + l = k.

**Mechanism.** Take the j = 0 part of the middle term with ∇S = −(Ω_S/c_s)e₁. It gives −ikΩ_S(U₁/c_s)w_k. This cancels ikΩw_k where U₁ ≈ c_s, which is the Doppler cancellation. The term +νk²|∇S|²w is an explicit damping, the Oseen streamwise decay.

**Spec_core form.** D_xi → Dxt + ik(Dxt S) and D_th → Dth + ik(Dth S). With Φ = −S this is spec_core's `Dxh`/`Dthh` (T5).

**Exactness.**
- **(i) Bijection.** M_k is invertible on every function space, with M_k⁻¹ = M_{−k} applied pointwise. Derivative order is preserved.
- **(ii) Reality.** w_{−k} = conj(w_k) ⇔ ω_{−k} = conj(ω_k), since S is real.
- **(iii) Time shifts.** Time translation multiplies both ω_k and w_k by e^{ikτ₀}, so M commutes with it.
- **(iv) Fix(𝒮).** (𝒮ω)_k(x) = −(−1)^k ω_k(Rx), with R: y ↦ −y. S∘R = S, so M𝒮 = 𝒮M. M therefore maps Fix(𝒮) onto Fix(𝒮), and the 26 §1 formulas hold verbatim for (ψ̃, w). Measured: T4, 1e-13.
- **(v) Wall.** ψ = 0 ⇔ ψ̃ = 0. On the wall, ∂_ξψ = e^{ikS}(∂_ξψ̃ + ik∂_ξS·ψ̃) = e^{ikS}∂_ξψ̃. So the no-slip pair is equivalent for every S, even though S ≠ 0 at the wall.
- **(vi) Drag, amplitude, ring and interface rows.**
  - Drag uses k = 0 only, where M₀ = I.
  - The amplitude row uses physical ω₁ = e^{iS}w₁ (spec_core already does this).
  - Ring and interface rows are linear in physical traces and get the diagonal phase; normal derivatives get +ik∂_nS.
- **(vii) Dealiasing.** M is pointwise in x and a Fourier multiplier-free k-grading, so it commutes with the 3/2 time/φ padding of 28 (T5 includes padding).

## 3. Norms: invariance and exact conversion constants [PROVED]

Notation: g_S = sup|∇S|. S depends on x₁ only and is globally Lipschitz on ℝ², so no path factor is needed. Write κ_R = sup_D W = 142.5.

- **Unimodular Hölder lemma.**
  - |e^{ikS(x)} − e^{ikS(y)}| ≤ min(2, |k|g_S|x−y|).
  - Hence [e^{ikS}]_α (|x−y| ≤ 1) ≤ c_k := 2^{1−α}(|k|g_S)^α. This is sharp up to the constant.
  - With H1: |e^{±ikS}F|_{C^α_w} ≤ (1 + θ_H c_k)|F|_{C^α_w}.
  - At α = ½, g_S = 0.514: c_k = √(2|k|g_S) = 1.01 (k = 1), 2.87 (k = 8), 5.07 (k = 25).

| slot | physical vs w-frame | constant |
|---|---|---|
| a₀, e₀ (k = 0) | identical | 1 |
| d½ | sup W\|ω_k\| = sup W\|w_k\| | **1 (equal)** |
| sup parts of Y0/Y1/Y_ext; pointwise residuals | equal | **1** |
| e (C^α_W of u_k) | u_k = e^{ikS}(∇^⊥ψ̃_k + ikψ̃_k∇^⊥S) | sup gains \|k\|g_S sup W\|ψ̃_k\|, which is **not an X slot**. The Hölder part gains ×(1 + θ_H c_k) |
| b (sup W²\|∇ω_k\|) | ∇ω_k = e^{ikS}D_k w_k | b(ω) ≤ b(w) + g_S κ_R \|k\|^{1/2}·(\|k\|^{1/2} sup W\|w_k\|) ⇒ **+g_S κ_R K^{1/2} d½**, which is 366 at K = 25 |
| Y1 flux rep (G) | e^{ikS}∇·G̃ = ∇·(e^{ikS}G̃) − ik e^{ikS}∇S·G̃ | G = e^{ikS}G̃ with ×(1 + θ_H c_k); f = e^{ikS}(f̃ − ik∇S·G̃), sup W²\|f\| ≤ sup W²\|f̃\| + \|k\|g_S sup W²\|G̃\| |
| Y1 Ω-class (m, div m = 0) | e^{−ikS}m is not divergence-free | no clean transfer; move to f (costs \|k\|² g_S κ_R) |

**Consequences.**
1. The w-frame norms are **not** uniformly equivalent to X/Y. The constants grow like |k|^{1/2} (Hölder, b) and |k| (e, ψ̃ term). An NK proof posed in the w-frame would also pick up |j|g_S and |l|g_S factors in the bilinear term, so Lip would not be k-uniform. **Reject the w-frame NK.**
2. **Adopted:** X, Y, F and Lip stay physical, and **no NK constant changes**. Every norm of x̄, of F(x̄) and of the basis functions of V_k is computed on the physical function. From w-coefficients this is exact:
   - the value is e^{ikS}w;
   - the gradient is e^{ikS}D_k w;
   - the Hölder part goes through H2 applied to e^{ikS}D_k(·).

   So there is **no conversion loss**, provided the certification pipeline never reuses unmodulated basis-norm tables.
3. **The loss if tables are reused.** If per-harmonic ‖Ã_k‖ is certified in w-frame tables and then converted, the result is ‖A_k‖ ≤ C_X(k)C_Y(k)‖Ã_k‖, with C_X ≳ 1 + g_S κ_R K^{1/2} (the b row) and C_Y ≤ 1 + θ_H c_k + |k|g_S. Closing needs Y₀ < 1/(2Lip‖A‖²), so this enters **squared**, about 1e5 at K = 25. **Do not do this.**
4. **Residual.** Take the Y1 representation of F(x̄) with G̃ = 0 (pointwise residual in f). Then the conversion is exact (constant 1).

**Proof files that change** (record for the author; not edited):

| file | change |
|---|---|
| 05 | x̄ := (M w̄), plus the definition of S (§1.1) and its dyadic constants |
| 22 / 23 / 32 | Norm tables are built on the modulated basis functions e^{ikS}φ_n |
| 26 | Add one line: M𝒮 = 𝒮M (§2 iv) |
| 28 | Add one line: M commutes with padding |
| 12 / 15 / 19 | Unchanged. That covers the norms, Lemma GP (physical, \|k\| > K) and Lip |

## 4. Caveat: the certified inverse and file 34 [PROVED, symbol level]

For a w-frame Galerkin space, the physical frequencies are shifted. A w-mode at frequency ξ has physical frequency ξ + k∇S. So Π_w covers the physical ball |ξ_phys + k∇S| ≤ Ξ_N (in w-frame: |ξ| ≤ Ξ_N).

The spatial-GP parametrix of 33 (b′)/34 needs the complement to have **physical** local wavenumber ≥ Ξ*(x). For w-frame A-blocks this requires

  **Ξ_N ≥ Ξ*(x) + |k|g_S** wherever ∇S ≠ 0.

At k = 25 that adds 12.9 to Ξ*, which is about 1–4 in the far street. The w-frame A-block would then need *more* modes than the x̄ representation.

**Design consequence: a mixed frame.**
- x̄ is stored and evaluated demodulated, which gives the resolution gain.
- The certified A-blocks B_k use a Galerkin space containing the **physical** ball |ξ| ≤ Ξ*. These are cheap in the far street (Ξ* ≈ 1–4).
- x̄'s wave content enters B_k only through multipliers. The part it pushes outside Π goes to the core–tail Z₀ terms of 34.

The 33 §3 cost table sized the A-blocks by the x̄ counts. That sizing should instead come from Ξ* and 34. This is **open**.

## 5. Measurements (Lamb–Oseen street, `phase_street_exp.py`)

**Model.** The exact time-Fourier coefficients of a λ-periodic staggered street of Gaussian (Lamb–Oseen) cores:
- Γ = 1, h = 2.6, σ₀ ∈ {0.3, 0.4, 0.6};
- σ² = σ₀² + 4ν·softplus(x − 4)/c (diffusive growth, GROW = 1), or frozen (GROW = 0);
- formation envelope at x_f = 4.

The true phase ramp (x_on = 3, w = 2) deliberately differs from the S ramp (4, 1.5).

**Counting.** The count is the tail < 1e-12·max|ω_k|, the 33 rule. 2-D counts use the 33 design: 15 r-elements × uniform θ, M = 2048, 192 points per element.

**2-D, growing cores (N_tot / Np), c = 0.85:**

| k | RAW | DEM | ±1% | ±5% |
|---|---|---|---|---|
| 1 | 234/485 | 175/491 | 175 | 175 |
| 2 | 271/437 | 176/439 | 175–176 | 176–177 |
| 4 | 311/307 | 171/315 | 171 | 172–173 |
| 8 | 208/229 | 131/229 | 131 | 132–133 |
| 16 | 156/247 | 118/247 | 118–119 | 118–119 |
| 25 | 154/269 | 123/269 | 123 | 123–124 |

At c = 0.70: k = 1 goes from 242 to 174, and k = 8 from 166 to 122. σ₀ ∈ [0.3, 0.6] changes nothing, because diffusive growth dominates.

**2-D, frozen cores (worst case), N_tot:**

| k | RAW | DEM | ±1% | ±5% |
|---|---|---|---|---|
| 1 | 253 | 207 | 207 | 209 |
| 4 | 372 | 208 | 210 | 215 |
| 8 | 509 | 210 | 213 | 226–229 |
| 16 | 760 | 216 | 221 | 250–253 |
| 25 | 1030 | 222 | 230–231 | 275–278 |

Np saturates at M = 2048 here. Frozen cores of width 0.4 at r = 100 are unresolvable in uniform θ, but they are unphysical at Re = 65.

**Street row y = h/2, 12 elements on [4, 100]** (growing cores):
- RAW: 202, 245, 291, 185, 133, 113, 85, 94 at k = 1, 2, 4, 8, 12, 16, 20, 25.
- DEM: 134, 137, 138, 92, 76, 70, 60, 64.
- An accelerating c(x) demodulated with a constant c costs +3–7 modes.

**Reading.**
- The gain is radial only. Angular Np is set by the core width / r at large r, and S does not touch it.
- The high harmonics of a diffusing street live near formation, so their raw counts are already modest. The real gain for them depends on how far the true high-k content extends downstream: S0 on the FreeFEM field decides this.
- c_s accuracy of ±5% is ample.

## 6. `scripts/phase_street.py` (API)

| function | purpose |
|---|---|
| `StreetPhase(Om_S, c_s, x_on, wd)` | `.S`, `.Sx`, `.lapS` in Cartesian form; `.on_spec(sp)` gives (S, Dxt S, Dth S) on a spec grid, analytically |
| `to_w`, `from_w`, `x_to_w`, `x_from_w` | spec_core node arrays / full state ↔ demodulated |
| `S_apply_nodes` | the 26 Fix(𝒮) action |
| `SpecOps(sp, SP).rows(psit_h, w_h, Om, Re)` | transformed interior G, F rows per harmonic, with dealiasing in φ |
| `cart_rows` | continuum Poisson and vorticity rows (physical or transformed) on a Cartesian Chebyshev grid |

Tests (`test`):

| test | what it checks | result |
|---|---|---|
| T1 | continuum identity e^{ikS}·(transformed row) = physical row | 2e-11 / 8e-13 |
| T2 | roundtrip | 7e-16 (fields), 3e-15 (full state) |
| T3 | \|f_k\| = \|w_k\| pointwise | 3e-16 |
| T4 | Fix(𝒮) equivariance | 1e-13 |
| T5 | SpecOps vs spec_core `resid(parts=True)` with CONJ, Φ = −S | 6e-15 |
