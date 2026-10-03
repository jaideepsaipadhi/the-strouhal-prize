# 322 — Street solver: domain truncation at X + exact BS interface + marched two-phase exterior (piece 2 of 5)

Inputs: 312 (solver, Y_K plateau), 319 (plateau cause OPEN; B̂² erratum), 305 (Theorem 305, §3.4 arb recipes), ledger v69/v70 (true trace at R₀ = 300: A₁ 0.2228, γ₁ 3.962e-3, Ω 0.43923; pod street312: Ĝ 40.05, Y_K 1.50e-3 at k = 1, s = 748).
Scripts are in `scripts/a322/`. They use numpy float, so **every number is IND** unless marked otherwise. The prototype is **k = 1, linear (QOFF)**.
- `base322.py` loads street312's model definitions without running its solve, so the operator is identical.
- `trace322_R300_ledger.json`: the ledger v69 scalars. The pod JSON is not on this box.
- `probe322.py`, `probe322b.py`: the far-field structure and the Born ratios.
- `interior322.py`: the finite-interval spectral interior.
- `compare322.py`: the truncation error against a reference.
- `ext322.py`: the 2-parameter ansatz used as x̄_ext.
- `extmarch322.py`: the two-phase Born-marched exterior, Y_ext, and the interface defect.
- `run322.sh`: the batch.

No other doc or script was edited.

## 0. Verdict
| item | result |
|---|---|
| Cause of the 312/319 Y_K plateau (319: "OPEN, unidentified") | **IDENTIFIED: under-resolution of an induced carrier component.** The BS operator gives every harmonic an *induced* component e^{−iθ_k s}V_k(s): it is non-advected, with V slow and algebraic, ~1/(x−R₀)·…, and gauged-frame wavelength 2π/\|θ₁\| = 14.3. The mapped grid's node spacing h(s) = π(s+L)√(Ls)/(Ln) reaches 14–18 at exactly the reported argmax: s = 183 at n = 64 (h = 18.5) and s = 748 at n = 320, the pod run (h = 16.2). Beyond that point the component is aliased. The claimed "log singularity" (312 §3) is not the cause, consistent with 319 |
| Is the far tail e^{−γs}? | **No.** The k = 1 BS forcing of the street is algebraic: \|g\|·(x−R₀) ≈ 1.2e-2, with the carrier phase exactly e^{−iθ(x−X)} (probe B). The induced response is ≈ g/θ, so the gain is 1/θ = 2.3, not 1/γ = 250. **An Oseen/exponential transparent BC at X is wrong by orders of magnitude** (§2.1) |
| Interior on [0, S], S = X − R₀, affine Chebyshev, BS by exact ξ-ODEs | **Spectral.** S = 1200: Y_K = 7e-4, 2.8e-4, 1.4e-4, 8.9e-5, 6.2e-5 for n = 48…256, then **6.2e-15 at n = 320**. The onset is n ≳ 1.2·\|θ\|S/2 (264). S = 400: 3e-4 → 2.3e-6 for n 48 → 96 |
| Interface | **Exact, Lemma 322.1.** The kernel is separable, so the whole BS coupling across X is 2n_ξ numbers per harmonic (moments m_ξ, n_ξ). All other terms are local, so they need continuity of y only. That is the exact DtN-in-x |
| Truncation error of the interior solution (vs reference S = 3600) | Naive cut (n_ξ = 0): **1.4e-5** at S and 2e-7 deep inside. The non-decaying back-propagation is long-range BS. 2-parameter matched ansatz (u e^{−γd} + V e^{−iθd}X/x, value + slope): **1.6e-8 / 7.7e-9** (at S / at s ≤ S/4). After one Schwarz sweep with the marched exterior: **3.6e-9 / 2.0e-9**, which is at the reference's own error level. Exponents other than 1/x: 2e-7. Matching y″ (3 terms) is ill-conditioned: 2.7e-6 |
| Exterior x̄_ext and its Theorem-305 residual | The 2-parameter ansatz *as x̄_ext* gives **Y_ext 1.4e-5. Not usable.** The **two-phase Born march** (u-class and V-class marched separately, BS by exact-exponential L/R sweeps to 2e6) converges with ratio 0.01–0.07 (5 sweeps → 1.6e-11). **Y_ext = 1.14e-7, 2.87e-8, 7.2e-9 at h = 0.5, 0.25, 0.125**, i.e. O(h²) march quadrature, not a floor. The interface defect after one Schwarz sweep is \|δn\| 6.4e-9, so Y_ifc ≈ 7e-12 (linear rescale of 1.29e-8 at \|δn\| 1.1e-5) |
| Prototype total (k = 1 linear, X = 1500) | **Y_w ≈ 7e-9** (h = 0.125), against the needed ~6e-9 (305 constants). With true-trace constants (K_c 4 local, Ĝ 39.6, Z₂ 230, r 0.635) the 305 threshold is **9.2e-8 at Z_K = 0 and 5.5e-8 at Z_K = 0.1**. Y_w → ≲ 5e-10 at h = 0.03 or with a cubic march |
| X | **X = 1500 (S = 1200).** It is the lower end of 1500–5000. The exterior is marched (1-D, cheap), so a larger X only buys interior cost, which grows ∝ S (table §4) |
| Overall | **The truncation + matching scheme is DESIGNED and the theorem is PROVED (a-posteriori composite residual, §3). It is VALIDATED as a k = 1 linear prototype to Y ≈ 7e-9 with an explicit h² path.** Not done: the nonlinear K_c ≥ 2 interior (the induced carriers mθ₁, m ≤ 3, need n ≈ 660 per harmonic), the arb versions, and the continuum-ξ far tail |

## 1. Root cause of the plateau (319 OPEN item, now closed)
**Mechanism.** The gauged k-envelope is y_k = (advected street part, slow in the gauged frame) + (BS-induced part).
- The induced part is the far field of the sources. It has the carrier e^{−iθ_k s} in the gauged frame, i.e. it is non-oscillating in the lab frame.
- Near s = 0 its amplitude comes from the R₀ endpoint term F(R₀)/(ξ+iθ) of the cut source integral, ≈ 1e-3 (k = 1).
- With inner data (319 INNER) it is larger, consistent with 319's ×10.

**Mapped grid.** The mapped CGL grid has spacing h(s) = π(s+L)√(Ls)/(Ln).
- With L = 300, h exceeds λ = 2π/\|θ₁\| = 14.3 at s ≈ 180 (n = 64) and s ≈ 750 (n = 320).
- These are **the reported Y_K argmax positions** (local true-trace rerun at K_c 4, n 64: Y_K 2.9e-3 at s = 183; pod: s = 748).
- No mapped grid can resolve a non-decaying carrier on [0, ∞), so the convergence is algebraic by construction.

**Finite interval.** On a finite interval the same operator converges spectrally once n ≳ 1.2·\|θ\|S/2 (§0 row 3). This is the classical Chebyshev requirement of π points per wavelength.

## 2. Far-field structure (what any matching condition must reproduce)
### 2.1 The forcing is algebraic and carrier-locked (`probe322.log`, `probe322b.log`)
**Interior sources seen at x > X.** The far field is exactly −C(x)Σ_ξ w Q x e^{−(ξ+iθ)(x−X)}m_ξ.
- Its phase plus θ(x−X) is **constant** (to 1e-3 rad over 1e4).
- \|g\|·(x−R₀) is 1.18e-2 (X = 3000) and 1.25e-2 (X = 5000), i.e. g ≈ 0.012/(x − R₀).
- Beyond s ≈ 1e4 it decays faster. That is because of **the model's ξ floor at 1e-4**. The continuum kernel does not have it (§5).

**Street forcing alone** (`probe322`):
- \|g\|/y_street = 2.5e-3 at s = 10.
- \|g\|/y_street = 2.6 at s = 3000.
- \|g\|/y_street = 4.5e3 at s = 5000.

So **beyond s ≈ 2500 the solution is not the street.** An e^{−γ(s−S)} continuation (the "Oseen DtN") leaves a residual of the full size of g.

**What the prototype solution shows.** It confirms the induced part: V_W is 2.8e-5 at X = 1500, 2.0e-5 at d = 1000 and 5.0e-6 at d = 1e4. It also confirms the 1/x envelope: PV = 1 gives 1.6e-8, against 2.6e-7 (PV ½) and 1.9e-7 (PV 1.5); offsets in s are worse.

### 2.2 Exterior self-interaction is a contraction (`probe322b*.log`)
Born ratio of the induced field, \|C(S−ℓ)y\|/(\|θ\|\|v\|):

| X | at 1.5X | at 3X | at 10X |
|---|---|---|---|
| 450 | 0.02 | 0.05 | ≤ 0.096 |
| 900 | 0.015 | 0.046 | 0.075 |
| 1500 | 0.013 | 0.043 | 0.055 |
| 5000 | 0.012 | 0.032 | 0.016 |

The march's measured sweep ratios are 0.010, 0.039, 0.047, 0.066 (X = 1500).

## 3. Scheme, lemma, theorem
### 3.1 Scheme (per Newton step)
1. **Interior** s ∈ [0, S]: affine CGL with n_k nodes per harmonic. The rows are 312's: k ≠ 0 and k = 0 in τ-form; the ỹ-weighting is optional because W is bounded on [0, S].
   - The BS block is built through the ξ-ODEs L′ = −(ξ+iθ)L + F with L(0) = L₀ (0, or inner data), and R′ = (ξ−iθ)R − F with **R(S) = n_ξ**. Here F = P y/x.
   - These are spectral and replace the P1 auxiliary mesh, its S_max, and Z₁^∞.
2. **Exterior** s ≥ S: two-phase x̄_ext,k = u_k(d) + e^{−iθ_k d}V_k(d).
   - u solves u′ + γu = F_u (slow class) and V solves V′ + (γ − iθ)V = F_V (carrier class). Each is marched with exact exponential weights, so the carrier is factored out exactly.
   - F_u and F_V are the class parts of −C(Sy − ℓy) + Q_k + couplings. The BS fields are recursive L/R sweeps.
   - Class rule: the source-u fields are split as slow particular plus homogeneous e^{−(ξ+iθ)d}(·), and the homogeneous part goes to the V-class. The interior far field e^{−(ξ+iθ)d}m_ξ is V-class.
   - Local terms (couplings, quadratic, k = 0: x y₀′ + μ₀y₀ = √(R₀x)Q₀) are causal, so they are marched exactly and need no iteration.
   - Only the backward R-sweep needs Born (J sweeps, ratio q_X).
   - Data at d = 0: (u, V)(0) from the interior (y, y′)(S) (2×2 match, §0), and L_ξ(0) = m_ξ := L^{int}_ξ(S).
   - The far cut is at X_f (2e6). Beyond it, x̄ = V(X_f)X_f/x·e^{−iθd}.
3. **Schwarz.** Set n_ξ ← R^{ext}_ξ(0) of the marched exterior and re-solve the interior. One sweep took \|δn\| from 1.1e-5 to 6.4e-9. For Newton, the DtN Jacobian ∂n/∂(y(S), y′(S), m) comes from the linearised march (≈ n_ξK + 2K unit marches).

### 3.2 Lemma 322.1 (exact interface / DtN-in-x)
**Statement.** For the 312 kernel K_ξ(x, x′) = ½ sgn(x′−x)e^{−ξ\|x−x′\|}e^{iθ(x′−x)}, (S_k y)(x) = Σ_ξ w_ξ Q(x,ξ)x·½[R_ξ(x) − L_ξ(x)]. Moreover:
- for x ≤ X: R_ξ(x) = R^{[x,X]}_ξ(x) + e^{−(ξ−iθ)(X−x)}R_ξ(X);
- for x ≥ X: L_ξ(x) = L^{[X,x]}_ξ(x) + e^{−(ξ+iθ)(x−X)}L_ξ(X).

**Proof.** e^{−α(x−x′)} = e^{−α(x−X)}e^{−α(X−x′)}. ∎

**Consequence.** The interior and exterior interact *only* through:
- y_k(S), plus y₀(S) for k = 0;
- 2n_ξ moments per harmonic (n_ξ = 120 in the model).

The DtN map 𝒩: (y(S), m) ↦ n is exact and defined by the exterior problem. For the continuum ξ-integral the same holds with ξ-indexed fields.

### 3.3 Theorem 322 (composite a-posteriori residual; feeds Theorem 305's Y)
**Set-up.** Let x̄ be any approximate street on [0, ∞) that is:
- interior piecewise-analytic on [0, S];
- exterior = (u, V) two-phase on [S, X_f], and the explicit tail beyond X_f;
- continuous at S per harmonic.

Its interior rows used moments n^{used}. The 305 diagonal-propagated residual is Y_w := max_k sup_s W|𝔇_k^{−1}(trace defect, R_k[x̄])|, where R_k is evaluated with **all** sources, i.e. with the true moments of x̄.

**Claim.** With γ̂_k := γ_k − 1/(4X) (> 0 for X > 1/(4γ₁) = 63), W(s)/W(t) ≤ e^{(s−t)/(4X)} on t ≤ s, t ≥ S:

  Y_w ≤ max_k (Y_int,k + Y_ifc,k + Y_ext,k + Y_far,k),

with:
- **Y_int,k** = sup_{[0,S]} W|𝔇_k^{−1}R^{used}_k|. This is the residual of the interior solve with n^{used}. Past S it is carried by W e^{−γ(s−S)} and is non-increasing.
- **Y_ifc,k** ≤ G^{osc}_k·sup_{[0,S]} W C_k Σ_ξ w_ξ|Q x|½e^{−ξ(S−s)}\|n^{used}_ξ − n^{true}_ξ\|.
- **Y_ext,k** ≤ G^{slow}_k·sup W|R^u_k| + G^{osc}_k·sup W(|R^V_k| + |R^V_k′|/γ̂_k) + (carried Y_int). Here G^{slow}_k := 1/γ̂_k and G^{osc}_k := 2/|γ̂_k − iθ_k|.
- **Y_far,k**: the same expression on [X_f, ∞) with the analytic tail majorant of x̄ (§3.5).

**Proof.**
1. Linearity of 𝔇_k^{−1} splits the residual into the four supports/classes.
2. For a carrier-class term e^{−iθτ}r(τ), integrate by parts:
   |∫_a^s e^{−γ(s−τ)}e^{−iθτ}r dτ| ≤ (|r(s)| + |r(a)| + ‖r′‖_∞/γ)/|γ − iθ|.
   The weight ratio is absorbed into γ̂. The slow class is bounded by sup|r|/γ̂.
3. The interface term is the exact difference of the interior rows evaluated with n^{true} versus n^{used} (Lemma 322.1). Its kernel e^{−(ξ−iθ)(S−s)} is carrier-class.
∎

**Use in Theorem 305.** Put Y_w (Theorem 322) into 4B̂²Z₂Y_w < 1. The truncation error of the computed street is then ‖x_true − x̄‖_w ≤ ρ₋ ≤ 2B̂Y_w, which is **"the truncation error propagated back through Ĝ"**: B̂ ≈ Ĝ(1+Z_K)/w_K/(1−r) ≈ 108–141 at Ĝ ≈ 40.

### 3.4 Z₁ side (the approximate inverse with truncation)
- The operator of Theorem 305 is unchanged: it is the full [0, ∞) operator.
- 𝒜 := block lower-triangular. Its parts are:
  - the interior A_N, built **with the numerical DtN Jacobian 𝒩′_num** (Schur complement onto the interior);
  - the exterior J-sweep Born-march inverse;
  - the exterior-from-interior block as in 3.1.
- Then ‖I − 𝒜𝕃‖_w ≤ Z₀ + Z₁^{proj,int} + Z₁^{ext} + Z₁^{DtN}, with:
  - **Z₁^{proj,int}**: the iterated projection defect of the interior. It is now spectrally small, because the plateau source of §1 is removed; it still has to be measured at full K_c.
  - **Z₁^{ext}** ≤ q_X^{J+1}/(1 − q_X), with q_X the exterior Born ratio. IND 0.07 gives 2.6e-7 at J = 5 and 6e-12 at J = 9. The arb majorant is q_X ≤ sup_{x≥X} G^{osc}·C(x)Σ_ξ w|Q|x ∫_X^∞ e^{−ξ|x−x′|}|P|/x′·(X/x′)dx′ / (X/x), evaluated with the 1/x envelope; the u-class part is bounded by the same with G^{slow} and e^{−γ̂(x′−X)}.
  - **Z₁^{DtN}** ≤ Ĝ·c_ifc·‖𝒩′ − 𝒩′_num‖, where c_ifc := sup_{[0,S]} W C Σ_ξ w|Qx|½e^{−ξ(S−s)}.
- **305's Z₁^∞ (BS truncation beyond S_max) is deleted.** It is replaced by Y_far and the X_f cut.

### 3.5 Arb recipes for the new constants
| constant | recipe |
|---|---|
| m_ξ, n^{used} | Gauss–Legendre on the interior polynomial; rigorous error by the Bernstein-ellipse bound. The integrand is entire in s on [0, S], since x ≥ 300 |
| Y_int | residual of the polynomial on [0, S] as a Taylor model per sub-interval (acb). The 𝔇^{−1} weights are closed form |
| x̄_ext | store the march as piecewise-cubic Hermite (u, V). R^u and R^V are then explicit. The L/R fields of piecewise polynomials × exponentials are closed form (305 §3.4 φ₁/ψ family). Evaluate with acb per cell |
| G^{slow}, G^{osc}, c_ifc | closed form (acb) |
| Y_far | for x ≥ X_f, x̄ = V_f X_f/x·e^{−iθd}. Use \|R\| ≤ C(x)[Σ_ξ w\|Q\|x(\|L\| + \|R\|) + \|ℓ\|\|y\|] with \|L_ξ\| ≤ \|L_ξ(X_f)\| + ∫ e^{−ξ(x−x′)}\|P\|\|V_f\|X_f/x′² dx′ (closed-form majorant). Measured W\|R\| ≈ 5e-14 for d > 1e6 |
| q_X | majorant above, in acb |

## 4. Choice of X (`run322.sh` numbers, IND)
| X | S | n_k (= 1.25·2\|θ₁\|S/2, carriers up to 2θ₁) | N at K_c 8 (17 n_k) | GB per complex N×N | exterior |
|---|---|---|---|---|---|
| 900 | 600 | 330 | 5.6e3 | 0.5 | Born ratio ≤ 0.075 for V-class (probe); **u-class ratio untested** |
| **1500** | **1200** | **660** | **1.1e4** | **2.0** | **validated** (Y_ext 7e-9 at h = 0.125, Born 0.01–0.07) |
| 2000 | 1700 | 930 | 1.6e4 | 4.0 | — |
| 3000 | 2700 | 1480 | 2.5e4 | 10 | — |
| 5000 | 4700 | 2580 | 4.4e4 | 31 (infeasible dense) | — |

**Reading.** Interior cost grows like S, while the exterior is a 1-D march whose cost is independent of X (seconds per sweep). Exterior *error* does not prefer a large X either: it is the h² march defect plus the Born remainder, not an asymptotic-expansion error. So **X = 1500.**

**Where the n_k comes from.** In the nonlinear problem every harmonic carries u_{k−l}V_l products at carrier lθ₁; V₁² ~ 1e-6 near s = 0 needs 2θ₁. The k = 1 linear prototype needed only θ₁ (n = 320).

**Option.** A two-phase *interior* (u, V unknowns per harmonic) would cut n_k to about the street scale. That is a larger code change; it is not designed here.

## 5. Caveats / IND list
- **The prototype is k = 1 linear (QOFF).** Quadratic, k = 0 and K_c ≥ 2 are designed (§3.1: local, marched exactly), **not run**. The Schwarz/DtN Jacobian has not been tried inside Newton.
- **ξ quadrature.** The model's ξ grid (120 nodes, floor 1e-4) defines the operator used here. It cuts the induced tail at s ≳ 1e4. The continuum operator has a slower far tail: g ~ 1/d with no cutoff, so Y_far and q_X must be redone with continuum ξ (305 §3.4). Lemma 322.1 holds unchanged.
- **The induced amplitude near R₀ is set by the source cut.** The cut is the R₀ endpoint, or the inner data (305 "DATA term"). This is the same issue as 319 §1.2. The interior must resolve whatever is there, and the scheme is agnostic to it.
- **The reference** (S 3600, n 960, 2-parameter DtN) carries its own error of ~2e-9 at s ≤ 600. So the Schwarz-sweep agreement of 2–4e-9 is at the reference floor.
- **Y_ifc ≈ 7e-12** is a linear rescale, not recomputed.
- **The true-trace threshold** 5.5–9.2e-8 is from a local K_c 4, n 64 street312 rerun at c_N 0.146. The pod K_c 8 run gives Ĝ 40.05 (consistent). With c_N 0.368 the local K_c 4 rerun folds at λ 0.91; the pod reached λ = 1 at its settings.
- **Not touched:** the street312 Newton itself, and every MODEL coupling (312/319).

## 6. Next (pieces 3–5 hooks)
1. Port 3.1 into the street solver (`street322.py`).
   - Interior: affine CGL with n_k per harmonic, and the ξ-ODE BS block (already in `interior322.ops`).
   - Exterior: march with the quadratic and k = 0 terms. Use a cubic or h ≤ 0.05 march.
   - Newton with the DtN Jacobian.
   - Re-measure Y_K, Z₁^{proj,int}, Ĝ at K_c 8 on the pod (N ≈ 1.1e4).
2. Arb: §3.5 table, with continuum ξ.
3. Decide whether X = 900 holds (measure the u-class Born ratio).

## Pod command (once `street322.py` exists; prototype only today)
```
cd /root/cyl/prod/final_proof/scripts/a322 && KC=1 TRACE_JSON=trace322_R300_ledger.json bash run322.sh   # local, ~40 min, reproduces every number above
```

## Referee (v74, 2026-10-01) — ACCEPTED_WITH_NOTES
- The diagnosis is consistent with 321/323. Lemma 322.1 (separable kernel ⇒ 2n_ξ interface moments) is accepted as algebra.
- 322 and 323 are **two different, unreconciled interior schemes**. 322 uses a single channel with affine Chebyshev on S = 1200, which needs n ≳ 1.2|θ|S/2 ≈ 320 per harmonic (≈ 660 for nonlinear carriers). 323 uses a two-channel u + e^{-iθs}v with n ≈ 64. 322's ~4e-9 matching/Schwarz error is measured against **its own** interior. Nobody has shown it is preserved when 323's interior is coupled to 322's marched exterior. 323's own tail closure (τ_q v(X), leading-order) is a third, cruder interface (3–7e-9 for k = 1, 1e-4 relative for k = 3).
- "Theorem PROVED" refers to the a-posteriori composite-residual structure only. All numbers are IND, and the prototype is k = 1, linear, QOFF.
- Owed: one pipeline, either the 323 interior + 322 exterior march + Lemma 322.1 interface or the 323 closure, with the interface defect measured at k = 1, 2, 3 and K_c ≥ 2 nonlinear.
