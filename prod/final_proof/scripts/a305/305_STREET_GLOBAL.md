# 305 — Street enclosure U′ on x ≥ R₀ = 300 as a GLOBAL-in-x problem (non-causal BS core): formulation, Galerkin NK theorem, O16/O17, prototype

Inputs: 296 (A1 REQUIRED, A2 merged), 289 (+Referee v63: non-causal core, n′₁ gauged ≈ 1.3, K_c ≈ 10 IND), 283 (Theorem U′, U′-NK, W¼, input list §2.4), 284 (c_J,eff), 274 (§1 majorant), 271 (§1.2 far-field equation, §6 pod), 294 (O16/O17 rows), ledger v64.
Provisional inputs (task, NOT measured): A₁(200) = 0.80 decaying with γ₁ = 4.75e-3 ⇒ **A₁(300) = 0.4975**; A₂(200) = 8.1e-3, A₃(200) = 2.1e-3 (slaved decay jγ₁ ⇒ 3.1e-3, 5.1e-4 at 300); DNS fit |c_k|(R = 300), k = 0..7: 4.3, 3.4, 0.43, 0.31, 0.063, 0.026, 0.010, 0.0047 (used only as ratios c_k/c₁ × A₁(300): scenario "dns").
ν = 2/65, Ω = 0.45660, D = 1.4557, β = ⅛, c_J 0.43 (|j| = 1) / 0.15, c_N 7.47 (and 0.146), C_OU = 1, ‖M₁‖ = 1.625e-2 (200/x)^{½}.
Scripts (`scripts/a305/`, numpy float ⇒ **every number below is IND**):
- `street305.py` — the global-in-x Galerkin prototype (§2, §5); env-driven, logs/JSON `street305_K*.{log,json}`.
- `summary305.py` — the table of §5 with the correctly normalised NK threshold (supersedes the `B_S`/`Y_S` line printed by street305.py, which mixes G_core with the already-preconditioned Z2_S).
- `run305.sh` — the batch actually run (2 cores, ≤ 7 GB); `summary305.log` — the §5 table.
No other doc or script edited (perron283/289 imported unchanged).

## 0. Verdict
| # | item | status | key numbers (IND) |
|---|---|---|---|
| a | Function-space formulation (weights W = (x/R₀)^{¼}, core 𝒦 = {1 ≤ \|k\| ≤ K_c} with the exact BS, analytic tail via 289's majorant) | **SPECIFIED** (§1) | — |
| a′ | Well-posedness of the core as a Fredholm problem (I − T_𝒦 on zero traces, T_𝒦 compact on X_𝒦) | **CLOSED as structure** (§1.4); invertibility is a computed statement (Z-bound) | — |
| b | Galerkin/collocation discretisation + a-posteriori radii-polynomial theorem (Theorem 305) | **CLOSED as a theorem** (§3); every constant listed with its arb recipe (§3.4) | — |
| b′ | Linear contraction (U′ small gain with the core inverted globally) | **CLOSES at K_c = 8 (IND)**, fails at K_c ≤ 6 | r = 4.40 / 2.50 / 1.07 / **0.576** at K_c = 2/4/6/8 (trace amps); dns amps: 1.42 (K_c 6) / **0.691** (K_c 8) |
| b″ | Quadratic NK closure (Y vs Z2) | **FAILS at present residual sizes (IND)** | needs Y_w ≲ **5.8e-9** (K_c 8: B̂ = 719, Z2_S = 83.5; threshold 1/(4B̂²Z₂), [319 erratum: was 4e-6 = 1/(4B̂Z₂)]); available street residual ~1e-2 (271 §7) ⇒ gap ~10³–10⁴ |
| c | O16 row (street → A): formula and value | **REDUCED** (formula; value IND) | Lip_{0S} = 0.193 (c_N 0.146) / 9.88 (c_N 7.47) |
| c′ | O17 (A → street Lipschitz) with the TRUE core inverse | **REDUCED** (formula + first number, IND) | L_{S0} = 18.6 (K_c ≥ 6) vs 3.1 with the diagonal only; loop √(L_{0S}L_{S0}) = **1.9** (c_N 0.146) / 13.6 (7.47) — **loop FAILS (IND)** |
| d | Prototype + pod template | **DONE** (§5, §6) | Z0 = ‖I − A_N L_N‖ ≤ 3e-12 at every K_c |
| Overall | A1 (street U′ at R₀ = 300) | **REDUCED → BLOCKED on two items:** (i) Y_w ≲ 5.8e-9 [319 erratum; was 4e-6] (the street approximation x̄ must be a near-exact solution, not a march/DNS fit), (ii) the A↔S loop 1.9–14 > 1 | the linear operator is invertible at K_c = 8 (IND) — the obstruction is no longer the core |

## 1. Function spaces (item a)

### 1.1 Unknowns
Far-field equation (271 §1.2, 283 §2.3): x̄ = enclosed street (Σ_k x̄_k, amplitudes a_k(s), s = x − R₀), perturbation h = Σ_{k≠0} h_k,
  𝕃h = −Y − 𝔑(h, h),  h(R₀) = a − a_x̄ (trace defect).
Per harmonic, the 242/271 representation in the y-frame:
  ω_k(x, y) = e^{λ_k x}(x√ν)^{−1} φ_k(x, η),  η = y/√(νx),  φ_k(x, ·) ∈ H_β (Gaussian-weighted L², β = ⅛),
and y_k(s) := e^{−i θ_k s}φ_k with θ_k = Im λ_k (gauges out the carrier phase; only the slow envelope remains).

### 1.2 Norms
- Core (k ∈ 𝒦 = {1 ≤ |k| ≤ K_c}): ‖h_𝒦‖_X := max_{k∈𝒦} sup_{x ≥ R₀} W(x)‖φ_k(x)‖_{H_β},  **W(x) = (x/R₀)^{¼}** (283 c1/c2: row 0 of Z2 finite iff α ≥ ¼; polynomial not exponential, so the trace field and the band |ξ| < σ stay bounded).
- Tail (k ∈ 𝒯 = {|k| > K_c}): ‖h_𝒯‖_X := max_{k∈𝒯} v_k^{−1} sup W‖φ_k‖, v = Perron vector of the tail block of 289's majorant M (max-normalised).
- Source space S: same weights on the source of the envelope equation (per unit x).
- Joint: ‖h‖_w = max(‖h_𝒦‖/w_𝒦, ‖h_𝒯‖/w_𝒯), (w_𝒦, w_𝒯) = Perron vector of the 2×2 small-gain matrix (§3.2).
- Parity: everything is posed in Fix(S) (odd Hermite class); all blocks preserve it (283 §2.2 step 5).

### 1.3 The operator (core)
𝕃_𝒦 = 𝔇_𝒦 − 𝔈_𝒦𝒦 − 𝔈^{nl}_𝒦𝒦, acting on y_𝒦:
- 𝔇_k: y_k′ + γ_k y_k (Lemma E diagonal; γ₁ = 4.75e-3, γ_k = −Re λ_k, k ≥ 2), trace y_k(0) = a_k.
- 𝔈_kl (k ≠ l): street couplings, e_kl(s) = −c_J(|j|)(C_|j| + C′_|l|)a_|j|(s)e^{i(θ_j+θ_l−θ_k)s}, j = k − l (271 C_{j,l} with the 289 N1 fix C′ = Lemma N1′). In production: replaced by the projected Jacobian of the true street profiles (`jac.py`), see §3.4 row J.
- 𝔈^{nl}_kk: the exact-minus-local Biot–Savart, **non-causal**: per y-Fourier mode ξ,
  (S_k y)(x) = Σ_ξ Q_k(x, ξ)∫_{R₀}^∞ ½ sgn(x − x′)e^{−|ξ||x−x′|}e^{iθ_k(x′−x)}P_k(x′, ξ)(x/x′)y(x′)dx′,
  minus its frozen-x local value ℓ_k(x)y(x) (already inside γ_k), scaled by ‖M_k‖(x)/|ℓ_k(x)|. Kernel: exact half-plane-free Green's function of Δψ = ω in x (the R₀ boundary is the matching surface; the inner-domain contribution is a DATA term in Y, 271 §1.2).

### 1.4 Structure lemma (CLOSED as structure)
On zero traces, 𝕃_𝒦 = 𝔇_𝒦(I − T_𝒦), T_𝒦 := 𝔇_𝒦^{−1}(𝔈_𝒦𝒦 + 𝔈^{nl}_𝒦𝒦).
- 𝔇_k^{−1} is Volterra with kernel e^{−γ_k(s−t)}, bounded X ← S with gain G_W(γ_k, 0) (≈ 1/γ_k; 219 at k = 1, matches `G_diag` = 219.1).
- 𝔈_𝒦𝒦: multiplication by bounded continuous coefficients (a_j(s) decays like e^{−|j|γ₁s}).
- 𝔈^{nl}: integral operator with kernel ∫ dξ Q P e^{−|ξ||x−x′|}(x/x′), continuous off the diagonal, absolutely integrable in x′ under the W-weights (Lemma C of 289: integrand ~ x′^{−5/4} at ξ → 0).
- Hence T_𝒦 maps bounded W-weighted functions to functions with W-bounded derivative (𝔇^{−1} gains one derivative) and decays at ∞ relative to W (coefficients → 0) ⇒ **T_𝒦 is compact on X_𝒦** (Arzelà–Ascoli on [R₀, X] + uniform smallness of the far part, the weight W giving the needed decay since every coefficient carries e^{−γs} or x^{−½}). So I − T_𝒦 is Fredholm of index 0 and invertible iff injective; injectivity is not proved analytically but is a **consequence** of Theorem 305 (Z < 1).
- No x-march: the kernel couples x′ > x. The discretisation is global on [R₀, ∞).

### 1.5 Tail (k ∈ 𝒯, analytic)
As 283/289: 𝔇_𝒯^{−1}(𝔈_𝒯𝒯 + 𝔈^{nl}_𝒯) ≤ q_T + n_𝒯 (tail Perron block of M; c_nl rows n′_k, k > K_c, which are ≤ 0.084 for K_c ≥ 3), 𝔇_𝒯^{−1}𝔈_𝒯𝒦 ≤ c_in. All constants are from `perron289.mat` at R₀ = 300 (W¼, N1, c_J .43/.15, c_N 7.47, trace amplitudes) — the 289 analytic Perron majorant, unchanged.

## 2. Discretisation in x (item b, part 1)
### 2.1 Prototype (what street305.py does)
- Graded mesh s_0 = 0 < … < s_n = S_max = 6000: uniform H0 on [0, S1], then geometric (ratio 1.02–1.04). Runs: (H0, S1, grow) = (3, 600, 1.04) → 310 nodes; (3, 900, 1.02) → 480; refinement (2, 600, 1.04) → 420; (1.5, 900, 1.02) → 814 (K_c = 2 only).
- Unknowns y_k at nodes (P1 hats), |k| ≤ K_c: N = 2K_c·n.
- Rows: Crank–Nicolson (trapezoid) for y′ = (−γ + 𝔈 + 𝔈^{nl})y + g, i.e. collocation of the integrated equation on each cell; first row = trace.
- Nonlocal block: **product integration** of the exact kernel on the hats (closed-form φ₁(u) = (e^u − 1)/u and ψ(u) = ∫₀¹t e^{ut}dt per cell, per ξ), ξ-quadrature on 160 nodes (log-spaced 1e-4…0.05, then linear to 3). Row profile Q = FT of ∂_yΩ̄-shape, source profile P = Gaussian (Oseen width b² = νx); even k use odd profiles (289 convention).
- Beyond S_max: an analytic truncation bound (`nl_trunc_tail`): ≤ 8.5e-3 (k = 1), ≤ 2.3e-4 (k = 3), ≤ 1e-6 (even k) relative to the local block, W-weighted — booked into Z₁ (§3.3, row Z₁^{∞}).
- Inverse: dense LU, A_N := L_N^{−1} (complex double). Z0 = ‖I − A_N L_N‖_W ≤ 3e-12 in every run.

### 2.2 Production discretisation (recommended)
- **Mapped Chebyshev** in t = (s − L)/(s + L) ∈ [−1, 1), L ≈ 300 (≈ 1/(3γ₁), puts half the nodes in the first 300 units where the coefficients vary). Envelopes are smooth in s (carrier gauged out) and decay algebraically ~ W^{−1}e^{−γs}; in t they are analytic on a Bernstein ellipse except at t = 1, where y ~ (1 − t)^{¼+} ⇒ use the W-weighted unknown ỹ = W·y, which tends to a finite limit (possibly 0) at t = 1, and a Chebyshev basis in ỹ.
- Same harmonic set; Hermite truncation in η (n_η = 1 in the prototype: profile-projected; production n_η ≈ 8–16 as erate.py/wr254.py) — this is 283 §2.4 item 11, **OPEN**.
- Nonlocal block in the Chebyshev basis: the x′-integral of the kernel times a Chebyshev polynomial is evaluated by Clenshaw–Curtis on each side of x with the exact exponential as weight (the kernel is smooth on each side; the kink at x′ = x is handled by splitting at the collocation point).
- Size: N ≈ 2K_c·n_η·n_t ≈ 16·8·120 ≈ 1.5e4 at K_c = 8 — dense LU in double on the pod (one heavy job, 15 cores, 66 GB cgroup: fits with ~3.6 GB per complex matrix).

## 3. Theorem 305 (a-posteriori NK for the street subproblem) — CLOSED as a theorem
### 3.1 Setting
Fix K_c, a discretisation Π_N (projection/interpolation onto the Galerkin space of the core; Π_∞ := I − Π_N), the numerical inverse A_N ≈ (Π_N(I − T_𝒦)Π_N)^{−1} on Range Π_N. Approximate inverse of I − T_𝒦 on X_𝒦 (Sloan/iterated form):
  𝒜_𝒦 := A_N Π_N (I + T_𝒦) Π_N + Π_∞(I + T_𝒦)   (acting on preconditioned data 𝔇_𝒦^{−1}g)
— or the simpler 𝒜_𝒦 = A_NΠ_N + Π_∞ when ‖Π_∞T_𝒦‖ is already small (prototype choice).

### 3.2 Hypotheses (all numbers in the W-weighted sup norms of §1.2)
- **(Z0)** ‖I − A_N(I − T_N)‖ ≤ Z₀, T_N := Π_N T_𝒦 Π_N (arb matrix product of the float A_N with the interval matrix of T_N).
- **(Z1-proj)** ‖A_N Π_N T_𝒦 Π_∞‖ + ‖Π_∞ T_𝒦‖ ≤ Z₁^{proj}. With the iterated form, ‖(T_𝒦 − T_N)T_𝒦‖ replaces ‖Π_∞T_𝒦‖ (second order in the mesh).
- **(Z1-∞)** truncation beyond S_max (or beyond the Chebyshev map's resolution) ≤ Z₁^{∞}.
- **(Ĝ)** Ĝ_N := ‖A_N‖ (equals ‖(I − T_𝒦)^{−1}‖ up to (1 − Z)^{−1}).
- **(Z12)** z₁₂ := ‖(I − T_𝒦)^{−1}𝔇_𝒦^{−1}𝔈_𝒦𝒯‖ ≤ Ĝ_N‖ … ‖ — computed **directly** as ‖A_N R env_𝒯‖, env_𝒯(s) = Σ_{l∈𝒯}|e_kl(s)|v_l W^{−1}(s), i.e. without the lossy product Ĝ·ĉ_out.
- **(Tail)** q_T, c_in, n_𝒯 as in §1.5.
- **(Small gain)** 𝔐 := [[Z_𝒦, z₁₂′], [c_in + n_𝒯, q_T + n_𝒯]], Z_𝒦 := Z₀ + Ĝ_N(Z₁^{proj} + Z₁^{∞})/(1 − …) folded into the diagonal, z₁₂′ := (1 + Z_𝒦)z₁₂; ρ(𝔐) =: r < 1, Perron vector (w_𝒦, w_𝒯).
- **(Z2)** Z₂ := sup ‖𝔇^{−1}𝔑(h, h′)‖_w/(‖h‖_w‖h′‖_w) (diagonal-preconditioned quadratic rows; core rows from the Jacobian of the true profiles, tail rows from perron283).
- **(Y)** Y_w := ‖𝔇^{−1}(trace defect, Y)‖_w (residual of the street approximation x̄, diagonal-propagated).
Put B̂ := max(Ĝ_N(1 + Z_𝒦)/w_𝒦, 1/w_𝒯)/(1 − r), Λ := max(Γ_N/w_𝒦, 1/w_𝒯)/(1 − r), Γ_N := ‖A_N(trace columns)‖.

**Theorem 305.** [corrected in 319: the threshold carries B̂², because Y_w is the diagonal-propagated residual, so the fixed-point map obeys ‖h‖_w ≤ B̂(Y_w + Z₂ρ²)] If r < 1 and 4B̂²Z₂Y_w < 1 then, with ρ₋ = (1 − √(1 − 4B̂²Z₂Y_w))/(2B̂Z₂): the far-field equation has a unique solution h with ‖h‖_w ≤ ρ₋ in the ball ‖h‖_w < 1/(2B̂Z₂); it depends Lipschitz on the traces with constant Λ/(1 − 2B̂Z₂ρ). Equivalently (radii polynomial) p(ρ) = B̂Z₂ρ² − ρ + B̂Y_w < 0 for some ρ > 0 (discriminant 1 − 4B̂²Z₂Y_w). If instead Y is the full-inverse correction ‖𝕃⁻¹(trace defect, Y)‖_w (already multiplied by the inverse), the condition is 4B̂Z₂Y < 1.

Proof. (1) Linear part: write (I − T)h = f on X_𝒦 × X_𝒯 with T the full preconditioned coupling. Apply 𝒜 := blockdiag(𝒜_𝒦, I_𝒯). Then 𝒜(I − T) = I − ℰ with the core-core block of ℰ bounded by Z₀ + Ĝ_N(Z₁^{proj} + Z₁^{∞}) (definition of Z's), the core-tail block by z₁₂′, the tail rows by (c_in + n_𝒯, q_T + n_𝒯). Hence ‖ℰ‖_w ≤ r < 1 and I − T is invertible with ‖(I − T)^{−1}‖ ≤ ‖𝒜‖_w/(1 − r) ⇒ ‖𝕃^{−1}𝔇‖_w ≤ B̂. Fredholm alternative is not needed (Neumann series gives existence and uniqueness directly; §1.4 is only the reason a finite N can work). (2) Nonlinear: 283 U′-NK verbatim with B_S → B̂ and S-norms replaced by preconditioned ones. ∎

### 3.3 Status of the hypotheses in the prototype
| constant | prototype value (K_c = 8, mesh 310) | how obtained | status |
|---|---|---|---|
| Z₀ | 2.7e-12 | float ‖I − A_N L_N‖ | IND (arb: §3.4) |
| Z₁^{proj} | **not computed** | estimate: rate ρ_e := γ₁ + ‖e‖_∞ + n-rate ≈ 0.005 + 3.3/219 + 1.37/219 ≈ 0.026 per unit x (phase mismatch θ_j+θ_l−θ_k ≤ 0.033 at k ≤ 9, same order). P1/CN first order: ‖Π_∞T‖ ≲ (h/2)ρ_e ≈ 0.04 at h = 3; × Ĝ_N 132 ⇒ **≈ 5: NOT small** | **OPEN — use the iterated (second-order) form: (h²/8)ρ_e² ≈ 7.6e-4 ⇒ × Ĝ ≈ 0.10 at h = 3, 0.011 at h = 1 (IND sizing)** |
| Z₁^{∞} | 8.5e-3 (k = 1) relative, ×Ĝ ⇒ ≈ 1.1 | `nl_trunc_tail` (IND, uses one integration by parts — assumption) | **OPEN**; S_max ↑ 2e4 needed (bound ∝ (S_max)^{−5/4}) |
| Ĝ_N | 132.4 | ‖(I − T_N)^{−1}‖ on zero traces | IND |
| Γ_N | 58.1 | trace columns | IND |
| z₁₂ | 0.250 (product bound 30.9) | direct | IND |
| q_T, c_in, n_𝒯 | 0.401, 0.326, 0.023 | perron289 at R₀ 300 | IND (majorant constants) |
| r | **0.576** | 2×2 Perron | IND, **excluding Z₁^{proj}, Z₁^{∞}** |
| Z₂ | 83.5 | perron283 street rows, floored weights | IND |
| B̂ | 719 | §3.2 | IND |
| Y_w threshold | **5.8e-9** [319 erratum; was 4.2e-6 from 1/(4B̂Z₂)] | 1/(4B̂²Z₂) | IND |

**Honest reading:** the discrete Z₀ is perfect, but the a-posteriori theorem is only as good as Ĝ_N·Z₁. Because Ĝ_N ≈ 130, every projection/truncation defect is amplified ×130: with the plain (first-order) approximate inverse the projection term is ≈ 5 and the theorem does **not** close on the prototype mesh; with the iterated/Sloan inverse it is ≈ 0.1 (h = 3) / 0.01 (h = 1), and Z₁^{∞} needs S_max ≈ 2e4 (bound ∝ S_max^{−5/4}: 1.1 → ≈ 0.25). So **iterated form + h ≲ 1 + S_max ≈ 2e4** (or mapped Chebyshev) is the production setting; this is a sizing statement, IND.

### 3.4 Every constant, how it is computed in arb (production)
| row | definition | arb recipe |
|---|---|---|
| Z₀ | ‖I − A_N(I − T_N)‖_{W,∞} | python-flint `acb_mat`: entries of T_N enclosed (below), A_N exact floats (no enclosure needed — it is just a chosen matrix); product with ball arithmetic; weighted row-sum max |
| T_N entries: couplings | ∫ hat_i e_kl(s) hat_j over cells, e_kl from the enclosed street profile (Jacobian rows) | `acb` integration of exponentials × polynomials in closed form (φ₁, ψ functions, as in the prototype) with the street amplitude enclosures a_j(s) as interval inputs |
| T_N entries: nonlocal | ∫dξ Q P · closed-form cell integrals | ξ-integral: split [0, ξ₁] (Taylor with remainder, the integrand is analytic in ξ near 0 after the x′^{−5/4} weight), [ξ₁, ξ_max] (`acb_calc_integrate`, Gauss–Legendre with rigorous error), [ξ_max, ∞) (Gaussian tail of Q·P, closed form) |
| Z₁^{proj} | ‖A_N‖·‖(T − T_N)T‖ | analytic: sup\|∂_s²(T²h)\| ≤ ((γ + ‖e‖_∞)² + ‖e′‖_∞ + c_nl″)·‖h‖ from enclosed coefficient sups, times h²/8 per cell (cellwise sup of h) |
| Z₁^{∞} | sources/kernels beyond S_max | closed form: e^{−\|ξ\|(S_max − s)}·(R₀/x)^{5/4} majorant, ξ-integral as above; couplings beyond S_max via a_j(S_max)e^{−jγ₁(s − S_max)} |
| Ĝ_N, Γ_N | weighted row sums of A_N, A_N(trace cols) | `arb_mat` norm of the float matrix (exact), then /(1 − Z₀ − …) |
| z₁₂ | ‖A_N R env_𝒯‖ | env_𝒯 enclosed from a_j and tail weights v (v from the majorant, any positive vector is allowed — Collatz–Wielandt) |
| q_T, c_in, n_𝒯 | tail majorant | perron289 rows in `arb` (closed-form G_W integrals: exact-exponential trapezoid → replace by `arb` quadrature of e^{−γ(s−t)}W(t)^{−1}W(s)) |
| Z₂ | quadratic rows | core: Jacobian-of-street c_J (true profiles, `jac.py` arb version) × G_W; tail: perron283 rows |
| Y_w | ‖𝔇^{−1}Y‖ | residual of x̄ evaluated in arb on the enclosed street (271 §7 item 2 list: one-way defect, c-division, frozen-x BS, profile δ, ρ_R, w_R·∇ω_R) |

## 4. Coupling row O16 and constant O17 (item c)
### 4.1 O16: street → A (k = 0 forcing), Lip_{0S}
- k = 0 Reynolds forcing: f₀ = −Σ_{k≠0}∇·(u_k ⊗ u_{−k}); linearised at the street: δf₀ = −2Re Σ_k ∇·(ū_k ⊗ δu_{−k} + δu_k ⊗ ū_{−k})/2-symmetrised.
- In Theorem A's norm (D_w on k = 0 sources, 195 §3) and street X (W¼): **Lip_{0S} = 2c_N Σ_{l≥1} a_l(R₀)·D_w(l)/D_w2·v_l** (perron283 row 0; D_w(l) = sup over unit τ-windows of the x^{½}e^{−2lγ₁s}/W² integral; the W¼ is what makes it finite, 283 c1).
- Values (R₀ = 300, A₁ 0.4975, v = 1 on the core): **0.193 (c_N 0.146, model) / 9.88 (c_N 7.47, chain)**; dns amplitudes: 0.223 / 11.4. Dominated (> 99 %) by l = 1.
- Architecture: block-triangular row A_{0S} (254): the k = 0 unknown solves 𝓛_A h₀ = −Lip_{0S}-row·h_S + …; implemented in the joint NK as the off-diagonal block of the 2×2 (A, S) system (not yet in 01/102/291 — 294 O16 "not implemented" stands).

### 4.2 O17: A → street, L_{S0} with the true core inverse
- δ(street equation) from a k = 0 perturbation h₀: ū₀-advection of ω̄_k plus u_k·∇δω₀: g_k = −(|λ_k| + ‖M‖/ε·|λ₁|/|λ_k|)·s_w·a_k(s)·1.25·h₀ (284 F2 factor 1.25, s_w = 0.10 per unit of h₀ in Theorem A's norm; profile-sup model).
- **L_{S0} := ‖𝕃_𝒦^{−1}(0, g)‖_X per unit ‖h₀‖** computed with the global core inverse: **18.6** (K_c ≥ 6; 11.7 at K_c 2), vs **3.1** with the diagonal 𝔇^{−1} only. The ×6 is the core amplification (Ĝ-type).
- Loop: Z1 picks up L_{0S}·L_{S0} (the A-block's own inverse norm multiplies it once more): √(L_{0S}L_{S0}) = **1.90 (c_N 0.146) / 13.6 (c_N 7.47)** — the product L_{0S}L_{S0} = 3.6 (best case) must be < (1 − Z1_A)(1 − r) ≈ 0.3 ⇒ **short by ×12 at the most favourable c_N (IND).**
- Analytic bound form (for the eventual proof): L_{S0} ≤ max_k B̂·Σ_k (|λ_k| + ‖M_k‖/|c_k|)·s_w·sup_s W a_k(s)·C_profile — every factor exists already (B̂ §3, a_k from trace242, C_profile from 284 F2); only B̂ needs the pod.

## 5. Prototype results (item d) — `summary305.py street305_K*.json` (float ⇒ IND)
Mesh (3, 600, 1.04) = 310 nodes unless noted; S_max = 6000; c_J .43/.15; c_N 7.47; trace amplitudes A(300) = (0.4975, 3.1e-3, 5.1e-4, slaved) unless "dns".

| run | K_c | amps | n_x | Γ_N | Ĝ_N | ‖𝔇⁻¹𝔈^{nl}‖ | ‖𝔇⁻¹𝔈‖ | z₁₂ direct | r (product Ĝĉ_out) | c_in+n_𝒯 | q_T+n_𝒯 | **r** | B̂ | Z₂ | **Y_w max** | L_{S0} | loop c_N .146 / 7.47 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| K2 | 2 | trace | 480 | 11.2 | 20.6 | 1.70 | 3.31 | 12.3 | 6.45 | 1.080 | 1.365 | 4.40 | ∞ | 64.5 | — | 11.7 | 1.50 / 10.7 |
| K4 | 4 | trace | 310 | 50.1 | 103.3 | 1.37 | 3.31 | 9.25 | 5.85 | 0.497 | 0.663 | 2.50 | ∞ | 48.7 | — | 18.5 | 1.89 / 13.5 |
| K6 | 6 | trace | 310 | 57.5 | 129.2 | 1.37 | 3.31 | 1.49 | 4.45 | 0.401 | 0.507 | 1.07 | ∞ | 51.7 | — | 18.6 | 1.90 / 13.6 |
| K6 dns | 6 | dns | 310 | 52.3 | 118.4 | 1.37 | 3.73 | 2.96 | 4.66 | 0.423 | 0.532 | 1.42 | ∞ | 51.7 | — | 16.1 | 1.89 / 13.6 |
| **K8** | 8 | trace | 310 | 58.1 | 132.4 | 1.37 | 3.31 | **0.250** | 3.50 | 0.349 | 0.424 | **0.576** | 719 | 83.5 | **5.8e-9** [319; was 4.2e-6] | 18.6 | 1.90 / 13.6 |
| **K8 dns** | 8 | dns | 310 | 52.8 | 121.6 | 1.37 | 3.73 | **0.458** | 3.70 | 0.367 | 0.448 | **0.691** | 594 | 83.5 | **5.0e-6** | 16.1 | 1.89 / 13.6 |

Mesh checks: K_c = 2 at n_x 310 / 480 / 814 (H0 3/3/1.5): Ĝ 20.6 / 20.6 / 20.9, Γ 11.2 (all), ‖𝔇⁻¹𝔈^{nl}‖ 1.37 / 1.70 / 1.91 (the only mesh-sensitive number); H0 0.75 (K_c 2, earlier code version): Ĝ 21.05, ‖𝔇⁻¹𝔈^{nl}‖ 1.97. K_c = 8 at n_x 420 was OOM-killed locally (7 GB box) — refinement at K_c = 8 is a pod item. All-moduli majorant mode (MAJ = 1, phases dropped, K_c 2, earlier code version): Ĝ = 2458 vs 20.9 — **the carrier/coupling phases are worth ×100; any majorant that drops them cannot close** (cf. 289 q_𝒦 ≈ 8). Logs `street305_K2_h075.log`, `street305_K2_maj.log` predate the z₁₂ patch (their "small-gain r" is the product form).

Readings:
1. ‖𝔇^{−1}𝔈^{nl}‖ = 1.37 (mesh 310) / 1.70 (480) / 1.91 (814, K_c 2) — consistent with the 289 Referee's gauged n′₁ ≈ 1.3 and **not** 6.2; mesh-sensitive by +40 % (under-resolved near x′ = x on coarse meshes).
2. The core inverse is large (Ĝ ≈ 100–130, Γ ≈ 50–60; diagonal alone 1/γ₁ = 219 in G form) — the street couplings ‖𝔇^{−1}𝔈‖ = 3.3 (dns 3.7) are O(1) multiples of the slow decay, i.e. the linearised street is far from perturbative, as 296 §0 predicted.
3. The product route Ĝ·ĉ_out never closes (r_prod 3.5–6.5) — **the direct z₁₂ is what makes K_c = 8 close** (0.25 vs 30.9).
4. K_c = 8 closes linearly (r = 0.576) with trace amplitudes; dns amplitudes (a₂/a₁ = 0.126 rather than 6e-3) are worse at K_c = 6 (1.42 vs 1.07).
5. NK: B̂²Z₂ ≈ 4.3e7 ⇒ Y_w ≲ 5.8e-9 [319 erratum: was "B̂Z₂ ≈ 6e4 ⇒ 4e-6", a missing factor B̂]. This is the decisive new number: **the street approximation x̄ must have a diagonal-propagated residual ≲ 4e-6** (relative to the k = 1 trace unit), ~10³ below the 271 §7 estimate (Y_v ≲ 1e-2). Lever: replace x̄ by the Newton-refined solution of the discrete global problem itself (the pod does the Newton solve of the nonlinear Galerkin system; Y then is only the Galerkin/η-truncation defect, which is the right size to make 4e-6 plausible) — **this is the recommended production design**: U′-NK around the *computed* global street, not around the march.
6. O16/O17 loop fails (1.9 at best). Levers: (i) c_N from the orbit (0.146 model vs 7.47 chain is ×50 — the decisive uncertainty), (ii) O17's forcing model is the crude profile-sup (s_w, 1.25); (iii) put k = 0 on [300, ∞) inside the same global Galerkin system (then the loop is inverted, not small-gained — removes O17 as a smallness condition entirely, cost: Theorem A's similarity block discretised alongside).

## 6. Pod inputs and commands
Exact orbit inputs needed (all at r = R₀ = 300, i.e. the GAL_R = 300 orbit):
| # | input | from | enters |
|---|---|---|---|
| 1 | A_k(300), k = 1..7, γ_k (κ_k − μ_k), Ω, D | `trace242.py` at GAL_R = 300 | a_j(s), γ, all rows |
| 2 | c_J per block (true profiles), c_N | `jac.py` on the k = 1 arc trace; 254 §4.4 | 𝔈, Z₂, O16 |
| 3 | ‖M_k‖ decay (M-decay) | 221/271 recipe at R = 300 | 𝔈^{nl} scale |
| 4 | street profile p_j(η) (Hermite coefficients) | trace242 arcs | production n_η > 1 |
| 5 | Theorem A norms of h₀ (s_w), b0_A | 291 rerun (B3) | O17, loop |
```
# 1. traces at r = 300 (GAL_R must equal the orbit's meta R)
cd /root/cyl/prod/final_proof/scripts/a242
BETA=0.125 GAL_R=300 OMP_NUM_THREADS=1 python3 trace242.py $ORBIT_NPZ 1.4557 11      # -> trace242_<orbit>.json
# 2. the global street prototype on the measured traces (K_c = 8; one heavy job at a time, quota 15.3 cores)
cd ../a305
TRACE_JSON=../a242/trace242_<orbit>.json GAL_R=300 R0=300 KC=8 H0=1.0 S1=900 GROW=1.02 SMAX=20000 \
  OMP_NUM_THREADS=14 OUT=street305_K8_pod.json python3 street305.py > street305_K8_pod.log 2>&1
TRACE_JSON=../a242/trace242_<orbit>.json GAL_R=300 R0=300 KC=10 H0=1.0 S1=900 GROW=1.02 SMAX=20000 \
  OMP_NUM_THREADS=14 OUT=street305_K10_pod.json python3 street305.py > street305_K10_pod.log 2>&1
python3 summary305.py street305_K*_pod.json
```
- TRACE_JSON overrides A_k(R₀), γ₁, Ω, D (asserts json R = R₀). The tail majorant (perron283/289) still uses its own γ₁/Ω defaults — edit their argv if the measured γ₁ differs by > 5 %.
- Memory: N = 2K_c·n_x; at K_c = 8, H0 = 1, S1 = 900, grow 1.02, S_max 2e4 ⇒ n_x ≈ 1000, N ≈ 16 000 ⇒ ≈ 4 GB per complex matrix, ~8 alive ⇒ ~32 GB (fits the 66 GB cgroup). Time: O(N³) ≈ 4e12 flop per inverse/product, ~6 such ⇒ ~30–60 min on 14 cores.
- Report: the summary305 line (r, B̂, Z₂, Y_w threshold, L_{S0}, loop).

## 7. Status list
| item | status |
|---|---|
| (a) formulation (spaces, weights W¼, K_c split, analytic tail) | **SPECIFIED** |
| core compactness / Fredholm structure | **CLOSED as structure** |
| (b) Theorem 305 (a-posteriori radii-polynomial for the global core + tail) | **CLOSED as a theorem**; constants listed with arb recipes |
| linear small gain at K_c = 8 (trace amps) | **IND, r = 0.576 — but excluding Z₁^{proj} (≈ 5 first-order on the P1 prototype; ≈ 0.1 with the iterated form ⇒ use it, h ≲ 1, or Chebyshev) and Z₁^{∞} (≈ 1.1 ⇒ S_max ≈ 2e4)** |
| quadratic NK | **FAILS IND** at current residuals: needs Y_w ≲ 5.8e-9 [319; was 4e-6] ⇒ Newton-refined global street as x̄ (design change, recommended) |
| (c) O16 formula/value | **REDUCED**: 0.193 / 9.88 (c_N 0.146 / 7.47) |
| (c) O17 with true inverse | **REDUCED**: L_{S0} = 18.6; loop 1.9–13.6 **FAILS IND**; lever: put k = 0 on x ≥ 300 into the same global solve |
| (d) prototype + pod template | **DONE** |
| still OPEN | c_J, c_N from the orbit; n_η > 1 (Hermite) and its remainder; C_OU; the gauged c_nl in the tail rows (still 289's crude table); everything float |

## Referee
**Verdict: ACCEPTED_WITH_NOTES** (it is a reduction, and the doc's own status BLOCKED stands).
- Rerun: `summary305.py street305_K{2,4,6,6_dns,8,8_dns}.json` reproduces summary305.log byte for byte. Y_w threshold 1/(4·719·83.5) = 4.16e-6 checks. **[319 erratum: the threshold is 1/(4·719²·83.5) = 5.78e-9; summary305.py corrected (B·B) and summary305.log regenerated.]**
- **r = 0.576 is not a closure.** It leaves out Z₁^{proj} (≈ 5 on the P1 mesh) and Z₁^{∞} (≈ 1.1 after ×Ĝ). Z₁^{∞} alone already pushes Z_𝒦 past 1. So "CLOSES at K_c = 8" in §0 row b′ must read "closes EXCLUDING the projection/truncation defects". As written, the linear statement is a necessary condition, not a sufficient one.
- All amplitudes are provisional task inputs (A₁(300) = 0.4975 extrapolated, not measured). The c_N spread (×50) controls O16 and the loop. Every number is IND (float). `nl_trunc_tail` relies on an asserted integration by parts.
- Theorem 305: the structure (Sloan/iterated approximate inverse, 2×2 Perron small gain, radii polynomial) is standard and accepted as a theorem template. Compactness of T_𝒦 at x → ∞ relies on coefficient decay relative to W¼. That is fine for 𝔈, but for 𝔈^{nl} it rests on 289 Lemma C (x′^{−5/4}), which is accepted.
- The B_S/Y_S line printed in the street305 JSON (1.2e-10) is the superseded normalisation. Don't cite it.
