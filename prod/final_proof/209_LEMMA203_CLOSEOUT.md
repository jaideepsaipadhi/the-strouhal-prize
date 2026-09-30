# 209. Lemma 203 closeout: G3 (time-dependent coefficients), certified U∞/g/C_χ, the Lemma-P m-tail, and the ψ gauge

Inputs: 203 (+ its referee section), 194, scripts/pin203b.py, sweep203.py, 105 §cut and v30 amendment, 154 row A₃, BASIS_SPEC,
gal_core/gal_basis, y_direct2.py, gs_sup.py (164). ν = 2/65, J = 16 (orbit τ-bandwidth), S₁ = [37, 50] (core, R₂ = 100),
S₂ = [20, 24] (exterior).
New scripts (all in scripts/):
- `usup209.py`: sups of the total orbit field. Same rigour label as gs_sup (164): exact basis in arb plus a-priori IEEE bounds. 47 s.
- `tail209.py`: closed forms in arb for the Lemma-P m-tail and for C_χ, Λ_S. RIGOROUS.
- `g3_209.py`: the time-dependent bound (float).

Run commands: `python3 usup209.py 1 100`, `python3 tail209.py`, `python3 g3_209.py 0.4355 {1|0} {core|ext}`.

**Orbit caveat (applies to every certified number in §2).** The only orbit npz in the container is pol_k16
(16,10,48,16; Ω = 0.441435; |R| = 4.8e-11). The production orbit s2_k16 (16,14,160,16; Ω = 0.4365432) is on the pod only.
db_orbit_R100_*.npz holds only the k = 0 and k = 1 harmonics, so it cannot bound sup_τ. **POD:**
`ORBIT=<s2_k16.npz> python3 usup209.py 1 100` and `python3 gs_sup.py <s2_k16.npz>` (GS_PROCS=64).

## 0. Verdict
| item | status |
|---|---|
| 1. G3: Lemma 203 with time-periodic coefficients | **PROVED (structure) on the tail block \|k\| ≥ K**: weighted energy identities with no frozen-coefficient step. Extra constants: bandwidth J and Λ₁, Λ₁′. Numbers IND only through the pinning scale constants (α, γ, β̂) |
| 2a. U∞ = sup_{τ,x∈D}\|U\| | **CERTIFIED for pol_k16: ≤ 1.3895** (grid 1.2567). The 203 value 1.2355 was mean-only and float. Production orbit: POD |
| 2b. g | **CERTIFIED for pol_k16** (gs_sup, 164): g_f = sup\|∇U\|_op ≤ 8.2634, g_sym = sup\|sym∇U\| ≤ 4.1304. **The 203 sweep used g = 8 < 8.2634: invalid as a bound; corrected here** |
| 2c. ring constants g_S, G_ω | **CERTIFIED (pol_k16), time-dependent**: S₁: g_S ≤ 0.3365, G_ω ≤ 0.5165. 203 used 0.05 / 0.05, which were **mean-only** values: corrected |
| 2d. Λ₁, Λ₁′ (harmonic coupling) | **CERTIFIED (pol_k16), Wiener**: Λ₁ ≤ 1.7767, Λ₁′ ≤ 3.194 |
| 2e. C_χ, Λ_S | **RIGOROUS closed forms**: core C_χ ≤ 1.1936, Λ_S ≤ 46.213; exterior C_χ ≤ 4.1300, Λ_S ≤ 16.497. 203 used 1.0 / 3.5, which are **not** upper bounds (the sharp FD values 0.956 / 3.50 are, IND) |
| 3. Lemma P, m-tail | **CLOSED for all \|m\| ≥ 13** (analytic majorants in arb, geometric decay ≤ 0.27 per step). m ≤ 12 is still IND (pin203b quadrature) |
| 4. ψ gauge | **Core: MATCHES** (ψ(1) = 0 in gal_core, in the v30 stream partition and in y_direct2). **Two corrections needed:** (i) 105 §"Cut of a solution" states a mid-ring gauge, so the text must say ψ(1) = 0; (ii) the exterior (whole-plane X) has no wall, so 203's W2 exterior row is invalid as stated (§4) |
| Decay lemma, time-dependent, certified constants | **REDUCED**: ‖E_c‖ ≤ 75.9 at K = 120 (frozen 203: 54.4), rate K^{−1/4} |
| Items 9/11 | **OPEN.** x·y ≤ 2.5 needs K ≳ 4·10⁵ (W2) to 6·10⁵ (W0), as in 203 |

## 1. G3: time-dependent coefficients
**Setting.** U(τ, x) = Σ_{|j|≤J} U_j(x)e^{ijτ} is the Galerkin orbit x̄: an exact trig polynomial in τ with J = 16, real, div U = 0,
U = 0 on r = 1. Tail block: Q = projection onto harmonics |k| ≥ K. The operator is
  𝓛u := Q[Ω∂_τu + (U·∇)u + (u·∇)U − νΔu + ∇p],  u ∈ Q-range, u|_{∂D} = 0, div u = 0,
and 𝓛u = f with f = Π₁y ∈ Q-range, ‖f‖_{L²(τ,x)} = B. This is the operator on Ê at |k| ≥ K_E: per harmonic couplings k ↔ k ± j,
|j| ≤ J, projected back to the tail. The frozen version of 203 is the special case U = U₀.

Notation:
- |D| = |∂_τ| (symbol |k|) and H = the time-Hilbert transform (symbol −i sgn k). On the tail, H is unitary and |D|H = −∂_τ.
- ‖u‖_s := ‖|D|^s u‖ and ‖u‖_{−1,s} := ‖∇K|D|^s u‖, with K the Dirichlet Stokes inverse (time-independent, commutes with |D| and H).
- Certified constants (§2): U∞, g_f = sup|∇U|_op, g_sym = sup|sym∇U|, Λ₁ = Σ_{j≠0}|j| sup_x|U_j|, Λ₁′ = Σ_{j≠0}|j| sup_x|∇U_j|_op.
- θ_a(K) := a(1 + J/K)^{a+1}.

**Lemma W (weight conjugation).** For a multiplier V of τ-bandwidth J and 0 ≤ a ≤ 2, on tail fields:
  ‖Q|D|^{±a}V|D|^{∓a}Q − QVQ‖ ≤ θ_a Λ[V]/K,  Λ[V] = Σ_{j≠0}|j| sup_x|V_j|.
*Proof.* The entry at (k, k−j) is V_j((|k|/|k−j|)^{±a} − 1). By the mean value theorem, and since |k|, |k−j| ≥ K with ||k| − |k−j|| ≤ J,
this is ≤ a|j|K^{−1}(1 + J/K)^{a+1}·sup|V_j|. Each τ-shift is an isometry. ∎

**Step 1_w (s = ½). Unknowns T := ‖∂_τu‖ and Y := ‖∇u‖_{1/2}.**
- Pair with −∂_τu, i.e. the real L²(τ,x) pairing. Then ⟨Ω∂_τu, ∂_τu⟩ = ΩT². The viscous term gives ν∫∂_τ(½|∇u|²) = 0 and the pressure gives 0.
  Advection is pointwise in τ: ≤ U∞‖∇u‖T + g_f‖u‖T. With ‖∇u‖ ≤ K^{−1/2}Y and ‖u‖ ≤ T/K:
  **(Ω − g_f/K)T ≤ B + U∞K^{−1/2}Y.**
- Pair with |D|u, real part. The Ω∂_τ term is purely imaginary and the viscous term is νY². Split |D| = |D|^{1/2}|D|^{1/2}. The transport
  part ⟨(U·∇)|D|^{1/2}u, |D|^{1/2}u⟩ is imaginary, which leaves the Lemma-W commutators:
  **νY² ≤ BT + θ_{1/2}Λ₁K^{−3/2}TY + (g_sym + θ_{1/2}Λ₁′/K)T²/K.**
- Together these give a closed quadratic in Y for every K ≥ 64 at these constants (g3_209). No frozen-coefficient step and no Ωk > 2g
  condition are needed. The Im part pairs with ∂_τu, so the U_j-coupling never needs a commutator there.

**Step 3_w (s = ¾). Unknown X := ‖u₁‖_{−1,5/4}.** Set u₁ = u − F with F = (Ω∂_τ)^{−1}f, so ‖F‖_s ≤ K^{s−1}B/Ω. The case F ∉ H¹₀ is
handled by 203 §2's density argument, applied per τ-harmonic.
- Pair with Z = |D|^{3/2}HKu₁. The Ω∂_τ term gives −ΩX². The viscous term ν⟨u₁, |D|^{3/2}Hu₁⟩ = 0 (the ±k terms cancel), and the pressure drops out.
- Advection, integrated by parts pointwise in τ and conjugated by Lemma W with a = 1:
  ≤ 2(U∞ + θ₁Λ₁/K)‖u₁‖₁‖u₁‖_{−1,1/2}, where ‖u₁‖_{−1,1/2} ≤ K^{−3/4}X.
- Data: ν‖F‖_{1/2}‖u₁‖₁ + 2U₁‖F‖₁K^{−3/4}X.
- Result: **ΩX² ≤ PX + Q** with U₁ = U∞ + θ₁Λ₁/K, b₁ = T + B/Ω, P = 2U₁K^{−3/4}(b₁ + B/Ω) and Q = νK^{−1/2}Bb₁/Ω.

**Step 4_w (ring residual).** The commutator of Ω∂_τ with the cut gives ΩC_χ‖∂_τψ₁‖_S. Apply Lemma P per harmonic k with
δ_k = δ₀(K/|k|)^{1/2} ≤ δ₀, using the scale bounds A*(δ) ≤ α/√δ, B*(δ)ℓ(δ) ≤ γδ^{3/2} and B*(δ) ≤ β̂√δ on δ ≤ δ₀. Then:
  **T1 = C_χ[Ωα δ₀^{−1/2}K^{−1/4}X + Ωγ δ₀^{3/2}K^{1/2}Y + β̂√δ₀ μ]**,  μ ∈ {1 (W0), 0 (W2)} per unit B.
T2 and T3 are 203's formulas, evaluated pointwise in τ with sup_τ constants: ‖∇u‖ ≤ K^{−1/2}Y, ‖u‖ ≤ T/K, Ψ₀ ≤ T1/(ΩC_χK),
and ring sups g_S, G_ω taken over (τ, x ∈ S).
The frozen-k proof in 203 bounds each k separately. δ_k can depend on k here because Lemma P is spatial and per-harmonic; only the
weighted aggregates X and Y come from the coupled energy identities.

**Numbers** (g3_209, Ω = Ω_lo = 0.4355, certified constants of §2, α/γ/β̂ IND), per unit B:
| K | 120 | 240 | 960 | 7680 | 1.23e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|---|---|
| core W0 ‖E_c‖ ≤ | 75.9 | 35.0 | 13.3 | 5.25 | 2.22 | 1.27 | 0.706 |
| core W2 | 71.6 | | | | 1.81 | 1.01 | 0.559 |
| ext W2 ‖E_{e→c}‖ ≤ (subject to §4 (ii)) | 97.5 | | | | 2.47 | 1.38 | 0.763 |
| ‖u‖ ≤ T/K | 0.0835 | 0.0237 | 3.6e-3 | 3.4e-4 | | | |
Scale constants (core): α = 26.05, γ = 13.53, β̂ = 14.49; (ext): 10.28, 5.34, 5.72.
The loss against frozen 203 (54.4 → 75.9 at K = 120) comes from the certified constants (U∞ 1.2355 → 1.3895, g_S, G_ω) and from
θΛ/K (≤ 2 %). **x·y ≤ 2.5 at K ≳ 3.9·10⁵ (W2) and 5.9·10⁵ (W0); ≤ 2.0 at 6–9·10⁵.** Items 9/11 are unchanged: OPEN on 120 ≤ K < K*.

**Remaining in G3.**
- (a) α, γ, β̂ are IND. They come from pin203b on δ ∈ [1e-6, 0.1] (21 points). The small-δ scaling a₀ ~ 26/√δ is observed, not proved.
  δ_k → 0 as k → ∞, so the sup must cover δ ↓ 0. An analytic m = 0 layer asymptotic would close this; it is the same 1-D Gram problem.
- (b) If the pipeline's Y norms carry harmonic weights w_k (72/75/78), the block bound gains a factor sup w_{k±j}/w_k ≤ (1 + J/K)^{s_w}.
  This is not evaluated because the weights are not restated here.

## 2. Certified constants
**U∞, Λ, G_ω (usup209, pol_k16, D = [1, 100], all τ; 1345 cells of width 0.004r).** Two bounds for |U|:
- Grid bound: max over a 64×512 (τ, θ) grid of |rU| at the cell midpoint, plus aliasing (π/N)Σ|m|,|k||coef|, plus (h/2)sup|∂_r(rU)|,
  plus the FFT and eval errors, all divided by r₀.
- Wiener bound: 1 (the base flow ψ_b = (r − 2 + 1/r)sinθ has |U_b|² ≤ max(f/r, f′)² < 1) plus Σ_{k,m} sup r|u_km|/r₀.

| r-range | U∞ (grid bd) | U∞ grid value | Λ₀ = Σ_{j≠0}sup\|U_j\| | Λ₁ | Λ₁′ | G_ω = sup\|∇ω\| (all τ) | G_ω mean only |
|---|---|---|---|---|---|---|---|
| [1, 100] | **1.3895** | 1.2567 | 1.2228 | **1.7767** | **3.194** | 68.0 (wall) | 62.0 |
| S₂ = [20, 24] | 1.305 | 1.128 | 0.881 | 1.299 | 1.665 | **1.173** | 0.0765 |
| S₁ = [37, 50] | 1.203 | 1.070 | 0.529 | 0.651 | 0.583 | **0.5165** | 0.0437 |
- From gs_sup_pol_k16.json (164, certified): g_f ≤ 8.2634 and g_sym ≤ 4.1304 (both at the wall cell), g_S(S₁) ≤ 0.3365, g_S(S₂) ≤ 0.5521.
- **Refinement used:** Step 1's Re part needs only g_sym = 4.13, and only the Im part needs g_f.
- Λ is a Wiener bound, so it is loose. The top harmonic has sup|U₁₆| ≤ 4.7e-9, so the bandwidth J = 16 is effective.
- The G_ω mean-only column reproduces 203's 0.031–0.042 (IND). The time-dependent value is ×12 larger because the shed vortices
  cross the ring. This moves T3 from about 1 % to about 6 % of E at K = 120.

**C_χ and Λ_S (tail209; closed forms in arb, RIGOROUS).** χ = smoothstep(log r) on [a, b], L = log(b/a).
Sup bounds: |χ′| ≤ 3/(2aL), |Δχ| ≤ 6/(aL)², ‖Δχ‖²_S = 2π(a²L³)^{−1}∫₀¹36(1−2t)²e^{−2Lt}dt (arb quadrature).
- **Λ_S.** For v(1) = 0 and any m, |v(r)|² ≤ (log r/2π)‖∇v‖², so Λ_S² = ∫_S r log r dr = [r²(2log r − 1)/4]_a^b.
  Core: 46.213 (FD 46). Ext: 16.497 (FD 16.0).
- **C_χ.** [Δ,χ]v = 2χ′v′ + (Δχ)v. Split v = v(a) + w on S with |v(a)| ≤ ‖∇v‖_{r<a}√(log a/2π) and ‖w‖_S ≤ ‖∇v‖_S(∫_S r log(r/a))^{1/2}.
  Cauchy–Schwarz over the two disjoint gradient pieces gives C_χ ≤ √(c₁² + c₂²), with c₁ = ‖Δχ‖_S√(log a/2π) and
  c₂ = 2sup|χ′| + sup|Δχ|(∫_S r log(r/a))^{1/2}. This holds for every m, since χ is radial and ‖∇v_m‖ ≥ ‖v_m′‖.
  Core: c₁ = 0.939, c₂ = 0.737, **C_χ ≤ 1.1936** (sharp FD 0.956; crude 2|χ′| + |Δχ|Λ_S = 2.50).
  Ext: **C_χ ≤ 4.130** (FD 3.50).
- T2 and T3 sups now use closed forms instead of 203's 20001-point grid: |∇²χ| ≤ (6/L + 3/2)/(a²L), |∇Δχ| ≤ (12/L + 12)/(a³L²).

**What remains for item 2.**
- Every orbit number above is for pol_k16. The production orbit needs the POD rerun (commands in the header).
- Ω: the orbit constants are at Ω = 0.4414, while the bound is evaluated at Ω_lo = 0.4355, the conservative end of I_Ω (154).
- Exterior: 203's E_{e→c} and y_direct2 x-block use the frozen field L_w = e₁ + χ_w(Ū − e₁). For r ≤ 100, |U_w| ≤ max(1, |Ū|) (a convex
  combination) and ∇U_w = χ_w∇Ū + ∇χ_w ⊗ (Ū − e₁). The sup over r ∈ [100, R_e] needs the group-A far-wake mean flow (not done), and so
  does sup|Ū − e₁| on [ρ_a, ρ_b]. **Exterior constants: REDUCED.**

## 3. Lemma P for large m (analytic, all |m| ≥ 13)
Take m ≥ 2 and ‖g‖_{L²(S)} = 1 in the 2-D norm. Write z = K_in u_< on the inner layer, u_< = r^m − r^{−m}, and z = K_out u_> on the outer
layer, u_> = (r/R)^m − (R/r)^m (or r^{−m} if R = ∞). The Wronskian is |C| = 2m(R^m − R^{−m}) (2m if R = ∞). By Cauchy–Schwarz on S:
  |K_in| ≤ S₀^{1−m}/(2m√(2π(2m−2)))·(1 − R^{−2m})^{−1},   |K_out| ≤ S₁^{m+1}/(√(2π(2m+2))·2mR^m(1 − R^{−2m})).
Use the wall zeros u_<(1) = 0 and u_>(R) = 0:
- inner: |z| ≤ 2mδ(1+δ)^m|K_in| and |z′| ≤ 2m(1+δ)^m|K_in|;
- outer: |z| ≤ δw₁|K_out| and |z′| ≤ w₁|K_out|, with w₁ = m(R−δ)^{−1}((R/(R−δ))^m + 1).

With |φ′| ≤ 3/(2δ) and |φ″| ≤ 6/δ²:
  a_m² − 1 ≤ Σ_walls (2|φ′||z′| + |z|(|φ″| + |φ′|/r))²·|layer|,   β_m² ≤ Σ_walls ((|φ′||z| + |z′|)² + m²|z|²/r²)·|layer|.
The powers of δ balance: the bounds scale as δ^{−1} and δ, respectively, the same scaling as a₀², β₀².

**Monotone decay.** Every factor is explicit in m. The majorant ratio m → m+1 is at most (inner) ((1+δ)/S₀)²((m+1)/m)⁴ ≤ 0.016 for
δ ≤ 3, and (outer) (S₁R/(R−δ)²)²((m+1)/m)² ≤ 0.38 (core), and 0 (ext R = ∞). As computed (tail209, 13 ≤ m < 200, all δ): core ≤ 0.267,
ext ≤ 0.043.

**Comparison with m = 0** (the sup the sweep takes), at each δ in DGRID:

| | max_δ (a₁₃² − 1)/(a₀² − 1) | max_δ β₁₃²/β₀² |
|---|---|---|
| core (R = 100) | 6.1e-9 | 1.0e-9 |
| ext (R = 1000 and ∞) | 1.1e-16 | 2.0e-15 |

So **sup_{|m|≥13} a_m ≤ a₀ ≤ A*(δ) and sup β_m ≤ β₀ ≤ B*(δ): Lemma P's m-tail is CLOSED** (majorant rigorous; a₀, β₀ themselves IND).
The same majorant already beats m = 0 from m = 2 in the core at every sampled δ. It does not for ext at δ = 3 (48.6 vs 14.9), so the
statement is made for m ≥ 13. m = 1..12 stay on the pin203b quadrature (IND). That is a 2×2 Gram problem per m with explicit
homogeneous solutions, so interval evaluation is cheap and not done here.

## 4. Gauge check
Lemma P's m = 0 duality needs ψ₁(1) = 0, where u₁ = ∇^⊥ψ₁ and ψ₁ = ψ − ψ_f/(iΩk) (per harmonic; F in §1).
| object | ψ gauge | source | matches? |
|---|---|---|---|
| data Π₁y = ∇^⊥(χ̃₁ψ_y) | ψ_y\|_{r=1} = 0 | 105 v30 amendment, 154 A₃ | yes (ψ_f(1) = 0) |
| core C output (Galerkin, \|k\| < K_E) | ψ = ψ_r = 0 at r = 1 built into the basis (all m); m = 0 flux dof ψ₀(100) free | gal_basis l.11, BASIS_SPEC (72 P3) | yes |
| cut 𝒞_χu = ∇^⊥(χψ) (105 text) | "ψ₀(mid-ring) = 0 for m = 0" | 105 l.56 | **NO**: differs by c∇^⊥χ₁ with c = ψ₀(mid-ring). [Δ,χ]c ≠ 0, so this is a different parametrix |
| measured ring blocks (182/193, y_direct2) | ψ = 0 at r = 1 **and** r = R (Thom, Dirichlet grid) | ke_resolvent.ops/thom | r = 1: yes |
| time tail Ê (\|k\| ≥ K_E, velocity only) | not specified | 105 C-description | must be fixed as ψ(1) = 0 |
**Verdict.** The ψ(1) = 0 gauge is what gal_core, the v30 data partition and every measured E-number use, so Lemma P matches the
pipeline. Required corrections, not made here since 105 is not edited:
- (i) 105 §"Cut of a solution" must read "ψ normalised by ψ|_{r=1} = 0 (all m, all k)", and Ê's velocity output is cut with that ψ.
  The mid-ring gauge was never measured. Its bound |ψ₀| ≤ δ sup|u_θ,0| is local and has no k-decay, so switching to it would lose 203/209.
- (ii) y_direct2 also pins ψ₀(R) = 0. At m = 0 this imposes zero net flux, i.e. a θ-multivalued pressure, which 72 P3 / BASIS_SPEC
  explicitly drop. Lemma P is unaffected: its m = 0 duality never touches the outer wall. Steps 1 and 3 are unaffected too, since
  ⟨∇(cθ), u⟩ = 2πc(ψ(R) − ψ(1)) = 0. But the measured E(120) ≈ 0.014 belongs to the flux-constrained m = 0 problem.
  **IND discrepancy, flagged.**
- (iii) Exterior. X is whole-plane, so 203's W2 row (inner wall, ℓ(δ) from u = 0 at r = 1) does not apply as stated. The x-block of
  y_direct2 keeps a wall, which is already flagged IND there. Fix: the gauge ψ₀(1) := 0 is still a legal choice (a constant), and the
  G̃ duality then holds on r > 1 with no boundary term. But the layer mass has no Poincaré inequality, so ℓ(δ)‖∇u‖ must be replaced by
  a trace bound ‖u₁‖_{L²(1<r<1+δ)} ≤ (2δ(1+δ))^{1/2}(‖u₁‖‖∇u₁‖ + ‖u₁‖²)^{1/2} (1-D Agmon). The δ-balance gives the same k^{−1/4} rate
  with different constants. **Not evaluated: E_{e→c} is OPEN at this point.** Also, 𝒞_{χ₂} must fix the exterior ψ constant the same way.

## 5. Status summary
- **G3: PROVED** (weighted identities, Lemma W). Constants: U∞, g_f, g_sym, Λ₁, Λ₁′ and J certified for pol_k16; α, γ, β̂ IND.
- **U∞, g, g_S, G_ω, Λ: CERTIFIED for pol_k16 (164 label).** Production orbit: POD.
- **C_χ, Λ_S: RIGOROUS** (1.1936 / 46.213 core).
- **Lemma P, m ≥ 13: CLOSED.** m ≤ 12: IND.
- **Gauge:** core matches; 105 text (i) and exterior (iii) need correction; (ii) flagged.
- **Decay lemma: REDUCED.** Remaining: α/γ/β̂ small-δ, m ≤ 12 intervals, production-orbit rerun, exterior layer and far-field sups.
- **Items 9/11: OPEN** (K* ≈ 4–6·10⁵).

## Referee 208/209/210 — on 209 (hostile pass, 2026-09-30)
Reruns: g3_209.py 0.4355 1 core (reproduces ‖E_c‖ 514/75.9/35/13.3/5.25/2.22 at K = 64…1.23e5; ‖u‖ ≤ T/K = 0.0835 at K = 120);
usup209.py 1 100 (46 s; reproduces U∞ ≤ 1.3895, Λ₁ 1.7767, Λ₁′ 3.194, G_ω(S₁) 0.5165); tail209.py (C_χ 1.1936 / 4.130, Λ_S 46.213 / 16.497,
m-tail ratios 6.1e-9 / 1.0e-9, 1.1e-16 / 2.0e-15, (m+1)/m ≤ 0.267 / 0.043); gs_sup_pol_k16.json read.
| item | check | verdict |
|---|---|---|
| Lemma W | entry bound via MVT correct for 0 ≤ a ≤ 2 (a ≤ 1: a\|j\|/K; a > 1: (1+J/K)^{a−1} factor; θ_a generous); K > J ⇒ no sign crossing; shifts isometric, V_j commutes with k-diagonal | **PROVED** |
| Step 1_w | (Ω − g_f/K)T ≤ B + U∞K^{−1/2}Y correct. \|D\|-pairing: transport Re part 0 (div U = 0, Dirichlet); commutator through Lemma W with ‖\|D\|^{1/2}u‖ ≤ K^{−1/2}T; stretching Re⟨(w·∇)U, w⟩ ≤ g_sym‖w‖² holds for complex w (Re = aᵀA_sym a + bᵀA_sym b). Quadratic closes (Y² coefficient ≈ 0.010 < ν at K = 64) | **PROVED** |
| Step 3_w | Ω-term = −ΩX² (∂_τ = −\|D\|H, H unitary, ⟨v, Kv⟩ = ‖∇Kv‖²); viscous term skew ⇒ 0; ‖(u·∇)U‖_{−1} ≤ U∞‖u‖ (div u = 0); ‖u₁‖₁ ≤ b₁ | **PROVED** (structure); α, γ, β̂ IND as stated |
| 2a–2d constants | same label as 164 (arb basis + a-priori IEEE, not end-to-end arb). **g_f = 8.2634 is attained only in the wall element [1, 1.1445]**; next element Gfull 3.91, then ≤ 2.6 and decaying. Relevant for 210 (see there). U∞ grid bound 1.3895 vs Wiener 3.106: grid bound relies on the Lipschitz (aliasing) term, acceptable at 164 label | **CERTIFIED (164 label), pol_k16 only**; production orbit POD (agree) |
| 2e C_χ, Λ_S | closed forms re-derived (v = v(a) + w split, disjoint-gradient CS) | **RIGOROUS** (agree) |
| §3 Lemma P, \|m\| ≥ 13 | majorant rigorous and decaying; but the comparison "≤ a₀, β₀" is (i) against IND m = 0 values and (ii) **only at the DGRID δ-points**, no δ-continuity argument between points or as δ ↓ 0. Margins 1e-9 make this trivial to fix (both scale δ^{∓1}), but it is not written | **downgrade: REDUCED** (was CLOSED). Fix: bound majorant/(a₀² − 1) by monotone δ-scaling between grid points |
| §4 gauge | (i) and (iii) agree. (ii): confirmed — ψ₀(R) = 0 imposes zero flux (multivalued pressure); the physical/basis problem (72 P3) has ψ₀(R) free. Measured E(120) ≈ 0.014 is for the wrong m = 0 problem | agree; **0F is the correct gauge** (see Referee on 210) |
Final: G3 **PROVED** (structure); constants CERTIFIED (pol_k16, 164 label); C_χ/Λ_S RIGOROUS; Lemma P m ≥ 13 **REDUCED** (δ-sampling);
decay lemma REDUCED; items 9/11 OPEN.

## Erratum (v53, per doc 217)
The "measured" E(120) ≈ 0.014 quoted here is loop2's pair-space value with weight θ = 0.3 (0.014 = θ·y), measured in the zero-flux (0Z) gauge. The unweighted coupling in the correct free-flux (0F) gauge is y ≈ 0.254 (frozen y_S = 0.2529, arb). Every "×3900 over measured" ratio therefore reads **≈ ×215** (0F; ×1130 in 0Z). The x·y bounds themselves are unaffected (θ cancels in x·y).
