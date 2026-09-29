# 72 — One pairing for spatial tail, time tail and gluing (BLOCKER A7)

2026-09-28. Answers 02 v16 BLOCKER 7 ("−Δ vs −PΔ, 62 vs 54; the annulus pressure identity, 59"), REFEREE_LOG "referee of 44, 50, 52, 54, 62" items **E1, G1, G2**, and "referee of 58, 59, 61" item **C59-1** plus the cutoff note. Inputs: 47, 54, 59, 61, 62. **02_LEAF_LEDGER.md was not edited. No other proof file was edited.** Every local sup is the ASSUMED value of 37/47/54/59; nothing here uses x̄.

**Scripts** (float/mpmath, not interval; each well under 10 min on the 2-core box):

| script | output | what it does | time |
|---|---|---|---|
| `scripts/a7_pressure.py` | `a7_pressure.log` | Neumann pressure form for all m (sympy + mpmath); Leray-identity check on random fields; γ_m for m = 0…300 **incl. m = 1**; σ_m (pressure–transport); leak_m; cutoff constants | ~3 min |
| `scripts/a7_glue.py` | `a7_glue.log` | sizes of the new terms in Lemma (a′) at 54's headline sizing; the κ_π requirement; the obliqueness amplification | < 1 min |
| `scripts/a7_ktail.py` | `a7_ktail.log` | 59's K_E optimisation redone in the Stokes pairing (imports `ttail_KE.py`) | ~4 min |

Labels are as in 15/47: PROVED / COMPUTED / INDICATIVE / OPEN.

## 0. Decision and status

**DECISION: the Stokes pairing, everywhere.** Every row of the D-block (core J, spatial tail T and time tail E) is b(x, y) := ⟨Lx, Ay⟩ with **A := −PΔ**, the Stokes operator. The −Δ pairing is abandoned.

The reason is decisive, not a matter of constants. In the −Δ pairing a row is ⟨Lx + ∇p, −Δy⟩, and ⟨∇p, −Δy⟩ = ∮_{r=1} p̄ ∂_θω_y dθ. That term is non-zero for **every** test y whose wall vorticity is non-zero, which means every core function with |m| ≤ M_w and the angular tail at the wall. So in the −Δ pairing the rows are not a velocity-form operator at all, because they contain the unknown pressure. In the A-pairing, Ay ∈ H, so ⟨∇p, Ay⟩ = 0 in every row, and the residual norm is ‖Pf‖.

| # | item | result | label |
|---|---|---|---|
| 1 | Pairing (§1) | b(x,y) = ⟨Lx, Ay⟩ on 𝒱 = {x ∈ H²: div x = 0, x = 0 on ∂D, ∇x = 0 on r = R₁}, for J₀, T and E alike. Two basis requirements: **(MB)** wall-trace mode bookkeeping, and **(R-100)** the core's r = 100 trace dofs move into N1's lift ℒ | DEFINED; (MB) and (R-100) are REQUIREMENTS on 34/18 |
| 2 | Annulus pressure identity, all m (§2, P0) | ‖Δv‖² = ‖Av‖² + Σ_{m≠0}‖∇π_m‖², where ‖∇π_m‖²/2π = \|m\|[(1+ε)(\|a\|²+\|b\|²) − 4R^{−\|m\|}Re(a b̄)]/(1−ε), with a = ω_m(1), b = ω_m(R), ε = R^{−2\|m\|}. For m = 0, ∇π₀ ≡ 0 exactly: the swirl ∇^⊥log r lies in H, not in the gradient space. That was the source of C59-1's "fails at m = 0". Checked numerically to 1e-17 | **PROVED** (hand + sympy); check COMPUTED |
| 3 | m = 0 exactly (§2, P3) | u₀ = v(r)e_θ, u_{r,0} ≡ 0; Au₀ = −Δu₀ = −(v″ + v′/r − v/r²)e_θ; P on m = 0 fields is the pointwise projection onto e_θ; γ₀ = 0. **Correction to 59 §1:** ψ₀(R₁) is the flux dof and must stay free in V_E. It is not a velocity condition | **PROVED** |
| 4 | γ_m (§2, P1) | γ₁² = **0.9638**, γ₂² = 0.8615, γ₃² = 0.5998, then m/(3m−4) for m ≥ 4, tending to 1/3. The tail (m > 263) has γ_T² = 0.3350 | COMPUTED (mpmath); sup over m INDICATIVE (monotone observed) |
| 5 | Disjoint pressures (§2, P1(b)) | Under (MB): ⟨∇π_u, ∇π_z⟩ = 0 for u ∈ T, z ∈ J₀, hence **⟨Au, Az⟩ = ⟨Δu, Δz⟩**. This refutes G2's "⟨Δu,Δz⟩ = 0 does not give ⟨PΔu,PΔz⟩ = 0" for any split that obeys (MB) | **PROVED** |
| 6 | Pressure–transport (§2, P2) | ⟨(U·∇)x, ∇π⟩ = −⟨x, (U·∇)∇π⟩, bounded by ‖x‖·(Σ_m σ_m²‖∇π_m‖²)^{½}. The term is of **reaction type** (zeroth order in x), never Péclet-type. σ_m ≤ 8 at the 54 profile | identity PROVED; σ_m COMPUTED; Ū ASSUMED |
| 7 | Spatial tail (§3) | 54 §2 in the A-pairing: κ_T = 1 − γ_T² − Q − p_T. The reaction term needs no pressure split, so 54's G_full·γ and leak terms drop out. p_T = 0.0048 under L-W (0.139 in the unconditional form). **E1 closed.** Headline ‖T‖ ≤ **68.8** (54: 69.8) | form PROVED given Q (L-W conditional, as in 54); numbers INDICATIVE |
| 8 | Gluing Lemma (a′) (§4) | 62 (a) re-proved in the A-pairing. The core's low-m pressure enters in exactly two places: (i) obliqueness, c_A ≤ c_Δ/√(1−γ_m²), which is ×5.26 at m = 1 and ×2.69 at m = 2 (and 0 for an exactly H²-orthogonal split); (ii) the term (Λ⁻² + κ₀)σ_Jκ_π/ν, with a new certinv column κ_π. It is **useful only if κ_π ≲ 4–12·10⁻³**. The worst case κ_π = γ_Jκ₂ ≈ κ₂ makes it void | lemma PROVED; usefulness OPEN (needs κ_π); numbers INDICATIVE |
| 9 | Gluing (b) (§4.3) | Unchanged in form: γ_Σ ≥ γ_T − λ_max(sym L_tc C L_ct)₊ − ε_b, with **every block built from the same b**, plus the certinv-C term ε_b (G1). **This remains the certifiable route** | PROVED (algebra); certinv inputs OPEN (D1-c) |
| 10 | Time tail E (§5) | 59's level-2 part re-derived with tests w²Av and w²HAv. The pressure is exact (no D1-b residue). Im₂ becomes a direct Cauchy–Schwarz bound (the D² lemma is no longer needed), and Re₂ gains σ z x_A. **K_E is unchanged to the integer on all 12 rows (130…395), and still unchanged with σ = 150.** 59 R4's "+200" risk is **retired**. Price: ‖Δv‖ ≤ 5.26‖Av‖ (m = 1), so the Agmon factor in 59 §4.4 (Z₂) is ×2.29 | form PROVED (level 0 and level 2); numbers INDICATIVE |
| 11 | E → interface cutoff (§6) | ‖Δ(χv)‖ ≤ **1.0999‖Av‖ + 0.0781‖∇v‖ + 0.00329‖v‖** (quintic χ on [50, 98]; the pressure leak past r = 50 is 0.0999, set by m = 1). Then sup_{98≤r≤100}\|v\| ≤ π^{−½}‖v‖^{½}‖Δ(χv)‖^{½} (58, c_E = 1, applied to χv ∈ H¹₀(D); no extension is needed) | **PROVED** (constants closed-form; leak COMPUTED) |
| 12 | Unified tail lemma set | §7 table | — |

**Net.** The pairing conflict is resolved: one form, pressure-free, for all three components. The annulus identity is exact for every m. The time tail needs nothing new, and its main risk is gone. The cutoff constant is now given. What remains OPEN and **inherited** is L-W sizing (D1-b), N1/ℒ (now also carrying the core's r = 100 traces, per R-100), and the certinv columns (λ_max(sym P), κ_ct, and the new **κ_π**). The one **new** cost is that certinv must be run on the A-pairing core matrix, which differs from 34's rows by a correction of rank ≤ 2M_w + 1 per harmonic (§1.3).

---

## 1. The pairing

### 1.1 Spaces
On D = {1 < r < R₁ = 100}, with ‖f‖² = 2π Σ_m ∫|f_m|² r dr, u = ∇^⊥ψ = (−ψ_y, ψ_x), ω = Δψ and Δu = ∇^⊥ω:

- H = {f ∈ L²: div f = 0, f·n = 0 on ∂D} with Leray projector P, and A = −PΔ on D(A) = H² ∩ H¹₀ ∩ H.
- 𝒱 := {x ∈ D(A) : ∇x = 0 on r = R₁}. In stream-function terms: ψ = ψ′ = 0 at r = 1; ψ′ = ψ″ = 0 at R₁; ψ_m(R₁) = 0 for m ≠ 0; **ψ₀(R₁) free** (the flux, §2 P3).
- D-block = J₀ ⊕ T ⊂ 𝒱 (harmonics |k| < K_E), and E ⊂ 𝒱 (|k| ≥ K_E).

**b(x, y) := ⟨Lx, Ay⟩**, where Lx = iΩk x − νΔx + (U·∇)x + (x·∇)U (+∇p). Every row of the D-block and of E is b(·, y) for y in the respective test space. The data norm is ‖Pf‖ ≤ ‖f‖, because |⟨f, Ay⟩| = |⟨Pf, Ay⟩|.

Basic facts for x ∈ 𝒱. These are PROVED: Ax ∈ H, P is self-adjoint and idempotent, and x = 0 on ∂D.
- ⟨∇p, Ax⟩ = 0;
- ⟨−νΔx, Ax⟩ = ν‖Ax‖²;
- ⟨x, Ax⟩ = ‖∇x‖², which is real, so the iΩk term is purely imaginary;
- the transport boundary terms ∮((U·∇)x)·∂_nx and ½∮(U·n)|∂_ix|² vanish, because U = 0 at r = 1 and ∇x = 0 at R₁ (54 C1(b)).

### 1.2 Requirements
- **(R-100)** Every D-block function satisfies ∇x = 0 at R₁, the core included. Its r = 100 trace dofs (ψ, ψ′, ψ″ for m ≠ 0; ψ₀′, ψ₀″ for m = 0) move into 54's trace lift ℒ (N1), for **all** m, not only |m| > M_far. This is what makes the core's boundary terms at r = 100 vanish. Without it, Lemma (a′) picks up a Péclet ≈ 8 boundary term through z, which is exactly the RC-28 C1(b) mechanism. It adds no new OPEN item, but it enlarges N1.
- **(MB)** Every core function has wall-vorticity trace ω(1) only in modes |m| ≤ M_w, and every tail function only in modes |m| > M_w. This holds for 54 §1.2's construction:
  - bubbles vanish to second order, so ω(1) = 0 in every mode;
  - the wall element's core and angular tail split at M_w;
  - nodal functions at r = 1.5 have ψ = ψ′ = ψ″ = 0 at r = 1;
  - the ψ″(1) nodal function of mode m goes to J iff |m| ≤ M_w.

  It must be kept as a basis invariant.

### 1.3 Consequence for the core matrix (new cost, bounded)
L_cc^A[i, j] = b(φ_j, φ_i) = ⟨Lφ_j, −Δφ_i⟩ + ⟨Lφ_j, ∇π_{φ_i}⟩, where π_{φ_i} depends only on the wall trace ω_{φ_i,m}(1) (P0 with b = 0). So L_cc^A = L_cc^{−Δ, p-free} + Σ_{|m|≤M_w} (L*∇ϖ_m) ⊗ tr_m. Here ϖ_m is the unit wall-driven harmonic and tr_m the wall-trace functional. That is a correction of **rank ≤ 2M_w + 1 per harmonic**.

Certinv (D1-c) must certify L_cc^A, not 34's ψ/ω rows. If 34's rows are kept, then G1's identity requires T's rows in the same (vorticity) form, and level-2 tail coercivity with vorticity tests needs 30's non-local wall condition. That route is rejected.

## 2. Pressure lemmas

**P0 (annulus Leray identity, all m) [PROVED].** For v ∈ D(A), Δv = PΔv + ∇π = −Av + ∇π, where π is harmonic with Neumann data equal to the normal component of Δv. Because (Δv)_r = −(im/r)ω_m, per mode m ≠ 0 we have π_m = αr^m + βr^{−m}, with
- π_m′(1) = −im a and π_m′(R) = −im b/R, where a = ω_m(1) and b = ω_m(R);
- α = i(a − R^m b)/(R^{2m} − 1) and β = iR^m(R^m a − b)/(R^{2m} − 1).

Green's identity gives ‖∇π_m‖² = 2π Re[Rπ̄(R)π′(R) − π̄(1)π′(1)]. Substituting π(1) = i[a(1+R^{2m}) − 2R^m b]/(R^{2m}−1) and π(R) = i[2R^m a − b(1+R^{2m})]/(R^{2m}−1):

  **‖∇π_m‖² = 2π|m|·[(1+ε)(|a|² + |b|²) − 4R^{−|m|}Re(a b̄)]/(1 − ε),  ε = R^{−2|m|}.**

For m = 0 the data are 0 = π₀′(1) = π₀′(R), so π₀ is constant. Since ⟨Av, ∇π⟩ = 0,

  **‖Δv‖² = ‖Av‖² + Σ_{m≠0}‖∇π_m‖².**

- For b = 0 (all of 𝒱) this is 2π|m|(1+ε)/(1−ε)|a|², which is 54 §2.3's formula and the referee's annulus factor.
- 59 §2.2's h (Dirichlet, h = ω on r = 1) gives the same factor for m ≠ 0. At m = 0 it would assign ∇^⊥h₀ ∝ e_θ/r to the gradient part, but e_θ/r = ∇θ with θ multivalued is in **H**. That is the whole of C59-1's "m = 0 fails". The correct identity has no m = 0 term.
- `a7_pressure.log` [1] matches the closed form to 12 digits for m = 1, 2, 5 and for four (a, b). [2] builds random ψ with ψ = ψ′ = 0 at both ends and checks, for m = 0, 1, 2, 5, both with ω(R) = 0 and with ω(R) ≠ 0:
  - the identity, to ≤ 2e-17;
  - ⟨Av, ∇π⟩ = 0, to ≤ 1e-17;
  - (Av)_r = 0 at both circles, to ≤ 3e-17.

**P1 (γ_m; disjointness; obliqueness).**
- (a) [COMPUTED] γ_m² := sup{‖∇π_m‖²/‖Δv_m‖² : v ∈ 𝒱, mode m}. This is 54's 4×4 Lagrange system, with the resonant basis {r, 1/r, r³, r log r} at m = 1. Useful forms: ‖∇π_m‖ ≤ τ_m‖Av_m‖ with τ = γ/√(1−γ²), and ‖Δv_m‖ ≤ ‖Av_m‖/√(1−γ_m²).

| m | 0 | 1 | 2 | 3 | 4 | 5 | 10 | 264 | ∞ |
|---|---|---|---|---|---|---|---|---|---|
| γ_m² | 0 | **0.9638** | 0.8615 | 0.5998 | 0.5 | 0.4545 | 0.3846 | 0.3350 | 1/3 |
| τ_m | 0 | 5.161 | 2.494 | 1.224 | 1.0 | 0.913 | 0.791 | 0.710 | 0.707 |
| 1/√(1−γ²) | 1 | 5.257 | 2.687 | 1.581 | 1.414 | 1.354 | 1.275 | 1.226 | 1.225 |

- (b) [PROVED] **Disjointness.** For u ∈ T and z ∈ J₀ under (MB) and (R-100), both have b = 0, and π_u and π_z live on disjoint angular modes. Harmonic modes are orthogonal in ⟨∇·, ∇·⟩, so ⟨∇π_u, ∇π_z⟩ = 0. Expanding with ⟨Δu, ∇π_z⟩ = ⟨∇π_u, ∇π_z⟩:

  **⟨Au, Az⟩ = ⟨Δu, Δz⟩ − ⟨∇π_u, ∇π_z⟩ = ⟨Δu, Δz⟩.**

- (c) [PROVED] **Obliqueness.** Let c_{Δ,m} := sup|⟨Δu, Δz⟩|/(‖Δu‖‖Δz‖) in mode m. Then c_{A,m} ≤ c_{Δ,m}/√((1−γ²_{T,m})(1−γ²_{J,m})), and by (MB) one of γ_{T,m}, γ_{J,m} is 0. So **c_A ≤ max_m c_{Δ,m}/√(1−γ_m²)**, which is ×5.26 at m = 1, ×2.69 at m = 2 and ≤ ×1.23 for m > 263. With an exactly H²-orthogonal split, c_A = 0. For 61's T_B, c_Δ ≠ 0; that is 65 R1's defect, and the pressure makes it up to 5× worse on the lowest core modes.

**P2 (pressure–transport is reaction-type) [PROVED].** Take x with x = 0 on ∂D, div U = 0 and U = 0 on r = 1, and π harmonic. Integrating U_j∂_j x·∇π̄ by parts, the boundary term ∮(U·n)x·∇π̄ vanishes at both circles. So

  ⟨(U·∇)x, ∇π⟩ = −⟨x, (U·∇)∇π⟩,  |·| ≤ ‖x‖·‖Ū|D²π|_op‖,

where Ū(r) ≥ sup_θ|U| is a radial majorant; no-slip gives Ū = min(G(r−1), C_U). For real (space–time) π, D²π is traceless symmetric, so |D²π|_op = |D²π|_F/√2. Radial weights keep angular modes orthogonal, so

  **‖Ū|D²π|_op‖² = Σ_m σ_m²‖∇π_m‖²,  σ_m := ‖Ū|D²π_m|_op‖/‖∇π_m‖** (closed-form moments, `a7_pressure.log` [4]).

Here |D²(g e^{imθ})|_F² = |g″|² + 2m²|g′/r − g/r²|² + |g′/r − m²g/r²|².

Values of sup_m σ_mτ_m (always attained at m = 1): 6.40 / 8.88 / 10.54 / 11.03 at G = 2.5 / 5.5 / 11.22 / 15 (C_U = 1.75); 12.21 at G = 11.22 with C_U = 2.1. For large m, σ_m tends to ≈ 0.71G. At the 54 profile (G_w = 11): σ_264 = 7.79 and sup_{m≤263}σ_m = 7.84.

The earlier treatment (54's |U| ≤ G(r−1) with β, and 59 R4's feared c_π C_U‖∇v‖‖Av‖) was first-order. P2 moves the derivative onto the harmonic π, so the term costs like G_full·‖x‖, not C_U·‖∇x‖.

**P3 (m = 0, exactly) [PROVED].**
- div u = 0 and u_r(1) = 0 give (ru_{r,0})′ = 0, so u_{r,0} ≡ 0 and u₀ = v(r)e_θ with v = ψ₀′. An m = 0 field f_r e_r + f_θ e_θ splits as ∇(∫f_r) ⊕ f_θe_θ, and both parts are single-valued. So P acts on m = 0 as the projection onto e_θ.
- Hence Au₀ = −Δu₀ = −(v″ + v′/r − v/r²)e_θ, ⟨u₀, Au₀⟩ = ∫(|v′|² + |v|²/r²) r dr·2π, and γ₀ = 0.
- The 1-D ODE has no pressure: a single-valued p cannot drive swirl (∂_θp₀ = 0).
- ψ₀(R₁) = −∫_1^{R₁} v dr is a free flux dof. **Imposing ψ = 0 at R₁ for m = 0 (59 §1's transcription of V_E) would remove the net-swirl fields at |k| ≥ K_E, so X_E would be incomplete.** The velocity form of V_E (v = ∇v = 0 at R₁) is the correct one.
- For T nothing changes: m = 0 tail functions are bubbles, and the flux is carried by J₀'s nodal ψ₀.

## 3. Spatial tail T in the A-pairing (replaces 54 §2.2's q_π)

For u ∈ T ⊂ 𝒱, with the same conditionality as 54 (element-local level 2 needs L-W, 61 P5):
- ν⟨−Δu, Au⟩ = ν‖Au‖² ≥ ν(1 − γ_T²)‖Δu‖², with γ_T² = sup_{m>M_w}γ_m² = 0.3350 (M_w = 263).
- Re⟨(U·∇)u, −Δu⟩ ≥ −Σ_e G_sym,e‖∇u‖²_e, as in 54.
- The **reaction term is not split**: |⟨(u·∇)U, Au⟩| ≤ ‖G_full u‖‖Au‖ ≤ max_e(G_full,e/Λ_e²)‖Δu‖². 54's G_full,w γ/Λ² and γ·leak terms are gone.
- Pressure–transport by P2: |⟨(U·∇)u, ∇π_u⟩| ≤ Σ_e‖u‖_e‖Ū|D²π_u|‖_e. Only modes > 263 occur, and their π lies inside r < 1.5 up to 1.5^{−264}. So this is ≤ p_T ν‖Δu‖², with **p_T = σ_Tγ_T/(νΛ_w²) = 0.0048** (L-W form; 54's β-form gave 0.0032 for the wall piece only). In the unconditional form (61 P3 local L1 × P4 global L2), p_T = σ_Tγ_T/(νΛ_wΛ_min) = 0.139.
- Ū is capped by C_U everywhere, so the outside-wall contribution that **E1** found missing is included exactly (it is the leak ≤ 1e-46).

  **Re b(u,u) ≥ νκ_T‖Δu‖²,  κ_T = 1 − γ_T² − Q − p_T;  headline 1 − 0.3350 − 0.188 − 0.0048 = 0.4722 ⇒ ‖T‖_{Y_T→T} ≤ 68.8.**

Everything else in 54 §1–3 stands.

## 4. Gluing under the A-pairing

### 4.1 Identity (G1, restated)
Take u ∈ T, z := −C L_ct u ∈ J₀ with C = L_cc⁻¹ in the **same** b, and x = u + z. Then b(x, j) = 0 for all j ∈ J₀, so ⟨Σu, u⟩ := b(x, u) = b(x, x). This holds for any direct sum; orthogonality is used only in §4.2.

With certinv's C̃ (‖I − L_ccC̃‖ ≤ ε): Re⟨Σ̃u, u⟩ = Re b(x, x) − Re b(x, z), and |b(x, z)| = |⟨(I − L_ccC̃)L_ct u, Az⟩| =: ε_b‖Δu‖², with ε_b ≤ ε·‖L_ct‖·κ₂. This is to be booked as a certinv output.

### 4.2 Lemma (a′) [PROVED; global form, like 62 (a)]
Let κ₀, κ₁, κ₂ be as in 62 §4.3, with κ₂ := ‖ΔC L_ct‖ ≥ ‖AC L_ct‖, and **κ_π := ‖∇π(C L_ct·)‖_{T→L²}** (new). Let g_s = G_sym/ν and g_f = G_full/ν. Then

  **γ_Σ/ν ≥ (1 − c_A²)(1 − γ_T²) − g_s(Λ⁻¹ + κ₁)² − g_f(Λ⁻² + κ₀)(1 + κ₂) − (Λ⁻² + κ₀)(σ_T²γ_T² + σ_J²κ_π²)^{½}/ν − ε_b/ν.**

*Proof.* Use Re b(x, x) and §1.1.
- ν‖Ax‖² ≥ ν(1 − c_A²)‖Au‖², by P1(b, c) and minimising over ‖Az‖; then ‖Au‖² ≥ (1 − γ_T²)‖Δu‖².
- The iΩk term drops.
- Transport, −Δ part: ≥ −G_sym‖∇x‖², with ‖∇x‖ ≤ (Λ⁻¹ + κ₁)‖Δu‖.
- Reaction: ≤ G_full‖x‖‖Ax‖ ≤ G_full(Λ⁻² + κ₀)(1 + κ₂)‖Δu‖², using ‖Ax‖ ≤ ‖Au‖ + ‖Az‖ ≤ ‖Δu‖ + ‖Δz‖.
- Pressure–transport by P2: π_x = π_u + π_z on disjoint modes, so ‖Ū D²π_x‖² ≤ σ_T²‖∇π_u‖² + σ_J²‖∇π_z‖² ≤ (σ_T²γ_T² + σ_J²κ_π²)‖Δu‖². ∎

It differs from 62 (a) by the factor (1 − c_A²)(1 − γ_T²) and by the pressure term. The element-local form (L-W conditional) replaces Λ⁻² in the pressure term by the weighted σ^Λ of `a7_glue.py`.

### 4.3 What the core's low-m pressure does (`a7_glue.log`, 54 headline, INDICATIVE)
- **Through the viscous term:** nothing, if the split obeys (MB) and is H²-orthogonal (P1(b)). For an oblique split, the loss is (1 − c_A²) with c_A amplified ×5.26 (m = 1) and ×2.69 (m = 2) over the H² angle.
- **Through transport:** p_J = (σ^Λ_J + κ₀σ_J)κ_π/ν = **4.2 κ_π / 7.0 κ_π / 14.0 κ_π** at κ₂ = 0.6 / 1 / 2 (κ₀ = κ₂/Λ_min²). The κ₀σ_J part dominates, since σ^Λ_J ≤ 1.0e-3. For p_J ≤ 0.05 one needs **κ_π ≲ 1.2e-2 / 7e-3 / 3.6e-3**.
- The a-priori bound κ_π ≤ γ_Jκ₂ = 0.98κ₂ (m = 1) is ~100× too large. κ_π is finite-rank and computable: ‖∇π_z‖² = 2πΣ_{|m|≤M_w}|m|(1+ε)/(1−ε)|ω_{z,m}(1)|², i.e. the wall-vorticity trace of C L_ct u. It is therefore a certinv column. A top-band response has |ω_z(1)|² ≲ ‖ω_z‖‖∇ω_z‖, which suggests κ_π ~ κ₂√(m/Λ_w) ~ 0.1κ₂. That is not small enough, so (a′) is **not expected** to be the working bound.

**Verdict on G2.** The conflict is resolved. Lemma (a) holds in the A-pairing as (a′), with the exact correction terms. Its numerical use needs the new certinv column κ_π and is doubtful. **Route (b) is the certifiable gluing:** γ_Σ ≥ νκ_T − λ_max(sym P)₊ − ε_b, with P = L_tc C L_ct and both γ_T and P built from the single b. This is exactly as 62 R6 and the referee (G2, "not blocking for (b)") require. 62 §4.3's structure remark carries over, with D_tc now also containing the (non-skew, reaction-type) pressure–transport cross terms of P2.

## 5. Time tail E in the A-pairing (59 §2.2 replaced)

Take the tests w²Av and w²HAv (both are in H; H commutes with A and P). Writing x_A = ‖wAv‖, y = ‖w∇v‖ and z = ‖wv‖:
- **Time term:** ⟨∂_tv, Av⟩ has zero real part, and ⟨∂_tv, HAv⟩ = Σw²|k|Ω‖∇v_k‖² ≥ ΩKy², because ⟨v_k, Av_k⟩ = ‖∇v_k‖².
- **Viscous term:** νx_A², and 0 in the Im part.
- **Re₂:** ≥ νx_A² − Gy² − (G + σ)z x_A − d(C_osc x_A y + G_osc z x_A). The σ-term is P2, with **σ := sup_m σ_mτ_m** (§2).
- **Im₂:** ≤ s₂[... − C_U y x_A − G z x_A − d(...)], by direct Cauchy–Schwarz against Av. This needs no D² lemma and no Gy² or 2C_Uy² terms.
- **Level 0:** unchanged. It was already exact.

**Every pressure term is now exact: no D1-b residue remains in E.**

`a7_ktail.log` (same optimiser, grids and sups as 59):

| G | G_s = G, C_U 1.75 | G_s = G/2 | C_U 2.1, C_osc .5 | K_E(¾), first column | σ used |
|---|---|---|---|---|---|
| 2.5 | 130 (59: 130) | 102 (102) | 158 (158) | 75 (75) | 6.40–6.95 |
| 5.5 | 193 (193) | 150 (150) | 230 (230) | 112 (112) | 8.88–10.0 |
| 11.22 | 287 (287) | 224 (224) | 336 (336) | 166 (166) | 10.5–12.2 |
| 15 | 340 (340) | 266 (266) | 395 (395) | 197 (197) | 11.0–12.9 |

- K_E is identical on all rows. At the G = 11.22 row it stays at 287 for σ = 0, 10.5, 40 and 150. The pressure enters only the (x, z) coupling, which is not binding.
- **59 R4's "+O(200)" risk is retired.**
- Inverse constants per ‖wf‖ at K_E(½): x_A = 55.2 / 53.5 / 55.3, y = 1.09 / 0.818 / 1.09, z = 0.0378 / 0.020 / 0.033 (G = 5.5, 11.22, and 5.5 with C_U 2.1). y and z are 59's values. 59's x = 43–47 was pressure-free and is superseded.
- **Price:** ‖Δv‖ ≤ ‖Av‖/√(1−γ₁²) = 5.26x_A, globally over all m, because m = 1 is present in E. Wherever 59 §4.4 (Z₂) uses Agmon with ‖Δv_k‖, the factor π^{−½}c_E becomes π^{−½}·√5.26 = π^{−½}·**2.29**. The interface rows avoid this (§6).
- Also: the ℓ¹-in-time sum needs α > ¼ (referee), and V_E needs the m = 0 flux correction (P3).

## 6. E → interface: the cutoff constant (59 §4.1, referee "state it")

Take χ(r) = S((r − 50)/48), with S = 6t⁵ − 15t⁴ + 10t³, so χ = 0 for r ≤ 50 and χ = 1 for r ≥ 98. Then sup|χ′| = 15/(8·48) = 0.03906 and sup|Δχ| ≤ sup|χ″| + sup|χ′|/50 = 10/(√3·48²) + 7.8e-4 = 3.29e-3. From Δ(χv) = χΔv + 2(∇χ·∇)v + (Δχ)v and χΔv = −χAv + χ∇π:

  **‖Δ(χv)‖ ≤ (1 + ℓ)‖Av‖ + 0.0781‖∇v‖ + 3.29·10⁻³‖v‖,  ℓ := sup_m leak_m(50)·τ_m = 0.0999** (m = 1; leak₁(50) = 0.0194).

Or, with ‖Δv‖ in place of (1 + ℓ)‖Av‖, **‖Δ(χv)‖ ≤ ‖Δv‖ + 0.0781‖∇v‖ + 3.29·10⁻³‖v‖** [PROVED, exact constants].

χv vanishes at r = 1 (χ = 0 there) and at R₁, so χv ∈ H¹₀(D) with Δ(χv) ∈ L². 58's theorem (c_E = 1) applies directly, with no zero extension:

  **sup_{98≤r≤100}|v| ≤ ‖χv‖_∞ ≤ π^{−½}‖v‖^{½}‖Δ(χv)‖^{½}.**

At 59's design rows this gives ≤ π^{−½}(0.0378·60.8)^{½} = 0.86 per ‖wf‖ (G = 5.5). The global route through ‖Δv‖ ≤ 5.26‖Av‖ gives 1.87. The sup-weight W on [98, 100] and 59 R7's ρ^{K_E} factor multiply this entry as before.

## 7. The unified tail lemma set (one pairing b(x,y) = ⟨Lx, Ay⟩, space 𝒱)

| # | lemma | statement / constant | label |
|---|---|---|---|
| U0 | pairing and space | b = ⟨L·, A·⟩ for J₀, T and E; 𝒱 (§1.1); (R-100), (MB); certinv on L_cc^A (rank ≤ 2M_w + 1 correction) | DEFINED / requirements |
| U1 | Leray identity | ‖Δv‖² = ‖Av‖² + Σ_{m≠0}2π\|m\|[(1+ε)(\|a\|²+\|b\|²) − 4R^{−\|m\|}Re ab̄]/(1−ε); none at m = 0 | PROVED |
| U2 | γ_m, τ_m | table §2; γ₁² = 0.9638, γ_T² = 0.3350 (m > 263), γ_∞² = 1/3 | COMPUTED; sup INDICATIVE |
| U3 | disjoint pressures | ⟨Au, Az⟩ = ⟨Δu, Δz⟩ (T vs J₀); c_A ≤ c_Δ/√(1−γ_m²) | PROVED |
| U4 | pressure–transport | \|⟨(U·∇)x, ∇π⟩\| ≤ ‖x‖(Σσ_m²‖∇π_m‖²)^{½}; sup σ_mτ_m = 6.4–13.4 (m = 1); σ_264 = 7.79 | PROVED; σ COMPUTED (Ū ASSUMED) |
| U5 | m = 0 | Au₀ = −Δu₀; P = e_θ-projection; γ₀ = 0; ψ₀(R₁) free | PROVED |
| U6 | T coercivity | Re b(u,u) ≥ ν(1 − γ_T² − Q − p_T)‖Δu‖²; headline 0.4722, ‖T‖ ≤ 68.8 | PROVED given Q (L-W, D1-b); INDICATIVE numbers |
| U7 | gluing | (b): γ_Σ ≥ νκ_T − λ_max(sym L_tc C L_ct)₊ − ε_b (certifiable). (a′): §4.2 (needs κ_π ≲ 1e-2) | PROVED; inputs OPEN (D1-c + κ_π) |
| U8 | E inverse | level 0 as 59 (PROVED); level 2 with x_A: Re₂/Im₂ of §5; K_E = 59's table; ‖Δv‖ ≤ 5.26‖Av‖ | PROVED (form); numbers INDICATIVE |
| U9 | E → interface | ‖Δ(χv)‖ ≤ 1.0999‖Av‖ + 0.0781‖∇v‖ + 3.29e-3‖v‖; sup ≤ π^{−½}‖v‖^{½}‖Δ(χv)‖^{½} | PROVED |
| U10 | E → Z₂ sup | Agmon factor π^{−½}·2.29 in place of π^{−½}c_E (59 §4.4) | PROVED (given U2) |

## 8. Self-referee (adversarial)

- **S1. Is γ₁² = 0.9638 right, and is the sup over m genuinely m = 1?**
  - It is computed from an exact 4×4 Lagrange system (resonant basis r log r; mpmath quadrature, not interval).
  - It depends on R₁ through the slow 1/r decay, and would tend to 1 as R₁ → ∞.
  - Monotone decrease for m ≥ 1 is observed at 15 points, not proved. The m ≥ 4 values match m/(3m−4) to 6 digits.
  - The symbolic 4×4 proof that the referee asked of 54 S1 is **still not done**.
  - COMPUTED / INDICATIVE, and it matters: 1/√(1−γ₁²) = 5.26 is used in U3 and U10.
- **S2. (MB) is load-bearing.** If any core function carries wall vorticity in a mode > M_w, or any tail function in a mode ≤ M_w, then U3 acquires ⟨∇π_u, ∇π_z⟩ ≠ 0. That term is bounded by γ_Tγ_J‖Δu‖‖Δz‖, with γ_J up to 0.98. It must be enforced when 34's basis is finalised, and it is **not** verified against 34's code here.
- **S3. (R-100) moves work into N1.** The core's r = 100 traces (all m) become part of ℒ, whose constants are OPEN (54 N1). This doc does not close N1; it makes N1 the single place where r = 100 traces live. Without (R-100), Lemma (a′) and route (b) both inherit a Péclet ≈ 8 boundary term through z.
- **S4. The core matrix changes.** Certinv must run on L_cc^A. The correction is low-rank and closed-form, but it changes the non-normality that 48/56/57 measured. Their Z₀/‖E‖ numbers are for the old rows and are **not** automatically valid. This is flagged, not evaluated.
- **S5. (a′) is proved but probably not useful.** It needs κ_π ≲ 1e-2, while the heuristic gives ~0.1κ₂. The certifiable route is (b). I do not claim that (a′) closes anything numerically.
- **S6. P2's √2 (op vs Frobenius)** needs a real π, which the real space–time formulation of 54 and 59 supplies. A per-harmonic complex formulation (Σ per k) must use |D²π|_F, i.e. σ × √2. This does not change K_E (it is insensitive up to σ = 150) and changes p_T to 0.0068.
- **S7. The K_E insensitivity is an optimiser statement** (same grids and Nelder–Mead as 59). K_E is set by level 0 and the λG y² balance, not by the (x, z) coupling. It is robust at 4 σ values but it is not a proof.
- **S8. x_A = 55 vs 59's 43.** 59's x ignored the pressure term, so it was not a bound. The A-pairing value is the correct one. Downstream rows that used x_E = 43 (Agmon in Z₂) must use x_A together with U10's 2.29.
- **S9. Ū = min(G(r−1), C_U)** needs sup|∇U|_op ≤ G and sup|U| ≤ C_U on D, both ASSUMED, as in 59 R9. P10-2/remeasure must supply them.
- **S10. The 54 headline numbers** (Q = 0.188, Λ_w = 175) remain L-W-conditional (C61-1). The unconditional p_T = 0.139 shows the size of that dependence for the pressure term alone.

## 9. Ledger lines proposed (for 02; not edited here)

- **BLOCKER 7 (−Δ vs −PΔ) RESOLVED (72):**
  - The pairing is ⟨L·, −PΔ·⟩ for J₀, T and E. The −Δ pairing carries the unknown wall pressure in every core row.
  - Requirements: (R-100) the r = 100 traces of all m go into ℒ (N1); (MB) wall-trace mode bookkeeping; certinv on L_cc^A (rank ≤ 2M_w + 1 correction).
- **C59-1 CLOSED:** the annulus identity is exact for all m (U1); m = 0 has no pressure; 59 §1's ψ₀(R₁) = 0 is corrected (flux free).
- **E1 (54) CLOSED:** pressure–transport is of reaction type (U4); p_T = 0.0048; ‖T‖ ≤ 68.8.
- **G2 (62) RESOLVED:**
  - (a′) proved, with ⟨Au, Az⟩ = ⟨Δu, Δz⟩ under (MB); obliqueness is amplified ≤ ×5.26 on low m.
  - It needs the new certinv column κ_π (≲ 1e-2).
  - (b) is the certifiable gluing, built in b.
- **59 R4 CLOSED:** K_E is unchanged (130/193/287/340 at q ≤ ½). E has no pressure residue. ‖Δv‖ ≤ 5.26‖Av‖, so the Z₂ Agmon factor is ×2.29.
- **Cutoff (59) CLOSED:** ‖Δ(χv)‖ ≤ 1.0999‖Av‖ + 0.0781‖∇v‖ + 3.29e-3‖v‖.
- **D1-c:** add κ_π and ε_b to the certinv outputs.
- **Still OPEN:** L-W sizing (D1-b), N1 (now including R-100), the symbolic γ_m proof, and (MB) checked against 34.
