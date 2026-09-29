# 108 — K_E follow-up: measured ρ₁, Thm 1 on the parametrix core D₂, and K_E with an honest C̃

2026-09-28 (round v22). Answers the REFEREE "round v22 — 85/96" MAJORs on 85 (ρ₁ unmeasured; C̃ mis-argued; Ω = 0.42), and 105's question of what the time tail needs on D₂.

Owned: this file and `scripts/ke2_*.py`. **02_LEAF_LEDGER.md and 85/105/59 were NOT edited.**

Scripts and logs (all float, INDICATIVE, each run < 2 min, 2-core sandbox):
- `scripts/ke2_rho1.py` → `ke2_rho1_fine.log`, `ke2_rho1_R8.log`. FD ρ₀ **and ρ₁** on the proxy Ū, with the same discretisation as `ke_resolvent.py`.
- `scripts/ke2_KE.py` → `ke2_KE.log`. K_E tables at Ω = 0.438 and 0.42 over a C̃, G̃ range.

## 0. Status summary

| # | item | result | label |
|---|---|---|---|
| 1 | ρ₁ measured (FD, proxy Ū, Ω = .438) | ρ₁ = 1.50 / 1.09 / 0.84 at k = 60 / 87 / 120. Lemma 3L's ρ₁ is **×1.12–1.13 above** (fine grid) | INDICATIVE |
| 2 | Rigorous upper-bound route for ρ₁ | Lemma 3L's ρ₁ (already PROVED) with one arb sup S(s₁, ε₁). It beats Lemma 2 from an exact ρ₀. A certified numerical ρ₁ would gain ≤ 12%, i.e. K_E × ≈ 0.9. Not recommended | route PROVED; sup OPEN |
| 3 | Thm 1 on D₂ = {1 < r < R₂}, Dirichlet at R₂ | Holds verbatim, for any R₂ (§2.1) | **PROVED** |
| 4 | Is Dirichlet at R₂ legitimate under the parametrix? | Yes. The BC can even differ between the core harmonics (DtN) and the tail harmonics (Dirichlet) (§2.2) | **PROVED** (bookkeeping) |
| 5 | What the parametrix needs from L_core at R₂ | Conditions P1–P5 (§2.3). P4, smallness of E_ec at high k, is **NOT** supplied by Thm 1: the weighted energy method meets the pressure | P1–P3 PROVED, P4 OPEN, P5 inherited |
| 6 | K_E with an honest C̃ ∈ [0.3, 0.6] and G̃ ∈ [1, 2] at Ω = .438 | K_E(½) = **84–173**, central (C̃ .45, G̃ 1.5) **126**. K_E(¾) = 58–111, central 84. Ω = .438 lowers K_E by 3–5% | INDICATIVE (C̃ is a SCALING, not a sup) |
| 7 | Knock-on for 101's ℓ²((1+\|k\|)) tail slot | C̃_w ≈ 2C̃ gives K_E(½) = 173–300, and **> 400 at C̃ = 0.6** | INDICATIVE, FLAG |

---

## 1. ρ₁ on the proxy mean flow (task 1)

### 1.1 Method
- The discretisation is exactly `ke_resolvent.py`: ψ–ω in (ξ = log r, θ), Thom closures, and ψ = ψ_r = 0 at r = 1 and r = R_c. The forcing is f = ∇^⊥χ with χ|∂ = 0, and the input norm is ‖Dχ‖ (conformal Dirichlet integral), as for ρ₀.
- For v = ∇^⊥ψ with v|∂ = 0, the identity ‖∇v‖₂ = ‖ω‖₂ holds (∫|∇v|² = ∫ω² + a boundary term that vanishes under no-slip). Hence

  ρ₁ = σ_max(diag(r)·[ω-block]·S⁻¹·[0; Dᵀ]).

  The boundary ω (Thom, from ψ₁) is included with trapezoid weight ½.
- σ_max is computed by Lanczos on MᴴM, with full reorthogonalisation and a tolerance of 1e-3.

### 1.2 Results (Ω = 0.438)

| k | grid (R_c, h, N_θ) | FD ρ₀ | FD ρ₁ | 3L ρ₀ | 3L ρ₁ | 3L/FD (ρ₀, ρ₁) | Lemma 2 from FD ρ₀ | Oseen ρ₁, U = 1 / U = 1.19 |
|---|---|---|---|---|---|---|---|---|
| 40 | 4, .03, 192 | .152 | 2.07 | .200 | 2.60 | 1.31, 1.26 | 2.76 | 2.04 / 2.34 |
| 60 | 4, .02, 288 | .0839 | 1.50 | .0983 | 1.68 | 1.17, 1.12 | 1.88 | 1.45 / 1.63 |
| 60 | 8, .03, 256 | .0823 | 1.48 | " | " | 1.19, 1.13 | 1.86 | " |
| 87 | 4, .03, 192 | .0447 | 1.01 | .0550 | 1.23 | 1.23, 1.22 | 1.30 | 1.08 / 1.20 |
| 87 | 4, .02, 288 | .0479 | 1.09 | " | " | 1.15, 1.13 | 1.35 | " |
| 120 | 4, .02, 288 | .0304 | 0.837 | .0345 | 0.938 | 1.13, 1.12 | 1.05 | 0.85 / 0.93 |

**Reading.**
- ρ₁ is the Oseen resonance at a local speed between 1 and 1.19, as 85 claimed for ρ₀. The referee's estimate of "×1.2" is confirmed: **×1.12–1.13 on the finer grid**.
- The coarse grid under-estimates FD ρ₁ by ≈ 8% at k = 87, so the slack is at most about 1.13 and could be smaller.
- The domain truncation R_c = 4 vs 8 changes ρ₁ by ≈ 1.5% at k = 60. The binding point is the shoulder at r ≈ 1.7.
- The label is INDICATIVE because the grid is not converged at the 5% level and the flow is a proxy (the steady flow, not the time mean).

### 1.3 Rigorous upper-bound route for ρ₁
1. **Use Lemma 3L's ρ₁ (85 §2.3, PROVED):**

   ρ₁ ≤ √(1+s₁²)/(2√((1−ε₁)ν m₁)),  with m₁ = s₁KΩ − S(s₁, ε₁).

   The only certified input is one arb branch-and-bound sup, S(s₁, ε₁) = sup_{D₂}[σ̄ + s₁|ω̄|/2 + s₁²ū²/(4ε₁ν)], at the design pair. This pair differs from the pair used for ρ₀ (the referee's two-sup remark), so two sups are needed in total.
2. By monotonicity in |k| at a fixed pair, the value at K_E covers every |k| ≥ K_E.
3. Lemma 2 is **worse** even when fed the exact ρ₀ (1.35 vs 1.23 at k = 87). Keep min(3L, Lemma 2) only as a cross-check.
4. A certified numerical ρ₁ would remove at most the ×1.12 slack. It would need a Galerkin approximation of L_k⁻¹ plus an a-posteriori residual bound per K_E pair. It would lower K_E(½) by about 8–13 (the "FD-sharp" column in §3). **Not worth it.** The lever is C̃, not ρ.

## 2. Thm 1 on the parametrix core D₂ (task 2)

### 2.1 Theorem 1-D₂ [PROVED]

**Hypotheses.** Let D₂ = {1 < r < R₂} with R₂ < ∞ arbitrary. Let H, V, P and A be the Leray/Stokes objects **of D₂**, with v = 0 on r = 1 and on r = R₂. Let L_k, B, ρ₀, ρ₁, θ, τ₀ and β be as in 85 §§1–3, with C̄, Ḡ, Ḡ_s, S(s, ε), C̃ and G̃ taken as sups over D₂ of x̄_G's fields.

**Conclusion.** Lemmas 2, 3 and 3L, and Theorem 1 (with the A-bootstrap), hold verbatim.

*Proof.* Every step of 85 uses only the following facts:
- (i) D is bounded. This gives A compact resolvent, so L_k is Fredholm of index 0, and injectivity gives invertibility.
- (ii) v|∂D = 0. This makes the transport term skew: the boundary term ∮(Ū·n)|v|² vanishes **whatever Ū·n is at R₂**. At R₂ ≈ 100–300 Ū·n = O(1) on the inflow and outflow arcs, and it is irrelevant.
- (iii) div Ū = 0 in D₂. x̄_G is a stream-function field, so this holds exactly.
- (iv) P is an H-contraction.
- (v) H² regularity of the Dirichlet Stokes problem on a smooth annulus, which the A-bootstrap needs.

None of these involves R₁ = 100 specifically. ∎

**One constant to redo.** Only the constant c_A in ‖Δv‖ ≤ c_A‖Av‖ (72: c_A = 5.26 on the old D) depends on the geometry. It enters Z₂ (85 §5.2), not θ. It must be re-derived for D₂'s R₂. This is OPEN and cheap: same 72 method, new radius.

**Far field of D₂.** For R₂ ≫ 40, the proxy far-field point (ū ≤ 1, |∇Ū| ≤ 0.02) must bound x̄_G on 40 < r < R₂, including the wake with its deficit and the street. 85 tested (1.05, 0.1) and (1.2, 0.1): K_E moves by ≤ 1. So the arb sup over D₂ is the only requirement, and the shoulder stays binding unless the far wake has ū > 1.19. It does not: the deficit wake has ū < 1.

### 2.2 Is Dirichlet at R₂ legitimate? Yes [PROVED, bookkeeping]
- In 105, the parametrix A = 𝒞_{χ₁}C χ̃₁ + 𝒞_{χ₂}X χ̃₂ + (Ω border) evaluates L(𝒞_{χ₁}u₁) only on supp χ₁ ⊂ {r ≤ ρ_c < R₂} (105 R1).
- C may therefore be the inverse of **any** operator L_{D₂} that coincides with L on {r < ρ_c}. The BC at R₂ enters only through the values of u₁ on S₁, and hence through z_ec and Y₀^blend.
- **Stronger, and new:** the BC may be chosen **per harmonic**.
  - The coupled core operator is L_core = diag_k(L_k) + B on ∏_k D(L_k^{BC_k}).
  - B acts by multiplication with U_j, ∇U_j. It maps H¹ velocities into L² data and imposes no trace condition.
  - So one may use gal_bc's exact DtN for |k| < K_E, where the artificial-BC error matters for Y₀^blend, and Dirichlet for |k| ≥ K_E, where Thm 1-D₂ needs it for the energy identity.
  - The J ↔ Ê Schur gluing (62/75) uses only the bounds of each block's inverse and B's H¹ → L² norms, so it is unaffected.

### 2.3 What the parametrix requires of L_core at R₂

| # | requirement | met by Thm 1-D₂ + Dirichlet? |
|---|---|---|
| P1 | C inverts a fixed operator on D₂, coinciding with L on r < ρ_c, bordered by Ω and the phase | ✓. The Ω column c = ikū restricted to D₂ is L² data, and the border rows are 81/90, which do not change |
| P2 | Data norm Y_c = ‖P_{D₂}·‖ with the 72/75/78 weights; pressure eliminated by Thm 103-1 on D₂ | ✓. Thm 1 is stated per ‖wPf‖ with P = P_{D₂}. Thm 103-1 needs test fields in V(D₂), which the Dirichlet tail provides. (A DtN BC for the low k would put boundary terms into the pairing; that is gal_bc's business, not the tail's) |
| P3 | Bounds for the cut 𝒞_{χ₁}u₁ = χ₁u₁ + ψ₁∇^⊥χ₁ on S₁ | ✓. Thm 1 gives ‖wv‖ and ‖w∇v‖. With the 105 gauge, ψ on S₁ is controlled by u on the ring (\|ψ_m\| ≤ (ρ/\|m\|)\|u_{r,m}\|, and \|ψ₀\| ≤ δ sup\|u_θ,0\| via the H¹ trace) |
| P4 | **Smallness** of E_ec(k) = [L, 𝒞_{χ₁}]-type terms at high k (105 §6.2 claims e^{−c√(\|k\|Ω/ν)·g}) | ✗ **NOT supplied.** Thm 1 gives only bounded, not decaying, E_ec(k) ≲ M_χ(z_E + y_E)·\|∇χ₁\|. That is O(1) at the design point (y_E ≈ 2–2.5). The weighted-energy (Agmon/Caccioppoli) proof fails at the pressure: ⟨∇p, φ²v⟩ = −∫p ∇(φ²)·v ≠ 0 for a radial weight φ. Candidate fixes: (a) the vorticity form, which is pressure-free, but ω has no BC at R₂ and v·∇ω̄ is non-local; (b) a Bogovskiĭ-corrected weight on the ring S₁; (c) a local pressure bound ‖p‖_{L²(S₁)} ≲ ‖f‖ from the Stokes estimate. **OPEN: this is REQUIREMENT R-κ(C)**, the C-side twin of 105's R-κ |
| P5 | x̄_G's artificial-BC error decayed by ρ_c (Y₀^blend) | This concerns the nonlinear x̄_G, not the tail inverse. It is inherited (105: R₂ − ρ_c ≳ 45–50 with Dirichlet). With per-harmonic BCs (§2.2), it is set by the low harmonics' BC only |

**Consequence for 105 §6.** "The time tail glues essentially for free" is true on the X side (Thm N's λ-kernel) but **unproved on the C side** until P4 is closed. If P4 stays open, the fallback is to count E_ec(|k| ≥ K_E) as a non-small Z₀ row, bounded by Thm 1 outputs times M_χ = 1 + c₁πρ/δ. Since y_E is O(1), this likely needs δ ≳ ρ and larger gaps. **This is the new decisive item for the time tail under the parametrix.**

## 3. K_E with an honest C̃ (task 3)

### 3.1 What is known
- There is **no orbit sup of \|U_j\| anywhere in the ledger.** The sandbox orbit files are unusable: they are Re = 50 and unresolved (30, 93).
- The only Re = 65 datum is the FreeFEM wall \|ω₁\| = 0.330, with 1.2e-2 and 5.9e-4 for j = 2, 3 (v11). This gives the wall part of G̃ ≈ 0.68.
- The referee's correction is accepted: C̃ = Σ_{j≠0} sup_x\|U_j\| ≥ sup_{x,t}\|Ũ\|. It is **not** the peak speed, but an upper-type sum over sups taken at different points.

### 3.2 SCALING (labelled; not a sup)
- **Supercritical scaling.** Landau gives amplitude ∝ √(Re − Re_c), with Re_c ≈ 46.7. Relative to Re = 100 this is √(18.3/53.3) = 0.586.
- **Re = 100 input (RECALL, uncited, from memory).** The peak cross-stream fluctuation amplitude in the near wake is ≈ 0.5–0.7. That gives 2 sup\|v₁\| ≈ 0.29–0.41 at Re 65.
- **Corrections, all upward:** the Hermitian vector norm \|U₁\| ≥ \|v-component\|; the j = 2 harmonic is ∝ amplitude², adding ≈ 0.03–0.05; and sups taken at different x.
- ⇒ **C̃ ∈ [0.3, 0.6], central 0.45.**
- **G̃:** the wall part is 0.68 (FreeFEM). The interior is ≈ amplitude / vortex-core scale ≈ 0.4/0.5. ⇒ **G̃ ∈ [1, 2], central 1.5.**

### 3.3 Table
Source: `ke2_KE.log`, Lemma 3L on the proxy, δ = (1 + 25/K)^½ − 1.

| C̃ | G̃ | K_E(½), Ω = .438 | K_E(¾), .438 | K_E(½), .42 | "FD-sharp" K_E(½) (ρ/1.12, not a proof) | 101 ℓ²((1+\|k\|)): C̃_w = 2C̃, G̃_w = 2G̃ |
|---|---|---|---|---|---|---|
| .30 | 1.0 | 84 | 58 | 88 | 76 | 173 |
| .30 | 2.0 | 94 | 66 | 98 | 85 | 191 |
| .35 | 1.5 | 101 | 69 | 105 | 91 | 215 |
| **.45** | **1.5** | **126** | **84** | 131 | 112 | 291 |
| .45 | 2.0 | 130 | 88 | 136 | 116 | 300 |
| .60 | 1.0 | 164 | 105 | 171 | 144 | > 400 |
| .60 | 2.0 | 173 | 111 | 180 | 152 | > 400 |

- **Design (INDICATIVE): K_E(½) ≈ 126 (range 84–173), K_E(¾) ≈ 84 (58–111).** This is 85's "≈ 125" design, now with the correct Ω and the C̃ range justified by scaling rather than by a mis-stated peak-speed argument.
- Ω = 0.438 lowers K_E by 3–5%.
- **The C̃ uncertainty (factor ≈ 2 in K_E) dwarfs every ρ-refinement (≤ 12%).** The first thing to compute is the FreeFEM/x̄ harmonic sups sup_x\|U_j\| and sup\|∇U_j\| for j = 1..3, which is cheap. Command for the owner of the FreeFEM run D fields: evaluate \|U_j\| and \|∇U_j\|_op on the mesh vertices plus a mid-edge refinement, and take the max. That gives the float value; arb comes later via §6 of 85.
- **Flag for 101.** In the ℓ²((1+\|k\|)) tail slot, the coupling constants roughly double (Σ(1+\|j\|)sup\|U_j\| ≈ 2C̃ when j = 1 dominates). K_E then roughly doubles, and **no K ≤ 400 works at C̃ = 0.6**. 101's "K_E ~ ×1.8" is consistent with this, but the upper end is catastrophic. Decide the slot weight only after the C̃ sup is known. (The crude column also doubles G̃. 101's exact weight also changes δ; not modelled.)

## 4. Status table

| item | status | evidence |
|---|---|---|
| ρ₁ on the proxy Ū (FD) | **REDUCED** (measured, INDICATIVE): Lemma 3L is ×1.12–1.13 above FD; grid ±8% | §1.2, ke2_rho1_*.log |
| Rigorous ρ₁ upper bound | **REDUCED** → one arb sup S(s₁, ε₁) over D₂ (route PROVED) | §1.3, 85 §2.3 |
| Thm 1 / Lemmas 2, 3, 3L on D₂ with Dirichlet at R₂ | **CLOSED (PROVED)** | §2.1 |
| Legitimacy of Dirichlet at R₂; per-harmonic BC mixing | **CLOSED (PROVED)** | §2.2 |
| c_A (‖Δv‖ ≤ c_A‖Av‖) on D₂ | OPEN (cheap, 72 method) | §2.1 |
| P4: C-side high-k decay of E_ec (R-κ(C)) | **OPEN, decisive for the parametrix time tail** | §2.3 |
| K_E with Ω = .438 and C̃ ∈ [.3, .6] | **REDUCED**: 126 (84–173) at q = ½ | §3.3, ke2_KE.log |
| Orbit harmonic sups C̃, G̃ | **OPEN** (minimal missing input; FreeFEM fields not in the sandbox) | §3.1 |

## 5. Self-referee (adversarial)

- **S1. Is ‖∇v‖ = ‖ω‖ right with the discretisation?**
  - In the continuum: ∫|∇v|² = ∫ω² + ∫(div v)² − boundary terms, and the boundary terms vanish for v|∂ = 0. ✓
  - Discretely, ω rows are the FD Laplacian of ψ, with Thom values at the walls included (weight ½). A different quadrature for the wall row changes ρ₁ at the ≤ 2% level (the wall is not binding; the shoulder is).
  - Cross-check: FD ρ₁ lies between the Oseen symbol at U = 1 and at U = 1.19 at every k. That is physically consistent. ✓
- **S2. Grid convergence.** It is not converged: +8% from h = .03 to .02 at k = 87. The *ratio* 3L/FD fell from 1.22 to 1.13. A further refinement could push FD ρ₁ up further and the ratio toward ≈ 1.05–1.1. This direction is favourable to Lemma 3L's sharpness and irrelevant to the proof, which does not use FD.
- **S3. Thm 1-D₂ "verbatim".**
  - The one place the outer boundary could enter is the transport skewness. It needs only v|∂ = 0, not Ū·n = 0. ✓
  - The Fredholm step needs boundedness. ✓
  - The A-bootstrap needs H² Dirichlet regularity on an annulus. ✓ The constant c_A is flagged.
- **S4. Per-harmonic BC mixing.**
  - Is the operator still a closed operator with the right domain? Yes: a direct sum of closed per-k operators plus B, which is relatively bounded (lower order).
  - What would break it: a certinv core that assumes one common spatial basis across k. If the core uses DtN for all |k| < K_E, the choice is already per harmonic. ✓
- **S5. Did I prove P4 false?** No. I only showed that Thm 1's energy route does not give it. The exponential decay 105 asserts is physically right (the Stokes-layer / Oseen kernel), but the D₂ proof must control the pressure. It is labelled OPEN, not REFUTED.
- **S6. C̃ scaling is soft.**
  - The Re = 100 fluctuation amplitude is recalled, not sourced. The referee's own estimate was 0.3–0.45. I widened the range to 0.6 for the triangle-over-sups effect.
  - The table spans the range, and no conclusion depends on the central value. **Labelled SCALING throughout.**
- **S7. Proxy flow.** The steady flow, not the time mean, is used for the ρ's and S(s, ε). The time-mean bubble is shorter, while the shoulder speed is set by the outer, potential-like flow. This is inherited from 85 R7 and not re-tested here.
- **S8. The 101 column** doubles G̃ and ignores the modified δ. It is a crude flag only.
