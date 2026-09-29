# 81 — Border (Lemma B′, k = 0 bordered by D, drag-loop gain) and Level 2 (P1 extension, 71 restated)

2026-09-28. Responds to REFEREE "68–70" (§70 items) and "71–73" (N71-1, N71-2, N71-3/T5). **02_LEAF_LEDGER.md and /root/cyl/prod/* not edited.**
New files: `scripts/bl_poinc_ext.py` (+ `_i/_i2/_ii` .log/.json), `scripts/bl_level2_Q.py` (+ .log), `scripts/bl/bl_drag_loop.py`, `scripts/bl/run_drag.sh`, `scripts/bl/bl_drag_loop.log`. All < 10 min on 2 cores (P1: 11–35 s per batch; drag sweep ≈ 25 min total as 36 separate runs, each ≤ 1 min).

## 0. Status

| # | item | result | status |
|---|---|---|---|
| B1 | Lemma B′ (Sherman–Morrison fill on the block-diagonal pivot, corrected (φ,Ω) sign, corrected item 5) | §1.1; replaces 70 §2. No fill remainder in Z₀; exact inverse of M_BD := M with A → A_BD | **PROVED** |
| B2 | Cost of the fill | zero extra solves: Pu = W_Ω and φᵀP = λ_φ are already required; one scalar γ = 1 + φ₁ᵀL₁⁻¹u₁ enclosed away from 0 | PROVED (bookkeeping) |
| B3 | k = 0 bordered by D inside the pivot | border shrinks to (Ω, Re), 2×2 Ŝ; C′e_Ω = 0, e_φᵀC′ = 0 still hold (§1.2) | **PROVED** |
| B4 | certinv2 API change | `--rhs`, `--transpose`, `--border` (arrowhead), `--wlist` (§1.3) | SPEC; not implemented |
| B5 | Drag-loop gain: discretisation or physics? | **Not physics, and not the main k = 0 risk.** Zero-flow: s_D = 1.0002 at every N (16–40). On the N40 orbit mean: s_D ∈ [0.74, 1.33] for all 17 (N, Np) tested, no crossing. On the N24 orbit it jumps (−7.64 at N20 raw vs −0.02 at N20 in 70 with r₁ = 0.044): the same N, a different preprocessing, a different sign. The **isolated small σ_min(L₀)** persists (down to 6.9e-8 at N24/Np49), but it is orthogonal to U_D (overlap ≤ 3e-6), so the D bordering neither creates nor cures it (§1.4) | INDICATIVE (non-orbit, collocation) |
| L1 | P1 extended: p = 66/68/70/72/80/96 on the h = 4 elements of [4, 28] | Λ_r(70) = 18.03–18.04, Λ_r(72) = 18.54–18.56 ≥ 17.64; p = 68 fails (17.51). All certified (arb Gershgorin) | **COMPUTED-RIGOROUS** |
| L2 | P1 for the h = 2 split [4,8],…,[24,28], p = 32/36/40/48 | p = 36: Λ_r = 18.29–18.30 ≥ 17.64; p = 32 fails (16.18) | **COMPUTED-RIGOROUS** |
| L3 | Q with the extended table, ring-variable cut (M_w = 263 wall, M = 603 elsewhere) and corrected Λ_θ | **Q = 0.1877026581 ± 3e-11 ≤ 0.188** for both layouts, all elements pass; the binding element is now the far angular one ([92,100]: 6.030 vs 6.025) | COMPUTED-RIGOROUS (constants), G_sym/G_full ASSUMED (D1-a) |
| L4 | Recommendation | **Keep the 61 layout, p = 72 on [4,28]** (min certified is 70). Radial dofs equal to the split (3×72 = 6×36); no remesh | decision |
| L5 | Theorem 71-L2′ restated with c per mode class and the core-dof requirement | §2.3 | **PROVED** (given the basis requirement) |

---

## 1. Border

### 1.1 Lemma B′ [PROVED]

**Setting.** M = [[A, U], [V, C]] on X_f × ℝ^b, with the border structure of 70 §1: a column u = Ue_Ω and a row φᵀ = e_φᵀV with **Ce_Ω = 0 and e_φᵀC = 0**. Split A = A_BD + A_off, where A_BD is the block-diagonal (per-harmonic) part and every block of A_BD is invertible. P := A_BD⁻¹ (in the certificate: the certinv2 blocks, with their enclosures). E := [[I, u e_φᵀ], [0, I]].

**Definitions.**
- β := φᵀPu, γ := 1 + β. Because φ lives on k = 1 only, β = φ₁ᵀL₁⁻¹u₁ = λ_φ·u₁.
- Â := A_BD + uφᵀ, and by Sherman–Morrison **P̂ := P − (Pu)(φᵀP)/γ** (= W_Ω λ_φ/γ correction).
- Ŵ := P̂U = PU − Pu(φᵀPU)/γ. Ŝ := C − VŴ = C − VPU + (VPu)(φᵀPU)/γ.

**Lemma B′.**
1. EM = M̂ := [[Â + A_off, U], [V, C]] (row operation; uses e_φᵀC = 0).
2. Â is invertible **iff** γ ≠ 0 (matrix-determinant lemma, det Â = det A_BD · γ), and then Â⁻¹ = P̂ exactly.
3. If γ ≠ 0 and Ŝ is invertible, then M_BD := [[A_BD, U], [V, C]] is invertible and

   **M_BD⁻¹ = 𝒜 := [[P̂ + ŴŜ⁻¹VP̂, −ŴŜ⁻¹], [−Ŝ⁻¹VP̂, Ŝ⁻¹ + e_Ωe_φᵀ]].**

4. 𝒜 is the NK approximate inverse of M, with **Z₀ = ‖I − 𝒜M‖ = ‖𝒜_{·f}A_off‖**: the coupling is the only defect; there is no u_hiφᵀ remainder.
5. (φ, Ω) entry of Ŝ: Ŝ_{φΩ} = C_{φΩ} − φᵀP̂u = −β/γ. With the *exact coupled* pivot at an exact orbit (P̂ → (A + uφᵀ)⁻¹, At = 0, φ·t = 1) it equals **−1** (70 item 6 said "+1": wrong sign; the lemma always gave −1).
6. **Corrected item 5 (exact-core version, used only as a sanity statement).** Let A be Fredholm of index 0 with ker A = span t, ker Aᵀ = span ℓ, φ·t ≠ 0 and ℓ·u ≠ 0. Then A + uφᵀ is invertible. Moreover, **if** A + uφᵀ is invertible, **then** M is invertible ⟺ Ŝ is invertible. (70's "Â invertible iff M and Ŝ are" is false: M invertible does not imply Â invertible, e.g. when φ·t = 0 but the border is otherwise transversal.)

*Proof.* (1) as 70. (2) Sherman–Morrison. (3) is 70's item 2 verbatim with A replaced by A_BD (the proof of 70 only used Pu = Ŵe_Ω and VŴe_Ω = −Ŝe_Ω, which hold for P̂ = Â⁻¹ with Ce_Ω = 0). (4) M − M_BD = [[A_off, 0], [0, 0]]. (5) φᵀP̂u = β − β²/γ = β/γ, and C_{φΩ} = 0. In the exact-orbit case (A + uφᵀ)t = u gives φᵀ(A + uφᵀ)⁻¹u = φ·t = 1. (6) If (A + uφᵀ)x = 0 then pairing with ℓ gives (ℓ·u)(φ·x) = 0, so φ·x = 0, Ax = 0, x ∈ span t, and φ·x = 0 ⇒ x = 0; index 0 gives invertibility. The ⟺ is the Schur complement formula with pivot A + uφᵀ applied to EM. ∎

**Track in the certificate** (referee): γ (enclosure, must exclude 0) and, at the exact-core level, |ℓ·u|/|u| (1.3e-4–4e-4 in the sandbox). γ is the block-diagonal surrogate of ℓ·u: a small |γ| means the Ω column is nearly invisible to the phase row through L₁⁻¹.

**Blockwise bounds.** 70's Lemma-M bullets hold with P → P̂ and W → Ŵ. With certinv2 outputs: |P̂| ≤ |P| + |W_Ω||λ_φ|/|γ|_low componentwise; Ŵ, Ŝ from W = PU (extra rhs), λ = VP (transposed), and the scalars.

### 1.2 k = 0 bordered by D (moves D and the drag row into the pivot) [PROVED]

Order the border (D, Ω, Re) / (drag, Re, phase). Absorb D into the k = 0 field block: L₀^D := [[L₀, U_D], [V_D, C_DD]] with C_DD = 1 (70 §1). Then:
- A_BD := blockdiag(L₀^D, L₁, …, L_{K−1}); remaining border columns (Ω, Re), rows (Re-row, phase).
- U′ = [u; u_Re] extended by their drag-row entries: (0 for Ω, −∂rd/∂Re for Re). V′ extended by their D-slot entries C[Re,D] = C[φ,D] = 0.
- C′ = [[0, 1], [0, 0]] (rows Re, phase; cols Ω, Re). **C′e_Ω = 0 and e_φᵀC′ = 0**, so Lemma B′ applies with a 2×2 Ŝ.
- s_D = C_DD − V_DL₀⁻¹U_D is no longer a border quantity; it is the Schur scalar *inside* L₀^D. Report it as a diagnostic whenever L₀ alone is certifiable; otherwise certify L₀^D directly (§1.3 `--border`) and report σ-type diagnostics of the arrowhead Schur (§1.4 shows why this is the right choice).

### 1.3 certinv2 API change (spec)

Theorem 1 (56) gives |L*⁻¹|w ≤ T for any w > 0. Every new capability reuses the stored pass-1 quantities (D_e factors, W̃_e, Q̃_e, G̃, ρ̄_W, ρ̄_Q, c_F) and only re-runs the T evaluation.

1. **`--wlist W.npy` (n × m, >0).** T-vectors for m weight vectors in one run. Cost: one interface sweep + element pass per column; no refactorisation.
2. **`--rhs B.npy` (extra RHS columns; n × m).** Output `W̃` (float solve with the stored factors) and **ΔW ≥ |L*⁻¹B − W̃|** componentwise:
   - R_c := B_c − L W̃_c enclosed exactly (Lemma S split, as for ρ_W);
   - ΔW_c := T(w = |R_c|_up + |Lrad||W̃_c| + η·w₀), η = 2⁻⁵⁰ (keeps w > 0);
   - output json: `rhs: [{max_dW, T_path}]`, arrays in `--rhs-out W.npz` (W̃, ΔW).
   Needed columns per harmonic k: U_Ω,k, U_Re,k (all k); U_D (k = 0, only if L₀ is certified unbordered).
3. **`--transpose`.** Certify Lᵀ with the same parts (asserts (S1)–(S3) on the transposed pattern). Used for λ_φ = φ₁ᵀL₁⁻¹ (unit rhs φ₁ via `--rhs`), and λ_D at k = 0.
4. **`--border UB.npy VB.npy CB.npy` (arrowhead).** Certifies L^B = [[L, UB], [VB, CB]] with b extra indices. They are placed as one extra interface block G_* coupled to every G_i and I_e on which UB/VB are nonzero. This relaxes (S2) to "block-tridiagonal + one dense row/column block". Changes: Lemma R/H is applied to the arrowhead Schur S*_B = [[S*, g], [hᵀ, c*]]; the float inverse G̃_B by one extra Schur step; F_v gets the two extra row/column terms. For k = 0: UB = U_D (ring rows, last interface), VB = V_D (wall functional, first element + G₀), CB = 1. Output additionally `sB` = enclosure of c* − hᵀS*⁻¹g (= s_D) and its lower bound.
5. **Outputs added to the json:** `gamma` is *not* certinv2's job (it is assembled from `--rhs`/`--transpose` outputs in the A0 assembler); certinv2 only guarantees the enclosures.

### 1.4 Drag-loop gain: measurement (`bl_drag_loop.py`, FLOAT, INDICATIVE)

L₀ depends only on the time mean (quadratic nonlinearity), so K = 1 suffices. Three source states, each spectrally prolonged/restricted to (N, Np):

| state | N (Np = N+1) | s_D = 1 − V_DL₀⁻¹U_D | σ_min(L₀) / next | σ_min(L₀^D) | \|u_min·U_D\|/\|U_D\| |
|---|---|---|---|---|---|
| **zero flow** (same D, Ω, Re) | 16…40 (11 values) | **1.0001–1.0002** (all N) | 4.39e-8…4.48e-8 / 1.45e-7…1.48e-7 | = σ_min(L₀) | 6e-9 |
| **N40 orbit** (o40, D = 2.08) | 16,18,20,22,24,26,28,30,32,36,40 | 1.18, 1.33, 0.74, 0.88, 1.05, 1.13, 0.74, 0.93, 1.00, 0.95, 0.96 | 4.7e-6/9e-6, **4.3e-7**/3.8e-5, 3.4e-6/3.1e-5, **7.4e-7**/1.4e-5, 4.8e-6/2.1e-5, … | ≈ σ_min(L₀) | 1e-7…2e-5 |
| o40, Np = 49 fixed | 16,20,24,28,32,40 | 1.09, 1.03, 0.89, 0.75, 0.90, 1.09 | 7.6e-6, 1.6e-6, **6.9e-8** (next 6.1e-6), 1.5e-6, **5.6e-7** (next 9.7e-6), 3.2e-6 | ≈ σ_min(L₀) | ≤ 3e-6 |
| **N24 orbit** raw (o24, r₁ = 0, D = −0.27) | 16…40 | 1.06, 0.94, **−7.64**, 0.74, 1.50, 0.93, 1.12, 1.00, **1.89**, 0.85, 0.97 | 8e-5, …, 1.1e-5 (N20), 3.5e-6 (N32) | 2.5e-5 (N20) | ≤ 2e-4 |
| (70, o24 r₁ = 0.044, K3) | 16…26 | 1.15, 0.52, **−0.02**, 29.8, 14.0, 1.63 | | 3.2e-7 (N20) | |

(o40 N36/Np49 did not finish within the 15-min per-run timeout; not rerun. Native o40 at N40/Np49 has |F|∞ = 67; all other rows have |F|∞ = 6e2–9e4.)

**Reading.**
1. **The closure itself is not degenerate.** With the mean flow removed, V_DL₀⁻¹U_D = −2e-4 at every N: the drag-row/D-column pair is a clean, resolution-converged rank-one border. Physically this is what it should be — at zero flow the drag is the Stokes/Oseen response to the imposed D closure, O(1) and nonzero.
2. **On a well-resolved mean flow (o40), s_D stays in [0.74, 1.33] for 17 (N, Np) pairs.** No crossing of 0, and |L₀⁻¹U_D| ≤ 49.
3. **The large/negative gains of 70 are state-preprocessing artefacts of the coarse o24 state.** Same N20 grid: s_D = −0.02 (r₁ = 0.044, S_proj, K3) vs −7.64 (raw, K1). o24's mean has D = −0.27 (negative drag), so it is not a physical Re = 65 mean flow.
4. **The isolated small σ_min(L₀) is real in the discretisation and is the actual k = 0 risk**, but it is **D-independent**: its left singular vector is orthogonal to U_D (≤ 3e-6 on o40) and its right one nearly orthogonal to V_D, so bordering by D leaves it (σ_min(L₀^D) ≈ σ_min(L₀)). It wanders non-monotonically in both N and Np (6.9e-8 at N24/Np49, 3.2e-6 at N40/Np49), which a continuum singular value cannot do once resolved, and there is no symmetry of the k = 0 problem (cylinder + uniform far field break rotation and translation; time translation acts trivially on k = 0) that would force a kernel. So it is **discretisation-driven** on the evidence, most likely the ring/Λ-DtN closure rows (70 §3 localisation: ψ at mid/outer radius, φ ≈ π).

**Caveats.** (i) No state is an orbit of the rdeal discretisation. (ii) Collocation, raw ℓ² units: the absolute σ values (zero-flow 4.4e-8) are scaling, only the isolation ratio next/min (3 at zero flow, 10–90 on o40) is meaningful. (iii) Removing physics is not proved: the claim is "not converging in N, so not a continuum property" — the certificate is what decides, via σ-diagnostics of L₀^D on the production (energy-Galerkin, 76 §4.4) block. (iv) 76's Galerkin requirement means the collocation L₀ is not the operator to certify anyway; this measurement should be repeated on the Galerkin k = 0 block when it exists.

**Consequence.** Keep the k = 0 bordered-by-D block (§1.2), but **re-scope the ledger risk**: the drag loop (s_D) is benign on a resolved mean flow; the live item is the *isolated L₀ mode*, which the D bordering does not touch and which certinv2 will see directly as a large ‖(L₀^D)⁻¹‖_w. Acceptance test on the production block: isolation ratio < 10 and ‖(L₀^D)⁻¹‖_w within ×10 of the k = 1 block.

---

## 2. Level 2

### 2.1 P1 extension (`bl_poinc_ext.py`, uses 61's `certify` unchanged; arb 256 bit, Gershgorin on the congruence)

h = 4 elements (ρ = 2, 4, 6), target Λ = 17.64:

| p | 66 | 68 | **70** | **72** | 80 | 96 |
|---|---|---|---|---|---|---|
| Λ_r [4,12] | 16.99 | 17.51 | **18.03** | **18.54** | 20.61 | 24.74 |
| Λ_r [12,20] | 17.00 | 17.52 | 18.04 | 18.56 | 20.62 | 24.75 |
| Λ_r [20,28] | 17.00 | 17.52 | 18.04 | 18.56 | 20.63 | 24.75 |
| C_P ([4,12]) | 0.9713 | 0.9710 | 0.9709 | 0.9707 | 0.9703 | 0.9702 |

h = 2 split (ρ = 3,5,…,13): p = 32 → 16.17–16.18 (fail); **p = 36 → 18.29–18.30**; p = 40 → 20.41–20.42; p = 48 → 24.61–24.62. All 54 new certificates `cert=True`.

### 2.2 Recommendation
- **Layout A (keep 61/33(a1) layout), p = 72 on [4,28]** (minimum certified 70; 72 gives 5% margin). Radial dofs = 3×72 = 216, equal to layout B (6×36). No edge list changes in 61/54/72, so no knock-on to other documents.
- Layout B (split to h = 2, p = 36) is equally certified and keeps p_max = 48 (better Galerkin conditioning, cheaper per-element arb quadrature). Choose B only if the Galerkin builders cap p at 48.
- Q is the same for both (0.18770): the binding constraint is now angular on the far element, not radial.

### 2.3 Theorem 71-L2′ (restated; spec for the Galerkin builders) [PROVED given (R1)–(R3)]

**Basis requirements.**
- **(R1) Tail space.** ψ ∈ H³(D), D = {1 < r < 100}, ψ = ∂_rψ = 0 at r = 1 and 100. Mode classes: **class W** = modes 264 ≤ |m| ≤ 603, supported on the wall run [1, 1.5]; **class G** = modes |m| ≥ 604, on all of D.
- **(R2) Core dofs.** For every mode 264 ≤ |m| ≤ 603, **the C² quintic-Hermite nodal dofs (ψ, ψ′, ψ″) at r = 1.5 and every dof on r > 1.5 belong to the core**. Hence the tail functions of class W vanish with ψ, ψ′, ψ″ at 1.5 (clamped run end; H³ across the node). For |m| ≤ 263 the angular tail is empty and the radial tail is the element bubbles (61 P2).
- **(R3) Radial degrees.** p_e = 48 [1,1.5], 24 [1.5,2.5], 32 [2.5,4], **72** on [4,12],[12,20],[20,28] (or layout B: 36 on the six h = 2 elements), 32 on [28,100].

**Statement.** For G_e ≥ 0 piecewise constant, with c(M′) := M′/(M′ − 2):

  Σ_e G_e‖∇u‖²_e ≤ max( c(263)·G_w·1.5²/264², c(603)·max_e(G_e b_e²)/604² ) · ‖Δu‖²,

and the G_full term correspondingly with √c(M′)·G_f b²/(M′(M′+1)). Element-local angular constants: **Λ_θ,e = (M′+1)/(b_e√c(M′))** with M′ = 263 on the wall element (min over classes present) and 603 elsewhere.

*Proof.* Per mode class, 71 §1 verbatim on the run where the class lives: class G on D (boundary terms vanish by ψ = ψ_r = 0 at 1, 100), class W on [1, 1.5] (by (R2)). Step 3 uses η = 2/M′ for the class's lowest mode M′ + 1. The ψ-modes of different classes are disjoint, so the forms split without cross terms (61 P4). ∎

**Corrected constants (N71-1).** (M+1)/√c_M < M always, since (M+1)²(M−2) − M³ = −3M − 2 < 0: **262.99428** (M = 263) and **602.99751** (M = 603); relative loss ≈ 3/(2M²). It is not "absorbed by the +1". It *is* immaterial here: all targets are met in arb (`bl_level2_Q.log`). The tightest is the far element, 6.0300 vs 6.0249 (0.08% margin), then the wall 175.330 vs 175.3 (0.02%).

**Withdrawn.** 71 §2's "Λ_w = 402" (global-M value, 401.998) is withdrawn; under (R2) the wall uses 175.33 (class W). The alternative, raising M_w to 603, is not needed.

**Headline (N71-3 update).** Q = 0.1877026581 ± 3e-11 ≤ 0.188 at certified p, so 72's κ_T/‖T‖ revert to the 0.188-based values (68.8), pending D1-a.

---

## 3. Self-referee

- **S1 (B′, the approximate inverse).** 𝒜 inverts M_BD exactly; the whole coupling A_off enters Z₀. That is the 57/A2 architecture with block-Jacobi P. If a coupled low core is used instead, replace A_BD by (low core ⊕ blocks) — the lemma is unchanged, SM still applies because φ lives on k = 1, inside the low core.
- **S2 (γ).** Not measured here. The sandbox 70 numbers are for the exact coupled fill (Ŝ svals 0.64–5.6). γ = 1 + φ₁ᵀL₁⁻¹u₁ can in principle be ≈ 0 at the BD level even when ℓ·u ≠ 0. **To do:** compute γ on the 70 states (one line in `phi_study2.py`).
- **S3 (§1.2).** Absorbing D into k = 0 makes the drag row part of the k = 0 block; the drag row's Re-dependence moves into U′ (fine), and C′ has the required zero pattern — checked from 70 §1's printed C. The `--border` arrowhead generalisation of Theorem 1 is a SPEC, not proved. The Schur formula for one extra dense block is standard, but the F_v bookkeeping in Lemma R must be redone.
- **S4 (drag loop).** The strongest statement supported is "s_D is converged and O(1) at zero flow, and bounded away from 0 on a resolved mean; 70's crossings come from a non-physical coarse state". "Discretisation, not physics" for the isolated L₀ mode rests on non-convergence across N and Np on non-orbits. The referee's R1 objection is weakened, not removed.
- **S5 (P1 beyond 64).** `certify` is unchanged. The high-block margin δ_H grows with K′ = p − 4 + L, and the band assert passed. The relaxation cost is ≤ 0.3% (61), so C_P ≈ 0.970 is consistent with the w = 1 asymptote.
- **S6 (Q margin).** 0.18770 vs 0.188 is 0.16%, and it comes from the angular far element at M = 603 — **not** from the new p. Any change to G_sym on [92,100] or to ν moves M. G_sym and G_full remain ASSUMED (D1-a).
- **S7.** (R2) enlarges the core by 3 dofs × 2·340 modes at r = 1.5, plus all dofs of modes 264–603 on r > 1.5 (already core under 72 (MB)). This must be confirmed against 72 (MB)'s basis list before the builders start.

## 4. Proposed ledger lines (02 not edited)
> **81 (A5):** Lemma B′ PROVED — SM fill on block-diagonal pivot (no Z₀ remainder, γ = 1 + λ_φ·u₁ tracked), Ŝ_{φΩ} = −1 (exact-core), item 5 corrected (sufficient condition + Schur ⟺). D absorbed into k = 0 (2×2 border). certinv2 needs `--rhs/--transpose/--wlist/--border` (SPEC). Drag loop (INDICATIVE): s_D ≡ 1.0002 at zero flow, 0.74–1.33 on the N40 mean at 17 grids; 70's crossing was a coarse-state artefact. Live k = 0 risk = D-independent isolated L₀ mode, erratic in N/Np.
> **81 (A6/C61-2):** P1 certified to p = 96: Λ_r(70) ≥ 18.03, Λ_r(72) ≥ 18.54 on [4,28] (h = 2 split: p = 36, 18.29). Q = 0.18770 ≤ 0.188 CLOSED at certified p. 71-L2′ restated with class-wise c (263/261 wall, 603/601 global) and core requirement (R2); "402" withdrawn.
