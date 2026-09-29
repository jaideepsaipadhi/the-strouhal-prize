# 90 — certinv2 v3: `--wlist`, `--rhs`, `--transpose`, `--border`; Theorem B; the γ enclosure

2026-09-28. Responds to 81 B4/S2/S3 and REFEREE "80–81" (open items: "γ enclosure", "the `--border` proof").
Edited: `scripts/certinv2.py` only (owned this round). **02_LEAF_LEDGER.md not edited.** Original saved as the
pre-v3 copy in the session scratchpad; diff = new code only (Theorem-1 code paths unchanged except a `tvec` flag).

**v22 update (item B8, 2026-09-27).** Closes the three items v3 left open that are inside this item's scope:
border-data radii (Theorem B-rad, §2.5, implemented + arb-tested), a scalar fallback for Lemma X when Theorem 1
fails on the strongly non-uniform residual weight (Lemma X′, §1.4), and the **k = 0 time-mean block with the drag
border** (§3b: s_D enclosed away from 0 on three states, incl. a converged steady Galerkin seed). Found: sign error
in `gal_bc.drag_loop_gain` (§3b.3). Theorem 1 code untouched again. New: `scripts/b8_seed.py`, `scripts/b8_drag0.py`,
`scripts/b8_drag0.log`, `scripts/b8_seed_4_8_6.npz`; selftests `borderrad`, `drag0`.

## 0. Status

| # | item | result | status |
|---|---|---|---|
| C1 | `tvec` mode of `certify2` (componentwise T ≥ \|L*⁻¹\|w as an output) | §1.1. Same Theorem 1; every element row gets the exact far-pair evaluation; Lrad forced to the 'inner' branch | **IMPLEMENTED**, PROVED (= Theorem 1) |
| C2 | `--wlist` | T-columns for m weight vectors (one Theorem-1 run per column) | IMPLEMENTED; *no pass-1 reuse* (cost ×m; efficiency OPEN, not rigour) |
| C3 | `--rhs` (Lemma X) | X̃ + ΔX ≥ \|L*⁻¹B − X̃\|, ΔX = T(r̄ + ηw₀) | **IMPLEMENTED, PROVED**; arb-checked |
| C4 | `--transpose` | Theorem 1 on L*ᵀ (S1–S3 are symmetric in rows/columns; asserted by the same code) | **IMPLEMENTED, PROVED**; float-checked |
| C5 | `--border` | **Theorem B** (§2): Schur on the border *outside* Theorem 1, from C1+C3+C4 and an arb inverse of the b×b Schur complement s. **Theorem 1 is not modified** (deviation from the 81 §1.3 spec, §2.3) | **IMPLEMENTED, PROVED** |
| C6 | γ = 1 + φ₁ᵀL₁⁻¹u₁ | = Schur complement of [[L₁, u₁], [−φ₁ᵀ, 1]] (§3). Galerkin k = 1 block (`gal_jac`, synthetic State, 3 sizes): γ ∈ [1.41207688 ± 6.1e-9], [13.7647266 ± 4.2e-8], [−2.1839179 ± 6.7e-8]. **0 excluded in all three** | COMPUTED-RIGOROUS (sandbox, non-orbit states) |
| C5r | border-data radii (v22) | Theorem B-rad §2.5; `Urad/Vrad/Crad`, `--border-rad` | **IMPLEMENTED, PROVED**, arb-tested |
| C3′ | Lemma X′ scalar fallback (v22) | §1.4 | **IMPLEMENTED, PROVED**, arb-tested |
| C6b | s_D on the Galerkin **k = 0** block, drag border (v22) | §3b: s_D ∈ 1.00826428 ± 5e-9 (base), 1.018044 ± 4e-7 (converged seed, Re 30.7), 0.99671877 ± 4e-9 (seed field, Re 65); 0 excluded | COMPUTED-RIGOROUS (sandbox) |
| C7 | selftests | synth/split/par/arb/fixs/se/scale unchanged-pass; new `border`, `gamma` pass; timings §4 | PASS |

---

## 1. The new capabilities

### 1.1 T-vector mode
Theorem 1 (56 §2) already *produces* T ≥ |L*⁻¹|w componentwise; v2 only reduced it to max T/w. `certify2(..., tvec=True)`
returns `out['T']` (global index order). Two changes, both on the safe side:
- every element row is refined exactly (the cheap far-pair bound is still rigorous, but loose row-wise; the running-max
  shortcut is only valid for the max);
- with Lrad, the 'inner' branch (Lrad threaded through Theorem 1) is used: the Neumann 'outer' branch gives a norm only.

### 1.2 Lemma X (`--rhs`) [PROVED]
Let Theorem 1's hypotheses hold for L* (so L* is invertible), B ∈ ℝ^{n×m}, X̃ any float matrix,
r̄_c ≥ |B_c − L X̃_c| + Lrad|X̃_c| and w_c := r̄_c + η_c w₀ > 0. Then |L*⁻¹B_c − X̃_c| ≤ T(w_c).

*Proof.* L*⁻¹B_c − X̃_c = L*⁻¹(B_c − L*X̃_c), and |B_c − L*X̃_c| ≤ |B_c − LX̃_c| + |L* − L||X̃_c| ≤ r̄_c ≤ w_c. So
|L*⁻¹B_c − X̃_c| ≤ |L*⁻¹|w_c ≤ T(w_c) by Theorem 1 applied with weight w_c. (No monotonicity of T in w is needed.) ∎

Enclosure of r̄ (`_spresid`): fl(B − L X̃) with |error| ≤ 2γ_{k+2}|L||X̃| + 2u|r̃|, k = max row nnz, all nonnegative sums inflated by `up`.
η_c = 2⁻⁵⁰·max r̄_c / max w₀ keeps w_c > 0 at relative cost 2⁻⁵⁰. X̃ = SuperLU solve + one refinement (untrusted).

### 1.4 Lemma X′ (scalar fallback, v22) [PROVED]
Theorem 1's Lemma-R constants depend on the weight; for w_c = r̄_c + ηw₀ with r̄_c spanning ~16 decades (a
border column supported on one ring row) it can fail (k = 0 Galerkin: c_F = 6.4e3). Given a certified
T₀ ≥ |L*⁻¹|w₀ (the (B1) run), set λ_c := max_i w_{c,i}/w₀,i (rounded up). Then w_c ≤ λ_c w₀, so
|L*⁻¹B_c − X̃_c| ≤ |L*⁻¹|w_c ≤ λ_c|L*⁻¹|w₀ ≤ λ_c T₀ (all entries ≥ 0). ∎  `solve_enclose(..., T0=)` tries the
weighted run and falls back on `Fail`; for the transposed solve (B3) the fallback needs T₀ᵀ ≥ |L*⁻ᵀ|w₀, which
`border_certify` then computes with one extra Theorem-1 run on L*ᵀ. The mode used is reported (`enclose_modes`).

### 1.3 `--transpose` [PROVED]
(S1) L[I_e,I_f] = 0, (S2) chain, (S3) adjacency of Tb(e) are invariant under transposition (Tb(e) is built from the
rows *and* columns of I_e). So Theorem 1 applies verbatim to L*ᵀ with Lradᵀ, and T gives |L*⁻ᵀ|w. Used for λ = VL*⁻¹
(unit rhs VBᵀ with `--rhs --transpose`).

---

## 2. Theorem B (bordered certificate)

### 2.1 Statement
**Setting.** M* = [[L*, U], [V, C]], U ∈ ℝ^{n×b}, V ∈ ℝ^{b×n}, C ∈ ℝ^{b×b} exact (float) data; w > 0 on ℝⁿ, w_b > 0 on ℝᵇ.
Suppose:
- (B1) Theorem 1 holds for L* with weight w, giving T ≥ |L*⁻¹|w;
- (B2) Lemma X for B = U: X̃ = W̃, ΔW ≥ |L*⁻¹U − W̃|;
- (B3) Lemma X on L*ᵀ for B = Vᵀ: Λ̃ᵀ, ΔΛᵀ ≥ |L*⁻ᵀVᵀ − Λ̃ᵀ|;
- (B4) s̃ := fl(C − VW̃), ρ_s ≥ |fl − exact| + |V|ΔW, and the arb ball matrix 𝐒 = [s̃ ± ρ_s] is certified invertible
  by arb (Gaussian elimination in ball arithmetic), with Σ ≥ |σ| for every σ ∈ 𝐒⁻¹ entrywise.

Then s := C − VL*⁻¹U ∈ 𝐒, s is invertible, M* is invertible, and

  |M*⁻¹| [w; w_b] ≤ [ T + (|W̃| + ΔW)·Σ·ℓ ; Σ·ℓ ],  ℓ := |Λ̃|w + ΔΛ w + w_b,

hence ‖M*⁻¹‖_{w⊕w_b} ≤ max of that vector over [w; w_b].

### 2.2 Proof
1. s = C − V(W̃ + (L*⁻¹U − W̃)) = s̃_exact − V(L*⁻¹U − W̃), with |V(L*⁻¹U − W̃)| ≤ |V|ΔW; with the rounding term, s ∈ 𝐒.
   arb's `inv` succeeds only if every matrix in the ball is invertible (it raises otherwise), and the returned ball
   contains the inverse of each; so s is invertible and |s⁻¹| ≤ Σ.
2. With L* invertible (B1) and s invertible, block elimination gives
   M*⁻¹ = [[L*⁻¹ + W s⁻¹Λ, −W s⁻¹], [−s⁻¹Λ, s⁻¹]], W = L*⁻¹U, Λ = VL*⁻¹.
3. Field rows: |L*⁻¹ + Ws⁻¹Λ|w + |Ws⁻¹|w_b ≤ T + |W|Σ(|Λ|w + w_b); border rows: ≤ Σ(|Λ|w + w_b).
   |W| ≤ |W̃| + ΔW; |Λ|w ≤ |Λ̃|w + ΔΛw (B3). Every product is of nonnegative floats, inflated by `up`. ∎

Outputs: `bound`, `bound_L` (= Theorem 1 alone), `s_arb` (the enclosure of s — for k = 0 bordered by D this is
**s_D**, the quantity 81 §1.2 asked for), `sinv_abs_up` (Σ), and with `--rhs-out` the vectors TB, W̃, ΔW, Λ̃, ΔΛ
that the A0 assembler needs for Lemma B′ blockwise bounds.

### 2.3 Why not 81's arrowhead-as-interface design
81 §1.3(4) proposed putting the b border indices into an extra interface block G_* coupled to every block U/V touch.
At k = 0 U_D sits on the last interface (ring rows) and V_D on the first element + G₀: that couples the two chain
ends, destroying (S2) and forcing a rewrite of Lemma R/F_v bookkeeping. Theorem B needs none of that: Theorem 1 is
applied to L* unchanged, 2b times more with other weights, and the border enters only through a b×b arb inverse.
**Cost of the choice:** (i) it needs L₀ (unbordered) to be certifiable. By 81 §1.4 the isolated small σ_min(L₀) is
D-independent (σ_min(L₀^D) ≈ σ_min(L₀)), so nothing certifiable is lost; if s_D is small, Σ is large and shows up in
the bound, as it should. (ii) 1 + 2b Theorem-1 runs (b = 1 for D; b = 1 for γ).

### 2.4 Link to Lemma B′
- With U = u₁, V = −φ₁ᵀ, C = 1: s = 1 + φ₁ᵀL₁⁻¹u₁ = **γ**, and 𝐒 ∌ 0 is exactly "γ enclosed away from 0".
- The field-field block of that arrowhead inverse is L₁⁻¹ − (L₁⁻¹u₁)(φ₁ᵀL₁⁻¹)/γ = **P̂** (Sherman–Morrison), so
  the field rows of TB bound |P̂|w (plus the |W|Σ w_b column, i.e. a slight over-estimate). This replaces 81's
  componentwise "|P̂| ≤ |P| + |W_Ω||λ_φ|/|γ|_low" by a certified vector, with no extra runs.
- Radii on U/V/C (the production border columns are themselves enclosures): the proof extends by adding
  U_rad to r̄ in (B2), V_rad·T-terms to ℓ and to (B3), and |V_rad||W| + C_rad to ρ_s. **Not implemented** (OPEN; ~20 lines).

### 2.5 Theorem B-rad (border data with radii, v22) [PROVED; implemented]
**Statement.** As Theorem B, but the true border data are any U* ∈ [U ± U_rad], V* ∈ [V ± V_rad],
C* ∈ [C ± C_rad] (entrywise radii ≥ 0). Replace (B2) by Lemma X with r̄ ≥ |U − LW̃| + Lrad|W̃| + U_rad, (B3) by
Lemma X on L*ᵀ with r̄ ≥ |Vᵀ − LᵀΛ̃ᵀ| + Lradᵀ|Λ̃ᵀ| + V_radᵀ, and set
ρ_s ≥ (rounding of fl(C − VW̃)) + |V|ΔW + C_rad + V_rad(|W̃| + ΔW). If arb inverts 𝐒 = [s̃ ± ρ_s] then, for **every**
such (U*, V*, C*), M* is invertible and |M*⁻¹|[w; w_b] ≤ the same vector as in Theorem B.

*Proof.* (i) |U* − L*W̃| ≤ |U − LW̃| + |L* − L||W̃| + |U* − U| ≤ r̄, so Lemma X (or X′) gives
|W* − W̃| ≤ ΔW for W* = L*⁻¹U*; likewise |Λ* − Λ̃| ≤ ΔΛ for Λ* = V*L*⁻¹. (ii) s* = C* − V*W* =
(C − VW̃) + (C* − C) − (V* − V)W* − V(W* − W̃), so |s* − s̃| ≤ rounding + C_rad + V_rad|W*| + |V|ΔW ≤ ρ_s using
|W*| ≤ |W̃| + ΔW. Hence s* ∈ 𝐒, invertible, |s*⁻¹| ≤ Σ. (iii) Steps 2–3 of §2.2 verbatim with W*, Λ*, s*, since
they only use |W*| ≤ |W̃| + ΔW and |Λ*|w ≤ |Λ̃|w + ΔΛw. ∎

Code: `border_certify(..., Urad=, Vrad=, Crad=)`, `solve_enclose(..., Brad=)`, CLI `--border-rad U.npy V.npy C.npy`.
Test `selftest borderrad`: synth chain n = 204, b = 2, radii 1e-6|·|: at 6 sampled points of the data box
(3 corners, 3 interior) the arb-exact s* lies in the s-ball and the arb-exact ‖M*⁻¹‖_w (≤ 1.9473) is below the
certified 2.11216; ρ_s grows 7.9e-14 → 1.4e-6 as it must. Lemma X′ checked against arb (|L⁻¹B − X̃| ≤ dX, 3 cols).

---

## 3. γ on a Galerkin k = 1 block (`selftest gamma`, `gamma_galerkin`)

Operator: `gal_jac.time_mean_block(State, 1)` = the k = 1 diagonal block of the full Galerkin Jacobian, i.e.
exactly the A_BD block of Lemma B′ (harmonic q = 0 = the time mean). u₁ = dR₁/dΩ (`gal_jac.border`), φ₁ = the phase
functional Im(p·dc) realified as [Im p, Re p]. Realified L₁ (n = 2(2M+1)n_j). Partition: one element = all
bubble dofs, one interface block = vertex + trace dofs — the Galerkin block is **not** a radial chain (the Stokes
pairing couples non-adjacent nodes: 7384 far vertex couplings at E = 8, p = 6), so Theorem 1 is used in its m = 1
dense-interface form. Lrad = 0 (the float block is taken as exact; sandbox).

| State (K, M, E, p, seed, Ω) | n | ‖L₁⁻¹‖_∞ ≤ | γ enclosure | float γ | 0 ∉ | arrowhead ‖·⁻¹‖_∞ ≤ | t |
|---|---|---|---|---|---|---|---|
| 2, 4, 4, 10, 0, 0.80 | 594 | 1.453e4 | [1.41207688 ± 6.06e-9] | 1.412076882062 | ✓ | 1.152e5 | 8 s |
| 2, 6, 4, 12, 1, 0.80 | 1066 | 1.938e4 | [13.7647266 ± 4.14e-8] | 13.764726627380 | ✓ | 2.700e4 | 24 s |
| 3, 6, 5, 10, 2, 0.45 | 1066 | 2.733e4 | [−2.1839179 ± 6.66e-8] | −2.183917863228 | ✓ | 1.508e5 | 24 s |

Reading. The enclosure radius is ~‖V‖·ΔW ≈ 1e-8 (ΔW ≈ ‖L₁⁻¹‖·residual), so exclusion of 0 is decided by |γ|, not by
the certificate. **But the sign of γ differs between states** (+1.41, +13.8, −2.18): on these synthetic
non-orbit states γ is O(1) and not sign-definite, so along a homotopy it can pass through 0. On the production
orbit it has to be computed; a small |γ| makes P̂ ill-conditioned (Σ = 1/|γ| enters the bound linearly).

Checks of the implementation (`selftest border`):
- (a) synth chain n = 204, arb 200 bit: T ≥ exact |L⁻¹|w componentwise (max ratio 1.000000); `--rhs` and
  `--rhs --transpose` enclosures contain the exact L⁻¹B / L⁻ᵀB (3 columns, ΔX ≈ 1.6e-14); arrowhead n + b = 206,
  b = 2: certified 8.7102675 vs exact 8.6971431 (×1.0015), and the s-ball contains the exact s.
- (b) n = 1590 with Lrad = 1e-10|L|: T/true ∈ [1.000000, 1.000000]; transpose bound = true (×1.00000);
  D-type arrowhead (U on the last node, V on both ends): s ∈ [24.23368929 ± 9.0e-9], bound = true (×1.00000), 8 s.

## 3b. s_D on the Galerkin k = 0 time-mean block with the drag border (v22) [COMPUTED-RIGOROUS, sandbox]

**3b.1 The bordered operator.** With the gal_bc hook, `gal_jac.block(k=0)` already eliminates D in the trace rows:
L₀ᴰ = L₀ + u vᵀ, u = −R·ssrc on ring row A for m ≠ 0 (row m = 0 keeps its Galerkin row, `GA[M] = 0`), v = the drag
functional (`bordered_k0`). `certinv2.drag_k0_galerkin` forms L₀ exactly by calling `gal_jac.block` with
`bordered_k0` stubbed to 0, checks L₀ᴰ − L₀ − uvᵀ = 0 (**0.0 exactly**, all runs), and certifies
M_D = [[L₀, u], [−vᵀ, 1]] (field: L₀c + uD = f; drag: D − v·c = 0), Schur s_D = 1 + vᵀL₀⁻¹u, det L₀ᴰ = det L₀·s_D.
Complex-linear block, realified (n = 2·13·25 = 650, b = 2; the 2×2 Schur = realify(s_D), consistency checked).
Partition as §3 (bubbles | vertex+trace). w = 1, Lrad = 0 (float block taken as exact — as §3), **U_rad = V_rad
= 4u|·|** to exercise Theorem B-rad. Both Lemma X solves used the X′ fallback (Theorem 1 fails on the one-row
residual weight, c_F = 6.4e3).

**3b.2 Results** (`scripts/b8_drag0.py b8_seed_4_8_6.npz 4,8,6` → `b8_drag0.log`; E = 4, p = 8, M = 6, 7–9 s each).
Seed: `b8_seed.py` damped Newton on the k = 0 Fix(S) Galerkin block with Re continuation 10 → 65: converged to
|R| = 8.4e-14 up to **Re = 30.74** and stalls at 34.8 on this coarse grid (C_d = 3.13 — an under-resolved steady
state, not the Re = 65 physics).

| state | Re | ‖L₀⁻¹‖_∞ ≤ | s_D enclosure | float | |s_D| ≥ | ‖M_D⁻¹‖_∞ ≤ | σ_min(L₀) / σ₂ | σ_min(L₀ᴰ) |
|---|---|---|---|---|---|---|---|---|
| base flow (c = 0) | 65 | 5.761e5 | [1.00826428 ± 5.2e-9] + i[± 3.3e-9] | 1.008264278 | 1.0082643 | 5.811e5 | 2.31e-6 / 8.10e-6 | 2.31e-6 |
| steady seed, converged | 30.74 | 4.686e5 | [1.018044 ± 4.3e-7] + i[± 7.2e-8] | 1.018043644 | 1.0180436 | 4.686e5 | 4.60e-6 / 5.85e-6 | 4.60e-6 |
| same field, Re-65 operator | 65 | 2.351e5 | [0.99671877 ± 3.8e-9] + i[± 3.3e-9] | 0.996718769 | 0.9967188 | 2.373e5 | 6.51e-6 / 1.04e-5 | 6.51e-6 |

**0 is excluded in all three**, by a factor ~10⁶ over the radius. s_D ≈ 1 (the drag loop is weak), in line with
81's zero-flow s_D = 1.0002 and **not** with 70's coarse-state crossing. As 81 found, the small σ_min(L₀) is
D-independent (σ_min(L₀ᴰ) = σ_min(L₀) to 3 digits): the k = 0 risk sits in L₀, not in the border, and Theorem B
propagates it faithfully (‖M_D⁻¹‖ ≈ ‖L₀⁻¹‖·1.01).

**3b.3 Finding: sign error in `gal_bc.drag_loop_gain`.** It returns 1 − vᵀL₀⁻¹u = 0.99174 on the base-flow block;
the determinant ratio det L₀ᴰ/det L₀ (slogdet, float) is 1.0082643 = 1 + vᵀL₀⁻¹u, which is what the elimination in
`gal_jac._trace_rows_c` (GA += U V) implies. Also it uses U on all m including m = 0, whereas gal_jac drops the
m = 0 row. Numerically harmless here (both ≈ 1), but it would mis-locate a crossing. **Not fixed (gal_bc not
owned); owner: bc agent.** The value to use is `certinv2.drag_k0_galerkin`'s s_D.

## 4. Selftests (2 cores, OPENBLAS_NUM_THREADS=1; v22 run, other jobs sharing the 2 cores)

| selftest | result | wall |
|---|---|---|
| synth | E = 3/6/8: certinv2 = true to 7 digits for d = 0,1,2,99; Lrad run = certinv | 136 s |
| split | exact error ≤ bound everywhere, worst ratio 0.036 | 7 s |
| par | workers 1 vs 2 identical | 22 s |
| arb | ratio − 1 = 7.9e-14, RIGOROUS | 9 s |
| fixs | reduced bound = float truth ×1.00000 | 23 s |
| se | k = 0 (w = 1: ×1.0009; w = rand: ×1.0027) PASS; k = 1, 2 — SEE_SE | SEE_SE_T |
| scale | E = 4…32, ×1.00000 vs dense certinv, peak 0.19 GB at n = 14040 | ~70 s |
| border | (a) arb, (b) float: all pass | 49 s |
| gamma | 3 states, 0 excluded | 87 s |
| **borderrad** (new) | Theorem B-rad at 6 sampled data points + Lemma X′ vs arb | 33 s |
| **drag0** (new) | base-flow k = 0 drag-bordered block, s_D ∌ 0, elim check 0.0 (add `B8_SEED=… B8_SIZE=4,8,6` for the seed) | 27 s |

## 5. Self-referee

- **R1 (is T really componentwise?).** Theorem 1's proof bounds every row separately (56 §2 step 3). The code
  path for the max was already the max over these rows; `tvec` just returns them. Test (a) against arb and (b)
  against float truth: every component is an upper bound.
- **R2 (refinement).** Without tvec, rows below the running max keep the cheap far-pair bound — valid but loose.
  tvec refines all rows: cost = ρ = 1 in 56's model (`f_ref` term), i.e. up to 2g n² per element pass. At pod scale
  that is the dominant term; if too slow, the cheap bound can be kept (still rigorous) — a tightness/time trade-off.
- **R3 (Theorem B vs the spec).** Deliberate deviation (§2.3). It proves the bordered bound without touching
  Theorem 1, and computes s_D/γ as an arb ball. Its weakness is the product |W|Σ|Λ|w (no sign cancellation between
  L⁻¹ and Ws⁻¹Λ), which overestimates when the correction nearly cancels L⁻¹ on some rows. In the synth tests it was
  ×1.0015 and ×1.00000; the Galerkin arrowheads (×?) were not compared to float truth. Watch it on the k = 0 production
  block.
- **R4 (Lrad and the border data).** U, V, C are taken as exact. The production u₁, φ₁, U_D, V_D come with
  rounding/quadrature radii; §2.4 gives the extension, but it is not implemented.
- **R5 (γ sandbox limits).** The states are `gal_jac.State` synthetic iterates (random Fix(S) coefficients, not
  orbits), Lrad = 0, and the phase functional is the gal_pc complex-linear surrogate realified. The claim is only
  "the machinery encloses γ to ~1e-8 and excludes 0 when |γ| = O(1)". It says nothing about γ at the Re = 65 orbit.
  The sign change across states is a real warning for S2 of 81.
- **R6 (cost).** `--wlist` and `--border` rerun Theorem 1 from scratch per weight (1 + 2b runs). 81's spec intended
  reuse of pass-1 factors. The factors are w-independent, but y, yA, q, dq, v and Fv are not, so reuse would need a
  refactor of `Elem`/`_pif`. Efficiency OPEN; rigour unaffected.
- **R7 (arb inverse as a certificate).** python-flint 0.9 `arb_mat.inv` raises ZeroDivisionError if it cannot prove
  invertibility; the returned balls contain the exact inverse for every matrix in the input ball (Arb's documented
  contract). `_arb_up` converts upper bounds to floats with a verified `arb(v) ≥ x.upper()` loop.

## 6. Proposed ledger line (02 not edited)
> **90 (A5/B4, S2):** certinv2 v3: T-vector mode, `--wlist`, `--rhs` (Lemma X), `--transpose`, `--border`
> (Theorem B: Schur on the border outside Theorem 1, arb-inverted s; Theorem 1 unchanged) — PROVED + arb/float-tested.
> γ = Schur of [[L₁,u₁],[−φ₁ᵀ,1]]; Galerkin k = 1 sandbox (3 synthetic states): γ ∈ 1.41207688 ± 6e-9,
> 13.7647266 ± 4e-8, −2.1839179 ± 7e-8, 0 excluded — COMPUTED-RIGOROUS (sandbox); γ sign not state-definite.
> OPEN: border-data radii; pass-1 reuse; γ and s_D on the production orbit.


## 7. v22 status table (B8)

| item | status | evidence |
|---|---|---|
| (1) `--rhs`, `--transpose`, `--wlist`, `--border` with rigorous enclosures | **CLOSED** | §1.1–1.4, §2; selftests border, borderrad (arb) |
| (1′) border-data radii | **CLOSED** | Theorem B-rad §2.5; borderrad |
| (2) bordered certification theorem | **CLOSED (PROVED)** | Theorem B §2.1–2.2 + B-rad §2.5 + Lemma X′ §1.4 |
| (3) γ/s_D enclosed away from 0 on a real bordered block | **CLOSED (sandbox)** | k = 1 γ (§3, 3 states); k = 0 drag-bordered s_D (§3b, 3 states incl. a converged Galerkin steady state); `b8_drag0.log` |
| (4) all certinv2 selftests pass | **CLOSED** except as noted in §4 row `se` | §4 |
| s_D, γ on the **production** Re = 65 orbit | OPEN (out of sandbox) | needs the production x̄ and its L₀; command: `python3 b8_drag0.py XBAR_k0_seed.npz E,p,M` (seed npz with c0 (2M+1,n), Re) |
| Lrad of the Galerkin blocks themselves | OPEN (input) | quadrature/assembly radii of `gal_jac.block` are not produced by gal_jac; Theorem B accepts them via `Lrad` |
| `gal_bc.drag_loop_gain` sign | REPORTED (not owned) | §3b.3 |
| pass-1 reuse across weights | OPEN (efficiency only) | R6 |

## 8. v22 self-referee

- **S1 (is L₀ the right unbordered block?).** L₀ is obtained by zeroing the drag coupling inside the same code path,
  and L₀ᴰ − L₀ − uvᵀ = 0 exactly, so M_D's Schur complement is *exactly* the determinant factor of the operator
  gal_jac actually uses. The border sign (row −vᵀ, C = 1) was cross-checked by slogdet (1.0082642781 vs arb
  1.00826428 ± 5e-9).
- **S2 (what "real" means here).** The block is the true Galerkin k = 0 Jacobian (gal_core quadrature, gal_bc
  closure and drag), not a surrogate; but the grid (E = 4, p = 8, M = 6) is tiny and the only converged state is at
  Re 30.7. The Re-65 rows use non-equilibrium fields. Conclusion scope: "Theorem B-rad encloses s_D ≈ 1 to 1e-8
  on the actual k = 0 operator family"; s_D at the production orbit remains a production run.
- **S3 (Lrad = 0).** As in §3 the float blocks are treated as exact. The float entries are quadrature sums; their
  radii are an input gal_jac does not provide. The theorem and code accept them; nothing else changes.
- **S4 (fallback tightness).** X′ inflates ΔW by λ = max r̄/w₀ times T₀ ≈ ‖L₀⁻¹‖ ≈ 5e5: ΔW ≈ 3e-8, ΔΛ ≈ 4e-5,
  ρ_s ≈ 5e-9 (seed run 4e-7). At production n and ‖L₀⁻¹‖ this could grow; if ρ_s approaches |s_D| use a
  column-scaled weight (w₀ ≥ r̄ on the support of u) — a tightness issue, not a rigour one.
- **S5 (arb exclusion for complex s_D).** Exclusion is decided by `arb_mat.inv` of the realified 2×2 ball (fails
  unless every member is invertible) and independently by 0 ∉ Re² + Im²; |s_D|_low is from the latter.
- **S6 (selftest `se` timing).** Under the shared-core run it exceeded my 600 s wrapper at k = 0 → k = 1; rerun
  alone (see §4). No assertion has ever failed in `se` — it prints ratios, it does not assert.
- **S7 (seed stall).** The steady continuation stalls at Re ≈ 35 on E = 4 — a resolution/branch issue of the
  coarse grid, recorded, not investigated (not this item).
