# 351 — Reducing the k = 0 transparency-loop amplification by formulation, not resolution

2026-10-02. Inputs: 306 (Lemma 306-1), 117 (117-T), 105 (radii, cuts, §5), 326 §4, 347, 349, 350 + the def350 pod result.
Script: `loc351.py` (new; na347 setup + input-localized/output-localized gains). Logs: `loc351_r300x.log` (Nečas form, 5 overlaps), `loc351_pfree.log` (pressure-free form, §3), `loc351_NA.log` (plain N_A by input element, §4). JSONs alongside.
No other file edited. Labels: PROVED / IND (coarse r300_exact326, 12,6,24,2, J0⁻¹ on Fix(S) as the X̂ proxy, as in na347) / OPEN.
Element numbers in the tables are the **coarse 12-element layout**. Production element numbers (23-element layout) in the brief are mapped by radius.

## 0. Verdict

1. **The loop does not see only S₂ [PROVED].** The global residual enters through the nonlocal X̂. What *does* localize is the gain: Π_c ≤ Σ_j G_j‖ρ_j‖_N over a disjoint partition of the residual (§1). G_j falls ~1/r away from the near wake and rises again at the outer edge element. **Regional budgets replace the flat 2.8·10⁻⁷.**
2. **Moving S₂ inward helps by about ×9–15 [IND].** G_global goes from 1.92·10⁵ ([20,30]) to 2.2·10⁴ ([3,6]) and 1.3·10⁴ ([2,4]). The architectural cost is listed in §2. It moves no defect: the residual still enters everywhere.
3. **Pressure.** Per-mode β gains only 0.3–7 %, because the worst direction is m = 1. A **pressure-free identity** (§3, PROVED) removes β entirely:
   - this deletes the owed arb-β item;
   - the gain falls ×1.5 at [20,30] and ×1.2 at [3,6].
4. **Far field [PROVED form, IND numbers].** The orbit's strong-form defect (B_sm of x̄) is not a loop quantity. Lemma 306-1 is linear in the data y, so it is a Z-term. F(x̄) belongs to **Y₀^c** (ledger Y1). There the allowance is ~3.3·10⁻⁷ (341: thr = 4·b·Z₂·Y_int), so this is **not a weaker tolerance**. The far field gets no relief either way.
5. **Net: no formulation change gives the orders of magnitude needed.**
   - The best combination is S₂ = [3,6], pressure-free, regional budget. It gains ×25–×1600 depending on the region.
   - The core near the cylinder **passes**.
   - The S₂ zone fails by ×30.
   - The interior wake fails by ~×10⁴, and the edge element by ~×10⁵.
   - Both of those are resolution or edge-row-artefact problems (350 §0), not amplification.

## 1. What the loop sees (question 1)

**Restatement [PROVED].** This is the 105 radii setting:
- χ₁ = 1 on r ≤ ρ_c′ and 0 on r ≥ ρ_c;
- S₂ = supp∇χ₂ ⊂ [ρ₀, ρ₀′] lies inside {χ₁ = 1};
- E_{c→e}y = L(χ₁u_h) + ∇(χ₁p_h) − χ̃₁y = χ₁ρ^D + [L,χ₁]u_h + p_h∇χ₁, with ρ^D the core residual.

For any extension ũ of u_h|_{r≤ρ_c}:

  [L,χ₁]ũ + p̃∇χ₁ = −(L_w𝒟ũ + ∇𝒫) + (1−χ₁)ρ̃(ũ).

Here X̂(L_w𝒟ũ + ∇𝒫) = 𝒟ũ vanishes on r < ρ_c′ ⊃ S₂. Hence

  **XYy = E_{e→c} X̂ [χ₁ρ^D + (1−χ₁)ρ̃(ũ)]**, with the infimum over extensions ũ.

**Consequences.**
- (a) X̂ is a global solve. E_{e→c} reads its output on S₂ (plus [ρ₀, ρ_b] for the wake term). **The input is the whole residual on r ≤ ρ_c, plus the extension's residual beyond.** It is not ρ|_{S₂}. The S₂ residual has no special status.
- (b) The DtN continuation ũ = u_h gives (1−χ₁)ρ̃ = (1−χ₁)ρ^D + edge. So the residual on [ρ_c, R] enters too.
  - An L_w-exact extension beyond ρ_c only moves it to a Neumann-mismatch layer at ρ_c, of the same transported size.
  - A better extension is OPEN, and I see no reason it exists.
- (c) **The correct bound is a regional one.** Split the Galerkin residual vector by disjoint dof ownership, b = Σ_j b_j. Then

  **Π_c ≤ Σ_j G_j ‖b_j‖_N**, with G_j := sup over b supported on the dofs meeting region j of ‖E X̂ b‖/‖b‖_N.

  The dual norm of each b_j is the sub-block of the **full** W⁻¹, not W_j⁻¹. The first run used W_j⁻¹ and over-stated G_j near the wall ×50; that is fixed in `loc351.py`.

**Measured G_j** (S₂ = [20,30], Nečas per-m β, stacked √2σ; global 1.92·10⁵; 350's triangle form gives 1.36·10⁵):

| coarse element | r | G_j | G_j / G_global |
|---|---|---|---|
| 0 | 1–1.6 | 2.4e4 | 0.13 |
| 2–3 | 2.6–6.7 | 1.2e5 / 1.1e5 | 0.6 |
| 5 | 11–17 | 4.9e4 | 0.25 |
| 6 (≈ prod 12–13, S₂) | 17–28 | 2.8e4 | 0.15 |
| 7 | 28–45 | 1.6e4 | 0.08 |
| 8–9 | 45–116 | 9.0e3 / 7.0e3 | 0.04 |
| 10 | 116–187 | 9.0e3 | 0.05 |
| 11 (edge) | 187–300 | 2.7e4 | 0.14 |

- The worst input sits at r ≈ 3–7 (near wake / recirculation; the group-A direction). There the defect is 10⁻⁹–10⁻¹¹.
- The far wake is only 13–27× below global. **It is not negligible.**
- The rise at the edge element is the DtN-row coupling.

## 2. Moving S₂ inward (question 2) [IND]

The commutator coefficients are recomputed per S₂:
- P₂ = (∫r log r)^{1/2};
- g = 1/ℓ;
- sup|Ū|, sup|∇Ū| = (1.09, 0.057), (1.15, 0.15), (1.2, 0.3), (1.3, 0.5), (1.4, 0.8) going inward. The inner values are IND guesses (potential flow plus wake), owed from the orbit.
- β_m is per annulus. It depends only on b/a, so β₁ = 0.187 at b/a = 2 against 0.114 at b/a = 1.5.

| S₂ | P₂ | β₁ | G_global, Nečas | G_global, pressure-free | edge G_11 (pfree) | S₂-zone G (pfree) |
|---|---|---|---|---|---|---|
| [20,30] | 28.4 | 0.114 | 1.92e5 | 1.26e5 | 1.8e4 | 1.9e4 |
| [10,20] | 20.3 | 0.187 | 8.9e4 | 6.9e4 | 1.1e4 | — |
| [5,10] | 8.76 | 0.187 | 4.0e4 | 3.2e4 | 5.2e3 | — |
| **[3,6]** | 4.60 | 0.187 | **2.2e4** | **1.76e4** | 2.9e3 | 1.0e4 (r 2.6–6.7) |
| [2,4] | 2.56 | 0.187 | 1.3e4 | 1.02e4 | 1.7e3 | — |

The gain is ×9–15 and comes from P₂/ℓ. N_A itself (1.15·10³) does not change: it is a global object.

**Cost to 105 if ρ₀ = 3** (all are recomputations, none is a new obstruction):
- c_S₂ in arb (cs2_347 with the new S₂).
- The z_ce arb constants (297/298 were taken at [20,30]).
- The Y_e flux embedding √(2π)(2ρ₀+1)^{−1/4}, which goes 0.39 → 0.61 (×1.6).
- X̂ at k = 0 must hold for data on r ≥ 3. That is X_A / L_w with U♭ on R² (v54), already the setting.
- The overlap 𝒪 = [ρ₀, ρ_c] grows, so Y₀^blend must be checked on [3, ρ_c]. It is trivially satisfied if x̄_ext := x̄_G there.
- The radius order ρ₀′ = 6 < ρ_a is unchanged.
- T1 (L = L_w on r ≥ ρ_b) is unaffected.
- **Bigger overlaps do not help.** The r ≈ 3–7 band is where G_j peaks for every S₂.

## 3. Pressure (question 3)

**Per-mode β [IND].** Nečas per mode, with β_m in place of min β, changes G_global by 0.3 % at [20,30] and 7 % at [3,6]. The top output direction is m = 1, so a mode-weighted estimate does not recover 350's ×9.8.

**Pressure-free identity [PROVED].**
- Take φ ∈ V(D₂) divergence-free. Then (1−χ₂)p is compactly supported in D₂ (χ₂ = 1 near R, and φ = 0 at the wall), so ⟨∇((1−χ₂)p), φ⟩ = 0.
- Therefore ⟨p∇χ₂, φ⟩ = ⟨(1−χ₂)∇p, φ⟩ = ⟨(1−χ₂)(ρ − L_w u), φ⟩.
- Integrating by parts (div u = div Ū = 0, (1−χ₂)φ = 0 at the wall) gives

  |⟨p∇χ₂, φ⟩| ≤ (1 + gP₂)[‖ρ‖_{N(r<ρ₀′)} + ν‖∇u‖_{D} + 2U_D‖u‖_{D}]·‖∇φ‖, with D = [1, ρ₀′].

**What it does.**
- No inf-sup constant appears, so **β drops out and so does the arb-β debt**.
- The direct term goes from gP/β = 24.6 to 1 + gP = 3.8.
- Only the residual on r < ρ₀′ enters this term.
- Numbers (√4σ of the 4-block stack, with U_D = 1.5 IND): G_global goes 1.92e5 → 1.26e5 at [20,30] and 2.2e4 → 1.76e4 at [3,6].
- It is now limited by 2U_D(1 + gP)‖u‖_D, the inner-disk L² response. A direct pressure Gram (350 §6) might still do better at [20,30]; it is not needed at [3,6].

## 4. Is the far-field residual really in the loop? (question 4)

- **Lemma 306-1 is linear in y.** ρ_h is the operator y ↦ L_wC_hy + ∇p − χ̃₁y. Π_c is a **Z₁-term**, and its interior part is the certified operator defect Z₁^c (certinv2, with the |m| > M sector inverted by the exact tail Schur T, not left as a defect).
- **def350's B_sm is the strong-form residual of x̄ itself, i.e. F(x̄). That is a Y₀^c quantity (ledger Y1), not ρ_h.** 347 §2 and 350 §1 ("bounds Z₁^c … for x̄ itself") conflate the two. The orbit's k = 0 residual never multiplies the loop gain.
- **This is not a relief.** Y₀^c ≤ ‖A F(x̄)‖, with the A gain by input element (`loc351_NA.log`):
  - G_j^Y/√2 is 0.5–0.7·10³ at r 2–10, 50–100 at r 45–190, and 230 at the edge;
  - the global value is N_A = 1151 (reproduced).
- The allowance is Y_int ≈ 0.75/(4·294·1938) = 3.3·10⁻⁷ (341, in units of Y_c). That is the same order as the loop target, so the per-region Y-targets are ~10⁻⁹–10⁻⁸.
- One genuine difference: Y_c = V(D₂)′ is blind to a pure layer at r = R. So the edge artefact of the symbol DtN row, to the extent it is a boundary layer, is **not** charged in Y₀^c, but its interior part in [234,300] is.
- **Status: OPEN.** Which ledger slot owns which piece of the 0.57 must be settled before production. I recommend defect_dd with arb rows, so Y1 is MISSING → computable.

## 5. New targets (loop, ε_K0 = 0.05 split 0.005 / 0.01 / 0.015 / 0.02)

Configuration: S₂ = [3,6], pressure-free form, regional budget. G_j comes from coarse IND and is mapped to production elements by radius.

| region (production) | r | G_j | target ‖ρ_j‖_N | current (def350 pod) | verdict | gain vs flat 2.8e-7 |
|---|---|---|---|---|---|---|
| near cylinder, el 3–7 | 2–9 | ≤ 1.1e4 | **4.5e-7** | 1e-11–1e-9 | **PASS** (×450) | ×1600 |
| S₂ zone incl. old S₂ el 12–13 | 9–45 | ≤ 4.6e3 | **2.2e-6** | 5e-6–6e-5 | FAIL ×30 | ×8 |
| interior wake | 45–190 | ≤ 9.6e2 | **1.6e-5** (zone sum) | 1e-4–1e-1 | FAIL ~×6e3 | ×55 |
| edge element | 190/234–300 | 2.9e3 | **6.9e-6** | 0.51 | FAIL ~×7e4 | ×25 |

At S₂ = [20,30] with Nečas (current architecture), the same split gives:
- near: 4e-8;
- zone: 3.6e-7;
- interior: 1.7e-6;
- edge: 7.4e-7.

**Conclusion.**
- Formulation changes buy ×10–×50 on the binding regions. They do not buy 10⁴–10⁵.
- The interior-wake and edge defects still need what 350 §0 said: angular resolution of the wake (M ≈ 450–600 at R = 300, a smaller R, or a wake-adapted basis), and removal of the edge-row artefact (arb DtN row, and the weak-form N-norm in place of the Hardy strong-form bound on the last element).
- The near-cylinder core already meets its target with large margin.

## 6. Owed

- G_j at production (23,14,128,8). This is `loc351.py` on the pod, as for na347: dense LU 10 GB, plus ~2·#regions ARPACK runs. Set `GROUPS="a-b;..."` by radius, and `S2LIST`, `UGB` (sup|Ū|, sup|∇Ū| per S₂) and `UD` from the orbit.
- sup|Ū|, sup|∇Ū| on the inner S₂ and on D = [1,6] from the orbit (here they are IND guesses).
- The c_S₂ / z_ce arb recomputation at ρ₀ = 3.
- The weak-form N-norm of the last-element residual, to separate the boundary-layer part (invisible to Y_c) from the interior part.
- Decide whether B_sm(x̄) is booked in Y1 or in S3 (§4). It is not both.

Reproduce: `GAL_DTN_CACHE=<cache> [PFREE=1|GLOBALOUT=1] S2LIST="20,30;3,6" python3 loc351.py ORBIT.npz --k 1`.
