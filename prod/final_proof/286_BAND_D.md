# 286 — Band D on [120, 136]: the g-weight leaves the remainder (Lemma 286.1); bound275 scale-factor bug fixed; mechanical R0 = 300 rerun

**v68 (316): m = 0 constants here are 0F (Dirichlet edge, OUT=D). Under the production DTN/free edge (OUT=N) they rise by ≤ 2.9 % (mid211 FD, k 120…1e5, core and ext). Band D gate rerun with all m = 0 inputs ×1.03: x·y(120) = 1.4049 ≤ 2.0 (margin ×1.22). Arb recompute with an N-edge kernel is still owed; see 316.**

Inputs: 275 (bound275, k259/lift275 data in scratchpad/d275), 211 (Lemma 211), 209 (setting: u|∂D = 0, div u = 0; Step 1_w), 210 (z_S clamped).
Scripts (`scripts/a286/`): `bound286.py` (bound275 + PAIR switch + bug fix + ORB constants file), `rerun286.sh` (weight-file driver),
`orb_modelD.json` (model-D constants, smoke test). One-line patch to `scripts/arb238q.py`: `WS=file` reads env GSJ/USJ (WS=D/pol unchanged).

## 0. Verdict
| item | status |
|---|---|
| bound275 scale-factor bug (Referee 275 R4) | **FIXED.** The loop started at s = 1 and only went upward, so it printed 1.000 whenever x·y > target. bound286 bisects on s ∈ [0, 64]; x·y(s) is increasing because y and x are affine in s with positive slopes. Old pairing at K = 120: **s = 0.7508 (2.0) / 0.8496 (2.5)**. This matches 275's ×0.751/×0.850, so those numbers were right and only the printout was wrong |
| Lemma 286.1 (trilinear antisymmetry pairing) | **PROVED** (§1, three lines). The bracket N_U^ + N_g^ of Lemma 211 becomes **2·N_U^**. g no longer enters the remainder at all; it remains only in T/K (g_f, g_sym) and in U ≤ ∫g in the wall layer |
| Band D on [120, 160], 2.0 and 2.5 | x·y(120) = **1.3243** (was 3.3675). Decreasing on the integer grid 120…160 (0.8170 at 136, 0.4702 at 160). Margin **×1.265 (2.0) / ×1.433 (2.5)**. **[120, 136] passes. D is now REDUCED, the same status as B**, with the open inputs of §4 |
| Band B (byproduct) | x·y(120) = **1.0452** (was 1.5437); margin ×1.452 / ×1.645 |
| Levers named in the task | **Not needed, and two of them are weak** (§2). (a) Per-element u-side split: Poincaré from the wall gives ‖u‖_{(1,1+ℓ)} ≤ (2ℓ/π)√(1+ℓ)·Y/√K, with Y/√K = 2.008 at K = 120 against ‖u‖ ≤ T/K = 0.0886. This only helps for ℓ < 0.03, where c_g carries about 6 %, so the gain is ≲ 3 %. (b) C² cut reshaping: ∫φ² ≥ 1 versus 10/7 for smootherstep, so at most −17 % on the constant part of N_g, at the cost of N₁, y_S and every E-term. Not pursued |
| Why D failed before | gs_D is an 8-zone **max** profile: g = 2.551 is flat on [1.5, 37]. That gives 70 % of c_g(∞) = 29.68, against 9.81 for the per-cell pol profile. Under 286.1 this no longer matters |

## 1. Lemma 286.1
Setting of 209/210: u ∈ Q-range, u|∂D = 0, div u = 0 (209 l. 35); z_S clamped (210); U(τ, ·) smooth. Lemma 211 bounds
B*z = −(U·∇)z + (∇U)ᵀz pointwise with g ≥ |∇U|_op. Instead, use, per τ,
  ⟨u, (∇U)ᵀz⟩ = ∫ u_j ∂_jU_i z_i = ∫ u·∇(U·z) − ∫ u_j U_i ∂_j z_i = −∫ u_j U_i ∂_j z_i,
since ∫ u·∇φ = −∫(div u)φ + ∫_∂D (u·n)φ = 0 for φ = U·z ∈ H¹. This is b(u, U, z) = −b(u, z, U). Hence, pointwise,
|u·B*z| ≤ |u||U|(|∇z|_F + |∇zᵀ|_F) = 2U(r)|u||∇z|_F, and by Parseval per (k, m), exactly as in 211:
  **|⟨u, B*z_S⟩| ≤ 2‖u‖‖U|∇z_S|‖ ≤ 2(T/K)·sup_{k≥K, m} N_U(k, m)·‖w‖.**
N_U is the same quantity as 211/275: the m = 0 k259 cover and the m ≥ 1 lift275 cells (bound275 `pieces` already takes the max over m).
- This works for every mode, so no mode split is needed.
- Splitting off only some modes would lose, by Cauchy–Schwarz on √(A² + B²).
- Uses: div u = 0 and u = 0 on ∂D (209). It does **not** use div U, the far-field g, or any (H-mono)/Lemma 239.3.
- Further lever (not needed): 2|∇z|_F → 2|E(z)|_F (only the symmetric part pairs with U⊗u after symmetrising). In the m = 0 Stokes layer this is ×1/√2. It needs a new arb kernel.

## 2. Numbers (bound286; ARB=1 CERT=1; inputs exactly 275's: k259 N_U covers, lift275/d245 m ≥ 1 cells, N₀/N₁ arb244/k275, y_S 258)
| K | 120 | 125 | 128 | 129 | 130 | 135 | 136 | 137 | 140 | 150 | 160 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D bracket core / ext | 8.523 / 13.963 | | | | 8.519 / 13.921 | | 8.517 / 13.906 | | | | 8.509 / 13.824 |
| **D x·y (286.1)** | **1.3243** | 1.1237 | 1.0255 | 0.9956 | 0.9656 | 0.8391 | **0.8170** | 0.7958 | 0.7363 | 0.5804 | 0.4702 |
| D x·y (PAIR=old, = 275) | 3.3675 | 2.8367 | 2.5762 | 2.4971 | 2.4204 | 2.0886 | 2.0304 | 1.9747 | 1.8202 | 1.4163 | 1.1331 |
| B x·y (286.1) | 1.0452 | | | | | | | | 0.5965 | | 0.3876 |

- D at K = 120: y = 1.0527 (was 1.7446), x = 1.2580 (was 1.9303). The dense scan over K = 120, 121, …, 160 is monotone.
- Between integers the argument is 275 §3 (as corrected by R5): every hat that enters x·y is nonincreasing in K, and T/K is decreasing.
- N_U bracket accounting: the core m ≥ 1 N_U (≤ 3.27) and the ext m ≥ 1 N_U (5.71) stay below m = 0 (4.26 / 6.98), so 2N_U^ = 2N_U(m = 0).
- Check of lever (a): ∫₁^{1.03} g²/s ≈ 73.6·0.03 = 2.2 out of c_g = 29.7 (D) / 9.8 (pol). A Poincaré strip of width ℓ costs (A/τ) ≈ 14.4ℓ per unit of its share, so it cannot pay.

## 3. R0 = 300 rerun: exactly which per-cell inputs, and the script
Under 286.1 the weight-dependent inputs are only:
1. **Per-cell |U| sups `Uinf_G` on [1, r₁)** (core r₁ = 37, ext 20) and their **max on S** (U_S: core [37, 50], ext [20, 24]). This is the USJ file (usup209 on the orbit).
2. **Per-cell `Gfull` on the wall layer [1, 1 + 80/x]**. It is used only through U ≤ ∫₁^r g (the N_U wall pieces, the k259 Bcover and the lift275 wall lifting). This is the GSJ file (gs_sup). The Gfull values beyond the wall layer **no longer matter**.
3. **Orbit scalars**:
   - U∞ (max Uinf_G) and g_f (max Gfull): these enter T/K and the E-terms;
   - g_sym, Λ₁, Λ₁′ (209 Step 1_w): pol_k16 values so far, never re-derived for R200;
   - Ω_lo (154 I_Ω). If Ω_lo changes, N₀, N₁ and the 258 y_S grids must also be rerun. The driver flags this.
4. **Far field r > 100** (ext only): FARG and FARU. These are still stand-ins (0.089 / 1.43).

Not needed any more: (H-mono), the arb244/k275 N_g runs, and gs values on [1 + 80/x, r₁].

Driver: `scripts/a286/rerun286.sh GSJ USJ ORB OUTDIR`. ORB is a JSON with keys {Uinf, gf, gsym, L1, L1p, OM, FARG, FARU}. It runs:
- k259 for core and ext (about 1 min each);
- lift275 with WS=file for core and ext (5 and 2.5 min);
- bound286 D on K = 120…160.

Pass criterion: x·y(120) ≤ 2.0.

**Smoke test** (model-D files): it reproduces k259 4.2613 / 6.9817 and the ext cells byte-identically, and gives x·y(120) = **1.3243** in 7.6 min wall time.
- Core m ≥ 1 cells now come from arb238q: N_U 2.73 at [120, 125], against 245's 3.09. This is not binding.

```
cd /root/cyl/prod/final_proof/scripts; SP=/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad; O=$SP/d275
env DDIR=1 DN0_CORE=4.23613 DN0_EXT=4.95468 DNU_CORE=$O/k259_core_D.txt DNU_EXT=$O/k259_ext_D.txt ARB=1 CERT=1 python3 a286/bound286.py D $(seq 120 160)
  (PAIR=old + DNG_CORE=12.0674 DNG_EXT=14.5663 reproduces 275: 3.3675, s = 0.7508/0.8496)
ARB=1 CERT=1 python3 a286/bound286.py B 120 140 160
a286/rerun286.sh <gs_sup_R300.json> <usup_R300.json> <orb_R300.json> $SP/d286_R300
```

## 4. Honest status
- **Lemma 286.1: PROVED.** It is the standard identity. Its hypotheses are exactly those of 209 (u|∂D = 0, div u = 0). If any downstream use of Lemma 211 relies on a non-solenoidal or non-clamped u (e.g. a cut-off u), it must be rechecked there. 216 l. 41's non-solenoidal **data** does not matter, because the identity uses div **u**.
- **Band D on [120, 160]: REDUCED** (was OPEN on [120, 136]). Margin ×1.265 at 2.0. **Band B: REDUCED**, margin ×1.452.
- Open inputs (both models, unchanged from 275 §4 except that N_g's are gone):
  - the stand-in far weights;
  - the model-D files instead of the R0 = 300 per-cell data (§3; a POD/orbit run);
  - g_sym/Λ₁/Λ₁′ taken from pol_k16;
  - x_S (float);
  - the T/K float bisection and the band arithmetic (float on arb inputs);
  - the json cell sups taken as given;
  - H1–H4 of 239 for the k259 cover.
- Numbers claimed as arb: N_U covers (k259) and m ≥ 1 cells (lift275); these are unchanged inputs. The x·y values are float combinations of them, with the same status as 275.

## Referee (v62)
**ACCEPTED_WITH_NOTES.**
- **Pairing.** With B*z = −(U·∇)z + (∇U)ᵀz, the term rewritten is the (∇U)ᵀ one: ⟨u, (∇U)ᵀz⟩ = ∫ u_j ∂_jU_i z_i = ⟨(u·∇)U, z⟩. That is the correct term. It is the only one that carries g.
- **Boundary terms.** ∫u·∇(U·z) = −∫(div u)(U·z) + ∮(u·n)(U·z) = 0. This needs only div u = 0 and u·n = 0 on the cylinder. At infinity, U·z ∈ H¹ since U is bounded and z_S decays, and the identity holds by density. Neither z nor U needs a boundary condition, so the 0F wall flux of z_S is harmless. The result is b(u, U, z) = −b(u, z, U), with the sign checked.
- **N_g disappears:** confirmed. Both terms are then bounded by |U||u||∇z|_F, which gives 2‖u‖‖U|∇z|‖.
- **"Pointwise" is loose.** The bound is on the transformed integrand, not on u·B*z itself. Reword, but the conclusion is unaffected.
- **Caveats.**
  - (i) The B* form of 211 already used div U = 0 (adjoint of U·∇). That holds for the Galerkin orbit (209 l.33). 286's "does not use div U" refers only to the new step.
  - (ii) The QB*Q step needs Q to be a τ/θ-Fourier projector, so that it preserves div u = 0 and u|∂D = 0. That is true under 209/211.
  - (iii) 2N_U < N_U + N_g only because N_U < N_g numerically. It is not a free win in general, but it holds here (4.26 vs 8.5 core).
- **Rerun.** bound286 ARB=1 CERT=1 on D at K = 120/136/160 gives 1.3243 / 0.8170 / 0.4702 and s = 1.2649 / 1.4332, exactly as stated.
- **Status.** Band D is REDUCED, with the inputs listed in §4. Bisection fix accepted.
