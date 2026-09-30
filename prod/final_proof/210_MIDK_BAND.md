# 210 — Items 9/11 on the mid-k band 120 ≤ k < k* ≈ 4·10⁵: the frozen-Stokes split

Inputs: 203 (Step 1 corrected, Lemma P, §6 routes (i)–(iii), Referee 203), 194, ledger v29–v44 (Thm 1, K_E, Dirichlet edge at R₂ for
|k| ≥ 120, stream partition, measured ‖E‖ ≈ 0.01–0.015 and σ₃ ≈ 1.007 at k = 120–200). Layout as in 203: core D = (1, R₂ = 100),
data ψ_f ∈ H¹₀(1, ρ_b = 34.7), S₁ = [37, 50]; exterior R_e = 1000, data r ≥ ρ_a = 28.9, S₂ = [20, 24]. ν = 2/65, Ω = 0.4365432,
U∞ = 1.2355, g = 8 (194) or 5.66 (N192 sup). Target: x·y ≤ 2.5 (2.0) for ρ_R = 0.2 (0.25).
Scripts: scripts/frozen210.py (1-D exact-per-mode frozen pieces), scripts/bound210.py (table), scripts/pod210.sh (POD k-grid).
All numbers are FLOAT (IND) unless stated otherwise.

## 0. Verdict
| item | status |
|---|---|
| Route (a) as posed in 203 §6 (i)/(iii): local energy / flux | **not pursued.** Superseded by the split below, which is local through the frozen resolvent |
| Route (b) alone (certified 2-D resolvent at every k plus a k-Lipschitz step) | **FAILS (cost).** About 6.7·10⁴ 2-D solves with a Stokes layer resolved (§3) |
| Route (c) in Neumann form (‖B R_S‖ < 1) | **FAILS as a bound.** q(120) = 0.84 < 1, but the remainder goes through the plateau N₀ ≈ 1.6 (§2) |
| **Route (c′): exact first-order split, Lemma 210** | **PROVED (analytic, one line).** Constants are 1-D and exact per mode: FLOAT here, arb-certifiable (Bessel) |
| x·y ≤ 2.5 on 120 ≤ k ≤ 30720 grid points | **g = 5.66: all pass** (max 1.57 at k = 120). **g = 8: pass for k ≥ ~140** (3.68 at k = 120, 1.48 at k = 150) |
| x·y ≤ 2.0 | g = 5.66: all pass. g = 8: pass for k ≥ ~145 |
| Between grid points, and 30720 < k < 4·10⁵ | **POD** (pod210.sh; log grid with ratio 1.01 and an explicit Lipschitz step, §4) |
| Items 9/11 | **REDUCED** (not closed). Remaining: certified g (decides k ∈ [120, 140]), G3, the m = 0 gauge (§5), arb version of the 1-D pieces, POD grid |

## 1. Lemma 210 (frozen-Stokes split in duality form)
Let R(k) = (iΩk + A_S + B)⁻¹, where A_S is the Dirichlet Stokes operator on D (self-adjoint, rotation-invariant) and
B u = (Ū·∇)u + (u·∇)Ū. Let R_S = (iΩk + A_S)⁻¹ and let C be the stream-cut ring residual (H⁻¹ output). Then E(k) = C R(k), and for
test w, with z_S := R_S* C* w, the resolvent identity z = z_S − R* B* z_S gives exactly
  ⟨E f, w⟩ = ⟨C R_S f, w⟩ − ⟨u, P B* z_S⟩,  u = R(k) f.
Then ‖B* z‖ ≤ U∞‖∇z‖ + g‖z‖ (B* z = −(Ū·∇)z + (∇Ū)ᵀz, div Ū = 0), and ‖u‖ ≤ t(k)‖f‖ (203 Step 1, the corrected root). So
  **‖E(k)‖ ≤ y_S(k) + t(k)·(U∞ N₁(k) + g N₀),**
where
- y_S = ‖C R_S‖ on core (or exterior) data;
- N₀ = ‖C R_S‖_{L²_σ→H⁻¹} = sup_w ‖z_S‖;
- N₁ = sup_w ‖∇z_S‖ = ‖C R_S‖ with data ∇^⊥φ, φ ∈ L², norm ‖φ‖. This is exact: for clamped z, ⟨z, ∇^⊥φ⟩ = ⟨ω_z, φ⟩ with no boundary term, and H¹₀ is dense in L².

Why it is local: the whole Ū-dependence sits in a remainder weighted by t(k) = O(1/k). The leading term y_S is the frozen Stokes
resolvent, which is rotation-invariant, so it is **exact per azimuthal mode m** (1-D). Its closed form is
ψ_m = a r^m + b r^{−m} + c I_m(κr) + d K_m(κr), with κ = √(iΩk/ν), and the Stokes layer is inside the Bessel functions.
The ring-to-data transfer is then exactly (i) the potential (harmonic) part and (ii) the wall-layer flux. Nothing is lost to global Poincaré constants
(the ×3900 of 203). No hypothesis on k beyond Step 1 (k ≥ 64).

## 2. Constants (frozen210.py, FD in log r, hx = 1e-3; convergence: hx = 4e-4 changes k = 120 values < 0.01 %, k = 7680 by 0.6 %; k = 30720 by 3 %, so the hx = 2.5e-4 value is used)
The dominant mode is m = 0 in the pipeline gauge (0Z: ψ = 0 on both walls, clamped). Values for m ≤ 6 are all smaller. For example, at k = 120:
y_S m1 4.98e-3, m2 1.38e-4; N₀ m1 1.22, m2 0.92; N₁ m1 0.34, m≥2 ≈ 0.24.
| k | 120 | 150 | 200 | 300 | 480 | 960 | 1920 | 7680 | 30720 |
|---|---|---|---|---|---|---|---|---|---|
| y_S core (0Z) | 0.0479 | 0.0453 | 0.0422 | 0.0381 | 0.0339 | 0.0285 | 0.0239 | 0.0168 | 0.0120 |
| y_S core (0F, free flux) | 0.253 | 0.239 | 0.223 | 0.201 | 0.179 | 0.151 | 0.127 | 0.089 | 0.062 |
| N₁ core | 1.954 | 2.062 | 2.209 | 2.434 | 2.720 | 3.194 | 3.730 | 4.948 | 6.06 |
| N₁ ext | 7.54 | 7.96 | 8.54 | 9.41 | 10.52 | 12.36 | 14.43 | 19.15 | 23.5 |
| t(k), g = 8 | 8.00e-2 | 4.97e-2 | 2.96e-2 | 1.58e-2 | 8.24e-3 | 3.45e-3 | 1.54e-3 | 3.38e-4 | 7.93e-5 |
- N₀ does not depend on k: core 1.6184, ext 3.3329. This is the plateau, u ≈ g/iΩk. Adding the m = 0 flux direction to the data does not change it.
- x_S (exterior, frozen) ≤ 3e-11 for every k and every gauge. Between S₂ and the data there is no wall, so frozen vortical transfer is
  e^{−√(Ωk/ν)·4.9} and the m = 0 flux deficit sits at the far wall. **The whole of x is the Ū remainder.**
- Rates: y_S ∝ k^{−1/4} exactly (0.0479 → 0.0285, ×8 in k: exponent −0.250). This is the Stokes-layer flux deficit that 203 §2 predicted, now
  with its constant: **y_S ≈ 0.159 k^{−1/4} (0Z), 0.84 k^{−1/4} (0F)**. N₁ grows ≈ k^{0.2} (the wall layer of the adjoint); t ~ k⁻¹.

**Table (bound210.py): ‖E‖ bounds and x·y**
| k | 120 | 150 | 200 | 300 | 480 | 960 | 1920 | 7680 | 30720 |
|---|---|---|---|---|---|---|---|---|---|
| y ≤, g = 8 | 1.277 | 0.815 | 0.506 | 0.290 | 0.168 | 0.087 | 0.051 | 0.023 | 0.014 |
| x ≤, g = 8 | 2.880 | 1.814 | 1.102 | 0.604 | 0.327 | 0.145 | 0.069 | 0.017 | 0.004 |
| **x·y, g = 8** | **3.68** | 1.48 | 0.56 | 0.17 | 0.055 | 0.013 | 3.5e-3 | 4e-4 | 1e-4 |
| y ≤, g = 5.66 | 0.828 | 0.566 | 0.371 | 0.223 | 0.135 | 0.073 | 0.045 | 0.022 | 0.013 |
| x ≤, g = 5.66 | 1.900 | 1.278 | 0.814 | 0.464 | 0.257 | 0.117 | 0.056 | 0.014 | 0.004 |
| **x·y, g = 5.66** | **1.57** | 0.72 | 0.30 | 0.10 | 0.035 | 8.6e-3 | 2.5e-3 | 3e-4 | 1e-4 |
Against 203: y(120) 54 → 1.28 (×42), y(960) 10.5 → 0.087 (×120), y(7680) 4.28 → 0.023 (×190). The ext t(k) uses the core U∞ and g
(L_w has sup|Ū| ≤ U∞ and the same near-wall g, since the wall is kept). This is IND.
**Remainder dominance:** g·N₀·t is 84 % of y at k = 120. The binding input is therefore **g** (certified sup|∇Ū| over D and time),
not the frozen part.

## 3. Routes (b) and (c)-Neumann: why rejected
- **(b) alone.** 2-D certified resolvent with k-Lipschitz ‖∂_k E‖ ≤ Ω‖C R‖‖R‖, where C R on general data is the plateau
  (C_χΛ_S ≈ 46 in 203 constants): step Δk ≈ 0.2·√(k/120). That is ≈ 6.7·10⁴ solves to k* (each needs the Stokes layer, hx ≲ δ/5), so infeasible.
  In Lemma 210 the same Lipschitz idea is applied to **1-D** quantities (§4), where it costs nothing.
- **(c) Neumann.** ‖B R_S‖ ≤ q = U∞/√(2νΩk) + g/Ωk (self-adjoint A_S: ‖∇R_S‖ = sup √μ/|iΩk + νμ| = 1/√(2νΩk)). q(120) = 0.688 + 0.153
  = 0.84 (g = 8). Invertible, but the series remainder is bounded by (C R_S on general data) × ‖B u‖, that is N₀·(U∞‖∇u‖ + g‖u‖) ≈
  1.62·3.2 = 5.2 at k = 120. Lemma 210 instead places ‖u‖ (small, t = 0.08) against z_S. This is the same resolvent identity,
  paired on the correct side.
- **(c) with the Bessel resolvent** is Lemma 210's y_S, N₀, N₁. The closed form (§1) is how to certify them (arb Bessel I_m, K_m of
  complex argument; the per-mode data→ring map is a rank-structured Green's operator; take the sup by a Gram eigenvalue with an interval enclosure).

## 4. Covering the whole band (POD)
k is an integer, but the bound must hold at every k in [120, k*]. The 1-D pieces are Lipschitz with explicit constants
(frozen resolvent identity, ‖R_S‖ = 1/Ωk, ‖∇R_S‖ = 1/√(2νΩk)):
  |Δy_S| ≤ N₀·|Δk|/k,  |ΔN₁| ≤ N₀·Ω|Δk|/√(2νΩk),  N₀ constant; t(k) monotone decreasing (Step-1 root).
On a log grid with ratio 1.01, the added slack is ≤ 0.016 on y and ≤ 0.47·(120/k)^{1/2} on N₁ (≤ 0.047 on y after the t·U∞ weight at k = 120).
This fits inside the g = 5.66 margin (1.57 vs 2.0/2.5) and inside the g = 8 margin for k ≥ 160. Number of k-points: 838; jobs: 2514.
**POD command:**
```
cd /root/cyl/prod/final_proof/scripts && OMP_NUM_THREADS=1 bash pod210.sh 100
```
k < 3·10⁴ runs 100-way (hx = 1e-3, ~10 s/job). k ≥ 3·10⁴ runs 4-way (hx = δ/6 down to 6.3e-5; ~6–12 GB/job). Output goes to pod210_out/{yS,N1c,N1e}_k.txt,
with modes 0Z, 1, 2, 3, 6, 12. Then paste the columns into bound210.py. Estimated wall time is 2–6 h. Beyond k*, 203 applies (uniform and monotone).

## 5. Open (what stands between this and CLOSED)
1. **Certified g = sup_{τ,x}|∇Ū|** (and U∞). g ≤ 5.66 closes the whole band at 2.0. g = 8 leaves 120 ≤ k ≲ 140 (x·y 3.7 → 1.5).
   Cheap fallback if g stays at 8: a second-order split, z = z_S − R_S* B* z_S + R* B* R_S* B* z_S. This replaces g N₀ t by g N₀' t² terms.
   Not done.
2. **G3** (time-dependent coefficients): as in 203. B then couples k ± j. Lemma 210 needs t(k) for the full space-time operator; the
   frozen R_S is k-diagonal, so the split is unchanged.
3. **m = 0 gauge (SERIOUS, decision).** The pipeline (ke_resolvent ops/thom) clamps ψ = 0 at **both** walls. At m = 0 this imposes zero net
   flux, which is a hidden ∇θ circulation multiplier and not the physical NS problem. The physical (free-flux, ψ(1) = 0) y_S is ×5.3 larger
   (0.253 at k = 120). x is unaffected (x_S ≈ 0 in both gauges), and the free-flux x·y still passes at g = 5.66 (y ≈ 1.03 → x·y ≈ 1.96) and
   for k ≥ 150 at g = 8 (1.83). N₀ and N₁ were computed in 0Z; their 0F values are not computed. **Must reconcile with 105/154 (Referee 203 note (i)).**
4. **Measured vs frozen.** The frozen m = 0 alone gives y_S(120) = 0.048 in the pipeline gauge, above the measured 2-D ‖E‖ ≈ 0.014. It is not an FD artefact
   (hx = 1e-2 gives 0.047). So either Ū lowers it, or the 193 measurement's norm or layout differs. The bound is consistent (≥ measured).
   The ×3.4 is unexplained.
5. Certification: arb Bessel version of frozen210 (y_S, N₀, N₁ per mode, m-tail sup: checked only up to m ≤ 6, monotone there).

## Referee 208/209/210 — on 210 (hostile pass, 2026-09-30)
Reruns: frozen210.py 1e-3 0Z,0F 120 (reproduces 4.7926e-2 / 2.5285e-1); bound210 table reproduced; recomputed with certified constants
and the G3 bound (scratchpad/ref210.py, ref210b.py, which import g3_209.bound).
| item | check | verdict |
|---|---|---|
| Lemma 210 identity | R = R_S − R_S B R ⇒ ⟨CRf, w⟩ = ⟨CR_S f, w⟩ − ⟨u, B* z_S⟩, z_S = R_S*C*w. Sign and side correct; B*z = −(U·∇)z + (∇U)ᵀz correct (div U = 0, z clamped); the N₁ duality is exact | **PROVED** (frozen U) |
| which g | the term ⟨u, (∇U)ᵀz_S⟩ pairs two **different** fields ⇒ no symmetric-part reduction: needs **g_f = sup_{τ,x}\|∇U\|_op of the full time-dependent orbit** (not the mean Ū, not g_sym, not g_S unless z_S is localised). U∞ likewise full-orbit. g = 8 and 5.66 (db_orbit has only k = 0, 1 harmonics) are **not bounds**. Certified (pol_k16): g_f = 8.2634, U∞ = 1.3895 | doc's g inputs **INVALID** |
| t(k) | under G3 the per-k frozen root is not the right object; use ‖u‖ ≤ T/K from 209 Step 1_w (block \|k\| ≥ K; uses g_sym in the Re part): 0.0835 at K = 120 (frozen root with g_f: 0.0993) | replace |
| x·y recomputed, 0Z, g_f, U∞ = 1.3895, t = T/K | K = 120: **4.41**; 130: 3.18; 140: 2.39; 150: 1.85; 160: 1.47; 200: 0.71 ⇒ ≤ 2.5 from K ≈ 138, ≤ 2.0 from K ≈ 147 | band bottom **OPEN** |
| same, 0F (y_S × 5.3; N₀, N₁ still 0Z values) | 120: 5.07; 140: 2.85; 150: 2.25; 160: 1.82; 170: 1.51 ⇒ ≤ 2.5 from ≈ 146, ≤ 2.0 from ≈ 156 | **OPEN on [120, ~156]** |
| G3 compatibility (§5 item 2 "split unchanged") | **Not unchanged.** In block form ‖∇z_S‖ ≤ sup_{k≥K}N₁(k)‖w‖ and N₁ ~ k^{0.2} is unbounded on the tail. Needs a weighted pairing, e.g. ⟨\|D\|^{1/4}u, \|D\|^{−1/4}B*z_S⟩ with ‖\|D\|^{1/4}u‖ ≤ K^{−3/4}T and sup_k k^{−1/4}N₁(k) (finite by the observed rate). (IBP of the transport term instead costs U∞‖∇u‖N₀ ≈ 5.4 at K = 120: worse) | **gap**, fixable |
| m = 0 gauge | physical problem and the parametrix basis (72 P3 / BASIS_SPEC, ψ₀(R₂) free, single-valued pressure) are **0F**. 0Z is admissible only if Ê is defined as the zero-flux inverse **and** the multiplier residual c∇θ is booked in the defect; nothing books it. ⇒ use 0F; N₀, N₁ in 0F must be computed | **0F is right**; 0F N₀/N₁ OPEN |
| ×3.4 (0.048 vs 0.014) | frozen y_S is an exact sup in 0Z; measured value is for the Ū-included operator in (possibly) another data norm. Not a contradiction (bound ≥ measured) but unexplained; not resolved here | **OPEN (IND)** |
| pod210.sh | **BUG:** `bash -c '…' tag k hx ENV…` sets $0 = tag, $1 = k, $2 = hx, $3… = env; `shift 3` drops the first env word. Tested: N1e job gets env [R=1000 RCP=20 RC=24] **without DATA=allHm1**; yS/N1c jobs get **no DATA** (both run DATA=core ⇒ N1c = yS). Fix: `shift 2`. Also header says arg 120, doc says 100 (harmless); k-grid should include 0F in the mode list | **must fix before POD** |
**Remedies worth trying (not done):** (a) localise g: split ‖(∇U)ᵀz_S‖ ≤ Σ_elements Gfull_e‖z_S‖_e (gs_sup elements; wall element only [1, 1.145]); z_S = R_S*C*w from the ring should be exponentially small at the wall for k ≥ 120 in 0F/0Z except harmonic parts — likely collapses the g·N₀·t term (84 % of y); cheap 1-D. (b) second-order split as in §5.1.
Final: Lemma 210 **PROVED** (frozen); items 9/11 **REDUCED**, band bottom [120, ~156] **OPEN** under certified g_f; needs 0F N₀/N₁, block (G3) weighting of N₁, production-orbit g, arb Bessel pieces, fixed POD script.

## Erratum (v53, per doc 217)
The "measured" E(120) ≈ 0.014 quoted here is loop2's pair-space value with weight θ = 0.3 (0.014 = θ·y), measured in the zero-flux (0Z) gauge. The unweighted coupling in the correct free-flux (0F) gauge is y ≈ 0.254 (frozen y_S = 0.2529, arb). Every "×3900 over measured" ratio therefore reads **≈ ×215** (0F; ×1130 in 0Z). The x·y bounds themselves are unaffected (θ cancels in x·y).
