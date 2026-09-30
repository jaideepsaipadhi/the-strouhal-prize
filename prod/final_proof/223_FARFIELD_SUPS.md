# 223 — Exterior far-field base-flow sups (U∞, g, Λ₁, Λ₁′ on r ≥ 100) for the 203/209/214 exterior chain

Inputs: 209 §2 and its Referee (exterior constants REDUCED: sup over [100, R_e] needs the far-wake mean flow), 214 l.113, 215 (Oseenlet
cert), 193/201 (orbit sup r^{1/2}|ū − e₁| = 2.2485 at r ≈ 4.8), 195 §3 (Theorem A, conditional on A-i…A-vi), 205 §4 (a₀^W row, adoption
OPEN) and the 205 flag on the slow street decay, usup209_pol_k16_1_100.json.
ν = 2/65, a = 1/(2ν) = 16.25. R_e = 1000 in 203 (→ ∞; the exterior is whole-plane). D = 1.3635 (group-A value). **The R = 200 orbit has
C_d = 1.4557**, so every D-linear number is given for both values.
New script: `scripts/cert_oseen_grad223.py RMIN D`. It uses python-flint arb with the 215 reduction and the DLMF 10.40(ii) enclosures,
runs an interval B&B on (v, y) and bounds the tail y ≥ 30 analytically. Runtime ≤ 5 s. The script asserts that every enclosure is finite:
a first draft silently produced NaN boxes at sqrt(0), and that bug is fixed.

## 0. Verdict
| item | range | status | value |
|---|---|---|---|
| Oseenlet sup \|u_D\| (215) | r ≥ 1 | **CLOSED** (215) | ≤ 1.608232·D·r^{−1/2}: 0.2193 (r ≥ 100), 0.1551 (r ≥ 200) at D = 1.3635 |
| Oseenlet mean-flow model sup\|e₁ − u_D\| | r ≥ 100 / r ≥ 200 | **CLOSED (new)** | ≤ 1.004340 / 1.002170 (D = 1.3635); 1.004634 / 1.002317 (D = 1.4557) |
| Oseenlet gradient sup r\|∇u_D\|_F/D | r ≥ 100 (and ≥ 200) | **CLOSED (new)** | ≤ **3.96662** (limit (a/π)√(π/2)e^{−1/2} = 3.9320) ⇒ \|∇u_D\|_F ≤ 0.05408 (r ≥ 100), 0.02704 (r ≥ 200) at D = 1.3635 |
| U∞, g_f, g_sym, Λ₀, Λ₁, Λ₁′ on [100, 200] | orbit | **POD** (R = 200 orbit; commands in §3) | pol_k16 at r ≈ 99 (IND trend): Λ₁ 0.153, Λ₁′ 0.104 |
| k = 0 on r ≥ 200: Ū = e₁ − u_D + w_A | Theorem A | **REDUCED**: Oseenlet part CLOSED; sup\|w_A\| needs the a₀^W row (205 §4, adoption OPEN) plus the Theorem-A radius (conditional A-i…A-vi) | \|w_A\| ≤ ρ_A/√(1+r) once the row exists |
| ∇w_A on r ≥ 200 | Theorem A | **OPEN**: X₀ has no velocity-gradient row. Ŵ²\|∇ω₀\| is capped and was dropped in the 2370 X₀ | — |
| k ≠ 0 harmonics on r ≥ 200 (enter Λ₀, Λ₁, Λ₁′, the τ-sup in U∞ and g) | none | **OPEN**: no certified k ≠ 0 exterior description exists. This is the same gap as 205's "‖g‖_e grows; sup at x ~ 1/κ" flag | linear-Oseen model rate κ_k ≈ ν(Ωk)² = 5.9e-3·k² (IND) |
| Exterior constants of 209 §2 as a whole | | **REDUCED** (unchanged label; now reduced to exactly the list in §3) | |

## 1. Oseenlet mean-flow model: certified sups
Model: Ū = e₁ − u_D, where u_D = D[e₁g − ∇ln r/2π − ν∇g] and g = (a/π)e^{ax}K₀(ar). The sign follows from the wake deficit
(Ū_x < 1 on the axis) and matches the orientation used in 193 and 201. Use sup\|e₁ + u_D\| if the other sign is ever needed.
Reduction: as in 215, z = ar, v = z^{−1/2}, y = z(1 − c), E = e^{−y}, k_n = e^zK_n(z) = √(π/2)·v·p_n, s = vσ, σ = √(y(2 − yv²)).

**Gradient, closed form.** Let φ = e^X K₀(ρ) with X = ax and ρ = z. Use K₀′ = −K₁ and K₁′ = −K₀ − K₁/ρ:
| second derivative | closed form |
|---|---|
| ∂_Xφ | E(k₀ − ck₁) |
| ∂_Yφ | −Esk₁ |
| ∂_XXφ | E[(1 + c²)k₀ − 2ck₁ − (s² − c²)k₁/ρ] |
| ∂_XYφ | Es[ck₀ − k₁ + 2ck₁/ρ] |
| ∂_YYφ | E[s²k₀ + (s² − c²)k₁/ρ] |
Check: Δφ = 2∂_Xφ holds, which is the Oseen equation for g since aν = ½.

The four entries (the cancellations ∂_Xφ − ½∂_XXφ = E[½s²k₀ + ½(s² − c²)k₁/ρ] and k₀ − k₁ = O(z^{−3/2}) are done by hand, so no
entry is singular at v = 0):
  ∂ₓu_x = (a²/π)[∂_Xφ − ½∂_XXφ] + (a²/2π)(c² − s²)/z² = −∂_yu_y,
  ∂_yu_x = (a²/π)[∂_Yφ − ½∂_XYφ] + (a²/π)cs/z²,   ∂ₓu_y = −(a²/2π)∂_XYφ + (a²/π)cs/z²,
with r|∇u_D|/D = (a/π)|zN|. The regular form of zN is in the script header.

| RMIN | D | sup r\|∇u\|_F/D ≤ | point lower | sup\|∇u_D\|_F ≤ | sup\|e₁ − u_D\| ≤ (lower) | sup\|e₁ + u_D\| ≤ |
|---|---|---|---|---|---|---|
| 100 | 1.3635 | 3.96662 | 3.93375 | 5.408e-2 | 1.004340 (1.002108) | 1.217123 |
| 100 | 1.4557 | 3.96662 | 3.93375 | 5.774e-2 | 1.004634 (1.002251) | 1.231805 |
| 200 | 1.3635 | 3.96657 | 3.93289 | 2.704e-2 | 1.002170 (1.001058) | 1.153973 |
| 200 | 1.4557 | 3.96657 | 3.93289 | 2.887e-2 | 1.002317 (1.001130) | 1.164384 |
Notes:
- The gradient B&B stops at its 2·10⁵-box cap, so the bound is 0.8 % above the true sup. It is valid regardless.
- The analytic tail y ≥ 30 is ≤ 5e-3.
- The Frobenius norm is taken, which bounds both g_f and g_sym.
- The r|∇u| sup is attained as r → ∞ at y = ½, i.e. on the Gaussian flank of the wake (∂_yu_x dominates). So the dimensional sup over r ≥ R
  is ≈ 3.93·D/R, attained at r = R.
Status: **CLOSED** (the same caveat as 215: the DLMF 10.40(ii) remainder property is cited from Olver Ch. 7 §13).

**Sanity check (IND).** On pol_k16 near r = 99 the τ-total grid sup is \|U\| = 1.049 (usup209 json, Uinf_grid). The mean-model sup is
1.0043 and the orbit's k ≠ 0 part is Λ₀ = 0.151, so the numbers are consistent: the excess over the model is the street, not the mean.

## 2. What the r ≥ 200 bound actually is
Write U = Ū + U′, with U′ = Σ_{j≠0} U_je^{ijτ}, and Ū = e₁ − u_D + w_A. For r ≥ 200 (χ_w ≡ 1, so U_w = U):
| constant | bound on r ≥ 200 | CLOSED part | missing |
|---|---|---|---|
| U∞ | 1.002170 + sup\|w_A\| + Λ₀^{ext} | 1.002170 (1.002317 at D = 1.4557) | sup\|w_A\| ≤ ρ_A/√201 (a₀^W row + ρ_A); Λ₀^{ext} (k ≠ 0) |
| g_f, g_sym | 0.02704 + sup\|∇w_A\| + Λ₀′^{ext} | 0.02704 (0.02887) | ∇w_A (no row); k ≠ 0 |
| Λ₁ = Σ\|j\|sup\|U_j\| | Λ₁^{ext} | — | k ≠ 0 entirely |
| Λ₁′ | Λ₁′^{ext} | — | k ≠ 0 entirely |
Two structural points (honest):
- **The mean part is harmless.** Even with generous remainders, its contribution to U∞ is ≈ 1.00 and to g is ≈ 0.03. These are far
  below the core values (U∞ 1.39, g_f 8.26) that already drive the 209 numbers, so the exterior sups will be set by the orbit on
  [100, 200] and by the street beyond.
- **The street beyond R₀ has no certificate.** 205 records ‖g‖_e increasing to r = 100 and a sup at x ~ 1/κ. A linear time-periodic Oseen
  model (symbol iΩk + iξ₁ + ν|ξ|², on-axis root ξ₁ ≈ −Ωk, spatial decay rate κ_k ≈ ν(Ωk)² = 5.86e-3 k² at Ω = 0.4365) gives
  sup_{r≥200}\|U_k\| ≈ \|U_k\|(200). That would make Λ₁^{ext} ≈ Λ₁(200) (monotone in x beyond R₀, IND model only), which extrapolates
  from pol_k16 (Λ₁: 0.61 at r = 40, 0.27 at 80, 0.20 at 90, 0.15 at 99, roughly r^{−1.2}) to ~0.1. This is **not a bound**: it needs a
  k ≠ 0 exterior inverse (the "k ≠ 0 exterior extension" of 205), i.e. a group-B-type certificate for r ≥ R₀.
  **Design alternative, not adopted:** put the k ≠ 0 part of B_w on r ≥ R₀ into the residual instead of L_w. That removes Λ₁^{ext} and
  Λ₁′^{ext} from the Lemma-W constants, but the residual term (1 − χ_{R₀})B′u is again bounded by sup_{r≥R₀}\|U′\|, \|∇U′\|. So it only
  moves the same missing numbers.

## 3. What the R = 200 orbit must supply (POD)
All rows are sups over τ ∈ [0, 2π) and over the cells of r ∈ [100, 200], plus the trace cells at r = 200 (they anchor §2).
| # | quantity | script / command | feeds |
|---|---|---|---|
| 1 | U∞ = sup\|U\| (grid bound), Λ₀, Λ₁, Λ₁′, G_ω on [100, 200] | `cd scripts; GAL_R=200 OMP_NUM_THREADS=1 ORBIT=<R200.npz> python3 usup209.py 100 200` (writes usup209_<orbit>_100_200.json; single-threaded, ~1–2 min per 100 radial units at N_θ = 512) | Lemma W, Steps 1/3 (exterior) |
| 2 | g_f, g_sym on [100, 200] | `GAL_R=200 GS_RMIN=100 GS_PROCS=64 python3 gs_sup.py <R200.npz>` | Step 1 (g_sym Re part, g_f Im part) |
| 3 | the same on [1, 200] (the core constants also change with the new orbit) | `GAL_R=200 ORBIT=<R200.npz> python3 usup209.py 1 200`; `GAL_R=200 GS_PROCS=64 python3 gs_sup.py <R200.npz>` | 209 §2 rerun |
| 4 | sup\|Ū − e₁\| on [ρ_a, ρ_b] = [28.9, 34.7] (the 209 item) | row 3 gives sup_τ\|U − e₁\| ≥ \|Ū − e₁\| (convexity). Conservative: \|Ū − e₁\| ≤ Uinf_G(cell) + 1. No new script is needed if this is accepted | ∇χ_w ⊗ (Ū − e₁) |
| 5 | C_d of the certified orbit (D for §1) | from the orbit meta or the Newton log (1.4557) | Oseenlet amplitude |
Preconditions to check on the pod before trusting rows 1–3:
- (a) The patched gal_core (gal_R200_patch_v2) must be the one on sys.path. It honours GAL_R in make_basis.
- (b) usup209's "base ≤ 1 (proved)" line uses ψ_b = (r − 2 + 1/r)sinθ. It must still be the base/lift used at GAL_R = 200. If the
  R = 200 lift differs, the Wiener column (not the grid bound) must be recomputed.
- (c) The 164 label applies (arb basis + a-priori IEEE), exactly as in 209.

## 4. Status summary
- **CLOSED:** certified Oseenlet mean-flow sups on r ≥ 100 and r ≥ 200. \|e₁ − u_D\| ≤ 1.00434 / 1.00217 and
  \|∇u_D\|_F ≤ 3.9666·D/r (0.0541 / 0.0270). They hold for D = 1.3635 and 1.4557 (D-linear).
- **POD:** all orbit sups on [100, 200] (rows 1–3). These dominate the exterior constants.
- **REDUCED:** the k = 0 remainder w_A on r ≥ 200 (the value needs the a₀^W row and ρ_A; the gradient needs a new row).
- **OPEN:** the k ≠ 0 harmonics on r ≥ 200 (Λ₀/Λ₁/Λ₁′^{ext} and their share of U∞ and g). Without a k ≠ 0 exterior certificate,
  E_{e→c}'s constants remain REDUCED. The IND model estimate Λ₁^{ext} ≈ Λ₁(200) ~ 0.1 is not a bound.

## Referee 222/223/224 (hostile; 2026-09-30; one section, appended identically to 222, 223, 224)
Reruns: sweep222.py 0.4355 (3.4 s), cert_oseen_grad223.py 100 1.3635 / 200 1.4557 (6 s each), gal_dtn_k1.py --selftest (24 s, 1 thread),
gal_bc_k1patch.py --selftest (44 s). Independent check: scratchpad fd223.py (mpmath, 30 digits, finite differences of u_D).
| item | verdict |
|---|---|
| 222 1a test space = core V(D₂) | **AGREE.** Y_c = H⁻¹(D₂) is the dual of the core Galerkin test space (154 I5); a sup over the Galerkin subspace ≤ sup over V(D₂), and tail209's C_χ/Λ_S use only v(1) = 0 with v(R) free, so both edge variants are covered |
| 222 1b C_χ 4.130, Λ_S 16.497 | **AGREE** (209 §2e closed forms; same numbers in 209 l.26). Fallback 9.062/24 correctly irrelevant |
| 222 1c two dualities | **AGREE, with a caveat**: the argument is correct only if Step 3's ε is measured with X's own whole-plane Stokes inverse — that is a statement about the Step-3 write-up (214 §4), not proved in 222; either way A* = a₀, B* = β₀ per 214 ext rows, so the constants do not depend on it |
| 222 2 thresholds | **REPRODUCED** exactly: 4.110e5 / 6.370e5 (≤ 2.5), 6.251e5 / 9.752e5 (≤ 2.0); fallback 1.835e6 / 2.898e6. Label IND (float δ₀-grid min, root bisection) is right; the "monotone beyond 1e9" step is a hand argument (δ₀ is re-optimised per K, so "fixed powers" needs δ₀ fixed at its K* value — true since any δ₀ ≤ 0.1 is admissible; accept) |
| 222 Π₂-leakage flag | **AGREE it is real and OPEN**; it can only raise E_{e→c}, so the thresholds are conditional on c ≈ 1 |
| 223 Oseenlet gradient | **CONFIRMED.** Script rerun reproduces 3.966618 / 3.966566, S0 1.004340 / 1.002317. Closed-form r\|∇u_D\|_F agrees with mpmath FD of u_D to 10 digits at 5 points (incl. 3.93258 near the flank, x = 150), div u_D = 0 to 1e-37. Limit (a/π)√(π/2)e^{−½} = 3.9320 checked. NaN guard: `up()` asserts finite; sqrt(0) avoided by clamping w ∈ [0, 2], sig² ≥ 0 before sqrt — correct. DLMF 10.40 two/three-term enclosures p0, p1 have the right signs (ν = 0, 1; real z). Tail y ≥ 30: sig ≤ √(2y), sig·v³ ≤ v² — valid. B&B returns the max remaining upper bound at the box cap: valid. **CLOSED** (DLMF citation caveat as 215) |
| 223 mean-flow sups / POD list | AGREE (mean part harmless; k ≠ 0 exterior OPEN is the real gap; w_A and ∇w_A correctly REDUCED/OPEN). POD rows: plausible, not run |
| 224 §0 row A has no k ≠ 0 source | **CONFIRMED** (gal_bc.py l.20, l.227–240: source only under k == 0) |
| 224 §1–2 model | DEFINED as stated; one-way Riccati with smallest-Re branch, gap 27.9 plausible |
| 224 §3 selftest | **REPRODUCED** (default run = dx 0.5, Lx 120: T0 2.66e-7, wx 9.4e-3, dΛ 2.5e-2, S_rel(G) 1.8e-2/5.5e-3/1.0e-2). **Omission:** the second input (η²/2−1)G at Lx 120 gives S_rel 6.7e-2 and dS_rel 0.15 (m = 1, 2, 5) — not in the §3 table; and the "deficit shift of S" is 0.85–0.92 at Lx 60 but 0.28/0.43 at Lx 120. The shift is NOT converged in the domain length (×2–3), so "13–92 %" is a domain-dependent range, not a measurement. Downgrade §3 row A to **IND, unconverged (Lx)** |
| patch selftest | REPRODUCED: dense-vs-rows 2.45e-16 / 5.30e-16, unpatch 0; \|dA\|/\|A\| 6.8e-2 at M = 40 |
| 224 §4 C_res ≈ 0.21δ + 3.2e-3 | **REDUCED (IND), accept with one addition**: the profile error δ also enters the u_k·∇Ω̄ term (rate δ·‖M‖, ‖M‖(200) = 1.6e-2 from 221 vs kΩε = 6.8e-2), so ≈ 0.26δ, not 0.21δ. Term (c) keeps 213's c_r = 1 without citing 221, where the transport part (a) is the only ε/x residual — numerically consistent (221: 1.61e-3) |
| 221 vs 224 consistency | **CONSISTENT.** 221 C_res = 4.67e-2 is for Oseen + deficit convection WITHOUT u_k·∇Ω̄; 224's model includes it (221's third row, 1.6e-3 at exact profile). 224 at δ = 0: 3.2e-3 ≈ 221's 1.6e-3 + 224's closure term 1.3e-3. Both agree 213's 1.9e-3 was optimistic. 224 does not cite 221 — it should |
| k = 1 verdict | **BINDING stands** for everything implemented: production (uniform X, no row-A source) 0.0917; 224 with Oseenlet profile ≈ 0.032–0.04 (η₁ 1.4–10·Lip‖γ₁‖). Marginal only if the orbit's own mean profile is used (δ ≲ 1 %), not done |
| 224 §5 pod commands | **BUG:** no `GAL_R=200` exported; gal_core.RDOM defaults to 100 (gal_core l.312), so the Newton/checks runs would build the R = 100 mesh against the R = 200 checkpoint. Add `export GAL_R=200` (and the gal_R200_patch_v2 path check of 223 §3(a)). `--build` argv matches the parser; GAL_K1_D/KSET/ROWA are read |
