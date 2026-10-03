# 211 — Items 9/11, band bottom K ∈ [120, 156]: localised remainder (Lemma 211), 0F constants, G3 ‖u‖ ≤ T/K

**v68 (316): m = 0 constants here are 0F (Dirichlet edge, OUT=D). Under the production DTN/free edge (OUT=N) they rise by ≤ 2.9 % (mid211 FD, k 120…1e5, core and ext). Band D gate rerun with all m = 0 inputs ×1.03: x·y(120) = 1.4049 ≤ 2.0 (margin ×1.22). Arb recompute with an N-edge kernel is still owed; see 316.**

Inputs: 210 (Lemma 210 + Referee: g_f = 8.2634, U∞ = 1.3895 certified, 0F is the right gauge, band [120, ~156] OPEN), 209 (Step 1_w,
‖u‖ ≤ T/K; usup209; gs_sup 164 label), 203 (Step 1, Lemma P), 214 (0F in 105). ν = 2/65, Ω_lo = 0.4355, core D = (1, 100), S₁ = [37, 50],
data ψ_f ∈ H¹₀(1, 34.7); exterior (walled variant as in 210) R_e = 1000, S₂ = [20, 24]. Orbit constants: pol_k16 (production s2_k16: POD).
New scripts: `scripts/midk211.py` (adjoint z_S per mode, weighted norms, per-element split; FD as frozen210, reproduces 210's N₀ exactly),
`scripts/bound211b.py` (x·y table). (`scripts/bound211.py` is from an earlier, unfinished attempt; not used here.)
Run: `OMP_NUM_THREADS=1 python3 midk211.py 1e-3 0F,1,2 120 [R=1000 RCP=20 RC=24]` (≈5 s/mode), `NULIM=1 … 0F 1e10` (k → ∞), `python3 bound211b.py`.
All numbers FLOAT (IND) unless stated.

## 0. Verdict
| item | status |
|---|---|
| 1. Lemma 211 (g·N₀ → per-cell weighted pairing; also U∞N₁ → weighted) | **PROVED** (analytic, 3 lines, G3-compatible; §1) |
| 1b. per-cell sup\|∇U\|_op, sup\|U\| over all τ (pol_k16) | **CERTIFIED (164 label)** — already in gs_sup_pol_k16.json / usup209_pol_k16_1_100.json (1345 cells, width 0.004r); plus U(r) ≤ ∫₁^r g (rigorous, U = 0 at wall) |
| 1c. per-element norms of z_S per mode | computed (§3); **0F m = 0 puts 42–49 % of ‖g z_S‖² in the wall element** — localisation helps ×2.2, not ×20 |
| 2. N₀, N₁, y_S in 0F, per mode | **computed (IND)**. 0F is much larger than 0Z: N₀ 3.85 vs 1.62, N₁ 10.4 vs 2.07 (k = 120, core). m = 0F dominates every mode ≥ 1 |
| 3. x·y on K ∈ [120, 160] | **x·y ≤ 0.99 at K = 120**, decreasing (0.56 at 140, 0.36 at 160). Margin ×1.49 on all remainder constants before 2.0 |
| [120, 156] at target 2.0 (and all K ≥ 120, same argument) | **CLOSED (IND)** — float FD constants, pol_k16 orbit, numerical k- and m-monotonicity (§4 list) |
| Items 9/11 on [120, 156] | **REDUCED** (not CLOSED): arb Bessel pieces, production-orbit rerun (POD), m-tail and k-sup proofs, exterior far-field sups / test-space reading (214) |

## 1. Lemma 211 (localised remainder)
Setting of 210 under G3 (209): tail block Q (|k| ≥ K), 𝓛 = Q[Ω∂_τ + A_S + B(τ)]Q, R_S = (Ω∂_τ + A_S)⁻¹ (k-diagonal, rotation-invariant),
u = 𝓛⁻¹f, z_S = R_S*C*w. The resolvent identity gives exactly (210) ⟨Ef, w⟩ = ⟨CR_S f, w⟩ − ⟨u, B(τ)*z_S⟩, and
B*z = −(U·∇)z + (∇U)ᵀz. Let g(r) ≥ sup_{τ,θ}|∇U|_op and U(r) ≥ sup_{τ,θ}|U| (radial majorants). Pointwise in (τ, x):
  |u·(∇U)ᵀz| ≤ g(r)|u||z|,  |u·(U·∇)z| ≤ U(r)|u||∇z|_F.
Hence |⟨u, B*z_S⟩| ≤ ‖u‖(‖U∇z_S‖ + ‖g z_S‖). g, U are radial, so by Parseval in (τ, θ) (componentwise in the polar frame)
‖g z_S‖² = Σ_{k,m}‖g z_{k,m}‖², ‖U∇z_S‖² = Σ_{k,m}‖U∇z_{k,m}‖², ‖w‖² = Σ‖w_{k,m}‖². So, with ‖u‖ ≤ T/K (209 Step 1_w):
  **‖E(K)‖ ≤ sup_{k≥K} y_S(k) + (T/K)·[sup_{k≥K,m} N_U(k,m) + sup_{k≥K,m} N_g(k,m)],**
  N_g = sup_w ‖g z_S‖/‖w‖,  N_U = sup_w ‖U|∇z_S|‖/‖w‖  (per mode, frozen, exact 1-D).
With g ≡ g_f, U ≡ U∞ this is 210's bound (N_g = g_fN₀, N_U = U∞N₁). No commutator: B(τ) is bounded pointwise in τ by sup_τ majorants, and
QB*Q pairs as B* since u, z_S ∈ Q-range. The referee's G3 gap (N₁ ~ k^{0.2} unbounded on the tail) disappears: N_U is **decreasing** in k (§2),
because U ≤ g_f(r − 1) inside the Stokes layer. ∎
Weights used (all from certified per-cell files; node value = max over cells meeting [re^{−1.01h}, re^{1.01h}]):
g(r) = Gfull (gs_sup, 164); U(r) = min(Uinf_G (usup209), ∫₁^r g). Element maxima (for orientation): g: 8.263 [1, 1.145], 3.910, 2.588,
2.046, 1.619, …, 0.386 (S₁ element 20), ≤ 0.165 near r = 100. r > 100 (exterior only): **no certified weight**; stand-ins g_f, U∞ (env FARG/FARU).

## 2. Constants per mode (midk211, hx = 1e-3, Ω_lo; checks: 0Z m0 N₀ = 1.6184, m1 1.2246, m2 0.9193, ext 0Z N₀ = 3.3329 = 210 exactly)
Core (0F = free-flux m = 0, ψ(1) = 0; m ≥ 1 gauge-free):
| k | 120 | 140 | 160 | 240 | 960 | ∞ (NULIM) |
|---|---|---|---|---|---|---|
| 0F N₀ | 3.8465 | 3.8472 | 3.8477 | 3.8490 | 3.8519 | 3.8546 |
| 0F N₁ | 10.39 | 10.81 | 11.18 | 12.39 | 17.56 | ∞ (∝ δ^{−1/2}) |
| 0F **N_g** | 5.7046 | 5.7348 | 5.7592 | 5.8250 | 5.9716 | **6.0995** |
| 0F **N_U** | **2.8845** | 2.8525 | 2.8251 | 2.7447 | 2.5207 | 2.2418 |
| m1 N₀ / N₁ / N_g / N_U | 1.225 / 0.466 / 0.527 / 0.601 | | 0.527 / 0.603 | | 0.528 / 0.605 | |
| m = 2 / 3 / 6 / 12: N_g | 0.320 / 0.243 / 0.152 / 0.091 | | | | (k = 1000: same) | |
| m = 2 / 3 / 6 / 12: N_U | 0.359 / 0.289 / 0.278 / 0.277 | | | | | |
| y_S 0F m0 / m1 | 0.2530 / 4.98e-3 | 0.2435 | 0.2356 | | | |
Exterior (walled, R_e = 1000, S₂):
| k | 120 | 140 | 160 | 240 | 960 | ∞ |
|---|---|---|---|---|---|---|
| 0F N₀ / N₁ | 4.481 / 13.59 | 4.482 / 14.13 | 4.482 / 14.62 | 4.484 / 16.20 | 4.489 / 22.95 | 4.492 / — |
| 0F **N_g** | 7.4029 | 7.4426 | 7.4748 | 7.5613 | 7.7542 | **7.9224** |
| 0F **N_U** | **3.8441** | 3.8031 | 3.7680 | 3.6653 | 3.4353 | 3.4337 |
| m1 N_g / N_U (r > 100 weight = stand-in) | 2.521 / 1.872 | | | | 2.522 / 1.872 | |
| m = 2 / 3 / 6 / 12 N_g; N_U | 0.730 / 0.527 / 0.344 / 0.217; ≤ 1.406 | | | | | |
| x_S (210) | ≤ 3e-11 | | | | | |
- **0F vs 0Z.** 0Z m0: N₀ 1.618, N₁ 2.07, N_g 1.245, N_U 1.14. 0F is ×2.4 (N₀) to ×5 (N₁) larger: the m = 0 free-flux adjoint is
  z_S ≈ K(w)/(r λ̄) on the whole of (1, S₀) (the G̃ = K/r structure of 214 §1) with a Stokes layer at r = 1 — it does **not** decay toward the
  wall. 0Z kills it (zero-flux constraint). So 210's 0Z N₀/N₁ were not upper bounds for the physical problem; now replaced.
- 0F m = 0 has **no support beyond S** (share r > 100: 0.000): the exterior 0F constants need no far-field weight.
- k-behaviour: N_g increases to its δ ↓ 0 limit (linear in δ: fit from 120/960 predicts 6.12/7.94 and k = 240 to 4 digits); N_U decreases.
  Block sups used: N_g → the k = ∞ value, N_U → the k = 120 value.
- hx check (k = 120, hx = 5e-4): 0F N_g 5.6955, N_U 2.8709 (−0.2 %, −0.5 %); NULIM N_g 6.0950. m = 1 N₁/N_U move ≈ 20 % (wall-node vorticity,
  O(h) Thom row) but stay < 0.75, far below 0F. Note: my N₁ includes the wall-node vorticity; 210's allHm1 N₁ (1.954 core) did not, hence 2.07.

## 3. Per-element split (0F m = 0, top vector of N_g; share of ‖g z_S‖²)
| | e1 [1, 1.145] | e2 [1.145, 1.31] | e3 [1.31, 1.5] | rest |
|---|---|---|---|---|
| core k = 120 | 0.417 | 0.157 | 0.082 | 0.344 |
| core k → ∞ | 0.490 | 0.137 | 0.072 | 0.301 |
| ext k = 120 | 0.423 | 0.159 | 0.083 | 0.335 |
m ≥ 1 (core) sit on the ring elements (e19–e21) and e28 (outer wall, m = 1), ext m = 1 on r > 100 (85 %, stand-in weight).
Why the gain is only ×2.2 (g_fN₀ = 31.8 → N_g = 6.10 in 0F): the 0F adjoint carries the wall flux, so the certified wall value g = 8.26 is
genuinely paid on ~45 % of the norm. Further gain would need a finer weight in e1 (the 0.004r cells already are the finest certified data).

## 4. x·y (bound211b.py; T/K from 209 Step 1_w; covering: on [K_i, K_i + 5] use y_S(K_i), T(K_i)/K_i — both decreasing)
| K | 120 | 125 | 130 | 135 | 140 | 145 | 150 | 155 | 160 |
|---|---|---|---|---|---|---|---|---|---|
| T/K | 0.0835 | 0.0764 | 0.0703 | 0.0651 | 0.0605 | 0.0565 | 0.0529 | 0.0498 | 0.0469 |
| y ≤ | 1.004 | 0.938 | 0.881 | 0.831 | 0.788 | 0.750 | 0.716 | 0.685 | 0.658 |
| x ≤ | 0.984 | 0.900 | 0.829 | 0.767 | 0.713 | 0.666 | 0.624 | 0.587 | 0.553 |
| **x·y** | **0.987** | 0.844 | 0.730 | 0.638 | 0.562 | 0.499 | 0.446 | 0.402 | 0.364 |
| 210 form (U∞N₁ + g_fN₀, 0Z N's) | 5.06 | 4.30 | 3.69 | 3.20 | 2.80 | 2.47 | 2.20 | 1.97 | 1.77 |
y = y_S + (T/K)(2.885 + 6.11), x = 3e-11 + (T/K)(3.845 + 7.94). (The 210-form row reproduces Referee 210's 5.07.) Composition at K = 120:
y_S 0.253, N_U-part 0.241, N_g-part 0.510. **x·y ≤ 2.0 on all of [120, 160] (≤ 2.5 a fortiori); break-even: all four remainder constants
×1.486 (2.0) / ×1.680 (2.5).**
**K > 160 comes for free.** The four constants are block sups valid for every k ≥ 120 (N_g at k = ∞, N_U at k = 120), and y_S (0F, ∝ k^{−1/4},
210 §2) and T/K are decreasing, so x·y(K) ≤ x·y(160) = 0.364 for all K ≥ 160 — the whole mid-k band [120, k*] (and beyond) is covered
without 210's POD k-grid, under the same IND caveats (items 1–5 below). Note 210's own 0F row ("≤ 2.0 from ≈ 156") used 0Z N's and is not a bound.

**What the "CLOSED (IND)" rests on (each is a gap for CLOSED):**
1. FD in log r (hx = 1e-3; checked 5e-4): not interval. Arb version = the per-mode Bessel closed form of 210 §3 (not done).
2. sup over m: m ≤ 12 computed, m ≥ 1 all ≤ 0.53 (N_g) / 1.41 (N_U) vs 0F 6.10 / 3.85. No m-tail proof (N_U for m ≥ 3 is flat ≈ 0.28 core / 1.41 ext,
   not decaying — a tail bound must use U ≤ ∫g near walls and the ring-localised z_S; margin ×2.7 is ample but unproved).
3. sup over k ≥ K: monotonicity of N_g (↑ to the computed k = ∞ limit) and N_U (↓) observed on 120…960 and ∞; not proved.
4. Weights: pol_k16 (164 label). Production s2_k16: POD (below). Ω_lo = 0.4355 used for y_S, N's and T.
5. Exterior: walled variant as in 210; m = 1 uses stand-in weights on r > 100 (would dominate only if the far-field sups exceeded ≈ 3× g_f, U∞);
   214's test-space reading (core-norm vs whole-plane dual) unchanged. E_{e→c}: REDUCED as in 214.
6. The ×3.4 measured-vs-frozen discrepancy (210 §5.4) was 0Z; the measured blocks must also be recomputed in 0F (214: OPEN). Not touched.

## 5. POD (production orbit s2_k16)
```
cd /root/cyl/prod/final_proof/scripts
GS_PROCS=64 python3 gs_sup.py <s2_k16.npz> gs_sup_s2_k16.json                 # per-cell g (Gfull), g_f, g_sym
ORBIT=<s2_k16.npz> python3 usup209.py 1 100                                     # per-cell U, U_inf, Lam1, Lam1'  -> usup209_s2_k16_1_100.json
export OMP_NUM_THREADS=1 GSJ=gs_sup_s2_k16.json USJ=usup209_s2_k16_1_100.json OM=<Omega_lo of I_Omega (154) for s2_k16>
python3 midk211.py 1e-3 0F,1,2,3,6,12 120 140 160 240 960 > m211_core.txt &
R=1000 RCP=20 RC=24 python3 midk211.py 1e-3 0F,1,2,3,6,12 120 140 160 240 960 > m211_ext.txt &
NULIM=1 python3 midk211.py 1e-3 0F 1e10 > m211_core_inf.txt &  NULIM=1 R=1000 RCP=20 RC=24 python3 midk211.py 1e-3 0F 1e10 > m211_ext_inf.txt &
wait
```
Then put the new U∞, g_f, g_sym, Λ₁, Λ₁′ into `TK` and the four constants (N_U at 120, N_g at ∞, core/ext) into `bound211b.py` and run it; y_S only
changes through Ω (`python3 frozen210.py 1e-3 0F,1 <k·Ω_lo/0.43654 for k = 120…160>`). Pass criterion: x·y ≤ 2.0 at K = 120.

## 6. Status summary
- Lemma 211 (localised, G3-compatible remainder): **PROVED**. Per-cell weights: **CERTIFIED (164 label, pol_k16)**.
- 0F N₀, N₁, N_g, N_U, y_S per mode: **computed (IND)**; 0F ≫ 0Z (210's 0Z N's were not bounds for the physical gauge).
- Band bottom [120, 156]: **x·y ≤ 0.99 < 2.0 — CLOSED (IND)**, margin ×1.49; same constants give x·y ≤ 0.36 for every K ≥ 160 (210's POD k-grid not needed).
- Items 9/11 on [120, k*]: **REDUCED** — remaining: arb Bessel per-mode pieces, m-tail and k-sup proofs, s2_k16 POD rerun (§5), y_S monotonicity above 960 (210 data only; pod210.sh
  with `shift 2` if wanted as a check), exterior test-space reading / far-field sups (214), 0F recompute of measured blocks.

## Referee 211 (hostile; joint with 216/217, 2026-09-30)
Reruns: `bound211b.py` reproduces §4 exactly (x·y 0.9872 @120, 0.4018 @155; ×1.486 to 2.0). `bound216.py 0.165 120 156` reproduces 216 (4.88 / 1.97).
Spot m-tail (midk211, k = 120, hx 1e-3): core N_U m = 24/96/220: 0.277/0.276/0.272; ext m = 48/200/430: 1.404/1.379/1.298 (all ≪ 0F 2.88/3.84).
| item | verdict |
|---|---|
| Lemma 211 (pointwise B*-bound with radial majorants g(r), U(r); Parseval per (k,m); ‖u‖ ≤ T/K) | **ACCEPTED (PROVED)**. Same identity, same u, same G3 bound ‖u‖ ≤ ‖\|D\|u‖/K ≤ T/K as 216; no Abel/window step needed — the weighted Gram is computed directly per mode |
| U(r) ≤ ∫₁^r g | **ACCEPTED**: no-slip U(1) = 0, \|∂_r U\| ≤ \|∇U\|_op, g a per-cell sup over (τ, θ); code takes max of adjacent node values (safe side). Also min with certified per-cell Ū |
| Conflict with 216 (0.99 vs 4.88 @120) | **211 is right; 216 is valid but loose.** Same quantity, same norms, same T/K. 216 keeps U∞N̂₁ (14.2 @120) because its Abel trick needs a nonincreasing weight; that is a limitation of the Abel route, not an obstruction — 211 simply evaluates ‖U(r)\|∇z\|‖ as a weighted Gram (N_U = 2.88). Direct N_g (5.70/6.10) also beats 216's Abel Ĝ (7.39). 216 §1 "Why U is not localized" is wrong as a general statement |
| 0F discretisation of ‖∇z‖ (m = 0: \|r z′\|² + \|z\|² in dx) | checked, correct incl. wall node |
| k-sup (N_g at k = ∞, N_U at k = 120) | IND (monotonicity observed, not proved) — as stated |
| m-sup | **gap confirmed, larger than stated**: Lemma M (216 §2) bounds only N₁, and U∞·(Lemma-M N₁) ≤ 2.88 needs m ≳ 215 (core) / ≳ 430 (ext) at k = 120 (∝ √k). FD must cover m ≤ m₀^U(K); spot values above are flat and far below. REDUCED (IND spot checks) |
| y_S | use arb 0.25288 (216) at Ω = 0.43654; at Ω_lo it is ×1.0006 → 0.25303; FD 0.2530 consistent |
| **[120, 156] final** | **CLOSED (IND)**, x·y ≤ 0.99 (margin ×1.49). Not CLOSED: FD N_g/N_U, k- and m-sups (m up to ~430), pol_k16 weights (s2_k16 POD), exterior far-field weights (m = 1 ext uses stand-ins), 214 test-space reading |
