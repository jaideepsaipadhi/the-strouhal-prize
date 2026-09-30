# 229 — C_u^W in arb: closed-form kernel cells, point certificates, Taylor x-boxes, cylinder correction; full x-sup = POD
Scripts: `a229/cuw_arb.py` (library + point/box modes), `a229/cuw_pod.py` (B&B driver, multiprocessing). python-flint 0.9 (arb), prec 128 (320 in the kernel cells).
Definition (213 §3.3, unchanged): W(x)² = (1+r)(1+r−x₁), w = W⁻², A = {1 ≤ |y| ≤ R₀}, R₀ = 200, ν = 2/65, a = 1/(2ν) = 16.25,
  I(x) := ∫_A k(x−y) w(y) dy,  k(z) = c₁/|z| + c₂e^{−ad/2}/|z| + c₃e^{−ad}/√|z|,  d = |z| − z₁,
  c₁ = 1/(2π), c₂ = 4.573/(2π) = 0.72781 (νC_Φ, ASM_N57 §1), c₃ = (2√(πν))⁻¹ = 1.60808 (ASM_N57V §1; |H| ≤ k PROVED).
  **C_u^W(R₀) := sup_{1≤|x|≤R₀} W(x) I(x)**;  sup_{r≤R₀} W|u_wp| ≤ C_u^W·G, G = sup W²|g|.

## 1. Method. Status: **PROVED (each ingredient); implemented in arb**
Polar coordinates about x: z = x − y = ρ(cos α, sin α), d = ρs, s = 1 − cos α. Then k·ρ = c₁ + c₂e^{−aρs/2} + c₃√ρ e^{−aρs} is **bounded** (no singularity).
**(K) Kernel cell integrals in closed form** (x-independent, cached). Cell [p₀,p₁]×[α₀,α₁] ⊂ [0,∞)×[0,π] (k even in α):
- T₁ = c₁Δρ Δα exactly.
- α₁ ≤ π/2: u = sin(α/2), s = 2u², dα = 2du/√(1−u²) ≤ J du, J = 2/√(1−u₁²):
  T₃ ≤ c₃J√(π/8a)·[Q(u₁) − Q(u₀)], Q(u) = [(ρ − 1/(2c²))erf(c√ρ) + √ρ e^{−c²ρ}/(c√π)]_{p₀}^{p₁}, c = u√(2a);
  T₂ ≤ c₂J√(π/4a)·[P(u₁) − P(u₀)], P(u) = 2[√ρ erf(e√ρ) + e^{−e²ρ}/(e√π)]_{p₀}^{p₁}, e = u√a; Q(0) = P(0) = 0.
  (Differentiation checks CHECKED; exact up to the Jacobian sup; lower version with J(u₀) kept for refinement.)
- α₀ ≥ π/2: s ≥ 1 − cos α₀; T₂ ≤ c₂Δα(e^{−βp₀} − e^{−βp₁})/β (β = as/2), T₃ ≤ c₃Δα√p₁(e^{−bp₀} − e^{−bp₁})/b (b = as).
**(W) w enclosure** over {y = x − z : x ∈ X-box, z ∈ cell, y ∈ A}: interval squares (not ball squares — ball y² was the NaN bug), |y| ≥ 1 clamp,
  r − y₁ ≥ max(r_lo − y₁^hi, (y₂²)_lo/(r_hi + y₁^hi)); w ≤ 1/((1+r_lo)(1+(r−y₁)_lo)). Cells meeting A partially count in full (upper bound).
Adaptive refinement (largest excess over a float midpoint estimate) affects sharpness only, never validity.
**Validation (point x, est = midpoint rule):** est(200,0) = 60.87–60.89 = 213's 60.85/60.9; (170,0) 56.39 (213: 56.6), (120,0) 46.95 (47.4), (60,0) 32.17 (32.8), (20,0) 17.27 (17.9). Kernel reduction CONFIRMED.

## 2. Point certificates. Status: **CLOSED (arb)** at the listed points
| x | W·I upper (arb) | est | cells | time |
|---|---|---|---|---|
| (200, 0) | **61.495** | 60.872 | 150k | 35 s |
| (200, 0) | 62.955 / 62.134 | 60.88 | 15k / 40k | 3 / 6 s |
| (170, 0) | 58.028 | 56.387 | 35k | 8 s |
| (120, 0) | 48.597 | 46.948 | 35k | 5 s |
| (60, 0) | 33.585 | 32.171 | 35k | 5 s |
| (20, 0) | 18.346 | 17.272 | 35k | 4 s |
| (199, θ=π) | 20.632 | (13.7, est unreliable off-wake) | 35k | 3 s |
| (199, θ=0.1) | 19.633 | 19.045 | 35k | 8 s |
| (1, 0) / (1, π) | 2.489 / 3.553 | 1.93 / 2.84 | 35k | 3 s |
Upper-sum loss is first order in cell size: 2% at 40k cells, 1% at 150k.

## 3. The x-sup. Status: **REDUCED → POD** (local: one sub-box certified)
### 3.1 NEGATIVE: inner sup over x-boxes (sup_X inside the integral)
Loss ≈ δ·∫k|∇w|, and |∇log w| ~ 1 near the cylinder, where ~40% of I sits (the Φ wake from (200,0) crosses the cylinder):
| box | U (35k cells) | est |
|---|---|---|
| r∈[199,200], θ ≤ 0.001 (x₂ ≤ 0.2) | 68.4 | 60.90 |
| r∈[190,200], θ ≤ 0.01 | 128.4 | 60.69 |
| r∈[160,175], θ ≤ 0.1 | 244.0 | 41.2 |
Also I is only log-Lipschitz at |x| = R₀ (∮_{|y|=R₀} ds/|x−y|), so the w-side gradient (∫k∂w − ∮kw n) cancels badly (enclosures ±0.4 at 20k cells). **Not usable.**
### 3.2 Adopted: Taylor with KERNEL derivatives (well conditioned)
Split I = N + F with N(x) = ∫_{|z|<ρ_n} k(z) f(x−z)dz, F(x) = ∫_{|z|≥ρ_n} k(z) f(x−z)dz, f = w1_A, ρ_n = 10. f is BV, k smooth on |z| ≥ ρ_n, so
  ∂_iF(x) = ∫_{|z|>ρ_n} (∂_ik)(z) f(x−z)dz + ∮_{|z|=ρ_n} k f (z_i/ρ_n) ds   [PROVED: integration by parts on the exterior of the disc].
Majorants (PROVED): ∂₁d = −s, ∂₂d = sin α, so
  ρ|∂_ik| ≤ c₁/ρ + c₂e^{−aρs/2}(aD_i/2 + 1/ρ) + c₃√ρe^{−aρs}(aD_i + 1/(2ρ)), D₁ = s, D₂ = |sin α|;
  per cell: ≤ c₁Δα log(p₁/p₀) + (T₂+T₃)·(aD_i^max + 1/p₀)  (closed form reused; `Kdcell`).
Box bound (polar box X, Cartesian hull, centre x_c, half-widths δ_i):
  **U(X) = W(x_c)F(x_c) + Σ_i δ_i(|∂_iW|^max·F^max + W^max·G_i) + W^max_X·N^max_X**,
  G_i = inner-sup ∫|∂_ik|w + circle term; F^max = F(x_c) + Σδ_iG_i; W, ∂W enclosed on the hull with r − x₁ = x₂²/(r+x₁); W^max on the polar box exact
  (W² = (1+r)(1+2r sin²(θ/2)) monotone). Mean value along segments in the convex hull: valid. θ ∈ [0,π] suffices (I even in x₂).
Typical numbers at the peak (12k cells): G₁ ≈ 0.08, G₂ ≈ 1.4 (absolute, no ±α cancellation), W·N ≈ 1.4 (ρ_n = 10), |∂₁W| ≈ 0.035.
| box | U | est | time |
|---|---|---|---|
| r∈[199.75,200], θ ≤ 1.25e-4 | 62.53 (40k) | 60.89 | 9 s |
| r∈[199,200], θ ≤ 5e-4 | 63.84 (40k) | 60.85 | 3 s |
| r∈[1,1.01], θ∈[0,π/4] / [3π/4,π] | 5.32 / 5.51 | 1.9 / 2.8 | 1 s |
| r∈[197,200], θ∈[3.117,π] (upstream) | 22.34 | — | 1 s |
**Local B&B run** (`cuw_pod.py 63 1 199 200 0 0.001`): r ∈ [199,200], θ ∈ [0,0.001] (x₂ ≤ 0.2) **certified ≤ 62.947** (8 boxes, 54 s). **CLOSED (arb) on that sub-box.**
Run `cuw_pod.py 63 1 196 200 0 0.005` exceeded 290 s (16-box frontier at round 3, nothing failing): the full annulus is POD work.

## 4. Cylinder correction. Status: **PROVED structure; F CLOSED (arb); strip r < 1.01 REDUCED (A IND)**
u₀ − e₁ = u_wp + ∇φ_g + ∇(x₁/r²), Γ = 0 in Fix(S) (220 §2, PROVED).
- **F := sup_{r=1}|u_wp·n| ≤ G·sup_{|x|=1} I(x) ≤ 2.0942·G** (arb, 32 θ-boxes, inner sup, 13 s; 2.326 at the cheap level). [IND value was 1.383 with the exact kernel.]
- Far bound (PROVED): |∇φ_g| ≤ √2F/(r√(r²−1)). Per box: wall(X) = W^max·√2·2.0942/(r₀√(r₀²−1)), used for r₀ ≥ r_w = 1.01.
  Values: at (199,0) 1.06e-3; at r = 1.01: ≈ 2.46·2.962/0.1425 ≈ 51 → boxes near r = 1.01 carry it (whole-plane there ≤ 5.5).
- Dipole (PROVED): sup W|∇(x₁/r²)| = sup W/r² = √6 = 2.449 at (−1,0); not multiplied by G, kept separate.
- Strip 1 ≤ r < 1.01: wall term by A = 2.72 (220 §2, **IND**; F alone does not bound the conjugate function). Whole-plane there ≤ 5.51 (arb, §3.2 table), W ≤ 2.46 ⇒ strip ≤ 5.51 + 6.7 ≈ 12.2 (IND via A), far below the peak.
**Statement (conditional on the POD run):** sup_{1≤r≤R₀} W|u₀ − e₁| ≤ √6 + C·G, with C = the POD `max_total` (target **63**); the strip enters only through A (IND), with margin ≈ 50.

## 5. POD run (not executed here)
```
cd /root/cyl/prod/final_proof/a229 && pip show python-flint >/dev/null && \
OMP_NUM_THREADS=1 python cuw_pod.py 63 126 > pod_T63.log 2>&1
```
Output `cuw_pod_T63.json`: `max_total` (= certified C incl. wall term for r ≥ 1.01), `max_wp`, `max_strip_wp`, all accepted boxes.
Exits with FAIL if a box's estimate exceeds T or boxes shrink below 1e-4 — then rerun with T = 63.5. Estimated load: ≲ 5·10³ boxes × 1–10 s ≈ 1–5 CPU-h
(≈ 1–3 min on 126 cores; peak strip r ∈ [185,200], x₂ ≤ 2.5 dominates). Local cost evidence: 8 boxes / 54 s for the top 1 × 0.2 patch.
Levels: 12k/40k/120k cells for F(x_c); escalation only when the point part is what fails. Arb comparisons: float(U) rounding ≤ 1e-14 ≪ margins; report C as max_total + 1e-12.

## 6. What remains / caveats
| item | status |
|---|---|
| closed-form kernel cells, w enclosure, derivative majorants, Taylor box bound, F bound | PROVED / arb |
| point values (table §2), sub-box r∈[199,200], x₂ ≤ 0.2: ≤ 62.947 | CLOSED (arb) |
| full sup_{1≤r≤200} W·I (+ wall) ≤ 63 | **POD** (script ready, not run) |
| strip 1 ≤ r < 1.01 wall term | REDUCED to A (IND 2.72); whole-plane part arb |
| sharper constant (→ 61.5) | needs signed ∂₂F (±α pairing, cancels at x₂ = 0) or second-order Taylor in x₂; G₂ ≈ 1.4 is the binding loss |
| the 55.7 exact-kernel version | not attempted (kernel bound k used, as 213 defines C_u^W) |
Note: arb certifies 213's 61 as **≤ 61.50 at the peak point**; the box-covering constant will be ~62.5–63 because of the first-order x-loss. Use **C_u^W = 63** (once POD confirms) in place of 61.

## Referee 229/232 (hostile; 2026-09-30)
Checked: code of `cuw_arb.py` (Kcell, wcell, Iw, Kdcell, Igrad2, Ccirc, Wrect, Utaylor, wallF) and `cuw_pod.py`; one rerun.
| item | verdict |
|---|---|
| Kernel cells (K) | **CONFIRMED.** Both antiderivatives re-differentiated by hand (Q: (ρ−1/2c²)erf + √ρe/(c√π) → erf; P: 2[√ρ erf + e/(e√π)] → erf/√ρ). u = sin(α/2) substitution, J = sup Jacobian at u₁, α ≥ π/2 branch (s_min at α₀, √ρ ≤ √p₁) all upper. Cells cover ρ ∈ [0, |x|+R₀], α ∈ [−π, π] (±sg). |
| w enclosure | **CONFIRMED** (interval squares; r−y₁ lower bound uses unclamped r_lo, conservative). |
| Point rerun | (200,0), 40k cells: **62.1342** (arb upper), est 60.891, 5.5 s — reproduces §2. |
| N+F split, ∂F formula | **CONFIRMED.** Sign of the circle term checked (exterior normal −z/ρ ⇒ +∮kf z_i/ρ); f BV with compact support, k smooth on |z| ≥ ρ_n. Kdcell: ρ|∂_ik| ≤ c₁/ρ + (T₂,T₃ integrands)(aD_i + 1/ρ) with D₁ = s ≤ 1−cos α₁, D₂ ≤ sin α₁ (α₁ ≤ π/2) or 1 — valid majorant (slightly loose: T₂ needs only aD/2). Ccirc uses s_lower, k decreasing in d: valid. |
| Box logic U(X) | **VALID.** WF(x) − W_cF_c ≤ Σδ_i sup_hull|∂_i(WF)|, F^max = F_c + Σδ_iG_i, G_i inner-sup over the same Cartesian hull as Wrect; hull points with r > R₀ or r < 1 are harmless (F, W smooth there, origin never in a hull for r ≥ 1 boxes with θ-width ≤ 0.45). Rerun Utaylor([199.75,200]×[0,1.25e-4], lev 0) = 63.65 (doc's 62.53 is lev 1) — consistent. |
| Patch ≤ 62.947 | **ACCEPTED** (not rerun: 54 s × driver; logic above). |
| F ≤ 2.0942G | **VALID** given |H| ≤ k (ASM_N57V). Wall term √2F/(r√(r²−1)): re-derived (Neumann Fourier modes, |∇(r^{−m}e^{imθ})|/m = r^{−m−1}, Σ(a_m²+b_m²) ≤ 2F², Cauchy–Schwarz) — **CONFIRMED**, needs the m = 0 (flux) coefficient zero, as 220 §2 states. |
| Strip 1 ≤ r < 1.01 | **REDUCED (IND via A = 2.72)** — correct label; the overall C is therefore not fully rigorous until A is. |
| cuw_pod.py | Coverage **OK** (r-edges 1…200, θ ∈ [0,π], evenness in x₂ holds for k, w, W). Issues: (i) **max_total mixes strip boxes that carry NO wall term** — report must say "r ≥ 1.01 incl. wall; strip = max_strip_wp + A-term (IND)"; (ii) FAIL on tiny boxes needs BOTH dims small — a NaN U (arb failure) loops by θ-bisection until r-width < 1e-4 too; add `if not math.isfinite(tot): raise SystemExit('FAIL nan')`; (iii) `Fb = float(...)` and `float(U)` round-to-nearest, not up — negligible (≤1 ulp) but add +1e-12 in the driver as §5 promises (it is not in the code); (iv) KC/KD caches are unbounded per worker × 126 workers vs 66 GB cgroup — use `Pool(NP, maxtasksperchild=50)` or clear caches, else OOM kill is a silent-ish failure; (v) no partial JSON on FAIL. Margin check at the worst wall box r ∈ [1.01,1.02], θ≈π: W^max 2.48 × 20.7 = 51.2 + U ≲ 5.5 ⇒ ≈ 57 < 63 OK. |
Net: §§1–4 method sound; 229 status **REDUCED → POD** stands; fix (i),(ii),(iv) before the pod run.
