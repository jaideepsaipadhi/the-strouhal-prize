# 43 — The velocity-level interior route for the e-block (ledger v8 List I #4 "optional")

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 (41, 43)). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. §0 #2 / summary: 'No Hölder datum is used (h = 0)' → '**h = 0; b′ retained**' (the sup datum a·s + b′H carries the Hölder datum through b′; cf. R9).
> 2. §3.4: V_col(k = 26) ≈ **3.1e2** (3.06e2; 3.15e2 with 41's 1.36e3), not 3.3e2. Cosmetic.
> 3. §0 #8 / §4: θ moves 0.089 → 0.087, so wall Hölder-datum entries **change by ~+2%**, not 'unchanged'. The wall claim is PROVED **conditional** on no σ_b-scaling b-row part in the wall block (keep flag).
> 4. e-block 1.56e3 (floor 1.49e3) is **conditional on collar E_H(k) ≤ ~2.0e3·(k/100)^{0.75} for 100 ≤ k ≲ 5e3** (not computed; binding k ≈ 1e3–4e4 is extrapolation). Otherwise ≤ 2.1e3. Reassembled with 41's numbers: 1508–1594.
> 5. Prop 2.5: PROVED-with-sketch (needs weak-* lsc stated).

2026-09-28. x̄-free. No other file edited (02 untouched).
Inputs: 31 (§2.1 velocity datum, §2.2 path lemma, §1.4 e-block 4.68e3), 24 (§1.2–1.3, §2.2 CZ entries a, b′, c, h), 18 §2 (slot table), 15 §1, 02 v8/v10/v11.
Parameters: ν = 2/65, Ω ∈ [0.42, 0.52] (worst 0.42), α = ¾, R₁ = 100, L₀ = 299.667, L₁ = 286.963.
Scripts (float, each run < 10 min in the sandbox): `scripts/eblock_vel_kernel.py` (𝓜¹ velocity tensor + difference functional), `scripts/eblock_vel_cz.py` (CZ entries vs k), `scripts/eblock_vel_assemble.py` (region-wise min, θ optimisation).
Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN. **No number here is COMPUTED-RIGOROUS.**

## 0. Summary

| # | claim | result | status |
|---|---|---|---|
| 1 | What X requires in the e-slot | e = Σρ^{\|k\|}\|k\|(sup W\|u_k\| + θ_H[Wu_k]_α), weight ϖ⁰ (18 §2). **Velocity Hölder only.** No ω-Hölder occurs in any k ≠ 0 slot (d½, b are sup-only; the only ω-Hölder, [ϖ^{1+α}Wω₀]_α, is the k = 0 slot e₀, which is not part of this block). **The velocity route applies to the whole k ≠ 0 e-block.** | PROVED (reading of 18 §2 / 15 §1) |
| 2 | Interior velocity bound | [W\|k\|u]_α (pairs in r ≤ 99) ≤ **E_int(k)·s + 0.912·sup W\|k\|\|u\|**, with E_int = sup_{δ≤1} δ^{−α} ∫\|k\|\|𝔾^O(z+δv) − 𝔾^O(z)\|_F W(z)/√2 dz (+ far tail). **No Hölder datum [ϖ^{1+α}W²G]_α is used** (h-entry = 0). | form PROVED (§2) | **[RC-28: h = 0; b′ retained]**
| 3 | E_int for 𝓜¹, Ω = 0.42 | **99 / 104 / 137 / 174 at k = 26 / 100 / 400 / 1000**; drift-free S: 73 / 95 / 134 / 172. Ω = 0.52, k = 26: 79 (Ω = 0.42 is worst). Growth is slower than √k, asymptotically ~k^{3/8} = k^{α/2}. | INDICATIVE (float, grid-converged: k = 1000 identical at N = 2048 and 3072) |
| 4 | Which region binds the velocity route | **The collar**, not the interior. The collar E_H (31) is 840 (S, k = 26) → ≈ 1.25e3 (𝓜¹, ratio 1.49) and grows ~k^{0.61}. The interior is ≈ 1/12 of it. | INDICATIVE (collar 𝓜¹ still ratio-scaled, 31 R6) |
| 5 | k → ∞ | The velocity route diverges (\|k\|𝔾_k → ℙ/(iΩ), and ℙ is unbounded from L^∞ to C^α). So for large k the CZ route must be used, and **its limit sets a floor**: CZ(∞) = min_θ max(a∞ + θc∞, b′∞/θ + h∞) = **1.49e3** (M∞ = 1.7386, h∞ = 1431, θ = 0.089). | PROVED (divergence; floor as a property of the CZ entries); numbers INDICATIVE |
| 6 | **New e-block, current X** (Hölder e-slot for every \|k\| ≥ 26) | e = sup_k max_region min(velocity, CZ) at the best θ: **1.55e3–1.58e3, θ ≈ 0.087** (4 collar scenarios, r_OS = 1.36–2.26, growth k^{0.61}–k^{0.75}). The worst k is the crossover k ≈ 1e3–2e3. At k = 26 itself the e-block drops from 4.68e3 to ≈ 3.3e2. **Adopt 1.56e3** (vs 4.68e3; ×3.0). | formula PROVED; number INDICATIVE |
| 7 | New ‖A‖ (non-wall blocks), Lip, target | E = 1.56e3, B = 1.12e3–1.15e3 → σ* = 1.36–1.39, **Lip(σ*) = 506–511, L₀E² + L₁BE = 1.23e9–1.24e9, target 4.0e-10–4.1e-10** (was 6.2e-11). | arithmetic PROVED; inputs INDICATIVE |
| 8 | Wall block | **The wall requirement does not change. The e-gain is realised only if the wall block drops below E.** While the wall block W_blk ≥ E binds, the best σ is W_blk/B, and the target is 1/(2(L₀ + L₁B/W_blk)W_blk²), **independent of E**: 4.9e-12 at W_blk = 1.8e4 and 1.0e-12 at 3.9e4. The wall is now 12–25× the non-wall level (it was 4–8×). **Under current X the wall block must meet the same numbers as before** (θ unchanged at 0.087–0.089, so its Hölder-datum entries are unchanged). | PROVED (σ algebra), INDICATIVE inputs | **[RC-28: change ~+2%]**
| 9 | Restructured X (optional) | If the Hölder e-slot stops at K_max (the energy-tail option D1 of v10), the k → ∞ floor disappears: **e ≈ 2.8e2 (K_max ≤ 100), ≈ 3.4e2–4.3e2 (K_max = 300)**, with θ lowered to 0.04–0.067. This **raises** the b row (100/θ → 1.5e3–2.0e3) and **scales every wall-block entry on a Hölder datum by 0.089/θ ≈ 1.3–2.1**, so that option makes the wall budget worse. | INDICATIVE; OPEN (depends on D1) |
| 10 | Remaining OPEN | (i) the 𝓜¹ collar functional computed directly (31 List I #3; it does not move the answer in #6, only the crossover k); (ii) the r = 1 data extension at sup level (§5 R6); (iii) the floor lever: a sharp C^α constant for the Leray projector in place of C_R,αE_α = 345.6. | OPEN |

**One-line conclusion.** The velocity route removes the k = 26 CZ Hölder entries completely. The e-block then falls to the large-k CZ floor, **4.68e3 → ≈ 1.56e3**, and the non-wall target rises from 6.2e-11 to ≈ 4.0e-10. Nothing is gained in the NK closure until the wall block is below ≈ 1.6e3; the working target stays **1e-12**.

---

## 1. What the norm requires [PROVED]

From 18 §2 (the adopted slot table; 15's convention "X = max of seminorms, Y = sum of rows"):
- **X, k ≠ 0.**
  - e = Σρ^{|k|}|k|(sup_D W|u_k| + θ_H[Wu_k]_α), with weight ϖ⁰ up to r = 100;
  - d½ = sup ϖW|k|^{1/2}|ω_k| (sup only);
  - b = sup ϖ²W|∇ω_k| (sup only).
- **X, k = 0.** e₀ = sup ϖW|ω₀| + θ_H[ϖ^{1+α}Wω₀]_α. This is the only ω-Hölder seminorm in X, and it is not in the k ≠ 0 e-block.
- **Y1 (the G slot).** sup ϖW²|G| + θ_H[ϖ^{1+α}W²G]_α.

So the k ≠ 0 e-block needs **only a Hölder seminorm of W|k|u_k**. No ω-Hölder is required, and the velocity route applies without restriction.

The [·] datum is still part of the Y norm. The velocity route simply does not use it: its h and b′ entries are zero, not merely small.

The velocity datum is as in 31 §2.1. F = (−G₂, G₁), curl F = ∇·G, and u = 𝔾^O_k ∗ F. Here 𝔾^O_k is the Leray-projected e₁-Oseen resolvent, with symbol ℙ̂(ξ)/(λ + iξ₁ + ν|ξ|²) and λ = ikΩ. The model is 𝓜¹ by 31 §1 (A8).

## 2. The interior velocity bound [PROVED]

**Lemma 2.1 (weights).** For y ∈ D (|y| ≥ 1) and z = x − y:
- W(x) ≤ W(y)·W(z), where W(z)² = (1+|z|)(1+|z|−z₁);
- W(y)² ≥ 2.

*Proof.* |x| ≤ |y| + |z| and s(x) := |x| − x₁ is subadditive, and (1 + a + b) ≤ (1 + a)(1 + b) for a, b ≥ 0. The minimum of (1+|y|)(1+|y|−y₁) over |y| ≥ 1 is 2, at y = (1, 0). ∎

So for interior data (ϖ = 1, |F(y)| ≤ s/W(y)²) we have W(x)|F(y)| ≤ s·W(z)/√2. The weight W(z) is **direction-resolved**: it is small in the Oseen wake z₁ > 0, where 𝔾^O is concentrated. This is where the drift costs least.

**Lemma 2.2 (segments).** If |x|, |x′| ≥ 1 and |x − x′| ≤ 1, the segment [x, x′] stays in |ξ| ≥ √3/2. On |ξ| ≥ ½,
  |∇ ln W| ≤ ½(1/(1+|ξ|) + 1/√(2|ξ|)),
which is ≤ 0.648 on the segment. Hence |W(x)/W(x′) − 1| ≤ e^{0.648δ} − 1 ≤ 0.912·δ^α for δ ≤ 1.

*Proof.* The first claim is elementary geometry. For the gradient, ∇ ln W = ½(e_r/(1+r) + ∇s/(1+s)), with |∇s| = 2 sin(φ/2). The quantity 2u/(1 + 2ru²) is maximised at u = (2r)^{−1/2}, and that point lies in [0, 1] when r ≥ ½. Finally, (e^{cδ} − 1)/δ^α is increasing in δ. ∎

The parametrix u is defined on ℝ², so the straight segment may be used even where it enters the disc.

**Proposition 2.3 (interior Hölder, velocity route).** Let x, x′ lie in r ≤ 99, with δ = |x − x′| ≤ 1 and interior data. Then

  |W(x)|k|u(x) − W(x′)|k|u(x′)| ≤ s·E_D(δ) + 0.912δ^α·sup W|k||u|,

where

  E_D(δ) := sup_{|v|=1} ∫ |k||𝔾^O(z + δv) − 𝔾^O(z)|_F W(z)/√2 dz.

Hence [W|k|u]_α,int ≤ E_int·s + 0.912·sup W|k||u|, with E_int := sup_{δ≤1} E_D(δ)/δ^α.

*Proof.* Write W(x)k u(x) − W(x′)k u(x′) = W(x)k[u(x) − u(x′)] + (W(x)/W(x′) − 1)·W(x′)k u(x′).
- The first term is W(x)∫k[𝔾(x−y) − 𝔾(x′−y)]F(y)dy. Apply Lemma 2.1 with z = x − y, so that x′ − y = z + (x′ − x).
- The second term is Lemma 2.2.
- The Frobenius norm dominates the operator norm on ℂ², and |F| = |G|. ∎

**Sup datum.** For sup W|k||u| we keep the CZ sup entries a·s + b′·H (24 §2.2). The Hölder output then reads (E_int + 0.912a)s + 0.912b′H.

**Collar-sourced data** (ϖ < 1) enter pairs in r ≤ 99 only through 31's reflected functional Γ_∇(t ≥ 1), which is part of the collar path-lemma bound (31 §2.2 uses Γ̂ on (0, 3]). That is carried in the collar region below. See R4.

**Proposition 2.4 (region-wise min).** The seminorm is a sup over pairs. Split the pairs into those with both points in r ≤ 99 ("interior") and those with at least one point in the collar (31 §2.2). For each class, each route (velocity, CZ) gives a valid bound of the form output ≤ K·(s + θH). Since sup min ≤ min sup,

  e_G(k, θ) ≤ max_{class} min(V_class(k, θ), CZ(k, θ)),

where:
- V_int = max(a + θ(E_int + 0.912a), b′/θ + 0.912b′);
- V_col = max(a + θ(E_col + 0.121a), b′/θ + 0.121b′) (the 0.121 is 31's collar W-variation);
- CZ = max(a + θc, b′/θ + h).

Also e-block = max(sup_k e_G, f→e, m→e), with one θ for all k (15's X has a single θ_H). ∎

**Proposition 2.5 (the k → ∞ floor).** For fixed Ω, sup_{s ≤ 1} [W|k|u_k]_α → ∞ as |k| → ∞: the velocity route cannot hold uniformly in k. The CZ entries converge to (a∞, b′∞, c∞, h∞) with M₀^W, M₀^{W²} → M∞ = ∫₀^∞|K₀(e^{iπ/4}ρ)|ρdρ = 1.7386. Therefore, on the current X,

  e-block ≥ lim_k min(V, CZ) = min_θ max(a∞ + θc∞, b′∞/θ + h∞),

as a bound obtainable by these two routes.

*Proof.* |k|𝔾̂_k(ξ) = |k|ℙ̂/(ikΩ + iξ₁ + ν|ξ|²) → ℙ̂/(iΩ) pointwise, and boundedly on compact ξ-sets. If the velocity-route bound stayed bounded along a sequence of k, the limit would give ‖ℙ‖_{L^∞→C^α} < ∞. That is false: ℙ is not even bounded L^∞ → L^∞.

For the masses, λ∫|𝒢| = ∫|K₀(√i ρ)|ρ dρ after scaling r = ρ/|κ|. The e^{x₁/2ν} factor and W → 1 converge on the shrinking support. ∎

- Numbers: a∞ = 70.2, b′∞ = 5.52, c∞ = 1.603e4, h∞ = 1431, giving **1.49e3 at θ = 0.089**.
- The floor comes from the generic CZ Hölder constant C_R,αE_α = 61.10 × 5.657 = 345.6 in h. It is a property of the bound, not of ℙ.

## 3. Numbers [INDICATIVE]

### 3.1 The 𝓜¹ velocity tensor (eblock_vel_kernel.py)
- **Exact split.** 𝔾^O = 𝔾^S + D, where 𝔾^S = 𝒢I − λ⁻¹∇²h in closed form (24 §1.2; K₀, K₁ of κr, κ = √(λ/ν)), and D̂ = ℙ̂[1/(λ + iξ₁ + ν|ξ|²) − 1/(λ + ν|ξ|²)] = O(|ξ|⁻³).
- **Computing D.** D is obtained by FFT on [−L, L]², N = 2048, L = min(7, max(1.5, 1 + 16/κ_w)), where κ_w = Re q − 1/(2ν) is the wake decay. A smooth filter exp(−(|ξ|/0.6ξ_N)⁸) removes the Nyquist ringing of the |ξ|⁻³ tail. Without it, a ring error ∝ h²/(ν²r) appeared; this was diagnosed and fixed.
- **Checks.**
  - The scalar Oseen kernel via the same FFT difference matches e^{z₁/2ν}K₀(qr)/(2πν) to ≤ 6e-4 (relative sup).
  - The far field |k||∇𝔾^O| at r = L − 1 is 1.01–1.02 × (4/2π)/(Ωr³), the leading ∇³ln r term.
  - The S-model mass ∫_{r<6}|k||∇𝔾^S|W_b = 223, against 31's exact radial 220.
  - The O/S mass ratio is 1.49 (31's FFT estimate was 1.36).
  - k = 1000 at N = 2048 and N = 3072 gives identical E_int (173.8).
- **Functional.** Differences are taken over integer grid shifts in 5 directions (±e₁, e₂, (±1, 1); the z₂ ↦ −z₂ symmetry covers the rest), with δ ∈ [h, 1] on a geometric grid. The far tail r ≥ L − 1 is bounded by δ·T₁, with T₁ = ∫(4/2π)(Ωr³)⁻¹W_b/√2·2πr dr·(1 + 1/(|λ|(L−1))) = 35–72.

### 3.2 Interior E_int (Ω = 0.42)

| k | 26 | 100 | 400 | 1000 |
|---|---|---|---|---|
| E_int, 𝓜¹, weight W(z)/√2 | **99.2** (δ* = 0.19) | 104.1 (0.073) | 137.4 (0.032) | 173.8 (0.018) |
| E_int, S | 72.9 | 95.0 | 134.1 | 172.0 |
| 𝓜¹ with W_b and no 1/√2 | 163.1 | — | — | — |
| ℓ_k = √(ν/kΩ) | 0.053 | 0.027 | 0.014 | 0.0086 |

- The maximiser is δ* ≈ 2–4ℓ_k in the e₁ direction.
- The drift matters only at k = 26 (+36%). By k = 400 the O and S values agree to 2%.
- **Ω = 0.52, k = 26: 78.8** (S 60.7). This is monotone in Ω, as for the masses (31 §1.4).

### 3.3 CZ entries vs k (eblock_vel_cz.py; reproduces 31's k = 26 row exactly: a = 195.0, c = 5.027e4, h = 4486, e = 4680)

| k | M₀^W | M₀^{W²} | a | b′ | c | h | CZ e (own θ*) |
|---|---|---|---|---|---|---|---|
| 26 | 4.504 | 5.451 | 195.0 | 17.31 | 5.03e4 | 4486 | 4680 |
| 100 | 2.297 | 2.431 | 94.6 | 7.72 | 2.24e4 | 2001 | 2088 |
| 400 | 1.889 | 1.940 | 77.0 | 6.16 | 1.79e4 | 1596 | 1666 |
| 1000 | 1.809 | 1.841 | 73.5 | 5.84 | 1.70e4 | 1515 | 1581 |
| ∞ | 1.7386 | 1.7386 | 70.2 | 5.52 | 1.60e4 | 1431 | **1493** |

### 3.4 Assembly (eblock_vel_assemble.py)
The collar input is E_col(k) = r_OS × 31's circle E_H (840 at k = 26, 1900 at k = 100), with power-law growth beyond. The interior input is §3.2, extrapolated as k^{3/8} beyond 1000. The other slots are f→e = 171 and m→e = 10.7(1 + 1.71θ), at k = 26 and Ω = 0.42.

| scenario | e-block | θ | worst k |
|---|---|---|---|
| **A (current X), r_OS = 1.36, k^{0.61}** | 1552 | 0.088 | 2259 |
| **A, r_OS = 1.49, k^{0.61}** | **1557** | 0.087 | 1981 |
| A, r_OS = 2.26 (31's 1.9e3 cap), k^{0.61} | 1580 | 0.085 | 1074 |
| A, r_OS = 1.49, k^{0.75} | 1576 | 0.086 | 1172 |
| B: K_max = 300 | 342–428 (381 at k^{0.75}) | 0.042–0.053 | 26 or 289 |
| B: K_max = 100 | 274–330 | 0.055–0.067 | 26 / 97 |
| B: K_max = 30 | 274–309 | 0.059–0.067 | 26 |

- Under A the answer is pinned between the floor 1.49e3 and ≈ 1.58e3 **whatever the collar 𝓜¹ number turns out to be**. That number only moves the crossover k.
- **At k = 26 alone**, V_col = max(195(1 + 0.121θ) + θ·1.25e3, 17.3/θ + 2.1) = **≈ 3.3e2** at θ = 0.087, against 4.68e3 by CZ. The k = 26 entries are no longer binding anywhere. **[RC-28: 3.1e2]**

## 4. Effect on ‖A‖, Lip, the target and the wall budget [arithmetic PROVED; inputs INDICATIVE]

In the table below, A-rows are under the current X and the last row is the restructured X (option B, K_max ≤ 300). B is the b row, max(739, 100/θ).

| case | E | B | σ* = E/B | Lip(σ*) | L₀E² + L₁BE | target 1/(2(L₀E² + L₁BE)) |
|---|---|---|---|---|---|---|
| 31 (CZ, Ω = 0.42) | 4.68e3 | 1.12e3 | 4.18 | 368.3 | 8.07e9 | 6.2e-11 |
| **43, current X** | **1.56e3** | 1.12e3 | 1.39 | **506** | 1.23e9 | **4.1e-10** |
| 43, current X, B at θ = 0.087 | 1.56e3 | 1.15e3 | 1.36 | 511 | 1.24e9 | 4.0e-10 |
| 43, K_max = 300 (θ = 0.051) | 3.6e2 | 1.96e3 | 0.18 | 1885 | 2.4e8 | 2.1e-9 |

**Wall block (1.8e4–3.9e4, v8 List I #2).** ‖A‖ = max(E, σB, W_blk). While W_blk ≥ max(E, σB), the minimiser of Lip(σ)·‖A‖² takes σ up to W_blk/B, and the product is (L₀ + L₁B/W_blk)W_blk². The target is then:
- 4.9e-12 at W_blk = 1.8e4;
- 1.0e-12 at W_blk = 3.9e4.

Both are **independent of E**. So:
- **Lower E does not relax or tighten any requirement on the wall block.** Under the current X, θ stays at 0.087–0.089, so the wall block's Hölder-datum entries are unchanged. The wall must meet the same inequalities as before. **[RC-28: change ~+2%]**
- What changes is the reward. Under 31, the wall stopped binding at 4.68e3. Now it must reach ≈ 1.6e3 before the E-gain shows in the target. In that sense the wall "budget" is **3× tighter**: the wall is 12–25× the non-wall level, where it was 4–8×.
- **The restructured X (option B) makes the wall side worse.** θ drops to 0.04–0.067, so every wall entry on a Hölder datum grows by 0.089/θ ≈ 1.3–2.1, and the b row grows to 1.5e3–2.0e3. Adopt B only if D1 moves to the energy tail anyway, and re-derive the wall block at the new θ then.
- If the wall block has a b-row component that scales with σ_b (v8: "b-row wall constants OPEN"), the σ algebra above changes. Flag.

**Working target stays 1e-12.**

## 5. Adversarial self-referee

| # | attack | outcome |
|---|---|---|
| R1 | "The e-slot might need ω-Hölder." | Checked against 18 §2: the only ω-Hölder is e₀ (k = 0). The k ≠ 0 e-slot is velocity Hölder. **Survives (PROVED).** If a later redesign puts [Wω_k]_α into X, the route does not apply to that slot. |
| R2 | "min over routes per k and per region is illegitimate with one θ." | θ is a single number, chosen after the min. Each route gives a bound output ≤ K_route(s + θH) for that pair class, and sup min ≤ min sup. **Survives.** |
| R3 | "Five shift directions do not give sup over v." | True: the sup over v is sampled. The maximiser is always e₁. The kernel is smooth in angle at scale δ ≳ ℓ, so the miss is O(few %). **INDICATIVE.** arb needs angle boxes. |
| R4 | "Interior pairs also see collar data (1/ϖ blow-up)." | These data enter only through the reflected functional of 31 (cancellation 2t′ν₂/t′), which is bounded and carried in the collar class via Γ̂ on (0, 3]. At k = 26, even adding the whole Γ̂(1)·1.5 ≈ 4e2 to E_int leaves the interior below the collar. And in scenario A the result is floor-dominated. **Survives (INDICATIVE).** |
| R5 | "FFT for D: aliasing and ringing." | A ringing ∝ h²/(ν²r) was found and removed by the spectral filter; far-field ratio 1.01, scalar check 6e-4, N-convergence exact at k = 1000. The filter perturbs D only within a few h of 0, where 𝔾^S (exact) dominates by ~100×. **Survives (INDICATIVE).** |
| R6 | "The data extension across r = 1." | The velocity route needs no Hölder of F, so zero extension of G into the disc is admissible **for the e-row**. If A keeps a Piola/Kelvin extension of G (for the b row near the wall, 24 §2.2), E_int picks up that extension's sup factor on the annulus 0.8 < \|y\| < 1 only. **OPEN.** It does not affect scenario A, which is floor-dominated. |
| R7 | "The collar 𝓜¹ number is still a ratio estimate (31 R6)." | Scanned r_OS from 1.36 to 2.26 and growth from k^{0.61} to k^{0.75}: A varies only 1552–1580. **Survives.** It matters for option B (274–428). |
| R8 | "k^{3/8} extrapolation of E_int beyond k = 1000." | Used only to show the interior never needs CZ before k ~ 1e8, while the collar crosses at k ≈ 1e3–2e3. Proposition 2.5 then gives the floor regardless. **Survives.** |
| R9 | "0.912·sup uses the CZ sup (with b′H)." | Yes, explicitly: the b′ contribution appears as the 0.912b′ (interior) and 0.121b′ (collar) terms. **Survives.** |
| R10 | "f→e and m→e were copied from 24 at Ω = 0.45 and rescaled." | Rescaled by M(0.42)/M(0.45)·(0.45/0.42): 171 and 10.7. They are far below 1.5e3. **INDICATIVE, non-binding.** |
| R11 | "The floor 1.49e3 is claimed as a lower bound." | Only as a lower bound for **these two routes**. The true operator's k → ∞ limit is ‖ℙ‖ on C^α_θ/Ω·M∞-type, and C_R,αE_α = 345.6 is generic. A sharp Hölder constant for the Riesz pair (List item 10(iii)) lowers the floor directly. **Wording checked.** |

## 6. Proposed ledger lines (for 02; not edited here)

| leaf | proposed status |
|---|---|
| v8 List I #4 (optional velocity interior route) | **DONE (form PROVED; numbers INDICATIVE).** The e-slot is velocity-Hölder only. Interior 𝓜¹ E_int = 99/104/137/174 (k = 26/100/400/1000). The collar binds within the velocity route. The k → ∞ CZ floor is 1.49e3. **e-block 4.68e3 → 1.56e3 (θ ≈ 0.087)**, Lip 506, non-wall target 4.1e-10. The wall requirement is unchanged; the wall must reach ≲ 1.6e3 for the gain to count. |
| NEW (small) | Sharp C^α constant for ℙ (replaces C_R,αE_α = 345.6); it sets the e-floor directly. |
| NEW (conditional on D1) | If the Hölder e-slot is truncated at K_max, e ≈ 3e2–4e2, but θ drops to ≈ 0.05: redo the wall block and the b row at that θ. |
| carry | 31 List I #3 (the 𝓜¹ collar computed directly); R6 (G extension at sup level). |
