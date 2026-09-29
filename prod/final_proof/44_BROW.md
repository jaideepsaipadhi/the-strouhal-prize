# 44 — Wall block, b row: per-output-radius angular kernels, harmonic Laplace part, Piola-shell split

2026-09-28. Re = 65, ν = 2/65, Ω ∈ [0.42, 0.52], α = ¾, θ* = 0.0893 (31). Labels PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE / OPEN as in 39.
Inputs: 39 (all, with its RC-28 box), 30 §7, 24 §1.6/§2.2/§3, 47 (§0, §1, §3, §6, §7 and its RC-28 box), 02 v10–v15, REFEREE_LOG "2026-09-28 referee of 39–40".
Addresses 02 v12 OPEN (a)–(e) on the wall-block b row. **02 was not edited. No other proof file was edited.**

**Scripts** (all in `scripts/`, float unless stated; the sandbox is a shared 2-core box at load 10–12, so wall times are 2–3× nominal):

| script | what | log(s) | time |
|---|---|---|---|
| `brow_l1.py Ω k₁,k₂ NP slots epsfac r_e-list thin` | **the adopted route (§2–§3)**: per-output-radius angular kernels, harmonic Laplace part, weighted Young, P2 shell, localized n = 0 | `brow_l1_a.log` (k 26, 3000 @NP 1024), `_b.log` (287, 1000 @1024), `_d.log` (1000 @2048), `_c.log` (3000 @2048), `_e.log` (3000 @4096), `_f_eps4.log` (287, eps ×4), `_26_512.log`, `_287.log`, `_t256.log` (earlier code: no Lemma A0, narrower N_c list; superseded) | 4–9 min per k |
| `brow_l1_check.py` | (1) kernel assembly (mirror rule) vs direct mode sum; (2) weighted-Young bound vs direct gradient for random/adversarial data | `brow_l1_check.log` | 1 min |
| `brow_eps_check.py` | test of the tail extrapolation \|A_n − M_n\| ≤ ε₀(N)(N/n)env_n up to n = 16N | `brow_eps_check.log` | 2 min |
| `brow_cz.py Ω k NP` | intermediate route (harmonic Laplace part + Wiener weights c_n and Parseval for the remainder): kept for the §3.1 comparison | `brow_cz_042*.log`, `brow_cz_052*.log` | 1–2 min per k |
| `brow_cz_check.py` | end-to-end check of brow_cz on band data | `brow_cz_check.log` | 1 min |
| `brow_c01.py [Ω]` | Lemma C (n = 0, 1 weights) in **arb** | `brow_c01.log` | 5 s |
| `brow_bint.py Ω` | 24 App. A interior b row, re-run at Ω | `brow_bint_042.log`, `brow_bint_052.log` | 1–2 min |
| `brow_target.py b_m b_G` | σ*/target arithmetic (24 §3) | stdout | 1 s |

## 0. Summary

**Framework under 47 (option E).** The wall-layer b row survives only where the sup parametrix with the Bessel wall layer is still used on D (§1):
- **E(i)** (level-3 spatial tail, sup-GP time tail kept): the layer acts in the GP rows **|k| ≥ K_GP (287…680, 46)**, so the b row is needed for k ≥ K_GP and uniformly in k.
- **E(ii)** (energy time tail GP-E): the layer leaves D and the wall b row is **not needed** (47 §6). GP-E is INDICATIVE (RC-28 C9).

The definitions of the b slot (b = Σρ^{|k|}sup ϖ²W|∇ω_k|), of the data slots G/m/f and of the σ_b bookkeeping (24 §3) are unchanged by 47 (47 §7: "the existing L₀ + L₁/σ is unchanged"; the sup slots stay on J ⊕ exterior ⊕ collar ⊕ time tail). Everything below is therefore stated per harmonic k, in 39's convention, and reported on k ∈ [26, 3000] (k ≥ 287 is the E(i) range). Because every wall-block quantity depends on (k, Ω) only through s = √(|k|Ω/ν), Ω-coverage is the same as s-coverage (§4).

| # | item | result | status |
|---|---|---|---|
| **N** | **New b-row route** (§2): ∇ω_l = ∇U₁ + R. U₁ = harmonic Laplace-limit part (maximum principle + zero-mean Hölder kernel at r = 1). R = remainder, bounded **per output radius r_e by the exact angular kernel** K_{r_e,ρ}(φ) against the pointwise sup datum (weighted Young), instead of 39's Wiener weights c_n = sup_{r_e} and Parseval | Theorem B | PROVED (formula); numbers INDICATIVE |
| **R** | **b(G) = 319 / 345 / 356 / 363** and **b(m) = 806 / 630 / 640 / 638** at k = 26 / 287 / 1000 / 3000 (converged NP ≥ 16s) | against 39's 1.67e4–1.81e4 (G) and 7.1e4–7.6e4 (m): **×46–52 (G), ×94–115 (m)** | INDICATIVE |
| (a) | m-slot extension constant | **CLOSED as a b-row issue.** Lemma P2 splits the Piola shell datum into a part with sup constant 1 at the wall (not 7) plus a radial difference controlled by H·(ρ⁻² − ρ⁻¹)^α. The crude 19.5 no longer appears. At the new route the shell's Hölder charge is ≤ 5% of b(m); crude vs sharp angular constant changes b by < 0.2% (brow_cz: 3213 vs 3218) | PROVED (Lemma P2); INDICATIVE numbers |
| (b) | B_int at Ω = 0.42 | **1.13e3** (0.42), 1.08e3 (0.52), 1.12e3 (0.45). Worst end 0.42: **B_int = 1.13e3** | INDICATIVE (24's route, float) — CLOSED |
| (c) | k-uniformity | b is flat on k ∈ [26, 3000] once NP ≥ 16s (G 319–363, m 630–806); at smaller NP the n > NP tail bound inflates it (G 791 → 473 → 363, m 1383 → 829 → 638 at NP 1024/2048/4096). A scaling argument (§4) gives a finite s → ∞ limit of the Young part. **Uniformity in s is NOT proved** | INDICATIVE / OPEN (reduced) |
| (d) | b(G) optimum at the N_c = 512 scan edge | **Superseded.** The new route chooses the taper N_c per (r_e, ρ) from 2^{j₀−3}…2^{j₀+5} (2^{j₀} ≈ s). Near the wall (\|ρ−1\| < 1e-3) the median choice is 8–128, inside the scan. Every choice gives a valid bound | CLOSED |
| (e) | n = 0, 1 weights not covered by L5 | **Lemma C: c₀ ≤ √6·s·K₁(s/√2)/\|K₀(κ₀)\|, c₁ ≤ √6[sK₀(s/√2) + 2K₁(s/√2)]/\|K₁(κ₀)\|**, evaluated in arb (`brow_c01.py`): c₀ ≤ 56.65 / 184.1 / 591.3 at k = 26 / 287 / 3000 (float sups 47.0 / 154.2 / 496.5, ratio ≤ 1.23). The new route uses c₀ only (n = 0 term; the arb value is used), and no c₁ at all (the n = 1 gradient enters through the exact per-r_e kernel) | PROVED; C-R values |
| ref-7 | m-slot \|k\| absorption | F = ik(m₂, −m₁)_ext and the m-norm carries \|k\|, so per unit m-norm \|F\| ≤ S_m/W. No k enters the b row except via s. Consistent with the k-flat values | PROVED |
| **T** | **Target** | B = B_int + b_wall(m): 1.13e3 + 8.1e2 = **1.94e3** → σ* = 2.41, Lip 419, **target 5.4e-11** (31's E = 4.68e3). With 24's near-wall 6.34e3 (still OPEN, not this file): **3.1e-11**. With 43's e-block and 39's d½ wall 2.14e3: 2.0e-10 / 8.6e-11 | arithmetic PROVED; inputs INDICATIVE |

**Bottom line.**
- The wall b row drops from 7.6e4 (m) to **≤ 8.1e2** (≤ 6.4e2 for k ≥ 287), i.e. below B_int = 1.13e3. It no longer binds anything: the b row is now set by the interior (1.13e3) or by 24's OPEN near-wall 6.34e3.
- Valid NK target: **4.5e-12 → 5.4e-11** (×12; ×54 over the working 1e-12). Worst case with 24's near-wall b: 3.1e-11.
- Under E(ii) the item is moot. Under E(i) the remaining gap is a proof of s-uniformity (k ≥ K_GP up to ∞) plus arb.

---

## 1. Which framework applies (47)

- 47 §1: the 15/18 slots (a₀, e₀, e, d½, **b**, …) are kept and applied to J-functions and to the sup components (exterior, collar, time tail). The Y slots (G, m, f with the Y1 norms of 15/18) are unchanged. So the b-row **definition** b = Σρ^{|k|}sup ϖ²W|∇ω_k| (24) and the row norm "max over data slots" (24 l.121) are unchanged.
- 47 §3 item 2 / §6: tail inputs cannot feed the b slot at level 2; that is a separate gap (time-tail b row, RC-28 C9), not the wall block.
- Where the Bessel layer lives. The wall layer is part of the sup parametrix on D (20 §1, 30 §7, 39). Under E the spatial complement on D for |k| < K_GP is the energy tail T with A_tt = L_tt⁻¹, which has no layer. The layer survives only in the sup-GP rows |k| ≥ K_GP (E(i)); under GP-E (E(ii)) it leaves D (47 §6 (ii), "removes the D-interior uses … of the wall b-row"). D1-e decides between them; this file covers E(i), which is the conservative case.
- The σ-bookkeeping is unchanged (47 §4.1 last row): ‖A‖ = max(E, D½, σB), target 1/(2(L₀W² + L₁BW)) with W the σ-independent part, σ* = W/B.
- Consequence for (c): under E(i), the b row is needed for **all k ≥ K_GP**, so s-uniformity (not k ≤ 3000) is the real requirement.

## 2. The route [formulas PROVED]

Notation as 39 §2: layer field ω_l = Σ_n a_n g_{|n|}(r)e^{inθ}, a_n = ∫[A^r_nF̂_{r,n} + A^θ_nF̂_{θ,n}]dρ (Lemma K), n ≠ 0; A_{−n} = (A^r_n, −A^θ_n). b_wall = sup_{r_e≥1}sup_θ W(r_e,θ)|∇ω_l(r_e,θ)| per unit data norm (S + θH).

### 2.1 Lemma M (Laplace-limit kernel) [formula PROVED; remainder INDICATIVE]
For m = |n|, sg = sign n:
- ρ < 1: M_n(ρ) = (1, −i·sg)·ρ^m/(2ν);
- ρ > 1: M_n(ρ) = ([2ρ² − 1 − m(ρ² − 1)], −i·sg[1 + m(ρ² − 1)])·ρ^{−m}/(2ν).

*Derivation.* Leading order of Lemma K as |κ₀|/n → 0 with ρ fixed: IK_n = 1/(2n)(1 + O(s²/n²)); (zI′_n/I_n)(κ₀ρ) = n + O(s²/n); g_n = ρ^{−n}(1 + κ₀²(ρ² − 1)/(4(n − 1)) + O(s⁴/n²)); R_n = 2(n − 1)(1 + O(s²/n²)); λ = νκ₀². Hence the trace part → (−ρ^{−n}, −i·sg·ρ^{−n})/(2ν) and the Dirichlet part → (ρ^{−n}[2ρ² − n(ρ² − 1)], −i·sg·n(ρ² − 1)ρ^{−n})/(2ν). The two sides agree at ρ = 1 (both (1, −i·sg)/(2ν)). M does not depend on s.
*Remainder used for n > N:* |A_n − M_n| ≤ 2ε₀(N)(N/n)env_n, env_n = |M|-envelope, ε₀(N) = max relative error on the last 8 exact modes. `brow_eps_check.py` (n up to 16N, 8 radii, k = 26/287/3000): the ratio (actual)/(ε₀N/n) is ≤ 1.37 whenever N ≥ 4s, and up to 26 in the pre-asymptotic case N ≲ s (only at \|ρ − 1\| ≥ 0.1, where x^N ≤ e^{−80}·… makes the tail irrelevant). The factor 2 is a safety factor; eps ×4 raises b by 8% (§3.3). **A proved remainder bound (the O(s²/n) terms above made explicit) is OPEN; it is the only non-closed-form ingredient of the tails.**

### 2.2 Split
Take a taper χ_n = 1 − e^{−|n|/N_c} (N_c free per (r_e, ρ); N_c = ∞ means χ = 0) and a^L_n = ∫χ_nM_n·F̂_n dρ. Then

  ω_l = U₁ + Σ_n [a_ng_{|n|} − a^L_n r^{−|n|}]e^{inθ},  U₁ := Σ_{n≠0} a^L_n r^{−|n|}e^{inθ}.

U₁ is harmonic in r > 1 and has no n = 0 mode. The second sum is R.

### 2.3 Lemma MP [PROVED]
If U is harmonic in |z| > 1, U = Σ_{n≠0}c_nr^{−|n|}e^{inθ}, and ∇U extends continuously to |z| = 1, then sup_{r≥1}W|∇U| ≤ √6·sup_θ|∇U(1,θ)|.
*Proof.* f = ∂ₓU − i∂ᵧU is holomorphic in |z| > 1 and O(z^{−2}) at ∞. So zf is holomorphic up to ∞ (value 0), and |zf| ≤ max_{|z|=1}|f| by the maximum principle. With W ≤ √6·r on r ≥ 1 (39 L5) the claim follows. For continuity at |z| = 1 apply this on |z| ≥ 1 + ε and let ε → 0; the r_e = 1 + ε kernels below are Abel means of the r_e = 1 kernel, and the ε → 0 limit of the cost is the r_e = 1 cost by dominated convergence. ∎

### 2.4 Lemma U (Hölder charge of U₁) [PROVED]
∇U₁(1,θ₀) = ∫dρ∫K^L_ρ(φ)F(ρ,θ₀ − φ)dφ/2π with the 2×2 kernel
- rr: Σ_m(−am + bm²)x^m·2cos mφ, tt: Σ_m(m + bm²)x^m·2cos mφ,
- rt: −2Σ_m(m + bm²)x^m sin mφ, tr: −2Σ_m(am − bm²)x^m sin mφ,

times 1/(2ν), where (x, a, b) = (ρ, 1, 0) for ρ < 1 and (1/ρ, 2ρ² − 1, ρ² − 1) for ρ > 1, and each x^m carries the taper factor (x^m − (xe^{−1/N_c})^m). The sums are closed forms in z = xe^{iφ} (Σmz^m = z/(1−z)², Σm²z^m = z(1+z)/(1−z)³). K^L has zero mean (no n = 0), so

  |∇U₁(1,θ₀)| ≤ ∫h(ρ)·∫‖K^L_ρ(φ)‖_op|φ|^α dφ/2π dρ,

with h(ρ) the tangential C^α seminorm (vector, in angle) of the polar components of F(ρ,·) — exactly 39 §4's profiles. This is the CZ step done in physical angle: no Bernstein, no B_α, no sup_n. Combined with MP it gives the factor √6. ∎

### 2.5 Lemma Y (per-output-radius remainder) [PROVED]
For fixed r_e ≥ 1, ∇R(r_e,θ) = ∫dρ (K_{r_e,ρ} ∗ F(ρ,·))(θ) with

  K_{r_e,ρ}(φ) = Σ_{0<|n|} C_ne^{inφ},  C_n = ∇_n g_{|n|}(r_e) ⊗ A_n(ρ) − χ_n∇_n(r_e^{−|n|}) ⊗ M_n(ρ),

∇_n f := (f′, inf/r_e), and C_{−n} = diag(1,−1)C_n diag(1,−1) (from A_{−n} = (A^r_n, −A^θ_n) and ∇_{−n} = (f′, −inf/r_e)). For |n| ≤ N the C_n are exact; each (r_e, ρ) is charged the cheaper of
- (i) weighted Young: sup_θ W(r_e,θ)∫‖K(φ)‖_op·w_F(ρ, θ − φ)dφ/2π, against the pointwise sup profile |F(ρ,θ)| ≤ S·w_F(ρ,θ) (w_F = ζ/W² for G, 1/W for m outside, Lemma P2 inside);
- (ii) Cauchy–Schwarz: W_max(r_e)(Σ_n‖C_n‖²_F)^{1/2}‖w_F(ρ,·)‖_{L²θ}·S;
- (iii) Hölder (zero mean): W_max(r_e)∫‖K‖_op|φ|^α dφ/2π·h(ρ).

Modes |n| > N: Parseval per circle with the PROVED weight majorants c_n ≤ √6(2n + s²/(n−1)) (39 L5) and c′_n ≤ √6·C′s²/(n−1) (Lemma C′ below), the closed-form sums Σn^jx^{2n} and the §2.1 remainder: exactly brow_cz's tails tA, tB, tC.

The decomposition may depend on r_e (for each r_e, ∇ω_l(r_e,·) = ∇U₁^{(χ)} + ∇R^{(χ)} for every χ, and MP bounds ∇U₁^{(χ)} at every r_e ≥ 1). b = sup_{r_e} max(coef_S, coef_H/θ) + n = 0 term. ∎

Checks (`brow_l1_check.py`, k = 26, N = 256): the FFT kernel reproduces the direct mode-sum gradient to **≤ 6.5e-16** (all 8 (ρ, r_e) cases; this tests the mirror rule and the harmonic subtraction); for random and kernel-aligned data with |F| ≤ w_F the direct sup W|∇| is **0.72–0.99** of the Young bound — the route is sharp per circle.

In every run route (i) carries essentially all of the remainder; (iii) appears only at k = 3000 in the m slot (≈ 8% of the remainder); (ii) is never chosen. **Why this is the gain:** 39 charged mode n the weight c_n = sup_{r_e,θ}W|∇(g_ne^{inθ})| ~ 2√6·n and then summed |a_n| (Wiener). Near the wall the layer gradients of different n add with phases that the Wiener sum ignores; the per-r_e kernel keeps them, and its angular L¹ norm is what a sup datum actually costs.

### 2.6 Lemma C′ [PROVED]
For n > 64, sup_{r≥1}W|∇((g_n − r^{−n})e^{inθ})| ≤ √6·C′·s²/(n − 1), C′ := sup_{n>64}sup_{t≥1}t^{−n/2}(t + n(t − 1)) ≤ 1.2276.
*Proof.* Write g_n = r^{−n}E_n, so g_n − r^{−n} = −D_n = −r^{−n}(1 − E_n), with |E_n| ≤ 1, |1 − E_n| ≤ Q_n ≤ s²(r² − 1)/(2(n − 1)) and |E_n′| ≤ |E_n|s²r/ρ_n, ρ_n ≥ n − 1 (30 W2, 39 L4). Then |D_n′| ≤ nr^{−n−1}Q_n + r^{−n}s²r/(n − 1), and with W ≤ √6r:
W(|D_n′| + n|D_n|/r) ≤ √6r^{−n}[2nQ_n + s²r²/(n − 1)] ≤ √6·s²/(n − 1)·r^{−n}[n(r² − 1) + r²] = √6·s²/(n − 1)·t^{−n/2}(t + n(t − 1)), t = r². ∎
C′ is a one-variable sup, evaluated on a grid in `brow_cz.Cp_const` (float; it tends to 2e^{−1/2} = 1.213 as n → ∞). Making it exact via the closed-form maximiser of t^{−n/2}(t + n(t−1)) is mechanical.

### 2.7 Lemma P2 (m-slot Piola shell) [PROVED]
24 §1.6: m_ext = ζ(3P₁m − 2P₂m) on 0.8 ≤ ρ ≤ 1, P_i m = det(Dφ_i)Dφ_i⁻¹m∘φ_i, φ₁: ρ ↦ R₁ = 1/ρ, φ₂: ρ ↦ R₂ = ρ^{−2}. In the polar frame Dφ₁ = diag(−ρ^{−2}, ρ^{−2}), Dφ₂ = diag(−2ρ^{−3}, ρ^{−3}), so

  3P₁m − 2P₂m = diag(1,−1)·[(3ρ^{−2} − 2ρ^{−3}D)m(R₁,θ) + 2ρ^{−3}D(m(R₁,θ) − m(R₂,θ))],  D = diag(1, 2).

- First term: |3ρ^{−2} − 2ρ^{−3}D| ≤ c_s(ρ) := max(|3ρ^{−2} − 2ρ^{−3}|, |3ρ^{−2} − 4ρ^{−3}|), which is **1 at ρ = 1** (the crude bound 3ρ^{−2} + 4ρ^{−3} is 7). So |first| ≤ c_s S_m/W(R₁,θ).
- Second term: from sup W|m| ≤ S_m, [Wm]_α ≤ H_m and |∂_rW| ≤ 1.71: |m(R₁) − m(R₂)| ≤ H_m(R₂ − R₁)^α/√(1+R₂) + 1.71·S_m(R₂ − R₁)/(√(1+R₁)√(1+R₂)). Both vanish at the wall.
- Angular Hölder profile: triangle over the two Piola terms, each at its reflected radius with 39's exterior profile h_ext(R) (the "sharp" profile). The crude 19.5 (a sup over the whole shell of the Hölder constant of the combination) is not used.

So the shell datum is (sup part with constant 1 at the wall) + (H-part of size (ρ^{−2} − ρ^{−1})^α ≲ (1 − ρ)^α). ∎ This removes most of the old n = 0 m-cost (888 → 155) and the "¾ of b(m) from the shell" of 39 §6.1.

### 2.8 Lemma A0 (localized n = 0) [PROVED]
|a₀| ≤ (s + 2)·sup_{|x|=1}|𝒢F(x)| (30 §7.1) and |G_λ(z)| = |K₀(κ₀|z|)|/(2πν) ≤ K₀(s|z|/√2)/(2πν) (|K₀(w)| ≤ K₀(Re w), integral representation). For a radial sup profile |F(y)| ≤ f(|y|), Graf's addition theorem gives (2π)⁻¹∫₀^{2π}K₀(x|e₁ − y|)dθ = I₀(xρ_<)K₀(xρ_>), so

  |a₀| ≤ (s + 2)∫f(ρ)ρ·I₀(xρ_<)K₀(xρ_>)/ν dρ,  x = s/√2.

The n = 0 contribution is c₀|a₀| with c₀ from Lemma C (arb). 30/39 used sup f over the whole support ×2/(νs²); the localized form uses f near the wall, where P2's H-part vanishes: m-slot n = 0 goes (155 + 22.6·H) instead of (194 + 83.5·H) at k = 26 (and 138 + 5.9·H at k = 3000). ∎

### 2.9 Lemma C (n = 0, 1 weights) [PROVED; values C-R]
With x = s/√2 = Re κ₀: |K_ν(w)| ≤ K_ν(Re w); xK₁(x) and xK₀(x) decrease; W ≤ √6r. Then
c₀ = sup W|g₀′| ≤ √6·sK₁(x)/|K₀(κ₀)|, c₁ = sup W(|g₁′| + |g₁|/r) ≤ √6[sK₀(x) + 2K₁(x)]/|K₁(κ₀)|
(g₁′ = −κ₀[K₀(κ₀r) + K₁(κ₀r)/(κ₀r)]/K₁(κ₀)). arb (`brow_c01.py`, 600 bits):

| k | 3 | 26 | 100 | 287 | 1000 | 3000 |
|---|---|---|---|---|---|---|
| c₀ ≤ | 20.37 | 56.65 | 109.4 | 184.1 | 342.1 | 591.3 |
| c₁ ≤ | 23.47 | 59.53 | 112.2 | 186.9 | 344.9 | 594.0 |
| float sup c₀ / c₁ | 16.6 / 16.8 | 47.0 / 47.1 | 91.4 / 91.4 | 154.2 / 154.2 | 287.1 / 287.1 | 496.6 / 496.6 |

This closes RC-28 #5 for n = 0, 1; n ≥ 2 is 39 L5. ∎

## 3. Numbers [INDICATIVE]

Ω = 0.42, θ* = 0.0893, eps safety ×2, output radii r_e ∈ {1, 1 + 0.3/s, 1.5} (r_e = 1 is the maximiser in every run; the full grid {1, 1+0.02/s, …, 1+3/s, 1.5, 2.5} at k = 26, NP 256 decreases monotonically: 328 → 154 (G)). NP = number of exact modes near the wall; the ρ-grid is 39's (thinned ×2 outside |ρ − 1| < 0.05 where marked).

### 3.1 Main table

| k (s) | NP | b(G): coef_S / coef_H | **b(G)** | b(m, P2): coef_S / coef_H | **b(m)** | n = 0 (G / m) | log |
|---|---|---|---|---|---|---|---|
| 26 (18.8) | 1024 | 319 / 12.5 | **319** | 776 / 72.0 | **806** | 100 / 155 + 22.6H | `_a` |
| 287 (62.6) | 1024 | 345 / 8.1 | **345** | 630 / 54.6 | **630** | 96 / 146 + 13.6H | `_b` |
| 1000 (116.8) | 1024 | 461 / 6.1 | 461 | 823 / 39.9 | 823 | 96 / 141 + 8.8H | `_b` |
| 1000 | 2048 (thin 2) | 356 / 6.1 | **356** | 640 / 37.6 | **640** | | `_d` |
| 3000 (202.4) | 1024 | 791 / 4.7 | 791 | 1383 / 47.1 | 1383 | 95 / 138 + 5.9H | `_a` (tail-limited) |
| 3000 | 2048 (thin 2) | 473 / 4.6 | 473 | 829 / 41.7 | 829 | | `_c` |
| 3000 | 4096 (thin 2) | 363 / 4.6 | **363** | 638 / 40.8 | **638** | | `_e` |

Comparison at the same k:

| k | 39 (Theorem S, Wiener, N_c ≤ 512) G / m | brow_cz (Wiener-weight remainder) G / m(P2) | **44 (brow_l1)** G / m |
|---|---|---|---|
| 26 | 16687 / 76046 | 716 / 2320 | **319 / 806** |
| 287 | 16900 / 72000 | 1141 / 2149 | **345 / 630** |
| 1000 | 17300 / 71000 | 1500 / – | **356 / 640** |
| 3000 | 18050 / 72303 | 1999 / 3807 (Ω 0.52) | **363 / 638** |

(f slot: 39's Parseval b(f) ≤ 293 stands; it is below b(m).)

### 3.2 Where the remaining cost sits
- k = 287, m slot (b = 630, S-bound): n = 0 term 146 (23%); remainder 484 (77%), essentially all by route (i). The H part (54.6: U₁ Hölder + P2 H-part + localized n = 0 H-part 13.6) is not binding.
- Tails n > NP: at r_e = 1.5, where the layer itself is exponentially small, the bound is n = 0 + tails + far part: 165 (G, k = 3000, NP 4096) of which 95 is n = 0, so tails ≲ 70 (≤ 19% of b). At NP ≈ 5s (k = 3000, NP 1024) the same r_e = 1.5 value is 602: the tails then dominate. That is the source of the apparent k-growth at fixed NP.

### 3.3 Sensitivity
- eps safety ×4 instead of ×2 at k = 287 (NP 1024, thin 2): b(G) 345 → 373, b(m) 630 → 677 (+8%; `_f_eps4.log`).
- θ = 0.087 (43's shift): coef_H/θ rises 2.6%; only b(m) at k = 26 is H-bound (806 → 828).
- NP: see the k = 1000, 3000 rows.
- Ω = 0.52: the wall block depends on (k, Ω) only through s, so Ω = 0.52 at k is Ω = 0.42 at k·0.52/0.42. Covered by s-uniformity; the brow_cz 0.52 runs (G 740/1198/2129 at k = 26/287/3000) are the same s-trend.

## 4. k-uniformity [INDICATIVE; OPEN as a proof]

**Numerics.** At converged NP (≥ 16s) b(G) = 319, 345, 356 and b(m) = 806, 630, 640 on k = 26, 287, 1000 (s = 19–117): and at k = 3000 (s = 202, NP 4096) 363 / 638: **flat to ±7% (G), non-increasing (m) over s ∈ [19, 202]**. At fixed NP = 1024 the k = 3000 values are 791 / 1383 and fall with NP (→ 473 / 829 → 363 / 638); what grows is only the |n| > NP tail bound, whose weights are sup over r_e and whose remainder carries the ε₀ extrapolation.

**Mechanism (scaling).** In near-wall variables y = s(ρ − 1), y_e = s(r_e − 1), ψ = sφ, ξ = n/s:
- A_n(ρ) → ν⁻¹𝔄(ξ, y) and ∇_ng_n(r_e) → s·𝔤(ξ, y_e) (flat-wall / Debye limits of the Bessel kernels; the Laplace part M is s-independent);
- K_{r_e,ρ}(φ) = Σ_nC_ne^{inφ} → (s²/ν)𝒦(ψ; y, y_e) (Riemann sum in ξ);
- ∫|K|dφ/2π · dρ → (s²/ν)(1/s)(1/s)∫∫|𝒦|dψdy — s-independent;
- the data weights w_F tend to their wall values.

So the Young part has a finite s → ∞ limit provided the flat-wall remainder kernel 𝒦 (exact minus Laplace part) is integrable in (ψ, y) near the origin. The Laplace part carries the ψ^{−2}-type CZ singularity and is charged separately via Lemma U, whose cost with N_c ∝ s is s-independent. **This is a mechanism, not a proof.** A proof needs (i) the Debye limit with explicit remainders (the same estimates as the Lemma M remainder, §2.1), and (ii) an s-uniform tail bound (per-r_e tail weights).

**What E(i) needs.** k ≥ K_GP (287…680) up to ∞. The computed values cover s ∈ [62.6, 202.4] (k 287–3000 at Ω = 0.42). Interim statement: b_wall ≤ 8.1e2 (m) and ≤ 3.7e2 (G) for 26 ≤ k ≤ 3000, and ≤ 6.4e2 (m) for 287 ≤ k ≤ 3000 (INDICATIVE); the data are consistent with an s → ∞ limit ≈ 3.6e2 (G) / 6.4e2 (m).

## 5. Effect on ‖A‖, σ*, target [arithmetic PROVED; inputs INDICATIVE]

B = max over slots of (interior + wall) ≤ B_int + max(b_G, b_m, b_f), B_int = 1.13e3 (Ω = 0.42; (b)). b_wall := 810 (max over the table at converged NP, k = 26; 640 for k ≥ 287). `python3 brow_target.py 810 363`:

| scenario | W (σ-indep.) | B | σ* | Lip | L₀W² + L₁BW | target |
|---|---|---|---|---|---|---|
| 39 / RC-28 headline (m-slot b 7.63e4) | 4.68e3 | 7.74e4 | 0.060 | 5047 | 1.11e11 | 4.5e-12 |
| **44: B_int + b_wall(m)** | 4.68e3 | **1.94e3** | 2.41 | 419 | 9.17e9 | **5.4e-11** |
| 44 + 24's near-wall 6.34e3 (rescaled ×1.13/1.12; OPEN, not this file) | 4.68e3 | 7.21e3 | 0.65 | 742 | 1.62e10 | **3.1e-11** (worst) |
| 44 with 43's e-block 1.56e3 and 39's d½ wall 2.14e3 (W = 2.14e3) | 2.14e3 | 1.94e3 | 1.10 | 560 | 2.56e9 | 2.0e-10 |
| same, + 24's near-wall | 2.14e3 | 7.21e3 | 0.30 | 1266 | 5.80e9 | 8.6e-11 |
| for reference: 31, no wall b | 4.68e3 | 1.12e3 | 4.18 | 368 | 8.07e9 | 6.2e-11 |

- The wall b row now costs ×1.14 in L₀W² + L₁BW relative to "no wall b" (9.17e9 vs 8.07e9); with the eps ×4 sensitivity (+8%) the target is unchanged at 2 digits. It is no longer the binding wall number.
- **Valid headline: 5.4e-11 (3.1e-11 worst)**, margin **×31–54** over the working 1e-12 (was ×4.3).
- The largest b-row input is now **24's near-wall free b (6.34e3, OPEN)**. It is the same reflected-data E_α issue that P2 fixes for the layer: the Piola/Kelvin combination cancels to constant 1 at the wall. Applying Lemma P2's split to 24 §2.2's near-wall majorant is the natural next item (not done here).

## 6. Self-referee

| # | objection | verdict |
|---|---|---|
| S1 | "Per-r_e decomposition: the split into U₁ and R changes with r_e — is that legitimate?" | Yes. For each r_e the identity ∇ω_l = ∇U₁^{(χ)} + ∇R^{(χ)} holds for every χ, and MP bounds ∇U₁^{(χ)} at all r_e ≥ 1 simultaneously. The bound at r_e uses one χ. A is unchanged. **Survives.** |
| S2 | "sup over r_e ≥ 1 is taken on 3 points." | True; float grid. r_e = 1 is the maximiser in all runs, and the dense grid at k = 26 is monotone. No maximum principle for R (non-harmonic layer). **INDICATIVE, as labelled.** A proof would bound ∂_{r_e} of the Young functional or use a fine grid with a Lipschitz step (mechanical). |
| S3 | "The tail extrapolation |A − M| ≤ ε₀N/n is not proved." | Correct. `brow_eps_check` shows it fails by ≤ 1.37 in the asymptotic range (N ≥ 4s) and badly when N ≲ s; the runs use ×2 and N ≥ 5s near the wall. Sensitivity ×4: §3.3. **OPEN (Lemma M remainder), low leverage.** |
| S4 | "Weighted Young uses the pointwise sup profile, which for G inside the disc is 39's convention |EG| ≤ ζS/W²." | Same convention as 39 R4 (20 §1: E acts on W²G). **Survives, flagged as in 39.** |
| S5 | "Lemma P2 uses |∂_rW| ≤ 1.71 and the angular profile at the reflected radius." | sup_{r≥1}|∂_rW| = 7/(2√6) = 1.43 at (r,θ) = (1,π), → √2 at ∞; 1.71 is conservative. The angular profile: m(R_i,·) at radius R_i in angle has Hölder ≤ R_i^α(H/W + …), which is 39's h_ext(R_i). **Survives.** |
| S6 | "Lemma A0: the (s+2) factor and sup over the circle." | Same as 30 §7.1 (|R₀| ≤ s+2, flux average ≤ sup). Only the L¹ step is sharpened, by Graf's theorem, which is exact for K₀. **Survives.** |
| S7 | "Route (i) at r_e = 1 with ρ → 1: is K integrable?" | For ρ ≠ 1 K is a trig polynomial plus a tail; the Laplace part (which carries the ρ → 1 singularity) is removed into U₁. The remainder's ρ-integral converged in every run (39's grid with 500 geometric points in y ∈ [1e-10, 1e-3]). The dropped |ρ − 1| < 1e-10 cell is < 1e-4 relative (39 R7). **Survives.** |
| S8 | "k-uniformity." | Not proved. Numerically flat once NP ≥ 16s; the k = 3000 excess is a tail artefact that falls with NP. Scaling mechanism in §4. **OPEN (reduced); needed only under E(i).** |
| S9 | "Is the b row still needed under 47?" | Only under E(i), for k ≥ K_GP. Under E(ii) not at all. Stated in §1. **Survives.** |
| S10 | "Float, not arb." | Yes, except Lemma C. The kernels are 39's (FD-checked); the new pieces are FFTs of exact coefficients (checked to 6.5e-16) and closed forms. arb: mechanical except the r_e-sup (S2) and the Lemma M remainder (S3). |
| S11 | "B = B_int + b_wall adds the interior away-from-wall value to the wall value." | As 39 §6.1: sup(f + l) ≤ sup f + sup l; B_int = 1.13e3 is the away-from-wall value, and 24's near-wall 6.34e3 is carried as the worst-case row. **Survives.** |
| S12 | "The b(m) at k = 26 is H-bound (806 = 72/θ)." | Yes; with 43's θ = 0.087 it becomes 828, B = 1.96e3, target still 5.4e-11. For k ≥ 287 (the E(i) range) b(m) ≤ 640 is S-bound. |

## 7. Proposed ledger lines (for 02; not edited here)
- **Wall b row (39 OPEN): REDUCED ×94–115 (44, INDICATIVE).** New route: harmonic Laplace part by maximum principle + zero-mean Hölder kernel; remainder by the exact per-output-radius angular kernel (weighted Young); Piola shell split (Lemma P2); localized n = 0 (Lemma A0). b_wall ≤ 3.7e2 (G), ≤ 8.1e2 (m) for 26 ≤ k ≤ 3000, ≤ 6.4e2 (m) for k ≥ 287 (m was 7.6e4).
- (a) m-shell constant: CLOSED (not needed; Lemma P2). (b) B_int(0.42) = 1.13e3: CLOSED. (d) scan edge: CLOSED (superseded). (e) n = 0, 1 weights: CLOSED (Lemma C, arb). ref-7 (|k| absorption): CLOSED.
- **Target: 4.5e-12 → 5.4e-11** (worst 3.1e-11 with 24's near-wall 6.34e3). Margin over 1e-12: ×31–54.
- **Framework:** under 47 the wall b row is needed only in E(i) (GP rows k ≥ K_GP); moot under E(ii).
- **OPEN:** s-uniformity proof (needed under E(i)); the Lemma M remainder; r_e-sup; arb for brow_l1. **New top b-row item: 24's near-wall 6.34e3** (apply the P2 split).
