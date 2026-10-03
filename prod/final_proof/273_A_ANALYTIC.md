# 273 — Group A analytic closers: C_g finiteness (truncated weight) + application region; G_V / T certified (arb); c₀ = 0 by pressure class; H1 written; E₀ remainder structure

Inputs: 237 §3 + Ref.; 246 §§1–2; 248 §4.2; 256 §§1–2 + Referee R2–R5; 257 §§1–2 + Referee R1–R3; 232 §2 (Lemma G, c_ρ); A_ROUND4 l.2182 (X_k rows).
ν = 2/65, a = 16.25, β = 13, R₀ ∈ {200, 300}, D ∈ [1.36, 1.47]. C² cut: not involved (the cell cutoffs are analysis devices, sin² ramps).
Script `scripts/a257/cg273_arb.py` (python-flint arb, 64 bit, single thread, ≈4 min per cell at 300×1200). Run log `scripts/a257/arb273_300.log`:
`OMP_NUM_THREADS=1 python3 cg273_arb.py Lb hf ρ fb fy 13 1 τ 300 1200`.

## 0. Summary
| # | item | status | key number |
|---|---|---|---|
| 1a | M < ∞ in the absorption (257 R1): truncated weight e^{β min(d,L)}, L → ∞ | **PROVED** (same weight inequality holds for d_L; qualitative sup\|∇k\| < ∞ from W^{2,p} interior estimates) | the bound is L-uniform, so it is unchanged |
| 1b | C_g application region | **CLOSED**: C_g is used only at points with x_p ≥ 0 ⇒ τ = 1 − x_p/r_p ≤ 1. The τ = 2 cell (T = 457) is used only by Lemma V′ (G_V), which is a separate estimate with its own certified constant | — |
| 1c | T certified (arb upper Darboux sums) | **CLOSED (rigorous)** | τ = 0: **T ≤ 272.1**; τ = 1: **T ≤ 334.9** (δ̄ = 0.2, Ω = 0.5). C_g-eq 7.70 / **9.48 ≤ 10** (237 budget holds). **ln B < 64.15 / 64.04** (+0.81 with arb E_max) |
| 2 | G_V rigorous | **CLOSED (rigorous)** constant; inputs C_V, S_V, δ̄ unchanged (REDUCED) | \|∇Ω̄\| ≤ (**315.1**·C_V + **3.676**·S_V)e^{−13d} (IND was 282.7 / 3.43) |
| 3 | c₀ = 0 (256 R3) | **PROVED**: the exterior harmonic pressure class (∇p_h ∈ L²) excludes log r; the Neumann compatibility is automatic for div-free v; ℓ₀ is R-independent | c₀ ≡ 0 on the admissible class; no border unknown |
| 4 | H1 (Hölder T) for Lemma DL | **CLOSED** from X rows (a₀, e₀; k ≠ 0: Ŵ\|u_k\|, \|k\|Ŵ³\|ω_k\|), explicit C^{1/2} constants; the k-sum is finite for the finite-harmonic ball (ℓ²-summable rows otherwise: to check against the X-norm definition) | W(z)[v]_{C^{1/2}} ≤ c₁(4a₀ + 9e₀) = 6.95a₀ + 15.63e₀ |
| 5 | E₀ remainder: rigorous structure with POD rows | **REDUCED → POD** (formula exact; kernel integrals rigorous; rows POD) | E₀ ≤ 1.38048·F_tr + 5.70088·SR_η + T_∞ + 0.241971·T₁ (panel form §5) |

## 1. C_g: finiteness of M, and where C_g is applied

### 1.1 Truncated-weight lemma. Status **PROVED**
Setting as 257 §1.2: on a region P, L₀k = f − δ·∇k − iΩk, |k| ≤ Ke^{−βd}, |f| ≤ Se^{−βd}, sup|δ| ≤ δ̄ on the cells, δ̄I₃ < 1.
ψ(z) := a_y|z_y| + τ·max(0, −z_x), w = e^{βψ}.

**(W) weight inequality.** For p ∈ P, q = p − z in the cell of p, and every L ∈ (0, ∞], with d_L := min(d, L):
  d_L(p) − d_L(q) ≤ (d(p) − d(q))₊ ≤ ψ(z).
- Second inequality: d convex ⇒ d(p) − d(q) ≤ ∇d(p)·z. ∂ₓd(p) ∈ [−τ, 0] ⇒ ∂ₓd(p)z_x ≤ τ(−z_x)₊, and |∂_yd(p)| ≤ a_y. Also ψ ≥ 0.
- First inequality: if d(p) ≤ L, then d_L(p) − d_L(q) = d(p) − min(d(q), L). This equals d(p) − d(q) when d(q) ≤ L, and d(p) − L ≤ 0 otherwise. If d(p) > L, it equals (L − d(q))₊ ≤ (d(p) − d(q))₊.

**Qualitative finiteness (Q).** sup_{P′}|∇k| < ∞, where P′ is the union of the cells.
- k is a strong solution, k ∈ W^{2,p}_loc with p > 2 (smooth orbit; the NK ball is inside W^{2,p}_loc), and it satisfies νΔk = Ū·∇k + iΩk − f.
- The coefficients are bounded: |Ū| ≤ 1 + δ̄, Ω ≤ 0.5.
- By GT Thm 9.11 on B(p, ½) ⊂ B(p, 1): ‖k‖_{W^{2,p}(B(p,½))} ≤ C(ν, 1 + δ̄, Ω, p)(‖k‖_{L^p(B(p,1))} + ‖f‖_{L^p(B(p,1))}). The constant does not depend on the centre p.
- Morrey: sup_{B(p,½)}|∇k| ≤ C′(K + S). Here |k| ≤ K and |f| ≤ S on the 1-neighbourhood, i.e. the weighted hypotheses with d ≥ 0 only.
- The balls B(p, 1) lie in the fluid domain, since r ≥ R₀ − 1 ≫ 1. The equation holds across r = R₀ because it is the true field (257 §1.4).
- (Q) is a qualitative statement. No constant from it enters any bound.

**Proof of M ≤ bound.** Put M_L := sup_{P′}e^{βd_L}|∇k| ≤ e^{βL}sup|∇k| < ∞ by (Q).
In the representation (257 §1.1), multiply by e^{βd_L(p)} and use (W). This gives
- e^{βd_L(p)}|k(q)| ≤ Ke^{βd_L(p) − βd(q)} ≤ Ke^{β(d_L(p) − d_L(q))} ≤ Kw(z), since d(q) ≥ d_L(q);
- e^{βd_L(p)}|∇k(q)| ≤ M_Lw(z);
- the same bound for f.
Hence M_L ≤ K(I₁ + I₂ + ΩI₃) + SI₃ + δ̄I₃M_L. Since M_L < ∞ and δ̄I₃ < 1:
  **M_L ≤ [K(I₁ + I₂ + ΩI₃) + SI₃]/(1 − δ̄I₃), uniformly in L.**
e^{βd_L} increases to e^{βd} as L → ∞. By monotone convergence, applied pointwise before the sup, M obeys the same bound. ∎

- The same proof covers Lemma V′ (G_V), with k = Ω̄, f = g_R, Ω = 0 and P = {d ≥ 5, r ≥ R}. That is 257 R1 for G_V.
- Strip (257 §1.4): unchanged. K, M are replaced by max(K, K_in) and max(M_L, M_in,L) on P′ ⊃ P. Row K_in, M_in: **REDUCED** (as in 257).

### 1.2 Application region. Status **CLOSED**
- The weight uses only ∇d(p). By (W), τ = τ(p) = 1 − x_p/r_p, **not** a sup over the cell.
- C_g (237 §3, BX barrier region D = {x ≥ R₀, |η| ≥ η_b} plus the strip) is applied only at points p with x_p ≥ R₀ − 0.1 > 0. So **τ(p) ≤ 1** and a_y = |y_p|/r_p ≤ 1. The τ = 1 row is therefore sufficient everywhere C_g is used. The τ = 0 row applies when the forward slope 1 − x/r ≤ 0 is used, i.e. only on the axis. Use τ = 1 unless a τ(p) grid is set up.
- τ ∈ (1, 2] occurs only for x_p < 0, i.e. upstream on {d ≥ 5}. That is **Lemma V′ only**, with its own τ = 2 cell (§2). C_g and the BX threshold never see the τ = 2 row (457 IND). 257 R2 is resolved by restriction, not by the 457 row.

### 1.3 Certified T (arb). Status **CLOSED (rigorous)**
Method (`cg273_arb.py`):
- Polar boxes: geometric (ratio 1.06, 240 angles) on [10⁻⁶, 0.004], and uniform 300 × 1200 on [0.004, R_m].
- Integrand·r is enclosed in arb per box. The cutoff pieces are evaluated on clipped sub-intervals and hulled. |·| is taken as the upper endpoint of |ball|.
- The upper endpoint × exact polar area is summed ⇒ an **upper** Darboux sum.
- Inner disc r < ε = 10⁻⁶: majorants r|∇Φ| ≤ (a/π)e^{z}(2 + zK₀) and r²‖∇²Φ‖_F ≤ 4.2(a/π)e^{z}, with z = aε; also |∇c| ≤ (π²/2h_f²)r and |Δc| ≤ π²/2h_f². Contribution ≤ 7e-4 (I₁), 3e-3 (I₂), 7e-5 (I₃).
- Convergence: 150×600 → 300×1200 moves I₁ 97.76 → 90.92 (float 84.47). This is first order, as expected for Darboux sums. 600×2400 would give ≈ 87.7 (≈ 13 min, optional).

| cell (L_b, h_f, ρ; .95/.9) | τ | I₁ ≤ | I₂ ≤ | I₃ ≤ | T ≤ (δ̄ 0.155 / 0.167 / **0.2**, Ω 0.5) | C_g-eq (0.2) | ln B < (+0.81 arb E_max) | IND (257) |
|---|---|---|---|---|---|---|---|---|
| 0.1, 0.3, 0.09 | 0 | 56.164 | 93.678 | 2.2257 | 230.5 / 240.3 / **272.1** | 7.70 | **64.15** (64.96) | 209.9 |
| 0.1, 0.12, 0.09 | 1 | 71.323 | 109.618 | 2.2818 | 281.7 / 294.2 / **334.9** | **9.48** | **64.04** (64.85) | 292.9 |

- Threshold 2 ln B − 133.9 + ln T < 0. Both rows stay inside 237's C_g ≤ 10 budget (ln B < 64.0). With the τ = 1 row and δ̄ = 0.2 the margin to the budget is 0.04 in ln B. At the certified δ̄ = 0.167 (D = 1.47, a_U + sup|w_A| = 0): T ≤ 294.2, ln B < 64.11.
- δ̄ still contains a_U (OPEN, 257 R3). The table is conditional on a_U + sup|w_A| ≤ 0.2 − 0.167 = 0.033 at D = 1.47 (0.045 at D = 1.3635).

## 2. G_V certified. Status **CLOSED (rigorous) constant**; inputs REDUCED (unchanged)
Cell L_b 0.1, h_f 0.12, ρ 0.09, τ = 2, a_y = 1, Ω = 0 (257 §2):
| δ̄ | I₁ ≤ 90.923, I₂ ≤ 145.840, I₃ ≤ 2.7619 | **G_V** (coef. of C_V) = (I₁+I₂)/(1−δ̄I₃) | coef. of S_V = I₃/(1−δ̄I₃) |
|---|---|---|---|
| 0.09 | | **315.1** (IND 282.7) | **3.676** (IND 3.43) |
| 0.155 / 0.167 / 0.2 | | 414.0 / 439.5 / 528.9 | 4.83 / 5.13 / 6.17 |

**Lemma V′ (certified):** |∇Ω̄| ≤ (315.1·C_V + 3.676·S_V)e^{−13d} on {d ≥ 5, r ≥ R}, given Lemma V on {d ≥ 4.3, r ≥ R − 0.35} and δ̄ ≤ 0.09 (M < ∞ by §1.1).
Upstream source (250 §3): ≤ U_up·315.1·e^{−65}/13·(C_V + 0.0117S_V) ≤ **1.5e-27·U_up·(C_V + 0.012S_V)**. Negligible.

## 3. c₀ = 0 (closing 256 R3). Status **PROVED**

Set-up. On r > R₀ the map carries p = p_q + p_h, with p_q := R_iR_j(T1_{r≥R₀}) and p_h harmonic on r > R₀ by construction.
- **Admissible class (A):** ∇p_h ∈ L²(r > R₀), or equivalently p_h = const + O(1/r).
- In 2D every harmonic p_h on r > R₀ is c₀ log r + c + Σ_{n≠0}(multipoles and r^{|n|} growth).
- (A) excludes growth, and it **excludes log r**, because ∫_{r>R₀}|∇log r|² = 2π∫dr/r = ∞.
- **So c₀ ≡ 0 on the admissible class, structurally.** The map F is defined on (A), so no log term is ever present. F̃ = F identically.

What remains is to show that (A) loses no solutions: the exterior equation must be solvable with a log-free p_h. The exterior Neumann problem (Δp_h = 0, ∂_rp_h = g on r = R₀, ∇p_h ∈ L²) is solvable iff ∮g = 0. Here g = n·(G(v) − ∇p_q), with G(v) := −∂₁v − div T + νΔv. Then
  ∮_{R} n·(G(v) − ∇p_q) = −∮n·∂₁v + ν∮n·Δv − ∮n·div T − ∮∂_rp_q = 0 − 0 − ∮n·div T + ∮n·div T = **0 for every div-free v**
(256 §2.3: ∮n·∂₁v = 0, ∮n·Δv = −∮∂_sω = 0, ∮∂_rp_q = −∮n_i∂_jT_ij). So the compatibility condition holds identically, not only at solutions.

Answers to 256 R3:
- (i) A zero of F on (A) is a zero of the log-removed map. Conversely, a zero of any map whose exterior pressure is p_q + p_h with p_h ∈ (A) has 𝓡 = 0. The "residual c₀∇log r" branch cannot occur, because c₀∇log r ∉ ∇(A).
- (ii) R-dependence: off-solution, ∮_R n·𝓡 = ∮_R ∂_rp_h. The div-free identity kills the other terms, and this equals 2πc₀ = 0 for every R > R₀, since p_h is harmonic. So ℓ₀ is R-independent and in fact ≡ 0 on (A). Define it at R = R₀⁺.
- Pressure glue: if the interface fixes p_h by the Dirichlet trace of the interior pressure, the bounded exterior Dirichlet solution is automatically in (A), so no log term arises. If it uses the Neumann trace, the datum is n·(∇p_int − ∇p_q), and its flux equals the interior momentum-residual flux at R₀ by the identity above. That flux is 0 at an interior zero. Off-solution, the non-zero flux is the only obstruction to (A). The map must then project it out (replace the datum by g − (1/2πR₀)∮g), which is a rank-one change that vanishes at solutions. **Which convention the glue uses is still the one-line OPEN check of 256 R4.** Under both conventions c₀ = 0 at every zero, and no border unknown is needed.

## 4. Hypothesis H1 of Lemma DL, written out. Status **CLOSED** (rows exist; one summability check)

### 4.1 Log-Lipschitz lemma (LL)
Let u be div-free with curl u = ω on B(z₀, s), |u| ≤ A and |ω| ≤ E there. For x, x′ ∈ B(z₀, s/2), with h = |x − x′|:
  |u(x) − u(x′)| ≤ Eh(5 + 4log⁺(3s/4h)) + (4/s)(A + sE)h,  hence  [u]_{C^{1/2}(B(z₀,s/2))} ≤ 4A/√s + 9√s·E.
Proof:
- Write u = K∗(1_Bω) + H, with B = B(z₀, s) and K = z^⊥/(2π|z|²).
- |K∗(1_Bω)| ≤ (E/2π)∫_B|ξ − ζ|^{−1} ≤ Es, so |H| ≤ A + Es. H is harmonic (div- and curl-free) on B.
- For ξ ∈ B(z₀, s/2): |∂_eH(ξ)| ≤ (2/(s/2))sup|H|, by the mean-value formula on B(ξ, s/2).
- Singular part:
  - near set {|x − ζ| < 2h}: ≤ (2h + 3h)E;
  - far set: |DK| = 1/(2π|z|²) and |ξ − ζ| ≥ |x − ζ|/2 on the segment, so ≤ (2h/π)∫_{2h}^{3s/2}ρ^{−2}·2πρ dρ = 4h log(3s/4h).
- The C^{1/2} constant is sup_{h≤s}√h(5 + 4log⁺(3s/4h)) = 5√s (attained at h = s, checked on a 2·10⁶ grid). ∎

### 4.2 H1 from the X rows (s = 1, points with r₀ ≥ R₀ + 1)
Rows used:
- k = 0 (v̄ = mean deviation on the ball): a₀ := sup W|v̄| and e₀ := sup W|ω̄| (205 §4.1 / 232 §2 rows a, e).
- k ≠ 0 (A_ROUND4 l.2182): b_k := sup Ŵ|u_k| (the Ŵ|∇ψ_k| row) and g_k := |k|sup Ŵ³|ω_k|, with Ŵ ≥ (1 + r)^{½}.

Weight ratios on B(z₀, 1) (232): W(z₀)/W(ζ) ≤ c₁ = 1.7364, and ≤ c_{½} = 1.4160 on B(z₀, ½). Also ((1 + r₀)/r₀)^{½} ≤ 1.0025.

| quantity on B(z₀, ½) | bound |
|---|---|
| [v̄]_{C^{1/2}} | c₁(4a₀ + 9e₀)/W(z₀) = (6.95a₀ + 15.63e₀)/W(z₀) |
| [u_k]_{C^{1/2}} | 1.0025(4b_k + 9g_k/(\|k\|(1 + r₀)))·(1 + r₀)^{−½} |
| [T_ij]_{C^{1/2}}, T = Σ_k u_k ⊗ ū_k (Parseval, time average) | ≤ 2c_{½}c₁a₀(4a₀ + 9e₀)/W² + Σ_{k≠0}2.006·b_k(4b_k + 9g_k/(\|k\|(1 + r₀)))/(1 + r₀) |

- Near r = R₀ (slabs with x₀ − R₀ < 1): use (LL) with s = (x₀ − R₀)/2. The constant grows like s^{−½}, which is still finite. H1 is only needed on slabs inside {x > R₀} (256 §2.1).
- Lipschitz alternative for k = 0: 232 Lemma G gives W|∇v̄| ≤ 8.01a₀ + 4.71e₀ + 2.83e_α when the e_α row is carried.
- Summability: Σ_k b_k², Σ_k b_kg_k/|k| < ∞. This is a finite sum for the finite-harmonic ball. If X_k is sup-in-k with no ℓ² decay, a weight in k is needed: **check against the X-norm definition** (the only residual).
- **Role in DL:** H1 is qualitative (p.v. existence and the near-part L¹_y bound). Its constant enters no number. Lemma DL's identity is exact once H1 holds.

## 5. E₀ remainder: rigorous structure with POD rows. Status **REDUCED → POD**
256 row (PROVED): E₀ ≤ E₀_D(F_tr) + SR_η/√ν + sup|ητ′| + 0.241971‖τ′‖_{L¹_η}, with E₀_D ≤ 1.38048·F_tr (iv) and 1/√ν = 5.70088.

### 5.1 Panel form (every step an inequality)
POD rows on panels P_i = [s_i, s_{i+1}], with s₀ = R₀ and i < N, for q the f-equation source (246 §2.2):
- 𝒮₀ⁱ ≥ sup_{P_i}sup_y|q|;
- ℒ₀ⁱ ≥ sup_{P_i}∫|q|dy;
- 𝒮_yⁱ ≥ sup_{P_i}sup_y|yq|;
- ℒ_yⁱ ≥ sup_{P_i}∫|yq|dy.
ℒ₀ and ℒ_y come by Cauchy–Schwarz from the 242 H_β energies. ℒ_y uses ∫|y||ab| ≤ ‖|y|^{½}a‖‖|y|^{½}b‖.

Tail envelope for s ≥ s_N (242 Lemma E/S): ℒ₀(s) ≤ λ₀e^{−γ(s−s_N)} and 𝒮_y(s) ≤ σ_ye^{−γ(s−s_N)}.
Kernel monotonicity (all exact):
- m₁(t) = (2|t|/π)e^{at}K₁(a|t|) increases on t > 0, since d/dz(ze^zK₁) = ze^z(K₁ − K₀) > 0. It decreases in |t| on t < 0.
- Φ₀(t) = (2πν)^{−1}e^{at}K₀(a|t|) decreases on t > 0 (scaled K₀).
- m ≤ 1.
- C₁ = e^{−½}/√(2π) = 0.241971 (constant; t > 0).

Using ∫min(f, g) ≤ Σ_i min(∫_{P_i}f, ∫_{P_i}g):
  SR_η(X) ≤ Σ_i min(𝒮₀ⁱ∫_{P_i}m₁(X − s)ds, C₁ℒ₀ⁱ|P_i|) + Σ_i min(𝒮_yⁱ∫_{P_i}m(X − s)ds, ℒ_yⁱ∫_{P_i}Φ₀(X − s)ds) + C₁λ₀/γ + σ_y/γ.
- X-uniform version (C₁ℒ₀ and m ≤ 1 branches only): **SR_η ≤ C₁(Σ_iℒ₀ⁱ|P_i| + λ₀/γ) + Σ_i𝒮_yⁱ|P_i| + σ_y/γ.** It needs no X-grid. It is looser, because it gives up the m₁S₀ near-branch that won in 256 §1.3.
- The refined version is taken on an X-grid X_j ∈ [R₀, s_N]:
  - on [X_j, X_{j+1}], use m₁'s monotonicity: take the endpoint maximising m₁(X − s) for each panel, and Φ₀(t) ≤ Φ₀(t_min) with t_min ≥ 0 on the panel;
  - for the panel containing X, split at s = X; ∫₀^h Φ₀ is computed in arb, being log-integrable at 0;
  - beyond s_N the X-uniform tail is used.
- The kernel panel integrals are 1-D Bessel integrals. The monotone endpoint bounds are rigorous and need no quadrature.

### 5.2 Trace and flux rows (POD)
- T_∞ := sup_η|ητ′| and T₁ := ∫|τ′|dη at x = R₀, from the interior-certificate trace (the family of S_r^{(k)}, 227/234).
- F_tr from the 246 flux row.

**Row:** E₀ ≤ 1.38048·F_tr + 5.70088·SR_η + T_∞ + 0.241971·T₁.

IND sizes (256 §1.3, stand-in): SR_η 0.60–0.99, T_∞ + 0.242T₁ ≈ 2.1–2.3, total ≈ 5.0–5.3 against a demand ≥ 51.6. So the X-uniform version may lose up to ×5 (the γ₁ = 4.77e-3 tail gives 1/γ ≈ 210) and still pass. Recommended: X-uniform first, refined only if needed.

POD command (as 256 §1.4, rows per panel):
```
cd final_proof/scripts; OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 RMAX=<R-2> YM=60 \
  python3 <scratch>/a256/eta256.py db_orbit_R200_<grid>.npz <R-60> <F_tr> <R-40> <R-20> <R-5>   # two grids; s ≥ 200 panels + (λ₀, σ_y, γ) from the 242 street march
```
Status: the formula and kernel bounds are **CLOSED**. The rows 𝒮₀ⁱ, ℒ₀ⁱ, 𝒮_yⁱ, ℒ_yⁱ, (λ₀, σ_y, γ), T_∞, T₁, F_tr are **POD**. The ℒ rows are REDUCED to the 242 energies (IND).

## 6. What remains
1. a_U (inside δ̄; T and C_g are conditional on a_U + sup|w_A| ≤ 0.033 at D = 1.47): OPEN (257).
2. K_in, M_in strip rows: REDUCED (257).
3. Interface-pressure convention line (Dirichlet vs Neumann; if Neumann, flux projection): OPEN, one line (256 R4).
4. X-norm k-summability for H1 (a finite sum if the ball has finitely many harmonics): check.
5. E₀ POD rows (§5). Optional: `cg273_arb.py … 600 2400` (≈13 min, run on the pod or overnight) tightens G_V to ≈ 298 and T(τ = 1) to ≈ 314.
No doc other than 273 was edited.

## Referee 273 (hostile; long arb run NOT rerun — checked log + arithmetic)
| # | check | finding |
|---|---|---|
| R1 | truncated weight / GT 9.11 | Case analysis of (W) first inequality correct (both d(p) ≤ L and > L cases). **Objection**: second inequality uses "d convex"; 273 does not state which d (wake distance function) nor prove convexity — if d is only piecewise/smoothed, (W) needs ∇d(p)·z ≥ d(p) − d(q) i.e. convexity along the cell segment. State/prove it (or cite 257's d). GT 9.11 usage fine: constant is centre-independent given bounded coefficients and p > 2 Morrey; (Q) enters no constant. PROVED modulo convexity of d. |
| R2 | x ≥ 0 ⇒ τ ≤ 1 | τ = 1 − x/r ∈ [0,1] for x ≥ 0 ✓; C_g applied at x_p ≥ R₀ − 0.1 ✓. But τ(p) ≤ 1 per point and the cell integrals use a fixed τ = 1 row: since ψ is increasing in τ, the τ = 1 row dominates all τ(p) ≤ 1 ✓. CLOSED. |
| R3 | T ≤ 334.9, ln B < 64.04 | Log: I₁ 71.32285, I₂ 109.61803, I₃ 2.28178; (I₁+I₂+0.5I₃)/(1−0.2I₃) = 334.93 ✓; (133.9 − ln 334.93)/2 = 64.04 ✓; τ = 0: 272.06 → 64.15 ✓. Margin to 237 budget is 0.04 in ln B at δ̄ 0.2 — thin; and conditional on a_U (OPEN). Darboux "first order" convergence: 97.76 → 90.92 is upper sums only; fine as bound. |
| R4 | G_V | (90.923+145.840)/(1−0.09·2.7619) = 315.1, 2.7619/0.75143 = 3.676 ✓. |
| R5 | c₀ = 0 — lost solutions? | No loss: p_q = R_iR_jT = −Δ^{−1}∂_i∂_jT has kernel ∂²log ~ r^{−2}, so p_q carries no log term; the true exterior pressure of a div-free solution has zero net source, and compatibility ∮g = 0 holds identically (sign ∮∂_rp_q = −∮n_i∂_jT_ij checked with Δp_q = −∂_i∂_jT). Accept PROVED, given the glue convention (256 R4, still OPEN) — under Neumann trace the rank-one projection must be in the map definition, else the map is ill-defined off-solution. |
| R6 | H1 / LL | sup_{h≤s}√h(5+4log⁺(3s/4h)): interior critical point h ≈ 0.354s gives 4.76√s < 5√s ✓; 4A/√s + 9√sE ✓; c₁(4,9) = 6.95, 15.63 ✓. Summability check vs X-norm remains the real residual. |
| R7 | E₀ | Structure accepted; all rows POD. |
Verdict: arithmetic reproduces. Upgrade blockers: convexity of d (R1), a_U (δ̄), glue convention.
