# mid_etam1_LEMMA — the m = ±1 terms of T_m in η_coup,k (mid-etacoup-m1, round 1, awaiting referee)
Pure math. No computation run. No MORNING_RUNS entry.
Setting: ASM_ETACOUP §1–2, ASM_ETACOUP_TR Thm A/B. Rows k ≥ 1, r > R, ν = 0.04, Ω = 0.3825.

## 1. The missing terms
Row k of DF(x̄) is Σ_{m∈Z} T_m with T_m h = (v̄_m·∇)h_{ω,k−m} + (h_{v,k−m}·∇)ω̄_m. ASM_ETACOUP keeps only m ∈ {0,±2}.
The terms m = ±1 (the primary vortex-street harmonic) are NOT zero. v̄_1 ≠ 0 is the orbit itself. They cannot be
absorbed into a k-diagonal exterior operator either: they couple k ← k∓1, which is Floquet (time-periodic) coupling,
not a constant-coefficient Oseen DtN. So they must be bounded. The same remark applies to every |m| ≥ 3 (see §4).

## 2. Lemma M1 (PROVED, same proof as ASM_ETACOUP §2)
The proof of ASM_ETACOUP §2 (steps i–iv) never uses the value of m. It uses only div v̄_m = 0 (true for every harmonic,
since div ū = 0 termwise) and the sup data norms. So for every k ≥ 1 and every R,
  η_coup,k ≤ Σ_{m∈M} w_{k,m} [ (M1_k + S_k)·A_m^{(p)}(R) + M0_k·G_m(R) ],   M ⊇ {0, ±1, ±2},
where A_m^{(p)} = sup_{r≥R} W^{3−p}|v̄_m| and G_m = sup_{r≥R} W²|∇ω̄_m|. As in ASM_ETACOUP, p = 3 if the column
j = k−m ≠ 0 and p = 1 if j = 0. The new p = 1 case is (k,m) = (1,+1), and the norm there is A_1^{(1)} = sup W²|v̄_1|.
The harmonic-weight factor is w_{k,m} = ν_k/ν_{k−m} for weights ν_k = ρ^{|k|}(1+|k|):
  m = +1: w ≤ 2ρ (worst case is j = 0 → k = 1);  m = −1: w ≤ ρ^{−1}(k+1)/(k+2) ≤ ρ^{−1}.
Under the §8.4 weights ρ^{|k|}, these become ρ and ρ^{−1}.
Conjugate symmetry v̄_{−1} = conj(v̄_1) gives A_{−1} = A_1 and G_{−1} = G_1 (same moduli).
Transfer: Theorem B of ETACOUP_TR is linear in the source f, so the m = ±1 terms enter η^wp unchanged. τ_D and τ_N are
operator norms of the whole interior response and already include them. Theorem A (k-uniformity) is unchanged,
because the data norms are k-free.

## 3. Corrected η_coup (PROVED form)
  η_coup,k ≤ (M1_k+S_k)[A_0 + 2ρ A_1^{(p_k)} + ρ^{−1}A_1 + 3ρ²A_2 + ρ^{−2}A_2] + M0_k[G_0 + (2ρ+ρ^{−1})G_1 + (3ρ²+ρ^{−2})G_2]
                (+ Σ_{|m|≥3} terms, §4),
with p_1 = 1 (row k = 1 uses sup W²|v̄_1|) and p_k = 3 for k ≥ 2.
At ρ = 1 and k = 1:  η_coup,1 ≤ (M1_1+S_1)(A_0 + 2A_1^{(1)} + A_1 + 4A_2) + M0_1(G_0 + 3G_1 + 4G_2).
At R = 200 (floating, ASM_ETACOUP table): M0_1 = 490 and M1_1+S_1 = 580.

## 4. Sizes (INDICATIVE ONLY — none of these are measured on x̄)
- v̄_1: for k ≠ 0 the exterior vorticity has zero net circulation, so |v̄_1| ~ D_1 r^{−2} (a dipole) off the wake.
  Then A_1^{(3)} = sup|v̄_1| ~ D_1/R² (small). But A_1^{(1)} = sup W²|v̄_1| ~ 2D_1 is O(1) and does NOT decay in R,
  because W² ~ 2r² upstream. This is the only new term that does not decay with R. It enters as 2ρ(M1+S)·2D_1 ≈ 2.3e3·D_1.
- ω̄_1: Oseen k=1 kernel decay along the axis is e^{−c_1 r} with c_1 = 5.845e-3 (length 171), times a Gaussian width
  √(2νx) ≈ 4 at x = 200. Hence G_1(200) ~ R·|ω̄_1|/width ~ 2.5·a_1, where a_1 = |ω̄_1| near-wake amplitude × (x-decay).
  This is comparable to G_0 ≈ 1.75. So the m=±1 stretching term roughly adds 3·490·2.5a_1 ≈ 3.7e3·a_1 to η_coup,1.
- |m| ≥ 3: the same Lemma applies with weight factors ≤ (1+|m|)ρ^{|m|}. These terms are finite when Σ_m (1+|m|)ρ^{|m|}(A_m+G_m)
  converges, which holds since x̄ ∈ X. They must be included in any rigorous bound, or truncated with a tail estimate.
Verdict: the correction only INCREASES η_coup. The ASM_ETACOUP/ETACOUP_TR verdict stands: the sup-weight Neumann step
cannot close at feasible R. It is now worse, because A_1^{(1)} does not decay in R at all. So even R → ∞ cannot make
row k=1 small through the p = 1 advection term. Any route that moves the mean wake into the exterior operator must
also treat m = ±1 as Floquet coupling, or move the (k=1 ← j=0) advection into a norm with W³ on ω₀ (not the k=0 W-weight).

## 5. Status
| piece | status |
|---|---|
| Lemma M1 (m=±1 fit the ETACOUP estimate; weight factors 2ρ, ρ⁻¹; p=1 case (1,1)) | PROVED |
| corrected η_coup formula incl. m=±1 | PROVED (constants floating, from ASM_ETACOUP) |
| m=±1 vanish / absorbed | REFUTED (nonzero; Floquet coupling, not k-diagonal) |
| A_1^{(1)} = O(1), non-decaying in R | ESTIMATE (dipole asymptotics) — structural obstruction |
| G_1, D_1 numbers | INDICATIVE, not measured on x̄ (needs forward-team data) |
| |m| ≥ 3 terms | flagged; bounded by same Lemma, sum not evaluated |
