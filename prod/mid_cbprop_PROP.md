# mid_cbprop — propagating Ĉ_B = 34.39 (smooth cap, R=25) into capped Theorem C under R1; NK budget check
(mid-cylcorr-cap-propagate, round 1, awaiting referee). Pure mathematics plus a <1 s arithmetic one-liner. No MORNING_RUNS entry.

## 0. Inputs (all accepted in MIDDLE_LOG)
C_ΦC_tot(25)=1242.15, E_m=8.06 (ρ₀=1), C_H=5.1011 (Lemma H, unchanged by the cap per mid_cylcorrcapfix), Ĉ_B=34.39 (smooth cap, binding),
L_quad=4.666 (mid_k0lip, θ_H=1), B_0=6708→7e3 (G→b₀ row, mid_k0bud; LOWER bound on ‖A‖), cap convention ‖F‖ < 1/(2B²L) (mid_k0lip §4).

## 1. Capped Theorem C under the R1 mix [PROVED, given inputs]
R1: the k=0 data rows G, D in uncapped W², output in Ŵ = Ŵ_h (h=1). Since Ŵ ≤ W, the whole-plane particular part transfers unchanged
(ASM_K0CAP §3): sup Ŵ|ω_P| ≤ 1242.15·G + 8.06|D|. On r=R, Ŵ|τ| ≤ Ŵ|h| + Ŵ|ω_P|, and capped Lemma B (smooth barrier) gives
  **e_Ŵ(ω₀) ≤ 35.39·(1242.15·G + 8.06|D|) + 34.39·T̂,  i.e.  4.396e4·G + 285.3·|D| + 34.39·T̂.**
(Uncapped: 2.3725e4·G + 153.95|D|.) Proof = mid_cylcorr25 §2 verbatim with (W, C_B) → (Ŵ, Ĉ_B); every step uses only Ŵ ≤ W and the capped barrier.

## 2. Capped Theorem Cα [PROVED]
Lemma H holds in W, hence in Ŵ ≤ W with the same C_H. So e_Ŵ(ω₀) ≤ 1242.15·G + 8.06|D| + 5.1011‖α‖_ℓ¹. **Ĉ_B does not enter the α route at all.**

## 3. Budget [ARITHMETIC VERIFIED; B values are lower bounds → caps are optimistic ESTIMATES]
| route | binding row entry B | cap 1/(2B²·4.666) | vs 1e-10 expected residual |
| α route (recommended, accepted in mid_cylcorr25) | 7e3 (b₀ row; e-row 1242) | 2.19e-9 | closes, ~1.3 decades |
| Dirichlet fallback, Ĉ_B only on e-row | 4.40e4 | 5.5e-11 | FAILS by factor 1.8 |
| Dirichlet fallback, uncapped C_B=18.10 on e-row (for reference) | 2.37e4 | 1.9e-10 | passes by 1.9× only |
| Dirichlet, (1+Ĉ_B) also on the b₀ gradient row (mid_k0lip worst case) | 2.48e5 | 1.75e-12 | FAILS by 1.8 decades |
Against the ASM §11 working target 1e-9, only the α route closes.

## 4. Required improvement for the Dirichlet fallback [ESTIMATE]
Closing at 1e-10 needs B ≤ √(1/(2·4.666·1e-10)) = 3.27e4.
- e-row only: 1+Ĉ_B ≤ 26.35, i.e. Ĉ_B ≤ 25.3 (a 26% cut). Since Ĉ_B ≈ 6.3√R, R ≲ 13.6 (scaling from Ĉ_B(25), ESTIMATE; C_ΦC_tot is flat in R). Larger R makes it worse (Ĉ_B(200)=96.3).
- If b₀ also carries the factor: 1+Ĉ ≤ 4.88. This is below the barrier floor 17.4, so the barrier method is impossible. It would need a sharp trace bound; the grid lower bounds 1.37/1.81 (mid_gcyl_ratio) suggest this is possible in principle, but it is unproved.
- At a 1e-9 target: B ≤ 1.04e4, so the Dirichlet route fails in every variant (e-row alone needs 1+Ĉ ≤ 8.3).

## 5. Status
PROVED: §1, §2 (given accepted inputs). VERIFIED: the §3/§4 arithmetic. ESTIMATED: every cap (B is a lower bound; C_Lamb MISSING).
Conclusion: Ĉ_B=34.39 is harmless on the α route and fatal (narrowly on the e-row, badly on the gradient rows) on the Dirichlet fallback. Recommendation: fix the α route as the only k=0 exterior coupling and demote capped Theorem C to non-budget use. Under mid_k0lip's X_0 (e, a₀, b₀ in uncapped W), the operative constant is C_B=18.10, not Ĉ_B; Ĉ_B matters only if e moves to Ŵ (ASM_WNORM).
OPEN: α-route gradient tail Σ|m||α_m| (mid_cylcorrgrad); interval (not float) evaluation of 34.39; C_Lamb.
