# 307: Item 4, level 3. The φ_τ route is ruled out; route (a) AG row is certified; M and source rows remain

Scripts are in `scripts/a307/` (OMP_NUM_THREADS=1):

| script | what it does | log |
|---|---|---|
| `ag307.py [NP]` | **arb** (python-flint, prec 300): the level-3 AG row. It runs an interval Hermite Galerkin with a Q-block tail bound, then the r8c-C2 H→w transfer | `ag307_N{21,41,61}.log` |
| `symchk.py`, `chkform.py` | sympy / float checks of the operator formulas F, K, F1, K1 and the f′ identity | (stdout: ALL EXACT) |
| `check307.py [NH]` | float, **adversarial**: generalised eigen-sup over Hermite modes plus 16 tail/straddle/oscillatory bumps (flux-free), in the r8c weight | `check307.log` |
| `sens307.sh` | a304/chain304 with the certified A3K (planning: float on arb inputs) | `sens307.log` |
| `ind307.py`, `indsplit.py`, `indfv.py`, `brk.py`, `sups.py`, `peek.py` | IND / diagnostics only | — |

Run: `PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 ag307.py 61` (100 s); `python3 check307.py 31`; `bash sens307.sh`.

The only change to an existing file is a one-line guard in ag307.py, for an operator with no ψ-multiplier (ρ). Nothing else is edited.

## 0. Verdict
| item | result | status |
|---|---|---|
| φ_τ-energy route (304 §6) | It does **not** avoid new rows. It trades the M η-derivative rows for M τ-derivative rows (F₁τ, B₀τ; only F₀τ exists). It also needs a D_τ data row with t ≈ 8–35 (IND), above the loop's θ ≲ 7 limit. Finally, its loop back-map needs one more τ-derivative of k than the chain controls (§1) | **FAILS** (structural and numeric) |
| AG row (R3-a) | **a₃^AG(ε₀) ≤ 0.40738**, so A3K = a₃/ε₀ ≤ **2.98477** (NP 61; 0.43295 at NP 41, 0.50246 at NP 21). Against: IND 0.0115 (range) / 0.225 (norm type). 304 crude: 11.7 | **CERTIFIED (arb)**. One template caveat, §2.4 |
| κ (ψ vs w) | Neumann bound 1/(1 − ε₀c_K^w) = **1.19172** (NP 61), sharper than Lemma K's 1.26655 | **CERTIFIED (arb)** |
| M rows (R3-a) | exact requirements in §3 | **OPEN (POD)** |
| source / N₃ data norm (R3-b) | exact requirements in §3 | **OPEN (structural plus POD)** |
| n₀, n₁, LkJ, m₂, loop, threshold | planning only: loop **0.163**, threshold ≈ **0.633** at θ_S = 1, M rows = level-2 stand-ins | **not certified** |
| item 4 | the AG blocker is removed; M rows and N₃ data remain | **OPEN** |
| item 6 n₀ | waits on item 4. The comparison stays certified (304 §5) | unchanged |

## 1. The φ_τ-energy route: why it fails
Write h = φ_τ and j := (I − εT̃)h. Then

  j_τ = Lj + εLT̃h − εG̃h + (ε/2)G̃φ + g_τ, with g = M + E_ν + S.

So j has the level-1 k-structure. It is diagonal in w, has no skew, and the certified level-1 constants apply. The static readout also works: from (I − εT̃)h = Lφ − εG̃φ + g,

  ‖ψ‖(1 − ε‖G̃‖/g − (Δa + d₂)·κ′) ≤ ‖j‖ + ‖S‖.

It uses only level-2 operator rows, which are valid as static bounds. **The route breaks on the forcing g_τ:**
1. **New τ-rows.** ∂_τ(e^{−τ/2}c(τ, η)) appears for every M coefficient. F₀τ exists. **F₁τ, B₀τ and the κ-fold τ-row do not** (agrp_unified has ROWS = F0 F1 F0t B0 only). So the route trades three η-derivative rows for at least two τ-derivative rows, which are also POD.
2. **Data inflation.** ‖S_τ‖ is the D_τ row, t = D_τ/D̂ ≈ 8–35 (IND, 218/272). The readout gives θ_eff ≳ t/g + 2 ≥ 10. 304 §4 shows the loop stays < 1 only for θ ≲ 7; here θ = 4 already gives loop 0.71 (§4).
3. **Loop norm, one level up.** S contains the Biot–Savart back-map of k. So ∂_τS = BS(k_τ), and the BS kernels (V_u, V_v) consume m₂, the ∂_τ readout of their input. For input k_τ that is ‖h_τ‖ = ‖j_τ‖ + …, which needs ‖Lj‖ in window L². Level 1 does not provide this: it gives sup‖j‖ and ∫Q(j) only.

   This is exactly the structural R3-b cost of route (c), moved from η to τ. It is not removed.

So the route needs **strictly more** than route (c). It was not carried further.

## 2. Route (a): the AG row, certified

### 2.1 The bound (proof)
Notation: φ is odd and flux-free; ψ = Lφ; w = Lk = ψ − εKψ, where Kψ := LT̃φ; and f = εLT̃φ + εZφ =: εFψ.

The components of ψ are: P1 = d⁻¹ψ, P2 = ∫₀d⁻¹ψ, fp = φ′, f0 = φ, f1 = d⁻¹φ, f2 = ∫₀d⁻¹φ.

**(D)** f′ = εG̃w′ + ε(m_Sψ + A_Rψ + ρψ), where:
- G̃ = G/(1 − εG) > 0;
- m_S = 3G′(1 + εG̃);
- A_R = Σ_{k≠ψ}(F1_k + εG·K1_k)·comp_k;
- ρ = ε²G²/(1 − εG)·K1_R.

`symchk.py` checks this exactly in sympy (residual < 1e-40 at five points).

Starting from (P), ⟨Lf, w⟩ = −⟨f′, w′⟩ + ⟨2sf′, w⟩_tail + ⟨f, w⟩:
- **(S)** −ε∫G̃w′² − ε∫m_Sψw′ ≤ (ε/4)·sup(m_S²/G̃)·‖ψ‖². This is a pointwise square, and G̃ > 0.
- **(I)** −ε⟨A_Rψ, w′⟩ = ε⟨Vψ, w⟩ − ε⟨2sA_Rψ, w⟩_tail, with V = (∂ + η/2)A_R. One integration by parts; e^{2m} is C⁰ and 2m′ = η/2 − 2s·1_tail.
- Combining, ⟨f, w⟩ + ε⟨Vψ, w⟩ = ε⟨(F + V)ψ, w⟩.

With ‖ψ‖ ≤ κ‖w‖, Q ≥ g‖w‖² and (W) ‖w′‖² ≤ (1 + 1/g)Q:

  a₃^AG ≤ (ε/4)σ_Sκ²/g + εc_FV κ/g + ε³/(1−ε)·c_ρ κ g^{−½}(1+1/g)^{½} + tails.

The tails are ⟨2sf′, w⟩_tail and ⟨2sA_Rψ, w⟩_tail. Both are Gaussian-localised and bounded by interval sups on [R, 60].

**Dependence on ε.** F + V is affine in ε, so c_FV ≤ the maximum at the two ends (the norm is convex). Every factor of a₃/ε is nondecreasing in ε. Hence a₃(ε) ≤ A3K·ε on (0, ε₀].

### 2.2 Operator norms (arb)
Each operator norm ‖O‖_{w→w} is taken on the odd flux-free class ψ = Lφ. The procedure has three steps.

**Galerkin block P (n ≤ NP).** The Hermite Galerkin uses exact Gaussian integrals. λ_max is certified by an arb LDLᵀ positivity test of μI − A.

**Tail block Q (n > NP).** Component ratios ρ_k ≤ (2/n_Q)^{½} and similar. The bound has three parts:
- the P–Q cross term, via projected Grams;
- the Q–Q block, as sup|m_ψ|² plus IBP'd cross terms plus (Σρ_k sup|m_k|)²;
- Young's inequality with θ, scanned over 2^{t/4}.

**H→w transfer.** This is the r8c-C2 exact-core template, c^w ≤ (c_H² + D²)^{½}:
- core types κG′/βp/c_o/I_o;
- exact r8c tail weight;
- J_R, K₂ for d⁻¹ on the tail.

| NP | c_FV^w (max of ε-ends) | c_K^w | c_ρ^w | κ = 1/(1 − ε₀c_K^w) (used; Lemma K gives 1.26655) | **a₃^AG(ε₀)** | A3K |
|---|---|---|---|---|---|---|
| 21 | 1.80193 | 1.33483 | 0.71556 | 1.22277 | 0.50246 | 3.68139 |
| 41 | 1.47018 | 1.22477 | 0.49253 | 1.20072 | 0.43295 | 3.17205 |
| 61 | **1.34783** | **1.17868** | 0.39866 | **1.19172** | **0.40738** | **2.98477** |

The split at NP 61 is: square 0.17786, linear 0.22580, ρ 2.0e-3, tails 1.7e-3. σ_S = 3.56346.

The remaining slack sits in the Q-block (dQ 1.27 against Galerkin 0.87 for FV). It decreases slowly with NP.

### 2.3 Adversarial check (`check307.log`; float, h = 2e-3, η ≤ 140, 30-dim flux-free space)
| quantity | sup over the mixed basis | certified |
|---|---|---|
| ⟨Lf, w⟩/Q(w) | 0.01147 (this is the 304 maximiser) | ≤ 0.40738 |
| ‖ψ‖/‖w‖ | 1.13954 | κ ≤ 1.19172 |
| ‖Kψ‖/‖ψ‖ | 0.93088 | ≤ 1.17868 |

No witness exceeds any certified bound. The 304 hand witnesses (tail, straddle, oscillatory, G‴, near-flux) are all ≤ 0 or ≤ 0.0115 (check304.log).

### 2.4 Caveats (for the referee)
- The H→w transfer reuses the r8c-C2 decomposition. This is the same template that certifies C_L^w in r8c. It was **not re-derived** here for the new multiplier tables (FV, K, ρ).
- The tails beyond η = 60 are booked as TINY (< 1e-30). The multipliers are polynomial × e^{−η²/8} or faster, so this is safe but asserted, not enclosed.
- Status: **CERTIFIED (arb), conditional on the template**, which is the same class as r8c's C_L^w.

## 3. What remains, precisely

### (b) M rows
Each M piece is e^{−τ/2} × a coefficient. For N₃(Pk) ≤ a₃√Q(w), the orbit/POD must supply the following sup rows, per unit of e₀:

| piece | new rows needed (beyond F₀ʳ, F₁ʳ, F₀τʳ, B₀ʳ) | how each row enters |
|---|---|---|
| F₀, F₁ zero-order c·k | sup\|∂_η c\|, sup_tail\|η c\|, sup_tail\|η ∂_η c\| | √(1+1/g)‖(ck)′‖ and ‖2s(ck)′‖_tail, with ‖k′‖, ‖ηk′‖_tail from (E) |
| κ-fold (κ⁻¹−1)w | sup\|∂_η f₀\| | ‖((κ⁻¹−1)w)′‖ ≤ sup\|·\|·‖w′‖ + sup\|∂_η·\|·‖w‖ |
| drift b k′ | sup_tail\|η b\|, sup_tail\|η ∂_τ f₀\| (sup\|b′\| is already F₀τ) | ‖b k″‖ via (E), ‖2s b k″‖_tail |

**Pass condition (planning).** The total M contribution may be up to ×2 the level-2 stand-in: at ×2, a₃(τ₀) = 0.899 and the loop is 0.349 (§4).

### (c) Source rows and N₃
The level-3 data norm is N₃(S) = √(1+1/g)‖S′‖ + (‖S‖ + ‖2sS′‖_tail)/√g. Two things are needed:
- **(c1) Data rows.** For the Gaussian-localised εMf₀ pieces: sup\|∂_η f₀\| and sup\|∂_η∂_τ f₀\| (sup-coefficient form). For the A-data: ‖S′‖_w and ‖ηS′‖_tail per ‖S‖.
- **(c2) Loop back-map in N₃.** The output of agrp_unified's V/W map must be bounded in N₃ rather than L²_w. That means η-derivative versions of the kernel constants μ_u, μ_v and Gerf: one more η-derivative on the Biot–Savart kernels.

**Pass condition (planning).** θ_S := N₃(S)/‖S‖ ≲ 4.9 at stand-in M rows. Loop values: θ_S 3 → 0.504, θ_S 4 → 0.712.

## 4. Planning chain with the certified AG slope (`sens307.log`; R₀ 300, D 1.47, QT 0, κ 1.266553 conservative)
| variant | a₃(τ₀) | Γ₁ | n₀ / n₁ / LkJ / m₂ | b0_A | **loop** |
|---|---|---|---|---|---|
| **base** (A3K 2.98477, M stand-in, θ_S 1) | 0.6662 | 1.402 | **2.886 / 4.052 / 2.212 / 5.826** | 11.06 | **0.1634** |
| M ×2 | 0.8990 | 1.871 | 5.440 / 7.636 / 4.170 / 10.59 | 20.57 | 0.3491 |
| M ×1.5, θ_S 2 | 0.7824 | 1.572 | 7.276 / 10.21 / 5.577 / 13.22 | 26.84 | 0.4377 |
| θ_S 2 | 0.6662 | — | 5.772 / 8.104 / 4.425 / 10.36 | 21.20 | 0.3208 |
| θ_S 3 | 0.6662 | — | 8.658 / 12.16 / 6.637 / 14.89 | 31.34 | 0.5037 |
| θ_S 4 | 0.6662 | — | 11.54 / 16.21 / 8.850 / 19.41 | 41.48 | 0.7121 |

**Threshold (291 form, b 294).** At the base, Z2_00 + Z2_def = 1.202 + 3.303 = 4.51, against 3.60 in 304. That gives Z2 ≈ 1630.96, threshold ≈ **0.6329** and Z1_max ≈ 0.2045 (incremental on thr304's arb 0.632464). For comparison, 297 had 0.6430.

These numbers are **planning** values: float on arb inputs, with M rows and θ_S as stand-ins. They are **not** certified n₀, n₁, LkJ, m₂, loop or threshold.

## 5. Status
| item | status |
|---|---|
| 4 | **OPEN.** The φ_τ route FAILS (§1). In route (c)/(a), the identities are PROVED (304), the AG row is CERTIFIED (arb, A3K ≤ 2.98477; template caveat §2.4), and κ ≤ 1.19172 is CERTIFIED. Still open: the M η-rows (§3b, POD) and N₃ data plus the loop in N₃ (§3c). With those inside ×2 / θ_S ≲ 4.9, the planning loop is < 1 (base 0.163) |
| 6 | **CLOSED structurally** (304 §5, C_ag/C_mv 0.00662 arb). The numeric n₀ (planning 2.886) waits on item 4 |

## Referee
**Verdict: ACCEPTED_WITH_NOTES.**
- Rerun: `ag307.py 21` (arb) reproduces ag307_N21.log exactly, apart from the timing line. `symchk.py` gives ALL EXACT, including the K1 identity. `check307.py 31` reproduces check307.log. The arithmetic checks: 0.17786 + 0.22580 + 0.0020 + 0.0017 = 0.4074; ε₀ = 0.13649; κ = 1/(1 − ε₀·1.17868) = 1.19172.
- The φ_τ-route FAIL (§1) is accepted. The τ-row inventory matches agrp_unified ROWS.
- **Caveats stand and are binding.** (i) The H→w transfer is the r8c-C2 template, not re-derived for the FV/K/ρ tables. The AG row is therefore CERTIFIED **conditional on the template**, and the ledger must carry the condition. (ii) TINY beyond η = 60 is asserted. The bound (poly deg ≤ 7, coef ≤ 8, e^{−η²/8}) gives < 1e-80, so it is true, but it is not enclosed. Enclosing it is a one-line fix in arb (`supR` to ∞ via the closed-form Gaussian tail) and is owed before the label CERTIFIED becomes unconditional.
- Nits: check307.log prints "kappa ≤ 1.22277" (the NP 21 value) while the doc uses 1.19172 (NP 61), so the label is stale. chkform.py's float line "(Kψ)′ − Gψ′ = K1" shows a 0.41 relative residual. That is an FD/normalisation artifact (I0 vs d⁻¹ constants), since sympy proves the identity exactly. Drop or fix that line so it can't mislead.
- §4 loop 0.163 and threshold 0.633 are planning values only. M rows and N₃ are OPEN, as stated.
