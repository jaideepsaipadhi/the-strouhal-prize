# 304: The level-3 rows (route (c) of 303), the Grönwall, and items 4 and 6

Scripts are in `scripts/a304/` (OMP_NUM_THREADS=1, each run takes seconds):

| script | what it does | log |
|---|---|---|
| `rows304.py` | arb: identities (P), (W), (E) → crude rigorous level-3 rows (AG, Z, ν∂ₓ²), ε-profile, item-6 comparison | `rows304.log` |
| `galk304.py` | float, **IND**: Hermite Galerkin in H for the sharp level-3 AG coefficient (numerical range and norm type); saves the maximisers | `galk304.log` |
| `check304.py` | float, fine grid: adversarial witnesses for (P), (W), (E) and the AG rows, plus the Galerkin maximisers re-evaluated in the r8c weight | `check304.log` |
| `chain304.py`, `sens304.sh` | a301/chain301 with LEVEL3 patches (planning: float on arb inputs) | `chain304.log`, `sens304.log`, `thr304.log` |

Run: `PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 rows304.py`; `python3 galk304.py 25 [eps]`; `python3 check304.py`; `bash sens304.sh`.

No other file is edited.

## 0. Verdict
| row / item | result | status |
|---|---|---|
| Level-3 pairing identity (P), tail skew (R3-c) | The skew is the explicit term ⟨2s f′, w⟩_tail. It costs only one derivative of the perturbation, and **no derivative of w beyond Q(w)** | **PROVED** |
| AG rows (C_L/Z/T analogues, R3-a) | crude arb: a₃^conv ≤ 9.285, a₃^Z ≤ 2.440 (**FAILS**, sum 11.7 > 1). Sharp (IND, H-Galerkin, reproduced in w): numerical range **0.0115**, norm type **0.225** | **REDUCED**: an interval Galerkin with tail bound is needed |
| M rows (F₀, F₁, B₀c_d, κ-fold, R3-a) | require **new derivative rows** sup\|∂_η f_r\|, sup_tail\|η f_r\|, sup_tail\|η ∂_η f_r\|, sup_tail\|η b\|, sup_tail\|η ∂_τ f_r\| (formulas in §2.3) | **OPEN (data/POD)** |
| ν∂ₓ² row (d₂ → d₃) | d₃ ≤ 0.01861, and the potential shift C_max/g_form ≤ 0.00914 (arb, crude) | **REDUCED** (same inherited caveats as d₂) |
| Source rows (R3-b) | N₃(S) = √(1+1/g)‖S′‖ + (‖S‖ + ‖2sS′‖_tail)/√g. **Route (c) changes the A-data norm to an H¹_w type**, so the loop back-map must be re-measured in N₃ | **OPEN (structural)** |
| X(τ₀) = 0 (R3-d) | k(τ₀) = 0 ⇒ w(τ₀) = 0; continuity needs only N₃(S) ∈ L²_loc, with no compatibility condition | **PROVED, conditional on R3-a/R3-b** |
| n₀, n₁, LkJ, m₂, loop, threshold | **planning only** (§4): loop 0.132, b0_A 10.0, threshold 0.6325, at θ_S := N₃(S)/‖S‖ = 1 | **not certified** |
| **item 4** | **OPEN.** Route (c) is viable at IND level with large slack, but three rows block certification: AG interval Galerkin, M derivative rows, and the N₃ data/loop norm | — |
| **item 6** | Lemma 300's comparison now holds **independently of sup X**: N₁/N₀ = g·s1g = 1.4039, C_ag/C_mv = **0.00662** (arb) | **CLOSED structurally; comparison certified.** B's numeric n₀ still waits on item 4 |

## 1. Setting and the four identities (all PROVED)
The setting:
- L = ∂² + (η/2)∂ + 1, with the r8c weight w = e^{2m} (R = 7, λ₀ = 0.98, c = 1.73) and s = √(η²/16 − c) on the tail.
- k = (I − εT̃)φ, with φ odd and flux-free; ψ := Lφ and **w := Lk**. Both ψ and w are flux-free (f(Lu) = 0).
- The k-equation (A_ROUND4 Round 5): k_τ = Lk + εLT̃φ + εZφ + M + E_ν + S, with Z = T̃/2 − G̃.
- Level 3: X² = ‖w‖²_w and w_τ = Lw + L(Pk) + LS.

The four identities:
- **(P)** ⟨Lf, w⟩_w = −⟨f′, w′⟩_w + ⟨2s f′, w⟩_{w,tail} + ⟨f, w⟩_w. *Proof:* integrate by parts once. e^{2m} is continuous at R, so there are no point terms. The coefficient η/2 − 2m′ is 0 on the core and 2s on the tail. ∎
  Hence |⟨Lf, w⟩| ≤ N₃(f)·√Q(w), with N₃(f) := √(1+1/g)‖f′‖ + (‖f‖ + ‖2sf′‖_tail)/√g.
- **(W)** ‖w′‖² ≤ Q(w) + ‖w‖². *Proof:* Q(w) = ‖w′‖² − ⟨2sw′, w⟩_tail − ‖w‖², and ⟨2sw′, w⟩_tail = −s_R w(R)²e^{2m(R)} − ∫(s′ + 2sm′)w²e^{2m} ≤ 0. ∎
- **(E)** For any odd decaying u: ‖Lu − u‖² = ‖u″‖² − ½‖u′‖² + ∫_tail ηs u′²e^{2m}.
  *Proof:* ⟨u″, ηu′⟩_w = −½∫u′²(1 + 2ηm′)e^{2m}, and ¼η² − ηm′ is 0 on the core and ηs on the tail. ∎
  This weighted elliptic estimate also controls ‖(η/2)u′‖ and ‖2su′‖_tail (since s² ≤ ηs/4).
- **(K)** LT̃φ = T̃ψ − ½T̃φ + 2B̃φ (agrp_phi, sympy-checked). Hence ψ = w + εKψ with Kψ := LT̃φ, and ‖ψ‖ ≤ κ‖w‖, where κ = 1.266552 is 282 Lemma K (static, unaffected by 299).

**Level-3 inequality.** With N₃(Pk) ≤ a₃√Q(w):
  dX²/dτ ≤ −2(1 − a₃)Q(w) + 2N₃(S)√Q(w) ≤ −g(1 − a₃)X² + N₃(S)²/(1 − a₃).
This is the 265/270 ODE with Q replaced by X² and S by N₃(S), so the agrp_unified cell machinery applies verbatim.

**Readouts** (static; gap applied only to φ and w):
- n₀ ≤ κ sup X/g;
- n₁ ≤ s1g κ sup X;
- LkJ ≤ sup X (so XF = 1);
- m₂ uses the **static** level-2 a, because ‖Pk‖ ≤ a X is an operator bound and not the false dynamics.

## 2. The rows

### 2.1 AG rows (εLT̃φ and εZφ): crude arb FAILS, sharp IND has large slack
**Crude arb (`rows304.log`).** All coefficients are sup\|G^(j)\|, H-norms of ηG^(j) (an upper bound, since w ≤ e^{η²/4}), and |d⁻¹y| ≤ (J₀/2)^{½}‖y‖_w with J₀ = ∫₀^∞ 1/w. The readouts per √Q(w) are:

| ‖w′‖ | ‖w‖ | ‖ψ‖ | ‖ψ′‖ (Neumann) | ‖φ‖ | ‖φ′‖ | ‖φ″‖ (E) |
|---|---|---|---|---|---|---|
| 1.42477 | 1.01488 | 1.28539 | 5.89751 | 1.32392 | 1.85863 | 2.92160 |

This gives **a₃^conv(ε₀) ≤ 9.28517** and **a₃^Z(ε₀) ≤ 2.43975**. That is useless: the crude Φ- and d⁻¹-bounds and the H-norm tails dominate.

**Sharp (IND, `galk304.log`).** The quantity is sup_φ ⟨Lf, w⟩/Q(w) over odd flux-free φ, with f = εLT̃φ + εZφ. It is a generalised eigenvalue problem in the Hermite basis, where the pairing is exact for w in span.

| ε | numerical range [min, max] | norm type √(Q(f)/Q(w)) | level-2 check sup‖f‖/‖w‖ (r8c bound a_g 0.449) |
|---|---|---|---|
| ε₀ = 0.13649 | [−0.204, **0.01146**] | **0.22497** | 0.168 |
| 0.75 ε₀ | max 0.00841 | 0.16344 | 0.122 |
| 0.5 ε₀ | 0.00549 | 0.10569 | 0.079 |
| 0.25 ε₀ | 0.00269 | 0.05133 | 0.038 |

- The values are converged in N (15/25/35 agree to 4 digits).
- a/ε is increasing, so 1.6483ε is an upper profile.
- Re-evaluated **in the r8c weight** on the saved maximisers, the numbers reproduce: 0.01146 and 0.22510 (`check304.log`).

**Status: REDUCED.** What closes it is an arb version of agrp_phi's `refined()` (Galerkin plus HS tail) for the form-level operator Λ^{½}(εK + εZL⁻¹)(I − εK)⁻¹Λ^{−½}, together with an r8c-C2 type H→w transfer. The target is ≤ 0.3, against 0.0115/0.225 IND.

There is no separate T or C_L analogue: the Neumann step uses the certified level-2 κ, and T enters only through κ and l.

### 2.2 ν∂ₓ² (d₂ → d₃)
In physical variables, [L, ν∂ₓ²] = 2ν²∂ₓ∂_y² up to sign. In τ-units this puts −(2ν/x)∂_η²(D+p)k into the w-equation. Integrating by parts once:

  (2ν/x)|⟨∂_η²(D+p)k, w⟩_w| ≤ (2ν/R₀)‖∂_η(D+p)k‖(‖w′‖ + (R/2)‖w‖).

To bound ‖∂_η(D+p)k‖ ≤ ‖w′‖ + ‖(Pk)′‖ + (½+p)‖k′‖ + ‖(η/2)k″‖, the pieces are:
- (E) with u = k, and then with u = k′ (using L(k′) − k′ = w′ − (3/2)k′);
- 288 Lemma F for ‖k‖ and ‖k′‖ (k carries G′).

Results:
- ‖(η/2)k″‖ ≤ 8.577√Q.
- **d₃ ≤ 0.018611** (crude: it includes the crude AG ‖(Pk)′‖).
- The weight's x-commutator is the same q-potential as at levels 1 and 2. It is booked as **C_max/g_form = 0.009136**.

Inherited caveats (unchanged from d₂):
- the (ν/x)² E_ν term inside k_τ is not written (A_ROUND4 l.596);
- the x = R₀ trace term is interface data;
- the M part of ‖(Pk)′‖ and ‖S′‖ go to rows 2.3 and R3-b.

### 2.3 M rows: exact list of what is missing (OPEN, POD)
Write each piece as e^{−τ/2}×(coefficient). Then:

| piece | level-3 N₃ bound needs | rows available |
|---|---|---|
| zero order c·k (F₀, F₁) | sup\|c\|, **sup\|∂_η c\|**, **sup_tail\|ηc\|, sup_tail\|η∂_η c\|** | F₀ʳ, F₁ʳ only |
| κ-fold, written as (κ⁻¹−1)w | sup\|f\|/(1 − e₀F₀), **sup\|∂_η f\|** (the factor is on w, so it costs √(1+1/g)·cw) | F₀ only |
| drift b k′ | B₀, b′ = ∂_τf (F₀τ ✓), **sup_tail\|ηb\|, sup_tail\|η∂_τ f\|**, and ‖k″‖ via (E) | B₀, F₀τ |

The bold rows do not exist. sup_tail\|ηb\| is the row Referee 265 R2 already required. **This is the second blocker.**

### 2.4 Source and data norm (R3-b): structural
⟨LS, w⟩ needs S ∈ H¹_w (the H⁻¹ duality is sharp; no IBP removes S′). So route (c) measures A-data in N₃, not in L²_w. This has two consequences:
- (i) η-derivative data rows are needed (Gaussian-localised εMf₀ needs sup\|∂_η f₀\|, sup\|∂_η∂_τ f₀\|);
- (ii) the Biot–Savart loop (agrp_unified V/W, kernels μ_u, μ_v, Gerf) must bound its output in N₃.

Both are **OPEN**. This is a real cost of route (c), and 303 did not list it.

### 2.5 X(τ₀) = 0 (R3-d)
- φ(τ₀) = 0 (221/300), so k(τ₀) = 0 and w(τ₀) = Lk(τ₀) = 0 for smooth approximants S_n.
- The level-3 inequality gives sup X_n² ≤ C∫N₃(S_n)², with no compatibility condition (it would first be needed at level 4).
- Lk_n is Cauchy in C(L²_w), so X(τ₀) = 0.

**PROVED, conditional on §2.1–2.4.**

## 3. Adversarial checks (`check304.log`; float, h = 2·10⁻³, η ≤ 140)
Witnesses: the 299/301 tail families (12/24, 30/60), straddling R (6.5/13 and 7.2/3), core-oscillatory sin(6η) and sin(15η), the G‴ mode, a near-flux core pair, and the two Galerkin maximisers.

| check | result |
|---|---|
| (P) identity | relative error 1e-5 to 3e-3. This is finite-difference error and shrinks with h |
| (W) slack (Q + ‖w‖² − ‖w′‖²)/X² | ≥ 0 in all witnesses (min 1.9e-5 on the near-flux pair, which is tight) |
| (E) identity | relative error ≤ 3e-4 |
| AG ratio ⟨Lf, w⟩/Q(w) | ≤ 0 on all hand witnesses: tail ones ~0 (f is Gaussian-localised), core −0.01 to −0.07. Maximum **0.01146** on the Galerkin maximiser. Never above the IND 0.225 or the crude 11.7 |

The hand witnesses do not break any row. Only the optimiser reaches the IND supremum.

## 4. Level-3 Grönwall and loop: PLANNING (R₀ 300, D 1.47, QT 0, κ 1.266553)
Inputs:
- a₃(s) = 1.6483ε(s) [AG, IND norm type] + Δa(e(s)) [M rows: stand-in = level-2 rows] + 0.02775 [d₃ + C_max/g_form];
- data unit N₃(S), with θ_S = N₃(S)/‖S‖.

| variant | a₃(τ₀) | Γ₁ | n₀ / n₁ / LkJ / m₂ | b0_A | **loop** | Z2 (291 form) | **threshold (b 294)** |
|---|---|---|---|---|---|---|---|
| base (θ_S = 1) | 0.4838 | 1.230 | 2.735 / 3.840 / 2.097 / 4.846 | 10.00 | **0.1324** | 1629.73 | **0.6325** |
| AG = numerical range (0.084ε) | 0.2703 | 1.106 | 2.735 / 3.840 / 2.097 / 4.560 | 9.80 | 0.1200 | — | — |
| M rows ×2 | 0.7165 | 1.466 | 3.155 / 4.430 / 2.419 / 6.689 | 12.32 | 0.1866 | — | — |
| AG ×2 (3.3ε) | 0.7092 | 1.457 | 3.112 / 4.369 / 2.386 / 6.181 | 11.85 | 0.1771 | — | — |
| θ_S = 2 | 0.4838 | — | 5.47 / 7.68 / 4.19 / 8.40 | 19.09 | 0.2491 | — | — |
| θ_S = 3 | 0.4838 | — | 8.21 / 11.52 / 6.29 / 11.94 | 28.17 | 0.3818 | 1681.7 | 0.6526 |
| θ_S = 4 | 0.4838 | — | 10.94 / 15.36 / 8.39 / 15.49 | 37.26 | 0.5303 | — | — |
| crude arb AG (11.7) | > 1 | — | — | — | **FAIL** | — | — |

(297, for comparison: loop 0.3230 and threshold 0.6430.)

- The loop stays < 1 for θ_S up to ≈ 7.
- The crude rigorous AG row fails outright. So **no certified n₀, n₁, LkJ, m₂, loop or threshold exists.**
- In the planning chain the ε_ell part (c_h, m₃) uses a₃, not the static a. That is a minor planning approximation.

## 5. Item 6 (Lemma 300) with the level-3 readouts
- Both readouts come from the same sup‖ψ‖: N₀ = sup‖ψ‖/g and N₁ = s1g·sup‖ψ‖.
- So |φ(η_b)| ≤ e^{−η_b²/8}√(g·s1g)·N₀. The ratio N₁/N₀ = g·s1g = **1.40389** is a fixed arb constant, far below the 3.2e4 tolerance.
- C_ag = 0.062619 and C_mv(4.85) = 9.45756, so **C_ag/C_mv = 0.006621** (arb).
- The comparison C_ag < C_mv, and hence Δln B ≤ 0, is therefore **unconditional on the value of sup X**.
- **Item 6: CLOSED structurally, with the comparison certified.** Only the numeric n₀ inside B waits on item 4.

## 6. Status and what closes item 4
1. **AG row:** an interval Galerkin (agrp_phi `refined()` with HS tail) for the level-3 form operator, plus the H→w transfer. The target is ≤ 0.3; the IND value is 0.225 (norm) or 0.0115 (range). This is CPU-only.
2. **M derivative rows** (§2.3): POD from the orbit.
3. **N₃ data norm:** η-derivative rows for εMf₀, and the loop back-map in N₃ (new kernel constants).

Then rerun `sens304.sh` with A3K and the rows, and assemble.

**Alternative worth one look** (not developed here): differentiate the φ-equation in τ. h = φ_τ satisfies (I − εT̃)h_τ = Lh − ε(G̃ + T̃/2)h + (ε/2)G̃φ + g_τ, which is **exactly the R3.3 level-1 structure**. That level is diagonal in w, so it has no skew, and it uses the certified level-1 constants. Then ‖Lφ‖ ≤ (1+εT)‖φ_τ‖ + ε‖G̃‖‖φ‖ + ‖g‖ is a static readout. It needs **no new operator rows**. Its cost is the D_τ data row (IND t ≈ 8–35) and h(τ₀) = (I − ε₀T̃)⁻¹g(τ₀) ≠ 0.

| item | status |
|---|---|
| 4 | **OPEN.** Route (c): identities PROVED, d₃ and C_max REDUCED (crude arb), AG REDUCED (crude arb fails at 11.7; IND 0.225), M rows and N₃ data OPEN. Planning: loop 0.132, threshold 0.6325 at θ_S = 1 |
| 6 | **CLOSED structurally.** The Lemma 300 comparison is now certified independently of sup X (C_ag/C_mv = 0.00662) |
