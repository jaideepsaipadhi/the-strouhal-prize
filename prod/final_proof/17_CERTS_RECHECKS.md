# 17 — Mechanical items: arb certificates and re-checks (List I #9, #10)

Date 2026-09-27. Scripts in `cert/`. Labels: **COMPUTED-RIGOROUS** means an arb run completed in this session. **SCRIPT READY (POD)** means the script exists and was spot-checked, but the full run has not been done. **NOT CERTIFIED** means what it says. No other .md file was edited.

## Summary table

| item | status | certified value (vs value in use) | margin |
|---|---|---|---|
| N₀ (13 §K) | COMPUTED-RIGOROUS | N₀ ∈ [1.73732, 1.73987] | 13 uses 1.7386, which is inside the enclosure. **Use N₀ ≤ 1.7399** (+0.07 %). |
| N₁ (13 §K) | COMPUTED-RIGOROUS | N₁ ∈ [2.38999, 2.39025] | 13 uses 2.3901. **Use N₁ ≤ 2.3903** (+0.01 %). |
| μ̄_k, sup over \|k\| ≥ 1, Ω ∈ [0.45, 0.52] (12 §5.1) | COMPUTED-RIGOROUS | sup_k μ̄_k ≤ **1842.88** (k = 1, Ω = 0.45) | 12's claim "≤ 1.85e3" holds, with 0.4 % margin |
| 08 boxes (float intervals → arb) | SCRIPT READY (POD); arb spot-check done | critical boxes in arb: Q_v ≤ 25.0021, Q_q ≤ 19.5012 | **the float leaves exceed 08's targets 25.0 / 19.5 in arb by ≈1e-4**; see §2 |
| c_M, c₀_M (12 §5.2) | **NOT CERTIFIED** | argmax box only: W²M ≤ 14.35 in arb (float 13.39) | script is partial and not pod-ready; see §1.3 |
| 11 WHC truncation in N | DONE (float study) | μ₀, μ₁ converged to < 2 %. **μ_k for k ≥ 2 is NOT converged at N = 20** (up to +15 % at N = 40, still rising) | parts B/C need the pod; see §3 |
| 10 A.2 flux sign vs Theorem M | CHECKED: consistent | – | one convention check remains; see §4 |
| 11 WHC under 12/13 norms | CHECKED: qualitative conclusions survive; constants do not transfer | – | §5 |
| ASM §2.1 parity typo | CONFIRMED typo | – | §6 |
| RERUN-65 env patches | CONFIRMED (unset env gives Re = 50, A = 2.14392041748147); **one unpatched float block found** | – | §7 |

---

## 1. arb certificates: 12 / 13 kernel constants

### 1.1 N₀, N₁ — `cert/N01_mu_cert.py N` (COMPUTED-RIGOROUS)

Definitions: N₀ = ∫₀^∞|K₀(e^{iπ/4}s)| s ds and N₁ = ∫₀^∞|K₁(e^{iπ/4}s)| s ds.

acb.integral cannot be used here. arb's complex K_n inflates the radius of any non-point ball (a ball of radius 5e-3 at |z| = 6 gives ±93). So the certificate uses a midpoint rule with a rigorous Lipschitz remainder instead:

- **Per panel.** On each panel [s₀, s₁], ∫ f ∈ h·f(mid) ± (h²/4)·L.
- **Lipschitz constant L.**
  - For n = 0: L = K₀(s₀/√2) + s₁K₁(s₀/√2).
  - For n = 1: L = s₁K₀(s₀/√2).
  - These use (zK₁)′ = −zK₀, K₀′ = −K₁ and |K_n(w)| ≤ K_n(Re w), with K_n decreasing.
- **Panels.** End points are exact dyadics. The step is min(h, s₀/100), so the log and 1/s ends stay small.
- **Precision.** The point values |K_n| are retried at 64 → 512 bits until the relative radius is ≤ 1e-9. arb's complex K_n loses up to ~2¹⁰⁰ for 20 < |z| < 60 at fixed precision, and a first attempt gave nonsense because of this.
- **Head [0, 1e-6].** Closed form from ∫xK₀ = 1 − cK₁(c), and xK₁ ≤ 1 for n = 1.
- **Tail [60, ∞).** Uses √x·eˣK₀ ↑ √(π/2) and √x·eˣK₁ ↓ (Baricz). The tail is ≤ 1e-17.

Runs:

| constant | step | enclosure | time |
|---|---|---|---|
| N₀ | h = 2e-3 | [1.73616, 1.74103] | 23 s |
| N₀ | h = 1e-3 | [1.73732, 1.73987] | 44 s |
| N₁ | h = 2e-3 | [2.38911, 2.39112] | 4 s |
| N₁ | h = 2.5e-4 | [2.38999, 2.39025] | 27 s |

Self-referee:
- The nested enclosures are consistent.
- The float values (scipy quad, 1.7385937 and 2.3901166) lie inside both enclosures.
- For a tighter N₀, run `python3 cert/N01_mu_cert.py N` on the pod with h = 2.5e-4 (~3 min).

**Downstream:** 13's K* = (2C_U^W N₁)²/(νΩ) moves by +0.02 %, which is negligible. The N₀ terms move by +0.07 %.

### 1.2 μ̄_k — `cert/N01_mu_cert.py mu K k0` (COMPUTED-RIGOROUS)

The proof of the bound has four steps.

**Step 1: a closed-form θ-integral.** Use √(1+ru) ≤ 1 + ru/2 with u = 1 − cos θ. Then the θ-integral is exact:
 ∫₀^{2π} e^{−aru}(1 + ru/2) dθ = 2π e^{−ar}[I₀(ar)(1 + r/2) − (r/2)I₁(ar)].

This gives U_k ≥ μ̄_k (12's majorant, verbatim otherwise) as a 1-D integral:
 U_k = |k|/(2πν)·√(π/(2α))·2π·∫₀^∞ √r √(1+r) e^{−κr} [scaled I₀(1+r/2) − (r/2)·scaled I₁](ar) dr.
- It is evaluated by acb.integral on [1e-6, 60/κ + 200], with analytic-flag checks. The real-argument scaled Bessel I is well behaved.
- Head bound: ≤ 2·eps^{3/2}.
- Tail bound: e^{−κS}·polynomial/κ³.
- The relaxation costs < 0.01 %: U₁ = 1842.874 against 12's float μ̄₁ = 1842.

**Step 2: monotone in Ω.** U_k depends on Ω only through α^{−1/2}e^{−κr}, and α = Re q and κ = α − a both increase with Ω. So Ω = 0.45 is the worst endpoint. As a spot-check, U₁(0.52) = 1197.13, which matches 12's table.

**Step 3: k = 1..44, exact.** Runs cover k = 1..12, 13..22 and 23..44.
- U₁ = 1842.874, U₂ = 470.10, U₃ = 215.49, U₅ = 84.54, U₁₀ = 28.15, U₂₀ = 12.83, U₄₀ = 8.10, U₄₄ = 7.76.
- These reproduce 12's table to the digits shown.

**Step 4: all k ≥ 45, crude uniform bound.**
- Use θ-integral ≤ 2π(1 + 1.5r) (from e^{−as} ≤ 1 and W ≤ √((1+r)(1+2r)) ≤ 1 + 1.5r), α ≥ y := √(kΩ/2ν) and κ ≥ y − a.
- Then μ̄_k ≤ 2√(π/2)/Ω·[Γ(3/2)(y/(y−a))^{3/2} + 1.5Γ(5/2)y^{3/2}(y−a)^{−5/2}].
- This is decreasing in y > a and in Ω. At k = 45 it gives **≤ 321.51**.
- Self-referee catch: the first version of this bound dropped the factor 2 of the full circle and gave 160.76. It was corrected and re-evaluated. The conclusion is unchanged, since 321.5 < 1842.

**Result:** sup_{|k|≥1, Ω∈[0.45,0.52]} μ̄_k ≤ 1842.88.

Self-referee:
- A rerun of U₁ at 128 bits gives 1842.874126 ± 3e-7, in agreement.
- Coverage: every integer k in 1..44 has a completed line in `N01_mu_cert.log`. The k = 1..12 chunk run was killed after k = 12, and k = 13..22 was rerun separately.

### 1.3 c_M, c₀_M — `cert/cM_bb.py` (NOT CERTIFIED)

What the script does:
- A z-box branch and bound. Each box gets t-panels with arb evaluation of the exact symbolic ∇K (ν passed as the exact arb 2/65).
- The t ∈ [0, t₀] and [T, ∞) pieces are bounded through self-similarity: |y|³|∇K(y,t)|_F = g(|y|/√(νt)), with g* ≤ 0.690 by a 1-D arb scan; the static limit is 2/π.

Spot-check on the float argmax box r ∈ [1, 1.0001], θ ∈ [0.1599, 0.1601]:
- W²M ≤ 14.35 in arb, against the float value 13.39.
- The excess is linear in the panel width: 21.8 → 15.8 → 14.7 → 14.35 as the width cap goes 0.02 → 0.001.

Why the script is not pod-ready:
1. **Boxes touching the wake axis (θ = 0) fail.** There |y| = |z − te₁| can vanish. The closed-form kernel then has (1 − e^{−u})/rⁿ cancellations, and arb balls blow them up. The fallback G_k* = sup|∇k| from a naive scan came out at 4e4, a pure overestimation artefact.
   - Needed: evaluate ∇K for small u through the entire series of (1 − e^{−u})/u (a Taylor form), plus the elementary lemma G0 (|∇k| bounded near ξ = 0).
2. **The far field |z| > R needs an asymptotic lemma.** The profile tends to 6.69, and no lemma for this exists yet. This is the analogue of 07's Lemma C route.
3. **c₀_M (|z| < 1) is not attempted.** It needs a Stokeslet-limit scaling near z = 0.

Until these are done, **c_M = 13.40 and c₀_M = 0.2034 stay INDICATIVE**. They enter only the flux-inverse constant 3.82e3, which 12 already labels INDICATIVE and ~200× loose. A cheap alternative: certify a looser c_M directly in the form needed. 07's c_E = 8.34 certificate machinery (`cE_bb.py`, kern_sym2) handled the same cancellation with a symbolic series; reuse its representation for ∇K rather than the raw lambdify.

## 2. 08 EXT-BDRY boxes in arb — `cert/extbd_arb.py`

The script is a line-by-line arb port of `scripts/extbd_cert.py`:
- It uses the same majorants Φ₀, Φ₁, Φ_N and the same reduction.
- The φ-partition is reused from the float code; it only needs to cover [−π, π], and its end points are set to the exact ±π.
- cos and sin use range enclosures (end values plus ±1 at interior extrema).
- Squares use interval squaring. Ball squaring had given a 6 % overestimate on the first attempt.
- θ is covered up to the exact π. The float code stops at fl(π), a 1e-16 gap.

Spot-check on the two float-critical leaves (`python3 cert/extbd_arb.py worst`, 0.1 s):

| leaf | float Q_v, Q_q | arb Q_v, Q_q |
|---|---|---|
| R ∈ [100.25, 100.5], θ ≈ 1.32 | 24.99941, 19.02587 | 25.00206, 19.02790 |
| R ≈ 4.84e5, θ ∈ [0, 7.7e-4] | 20.71650, 19.49972 | 20.71810, **19.50122** |

**Finding.** In arb, the critical float leaves do NOT pass 08's targets 25.0 / 19.5. The excess is 1e-4 relative. The likely cause is that ball products (radius = |m₁|r₂ + |m₂|r₁ + r₁r₂) are slightly wider than 4-corner interval products. It is not evidence that the float bound was wrong. However, 08's quoted "Q_v ≤ 25.0, Q_q ≤ 19.5" is not yet an arb fact.

- **Pod command:** `cd /root/cyl/prod/final_proof/cert && python3 -u extbd_arb.py full 25.01 19.51 | tee extbd_arb.log`. Estimated 20–60 min on one core (~0.05 s per box; the float run needed 17,414 evaluations).
- If it passes, quote **Q_v ≤ 25.01 and Q_q ≤ 19.51** (+0.04 % / +0.05 %). You may first try `full 25.0 19.5`: finer subdivision may recover the float targets.
- The tail |x| ≥ 1e6 (`extbd_tail.py`) is already arb.

## 3. 11 WHC — convergence in the Hermite truncation N

`scripts/whc65.py N` parts A1/A2 were run at N = 20, 30, 40 (logs `cert/whc_N{20,30,40}.log`, each ≤ 55 s; part B and part C did not finish in the sandbox window).

μ_k(R) at R = 300 (k = 0..6):

| N | values |
|---|---|
| 20 | 3.085 0.773 0.373 0.233 0.164 0.126 0.102 |
| 30 | 3.085 0.781 0.400 0.253 0.176 0.133 0.107 |
| 40 | 3.085 0.783 0.413 0.267 0.188 0.141 0.112 |

- μ₀ is converged. μ₁ has converged to about 1.3 %.
- **μ₂..μ₆ grow by 10–15 % from N = 20 to N = 40 and are still growing.** 11's N = 20 numbers therefore underestimate the k ≥ 2 ladder entries.
- The block constants s_k and M_k (A2) at R = 100 are identical at N = 20 and N = 30.

Impact:
- 11's Perron root and G(R₀) are dominated by the 0↔1 two-cycle (μ₀, μ₁), so the effect should be modest. But the rows k ≥ 2 enter the rowmax in G.
- **11's G = 1.57 at R₀ = 300 and the "≈ 4.8" factor are not yet N-converged.**
- **Pod command:** `for N in 40 60 80; do python3 -u scripts/whc65.py $N > cert/whc_full_N$N.log; done`. This runs parts A, B and C; C takes ~5 min per R.
- Also consider widening the η grid: at N = 80 the Hermite functions reach |η| ≈ 2√N ≈ 18 < 22, which is still OK.

## 4. Re-check: 10 A.2 / R1 flux-term sign vs Theorem M (mid_bmir_MIRROR §3, mid_bmirrow_ROWS §§2–3)

- **Operator.** Theorem M's operator is ikΩω = ∇·(ν∇ω − e₁ω + F). The vorticity equation ω_t + (e₁ + ũ)·∇ω = νΔω with div ũ = 0 gives **F = −ũω**, as 10 states. bmirrow's F_k = −Σ(ū_jω_q + ω̄_ju_q) is its q-linear part, with the same sign.
- **Conormal.** It is ν∂_rω + F_r (the outward normal of E is −e_r). On a true solution this gives R∂_rω = (R/ν)N − (R/ν)F_r, so the Robin row carries −(R/ν)F_r. This matches (A1) and bmirrow's C_{k,m} = −(R/2πν)∮F_r…, sign for sign.
- **Removing the defect.** This requires adding +(R/ν)F_r = −(R/ν)ũ_rω = −(1/ν)(∂_θψ̃·ω) to the row, using ũ_r = R⁻¹∂_θψ̃. This is **exactly R1's added term −(1/ν)(D_θψ̃·ω)_k**, placed inside the rs̄_k bracket as (A1) requires. **Sign: CONSISTENT.**
- **Remaining conditions (not sign issues):**
  - (a) The code's stream-function convention must be u_r = r⁻¹∂_θψ, i.e. u = (∂_yψ, −∂_xψ). If the code uses u = (−∂_yψ, ∂_xψ), the added term flips. Check this in spec_core (one line; not done here).
  - (b) 10's referee items 1–2 still apply: the x̄×x̄ part of ũω goes to Y₀, and the trace constant is on the exterior side.

## 5. Re-check: 11 WHC conclusions under the 12/13 norms

- **(i) Phase resonance [P, model].** This is a property of the operator, not of the norm. **Survives.**
- **(iv) "No diagonal weight makes the ladder contractive".** The ℓ¹_ρ(1+|k|) harmonic weight of 12 §6 is again a diagonal similarity. **Survives.** The Wiener weight does not rescue contractivity either.
- **Lemma W (Volterra/Gronwall, finite amplification for every R₀).** It is structurally norm-independent: it needs only a block-propagator bound M and an x-integrable coupling strength.
  - Under 12, the blocks are W-sup velocity-form Oseen resolvents (λ = ikΩ̄), not 11's Hermite-L² vorticity envelopes. H1 (M) and the coupling μ_k must be re-derived in 12's X_ext/Y_ext.
  - The Gronwall matrix norm in weighted ℓ¹_k is the weighted max column sum, not ℓ^∞_k. The link factor (1+|k±1|)ρ^{|k±1|}/((1+|k|)ρ^{|k|}) ≤ 2/ρ changes G by at most that factor.
- **Verdict.** The qualitative conclusions (i), (iv) and "contractivity not needed" survive. **11's numbers (G, the factor ≈ 4.8, R₀ = 300) do NOT transfer.** A norm-transfer lemma (Hermite-L² similarity ↔ W-sup velocity, x > R₀) is missing, which is new leaf WHC-NT.
- Also (13): the WHC ladder lives at |k| ≤ a few, entirely below the tail window k₀ ≈ 26. So it is part of the certified core, not the Neumann tail.

## 6. Re-check: ASM_THEOREM §2.1 parity (sources/ASM_THEOREM.md lines 48–49)

- **Derivation.** S: (x, y, t) ↦ (x, −y, t + T/2) with ω ↦ −ω. So ω(x,y,t) = −ω(x,−y,t+T/2). In harmonics with s = Ωt this gives ω_k(x,y) = −(−1)^k ω_k(x,−y) = (−1)^{k+1}ω_k(x,−y).
- **Consequences.**
  - k = 0: ω₀ is odd in y (the mean shear layers have opposite signs).
  - Odd k: ω_k is even in y.
- **ASM §2.1 states the reverse. CONFIRMED TYPO.** 09 §1.3 and 12 §2.3 have it right.
- **Suggested wording:** "odd k: ω_k even in x₂; even k (incl. 0): ω_k odd in x₂ (zero circulation)."
- **The parenthetical is fine.** The class with "zero lift and zero circulation" is correctly the even-k class; only the parity words are swapped.
- **Downstream.** Anything that used §2.1 literally to place circulation (Obstruction B) at even k should be re-read. 12 §2.3 and 09 already use odd k.

## 7. Re-check: RERUN-65 script patches (scripts/agrp_*.py)

- **Parameterised files.** CL, f0off, gamma_table, phi, r7a, r8a, r8b and r8c read `PPL_NU` (default 0.04) and `PPL_D` (default 1.52).
- **ν-free files.** A345, T0_even and T_rigorous contain no ν or D. They use the scaled Hermite operators, so no patch is needed.
- **Reproduction check.** `env -u PPL_NU -u PPL_D python3 scripts/agrp_gamma_table.py` prints ν = 0.04, D = 1.52 and **A = 2.14392041748147389…**, plus the Re = 50 Γ table (threshold R₀ > 47.399). An independent arb evaluation of 1.52/√(4π·0.04) gives 2.14392041748147 ± 5e-15. **CONFIRMED.**
- **Found: an unpatched block.** In `agrp_f0off.py` Part 2 (the float sanity check, lines 72–84), `A = 12.5` (= 1/(2ν) at Re = 50) and the factor `0.2` (= √ν at Re = 50) are hard-coded.
  - At Re = 65 they should be 16.25 and √(2/65) = 0.1754.
  - This block is non-rigorous and skipped with `--nocheck`, so no certified number is affected. But its "sanity" output at Re = 65 is meaningless unless it is patched to use `_NU`. (The script was not edited.)

## Pod commands (collected)

```
cd /root/cyl/prod/final_proof
python3 -u cert/extbd_arb.py full 25.01 19.51 | tee cert/extbd_arb.log          # 08 in arb (~20-60 min)
for N in 40 60 80; do python3 -u scripts/whc65.py $N > cert/whc_full_N$N.log; done   # 11 N-convergence incl. parts B, C
python3 cert/N01_mu_cert.py N                                                    # optional tighter N0 (edit h to 2.5e-4)
```
c_M / c₀_M: no pod command. The script needs the small-u series form first (§1.3).
