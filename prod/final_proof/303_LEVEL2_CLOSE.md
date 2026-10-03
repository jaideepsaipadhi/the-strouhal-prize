# 303: Attempt to close item 4 (level 2) after 301

Scripts are in `scripts/a303/`:
- `galerkin.py`: Chebyshev Galerkin on the admissible class (odd, flux-free, with the R-kink transmission v′(R⁺) = v′(R⁻) − s_R v(R)), float64
- `curve.py`, `maxvec.py` → `bprime303.log`
- `level3.py` (mpmath, 40 digits) → `level3_303.log`

No other file is edited.

## 0. Verdict
| route | result |
|---|---|
| (b′) sharp level-2 form | The **sharp constant is computed, not certified**: sup T/Y² = **0.6175** on the admissible class (converged in L and N). The route **cannot close the chain** whatever the certification, because the a-budget leaves no room (§1) |
| (c) level 3, E₃ = X² = ‖Lk‖²_w | **The unperturbed flow closes exactly, with no skew loss:** d/dτ X² = −2Q(Lk) ≤ −2gX² (§2). The perturbed chain needs new H¹-level rows, which are **OPEN** |
| (d) Duhamel / maximal regularity | not attempted. It needs the same new rows as (c) |
| **item 4** | **OPEN, reduced further.** The obstruction moves from "skew commutator" to "level-3 rows". There are no certified n₀, n₁, LkJ or m₂, and the loop and threshold were not recomputed |
| **item 6** | **Unchanged:** CLOSED structurally, numbers CONDITIONAL. Lemma 300 tolerates n₁/n₀ ≤ 3.2e4, and §2.3 gives n₀ ≤ sup X/g and n₁ from Q(k) ≤ X²/g once level 3 is certified |

## 1. (b′): the sharp level-2 quadratic form, and why it is fatal anyway
Notation as in 301. T := 2⟨Dv, Hv⟩_tail (both tails), Y = ‖H_δ v‖_pw, and Q̂ = ⟨H_δ v, v⟩ = Q − s_R v(R)².

Generalized eigenvalues on the admissible class (L = 60/80 and N = 40/80 vs 50/100 agree to 9 digits):
- min Q̂/N = ĝ = **0.88544**;
- the unperturbed rate is min(2Y² − T)/Q̂ = **1.9454** (consistent with the 301 witnesses, ≥ 1.97);
- **θ\* = sup T/Y² = 0.61749**. Its maximiser has Q̂/N 1.94, so it is a junction-scale function and not a far-tail one;
- the trade-off c(θ) = sup (T − θY²)/Q̂ is

| θ | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 |
|---|---|---|---|---|---|---|
| c(θ) | 11.39 | 4.67 | 2.40 | 1.24 | 0.536 | 0.066 |

**Budget.** The chain has a(τ₀) = 0.6842 (a_g 0.4488, Da 0.2311, d2 0.0043; R₀ 300, 297-AT levers). With dissipation −2Y² + T, the level-2 inequality becomes ρ′ = 1 − a − θ/2, with rate ρ′ĝ − c(θ).
- At θ\*, ρ′(τ₀) = **0.007**.
- At θ = 0.5, ρ′ = 0.066 against c = 0.536, which gives a negative rate and a source factor 1/ρ′ ≈ 15.
- Planning run of chain301 with DHALF = 0.3 (≈ θ\*/2): **loop 83.4, n₀ 20.4, LkJ 89 → FAIL**.

So rigorous certification of θ\* (core 1F1 data plus a constant-coefficient tail comparison) would not help, and it was not done. Every Q-level route that pays for T out of Y² dies on a₀. (The planning chain is float on arb inputs.)

## 2. (c): level 3 is skew-free
**2.1 Identity.** Lk is odd and flux-free: ∫η(k″ + ηk′/2 + k) = −∫ηk + ∫ηk = 0. So w := Lk is admissible. By 299 §1, ⟨Lw, w⟩_w = −Q(w), with no point terms, because only L_sym enters a diagonal form. Hence, for k_τ = Lk:

  d/dτ ‖Lk‖²_w = 2⟨L w, w⟩_w = −2Q(Lk) ≤ −2g‖Lk‖²_w,

with the certified r8c gap g = 0.9709. This holds at full rate, with no D-commutator and no junction term.

**2.2 Check** (`level3_303.log`). Tail and straddling witnesses (6⁶ bumps at 9/18, 12/24, 30/60, and 6.5/13 straddling R) give 2⟨Lw, w⟩_w = −2Q(w) to 12 digits. The flux of Lk is ≤ 1e−43, and dX²/X² ranges from −3.0 to −20.5.
- Adversarial note: these are exactly the 299 / 301 families that break 265 R1.

**2.3 Readouts.**
- X itself is the energy, so LkJ, m₂ and ∂_τ come with **XF = 1** and no D-inflation.
- From Q(k) = −⟨Lk, k⟩_w ≤ X‖k‖ and Q ≥ g‖k‖²: ‖k‖_w ≤ X/g and Q(k) ≤ X²/g. These give n₀ and n₁ directly from sup X.

**2.4 What is OPEN (the perturbed level 3).** Write k_τ = Lk + f, with f = Pk + Σ. Then

  dX² = −2Q(w) + 2⟨Lf, w⟩_w, and ⟨Lf, w⟩ = −q(f, w) + ⟨D v_f, v_w⟩_tail (+ the s_R point term).

This needs the following rows:
- **(R3-a)** √Q(Pk) ≤ a₃√Q(Lk). These are the H¹_w analogues of C_L, Z, T, F₀, F₁, B₀c_d, and d2.
- **(R3-b)** √Q(Σ) and ‖s v_Σ‖_tail as data rows. For the Gaussian-localised pieces these are sup-coefficient bounds (e^mG ≤ 2.2e−3 at R).
- **(R3-c)** The skew part of Pk on the tail. It is only harmless for Gaussian-small coefficients, via sup|f₀ s|·‖v‖.
- **(R3-d)** X(τ₀) = 0 needs φ(τ₀) = 0 with the source in D(L).

Then the chain is r8c moved up one level: dX² ≤ −2(1 − a₃)Q(w) + 2√Q(w)S₃. It closes if a₃(τ₀) < 1 with margin comparable to 297's.

## 3. Status
- **Item 4: OPEN.** The 265 R1 replacement is identified (level 3), and its unperturbed core is proved. The rows R3-a to R3-d are missing.
- **Not recomputed:** n₀, n₁, LkJ, m₂, the R₀ = 300 loop (D 1.47), and the 291 threshold.
- **Item 6: CLOSED structurally / CONDITIONAL numerically**, as in 301 §5.
