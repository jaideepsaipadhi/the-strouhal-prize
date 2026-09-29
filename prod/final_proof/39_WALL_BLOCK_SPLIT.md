# 39 — Wall block of ‖A‖: mode-kernel split (low modes by sup data, high modes by dyadic Hölder), the b-row and m-slot wall constants

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 (39–40)). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. **Erratum E1 is WITHDRAWN.** 30 W3 uses g = −∇·F; its sign is right. 39's g = ∇·F is a convention change; 39's kernel is internally consistent.
> 2. **Headline target: 4.5e-12 (m slot binds), or 4.3e-12 with 24's near-wall 6.34e3.** The row norm is the max over data slots, so the m slot always applies. The '1.5e-11 (G-slot)' and '1.2e-11 (m, r > 1 only; drops the Piola shell)' rows are NOT bounds. Margin over 1e-12 is ×4.3, not '×4–14'.
> 3. B_int = 1.12e3 is at Ω = 0.45, not rescaled to 0.42 (31 l.158); minor.
> 4. b(G) optimum sits at the N_c = 512 scan edge (still a valid bound); '≤ 10% more' is speculation.
> 5. b-row weights c_n are float sups; the n = 1 (and n = 0) weight is not covered by L5 (n ≥ 2). arb needs explicit n = 0,1 bounds.
> 6. OPEN list additions: k-uniformity of the b row (flat on k ∈ [3,3000] but unproved), besides d½. Not checked: m-slot |k| absorption in the b row.

2026-09-28. Re = 65, ν = 2/65, Ω ∈ [0.42, 0.52], worst case Ω = 0.42 unless stated. α = ¾, B_α = 8.81881, θ* = 0.0893 (31). c_L = √6, pref := √6/√(νΩ) = 21.547 (30 §1).
Inputs: 02 v8/v10/v11, 30 (all, esp. §2 W1–W5, §7), 31 §0/§1.4/§4, 24 §2.2–§3 (b row, σ*), 20 §1 (parametrix, extension E), 15/18 (Y1 slots).
Addresses 02 v8 List I #2 (wall block 4–10× over budget; b-row and m-slot constants OPEN). **02 was not edited.** 30 was not edited (its one sign slip is recorded here as erratum E1).

Scripts (all in `scripts/`, sandbox, float):

| script | what | run time |
|---|---|---|
| `wallblock_repro.py [Ω]` | reproduces 30 §7.2 via `cert/wall_trace_A.py` and breaks the old number down (piece, y-range, argmax n) | 10 s |
| `wallblock_kernels.py` | exact mode kernels A_n(r) of the layer amplitude (ratio recurrences for K_n, I_n; complex κ₀) + PROVED tail majorants | library |
| `wallblock_check.py` | independent check of the kernels: FD exterior BVP (Dirichlet part) and direct quadrature (trace part) | 40 s |
| `wallblock_parseval.py [Ω]` | pure sup-data (Parseval) route, d½ row, G and m slots, breakdown | 25 s |
| `wallblock_hybrid.py [Ω] [k,…]` | the adopted hybrid split, d½ and b rows, G and m slots, scan over the cut N_c | 60–120 s per k |
| `wallblock_fslot.py [Ω]` | f slot, d½ and b rows (pure Parseval) | 20 s |

Commands used for every number below: `python3 wallblock_hybrid.py 0.42 26,100`, `… 0.42 287,1000`, `… 0.42 3000`, `… 0.42 3`, `… 0.52 26,287`, `python3 wallblock_fslot.py 0.42`, `python3 wallblock_parseval.py 0.42`, `python3 wallblock_repro.py 0.42`, `python3 wallblock_check.py`.

Labels: PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE / OPEN. **No number in this file is C-R**: all quadratures are float (exact special functions, float arithmetic). All formulas and all tail majorants are PROVED.

## 0. Summary

| # | claim | result | status |
|---|---|---|---|
| 1 | Old wall block reproduced | 30 §7.2 rerun: coef_H = 3496, coef_S = 11981 at k = 26 → **3.92e4 (θ = 0.0892) / 1.84e4 (θ = 0.19)**. Binding term: **coef_H/θ** (not coef_S). | INDICATIVE (reproduced exactly) |
| 2 | Breakdown of the old number (k = 26; d½ units per H) | trace 330; Dirichlet 3166 = y<ℓ: 299 · ℓ<y<1: 1169 (argmax n = 2–10, median 7) · **y>1: 1697 (argmax n = 1 throughout: the far dipole, 49% of coef_H)**. The old block is nearly k-uniform (3496 → 3276 per H for k = 26 → 1000); k = 26 is the max. | INDICATIVE |
| 3 | Root cause | Not the dipole field itself but **how the far data are charged**: sup_n(kernel) × B_α × tangential Hölder h(r) ~ r^{α−1}(H + 3.42S). The n = 1 kernel ~ 1/r against h ~ r^{−1/4} gives a slowly converging ∫ r^{−5/4}, and sup_n lets n = 1 set the weight for every mode. | PROVED (mechanism) |
| 4 | Kernel representation a_n = ∫[A^r_n F̂_{r,n} + A^θ_n F̂_{θ,n}]dr over r > ½, with explicit Bessel kernels (Dirichlet + trace part, inside and outside the disc) | §2, Lemma K | PROVED |
| 4a | **Erratum E1** (30 W3): the IBP line should read ∫ĝ_nD_n r dr = −∫rF̂_rD_n′dr + in∫F̂_θD_n dr (30 has the opposite sign). 30's numbers are unaffected (only magnitudes enter). Checked against an independent FD solve to ≤ 3.5e-5. | PROVED; check INDICATIVE | **[RC-28: E1 WITHDRAWN — 30 is right]**
| 5 | New lemmas: \|I_n(κ₀)K_n(κ₀)\| ≤ 1/(2\|n\|); \|I_n(κ₀r)/I_n(κ₀)\| ≤ r^{\|n\|} (r ≤ 1); series bound on zI_n′/I_n; c_n ≤ √6(2n + s²/(n−1)) | §3 | PROVED |
| 6 | **Split.** Modes 0 < \|n\| < N_c (this includes the dipole n = ±1): explicit kernels + Parseval per circle, **sup datum only**. Modes \|n\| ≥ N_c: dyadic-block Bernstein (Σ_{2^j≤\|n\|<2^{j+1}}\|f̂_n\| ≤ β_j[f]_α, Σβ_j = B_α) against the per-block kernel max. A is **unchanged**; only its bound changes. | §4, Theorem S | PROVED (formula) |
| 7 | **New d½ wall block, flux slot G** (θ = 0.0893, best N_c per k): **124 / 195 / 263 / 331 / 424 / 501** at k = 3 / 26 / 100 / 287 / 1000 / 3000 (N_c = 128–256). The H coefficient is ≤ 2 at the optimum. **×80–200 below 30's 3.9e4, ×9–38 below the 4.68e3 budget.** | INDICATIVE |
| 7a | Far dipole under the split: n = ±1 total 24 (d½ units, k = 26), of which y > 1 is 7 (old: 1697). Pure dyadic Hölder with no Parseval part (N_c = 1) already gives 4.0e3–4.6e3 at θ = 0.0893, i.e. just inside the budget. | INDICATIVE |
| 8 | **m slot (Ω-class), d½ row: 618 / 905 / 1180 / 1423 / 1840 / 2142** (k = 3 … 3000). Was OPEN. | INDICATIVE |
| 9 | **f slot, d½ row: 59–65**, k-uniform (30 had 482). b row: 231–293. | INDICATIVE |
| 10 | **b row, flux slot G** (weight W, 24): **1.67e4 – 1.81e4 at θ = 0.0893** (9.5e3–9.7e3 at θ = 0.19), k = 3 … 3000. Was OPEN. The high-n Hölder part dominates, as the CZ character of ∇ω predicts; it is a genuine cost, not a route cost. | INDICATIVE |
| 11 | **b row, m slot: 7.1e4 – 7.6e4 at θ = 0.0893** (3.4e4–3.6e4 at θ = 0.19). About ¾ of its H part comes from the Piola extension shell 0.8 ≤ r ≤ 1, charged with the crude constant E^m_α = 19.5 (24 §1.6). Outer part alone ≈ 2.1e4–2.4e4. | INDICATIVE; the shell constant is the weak point |
| 12 | k-uniformity | The old bound was k-uniform. The new d½ block grows slowly, ≈ s^{0.3} (k^{0.15}). It stays ≤ 2.2e3 for k ≤ 3000, and the extrapolation reaches 4.68e3 only at k ~ 10⁵–10⁶. **A k-uniform bound is OPEN.** Remedies are in §7. | OPEN |
| 13 | Ω-dependence | Ω = 0.52 gives 184 / 311 (G, k = 26 / 287) against 195 / 331 at 0.42. Ω = 0.42 is the worst end at these two points. | INDICATIVE |
| 14 | **Effect on ‖A‖** | **d½ no longer binds: ‖A‖ stays at E = 4.68e3** (e-block, 31). The binding wall quantity moves to the **b row**, which enters through σ*: B = 1.12e3 + b_wall. | arithmetic PROVED; inputs INDICATIVE |
| 15 | **Effect on the target 1/(2(L₀E² + L₁BE))** | 6.2e-11 (31, no wall b) → **1.5e-11** (G-slot wall b) / **1.2e-11** (m-slot outer part) / **4.5e-12** (m-slot with the crude shell constant) / 4.3e-12 (worst, with 24's near-wall 6.34e3 added). **Every case stays above the working target 1e-12.** 30's fallback (‖A‖ = 1e4–4e4) would have given 1.4e-11 down to 8.9e-13. | INDICATIVE | **[RC-28: valid headline 4.5e-12 (m slot binds); 1.5e-11/1.2e-11 are not bounds]**
| 16 | Schur-complementing the dipole (the leading idea in the brief) | **Not needed.** Carried as an explicit functional, the dipole costs 24 d½ units. A rank-2 core correction would save at most that, and would add core coupling and Z₀ bookkeeping. | assessment |

**Bottom line.**
- The d½ wall block is **closed at the budget level**. At θ* it is ≤ 5.0e2 (G), ≤ 2.2e3 (m) and ≤ 65 (f) for 3 ≤ k ≤ 3000, all below 4.68e3. So ‖A‖ = 4.68e3 is unchanged.
- The previously unmeasured **b-row wall constant is now the binding wall number**: 1.7e4–1.8e4 (G), and up to 7.6e4 (m, with a crude extension constant).
  - It does not raise ‖A‖. It lowers σ* and so the residual target, by ×4–14 relative to 6.2e-11.
  - The working target 1e-12 survives with margin ≥ ×4.
- Open: k-uniformity beyond k = 3000; the m-shell extension constant; arb certification.

---

## 1. Reproduction and breakdown of the old number [INDICATIVE]

`wallblock_repro.py` imports `cert/wall_trace_A.py` unchanged. At k = 26, Ω = 0.42, per unit (H + 3.42S), in 1/(νs) units:

| piece | value | d½ share of coef_H | dominant n |
|---|---|---|---|
| trace B_α M₁(√2/s) | 15.30 | 330 | – |
| Dirichlet y < ℓ = 1/s | 13.89 | 299 | 1 (median), up to 93 |
| Dirichlet ℓ < y < 1 | 54.23 | 1169 | 2–10 (median 7) |
| Dirichlet 1 < y < 10 | 40.25 | 867 | 1 (θ- and r-parts equal) |
| Dirichlet 10 < y < 101 | 38.54 | 830 | 1 |
| total | 162.3 | **3496** | |

- If only n = 1 is kept for y ≥ 1, the far part is 78.7; with sup over n ≥ 2 it is 24.6. So the far dipole is ≈ 49% of coef_H.
- coef_S = 3.42·(tr + D)·pref + pref(s+2)/s = 11981.
- With the Y1 flux norm S + θH, block = max(coef_S, coef_H/θ) = max(11981, 3496/0.0892) = **3.92e4**; at θ = 0.19 it is 1.84e4.
- The same piece structure holds at k = 100 and 287; the coefficients change by < 7%. So **the dominating k is the smallest, k = 26**, but the block is flat in k.

## 2. Exact mode kernels [PROVED; numerics checked]

**Setting.** Flux datum g = ∇·F on the whole plane after the extension E of 20 §1. For the flux slot F = EG; for the m slot F = ik·(m₂, −m₁)_ext. The layer amplitude of the parametrix is a_n = b_n − ω̂_{f,n}(1), where b_n is the amplitude of g_n in the Dirichlet splitting ω_f|_{r>1} = p + b_ng_n (30 W1, W3).

**Lemma K.** For n ≠ 0, a_n = ∫_{½}^{∞}[A^r_n(r)F̂_{r,n}(r) + A^θ_n(r)F̂_{θ,n}(r)] dr, with:
- **r > 1:**
  - A^r_n = (R_n/λ) r D_n′ + r·IK_n·g_n′/ν
  - A^θ_n = −(R_n/λ)·in·D_n − in·IK_n·g_n/ν
- **r < 1:**
  - A^r_n = IK_n·(I_n(κ₀r)/I_n(κ₀))·(zI_n′/I_n)(κ₀r)/ν
  - A^θ_n = −in·IK_n·(I_n(κ₀r)/I_n(κ₀))/ν

Here g_n = K_n(κ₀r)/K_n(κ₀), D_n = r^{−|n|} − g_n, R_n = κ₀K_n/K_{n−1} and **IK_n := I_n(κ₀)K_n(κ₀)**.

*Proof.*
- **Dirichlet part.** b_n = −(R_n/λ)⟨ĝ_n, D_n⟩_{r dr}, by W3 (self-adjointness with Φ = D_n/λ, Φ(1) = p(1) = 0). With rĝ_n = (rF̂_r)′ + inF̂_θ and D_n(1) = 0, integration by parts gives ⟨ĝ,D⟩ = −∫rF̂_rD′ + in∫F̂_θD. (30 wrote the opposite sign: **E1**.) **[RC-28: E1 WITHDRAWN — convention g = −∇·F in 30]**
- **Trace part.** The whole-plane mode-n Green function of λ − νΔ is G_n(r,r′) = ν⁻¹I_n(κ₀r_<)K_n(κ₀r_>). Hence ω̂_{f,n}(1) = ∫G_n(1,r′)ĥ_n r′dr′. Integrate by parts in r′; G_n is continuous, and the boundary terms vanish at 0 and ∞. ∎

**Numerical checks** (`wallblock_check.py`):
- The Dirichlet part against a 16000-point FD solve of the exterior problem with the W1 moment row: relative error ≤ 3.5e-5 for (s, n) = (18.8, 1), (18.8, 3), (37.0, 7), θ and r data.
- The trace part against direct quadrature of ω̂_f(1) with data straddling r = 1: relative error ≤ 2.3e-5.

Implementation:
- p_n = K_{n+1}/K_n by forward recurrence (stable).
- q_n = I_{n+1}/I_n by backward (Miller) recurrence.
- IK_n = 1/(κ₀(p_n + q_n)) (Wronskian).
- g_n and I-ratios as products of ratio quotients, all in log form.

## 3. Lemmas for the tails [PROVED]

**L1 (|IK_n| ≤ 1/(2|n|)).**
- Apply the energy identity of 30 W2 to h = I_n(κ₀r) on [0,1]. It gives κ₀I_n′/I_n = P′ + κ₀²Q′ with P′ ≥ |n| (AM–GM, h(0) = 0) and Q′ > 0.
- 30 W2 gives −κ₀K_n′/K_n = P + κ₀²Q with P ≥ |n|.
- The Wronskian I_nK_n′ − I_n′K_n = −1/z gives IK_n = 1/(P + P′ + κ₀²(Q + Q′)).
- κ₀² is imaginary, so |IK_n| ≤ 1/(P + P′) ≤ 1/(2|n|). ∎

Float check: |IK_n|·2n = 0.053, 0.27, 0.96, 0.998 at n = 1, 5, 30, 60.

**L2 (inner ratio).** d/dr ln|r^{−n}I_n(κ₀r)| = (P′(r) − n)/r ≥ 0. So |I_n(κ₀r)/I_n(κ₀)| ≤ r^{|n|} for r ≤ 1. ∎

**L3 (inner log-derivative).** Write I_n(z) = (z/2)^n S_n(z)/n!. Then |S_n − 1| ≤ δ_n := e^{|z|²/(4(n+1))} − 1. So |zI_n′/I_n| ≤ n + |z|²(1+δ)/(2(n+1)(1−δ)) whenever δ < 1. (This is used with N_in ≥ 0.62s², so that δ < ½.) ∎

**L4 (outer tails, n > N, m = N+1).** Use |g_n| ≤ r^{−n} (30 W2), |D_n| ≤ r^{−n}Q_n, Q_n ≤ s²(r²−1)/(2(n−1)), |R_n| ≤ s+2n+2 (21), |E_n′| ≤ |E_n|s²r/ρ_n with ρ_n ≥ n−1, and L1. Set c₁ = 2 + (s+2)/m and c₂ = m/(m−1). Then
- |A^θ_n| ≤ r^{−n}[c₁c₂n(r²−1)/2 + ½]/ν;
- |A^r_n| ≤ r^{−n}[c₁c₂(n(r²−1)/2 + r²) + ½(1 + c₂s²r²/m²)]/ν.

For r < 1: |A^θ_n| ≤ r^n/(2ν) and |A^r_n| ≤ r^n c_z/(2ν), with c_z from L3.

The sums Σ_{n>N} n^j x^n (j ≤ 2) are taken in closed form. ∎

**L5 (b-row weights).** Let c_n := sup_{r≥1} sup_θ W·|∇(g_ne^{inθ})|, with sup_θW = √((1+r)(1+2r)) ≤ √6·r. From |∇(g e^{inθ})| ≤ |g′| + n|g|/r and g′ = r^{−n}(E′ − nE/r):

  c_n ≤ √6(2n + s²/(n−1)) for n ≥ 2.

Exact/majorant ≤ 0.707 for n ≥ 3s. ∎

## 4. The split [PROVED formula]

**Per-circle bounds.**
- **Sup data.** |F(r,θ)| ≤ S/W²(r,θ) (G slot) or S_m/W(r,θ) (m slot). The θ-averages are exact:
  - ‖W^{−2}(r,·)‖²_{L²(dθ/2π)} = (1+r)^{−1}(1+2r)^{−3/2};
  - ‖W^{−1}‖² = (1+r)^{−1}(1+2r)^{−1/2}.
  - Both use W² = (1+r)(1+r − x₁) and (2π)⁻¹∫(a − b cos θ)^{−j}dθ in closed form.
- **Inside the disc** (G slot): E is applied to W²G (20 §1: "E is applied to the weighted function"), so |EG| ≤ ζ(r)S/W²(r,θ) with ζ = 2r − 1 on [½,1].
- **m slot:** the Piola form m_ext = ζ_m(3P₁m − 2P₂m) on [0.8, 1] (24 §1.6) gives |F_ext| ≤ ζ_m(r)(3r^{−2} + 4r^{−3})·S_m/W(φ(y)).
- **Hölder data.** Take the tangential C^α seminorm in angle of the polar components:
  - G slot: h(r) ≤ [ρ^α(H + 3.42S) + 1.34S]/(1+r), with ρ = max(r, 1/r). The 3.42 is 30's weight conversion. The +1.34S = π^{1/4}S is new: it is the rotation of the polar frame, which 30 omitted; it is harmless.
  - m slot: h(r) ≤ [r^αH_m + (1.71(2r)^{1/4}r^{3/4}(1+r)^{−1/2} + 1.34)S_m]/√(1+r), and 19.5(H_m + S_m)/√2 on the Piola shell.

**Dyadic Bernstein.** Take a block B_j = {2^j ≤ |n| < 2^{j+1}} and δ = π/2^{j+1}, so that sin²(nδ/2) ≥ ½ on B_j. Then Σ_{B_j}|f̂_n|² ≤ [f]²_αδ^{2α}/2, and by Cauchy–Schwarz

  Σ_{B_j}|f̂_n| ≤ β_j[f]_α,  β_j = π^α2^{j/2}2^{−(j+1)α},  Σ_{j≥0}β_j = B_α = 8.81881 (reproduces 21's value).

**Theorem S.** For any N_c = 2^{j₀},

  Σ_{n≠0}|a_n| ≤ ∫ Φ_{<N_c}(r)·‖F(r,·)‖_{L²θ} dr + Σ_{j≥j₀} β_j ∫ [max_{B_j}|A^r_n| + max_{B_j}|A^θ_n|](r)·h(r) dr,

where Φ_{<N_c}² = Σ_{0<|n|<N_c}(|A^r_n|² + |A^θ_n|²).

*Proof.*
- Apply Tonelli to a_n = ∫A·F̂.
- For |n| < N_c, use Cauchy–Schwarz on the finite mode vector and Parseval per circle.
- For |n| ≥ N_c, pull the per-block sup of each kernel out and apply dyadic Bernstein to each polar component. ∎

For the b row, multiply every kernel by c_n (L5). n = 0 is handled as in 30:
- |a₀| ≤ (s+2)S/(νs²) (G);
- ≤ 2(7/√2)(s+2)S_m/(νs²) (m; sup|F_ext| ≤ 7S_m/√2 on the shell);
- (s+2)S_f/(2νs²) (f).

The d½ coefficient is pref·νs·(…) (30 §1). The b coefficient is (…) directly, since b has no |k|^{1/2} and weight W (24).

**Why the dipole disappears.** For y ≫ 1 the n = ±1 kernel is ~ (R₁/λ)/r ~ 1/(νsr), and the sup datum per circle decays like r^{−5/4} (G) or r^{−3/4} (m). The far part is therefore ∫ r^{−9/4} or ∫ r^{−7/4}, and the dipole is charged only its own kernel, not sup_n. The old route charged the far dipole with h ~ r^{−1/4}·H, which is Hölder, and at 1/θ = 11.2 times the price of sup data.

**Why pure Parseval is not enough, and why the cut is per k.**
- Near the wall the trace kernel is ≈ (2ν)⁻¹r^{−n} for n ≫ s. Parseval over all n then gives Φ ~ (ν√y)⁻¹, whose integral is O(1/ν) independent of s.
- So the pure sup route grows like √k in d½ units: 229 / 330 / 448 / 659 at k = 26 / 100 / 287 / 1000 (`wallblock_parseval.py`). That is fine at these k, but it is not uniform, and the flux datum really does need Hölder at n ≫ s.
- The hybrid charges the modes above N_c ≈ 4–10·s to H, where the kernels are exponentially localised and the block weights β_j decay.

## 5. Numbers — d½ row [INDICATIVE]

`wallblock_hybrid.py`, Ω = 0.42, block = max(coef_S, coef_H/θ). Entries are coef_S / coef_H.

**G slot:**

| k (s) | N_c = 1 | 16 | 64 | 256 | best @θ* | best @0.19 |
|---|---|---|---|---|---|---|
| 3 (6.4) | 1343/316 | 188/19 | 130/3 | 124/1 | **124** | 124 |
| 26 (18.8) | 1544/357 | 336/47 | 211/10 | 195/2 | **195** | 195 |
| 100 (37.0) | 1654/379 | 436/67 | 288/19 | 263/5 | **263** | 263 |
| 287 (62.6) | 1732/395 | 510/82 | 358/30 | 331/8 | **331** | 331 |
| 1000 (116.8) | 1820/413 | 592/98 | 440/45 | 430/15 | **424** (N_c = 128) | 424 |
| 3000 (202.4) | – | – | – | – | **501** (N_c = 128) | 501 |

**m slot:** best 618 / 905 / 1180 / 1423 / 1840 / 2142 at θ* (k = 3 … 3000). At N_c = 1 the H part is 1.3e3–2.4e3, which is what makes pure Hölder hopeless for m.

**f slot** (pure Parseval, no cut needed): 65 / 61 / 60 / 60 / 59 (k = 3 / 26 / 100 / 287 / 1000).

**Pieces at k = 26, G slot, pure Parseval** (`wallblock_parseval.py`):
- n = ±1: 24 in total (7 of it at y > 1);
- by region: r < 1: 44; y < ℓ: 92; ℓ < y < 1: 61; y > 1: 9;
- trace-only 87, Dirichlet-only 117;
- the combined kernel (205) and the triangle bound (232) differ by 13%. The tables use the combined kernel, whose sign is verified in §2.

**Ω = 0.52:** G 184 / 311 and m 849 / 1324 at k = 26 / 287. Both are below the Ω = 0.42 values.

## 6. The OPEN constants [INDICATIVE]

### 6.1 b row (weight W; b = Σρ^{|k|} sup ϖ²W|∇ω_k|, 24)

| slot | k = 3 | 26 | 100 | 287 | 1000 | 3000 | best N_c |
|---|---|---|---|---|---|---|---|
| G, θ* = 0.0893 | 1.66e4 | 1.67e4 | 1.68e4 | 1.69e4 | 1.73e4 | 1.81e4 | 512 (edge of scan) |
| G, θ = 0.19 | 9.7e3 | 9.6e3 | 9.6e3 | 9.5e3 | 9.5e3 | 9.7e3 | 128 |
| m, θ* | 7.6e4 | 7.6e4 | 7.6e4 | 7.2e4 | 7.1e4 | 7.2e4 | 512 |
| f | 293 | 254 | 242 | 236 | 231 | – | Parseval |

- **G slot.** At N_c = 512 the coefficients are coef_S ≈ 1.06e4 and coef_H ≈ 1.49e3, so the block is coef_H/θ.
  - The high-n part is intrinsic. The layer's ∇ω at n ≫ s is the no-slip image of a CZ quantity (∇𝒢∇·G). Each dyadic block contributes ≈ √6β_j/ν·h, so the sum decays only like 2^{−j₀/4}.
  - The scan stops at N_c = 512, because the low part is summed exactly only up to N_out = 800. The trend (1.88e4 → 1.76e4 → 1.67e4 for N_c = 128/256/512) suggests ≤ 10% more is available.
- **m slot.** It splits into the Piola shell part (coef_H 4.9e3–7.3e3) and the r > 1 part (1.9e3–2.2e3). The shell is charged the crude E^m_α = 19.5 over all of 0.8 ≤ r ≤ 1. The r > 1 part alone would give b ≈ 2.1e4–2.4e4 at θ*.
- **Relation to the interior b.** 24 gives B = 1.12e3 (away from the wall), rising to 6.34e3 near the wall if the E_α factor is realised. The layer b computed here **adds** to the near-wall free b, since sup(f + l) ≤ sup f + sup l.

### 6.2 m slot, d½ row
See §5: ≤ 2.14e3 for k ≤ 3000, below the budget.

## 7. ‖A‖, σ*, target; k-uniformity [arithmetic PROVED; inputs INDICATIVE]

‖A‖ = max(E, D½, σB) with E = 4.68e3 (31) and D½ = 32 (interior) + wall ≤ 2.2e3. So **‖A‖ = E = 4.68e3 is unchanged.** The b row enters through σ* = E/B and Lip(σ*) = L₀ + L₁/σ* (24 §3; L₀ = 299.667, L₁ = 286.963):

| scenario | B | σ* | Lip(σ*) | L₀E² + L₁BE | target |
|---|---|---|---|---|---|
| 31 (wall b ignored) | 1.12e3 | 4.18 | 368 | 8.07e9 | 6.2e-11 |
| + G-slot layer b 1.81e4 | 1.92e4 | 0.243 | 1478 | 3.24e10 | **1.5e-11** | **[RC-28: not a bound; headline is 4.5e-12 (m slot)]**
| + m-slot layer b, r > 1 part (~2.4e4) | 2.51e4 | 0.186 | 1840 | 4.03e10 | 1.2e-11 |
| + m-slot layer b 7.63e4 (crude shell) | 7.74e4 | 0.060 | 5047 | 1.11e11 | 4.5e-12 |
| 24's near-wall 6.34e3 + m 7.63e4 | 8.26e4 | 0.057 | 5367 | 1.18e11 | **4.3e-12** (worst) |
| for comparison: 30's fallback ‖A‖ = 1e4 / 3.9e4 (Lip 368) | – | – | – | – | 1.4e-11 / 8.9e-13 |

**Consequences.**
- The Lip·‖A‖² target is now 4e-12 to 1.5e-11. The working target **1e-12 is kept, with a margin of ≥ ×4**; under 30's fallback that margin was ×0.9. **[RC-28: target is 4.5e-12 (4.3e-12), margin ×4.3]**
- The cheapest further gain is the m-shell constant (§6.1), worth up to ×3 in the target.

**k-uniformity (OPEN).**
- The d½ block rises like ≈ s^{0.3}: G goes 195 → 501 over k = 26 → 3000, and m goes 905 → 2142.
- The mechanism is the near-wall trace band ℓ_k ≲ y ≲ 1/N_c. With N_c ∝ s the leading terms are s-independent, but the data show a residual slow rise.
- Budget reached (extrapolated): G at k ~ 10⁹, m at k ~ 10⁵–10⁶.
- Remedies, none of them done:
  - (a) take for each k the minimum of this bound and 30's k-uniform Hölder bound. This does not help, since 30's bound is 3.9e4;
  - (b) a slightly smaller ρ in X than in Y for the d½ row, which absorbs any sub-exponential growth at a cost in Z₀;
  - (c) prove the s → ∞ limit of Theorem S with N_c = c·s by scaling (y = t/s). The kernels have explicit Debye limits there. This is the natural next item.

  For the core range (k < K_GP ≈ 287) the question is moot: all values there are ≤ 1.4e3.

## 8. Self-referee

| # | objection | verdict |
|---|---|---|
| R1 | "Parseval per circle needs F(r,·) ∈ L², but the Y norm is sup." | sup W²\|G\| ≤ S gives the pointwise bound, so the L² bound follows with the exact θ-average of W^{−4}. **Survives.** |
| R2 | "The kernel formula could carry sign errors (a triangle bound would be safer)." | The formula was checked against two independent solves (≤ 3.5e-5). It exposed 30's IBP sign (E1). The triangle version is only 13% larger. **Survives.** |
| R3 | "Choosing N_c per k is data-dependent." | It is a per-harmonic bound choice; A does not change. For each k the bound holds for every N_c, and the minimum is taken. **Survives.** |
| R4 | "Extension conventions: E inside the disc." | G slot: the assumed E(W²G) matches 20 §1 l.65. If E acted on G with Jacobian factors, the r < 1 share (44/229 in the pure route) could change by O(1), and the block would stay ≪ 4.68e3. m slot: the shell is crude (§6.1). **Survives for d½; b(m) is flagged.** |
| R5 | "18's collar weight: data sup ϖW²\|G\| with ϖ → 0 at r = 100 make ∫\|G\|dr log-divergent against the ~1/r dipole kernel." | This is real under the whole-plane parametrix. Collar data are taken by A_col, the odd reflection across r = 100 (24 §1.2). Its reflected pair turns the kernel into a difference of size O(ϖ·∂_rΦ), so it is finite and tiny: the region y > 10 contributes 1 d½ unit even without the cancellation. The same caveat applies to 30. **OPEN (small), flagged.** |
| R6 | "Float, not arb." | Yes. Every kernel is a ratio recurrence of elementary complex operations, and every tail bound is closed form, so arb certification is mechanical. The dyadic block max for n > N uses a 48-point n-grid on a unimodal majorant, which the closed-form maximiser would make exact. **INDICATIVE, as labelled.** |
| R7 | "Is the dropped cell \|r−1\| < 1e-10 negligible?" | Φ ≲ (ν√y)⁻¹, so its mass is ≲ 2√(1e-10)/ν ≈ 6e-4. After pref·νs that is < 0.01 d½ units. **Survives.** |
| R8 | "The 30 h-profile constants (3.42) and the new +1.34 (polar frame) are crude." | They enter d½ only through the high-n part, which is ≤ 5% at the optimum. They matter for b(G) (coef_S) and b(m). **Flagged for b.** |
| R9 | "The b row: is Wiener (Σc_n\|a_n\|) needlessly lossy?" | For worst-case phases the Wiener sum is attained at the wall. The Hölder-driven high-n part has the scaling of the free CZ gradient (24's near-wall 6.34e3). **A genuine cost; survives.** |
| R10 | "The b row scan stops at N_c = 512." | Yes: the low part is exact only up to n = 800. Going further needs the L4 tail inside the Parseval part. The trend suggests ≤ 10% gain. **Conservative; survives.** |
| R11 | "k-uniformity." | Not proved (§7). **OPEN**, and this is the main honest gap of the new d½ number. |
| R12 | "Only Ω = 0.42 and 0.52, and 6 k values." | As labelled: INDICATIVE. The old sup-route monotonicity in k fails here (the block now rises with k), so the maximum over the proof range must be taken at the largest k used. **Flagged.** |
| R13 | "Does this change A (and hence Z₀)?" | No. Only ‖A‖'s bound changes, together with the new b-row entry, which is a measurement of the same A. Z₀ is untouched. **Survives.** |
| R14 | "The dipole Schur complement was the brief's leading idea; why not do it?" | Under the split the dipole costs 24 of 195 d½ units, so it no longer matters. Removing it via the core would need the n = ±1 amplitudes in the certified core and new Z₀ cross terms. **Not worth it; recorded.** |

## 9. Proposed ledger lines (for 02; not edited here)
- **I#2 wall block: d½ CLOSED at budget level (39, INDICATIVE).**
  - Mode-kernel split: modes 0 < |n| < N_c (incl. the dipole) by sup data via Parseval; modes ≥ N_c by dyadic Bernstein.
  - d½ wall ≤ 501 (G), ≤ 2142 (m), ≤ 65 (f) for k ≤ 3000, θ* = 0.0893.
  - ‖A‖ stays 4.68e3.
  - Erratum E1 (30 W3 IBP sign; harmless). **[RC-28: WITHDRAWN]**
- **NEW binding wall number: b row.**
  - G: 1.7e4–1.8e4; m: ≤ 7.6e4 (crude Piola shell; r > 1 part 2.4e4); f: ≤ 293.
  - Target 1.5e-11 (G) to 4.3e-12 (worst). The working target 1e-12 is kept. **[RC-28: target 4.5e-12 / 4.3e-12]**
- **NEW OPEN:**
  - k-uniformity of the d½ split bound (grows ≈ s^{0.3}; §7 (c));
  - a sharper m-extension constant on the shell;
  - arb version of wallblock_hybrid;
  - collar-data slip under A_col (R5).

## Appendix — how the numbers were run
- The kernel core is in `scripts/wallblock_kernels.py`: `kernels(s, r, N)` and `tail_sq(s, r, N)`. Everything in this file comes from the commands in the header.
- The logs of the runs are `scripts/hyb_1.log`, `hyb_2.log`, `hyb_3000.log`, `hyb_small.log` and `hyb_052.log`.
  - Two fixes were made during the session: the N_c ≤ 512 cap, and the removal of a spurious factor r in the r < 1 tail majorant.
  - `hyb_a.log` predates both fixes and is superseded. `hyb_small.log` (k = 3) predates the second fix only.
  - The fixes change nothing at the reported precision: k = 26 and 287 agree between `hyb_a.log` and `hyb_1.log`/`hyb_2.log` to ≤ 0.1%.
