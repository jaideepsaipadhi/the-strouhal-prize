# 22 — Certificates, round 2 (List I #7 arb, #8 re-checks)

Date 2026-09-27. Scripts are in `cert/` and `scripts/`. No other .md file was edited.

Labels:
- **COMPUTED-RIGOROUS** means an arb run completed in this session.
- **SCRIPT READY (POD)** means the script was spot-checked but the full run was not done.
- **PROVED** means a pen-and-paper lemma, given here.

## Summary

| item | status | value | notes |
|---|---|---|---|
| c₀_M = sup_{\|z\|<1} ν\|z\|M (12 §5.2) | **COMPUTED-RIGOROUS** | **c₀_M ≤ 0.2100** (float in use: 0.2034) | `cert/c0M_arb.log`, 7 chunks, 3.03e3 boxes |
| c_M, compact part 1 ≤ r ≤ 2·10⁴ | SCRIPT READY (POD); spot-checked | target 13.60 (float in use: 13.40) | the wake axis now works (§1.1) |
| c_M, far field r ≥ 2·10⁴ | **PROVED + COMPUTED-RIGOROUS** | sup_{r≥2e4} W²M ≤ **7.625** | Lemma FF, `cert/cM_lemmas.log` |
| 08 boxes (Q_v ≤ 25.01, Q_q ≤ 19.51) | **COMPUTED-RIGOROUS** on shells 0–19 and on shell 20 θ-blocks 1–63; **POD** for shell 20 block 0 and shells 21–22 | worst so far: Q_v 25.00485, Q_q 19.50030 | `cert/extbd_arb_sandbox.log` |
| WHC truncation in N | **PROVED** bracket + float N = ∞ values; pod-ready N = 40/60/80 | μ_k ∈ [μ_k^N, (1 + 2e^{−1/2}/(Ω√(νx)))/k] | 11's k ≥ 2 entries are low by up to 50 % (§3) |
| N01_mu_cert.log | **REGENERATED** | N₀ ≤ 1.7399, N₁ ≤ 2.3903, sup μ̄_k ≤ 1842.88, crude tail k ≥ 45 ≤ 321.506 | the stale 160.753 line is gone |
| WHC-NT | **REDUCED**; output direction PROVED (thin-layer order, zero net m_k); input direction FAILS as posed | – | §5.1 |
| ψ convention (10 A.2 (a)) | **CHECKED: consistent** | – | §5.2 |
| agrp_f0off.py Part 2 | **PATCHED** | default env reproduces Re = 50 byte-for-byte | §5.3 |

---

## 1. c_M and c₀_M — `cert/cM2_arb.py` (replaces `cM_bb.py`)

### 1.1 Lemmas (PROVED)

**Self-similarity (S).** ∇K(y,t) = (νt)^{−3/2}(∇k)(y/√(νt)), where k is the kernel at νt = 1.
- k is an isotropic tensor field, so |∇k(ξ)|_F = h(|ξ|).

**Lemma H (profile).** Symbolic computation (`cert/hk_sym.py`) gives the nonzero components of ∇k at ξ = (ρ, 0). They are −φ, φ, φ and φ − ψ, with
- φ = γ(2,v)/(πρ³),
- ψ = ρe^{−v}/(8π),
- v = ρ²/4,
- γ(2,v) = ∫₀^v ue^{−u}du.

So h² = 3φ² + (φ−ψ)². **This form has no cancellation.** The old script failed because of the raw (1−e^{−u})/rⁿ form.

Spot check: h matches the raw sympy kernel at an off-axis angle to 1e-16 relative, at ρ = 0.3, 1.7 and 5.

- **(i) ρ³h ≤ g\* := 2/π.**
  - ρ³φ = γ/π ∈ [0, 1/π].
  - ρ³(φ−ψ) = (γ − 2v²e^{−v})/π. The bracket lies in [−1, 1]:
    - for v ≤ 1.4, 2v²e^{−v} ≤ 0.967;
    - for v ≥ 1.4, γ ≥ γ(2,1.4) = 0.408 and 2v²e^{−v} ≤ 8e^{−2} = 1.083.
  - Hence ρ³h ≤ √(3+1)/π = 2/π.
  - This replaces the old scanned value g\* ≤ 0.690.
- **(ii) h ≤ Aρ with A = √19/(32π).**
  - γ(2,v) ≤ v²/2 gives φ ≤ ρ/(32π).
  - ψ ≤ ρ/(8π).
  - |φ−ψ| ≤ max(φ, ψ).

**Scaling (F).** Substitute t = r²s/ν. Then ν r M(z) = F(ε, θ), where
- F(ε, θ) := ∫₀^∞ s^{−3/2} h(|ẑ − εse₁|/√s) ds,
- ε = r/ν.

The formula holds for every z, and at ε = 0 it is finite: F(0) = 2∫h ≈ 0.1877.

**Enclosure on an (ε, θ)-box × s-panel.**
- ∫s^{−3/2} over the panel is evaluated exactly.
- h is bounded by the max over a 13 823-cell arb table on the enclosed ρ-range.
  - For ρ < 1e-3 the bound is Aρ; for ρ > 1e3 it is g\*/ρ³.
  - Each cell is enclosed by monotone pieces: γ(2,·) increasing, v^{−3/2} decreasing, ρ and e^{−v} monotone.
- |ẑ − εse₁|² is the intersection of two enclosures: (cos θ − εs)² + sin²θ and 1 − 2εs cos θ + ε²s². The second fixes the θ-width blow-up at small ε.

**Head.** For s ≤ s₀, the integrand is ρ³h/|ẑ−εse₁|³ ≤ g\*/(1−εs)³.

**Tail, ε ≥ e₀ with e₀S₁ ≥ 2.** The bound is g\*/(2e₀(e₀S₁−1)²).

**Lemma T (tail for ε ∈ [0, e₁]).**
- Split the integrand: s^{−3/2}min(Aρ_hi, g\*ρ_lo^{−3}) ≤ A s^{−2} + min(Aε/s, g\*/(εs−1)³).
- Substitute u = εs and split at u = 2 and at u_c = √(8g\*/A)/ε.
- Result: tail ≤ A/S₁ + Aε[ln(2/(εS₁))₊ + ln(u_c/2) + ½]. The bracket is monotone, so it is evaluated at the box end points.

**Lemma FF (far field, r ≥ R). All three regions below are covered.**

- **Static bound, valid for all z.** From (i), M ≤ g\*∫₀^∞ dt/|z−te₁|³ = g\*(1 + x/r)/y₂². Hence
  - W²M ≤ g\*(1 + 1/r)[(1+cos θ)/(r sin²θ) + 1].

- **Region B (x < r/2).** Here sin²θ ≥ ¾, so W²M ≤ 0.6367 at R = 2e4.

- **Region A (x ≥ r/2), window.** Split t at |t − x| ≤ δx and use the decreasing envelope ĥ(ρ) = sup_{ρ'≥ρ}h:
  - M ≤ (νx)^{−1} c_δ Ĥ₁(η) + g\*/(δx)², where
    - Ĥ₁(η) = ∫_ℝ ĥ(√(σ²+η²))dσ,
    - η = |y₂|/√(νx(1+δ)),
    - c_δ = (1−δ)^{−3/2}(1+δ)^{1/2}.
  - Use r − x ≤ y₂²/(2x) = ν(1+δ)η²/2 =: q.
  - Then W²M ≤ (1 + (1+q)/x)(1+q)[c_δĤ₁(η)/ν + g\*/(δ²x)], with x ≥ R/2.
  - At R = 2e4, δ = 0.03, the sup over η ≤ 40 on 0.02-cells gives **7.6242** (at η ≈ 0).

- **Region A, η > 40.** The static bound with r sin²θ ≥ ν(1+δ)·40²/2 gives 0.6869.

The far-field value 7.625 < 13.40, so the far field is not the argmax. Float profile for comparison: 6.69 at r = 1e4.

### 1.2 Runs

**c₀_M (COMPUTED-RIGOROUS).**
- Command: `python3 cM2_arb.py c0 0.21 lo hi` over the chunks [0,1), [1,3), [3,5.5), [5.5,10), [10,15), [15,22), [22,40) in ε.
- The chunks cover every ε-shell of [0, 32.5·(1+1e-12)], i.e. r ≤ 1.
- Every chunk is CERTIFIED ≤ 0.21000, with 3 032 boxes and about 100 s in total.
- **c₀_M ≤ 0.2100**, which is +3.2 % over the float value 0.2034. This is the value to use.
- Finding: the ridge sup F ≈ 0.2045 is flat along ε ∈ [3, 32.5] (θ ≈ 0.55 → 0.15). The float value 0.2034 is not a sharp isolated maximum.

**c_M (spot checks only).**
- Argmax box r ∈ [1, 1.0001], θ ∈ [0.1599, 0.1601]: **13.4756**. The old cM_bb gave 14.35; direct float quad gives 13.3925.
- Wake-axis boxes: [1, 1.0001]×[0, 1e-3] gives 12.226, [100, 100.1]×[0, 1e-3] gives 6.359, and [1e4, 1e4+1]×[0, 1e-4] gives 6.794. These boxes failed before.
- Chunk runs:
  - r ∈ [1, 1.3): CERTIFIED ≤ 13.600, 904 boxes, 33 s;
  - [1.3, 1.6): ≤ 13.384;
  - [5000, 5300): ≤ 13.560.
- The full run is POD; see the commands at the end. Quote **c_M ≤ 13.60** once all chunks print CERTIFIED. The far field is 7.625.

**Downstream.** 12's flux-inverse constant is c_M·266.5 + 6·2πc₀_M/ν. With 13.60 and 0.21 it becomes **3.625e3 + 257 = 3.88e3** (was 3.82e3, +1.6 %).

**Self-referee.** Independent float quadrature of the raw heat-Leray kernel (not the h-profile) gives:
- r = 1, θ = 0.16: 13.3925 ≤ 13.4756;
- r = 100, θ = 0: 6.137 ≤ 6.359;
- νrM at (0.3, 0.3): 0.20344 ≤ 0.20465;
- νrM at (0.01, 1.0): 0.19883 ≤ 0.19998.

All boxes lie above the float value by 0.5–4 %, which is consistent.

## 2. 08 EXT-BDRY boxes — `cert/extbd_arb.py` (pod-ready)

Changes to the script:
- **θ coverage bug fixed.** In 17's version only the last shell's last block reached π. `float(PI.upper())` also rounds to fl(π) < π. Every shell's last block now ends at nextafter(π, 4).
- **Chunking.** `full Tv Tq i0 i1 [j0 j1]` runs R-shells i0..i1−1 and θ-blocks j0..j1−1 of the 64 blocks.
- **Per-shell output.** Each shell prints a CERTIFIED or FAILED line. An unresolved leaf is reported instead of aborting the run.

Sandbox result, (25.01, 19.51), COMPUTED-RIGOROUS:
- all 20 shells 0–19, i.e. R ∈ [100, 131172];
- shell 20, θ-blocks 1–63.

Worst values so far:
- Q_v 25.00485 (shell 3);
- Q_q 19.50030 (shell 19).

What remains is the wake block θ ∈ [0, π/64] for R ∈ [131172, 1e6] (shell 20 block 0, shells 21–22). It needs more than 60 s per piece, so it is a pod job. The |x| ≥ 1e6 tail (`extbd_tail.py`) is already arb.

## 3. WHC truncation in N — `scripts/whc65.py` (pod-ready)

New usage: `whc65.py N [--parts=A1,A3,A2,B,B2,C] [--mu=herm|nys] [--nys=2201]`.
- There is a timestamped, flushed line per R.
- With no flags, the output reproduces `whc_N20.log`.

**Lemma WHC-TR (PROVED).** Setup:
- U: f ↦ e^{η²/8}f maps L²(w) unitarily onto L²(ℝ).
- It carries X_k = M_{φ₁}K_{kt} + jt·M_{φ₀}S_{kt} to T = M_{ga}C M_g + jt·M_g D M_g, where
  - g = e^{−η²/8} and a = −η/2;
  - C is convolution with e^{−kt|·|}, whose symbol has sup 2/kt;
  - D is convolution with sgn·e^{−kt|·|}, whose symbol is 2|ξ|/(kt²+ξ²), with sup 1/kt;
  - sup|ga| = e^{−1/2} (at η = 2).

Consequences:
- **(a)** μ_k ≤ (1 + 2e^{−1/2}/(Ω√(νx)))/k for k ≥ 1.
- **(b)** μ_k^N := ‖P_N X P_N‖ is nondecreasing in N (compressions), and P_N → I strongly, so **μ_k^N ↑ μ_k**.

Together: convergence is PROVED, with the bracket μ_k^N ≤ μ_k ≤ (a).

**Float N = ∞ values.** A Nyström discretisation of T was run at h = 0.04 and 0.02, with |η| ≤ 22 (26 checked). At x = 300:

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| μ_k^∞ | 3.085 | 0.784 | 0.427 | 0.298 | 0.229 | 0.186 | 0.157 |
| N = 20 (11's value) | 3.085 | 0.773 | 0.373 | 0.233 | 0.164 | 0.126 | 0.102 |

- The majorant (a) at x = 300 is 1.89/k.
- **So 11's μ₂..μ₆ are low by 13–35 % at R = 300.** At R = 400 the gap is 18–43 %, and μ₁ there is 0.792 against 0.770 (−3 %). μ₀ is correct.
- The deficit is the slow N^{−1/2} decay caused by the sgn kink of S.

Checks:
- Nyström agrees with the Hermite values for k = 0, 1 to 4 digits.
- The majorant lies above the Nyström values in every row.

Impact: 11's Perron root and G(R₀) (0↔1 dominated) move only through the rowmax terms k ≥ 2. The pod run with `--mu=nys` gives the N = ∞ ladder (B, B2). The Hermite parts A2/C (block propagators) remain Galerkin/float: observed convergence only.

## 4. N01_mu_cert.log — REGENERATED (COMPUTED-RIGOROUS)

- The script now has `N0`/`N1` parts, each ≤ 60 s. The crude tail is printed only where it applies, and the chunk max is labelled as a chunk max.
- The log contains:
  - N₀ ∈ [1.7373224, 1.7398651] and N₁ ∈ [2.3899894, 2.3902432];
  - all 44 lines k = 1..44 (μ̄₁ ≤ 1842.87, μ̄₄₄ ≤ 7.76052);
  - crude bound k ≥ 45 ≤ 321.506.
- Summary line: sup μ̄_k ≤ 1842.88. This reproduces 17 exactly.

## 5. Re-checks

### 5.1 WHC-NT (11's norm → 12/13 norms): REDUCED

In the wake, W² = (1+r)(1+r−x) ≈ x(1 + νη²/2), with η = y/√(νx).

**(→) Output direction, PROVED at thin-layer order.**
- Write ω_k = S(x)g_k(η), where S is 11's amplitude scale.
- The thin-layer velocity is u_k = −∫^y ω_k.
- Then sup_y|u_k| ≤ S(x)√(νx)·√(2√π)·‖g_k‖_{L²(w)}, by Cauchy–Schwarz with ∫e^{−η²/4} = 2√π.
- W ≈ √(1+x)·(1 + νη²/2)^{1/2} grows in η, but u_k tends to −S√(νx)·m_k as η → ∞, where m_k := ∫g_k dη.
- **If m_k = 0:** |∫^η g_k| ≤ ‖g_k‖·(∫_{|η|}^∞ e^{−s²/4}ds)^{1/2} ≤ π^{1/4}e^{−η²/8}‖g_k‖. Since (1 + νη²/2)e^{−η²/4} ≤ 1 (ν/2 < 1/4), this gives
  - sup W|u_k| ≤ π^{1/4}·√((1+x)νx)·S(x)·‖g_k‖_{L²(w)}.
- **If m_k ≠ 0:** W|u_k| is unbounded in η. The net-circulation part must be split off, as the Ω-class/r⁻¹ tail of 12 §2.3.
- This direction also holds only modulo the O(d) elliptic correction (M1), which is [open].

**(←) Input direction, FAILS as posed.**
- Y_ext data have sup W²|G| < ∞. That allows η-decay like (1 + νη²/2)^{−1}.
- L²(w) with w = e^{η²/4} requires Gaussian decay.
- So Y_ext ⊄ 11's forcing space (H4), and Lemma W cannot be applied to general exterior data.
- **Fix, not done:** re-pose 11 in a polynomial weight L²(⟨η⟩^{2m}), m ≥ 2, where the OU propagator is still bounded; H1 and μ_k must then be recomputed. whc65 needs a new weight option.
- The qualitative conclusions of 17 §5 stand; 11's numbers still do not transfer.

### 5.2 ψ convention (10 A.2 condition (a)): CONSISTENT

`prod/spec_core.py` is identical to `prod/re65/spec_core.py`. Its lines 13–15 and 307–309 give:
- G = r²(Δψ + ω), so Δψ = −ω;
- the advection term is e^{−2ξ}(ψ_θω_ξ − ψ_ξω_θ) = (r^{−1}ψ_θ)ω_r − ψ_r(ω_θ/r).

Therefore:
- **u_r = r^{−1}∂_θψ and u_θ = −∂_rψ**, i.e. u = (∂_yψ, −∂_xψ).
- The outer ψ ~ r sin θ = y gives u = e₁, as it should.
- The ring flux (line 327) is ψ_θω − νω_ξ = R(u_rω − ν∂_rω), which agrees with 10's F_r.

So R1's added term −(1/ν)(D_θψ̃·ω)_k has the correct sign.

### 5.3 agrp_f0off.py Part 2: PATCHED

- A = 1/(2ν) and the √ν factor are now read from PPL_NU (Fraction-parsed, so "2/65" works). The script prints the values it uses.
- PPL_D was already read; Part 2 has no D dependence.
- The default environment reproduces the Re = 50 output exactly.
- With PPL_NU = 2/65 it prints A = 16.25 and √ν = 0.175412.
- The zeros at x = (200, ·) are pre-existing (the data support is |y| ≥ R₀) and are not a patch artefact.
- Note: in the rigorous part, `iv.mpf(_NU)` needs a decimal string; "2/65" would fail there. Not changed.

## Pod commands

```
cd /root/cyl/prod/final_proof/cert
printf '%s\n' "1 1.3" "1.3 3" "3 10" "10 100" "100 1000" "1000 5000" "5000 10000" "10000 20000" | xargs -P 4 -I{} sh -c 'python3 -u cM2_arb.py cM 2e4 13.6 {} > "cM_arb_$(echo {} | tr " " _).log"'   # c_M (~1-2 h/4 cores); cert = max of chunks and 7.625
python3 -u extbd_arb.py full 25.01 19.51 20 21 0 1 > extbd_arb_s20b0.log & python3 -u extbd_arb.py full 25.01 19.51 21 22 > extbd_arb_s21.log & python3 -u extbd_arb.py full 25.01 19.51 22 23 > extbd_arb_s22.log; wait
cd .. && for N in 40 60 80; do python3 -u scripts/whc65.py $N > cert/whc_full_N$N.log; done; python3 -u scripts/whc65.py 40 --mu=nys --parts=A1,A2,B,B2 > cert/whc_nys.log
```
