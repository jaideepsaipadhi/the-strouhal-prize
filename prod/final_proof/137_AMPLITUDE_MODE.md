# 137 — The amplitude (Landau) direction of the bordered core inverse at Re = 65

2026-09-28, round v27, item 3 (math side). Answers REFEREE "115" ("the phase border kills ∂_t x̄ but not the Landau amplitude direction, exponent ≈ −2σ; ×5–20 conditioning may remain; measure it") and ledger 02 v26 REMAINING (2).
Inputs: ROUND_V27_CONTEXT; 115 §0/§2.3; 70 (Lemma B, u = ∂R/∂Ω, φ); 81; DNS runs `/root/cyl/dnsval/ck_s1.npz`, `ck_s2.npz` (the 16,10,M=48 run that seeded pol_k8 → pol_k16; St 0.14050, C_d 1.3907).
Owned: this file and `scripts/am_*.py` with their logs. Nothing else edited.
Labels: PROVED (algebra, exact) / IND (float, indicative) / OPEN.

## 0. Status

| # | Question | Answer | Status / evidence |
|---|---|---|---|
| 1 | Does the bordered inverse blow up like 1/\|λ₂\|, λ₂ the next Floquet exponent? | **Yes, exactly, with the eigenvalue condition number as the prefactor.** The formula is two-sided (Theorem 137-F): ‖M⁻¹‖ = κ̂₂/\|λ₂\| + O((1+κ₂)‖M′⁻¹‖), where M′ is the bordered operator deflated of λ₂ | **PROVED** (finite-dimensional algebra; hypotheses H1–H4 below) |
| 2 | Value of the slowest nontrivial Fix(S) Floquet exponent at Re = 65 (16,10,M=48 orbit) | **λ₂ = −0.0134 ± 0.0009** (single-mode linear-regime fit, t ∈ [736, 1305]). Earlier nonlinear windows give −0.008…−0.017. Multiplier μ₂ = e^{λ₂T} ≈ 0.83 | IND (`am_relax2.log`) |
| 3 | Next exponents | A complex pair **−0.025 ± 0.058i** (\|λ\| = 0.063) and a real **≈ −0.08** (±0.01) | IND (`am_relax.log`, pencil fits p = 3–4) |
| 4 | Landau prediction −2σ_r | σ_r = 0.026 ± 0.002 (linear phase) ⇒ −2σ_r ≈ **−0.052**. The slowest mode is **4× slower than Landau**. Landau's number matches the second group (\|λ\| 0.05–0.08), not λ₂ | IND (`am_sigma.log`) |
| 5 | **The number** | 1/\|λ₂\| ≈ **75** (range 60–130). The referee's ×5–20 corresponds to the Landau group (1/0.063 ≈ 16, 1/0.052 ≈ 19). The full factor is 75·κ̂₂, where κ̂₂ (eigenvalue condition number × ‖a_φ‖/‖Ea‖) has not been measured | IND; κ̂₂ **OPEN** |
| 6 | What the λ₂ mode is | Hypothesis: a **finite-domain far-wake mean-flow (transport) mode**, with rate ≈ 1/(transit time to R = 100). If so, it is a discretisation of the wake's essential spectrum, which touches 0 on the unbounded domain, and it belongs to the exterior/wake side of the parametrix (105), not the R₁ = 20 core | OPEN (conjecture; test in §4) |

**Verdict: REDUCED.** The amplitude-mode issue is a genuine near-singularity, with 1/|λ₂| ≈ 75 rather than 5–20. It is exactly quantified by Theorem 137-F. Two inputs are missing (§4): the prefactor κ̂₂, and a harmonic-balance or monodromy confirmation of λ₂ on pol_k16 itself. The script for the second is ready.

## 1. Setting

- The Galerkin residual is R(c, Ω) = Ω E∂_τ c + N(c) + (closure rows). E is the Stokes-pairing form of Δ (the ∂_t weight, k-diagonal).
- A := D_cR(c̄, Ω̄) is the field Jacobian. u := ∂_ΩR = E t + u_cl, where t = ∂_τ c̄ and u_cl is the Ω-derivative of the row-B DtN (gal_bc `boundary_rows_dOmega`).
- φ is the phase row (Riesz dual of t, 70 §2.3). The bordered operator is M = [[A, u], [φᵀ, 0]] (gal_jac `jac_action`).
- **Floquet pencil.** A periodic Floquet solution e^{λt}v(τ) of the linearised flow satisfies (A + λE)v = 0 in the Galerkin space. So λ = 0, v = t is the trivial pair (At = 0).
- The same exponents are those of the monodromy of the time-stepped Galerkin flow, λ = ln μ / T, modulo iΩ. The DNS (gal_dns) is that flow, up to the SBDF3 error and the lagged D (§3 caveats).

Hypotheses:
- **H1.** ker A = span{t}, and 0 is algebraically simple for the pencil: ℓ₀ᵀEt ≠ 0, where ℓ₀ᵀA = 0 (REFEREE 923).
- **H2.** φᵀt ≠ 0.
- **H3.** λ₂ ≠ 0 is a simple eigenvalue of the pencil, with right vector a (Aa = −λ₂Ea) and left vector ℓ₂ (ℓ₂ᵀA = −λ₂ℓ₂ᵀE), normalised so that ℓ₂ᵀEa = 1.
- **H4.** The deflated bordered operator M′ (defined below) is invertible.

## 2. Theorem 137-F (bordered inverse along the amplitude mode) — PROVED

Notation:
- Π := Ea ℓ₂ᵀ (an oblique projector on the row space Y, since ℓ₂ᵀEa = 1); Y′ := ker ℓ₂ᵀ.
- X′ := {v : ℓ₂ᵀEv = 0}.
- a_φ := a − (φᵀa/φᵀt) t.
- M′ := M restricted to X′ × ℝ → Y′ × ℝ. This is well defined when ℓ₂ᵀu = 0; see (iii) for the general case.

**(i) Exact image.** M(a_φ, 0) = (−λ₂Ea, 0). Hence M⁻¹(Ea, 0) = −a_φ/λ₂, and

  ‖M⁻¹‖ ≥ ‖a_φ‖_X / (|λ₂| ‖Ea‖_Y).

*Proof.* A a_φ = Aa − (φᵀa/φᵀt)At = −λ₂Ea, and φᵀa_φ = 0 by construction. The border column is multiplied by σ = 0. ∎

**(ii) Two-sided formula when u = Et (u_cl = 0).**

  M⁻¹(f₁, f₂) = −(ℓ₂ᵀf₁/λ₂) a_φ + M′⁻¹((I−Π)f₁, f₂),

so that, with κ₂ := ‖ℓ₂‖_{Y*}‖Ea‖_Y ≥ 1 (the eigenvalue condition number) and κ̂₂ := ‖ℓ₂‖_{Y*}‖a_φ‖_X,

  | ‖M⁻¹‖ − κ̂₂/|λ₂| | ≤ (1 + κ₂) ‖M′⁻¹‖.

*Proof.*
1. ℓ₂ᵀEt = 0: since 0 ≠ λ₂, λ₂ℓ₂ᵀEt = ℓ₂ᵀ(A + λ₂E)t − ℓ₂ᵀAt = 0. Hence t ∈ X′ and u = Et ∈ Y′.
2. A maps X′ into Y′, because ℓ₂ᵀAv = −λ₂ℓ₂ᵀEv = 0. So M′ : X′ × ℝ → Y′ × ℝ is well defined.
3. Split f₁ = Πf₁ + (I−Π)f₁.
   - For the Π part, by (i) the solution is −(ℓ₂ᵀf₁)a_φ/λ₂, with σ = 0 and φᵀ(·) = 0.
   - For ((I−Π)f₁, f₂) ∈ Y′ × ℝ, write v = βa + v′ with v′ ∈ X′. Applying ℓ₂ᵀ to the first row gives −λ₂β + σℓ₂ᵀu = 0. Since ℓ₂ᵀu = 0, β = 0, and (v′, σ) = M′⁻¹((I−Π)f₁, f₂).
4. The two parts are added by linearity. Uniqueness holds because M is invertible (H1, H2, H4). The norm bound is the triangle inequality with ‖I−Π‖ ≤ 1 + κ₂. ∎

**(iii) With the DtN part u_cl ≠ 0.** The step β = 0 is replaced by β = σ(ℓ₂ᵀu_cl)/λ₂. This adds at most |ℓ₂ᵀu_cl|·‖a‖·|σ|/|λ₂| to (ii), again an O(1/|λ₂|) term, weighted by the small projection of the DtN Ω-derivative on ℓ₂. Here M′ is taken with u replaced by (I−Π)u.

**(iv) Several slow exponents.** For a cluster of simple exponents λ_j (the real λ₂, the pair λ₃,₄ = −0.025 ± 0.058i, λ₅ ≈ −0.08), apply (ii) with the spectral projector of the cluster. This gives ‖M⁻¹‖ ≤ Σ_j κ̂_j/|λ_j| + (1 + ‖Π_cl‖)‖M′⁻¹_cl‖. At Re = 65: 1/|λ| = 75, 16, 16, 12.

**Consequence.** The phase border removes exactly one exponent, λ = 0. Every other small Floquet exponent enters ‖M⁻¹‖ additively as κ̂_j/|λ_j|. There is no cancellation, by the lower bound (i). The "amplitude conditioning" is therefore κ̂₂/|λ₂|, with |λ₂| the slowest nontrivial decay rate of the orbit in Fix(S).

## 3. Measurement of the slow exponents (IND)

The DNS approach to the orbit (16,10,M=48, dt = 0.01, SBDF3; the run whose output was Newton-polished to pol_k8/pol_k16) is used as a Floquet experiment.

- **Observable.** The lift envelope A_n (peak |C_l| every half period, since |C_l| peaks are equal under Fix(S)). Its deviation A_n − A_∞ is a sum over Fix(S) Floquet modes of c_j μ_j^{2n/T}.
- **A_∞.** A_∞ = 0.1516311, with spread 1e-6 over the last 40 peaks of s2.

Results:
- **`am_relax2.py`, late window t ∈ [736, 1305].** The deviation is 1.5e-5 → 1e-6, so this is the linear regime, and a single exponential fits to rms 1.3e-6: **λ₂ = −0.01344 ± 0.00089**.
- **Joint check across the gap.** |e| goes from 6.4e-4 at t = 433 to 1.5e-5 at t = 739, which gives rate −0.0122. This is consistent.
- **`am_relax.py`, matrix pencil on t ≥ 260 / 300.** Fits to 4e-3 / 9e-4 relative residual give
  - the real slow mode at −0.0106 / −0.0111,
  - a complex pair −0.021…−0.026 ± 0.058i, stable across windows,
  - a faster real mode, −0.08…−0.2, poorly determined.
- **`am_sigma.py`.** The linear growth of the steady flow's shedding mode is σ_r = 0.022–0.028 (t ∈ [40, 160]). So Landau's −2σ_r ≈ −0.05.

Caveats (self-referee):
- **C1. The DNS is not the HB root.** The DNS orbit has |R| = 5e-3 (trace rows) against pol_k16. Exponents move by O(5e-3 × ‖M⁻¹‖) at worst, which could be 20–40% on λ₂. So λ₂ is IND at the ±40% level, not ±7%.
- **C2. Lagged drag.** gal_dns lags D with a τ = 20 running mean, which is an extra filter state (rate ≈ −0.05) absent in the HB problem, where D is eliminated by the drag row. It can couple to the mode group at −0.05…−0.08, which is exactly where Landau's mode sits. It is unlikely to produce the −0.013 mode, which is 4× slower than the filter.
- **C3. One observable.** Modes invisible in C_l would be missed. Fix(S)-antisymmetric modes do not enter the HB problem (it is posed in Fix(S)), but symmetric modes with zero lift signature would. A monodromy Arnoldi (`am_floquet.py`) removes this caveat. It did not finish in the sandbox: the box was at load 31 on 2 cores.
- **C4. The pencil fits of the fast modes are unstable** across windows (−0.08 to −0.2). Only λ₂ and the pair are robust.

## 4. Minimal missing inputs (to CLOSE)

1. **Confirm λ₂ on pol_k16 and get the right mode a.** Run on the pod: `python3 scripts/am_floquet.py 20 0.01 1e-6`. This is the monodromy Arnoldi about ck_s3, about 7 min on 1 idle core; it writes `am_floquet.{log,npz}`. The expected output is a multiplier ≈ 0.83 next to the trivial 1.
2. **κ̂₂ = ‖ℓ₂‖‖a_φ‖.** This needs the left mode: a few transposed shift-invert solves (Aᵀ + λ₂Eᵀ) with gal_jac `pack_adjoint` and the oseen PC, at λ₂ ≈ −0.013, measured in the loop/proof norm. If κ̂₂ ≫ 1 (115 §2.3 found Riesz projectors of norm 10²–10⁴ for the steady-flow modes), the real factor is 75·κ̂₂.
3. **Nature of the λ₂ mode (§0 row 6).** Repeat §3 at R = 50 (the `gal_dns` outer radius). If λ₂ scales like 1/R, it is the discretised wake transport spectrum.
   - In that case, the cure is architectural: 105's parametrix places the wake in the exterior inverse (weighted norm). The core block (R₁ = 20) then sees only the Landau group, with |λ| ≈ 0.05–0.06, i.e. ×16–19, which is the referee's range.
   - If λ₂ does not scale with R, the core must carry a two-dimensional border (phase + amplitude, Lemma B with G = [u, Ea]), which removes the 1/|λ₂| exactly by (ii).

## 5. Self-referee

- **Theorem 137-F** is elementary linear algebra in the finite Galerkin space. The only substantive hypothesis is H3/H4. The continuum statement would need λ₂ isolated from the essential spectrum, which is false on the unbounded domain if row 6 holds. This is flagged; nothing is claimed about the continuum.
- **u = Et vs u_cl.** For (ii) the Ω column must equal Et. The closure part u_cl is small (row-B DtN Ω-derivative, ~3e-5 FD-consistent) but not zero. It is handled by (iii), with its own 1/|λ₂| term.
- **All numbers come from a DNS observable, not from the HB operator of pol_k16.** They are IND, and C1–C4 bound their meaning. The lower bound (i) guarantees that ×(1/|λ₂|) is real once λ₂ and a are confirmed on the HB root.
- **Units.** E carries ∂_t = Ω∂_τ, so λ is per unit time (radius/U), the same as the DNS clock.
