# 106 — Parametrix gluing: numbers for the error E = LP − I (float, INDICATIVE)

2026-09-28, round v22. Companion to 105 (the gluing theorem, written concurrently). **No proof file other than this one was edited; 02_LEAF_LEDGER.md untouched.** Everything here is float, no arb, no large matrices. Label: **IND** throughout unless stated.

Parametrix per harmonic k: P = χ₁L_core⁻¹η₁ + χ₂L_ext⁻¹η₂ on the overlap [R₁, R₂], so that LP − I = E_a + E_b + E_c with
- (a) E_a = [L, χ₂]L_ext⁻¹η₂ (exterior commutator; [L,χ]u = (∂₁χ)u − 2ν(∇χ·∇)u − ν(Δχ)u + p∇χ),
- (b) E_b = [L, χ₁]L_core⁻¹η₁ (core commutator),
- (c) E_c = χ₂[(U−e₁)·∇ + (·)·∇U]L_ext⁻¹η₂ (wake perturbation; L_ext = whole-plane Oseen about e₁, λ = ikΩ̄).

## Scripts

| script | log / json | content | time |
|---|---|---|---|
| `scripts/px_commutator.py [--fluxonly] [--calib]` | `px_commutator.log/.json`, `px_commutator_flux.log/.json`, `px_calib.log` | **natural norm of 12** (X: sup W\|v_k\|; Y: flux sup W²\|G\| ⊕ Ω-class sup W\|m\|). Pointwise response A(x) = ∫\|∇𝔈_k\|/W² + [k≠0]∫\|𝔈_k\|/W over the data domain; (a),(b),(c) = sup_x coefficient(x)·A(x). Linear (smoothstep) ramp on [R₁,R₂] | 2–4 min |
| `scripts/px_logcut.py [--fluxonly]` | `px_logcut.log/.json`, `px_logcut_flux.log/.json` | same, **wide logarithmic** cutoff χ = smoothstep(ln(r/R₁)/ln(R₂/R₁)), R₂ = 10³, 10⁴; (c) with the factor 2 (both flux terms) and the k=1 lift harmonic added | 3.5 min each |
| `scripts/px_core.py` (library), `px_scan.py fft R₁`, `px_run.sh` | `px_fft_{10,20,30,50}.log/.json` | **per-harmonic L² (Leray H) norm**, periodic FFT box (L = max(256, 2.5R₂), N = 512), power iteration with exact adjoints; ops pa/pb = pressure part p∇χ alone; lin/log profiles; k ∈ {0,1,2,4} | ~20 s per entry |
| `scripts/px_hik.py` | `px_hik.log/.json` | fine small box (L = 80, h = 0.156) at k = 16, 64 | 40–70 s per entry |
| `scripts/px_scan.py sym`, `px_summary.py` | `px_sym.log/json`, `px_summary.log/json` | whole-plane symbol majorants r_k = sup 1/\|D\|, g_k = sup\|ξ\|/\|D\| for k ≥ 16; assembly; oscillating-harmonic model | 1 min |
| `scripts/px_wake.py` | `px_wake.log` | frozen-coefficient symbol ratio and a 1-D wake-axis Neumann model | 1 min |

**Kernel.** k = 0: the exact Oseen tensor (∂₁Δ⁻¹G₀ = Φ + νG₀). k ≠ 0: proxy = same formula with G → G_λ and the Leray potential part damped by min(1, 1/(\|λ\|r)) (true far field 𝔐₀∂∂Φ = ∂∂Φ/λ). Plancherel calibration (`px_calib.log`): proxy/exact ‖𝔈_k‖_{L²} = 1.007 / 1.014 / 1.029 / 1.125 / 1.366 at k = 1/2/4/16/64, i.e. **the proxy over-estimates** (conservative) and is accurate at low k where it matters.

**Core proxy (b).** Whole-plane Oseen restricted to data in 1 ≤ r ≤ R₂ (no wall, no boundary condition at R₂). This is the Stokes/Oseen annulus proxy requested; it ignores the wall layer, which is legitimate only because χ₁′ is supported at r ≥ R₁ ≥ 10.

**Wake (c), ASSUMPTIONS.** Ū − e₁ = drag-1.36 Oseen far wake: deficit −F/√(4πνx)·e^{−y²/(4νx)} (x > 0) plus potential source F x/(2π r²), F = C_D·(D/2)·2 = 1.36 (ASSUMED C_D = 1.36 at Re 65). Oscillating harmonics (ASSUMED model): k = 1 lift C_L = 0.2 (column 2 of 𝔈₁) in px_commutator/px_logcut; in px_summary \|U_j\| ≤ 0.4·0.3^{j−1}√(10/R₁), \|∇U_j\| ≤ \|U_j\|(0.51j + 1/√(4νR₁)), j = 1..3. These are plug-ins, not x̄ values.

## 1. (a)+(b) commutators

**Natural norm, linear ramp** (`px_commutator.log`, with Ω-class / flux-only):

| k | best (R₁,R₂) | (a) | (b) | (a) flux-only | (b) flux-only |
|---|---|---|---|---|---|
| 0 | (20, 200) | 0.15 | 0.24 | = | = |
| 1 | (10, 50) | 10.0 | 4.8 | 0.19 (10,200) | 0.27 |
| 2 | (10, 200) | 4.4 | 3.8 | 0.12 | 0.16 |
| 4 | (10, 200) | 1.6 | 1.5 | 0.060 | 0.060 |
| 16 | (10, 200) | 0.26 | 0.23 | 0.017 | 0.017 |
| 64 | (10, 200) | 0.062 | 0.055 | 0.008 | 0.008 |

The linear ramp with R₂ − R₁ small (e.g. (30,50)) is 2–4× worse. At k = 1 the Ω-class response ∫\|𝔈₁\|/W (the r⁻² /\|λ\| Leray far field against W⁻¹ data) dominates (a),(b); flux-only data give ≤ 0.6 everywhere.

**Wide log cutoff** (`px_logcut*.log`), (a)+(b):

| k | (10,10³) | (10,10⁴) | (20,10⁴) | (30,10⁴) | flux-only (30,10⁴) |
|---|---|---|---|---|---|
| 0 | 0.31 | 0.15 | 0.096 | **0.076** | 0.076 |
| 1 | 7.6 | 6.6 | 7.6 | 8.3 | **0.086** |
| 4 | 1.11 | 0.75 | 0.85 | 0.91 | 0.034 |
| 16 | 0.18 | 0.12 | 0.14 | 0.15 | 0.010 |
| 64 | 0.046 | 0.028 | 0.032 | 0.035 | 0.004 |

**L² (Leray) norm** (`px_fft_*`, `px_hik`, `px_summary`): k = 1: (a) 1.7–3.9, (b) 0.7–2.0; k = 2: ≈ 0.4–1.6 each; k = 4: 0.09–0.40; k = 16, 64: 0.10–0.34 each, **floor set by the pressure part p∇χ** (pa/pb = 0.09–0.20 at R₂ = 50–100, k-independent). k = 0 in L²: 500–1050 (box-limited; the k = 0 Oseen inverse is unbounded on L², so L² is not a usable norm at k = 0).

**Verdict (a)+(b):** a wide log cutoff makes the commutators small (**< 0.1 at k = 0, < 0.35 at all k**) *provided the commutator source is booked as flux*. The transport part (∂₁χ)u booked in the Ω-class costs 7–8 at k = 1 and ~1 at k = 4. So the commutators are **not** the obstruction, conditional on (i) a flux-form booking of (∂₁χ − νΔχ)u (e.g. write it as ∇·(χ-antiderivative) or put it in 12's flux slot with the W² weight and check), and (ii) the pressure term p∇χ, which px_commutator omits (L² value 0.1–0.2 at R₂ ≤ 100, ∝ sup\|∇χ\|, so ≲ 0.02 for the wide log cutoff by scaling; not computed in the weighted norm).

## 2. (c) wake perturbation — dominant

Natural norm, sup_x χ₂·W²\|U−e₁\|·A(x) (px_commutator: one flux term; px_logcut: ×2 and lift added):

| k | px_commutator, linear ramp, all (R₁,R₂) | px_logcut full | px_logcut flux-only (30,10⁴) |
|---|---|---|---|
| 0 | **32.5–33.2** (argmax on the axis x = 10³–3·10³) | 94 | 94 |
| 1 | 503–531 (flux-only 20–29) | 905–1030 | 16.7 |
| 2 | 138–150 (flux-only 12–22) | — | — |
| 4 | 41–49 (flux-only 5.8–13) | 78 | 3.4 |
| 16 | 6.3–7.8 (flux-only 1.8–3.6) | 11.4 | 1.10 |
| 64 | 1.8–2.5 (flux-only 0.81–1.6) | 2.75 | **0.49** |

L² norm: (c) = 3.1–4.4 at k = 1, 2, 4 for every (R₁, R₂) scanned (R₁ = 10, 20; R₁ = 30, 50 rows running, `px_fft_30/50.log`); 1.40–1.43 at k = 16 and 0.42–0.44 at k = 64 (`px_hik`); k = 0: 90–150 (box). Symbol majorant (px_summary): 0.96 (R₁=10) → 0.43 (R₁=50) at k = 64.

1-D axis model (px_wake): spectral radius of the wake Neumann operator 0.2 (k=0), 1.2 (k=1), 1.6 (k=4), 0.07 (k=16) at R₁ = 100. Frozen symbol ratio at R₁ = 100: 16 (k=1) … 1.0 (k=16) … 0.10 (k=290); it is < 0.5 at k ≥ 16 only for R₁ ≳ 10⁴.

Oscillating harmonics (px_summary, ASSUMED model): the cross-harmonic coupling U_j·∇ lands on L_{k∓j}⁻¹; any k with k∓j = 0 hits the unbounded (in L²) k = 0 inverse → ∞; k = 4 gives 40–62, k = 64 gives 0.7–1.7.

## 3. (d) Downstream wake decay — why (c) does not improve with R₁

Along the axis the Oseen deficit is F/√(4πνx) and W = √((1+x)(1+s)) with s ≈ 0, so

  **W\|U − e₁\| → F/√(4πν) = 1.36/0.622 = 2.19 as x → ∞** (and bounded, not decaying, in the whole parabolic region s ≲ 1/ν).

The wake is exactly marginal for the W weight. The X-response W·A(x) to unit Y data is ≈ 13–15 on the axis for x = 10²–10⁴ (`px_commutator.log` (d) profile: WA = 9.4 / 11.1 / 15.2 / 14.9 / 13.7 at x = 100 / 200 / 10³ / 3·10³ / 10⁴). The product W²\|U−e₁\|A is therefore 20–33 for all x ≥ 100 and **independent of R₁** (the sup sits far downstream, not at R₁). Increasing R₁ only removes the near-body part, which is not where the sup is. The L² numbers show the same thing (3.1–4.4 unchanged from R₁ = 10 to 20). This is structural: no choice of (R₁, R₂, χ) makes (c) small at k ≲ 64.

## 4. Totals: does any choice give ‖E‖ ≤ 0.5?

Best total ‖E_a‖+‖E_b‖+‖E_c‖ per k (best configuration; natural norm, flux-only booking, wide log cutoff (30, 10⁴), which is the most favourable reading):

| k | (a)+(b) | (c) | total | ≤ 0.5? |
|---|---|---|---|---|
| 0 | 0.08 | 94 | 94 | no |
| 1 | 0.09 | 17 | 17 | no |
| 4 | 0.03 | 3.4 | 3.4 | no |
| 16 | 0.01 | 1.10 | 1.1 | no |
| 64 | 0.004 | 0.49 | 0.49 | marginal |
| ≳ 100 | — | ~0.49·(64/k)^{½} (extrapolated) | < 0.4 | yes (IND) |

With the Ω-class part counted, or in L² with the oscillating harmonics, every k ≤ 64 fails by a larger factor.

**Answer: No.** No (R₁, R₂) ∈ {10,20,30,50}×{50,100,200}, nor a wide log cutoff to 10⁴, gives ‖E‖ ≤ 0.5 for |k| < ~64. **The wake term (c) dominates** by 1–3 orders of magnitude over the commutators; the commutators are harmless with a wide log cutoff and a flux booking. The wake failure is structural (§3: W\|U−e₁\| → 2.19 downstream).

**Minimal design change indicated (not proved):** the exterior reference operator must contain the wake at low k, i.e. L_ext = Oseen linearized about the (steady) Oseen wake Ū_w, or the exterior inverse is taken for L about e₁ + Ū_w,0 and only the oscillating harmonics and Ū − Ū_w (which decays faster, ~x⁻¹ in the parabolic region) are perturbative. The pure Oseen-about-e₁ parametrix is usable only for |k| ≳ 64–100.

## Status

| item | status | evidence |
|---|---|---|
| (a) exterior commutator, natural norm | REDUCED (IND): ≤ 0.08 (k=0), ≤ 0.09 all k flux-booked, wide log cutoff; Ω-class booking 7–8 at k=1 | px_logcut*.log, px_commutator*.log |
| (b) core commutator (whole-plane annulus proxy) | REDUCED (IND): same sizes as (a); proxy has no wall | same |
| pressure part p∇χ | OPEN in weighted norm; L² 0.09–0.20 (R₂ ≤ 100) | px_fft_*.log (pa, pb) |
| (c) wake perturbation | OPEN, **FAILS** for k ≲ 64: 94 / 17 / 3.4 / 1.1 / 0.49 at k = 0/1/4/16/64 (best case) | px_logcut_flux.log, px_fft_*, px_hik |
| (d) downstream decay | PROVED (elementary): W\|U−e₁\| → F/√(4πν) = 2.19 on the axis; numerics confirm R₁-independence | §3, px_commutator.log (d) |
| ‖E‖ ≤ 0.5 for some (R₁,R₂,χ) | **NO** for \|k\| < ~64 (IND); yes for \|k\| ≳ 100 (IND, extrapolated) | §4 |
| L² scan R₁ = 30, 50 | running at write time (`px_run.sh`); does not affect the verdict (c is R₁-flat) | px_fft_30/50.log |

## Self-referee

1. **Upper bounds, not norms.** The natural-norm numbers are sup_x coefficient·A(x) with A from \|kernel\| integrals: triangle-inequality upper bounds. They can over-estimate the operator norm; the failure verdict for (c) is therefore not a proof of failure. Support that it is real: the L² power-iteration values (true operator norms of the model) also fail (3–4 at k ≤ 4, 1.4 at k = 16), and §3's mechanism is exact.
2. **k ≠ 0 kernel is a proxy** (Leray part damped). Calibrated in L² (≤ 3% at k ≤ 4, 37% over at k = 64 — conservative). Pointwise accuracy of the damped far field was not checked against 79's grid kernel; the Ω-class numbers at k = 1 depend on it most.
3. **Core proxy has no cylinder.** (b) is only meaningful because χ₁′ sits at r ≥ 10. A true L_core⁻¹ (annulus with the wall, Ū-dependent) could differ by the ratio ‖L_core⁻¹‖/‖Oseen⁻¹‖ (85 reports ×1.04–1.15 at k = 10–80 on a proxy Ū).
4. **Wake model is ASSUMED** (C_D = 1.36, C_L = 0.2, oscillating amplitudes). The (c) conclusion scales linearly in F; F would have to drop by ×200 at k = 0 to pass. It will not.
5. px_commutator's (c) counts one flux term; px_logcut includes the factor 2. Pressure p∇χ is missing from the weighted (a),(b) (flagged).
6. k = 0 in L² is box-limited and meaningless; k = 0 is judged in the weighted norm only.
7. The Ω-class booking of (∂₁χ)u may be an artifact of how the commutator is split; 105 should state which slot it enters. If it must be Ω-class, the commutators also fail at k ≤ 4.
