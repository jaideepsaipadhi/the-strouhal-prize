# 232 — Exterior street bounds (k ≠ 0 on r ≥ R₀) and a gradient row for w_A

Inputs: 223 (§2 table, Referee), 224 §0 (production row A has no k ≠ 0 source), 213/221 (C_res, c_r), 207 §2 (Fix(S)), 195 §3 (Theorem A,
conditional on A-i…A-vi), 205 §4 (a₀^W / e rows, adoption OPEN), ASM_THEOREM §12 l.478 (e = |ω₀|_{C^α_W}; a₀^W truncated to r ≤ R₀),
A_ROUND4 rounds 17–24 (odd-k circulation flux C_k, decay length 1/κ₁ ≈ 170).
ν = 2/65, b := 1/(2ν) = 16.25, R₀ = 200, Ω = 0.4365432 (v29) / 0.45660 (R = 200 pod orbit).
New scripts (a232/, all float unless stated otherwise):
- `scripts/a232/kern232.py Ω` computes the uniform-Oseen harmonic kernel constants (< 10 s).
- `scripts/a232/trace232.py ORBIT.npz [ρ]` computes the r = R trace norms per harmonic and the exterior sups (§1.4). It evaluates the exact
  arb element polynomials of gs_sup at ξ = 1, and the rounding radius is reported (1e-34). Runtime < 1 min, one thread.

## 0. Verdict
| item | status | value |
|---|---|---|
| **Which exterior is meant.** The NK constants of 209/223 are sups of the CENTRE x̄. For k ≠ 0 the centre's exterior is fixed by the closure. In production (gal_bc row A, 224 §0), ψ_k is harmonic outside r = R, and ω_k is the uniform-Oseen extension (row B = exact X) | **CONFIRMED (code, 224 §0)** | — |
| 1a Lemma H: for the production closure, sup_{r≥R,τ}\|U′\|, sup\|U_k\| and sup\|∇U_k\| are attained on r = R (subharmonic modulus) | **CLOSED** | Λ₁^{ext} ≤ Σ_{k≠0}\|k\|√2·S1_k, Λ₁′^{ext} ≤ Σ\|k\|·2S2_k (Wiener, from ψ_km(R)) |
| 1b Lemma M: exterior vorticity sup\|ω_k\| ≤ max_{r=R}\|ω_k\| and sup\|∇ω_k\| ≤ max_{r=R}\|∇ω_k\| (uniform Oseen, Kato) | **CLOSED** | — |
| 1c Lemma O: uniform-Oseen harmonic kernel, rate κ_k = Re μ_k − b (exact), ‖E_k‖₁ ≤ 1/(κ_k(1+νκ_k)) (closed form) | **CLOSED**; ‖∇E_k‖₁ is a majorant quadrature, **IND** | κ₁ = 5.858e-3 (1/κ₁ = 170.7); with Ω = 0.4566: 6.409e-3 (156.0). Table §1.3 |
| 1d Numbers for the R = 200 orbit | **POD** (command §1.5) | stand-in pol_k16 at R = 100 (IND trend only): Λ₀^{ext} ≤ 0.0890, Λ₁^{ext} ≤ 0.0901, Λ₀′^{ext} ≤ 0.0287, Λ₁′^{ext} ≤ 0.0292 |
| 1e Route with exterior vorticity in the velocity (the 224 row-A patch): Biot–Savart of \|ω\| | **CLOSED but useless** (modulus bounds lose the e^{−ikΩx} phase) | stand-in k = 1: sup\|U₁\| ≤ 4.1 (C–S trace) / 2.3 (grid trace) vs 0.045 true scale |
| 1f True-solution exterior street (deficit coupled): perturbation off uniform Oseen | **FAILS** for every k ≤ 32 | q_k = ‖∇E_k‖₁·sup\|u_D\| = 19.1 (k = 1, computed at Ω = 0.4365; 18.3 at Ω = 0.4566), 1.68 (k = 16), 1.03 (k = 32). The deficit must be in the operator (224) |
| 2 Gradient row for w_A (Lemma G, weight W¹) | **CLOSED as a lemma**; inputs **REDUCED** (needs the a₀^W, e and e_α rows on r ≥ R₀ − ρ; a₀^W is truncated to r ≤ R₀ in v51 and its r ≥ R₀ adoption is OPEN) | sup W\|∇w_A\|_F ≤ 8.01a + 4.71e + 2.83e_α (ρ = ½, α = ½). On r ≥ 200: ≤ 0.565a + 0.332e + 0.200e_α (≤ 1.10ρ_A) |
| 3 Exterior sups for 223/231 on r ≥ 200 | **REDUCED** to POD rows (trace232 plus usup209 [100, 200]) and the w_A rows | §3 table. The k ≠ 0 OPEN of 223 becomes POD for the centre, provided the production closure is kept |

## 1. k ≠ 0 harmonics on r ≥ R

### 1.1 The object
223 §2 needs sup_{r≥200} of U′ = Σ_{k≠0}U_ke^{ikτ} and of ∇U′ for the linearisation at x̄.
- x̄ is defined only on r ≤ R. Its exterior is whatever the closure rows encode:
  - row B: ω_r = Xω, with X the exact uniform-Oseen DtN. So ω_k^{ext} is the decaying solution of L_kω := ikΩω + ∂ₓω − νΔω = 0 with trace ω_k(R).
  - row A (production): Rψ_r + |m|ψ = 0 for k ≠ 0. So ψ_k^{ext} = Σ_m ψ_km(R)(R/r)^{|m|}e^{imθ}, which is harmonic, and the m = 0 part is a constant.
- In this extension curl U_k^{ext} = 0 ≠ ω_k^{ext}. That is 224 §0's finding. It is a property of the centre and its residual (Δ_R / C_res,
  213/221/224), not of the constants. The constants below are exact for the centre as defined.
- If the 224 row-A patch is adopted, ψ^{ext} = harmonic + Green source. Then §1.4 route Q applies (loose).

### 1.2 Lemmas (all CLOSED)
**Lemma H (exterior harmonic velocity).** Let ψ be complex, harmonic in D = {r > R}, with ∇ψ → 0. Every component of U = ∇^⊥ψ and of ∇U is a
complex harmonic function h = h₁ + ih₂. Then Δ|h|² = 2|∇h₁|² + 2|∇h₂|² ≥ 0, so |U|² and |∇U|_F² (sums of such) are subharmonic and → 0.
By the maximum principle, sup_D|U| = max_{r=R}|U| and sup_D|∇U|_F = max_{r=R}|∇U|_F. The same holds for the τ-total U′(·, τ), which has
real harmonic components for each τ. With ψ = Σ c_m(R/r)^{|m|}e^{imθ}, on r = R:
  |ψ_r|, |ψ_θ|/R ≤ S1 := Σ|m||c_m|/R ⇒ |U| ≤ √2 S1;
  ψ_rr = Σc_m|m|(|m|+1)/R², (ψ_θ/r)_r = −Σ i m c_m(|m|+1)/R² ⇒ both ≤ S2 := Σ|m|(|m|+1)|c_m|/R².
  The Hessian is symmetric and traceless, so |∇U|_F = |∇²ψ|_F = √2(|ψ_rr|² + |(ψ_θ/r)_r|²)^{1/2} ≤ 2S2.
Decay bonus: sup_{r≥ρ}|U| ≤ √2Σ|m||c_m|R^{|m|}/ρ^{|m|+1} = O(ρ^{−2}).

**Lemma M (vorticity, uniform Oseen).** Let L_kω = 0 in D, ω → 0, ω ∈ C²(D̄). Kato's inequality gives ∂ₓ|ω| − νΔ|ω| ≤ Re(ω̄L_kω)/|ω| = 0: the
ikΩ term drops because Re(ikΩ|ω|²) = 0. Hence sup_D|ω| ≤ max_{r=R}|ω|. The operator has constant coefficients, so ∂_iω solves the same
equation. Also Σ_i|∂_iω|² is a subsolution. Hence sup_D|∇ω| ≤ max_{r=R}|∇ω|.
Caveat: the drift is e₁ only. For a variable drift Ū the |ω| part still holds, but ∇ω picks up ∇Ū terms.

**Lemma O (kernel).** E_k(ξ) = (2πν)^{−1}e^{bξ₁}K₀(μ_k|ξ|), with μ_k² = b² + ikΩ/ν and Re μ_k =: m_k > b. It solves L_kE = δ.
- K_n(z) = ∫₀^∞e^{−z cosh t}cosh(nt)dt gives |K_n(z)| ≤ K_n(Re z) and |K₁ − K₀|(z) ≤ (K₁ − K₀)(Re z).
- Since ξ₁ ≤ d = |ξ|:
    |E_k(ξ)| ≤ (2πν)^{−1}√(π/2m_kd)·e^{−κ_kd − b(d − ξ₁)},  κ_k := m_k − b   (rate κ_k on the axis, and b(1 − cos φ) extra off the axis).
- ∫_{ℝ²}|E_k| ≤ ν^{−1}∫₀^∞dK₀(m_kd)I₀(bd)dd = ν^{−1}/(m_k² − b²) = **1/(κ_k(1 + νκ_k))**. Checked against quadrature to 6 digits (column
  chk in kern232).
- |∇E_k| ≤ (2πν)^{−1}e^{bξ₁}[|be₁ − μ_kξ̂|K₁(m_kd) + b(K₁ − K₀)(m_kd)], with
  |be₁ − μξ̂|² = (m − b)² + 2bm(1 − cos φ) + (Im μ)².
- Green representation in D (outward normal n of D):
    ω(x) = ∫_D E_k(x − z)f(z)dz − ∮[n₁E_kω − νE_k∂_nω + νω∂_nE_k]ds,
  so ‖ω‖_{L¹(D)} ≤ ‖E_k‖₁(∮|ω| + ν∮|∂_rω|) + ν‖∇E_k‖₁∮|ω| + ‖E_k‖₁‖f‖₁.

**Lemma V (velocity with exterior vorticity).** Let U_k = H_k + K∗(ω_k1_D). Then H_k is harmonic in D and → 0. Lemma H gives
  sup_D|U_k| ≤ max_{r=R}|U_k| + 2 sup|K∗(ω1_D)|,
and the rearrangement bound gives |K∗ω| ≤ (2π)^{−1}·2√(π‖ω‖₁‖ω‖_∞) = √(‖ω‖₁‖ω‖_∞/π).

**Lemma G (velocity gradient from velocity, vorticity and Hölder; used in §2 and in route Q).** Let u = ∇^⊥ψ with Δψ = ω (either sign
convention) on B_ρ(x). Then ∇²ψ(x) = ½ω(x)I + T with T symmetric and traceless, and
  |T|_op ≤ [ω]_{α,B_ρ}ρ^α/α + (2/ρ)(sup_{B_ρ}|u| + ρ sup_{B_ρ}|ω|).
Proof:
- Split ψ = N + h with N = Γ∗(ω1_{B_ρ}).
- ∇²N(x) = ½ω(x)I + p.v.∫_{B_ρ}∇²Γ(x − z)(ω(z) − ω(x))dz. The p.v. of ∇²Γ over a centred disc is 0, and |∇²Γ(z)|_op = 1/(2π|z|²).
- |∇N| ≤ ρ sup|ω| on B_ρ (the centred disc maximises ∫|y − z|^{−1}).
- The interior estimate for the harmonic ∇h is |∇(∂_eh)(x)| ≤ (2/ρ)sup_{B_ρ}|∂_eh|.
Hence |∇u|_F ≤ |ω|/√2 + √2|T|_op, and |∇u|_op ≤ ½|ω| + |T|_op. ∎

### 1.3 Kernel constants (kern232.py; κ_k and ‖E‖₁ closed form; ‖∇E‖₁ quadrature of an explicit majorant, IND)
| k | κ_k (Ω = 0.43654) | 1/κ_k | ‖E_k‖₁ | ‖∇E_k‖₁ | κ_k (Ω = 0.4566) | ‖E_k‖₁ | ‖∇E_k‖₁ | q_k = ‖∇E_k‖₁·0.1551 |
|---|---|---|---|---|---|---|---|---|
| 1 | 5.858e-3 | 170.7 | 170.66 | 122.9 | 6.409e-3 | 156.01 | 117.7 | 19.1 |
| 2 | 2.337e-2 | 42.8 | 42.76 | 63.8 | 2.556e-2 | 39.10 | 61.2 | 9.9 |
| 3 | 5.235e-2 | 19.1 | 19.07 | 43.9 | 5.723e-2 | 17.44 | 42.2 | 6.8 |
| 5 | 0.1434 | 6.97 | 6.94 | 27.9 | 0.1566 | 6.36 | 26.8 | 4.3 |
| 8 | 0.3555 | 2.81 | 2.78 | 18.7 | 0.3871 | 2.55 | 18.0 | 2.9 |
| 16 | 1.2469 | 0.80 | 0.772 | 10.8 | 1.3451 | 0.714 | 10.5 | 1.68 |
| 32 | 3.6155 | 0.28 | 0.249 | 6.63 | 3.8424 | 0.233 | 6.44 | 1.03 |
κ_k ≈ νk²Ω² at small k (5.86e-3k²), which reproduces 213/223's 170.7.

**Negative finding (1f).** For the TRUE exterior street, write the deficit convection in divergence form (Ū − e₁)·∇ω = ∇·((Ū − e₁)ω). A
Duhamel fixed point about uniform Oseen then needs q_k = ‖∇E_k‖₁·sup|Ū − e₁| < 1. That requires sup|u_D| ≥ 0.1551 (223), and even the
modulus majorant gives q_k > 1 for all k ≤ 32. Since ‖∇E‖₁ ~ 58/k (A_ROUND4 l.2480) at best, no majorant can pass at k ≤ 9. This is 224's
"deficit shift O(1)" and 213's phase error, now as an operator-norm statement. **A certificate for the true k ≠ 0 exterior must invert the
deficit-coupled operator** (224's Riccati march as the approximate inverse, with the rigorous defect ‖I − A_kL_k^{def}‖). This remains
**OPEN**. It is part of the residual/containment problem, not of the centre constants.

### 1.4 What trace232 computes (per k ≥ 1; the totals double for ±k since U_{−k} = conj U_k)
| quantity | formula | rigour |
|---|---|---|
| S1_k, S2_k from ψ_km(R) | §1.2 Lemma H | exact arb values + Wiener: **164 label** |
| route P: sup_{r≥R}\|U_k\| ≤ √2S1_k, sup\|∇U_k\|_F ≤ 2S2_k | Lemma H | as above |
| M_k = Σ_m\|ω_km(R)\|, Gt_k = Σ_m(\|ω_r\|² + m²\|ω\|²/R²)^{1/2} | Lemma M ⇒ exterior sup\|ω_k\|, sup\|∇ω_k\| | 164 label |
| Ut_k = Σ(\|ψ_r\|² + m²\|ψ\|²/R²)^{1/2} | trace velocity | 164 label |
| T0 = 2πR(Σ\|ω_km\|²)^{1/2} ≥ ∮\|ω_k\| (C–S); T0g = grid quadrature | Lemma O L¹ | C–S rigorous; grid IND |
| route Q: Usup = Ut + 2√(M·mL1/π), mL1 = ‖E‖₁(T0 + νT1) + ν‖∇E‖₁T0; grad by Lemma G (ρ), collar r ∈ [R − ρ, R] sampled | Lemmas O, V, G | collar IND |

Stand-in pol_k16 (R = 100, Ω = 0.4414; IND trend only, not the certified orbit):
| k | √2S1 (P) | 2S2 (P) | Ut | M | Gt | T0 / T0g | route-Q sup\|U_k\| |
|---|---|---|---|---|---|---|---|
| 1 | 4.41e-2 | 1.41e-2 | 4.49e-2 | 3.38e-2 | 2.13e-2 | 2.19 / (grid, 3× smaller) | 4.09 (C–S) |
| 2 | 2.94e-4 | 1.30e-4 | 2.94e-4 | 4.58e-4 | 6.45e-4 | 3.35e-2 | 3.0e-2 |
| 3 | 1.20e-4 | 5.65e-5 | 1.21e-4 | 2.22e-4 | 3.02e-4 | 1.68e-2 | 1.0e-2 |
| 4 | 1.10e-5 | 4.15e-6 | 1.10e-5 | 1.99e-5 | 3.55e-5 | 1.34e-3 | 6.5e-4 |
| ≥ 5 | ≤ 4.4e-7 | ≤ 1.2e-7 | | | | | |
Totals over k ≠ 0 (both signs):
- route P: **Λ₀^{ext} ≤ 0.0890, Λ₁^{ext} ≤ 0.0901, Λ₀′^{ext} ≤ 0.0287, Λ₁′^{ext} ≤ 0.0292**.
- route Q: 8.26 / 8.36 / 23.7 / 24.0.
Reading:
- Route P puts every exterior k ≠ 0 sup at or below its r = R trace. Those traces are already part of the usup209 [100, R] cells:
  usup209's last cell at R = 100 gives Λ₁ 0.142, Λ₁′ 0.104, larger because the interior gradient includes ω.
- So **with the production closure the exterior k ≠ 0 constants never exceed the orbit's [100, 200] maxima**, and 223's model worry
  (Λ₁^{ext} ≈ Λ₁(200)) is replaced by a theorem.
- Route Q is rigorous but useless. A modulus Biot–Savart bound cannot see the e^{−ikΩx} cancellation, which the true
  sup\|U₁\| ≈ 0.045 relies on (vorticity L¹ over the strip ≈ 170 × trace). Do not adopt the 224 row-A patch without a phase-aware velocity
  bound, for example an x-integration by parts using L_kω = 0: ω = ∇·[(ν∇ω − e₁ω)/(ikΩ)]. This is not done here.

### 1.5 POD commands (R = 200 orbit)
```
cd /root/cyl/prod/final_proof/scripts/a232
export GAL_R=200 OMP_NUM_THREADS=1        # 223 §3(a): gal_R200_patch_v2 must be the gal_core on sys.path (223 Ref.: GAL_R must be exported)
python3 -c "import sys; sys.path[:0]=['..','../gal']; import gal_core as g; print(g.__file__, g.RDOM)"   # expect RDOM = 200
python3 trace232.py <R200.npz> 1.0        # -> trace232_<orbit>.json: per-k S1,S2,M,Gt,Ut,T0,T1,kappa, totals L0P,L1P,L0pP,L1pP (x2 for +-k)
cd ..; GAL_R=200 OMP_NUM_THREADS=1 ORBIT=<R200.npz> python3 usup209.py 100 200   # (was 199 200 — referee 232: §3 needs all of [100,200]); interior collar/trace cell (164 label) for §3 max()
```
Trace norms needed (per k = 1…K, from the json):
- route P: S1_k, S2_k (only ψ_km(R));
- Lemma M rows: M_k, Gt_k;
- sup_τ-total: Σ over both signs.
Runtime < 1 min on one core. The Ω used is the orbit's own x[−1].
Precondition, as 223 §3(b): the k ≠ 0 closure in the certified run must be the production row A (no source). If the 224 patch is used,
route P is invalid and route Q is the only rigorous option, which is not usable.

## 2. Gradient row for w_A (k = 0 remainder on r ≥ R₀)
Group-A's sup rows (205 §4.1, ASM §12), for w := w_A = Ū − (e₁ − u_D) and ω := curl w:
- a := sup W|w| (the a₀^W row);
- e := sup W|ω|;
- e_α := [ω]_{C^α_W} = sup_{|z−z′|≤1} min(W(z), W(z′))|ω(z) − ω(z′)|/|z − z′|^α.
Here W² = (1 + r)(1 + r − x₁) is uncapped.
Weight choice: **W¹**, the same as e and a₀^W. W² is not available: the Ŵ²|∇ω₀| row was dropped (A_ROUND4 l.2358) and ω₀ has only W¹.
Weight ratio on a ball: for r(x) ≥ R₀ and |y − x| ≤ ρ,
  W(x)/W(y) ≤ c_ρ := [(1 + ρ/(1 + R₀ − ρ))(1 + 2ρ)]^{1/2}, using |∇r| = 1 and |∇(r − x₁)| ≤ 2.
**Lemma G ⇒ (ρ ≤ ½ so that ball pairs are within the C^α_W scale 1):**
  W(x)|∇w(x)|_F ≤ e/√2 + √2c_ρ[(ρ^α/α)e_α + (2/ρ)a + 2e].
| ρ, α | c_ρ | coefficient a | coefficient e | coefficient e_α | op-norm version (a, e, e_α) |
|---|---|---|---|---|---|
| ½, ½ | 1.4160 | 8.01 | 4.71 | 2.83 | 5.66, 3.33, 2.00 |
| 1, ½ (needs C^α_W at scale 2) | 1.7364 | 4.91 | 5.62 | 4.91 | 3.47, 3.97, 3.47 |
On r ≥ 200, W ≥ √201 = 14.18, so **sup_{r≥200}|∇w_A|_F ≤ 0.565a + 0.332e + 0.200e_α** (ρ = ½). If a, e, e_α ≤ ρ_A: ≤ **1.10ρ_A**.
In the wake (W ≈ √r) this decays like r^{−1/2}.
Status:
- The lemma is **CLOSED**, with explicit constants and no Theorem-A internals.
- The inputs are **REDUCED**:
  - a on r ≥ R₀ − ½ is the a₀^W row. In v51 it is truncated to r ≤ R₀ (ASM l.478), and its exterior adoption plus C_u^W is OPEN (205 §4);
  - e_α must be delivered by Theorem A in the exterior (ASM §12 lists e = |ω₀|_{C^α_W}; A_ROUND4 l.2368's X₀ lists only sup rows).
- Theorem-A route to e_α (not done): the form norm Q from Γ₁ gives η-Hölder-½ of h = e^{η²/8}φ, since |h(η) − h(η′)| ≤ ‖h′‖|η − η′|^{1/2}
  and ‖h′‖² ≤ Q + ‖h‖²/4. The x-direction needs sup_τ‖∂_τk‖ (third level) or the D_p row, which is OPEN (205 Ref. 3.1).
- Γ₁ itself is DISPUTED (195 §3).
- So the Γ₁ route is **OPEN** and the direct row route is **REDUCED**.

## 3. What 223/231 get on r ≥ 200 (U = Ū + U′, Ū = e₁ − u_D + w_A)
| constant | bound | CLOSED part | remaining |
|---|---|---|---|
| U∞ | 1.002170 (1.002317 at D = 1.4557) + a/14.18 + Λ₀^{ext} | Oseenlet (223); Lemma H | a (row); Λ₀^{ext} ≤ Σ_{±k}√2S1_k: **POD** (stand-in 0.089) |
| g_f, g_sym | 0.02704 (0.02887) + 0.565a + 0.332e + 0.200e_α + Λ₀′^{ext} | Oseenlet; Lemma G; Lemma H | rows a, e, e_α; Λ₀′^{ext} ≤ Σ2S2_k: **POD** (stand-in 0.029) |
| Λ₁, Λ₁′ | ≤ Σ\|k\|√2S1_k, Σ\|k\|2S2_k | Lemma H | **POD** (stand-in 0.090 / 0.029) |
| G_ω (k ≠ 0 part) | ≤ Σ_{±k}Gt_k (Lemma M) | Lemma M | **POD** |
| max with [100, 200] | every exterior k ≠ 0 entry ≤ its r = 200 trace ≤ the usup209 [199, 200] cell | — | usup209 [100, 200]: **POD** (223 §3 rows 1–3) |
Net:
- The exterior k ≠ 0 constants of the centre are **no longer OPEN**. They are **REDUCED to POD numbers** (trace232 plus usup209), under the
  production closure.
- k = 0 is **REDUCED** to the w_A rows (a, e, e_α on r ≥ R₀ − ½, with ρ_A). Their size is harmless if ρ_A ≲ 1e-2.
- **Still OPEN, and unchanged by this doc:** the true-solution k ≠ 0 exterior (the deficit-coupled inverse, §1.3 negative finding;
  224/221 BINDING). This enters through the residual and the ball containment (Δ_R, C_res), not through these constants.

## Referee 229/232 (hostile; 2026-09-30)
| item | verdict |
|---|---|
| Lemma H | **CORRECT for the centre as defined**: with row A (Rψ_r + |m|ψ = 0, m = 0 ⇒ ψ_r = 0, no log term) U_k = ∇^⊥ψ_k is harmonic in r > R, curl U_k = 0; the Oseen-extended ω_k is NOT the curl of this U_k. So H does not bound any vorticity-induced velocity — by construction there is none. Hessian identity |∇²ψ|_F² = 2(ψ_rr² + (ψ_θ/r)_r²) and the S1/S2 formulas re-derived ✓. Consequence to keep visible: the (U, ω) pair of the centre is inconsistent outside R; "no longer OPEN" is relative to that definition and the mismatch sits in Δ_R/C_res (BINDING). Label OK as REDUCED (POD), not CLOSED for the true flow. |
| Lemma M | **CONFIRMED** (Kato: Re(ω̄·ikΩω) = 0; |∇ω|² gives ∂ₓg − νΔg = −2ν|∇∇ω|² ≤ 0). Needs C¹ up to r = R and decay; fine for exact-DtN extension. |
| Lemma O | **CONFIRMED**: conjugation e^{bx} with b = 1/(2ν) kills the drift; ∫tK₀(mt)I₀(bt)dt = 1/(m²−b²) ⇒ 1/(κ(1+νκ)); κ₁ ≈ k²Ω²/(8b³ν²) = 5.86e-3 ✓; kern232 rerun reproduces the table (k = 16: 1.2469, 0.772, 10.846). |
| Negative finding 1f | Arithmetic: q_k column uses the **Ω = 0.43654** ‖∇E‖₁ (122.9·0.1551 = 19.06), but sits beside the Ω = 0.4566 column (→ 18.3). Relabel. Scope: it shows the *modulus/divergence-form Duhamel with global sup|u_D|* fails — a failed sufficient condition, not an impossibility. Wording "requires sup|u_D| ≥ 0.1551" is garbled (means = 0.1551). |
| Lemma G / w_A row | **CONFIRMED**: p.v. Hessian, ρ^α/α Hölder term, harmonic gradient 2/ρ, |∇N| ≤ ρ sup|ω|, F-norm split ω²/2 + 2|T|²_op; c_ρ = 1.4160; coefficients 8.01/4.71/2.83 and 0.565/0.332/0.200 recomputed ✓. Inputs REDUCED/OPEN as stated. |
| trace232 rigour | S1, S2, M, Gt are **float numpy sums** of arb-evaluated mids (l.73–76), not arb; "164 label"/1e-34 claim overstated — call it float (IND-grade rounding, ~1e-16 rel). |
| Pod commands | Paths exist (usup209.py, gal/gal_core.py). §3 needs usup209 on [100,200] but §1.5 runs only [199,200]; trace232 does not assert RDOM = orbit R (only a manual print) — add an assert. |
Net: Lemmas H, M, O, G sound; 232 statuses acceptable after the three relabels above.
