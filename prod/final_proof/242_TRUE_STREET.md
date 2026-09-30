# 242 — True-solution k ≠ 0 street on r ≥ 200 with the deficit inside the operator

Inputs: 232 (Lemmas H, M, O, G; negative finding 1f; Referee), 224 (one-way Riccati, similarity march, §0 row A), 221 (M(x) = u_k·∇Ω̄
operator, energy §1.3), 213 (flux mode, H = L²(e^{η²/4})), 223 (Oseenlet sups).
Parameters: ν = 2/65, R = 200. Both parameter sets are given: (v29) Ω = 0.4365432, D = 1.3635; (R = 200 orbit) Ω = 0.45660, D = 1.4557.
ε(x) = D/(2√(πνx)), with ε(200) = 0.155052 / 0.165536.
New scripts (`scripts/a242/`, float/numpy, **IND**, each < 2 min on one thread):
- `erate.py Ω D n k-list` gives the H_β energy rate of the one-way generator. Set `BETA` in the environment (default ¼).
- `jac.py` gives the Jacobian structure factor of §5.
- `trace242.py ORBIT D [ETA]` gives the ring traces A_k, the rates γ_k and the §4 sups. It reuses trace232's arb element evaluation.

## 0. Verdict
| item | status | key numbers |
|---|---|---|
| 1 Formulation: one-way similarity equation per harmonic, with the true mean in the operator and exact phase conjugation | **DEFINED** (§1) | c_k = 1 − εG − 2νλ_k |
| 2 Deficit multiplier is dissipative for every k (closed form) | **CLOSED** (algebra, §1) | Re(λc̄) = −κ(1−εG) − 2ν\|λ\|² < 0 |
| 3 Lemma E: energy decay with the deficit in the operator, rate γ_k = κ_k − sup_x μ_k | Lemma **CLOSED** given the generator. μ_k is **IND** (FD, frozen-x local-α Biot–Savart, Oseenlet profile) | orbit set, β = ¼: γ₁ = **4.77e-3** (μ₁ = 1.64e-3, 26% of κ₁); γ₂ = 2.85e-2; γ₃ = 6.15e-2; γ_k > κ_k for 4 ≤ k ≤ 32. v29 set: γ₁ = 3.83e-3 |
| 4 232's obstruction q_k > 1 (k ≤ 32) | **RESOLVED as an artifact**: the Duhamel modulus bound charges the skew deficit phase at full size, while the energy method does not charge it at all | — |
| 5 Perturbative route for k ≥ 33 | **Premise false at the orbit parameters.** It is not needed, because Lemma E covers every k | q₃₃ = 1.044 (Ω 0.4566, D 1.4557); q_k < 1 only from k ≥ 36; q ≤ ½ only from k ≈ 100 |
| 6 H_β → sup conversion (Lemma S) and Kato–barrier sup\|ω_k\| (Lemma M′) | S is **IND** (frozen-x); M′ is **CLOSED** as a lemma | sup\|U_k\| ≤ C_β x^{−½}A_k(x), C_{1/8} = 1.583 |
| 7 Sum over k / truncation K / NK ball | **REDUCED** | Λ₁ ≤ 2Σk·C_βR^{−½}A_k(R); the k > K part is in the ball |
| 8 Nonlinear coupling between harmonics | **REDUCED / marginal**. A linearised bound about the mean alone is **not** sufficient a priori. The graded quadratic majorant closes iff Θ < 1 | Θ ≈ 10 (modulus) vs ≈ 0.23 (Jacobian factor 0.15, stand-in b₁ ≈ 0.3): the k = 1 ↔ 2 near-resonance decides |
| 9 Numbers for the R = 200 orbit | **POD** (§7) | stand-in R = 100: **γ₁ < 0** (μ₁ = 9.1e-3 > κ₁). The route needs R ≳ 200 |
| Overall: true k ≠ 0 exterior street | **REDUCED** (was OPEN in 232 §1.3). It is a proof architecture with explicit constants. Rigorous upgrades are listed in §8 | — |

## 1. The exterior problem per harmonic (deficit in the operator)
Setup:
- True mean flow Ū = (1 − εG + w_x, V + w_y) with G = e^{−η²/4}, η = y/√(νx), V = ½ε√(ν/x)ηG, and w = w_A.
- The k-harmonic of the vorticity equation (time e^{ikτ}, ω_{−k} = ω̄_k):

  ikΩω_k + Ū·∇ω_k + u_k·∇Ω̄ − νΔω_k = −N_k,  N_k = Σ_{j≠0,k} u_j·∇ω_{k−j}  (§5).

- λ_k = (1 − √(1 + 4iνkΩ))/(2ν) is the exact uniform-Oseen flux root, and κ_k := −Re λ_k (the 232 table).

Conjugation. Write ω_k = e^{λ_kx}φ/(x√ν) with φ = φ(x, η). Then ikΩ − νλ² = −λ, and in exact arithmetic

  c·φ_x = λεG·φ + (1/x)[φ_ηη + c(η/2)φ_η + cφ] − (V/√(νx))φ_η − x√ν e^{−λx}(u_k·∇Ω̄ + N_k) + ν·(φ_xx terms),

where c := 1 − εG − 2νλ.
- Dropped: νφ̃_xx. Its relative size is ≲ νη²/(4x) ≤ 5.5e-3 for |η| ≤ 12, and it contains the upstream branch (224: gap 27.9).
- **erate.py** implements φ_x = Aφ with A = λεG/c + (1/x)[c⁻¹φ_ηη + (η/2)φ_η + φ] − (V/(c√(νx)))φ_η − c⁻¹M_k.
  - M_k is 221's frozen-x local-α Biot–Savart operator (α = |Im λ_k|).
  - The division of the (η/2)φ_η and φ terms by c is taken to be 1. That is the leading-order similarity form; the O(ε, ν|λ|) corrections of
    these two terms are inside the IND label.

**Deficit multiplier (item 2).** Since λc̄ = λ(1 − εG) − 2ν|λ|²,

  Re(λεG/c) = εG·[Re λ(1 − εG) − 2ν|λ|²]/|c|² = −εG[κ(1 − εG) + 2ν|λ|²]/|c|² < 0.

The O(1) deficit phase shift (213 "phase error", 224 "deficit shift of S", 232 q_k) sits entirely in the imaginary part, which is energy-neutral.
Its real part damps. For k = 1 on the axis the damping is 0.0117·ε ≈ 1.9e-3, comparable to κ₁. This is why no perturbation about uniform
Oseen can work (232 1f) and why an energy method needs no smallness from the deficit.

## 2. Lemma E (energy) and the rates
H_β = L²(e^{βη²}dη) with 0 < β ≤ ¼. Parity class: odd k acts on even φ; even k acts on odd φ (207 §2). μ_k(x) := max eig of the Hermitian part
of A in H_β on that class. Then

  d/dx‖φ‖ ≤ (μ_k(x) + S_k(x))‖φ‖,  S_k := ‖source‖/‖φ‖,  and so with A_k(x) := x√ν‖ω_k(x, √(νx)·)‖_{H_β} (= e^{−κ_kx}‖φ(x)‖):
  **A_k(x) ≤ A_k(R)·exp(−∫_R^x(κ_k − μ_k)) ≤ A_k(R)e^{−γ_k(x−R)},  γ_k := κ_k − sup_{x≥R}μ_k**  (source-free; the flux growth (x/R)^{½} is inside μ).

Proof: take Re⟨φ_x, φ⟩ and apply Grönwall. ∎ It is a lemma about the generator. Its hypotheses are the one-way reduction (§1) and the
frozen-x M_k.

μ_k is computed with erate.py (FD on |η| ≤ 14, n = 401; n = 601 changes μ₁(200) by 3e-7). The base check ε = 0 gives x·μ = 0.500 on the
even class (the OU flux mode) ✓. Orbit parameter set:
| k | κ_k | μ_k(200), β = ¼ | μ_k(400) | μ_k(1000) | γ_k (β = ¼) | γ_k (β = ⅛) | γ_k (β = 1/16) |
|---|---|---|---|---|---|---|---|
| 1 | 6.409e-3 | **1.640e-3** | −1.03e-4 | −3.12e-4 | **4.77e-3** (1/γ = 210) | 4.75e-3 | 4.24e-3 |
| 2 | 2.556e-2 | −2.92e-3 | −1.76e-3 | −8.7e-4 | ≥ 2.556e-2 | ≥ 2.556e-2 | 2.52e-2 |
| 3 | 5.723e-2 | −4.31e-3 | −2.46e-3 | −1.14e-3 | ≥ κ₃ | ≥ κ₃ | ≥ κ₃ |
| 4, 8, 16, 32 | 0.101, 0.387, 1.345, 3.842 | −5.3e-3, −7.5e-3, −9.4e-3, −1.1e-2 | | | ≥ κ_k | | |
μ decomposition for k = 1 at x = 200 (β = ¼):
- base 2.50e-3 (flux ½/x);
- + deficit convection, V and variable c ⇒ 9.7e-6 (the deficit removes the flux growth);
- + u_k·∇Ω̄ ⇒ 1.64e-3.
The x-monotonicity of μ_k is observed on the samples {200, 250, 300, 400, 600, 1000, 2000}. It is not proved.
The v29 set gives μ₁(200) = 2.02e-3 and γ₁ = 3.83e-3.
Robustness:
- The only adverse term is M_k, the part of the Oseenlet profile times ε/√(νx). γ₁ stays > 0 unless M_k's Hermitian part is ×2.9 larger.
  Hence a profile error δ (224 §4) of up to ~100 % is tolerated at the level of the rate. This contrasts with C_res, where δ entered linearly.
- At R = 100 (stand-in), μ₁ = 9.1e-3 > κ₁ = 6.0e-3. **The energy route fails at R = 100 and works at R = 200.** It is an R-condition, not
  an accident.

## 3. From H_β to sups
**Lemma S (velocity; frozen-x, IND).** In the local-α closure for a mode e^{λx}f(y), ψ̂ = −G_α∗f, so |u|, |v| ≤ ½∫|f|dy. By Cauchy–Schwarz,
∫|ω_k|dy ≤ x^{−½}(π/β)^{¼}‖φ‖_{H_β}, and therefore

  **sup_y|U_k(x, ·)| ≤ C_β x^{−½}A_k(x),  C_β = (π/β)^{¼}/√2** (C_{1/4} = 1.331, C_{1/8} = 1.583, C_{1/16} = 1.883).

x^{−½}A_k(x) is non-increasing, so the sup over x ≥ R is attained at R. This is the true-flow analogue of Lemma H.
**Lemma S′ (gradient; same closure).** |∇U_k|_F ≤ |λ_k|∫|ω_k| + sup|ω_k| (u_x = λψ̂_y, u_y = λ²ψ̂ + f, v_x = −λ²ψ̂, v_y = −λψ̂_y), so

  sup|∇U_k|_F ≤ 2C_β|λ_k|x^{−½}A_k + sup|ω_k|  (plus O(1/(|λ|x)) envelope terms, ≤ 1.2 % at k = 1, x = 200).

**Lemma M′ (vorticity sup with the TRUE drift; CLOSED as a lemma).** Let ω solve ikΩω + Ū·∇ω − νΔω = s in D = {r > R} with div Ū = 0,
inf Ū_x ≥ 1 − ε₀ − sup|w_A| =: u_* > 0, and ω → 0. Then

  sup_D|ω| ≤ max_{r=R}|ω| + u_*⁻¹∫_{−∞}^{∞}σ(x)dx,  σ(x) := sup_y|s(x, y)|.

Proof:
- Kato's inequality: (Ū·∇ − νΔ)|ω| ≤ |s| (the ikΩ term drops).
- Barrier B(x) = u_*⁻¹∫_{−∞}^xσ. Then Ū·∇B = Ū_xσ/u_* ≥ σ, and −νB″ = −νσ′/u_* ≥ 0 wherever σ is non-increasing. A monotone majorant of
  σ has to be used; it is taken monotone, so this holds.
- The comparison principle for |ω| − B, which is ≤ max_{r=R}|ω| on ∂D and → ≤ 0 at infinity. ∎
Applied with s = −u_k·∇Ω̄ − N_k:
- σ ≤ sup|U_k|·sup|∇Ω̄| + σ_N, where sup|∇Ω̄|(x) ≤ ε(x)/(2νx) + (w_A row) = 1.345e-2 at x = 200 (Oseenlet; |G″| ≤ ½);
- ∫σ ≤ C_βR^{−½}A_k(R)·1.345e-2/γ_k + ∫σ_N;
- for k = 1, sup|ω₁| ≤ W₁ + 0.27·C_βR^{−½}A₁(R) (+ NL).
Upstream (x < R) Ω̄ is e^{−b(r−x)}-small. That part is included by the barrier's ∫_{−∞}.
**Domain caveat (REDUCED).** Lemmas E and S live on the similarity strip, which starts at the ring and covers |η| ≤ η_max. Two pieces are not
covered:
- the lens between the arc r = R and a line x = const;
- the side/upstream exterior.
The vorticity there is covered by M′. The velocity there is not: Lemma S uses a frozen, strip-local BS. The route to close it is ψ = (harmonic
part from the r = R trace, Lemma H) + Γ∗(ω1_D), with the second term phase-aware. That phase-aware bound is the same one missing in 232 §1.4
(route Q), and **it is the one analytic gap common to 232 and 242**.

## 4. Sum over k, truncation, ball
Totals over both signs:
  Λ₀^{true} ≤ 2Σ_kC_βR^{−½}A_k,  **Λ₁^{true} ≤ 2Σ_k k·C_βR^{−½}A_k**,
  Λ₀′^{true} ≤ 2Σ_k[2C_β|λ_k|R^{−½}A_k + sup|ω_k|],  **Λ₁′^{true} ≤ 2Σ_k k·[same]**.
Traces:
- A_k(R) := R√ν‖ω_k|_{arc}‖_{H_β}, with arc η = R sin θ/√(νR), |η| ≤ ETA.
- For the true solution, A_k^{true} ≤ A_k^{x̄} + r_NK‖γ_k‖_{X→H_β}, where the trace-operator norm ‖γ_k‖ is not computed (REDUCED).
Harmonics |k| > K (the orbit has none):
- Their exterior bound follows from Lemma E with the ball trace alone. Since γ_k ≥ κ_k grows like k², the sum Σk·(ball trace) converges if
  the ball norm controls the k-trace with weight ≥ k^{1+}. Not checked (REDUCED).
- |η| > ETA: in H_β the tail must be bounded from the data. The ring trace of the stand-in is not Gaussian-small at R = 100: A₁ = 1.63 (ETA = 6)
  vs 33 (ETA = 11) at β = ⅛, and 1.25 vs 2.07 at β = 1/16. **Use β ≤ ⅛ and certify the tail with M′**, i.e. |ω_k| ≤ W_k bounds
  ∫_{|η|>ETA}|φ|²e^{βη²}. This bound is finite only if the true |ω_k| has Gaussian decay at rate > β, which is the similarity law. It is
  **not proved** for the true flow (REDUCED; Theorem-A analogue for k ≠ 0).
Looseness (stand-in, R = 100, β = ⅛, ETA = 6, IND): Lemma S gives sup|U₁| ≤ 0.26 against the true 0.045, so it is ×5.7 loose. This comes from
Cauchy–Schwarz on ∫|f| and the non-wake part of the ring trace. k = 2, 3, 4 give 8.0e-3, 4.4e-3, 3.7e-4. At R = 200 the loss factor is
expected to be similar (POD).

## 5. Nonlinear coupling (decision)
Two questions:
- Does linearising about the certified mean Ū suffice?
- What is the remainder?
The street is quadratic in the harmonics, and the mean already carries the Reynolds stress (k = 0, Theorem A / w_A). The k ≠ 0 remainder is
N_k = Σ_j u_j·∇ω_{k−j}.

**Resonance.** The phases add: λ_j + λ_{k−j} vs λ_k. The symbol of the k-operator at the forced phase is ikΩ + (λ_j+λ_{k−j}) − ν(λ_j+λ_{k−j})²
≈ 2νΩ²j(k−j) (k = 2: **0.0128**). So harmonics with 0 < j < k are forced **near-resonantly**. The forced k = 2 decays at 2γ₁, slower than its
own γ₂, and the Duhamel factor is 1/(γ₂ − 2γ₁) = 1/0.0190 = 53. The far street is k = 1 plus slaved harmonics. A per-k linear bound with its
own trace is therefore **not** a bound on the true k ≥ 2: the forced part must be added.

**Graded majorant (Lemma N; the lemma is CLOSED, the constants IND).** Let A_k′ ≤ −γ_kA_k + Σ_jC_{j,k−j}A_jA_{k−j}. Here
C_{j,l} ≤ c_J·C_βR^{−½}(|λ_l| + ‖∂_η‖_{eff}/√(νR)) is the ∂ₓ part plus the ∂_y part, with ‖∂_η‖_{eff} ≈ 0.71 for Gaussian-like profiles (IND).
c_J ≤ 1 is the Jacobian structure factor. Take the ansatz A_k ≤ b_ke^{−|k|γ₁′(x−R)}:
- k = 2: b₂ ≥ C_{1,1}b₁²/(γ₂ − 2γ₁);
- k = 1: γ₁′ = γ₁(1 − Θ), with **Θ := (C_{2,−1} + C_{−1,2})·C_{1,1}b₁²/((γ₂ − 2γ₁)γ₁)**;
- k ≥ 3: the gaps γ_k − kγ₁ ~ κ₁k(k−1) grow, so the Catalan-type recursion converges once Θ < 1.
The linearised bound about the mean plus this quadratic remainder closes **iff Θ < 1**. The remainder is the forced b_k.
Numbers (orbit parameters, x = 200, C_{1/4}):
- C_{1,1} ≈ 0.068c_J and C_{2,−1} + C_{−1,2} ≈ 0.15c_J.
- b₁ = A₁(R) is POD. The stand-in scaling guess is ≈ 0.3.
  - **Modulus (c_J = 1): Θ ≈ 10 — fails.**
  - **Jacobian structure: jac.py gives |J(ψ₁, ω₁)| / (sup|u₁|·|∇ω₁|) = 0.107 (Gaussian flux mode), 0.13–0.21 (other profiles) ⇒ c_J ≈ 0.15,
    Θ ≈ 0.23 — closes, with γ₁′ ≈ 3.7e-3.**
- Consistency: the stand-in ratio sup|U₂|/sup|U₁| ≈ 7e-3 (232 §1.4) agrees with the small-Θ regime, not with the modulus one.
**Decision:**
- The linearised bound about the certified mean does **not** suffice on its own, because of the near-resonant k = 2 slaving.
- It suffices **together with Lemma N** if Θ < 1 is certified with the true J-structure.
- This needs c_J from the orbit's actual k = 1 profile (POD, jac-type functional on the trace) and a rigorous bound on the transport of J
  downstream. The latter is not done. For c_J along x, assume profile-shape stability (IND).
- **Fallback if Θ ≥ 1:** march k = 1, 2 (and 3) jointly as a coupled nonlinear similarity system with a computer-assisted enclosure. The
  224-type march extended to the quadratic terms: 3 × 161 unknowns, POD. Lemma N is then applied only to k ≥ 4.

## 6. Constants summary (orbit parameter set; β = ⅛ recommended)
| constant | value | status |
|---|---|---|
| κ_k | exact root: 6.409e-3, 2.556e-2, 5.723e-2, 0.1011 (k = 1–4); 3.842 (k = 32) | CLOSED |
| μ_k^{max} (x ≥ 200) | k = 1: 1.64e-3 (β ¼), 1.66e-3 (β ⅛), 2.17e-3 (β 1/16); k ≥ 2: < 0 for β ≥ ⅛ | IND |
| γ_k | γ₁ = 4.75e-3 (β ⅛); γ_k ≥ κ_k for k ≥ 2 | IND |
| C_β | 1.583 (β ⅛) | CLOSED (arith), closure IND |
| sup ∇Ω̄ (r ≥ 200) | 1.345e-2 (Oseenlet) + w_A row | Oseenlet CLOSED |
| M′ factor for k = 1 | 1.345e-2/(u_*γ₁) = 3.4 (u_* = 0.834) | — |
| Θ (nonlinear) | 0.23 (c_J 0.15, b₁ 0.3) / 10 (c_J 1) | IND / POD |
| q_k (perturbative, not used) | q₃₃ = 1.044, q₃₆ = 0.985, q₁₂₈ = 0.451 | 232 quadrature IND |

## 7. POD inputs and commands
```
cd /root/cyl/prod/final_proof/scripts/a242
export GAL_R=200 OMP_NUM_THREADS=1 BETA=0.125
python3 -c "import sys; sys.path[:0]=['..','../gal']; import gal_core as g; assert g.RDOM==200, g.RDOM"
python3 trace242.py <R200.npz> 1.4557 6      # -> trace242_<orbit>.json: A_k, W_k, mu_k, gamma_k, sup|U_k|, sup|w_k|, sup|gradU_k|, totals
python3 trace242.py <R200.npz> 1.4557 8      # ETA sensitivity (tail of §4)
BETA=0.125 python3 erate.py 0.45660 1.4557 601 1,2,3   # rate table at the orbit's Omega (< 2 min)
```
Required outputs:
- A_k(200) for k = 1..K. The key number is b₁ = A₁;
- the ETA 6 → 8 ratio, which is the tail test;
- W_k (max ring |ω_k|);
- Θ from §5 with b₁. For c_J, run the jac.py functional on the orbit's k = 1 arc profile. That is a 10-line change: replace f by the arc trace.
The Ω used is the orbit's x[−1], as in 232.
Stand-in run (pol_k16, R = 100, β = ⅛, ETA = 6; IND trend only): A = 1.63, 5.1e-2, 2.8e-2, 2.4e-3 (k = 1–4). γ₁ < 0, so it gives no bound.
This confirms the R-condition.

## 8. What remains (for CLOSED)
1. One-way reduction error: the νφ_xx and upstream branch, and the c-division of the OU drift terms. Needs the rigorous Riccati defect (224
   gap 27.9) → REDUCED.
2. The frozen-x local-α Biot–Savart used in M_k and Lemma S, and the phase-aware BS off the strip (common gap with 232 route Q) → OPEN
   (analytic).
3. Rigorous μ_k: an arb/enclosed Hermitian max-eig on a Hermite-Galerkin basis with a tail bound, plus x-monotonicity → POD-able once
   (1)–(2) fix the operator.
4. Mean profile: the true Ū instead of the Oseenlet. The rate is robust (δ up to ~1 tolerated), but μ_k must be recomputed with the w_A rows
   in M_k → REDUCED.
5. Tail |η| > ETA / Gaussian decay of the true ω_k (k ≠ 0 analogue of Theorem A) → REDUCED.
6. Nonlinear: certify Θ < 1 with the true J-structure, or run the coupled k = 1–3 enclosure → POD / OPEN.
7. Ball: ‖γ_k‖_{X→H_β} and the k > K weights → REDUCED.

## Referee 242/243 (hostile; 242 part)
Independent checks (float): λ_k roots ✓ (κ₁ 6.4086e-3, κ₂ 2.5559e-2, κ₃ 5.7229e-2, κ₃₂ 3.8424). Resonance symbol |2iΩ+2λ₁−4νλ₁²| = 0.012822 ✓ (≈ 2νΩ²). C_β ✓ (1.3313/1.5832/1.8828).
| # | finding | severity | effect |
|---|---|---|---|
| R1 | Item 2 algebra ✓ (Re(λc̄) = −κ(1−εG) − 2ν\|λ\|²). The number is wrong: on the axis at x = 200 (orbit set), Re(λε/c) = **−4.31e-3**, not "0.0117ε ≈ 1.9e-3". The error is ×2.2 in the favourable direction. But it only concerns the multiplier. The c-division of the OU drift terms is set to 1 (O(ε) ≈ 17 % of the flux term ½/x, so ~4e-4 in μ₁). It sits inside the 26 % margin, but it is not "exact phase conjugation". | minor | the "deficit damps for every k" claim holds for the multiplier term only. The full generator's sign comes from the IND μ_k. |
| R2 | "232 q_k > 1 is a modulus artefact": the logic is fine (energy is blind to the skew phase). But it is demonstrated only by an IND frozen-x μ_k with a 26 % margin at k = 1, and **it fails at R = 100** (μ₁ = 9.1e-3 > κ₁). The R = 200 margin is not computed on R = 200 data. | — | keep **IND**; "RESOLVED" should read "resolved modulo IND μ_k". |
| R3 | **Lemma M′ is not CLOSED as stated.** D = {r > R} contains x → −∞. A non-increasing majorant σ̃ of σ is constant (= max σ) on (−∞, argmax], so ∫_{−∞}^{∞}σ̃ = ∞ unless σ ≡ 0 upstream. If the majorant is instead taken only on x ≥ x₀, then B″ has the wrong sign where σ increases, and the upstream Ω̄ tail (e^{−b(r−x)}) is non-monotone in x at fixed y. Needs a 2-D barrier (e.g. u_*⁻¹∫σ̃ plus an exponential upstream piece), or M′ restricted to the strip with a boundary term on its lateral edge. | **major** | M′ → **REDUCED**; the k = 1 factor 3.4 and the tail certification of §4 inherit it. |
| R4 | §5 Duhamel factor: γ₂ − 2γ₁ = 2.556e-2 − 9.54e-3 = **1.60e-2 → 62.4**, not 0.0190/53. So Θ scales by ×1.18. | minor | Θ(c_J 0.15, b₁ 0.3) ≈ **0.27**. |
| R5 | **b₁ ≈ 0.3 is unsupported and is the decisive input.** Θ ∝ b₁². The only data in the doc give A₁(R=100) = **1.63** (β ⅛, ETA 6). Even with a naive e^{−κ₁·100} = 0.53 transfer to R = 200, b₁ ≈ 0.86, so Θ ≈ 0.27·(0.86/0.3)² ≈ **2.2 > 1**. With b₁ = 1.63 it is ≈ 8. c_J = 0.15 is from model profiles (IND), and the modulus version is Θ ≈ 12. The claim "Θ ≈ 0.23 closes" is **not evidenced**. The stand-in ratio sup\|U₂\|/sup\|U₁\| ≈ 7e-3 is the only point on the small-Θ side. | **major** | item 8 → **OPEN (likely Θ ≥ 1; fallback coupled k = 1–3 enclosure POD is the realistic path)**. |
| R6 | Lemma S: the ×5.7 looseness (0.26 vs 0.045) is from the stand-in at R = 100, where Lemma E fails anyway. The kernel bound \|u\|,\|v\| ≤ ½∫\|f\| needs Re√(−λ²)… > 0 for the local-α Green's function. That is fine for complex λ, but it is frozen-x. The Cauchy–Schwarz step also inflates A_k by the non-wake ring trace: A₁ goes from 1.63 to 33 (ETA 6→11, β ⅛). **The tail is not controlled.** | moderate | S stays **IND**. The looseness feeds Λ₁ and Θ (C_{j,l} ∝ C_β). |
| R7 | x-monotonicity of μ_k (sampled on 7 points) and the S → "sup attained at R" step (needs x^{−½}A_k non-increasing, i.e. γ_k ≥ 0 AND the source-free assumption) are both unproved. | minor | listed in §8. |
Verdict on 242: the architecture is sensible, and "REDUCED" is defensible **for the linear k ≠ 0 exterior only**. With R3 and R5, the overall street is closer to **OPEN on the nonlinear coupling and REDUCED on the linear part**. The headline "Θ ≈ 0.23 closes" should be withdrawn until b₁ and c_J come from R = 200 data (POD).
