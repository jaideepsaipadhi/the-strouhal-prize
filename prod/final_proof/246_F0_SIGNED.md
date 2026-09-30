# 246. Group A: a signed / slice-row bound for the f₀ remainder f_r (data part), flux check, Neumann redone

Parameters as 234: Re 65, ν = 2/65, a = 1/(2ν) = 16.25, R₀ = 200. D = 1.3635 (chain) or 1.4557 (R = 200 Cd). A = D/√(4πν) = 2.19276 / 2.34104.
Trigger: 234 §2 and its Referee.
- The rigorous remainder bound per ‖q‖_e is 15–35× the measured remainder.
- A signed bound was asked for: the curl moved onto the kernel.
- The flux mismatch needed to be handled.

Scripts (scratchpad `a246/`; OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077; float, **IND**; each < 30 s):
- `sig246.py ORBIT R0' X…`: Lamb-vector IBP (curl onto the kernel) vs |Φ|∗|q|.
- `slice246.py ORBIT R0' X…`: the slice-row bound (SR) for k = 0..3 and the τ-row, direct and IBP-in-x.
- `flux246.py ORBIT x…`: slice flux of 1 − U (YC = y-window).
- `eell246.py`: 234's D_L / ε_ell / Neumann assembly (imported verbatim), with the rows below.

Stand-in: `db_orbit_R100_*` (harmonic 1 only). The proxy half-plane is E = {x ≥ R₀′ = 40 (or 60), r ≤ 98}, evaluated at X = 60/80/95. The true problem (x ≥ 200, production orbit) is **POD**.

## 0. Findings before the bound
1. **The 15–35× loss of 234 §2(b) is mostly not in the |q| step.** On the stand-in:
   - the plain absolute convolution |Φ|∗|q| is only **1.5–2.8×** the signed Φ∗q for k = 0..3 (§3);
   - 227's 1.931‖q‖_e ≈ 7 against 2D |Φ|∗|q| ≈ 0.15 is a factor ≈ 50;
   - that factor sits in the **weighted-sup normaliser ‖q‖_e** (weight e = 1/min(W⁴, Ŵ⁵V²), ∝ r⁴–r⁵). The ring sup of e|q| is not an envelope that tracks where q lives in (s, y).
   - The fix for k-rows is therefore **slice rows of q** (sup_y and L¹_y per x-slice), not signs.
2. **Moving the curl onto the kernel (q = ∂ₓg₂ − ∂_yg₁ ⇒ (∂_tΦ)∗g₂ − (∂_yΦ)∗g₁) makes k = 0 worse.** |∂Φ|∗|g| = 0.17–0.20 against |Φ|∗|q| = 0.09–0.15 (`sig246.py`, R₀′ 40). The ∂_yΦ∗g₁ dipole part dominates (0.16–0.19). **Lever rejected**, which confirms the 234 referee's "unlikely win".
3. **Signs matter only in the τ-row.** |D_p q| costs 11–106× because x∂ₓq oscillates. IBP in x on D_p q (§2.3) brings this to **6–16×**.
4. **The data part is the small part of f_r.** Signed data part ≤ 0.09 (N192) / 0.13 (N384) at X = 95, against the flux-matched measured remainder of 0.38–0.64. The rest is the **trace/history part** P[τ_r] (a virtual-origin widening: sup f = 1.78 < A). No data-part bound touches it. It enters only through the interior-certificate trace rows S_r^{(k)} (POD, as in 227/234).

## 1. Decomposition. Status **CLOSED** (algebra)
On x > R₀, with P the half-plane Poisson (Oseen) extension, K_c ≥ 0 and mass 1:

  u_r = V_q + P[τ_r − V_q|_{R₀}],  V_q := Φ ∗ (1_{x≥R₀} q)  (whole plane).

- Any field that is exact Oseen on x > R₀ and decays is reproduced by P from its trace.
- So every **line term on x = R₀** produced by an integration by parts in s (Φ(X − R₀, ·) ∗ boundary density) can be dropped from V_q. Its only effect is to change the trace that P sees, and that trace is τ_r − V_q|_{R₀} anyway.
- ∂_y commutes with 1_{x≥R₀}, since the half-plane is cut in x. So ∂_y^k V_q = Φ ∗ (1_E ∂_y^k q) exactly.

Rows, following 227 §2.2 with M_k′ replaced by the SR constant below:
  F_k^r ≤ SR_k + max(2^{(k+1)/2}(S_r^{(k)} + SR_k^{tr}), c_k^P(L_f^{tr} + …)),
where SR_k^{tr} ≤ SR_k is the trace of V_q at R₀.

## 2. Slice-row (SR) bound

### 2.1 Lemma SR (k-rows). Status: lemma **CLOSED**; kernels **exact closed form**
For X > R₀ and every y, by Young's inequality per slice s:

  √X(νX)^{k/2}|∂_y^k V_q(X, y)| ≤ √X(νX)^{k/2} ∫_{R₀}^∞ min( m(X − s)·S_k(s), Φ₀(X − s)·L_k(s) ) ds =: SR_k(X)

with:
- S_k(s) := sup_y|∂_y^k q(s, ·)| and L_k(s) := ∫|∂_y^k q(s, y)|dy;
- m(t) = ‖Φ(t, ·)‖_{L¹} = 1 for t > 0 and e^{t/ν} for t < 0 (exact, 227 §1.1);
- Φ₀(t) = sup_yΦ(t, ·) = (2πν)^{−1}e^{at}K₀(a|t|). This is exact: K₀ decreases and e^{a(t−r)} ≤ 1 decreases in |y|.

Properties:
- Upstream slices (s > X) cost e^{−(s−X)/ν}.
- Near slices use S, far slices use L. Φ₀ ~ (4πνt)^{−1/2} for t ≫ 1, and it is log-integrable at t = 0.
- No kernel derivative is needed for k ≤ 3. This removes 227's γ_j data rows and the wp far/near split for V_q.

### 2.2 Inputs (x ≥ 200) and what certifies them. Status **REDUCED → POD**
| input | needed | available | verdict |
|---|---|---|---|
| S_k(s), s ≥ 200 | sup_y\|∂_y^k q\| per slice | sup-only exterior rows: [100, 200] Λ₀ 0.174, Λ₀′ 0.115, G_ω 0.143 (231, certified); r ≥ 200 route P ≤ the r = 200 trace (232) | pointwise, e.g. \|q\| ≤ \|∇ω\|\|u\| + \|ω\|\|∇u\| ≤ (row)·Λ₀ + G_ω·Λ₀′. **Not sufficient alone**: with no x-decay and no L¹_y, ∫m·S diverges like X − R₀. With S only, SR_0(X) ≥ √X·S·(X − R₀) |
| L_k(s) | ∫\|∂_y^k q\|dy per slice | none certified. Route: q = Σ(∇ω_{−j})·u_j^⊥-type products ⇒ **Cauchy–Schwarz** L_k ≤ Σ_j ‖·‖_{L²_y}‖·‖_{L²_y} ≤ √(νs) × (242 H_β energies, Gaussian weight) | **REDUCED** to 242 Lemma E/S (IND, decay rate γ₁ = 4.77e-3 at orbit parameters) + Leibniz for ∂_y^k |
| slice rows themselves | on the R = 200 orbit | `slice246.py` reads any orbit npz (set R0′ = 200, RMAX = R) | **POD** |

**Structural consequence.** A rigorous SR number needs an x-decaying, y-integrated envelope. The certified sup rows alone cannot give one. So the rigorous D-unit remainder bound is **REDUCED to (242 energies → L_k) + POD slice rows**, not closed.

### 2.3 τ-row, signed (IBP in x). Status: identity **CLOSED**; kernel rows partly **exact**, partly **IND**
f_τ = √x(½ + D_p)u, with D_p = x∂ₓ + ½y∂_y (= x∂ₓ at fixed η).
- Exact: (½ + D_p)V_q = Φ ∗ (D_p q) + ((D_p + ½)Φ) ∗ q.
- Exact: D_p q = ∂ₓ(xq) + ½∂_y(yq) − (3/2)q.

Hence, modulo the x = R₀ line term (→ trace, §1):

  (½ + D_p)V_q = (∂_tΦ) ∗ (xq) + ½(∂_yΦ) ∗ (yq) − (3/2)Φ ∗ q + ((D_p + ½)Φ) ∗ q,

and each piece gets the SR min(L¹-kernel × S, sup-kernel × L) with the slice rows of xq, yq and q.

| kernel | ‖·(t, ·)‖_{L¹_y} | sup_y | status |
|---|---|---|---|
| Φ | m(t) | Φ₀(t) | exact |
| ∂_yΦ | e^{at}K₀(a\|t\|)/(πν) (t > 0), e^{−a\|t\|}K₀(a\|t\|)/(πν) (t < 0) | 227 lemma k = 1 (t > 0) | CLOSED (227 subordination) |
| ∂_tΦ | exact identity ∂_tΦ = ν∫₀^∞Δp_s ds (because ∂_tp_s = −∂_sp_s + νΔp_s and ∫∂_sp_s = 0 for t ≠ 0). The ∂_y² part is **exactly ≤ 4φ(1)/2 · 1/t = 0.48394/t**; the ∂_t² part is IND. Numerically t·‖∂_tΦ‖₁ = 0.476 / 0.481 at t = 10 / 50, and ‖·‖₁ = 0.368 at t = 1 | ∂_y² part CLOSED; total **IND** (1-D arb quadrature of ν∫\|∂_t²p_s\|ds not done; the crude subordination bound gives ≤ 0.968/t) |
| (D_p + ½)Φ | 0.0182 / 0.0019 / 0.0004 at t = 1 / 10 / 50 (it vanishes for the parabolic kernel: t∂_th + ½y∂_yh = −½h) | grid | **IND** (negligible) |

Remark: the naive Lamb-vector IBP for k-rows (finding 2) and this τ IBP are different. Here the x-derivative moved onto the kernel is ∂_tΦ, which has L¹ ~ 0.48/t, a factor ~√(t/ν) better than ∂_yΦ. That is where the gain comes from.

## 3. IND comparison on the stand-in (f-units, sup_y at X)
R₀′ = 40, N192, h 0.25. TRUE = signed FFT convolution; 2D = |Φ|∗|·|; SR = §2.1 / §2.3.

| row | X | TRUE | 2D abs | **SR** | SR/TRUE | 227 per-q route (1.931… × ‖q‖_e, ‖q‖_e ≥ 3.62) | 234 measured remainder (flux-matched, §4) |
|---|---|---|---|---|---|---|---|
| k = 0 | 60 / 80 / 95 | 0.062 / 0.086 / 0.092 | 0.091 / 0.131 / 0.148 | **0.121 / 0.190 / 0.228** | 2.0–2.5 | ≥ 6.99 | 0.35 / 0.32 / 0.38 |
| k = 1 | same | 0.068 / 0.095 / 0.103 | 0.080 / 0.127 / 0.154 | **0.116 / 0.206 / 0.265** | 1.7–2.6 | ≥ 7.27 | 0.43 / 0.35 / 0.38 |
| k = 2 | same | 0.065 / 0.091 / 0.099 | 0.074 / 0.127 / 0.162 | **0.107 / 0.214 / 0.293** | 1.7–3.0 | ≥ 18.9 | 0.62 / 0.59 / 0.59 |
| k = 3 | same | 0.087 / 0.123 / 0.136 | 0.097 / 0.182 / 0.253 | **0.159 / 0.346 / 0.505** | 1.8–3.7 | ≥ 34.4 | 0.64 / 0.53 / 0.53 |
| τ, \|D_pq\| direct | same | 0.306 / 0.302 / 0.230 | 2.88 / 3.72 / 4.21 | 3.51 / 5.11 / 6.10 | 11–27 | ≥ 24.6 | 0.64 / 0.45 / 0.54 |
| **τ, IBP in x** | same | 0.223 / 0.089 / 0.063 (IBP form, line terms dropped) | — | **0.998 / 0.959 / 1.218** (pieces at 95: 0.651 ∂_tΦ∗xq, 0.225 ∂_yΦ∗yq, 0.342 Φ∗q, 3e-4) | 3.3–5.3 vs TRUE; 4.5–19 vs IBP form | | |

Checks:
- **h 0.125:** k-rows identical to 3 digits; τ-IBP 1.30.
- **N384 (h 0.25), X = 95:** TRUE k = 0..3 0.116 / 0.133 / 0.133 / 0.184; SR 0.376 / 0.399 / 0.430 / 0.661; τ-IBP 2.24 (TRUE 0.167). The stand-in q is **not converged in N** (about 1.5× in k-rows, 2× in τ). As in 212/218, it is not trusted beyond order of magnitude.
- **R₀′ = 60:** SR k = 0..3 at X = 95 is 0.076 / 0.082 / 0.080 / 0.110, τ-IBP 0.79. SR/TRUE is 1.6–2.2 (k), 16 (τ). A later cut means smaller data; the street decays.

Readings:
- (a) **k-rows: SR is 1.6–3.7× the truth and 30–70× below 227's per-‖q‖_e route.** The loss named in 234 is removed for k-rows, without any sign argument.
- (b) **τ-row: the signed (IBP-in-x) SR removes most of the |D_pq| loss.** It goes from 11–106× to 3–16×. The dominant piece is (∂_tΦ) ∗ (xq). Its ∫0.48/t·x·S ds structure still costs about log(X/h) × (X/width).
- (c) At R₀′ = 40–60 the data part is **≤ 1/3 of the measured remainder** (k = 0..3). f_r is dominated by the trace part.

## 4. Flux: does f_r carry zero net flux? Status: data part **CLOSED** (given the Kármán symmetry), trace part **identified**; stand-in flux **IND**
- **Data part.** ∫q dy = ∂ₓ∫g₂ dy − ∫∂_yg₁ dy = ∂ₓ∫g₂ dy.
  - Under the Kármán space–time reflection (y → −y, half-period shift), g₂ = 2Re(ω̄₁u₁ₓ) is **odd in y**, so ∫q dy ≡ 0.
  - Stand-in: ∫q dy / ∫|q| dy = 3e-15, 2e-15, 3e-15 at x = 50, 70, 90.
  - Then the slice flux Ψ of V_q solves Ψ′ − νΨ″ = 0 and decays, so **Ψ ≡ 0**, modulo the x = R₀ line term, which goes to the trace.
  - Without the symmetry, Ψ = ∫g₂ dy (local, decaying), and it would have to be carried as a data flux.
  - The symmetry must be **asserted on the R = 200 orbit (POD check)**: the solver may break it at round-off level only.
- **Trace part.** P preserves slice flux (K_c ≥ 0, mass 1). So flux(f_r) ≡ ∫τ_r = F_tr − D, where F_tr is the trace flux at R₀.
  - **f_r carries zero net flux iff F_tr = D.** Otherwise f_r contains (F_tr − D)·G-mode with sup |F_tr − D|/√(4πν) = 1.608|F_tr − D|.
  - Correct handling (consistent with 218/234): put f_D at amplitude **F_tr** (the certified trace flux) and route D − F_tr to the border unknown Q (flux mode). Equivalently, subtract f_D(F_tr) when measuring f_r.
- **Stand-in flux (`flux246.py`).** It is **window-dependent**:
  - |y| ≤ 15: F = 1.28 / 1.35 / 1.42 / 1.38 at x = 40 / 60 / 80 / 95;
  - |y| ≤ 25: 1.23 / 1.29 / 1.35 / 1.33;
  - full chord: 0.93 → 1.32 (negative-deficit blockage lobes of the R = 100 box).
  - So "F" on R = 100 is ill-defined at the 0.1–0.2 level, and the 234 caveat (≈ 0.2 artefact) is **confirmed as a box artefact**.
- **Flux-matched remainder** (rem234 at D_eff = 1.24, sector |θ| ≤ 0.6, r ≥ 60):

| r | k = 0..3 (D 1.3635) | k = 0..3 (D_eff 1.24) | τ, τη |
|---|---|---|---|
| 60 | 0.550 / 0.510 / 0.719 / 0.727 | **0.352 / 0.425 / 0.621 / 0.641** | 0.644 / 0.376 |
| 81 | 0.414 / 0.431 / 0.687 / 0.603 | 0.324 / 0.346 / 0.592 / 0.530 | 0.447 / 0.353 |
| 94 | 0.417 / 0.408 / 0.683 / 0.565 | 0.382 / 0.378 / 0.589 / 0.525 | 0.536 / 0.315 |

  Matching removes 0.03–0.2 in k = 0 and ≈ 0.1 in k ≥ 1. The τ-rows do not change, since f_D has no τ-part. Max over r ≥ 60: **0.382 / 0.425 / 0.621 / 0.641, τ 0.644**.

## 5. Neumann defect redone (`eell246.py`; 234 assembly verbatim)
Rows E₁, F₁τ, F₂τ, E₁τ and B₀ are kept from 234 (full-f IND). E₀τ = 1.72F₀τ is a planning value.

| scenario | F₀ / F₁ / F₂ / F₃ | F₀τ | Neumann t = 1 | t = 8.5 | t = 31.1 | **< 1 iff t <** |
|---|---|---|---|---|---|---|
| 234 E (D 1.3635, flux-unmatched) [ref] | 2.74 / 1.45 / 1.85 / 2.00 | 0.74 | 0.168 | 0.517 | 1.56 | 18.93 |
| E′: f_D(1.3635) + flux-matched rem | 2.58 / 1.37 / 1.72 / 1.71 | 0.65 | 0.164 | 0.504 | 1.52 | **19.49** |
| E′: f_D(1.4557) + flux-matched rem | 2.72 / 1.43 / 1.79 / 1.78 | 0.65 | 0.167 | 0.515 | 1.56 | **19.02** |
| S: f_D(1.4557) + rem + SR data (X 95, R₀′ 40) | 2.95 / 1.69 / 2.09 / 2.29 | 1.86 | 0.182 | 0.550 | 1.65 | **17.73** |
| **RS: f_D(1.4557) + SR + Poisson 2^{(k+1)/2}(S_r + SR)** (rigorous structure, IND inputs) | 3.43 / 2.65 / 4.05 / 6.23 | 3.85 | **0.231** | 0.679 | 2.03 | **13.88** |
| 234 R (per-q × 3.62) [ref] | 9.18 / 8.21 / 19.98 / 35.50 | 24.6 | 0.999 | 2.23 | 5.81 | 1.01 |

Readings:
- The **rigorous structure** (RS: f_D exact + Lemma SR + 227 Poisson on the trace rows) with IND inputs closes Neumann for **t < 13.9**. The per-‖q‖_e route closed only for t < 1.01. **The unit/normalisation blow-up is gone at the structural level.**
- RS is carried by the Poisson near factor 2^{(k+1)/2} on the **trace** rows (F₃: 4 × (0.64 + 0.51)), not by the data part.
- Against 237's IND δ_τ^q = 1.4–2.8, the margin is a factor 5–10 in t. At the R = 100 IND t ≈ 31 every scenario still fails (1.5–2.0), as in 234.

## Summary
| item | status | key numbers |
|---|---|---|
| 0 where 234's 15–35× loss sits | **finding (IND)** | not the \|q\| step (2D \|Φ\|∗\|q\| is 1.5–2.8× the truth, k ≤ 3). It is the weighted ‖q‖_e normaliser (≈ 50×). The τ-row has a genuine sign loss (\|D_pq\| 11–106×) |
| Lamb-vector IBP (curl onto the kernel) | **REJECTED** (IND) | \|∂Φ\|∗\|g\| 0.17–0.20 > \|Φ\|∗\|q\| 0.09–0.15; the ∂_yΦ∗g₁ dipole dominates |
| 1 decomposition u_r = V_q + P[τ_r − V_q] with line terms → trace | **CLOSED** | — |
| 2.1 Lemma SR (k = 0..3) | lemma **CLOSED**, kernels exact (m(t), Φ₀(t)) | SR/TRUE 1.6–3.7; 30–70× below the 227 route |
| 2.2 SR inputs on x ≥ 200 | **REDUCED** (L_k via Cauchy–Schwarz on 242 H_β energies, IND) → **POD** | certified sup rows alone (Λ₀ 0.174, G_ω 0.143) are insufficient: no x-decay or L¹_y, so the bound diverges |
| 2.3 τ-row signed (IBP in x) | identity **CLOSED**; ∂_yΦ kernel CLOSED; ∂_tΦ's ∂_y² part exact 0.48394/t, total **IND** (≈ 0.48/t); (D_p+½)Φ IND, negligible | SR/TRUE 3–16 (was 11–106) |
| 3 stand-in sizes | **IND** (N not converged, ~1.5–2×) | SR k 0..3 at X 95: 0.23 / 0.27 / 0.29 / 0.51 (N384 0.38 / 0.40 / 0.43 / 0.66); τ 1.22 (N384 2.24). Data part ≤ 1/3 of f_r |
| 4 flux | data part zero-flux **CLOSED** under the Kármán symmetry (∫q dy/∫\|q\| ≈ 1e-15; POD assert at R = 200). f_r flux = F_tr − D ⇒ f_D must carry **F_tr**, D − F_tr → Q | stand-in F window-dependent 1.23–1.42 (box artefact); flux-matched rem 0.38 / 0.43 / 0.62 / 0.64, τ 0.64 |
| 5 Neumann | **REDUCED** | E′ t < 19.0–19.5; S 17.7; **RS (rigorous structure) t < 13.9**; per-q route 1.01. Not closed: needs the POD slice rows at R₀ = 200, the 242 → L_k envelope (IND → rigorous), the trace rows S_r^{(k)} (interior certificate, POD), and t = D_τ/D̂ < 13.9 |

POD:
```
cd final_proof/scripts; OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 RMAX=<R-2> YM=60 \
  python3 <scratch>/a246/slice246.py db_orbit_R200_<grid>.npz 200 <R-40> <R-20> <R-5>   # needs R > 200 box (R 400 stand-in) or the exterior street
python3 <scratch>/a246/flux246.py db_orbit_R200_<grid>.npz 150 180 195               # F_tr for f_D's amplitude
```
Caveat: with the R = 200 box, x ≥ 200 carries no data. So the POD rows for s ≥ 200 must come from the 242 exterior-street march (trace242.py), not from the orbit file. `slice246.py` only needs q on a Cartesian slice grid.

## Referee 244/245/246 (hostile; same section appended to all three docs)
Reruns (OMP=1): `LAY=core CUT=5 NG=200 arb244.py 120` → N₀ ≤ 4.22698, N₁ ≤ 11.7558, N_g ≤ 6.29215, N_U ≤ 3.94337, 4.5 s ✓ (matches §2). `ARB=1 CERT=1 bound244.py B 120` → x·y 1.8580, y 1.1801, x 1.5745, margins ×1.043 (2.0) / ×1.180 (2.5) ✓. `eell246.py` → tcrit 19.49/19.02/17.73/**13.88**/1.01 ✓. sympy: ∫s′² = 10/7, ∫s″² = 120/7, sup s′ = 15/8, s‴(0) = s‴(1) = 60 ✓.

**244.**
- Lemma 244.1 CHECKED. In log variable Δχ = −s″(τ)/(L²t²), so [Δχ]_{r_i} ∝ s″(0), s″(1) = 0 for the smootherstep; (Δχ)′ ∈ L^∞ with bounded jumps (s‴ = 60 on both sides of each end, 0 outside: jump +60 in, not "∓60" — cosmetic). F₁ ∈ L² via ψ ∈ L^∞(S). Minimal-condition remark correct. **PROVED.**
- m = 0 grid constants: **CLOSED (rigorous)** at the 10 k; k = 1500 missing but covered by §3 cover. ✓
- k244 reuse of 239: the Olver lemmas live on (1, r₁), cut-independent; only NINF/cut constants change, reproduced to all digits. Accepted **CLOSED under H1–H4** (same hypotheses as 239).
- Typo: §4 "N_g ×1.66/1.49, N_U ×1.49/1.70" — the run prints ratios N_g 1.492, N_U 1.704. Fix text.
- Band B 1.858 / ×1.043: **REDUCED**, and thin. y_S is still a C¹-cut number (infinite-regular-part issue of Ref 238). 245's FD ratio ×1.0961 gives y_S ≈ 0.282 → x·y ≈ 1.90 (additive in y, my estimate); the Lemma K cover with N0MAX 3.8546 → 4.2361 adds more, unquantified. Tolerance 0.347 probably survives, but **B is not closed until y_S is rerun at CUT = 5**.
- Model D 3.985, 2.0 at K ≥ 143: m = 0 still 233-heuristic scaled; **OPEN [120,142]**.
- Inconsistency: 244's D uses a partial d244 m ≥ 1 grid (IND beyond it) while 245 has the full 17-k CUT = 5 grid plus rigorous lift245 cells. Use d245 + cells.

**245.**
- Lemma 245.1 CHECKED (pairing gives ‖∇δD‖ ≤ ((k−k_l)/k)‖∇D_l‖ ≤ ρ‖∇D_l‖, ‖ΔδD‖ ≤ ρ√(Ωk_h/ν)‖∇D_l‖), provided λ = iΩk (no real part) and slip data k-free, as stated. Lemma 245.2 / √(K/k) absorption of k^{1/4}: logic sound; accepted.
- §4/§5 m = 0 are **superseded**. Consistent verdict with 244 certified m = 0: **B: x·y(120) = 1.858 (REDUCED: y_S, pol m ≥ 1 heuristic). D: 3.985, 2.0 reached only at K ≥ 143 (OPEN [120,142], m = 0 D-scaling heuristic).** 245's 1.433/1.728 (B) and 3.170/3.734 (D) are withdrawn.
- "New binding term ext m = 1 N_U = 6.96": true only against FD m = 0 (4.67). Against certified m = 0 ext N_U (9.74 B cover) m = 1 is **not binding**; the binding term is the ext m = 0 S-local N_U (×2.27 over FD). V_U tightening is therefore second-order; 226 §5.3 local Bessel solve is the lever.
- 244's Q fix supersedes 245's analytic Q₁ (core m ≥ 1 N_U 3.010 → 2.658).

**246.**
- Normalisation finding (loss in ‖q‖_e, not |q|): supported by §3 on the stand-in (2D abs 1.5–2.8×, SR 30–70× below 227). **IND**, N not converged.
- Lemma SR CHECKED (Young per slice, m(t), Φ₀ exact). Inputs L_k uncertified → **REDUCED/POD** as stated.
- Kármán flux: checked g₂ = 2Re Σ ω̄_j u_{jx} is odd in y for every j (ω_j parity (−1)^{j+1}, u_{jx} parity (−1)^j) ✓. F_tr − D → Q routing consistent with 218/234. **CLOSED given symmetry (POD assert).**
- **t reconciliation — the doc conflates two quantities.** t = D_τ/D̂ ≈ 31.1 is 218's IND ratio for the *solution* f on the ring r ∈ [20,40] (N384, R = 100). 237's δ_τ^q = ‖(D_p+2)q‖_e/‖q‖_e ≈ 1.4–2.8 is the *source* multiplier on x ≥ R+10 (the [R,R+10] layer reaches 3.9e3). Neither is the Neumann t at R₀ = 200; δ_τ^q bounds only the data-part contribution to D_τ, not the trace part, which 246 §0.4 itself says dominates. So "margin ×5–10 in t" is **unsupported**. Neumann: **REDUCED, t at R₀ = 200 OPEN (POD: dp_ext + a D_τ/D̂ row on the orbit)**; RS threshold 13.9 is IND-input.
