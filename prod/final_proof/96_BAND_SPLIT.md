# 96 — A1 part 2: the affordable coupled core — band split (coupled core / per-harmonic certinv2 band / energy tail)

2026-09-28, round v22.
- Inputs: 36, 56, 59, 68, 74, 75, 78, 80 §3.4, and 85's `ke_split.py` / `ke_schrod.*`.
- 85 has no doc or log yet, so K_E is parametrised: K_E ∈ {130, 200, 290}.
- **02_LEAF_LEDGER.md was not edited.** Owned: `scripts/kb_*.py`, `scripts/kb_logs/`, `scripts/kb_cost.json`, this file.

| script | content | log |
|---|---|---|
| `kb_resolvent.py N K [kgrid]` | per-harmonic ‖L_k⁻¹‖ and one-step band coupling c(k) = Σ_d ‖L_k⁻¹B_{k,k±d}‖ **continued to k = 400 exactly**, in the X-proxy and in coefficient ℓ² | `kb_logs/n10k12_kx4.log`, `n10k12_kx4_r011.log`, `n16k12_kx4.log` |
| `kb_cost.py` | 56/74 `certinv2.model` at n_k = 1.82e6: per-harmonic cost, coupled core vs K_low, totals | `kb_logs/kb_cost.log`, `kb_cost.json` |
| `kb_onset.py` | analytic energy-norm onset K_on vs amplitude decay ρ, buffer width W, K_low = K_on + W | `kb_logs/kb_onset.log` |

**How the continuation works (exact, not a model).** The rdeal core's harmonic-k diagonal block depends on k *only* through s = ikΩ. This was checked in the source:
- `Om*dtau`;
- `_ringsym(Re, k*Om)`;
- `_wake_C`, where s = 1j·k·Om/Uc.

So the block J_{k₀k₀}, built at Ω·k/k₀, *is* L_k, and `kb_resolvent` checks this against direct builds (rel. diff 1e-17 to 1e-19). The coupling blocks B_d depend only on U_d, and are taken fold-free (state with |j| > KX = 4 zeroed; k₀ = 6, 7 at K = 12).

## 0. Status

| item | status | evidence |
|---|---|---|
| Split design: C = {\|k\| < K_low} coupled and exact; B = {K_low ≤ \|k\| < K_E} per-harmonic certinv2 plus Neumann; E = {\|k\| ≥ K_E} (78 Schur) | DEFINED (§1) | — |
| **Gluing Lemma 96-G** (block Schur/Neumann, all four blocks, explicit constants) | **PROVED** (§2) | algebra; the constants are the certinv outputs δ_k, ‖B‖_w, and a = ‖A⁻¹P‖ |
| Lemma 96-B: band Neumann in ℓ^∞_w / weighted-ℓ²-in-k (Schur test), in terms of δ_k and ‖B(Ũ_d)‖ | **PROVED** (§2.2) | — |
| Meeting 78's ε ≲ 3e-4 on all core harmonics | **PROVED form**: truncated Neumann of order m gives ε ≤ q^m + ε_round, so m ≥ 12 at q = ½ (§2.3) | — |
| One-step band coupling c(k) in the X-proxy | **c_X = 1e3–1.3e4 for all k ≤ 400**. ‖L_k⁻¹‖_X = 0.5–9e5, not decaying | COMPUTED float, N10 and N16 sandbox (INDICATIVE) |
| same, coefficient ℓ² | **c_ℓ² = 25–110 for all k ≤ 400**. 1/σ_min(L_k) *grows* 1.8e3 → 6.9e4 | same |
| same at ¼ amplitude (r₁ = 0.011) | c_X = 260–1000, c_ℓ² = 6–16 (linear in amplitude); still > 1 | same |
| K_low in any norm certinv2 certifies (ℓ^∞_w) | **> 400 ≥ K_E: the band is EMPTY** | sandbox |
| K_low in an energy norm (analytic proxy, §3) | K_on = 63–205 at C_osc = 0.25 (q_b = ½ / ¼), 180–670 at C_osc = 0.5. Plus buffer W = 11–22. **K_low ≈ K_on + W ≈ K_E of 59** | IND (model) |
| Cost: per-harmonic certinv2 at n_k = 1.82e6 | **77 h (153 h with rad_mode both), 100 GB > 55 GB cap** | model (56/74), INDICATIVE |
| Cost: coupled core, dense in k | K_low = 2: 1.2e3 pod-h, 400 GB; 4: 1e4 pod-h, 1.6 TB; 25: 2.4e6 pod-h, 62 TB | model |
| Totals for K_E = 130 / 200 / 290 (K_low = 1–4) | **2.0–2.9e4 / 3.1–4.0e4 / 4.4–5.4e4 pod-h**, and every piece is over the RAM cap | model |
| **A1 part 2 (an affordable certified coupled core for k < K_E)** | **OPEN / REDUCED**. The split is proved, but in certinv2's norm the band never becomes perturbative. The affordable configuration needs K_low ≤ 4, i.e. the minimal missing input of §4 | — |

## 1. The split and the norms

Harmonics are split into three sets:
- core C = {0 ≤ k < K_low};
- band B = {K_low ≤ k < K_E};
- tail E = {k ≥ K_E}.

L_cc^full is the Jacobian restricted to C ∪ B. It is the "core" of 75/78. The tail T̂ = T ⊕ Ê is glued to it by 78's exact Schur block. Write

  L_cc^full = [[A, P], [Q, D + N]],

where:
- A = the coupled Jacobian on C (certified by one certinv2 run on the coupled operator);
- D = diag(L_k)_{k∈B}, the per-harmonic blocks (one certinv2 each: δ_k ≥ ‖L_k⁻¹‖, Lemma N of 74 includes Lrad);
- N = the intra-band coupling, with blocks B_{kq} = B(Ũ_{k−q}), |k−q| ≤ K_x̄ = 25;
- P, Q = the band↔core coupling. **These are nonzero only between C_top = [K_low − 25, K_low) and B_bot = [K_low, K_low + 25).**

**Norm on C ∪ B:** ‖(x_c, x_b)‖ = max(‖x_c‖_C, θ‖x_b‖_B). In ‖x_b‖_B = ‖(w_k‖x_k‖_{w})_k‖_{ℓ^p}, p = ∞, or p = 2 to match `extnorm_choice.json` (weighted ℓ² in k, (1+|k|)^s).

## 2. Gluing

### 2.1 Lemma 96-G (block Schur/Neumann) [PROVED]

**Hypotheses.** A is invertible, and D is invertible with ‖D⁻¹‖ ≤ δ. Set

  a := ‖A⁻¹P‖_{B→C},  b := ‖D⁻¹Q‖_{C→B},  c := ‖D⁻¹N‖_{B→B},  α := ‖A⁻¹‖.

**Statement.** If c < 1 and μ := ab/(1 − c) < 1 (equivalently **ab + c < 1**), then L_cc^full is invertible and

| block | formula | bound |
|---|---|---|
| (L⁻¹)_cc | Σ_c⁻¹ = (I − A⁻¹P(D+N)⁻¹Q)⁻¹A⁻¹ | α/(1 − μ) |
| (L⁻¹)_bc | −(D+N)⁻¹QΣ_c⁻¹ | bα/((1−c)(1−μ)) |
| (L⁻¹)_cb | −(I − A⁻¹P(D+N)⁻¹Q)⁻¹A⁻¹P(D+N)⁻¹ | aδ/((1−c)(1−μ)) |
| (L⁻¹)_bb | (D+N)⁻¹ + (D+N)⁻¹QΣ_c⁻¹P(D+N)⁻¹ | δ/((1−c)(1−μ)) |

In the θ-scaled norm, ‖L⁻¹‖ ≤ max over rows of these (Lemma M of 63), with the cb entry × 1/θ and the bc entry × θ.

**Proof.**
1. (D+N) = D(I + D⁻¹N), and ‖D⁻¹N‖ ≤ c < 1. So by Neumann, ‖(D+N)⁻¹‖ ≤ δ/(1−c) and ‖(D+N)⁻¹Q‖ = ‖(I+D⁻¹N)⁻¹D⁻¹Q‖ ≤ b/(1−c).
2. The Schur complement is Σ_c = A − P(D+N)⁻¹Q = A(I − A⁻¹P(D+N)⁻¹Q), with ‖A⁻¹P(D+N)⁻¹Q‖ ≤ a·b/(1−c) = μ < 1. So Σ_c is invertible, and ‖Σ_c⁻¹‖ ≤ α/(1−μ).
3. The four entries are the standard block inverse. The bb bound is δ/(1−c)·(1 + μ/(1−μ)).
4. The necessity of ab + c < 1 for this route: it is the Perron condition ρ([[0, a],[b, c]]) < 1 (char. poly λ² − cλ − ab, root < 1 ⟺ 1 − c − ab > 0). ∎

### 2.2 Lemma 96-B (band constants from certinv outputs and ‖Ũ‖) [PROVED]

Let n_{kq} := ‖L_k⁻¹B_{kq}‖_w·w_k/w_q ≤ δ_k β_{kq}, where:
- δ_k is certinv2's bound (74 Lemma N, with Lrad);
- β_{kq} := ‖B(Ũ_{k−q})‖_w = max_i (|B_{kq}| w)_i / w_i is computed in interval arithmetic from the sparse coupling matrix (O(nnz), no inverse).

In the continuum, the same β satisfies β_{kq} ≤ C_B(w)·‖Ũ_{k−q}‖_{W^{1,∞}}, because B(U)v = U·∇v + v·∇U (in ω–ψ form, U·∇ω + u(ψ)·∇Ω_U).

Then:
- p = ∞: c ≤ max_{k∈B} Σ_{q∈B, q≠k} n_{kq}, and b ≤ max_{k∈B_bot} Σ_{q∈C_top} n_{kq};
- p = 2 (Schur test): c ≤ (max_k Σ_q n_{kq} · max_q Σ_k n_{kq})^{½}, and likewise for b;
- a ≤ ‖A⁻¹Π_{C_top}‖ · max_{q∈C_top} Σ_{k∈B_bot} ‖B_{qk}‖_w w_q/w_k.

‖A⁻¹Π_{C_top}‖ is certinv2 on the coupled core, with the input weight masked to C_top: w ↦ w·1_{C_top} in the majorant vector. This is a one-flag change to certinv2 that is **not implemented (OPEN)**. The crude substitute is α.

Proof: the block-matrix norm majorants (max-row-sum for ℓ^∞; Schur test for ℓ²) applied to the block-norm matrix, together with submultiplicativity of the ℓ^∞_w operator norm. ∎

With amplitude decay |Ũ_d| ≤ A₁ρ^{d−1}, we get c(k) ≤ 2δ_k C_B A₁ S(ρ), with S = (1−ρ²⁵)/(1−ρ).

### 2.3 Meeting 78's ε ≲ 3e-4 [PROVED form]

A usable approximate inverse is the order-m truncated Neumann series of 96-G:
- C_m = Σ_{j<m}(−E)^j diag(A⁻¹, D⁻¹), where E = [[0, A⁻¹P],[D⁻¹Q, D⁻¹N]], in the θ-norm with ‖E‖_θ ≤ q := min_θ max(a/θ, θb + c) < 1 iff ab + c < 1;
- it gives ε = ‖I − C_m L‖ ≤ q^m + ε_round.

For 78's threshold ε ≤ 3e-4 this needs **m ≥ 12 at q = ½, m ≥ 6 at q = ¼**. Alternatively, use A_core = L⁻¹ exactly (ε = ε_round), and bound Y₀ by the float product plus the 96-G bound times the float residual.

The 78 amplifications (A_c, A_t, A_g) then use κ_ct, β, λ_tc for L⁻¹, and these are inflated by at most 1/((1−c)(1−μ)).

## 3. The minimal K_low

**Condition.** K_low is the least K for which:
1. c(k) ≤ q_b for all k ∈ [K, K_E);
2. μ = ab/(1−c) ≤ q_b.

Condition 2 involves the coupled core inverse near its top. By 68 (the inverse blocks are flat for |k−q| ≤ 4 and then fall at the x̄ rate ρ), a ≈ β·[δ/(1−c) + α r^W], where:
- W is the number of core harmonics above the onset K_on ("buffer");
- r = max(ρ, c^{½}).

So **K_low = K_on(q_b) + W, with W = 4 + log(α/δ)/log(1/r)**.

**Measured (sandbox, exact continuation to k = 400; `kb_resolvent`).**

| k | 6 | 8 | 12 | 16 | 32 | 64 | 128 | 200 | 290 | 400 |
|---|---|---|---|---|---|---|---|---|---|---|
| ‖L_k⁻¹‖_X (N10) | 2.2e5 | 1.4e5 | 1.0e5 | 1.3e5 | 9.3e5 | 2.2e5 | 4.3e5 | 7.6e5 | 6.0e5 | 6.5e5 |
| 1/σ_min(L_k) (N10) | 4.2e3 | 2.5e3 | 1.8e3 | 2.5e3 | 1.3e4 | 4.9e3 | 1.6e4 | 3.2e4 | 5.0e4 | 6.9e4 |
| c_X(k), r₁ = 0.044 | 4.7e3 | 2.7e3 | 3.0e3 | 6.1e3 | 1.3e4 | 4.0e3 | 2.1e3 | 2.1e3 | 1.4e3 | 1.0e3 |
| c_ℓ²(k) | 39 | 25 | 25 | 46 | 108 | 36 | 30 | 47 | 55 | 63 |
| c_X(k), r₁ = 0.011 | | | 761 | | | 1.0e3 | | 525 | | 260 |

N16, k = 12: ‖L⁻¹‖_X = 1.6e5, c_X = 3.4e3, c_ℓ² = 38. **Resolution makes it worse, not better.**

Three conclusions:
- In both discrete norms **there is no perturbative onset up to k = 400 > K_E**. This extends 68 (k ≤ 16).
- The growth of 1/σ_min with k is at least partly the N10 grid failing to resolve the Stokes layer √(ν/kΩ) (0.015 at k = 400). It does not mean the true resolvent grows. But **certinv2 certifies exactly this discrete ℓ^∞_w quantity**, so the certified δ_k·β product cannot fall below 1.
- The coupling is linear in amplitude (c at r₁/4 is exactly ¼), so no plausible x̄ amplitude rescues it.

**Energy-norm proxy (`kb_onset`, the norm 59/85 use).** Assume δ_k = ‖L_k(Ū)⁻¹‖_{L²→E_k} ≤ √2/√(kΩ) (the mean-flow inverse certified in energy, 85 Lemma C) and β_d ≤ |Ũ_d|/√ν + |∇Ũ_d|/√(kΩ).

| C_osc (= 2A₁S(ρ)), G_osc | K_on (q_b = ½) | K_on (q_b = ¼) |
|---|---|---|
| 0.10, 1 | 17 | 48 |
| 0.25, 2 (59 main) | 63 | 205 |
| 0.50, 2 (pess.) | 181 | 672 |

As a function of decay at fixed |Ũ₁| = 0.1, K_on(q_b = ¼) is:
- ρ = 0.2: 205; 0.3: 260; 0.45: 402; 0.5: 479; 0.6: 723; 0.7: 1240;
- that is, **K_on ∝ S(ρ)² ≈ (1−ρ)⁻²**.

The buffer is W = 11–17 (ρ ≤ 0.5) and 22–30 (ρ = 0.6–0.7). Even in the energy norm, **K_low ≈ K_on + W is of the order of 59's K_E itself** (130–290). This is the same coercivity-vs-coupling balance as K_E, with C_U replaced by C_osc. So the band [K_low, K_E) is non-empty only if 85 keeps K_E on the full-U constant; if 85's Lemma C lowers K_E to ≈ K_on, the band is empty either way.

## 4. Cost (`kb_cost`, 56/74 model, 0.13 TF, v2 split, ρ_ref = 0.34, rad_mode both ×2)

**Per harmonic** (n_k = 1.82e6, s_k = n_k/Σp = 1210, E = 86): **153 h, RAM 100 GB (over the 55 GB cap), disk 141 GB.** 9b·n_G and 8m·b² dominate the RAM. It fits only with 56 §5.3 trims plus row-streaming (74 item 10; not implemented).

**Coupled core, dense in k** (n = K_low·n_k):

| K_low | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 16 | 25 |
|---|---|---|---|---|---|---|---|---|---|
| pod-h (×2) | 153 | 1.2e3 | 4.2e3 | 9.8e3 | 3.3e4 | 7.9e4 | 2.7e5 | 6.3e5 | 2.4e6 |
| RAM | 100 GB | 400 GB | 0.9 TB | 1.6 TB | 3.6 TB | 6.3 TB | 14 TB | 25 TB | 62 TB |

**Totals** (core + (K_E − K_low)·153 h):

| K_E | K_low = 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| 130 | 2.0e4 | 2.1e4 | 2.9e4 | 9.7e4 | 6.5e5 |
| 200 | 3.1e4 | 3.2e4 | 4.0e4 | 1.1e5 | 6.6e5 |
| 290 | 4.4e4 | 4.5e4 | 5.4e4 | 1.2e5 | 6.7e5 |

- **The affordable envelope is K_low ≤ 4: 2–5e4 pod-h, band-dominated.** Even that requires the per-harmonic RAM trims.
- K_low ≥ 8 is core-dominated (∝ K_low³) and above 1e5 pod-h.
- The §3 requirement is K_low ≳ K_on + W ≥ 60–400, which in the dense coupled model (∝ K_low³ from 2.4e6 at 25) is **≥ 3e7 pod-h. It does not fit.**

## 5. Minimal missing input

The split closes affordably **iff c(k) ≤ ½ for k ≥ 4**, i.e. iff δ_k·Σ_dβ_d ≤ ½ with a norm in which:
- (i) δ_k is certifiable per harmonic (certinv2 in that norm);
- (ii) δ_k decays like (kΩ)^{−½} or better.

The ℓ^∞_w / ℓ² coefficient norms fail (i)–(ii) by 1.5–4 orders of magnitude at every k ≤ 400. The energy norm satisfies (ii) analytically, but then K_on ≈ 60–670 ≫ 4. **So no norm available here makes the band split affordable.** Concretely, A1 part 2 needs one of the following:
1. **An energy-norm (Gram-weighted ℓ²) certinv2 variant** (δ_k = 1/σ_min(G^{½}L_kG^{−½}), certified), plus C_osc ≲ 0.02 so that K_on ≤ 4. The C_osc condition is implausible at Re = 65 (x̄ has |Ũ₁| ≈ 0.1).
2. Otherwise, **a middle-band scheme with cost linear in K and window W ≈ 20–70** (68 route a), priced at n_k = 1.82e6. Each window is a coupled core of W harmonics, so ≥ 2e6 pod-h per window by §4. That is dead at this n_k.
3. Otherwise, **the time-domain/Floquet architecture** (68 §5.3), where the coupling is local in time. Out of scope here.

## 6. Self-referee
1. **The continuation is exact**, not an interpolation: the kΩ-only dependence was checked in code and reproduced to 1e-17. It is still a sandbox operator: N10/N16, synthetic state, 68's X-proxy. The rising 1/σ_min at large k is plausibly under-resolution, so the ℓ² trend is not physics. But the flat, ≫ 1 c_X is what a certinv2-based band would face at any resolution tested.
2. **The coupling B was taken at k₀ = 6/7 and re-used at all k.** B(U_d) has no Ω or k dependence (it is the advection derivative; the fold term is excluded), so this is exact within one parity sector. The two parities differ by < 2×.
3. **The energy-norm model of §3 is analytic and optimistic**: δ_k = √2/√(kΩ) presumes the mean-flow resolvent is coercive in E_k (85's regime kΩ ≥ c̄*). If the certified value is larger, K_on grows. The buffer rule W = 4 + log(α/δ)/log(1/r) is fitted to 68's inverse decay, not proved. The proved statement is Lemma 96-G with a := ‖A⁻¹P‖ computed.
4. The cost model extrapolates 56's flop counts to n = 4.5e7 with the same radial chain (E ≤ 86). A coupled core would use a different elimination order, but no order changes the n²b scaling (68 §0(b)).
5. 85's K_E is not available, so it is parametrised. If 85 lowers K_E to ≈ K_on, the band is empty, the task reduces to "coupled core up to K_E", and the cost is the dense core at K_low = K_E (≥ 3e8 pod-h).
6. Nothing here is COMPUTED-RIGOROUS. Lemma 96-G / 96-B and the ε-truncation (§2.3) are PROVED.

**Proposed ledger line (not applied):** "96 BAND SPLIT: gluing Lemma 96-G (core exact / band per-harmonic Neumann / Schur, ab + c < 1, four explicit block bounds) and 96-B (constants from certinv δ_k and ‖B(Ũ)‖_w) PROVED; truncated-Neumann order m ≥ 12 meets 78's ε ≤ 3e-4. The exact kΩ-continuation of the sandbox L_k to k = 400 shows c_X = 1e3–1e4 and c_ℓ² = 25–110 at every k: no perturbative onset below K_E in certinv2's norm. Energy-proxy onset K_on = 63–670 ∝ (1−ρ)⁻². Cost at n_k = 1.82e6: 153 h and 100 GB per harmonic (over cap); dense core ∝ K_low³ (K_low = 4: 1e4 pod-h, 1.6 TB). Affordable only for K_low ≤ 4 (2–5e4 pod-h), which the onset forbids. A1 part 2 OPEN; missing input: energy-norm certinv plus K_on ≤ 4, or a time-domain architecture."
