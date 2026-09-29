# 97 — Tail split: can a different tail avoid global M = 603? (v22 item A2 part 2)

2026-09-28. Inputs read: ROUND_V22_CONTEXT, 80 (M-jump collapse, T_B = bubble/nodal complement), REFEREE 80–81 (caveat (i): an energy-orthogonal tail "not ruled out"), 62, 71, 75, 61, 91 §3.4 + REFEREE 91, gal/BASIS_SPEC. **02_LEAF_LEDGER.md and all other proof files are not edited.** Owned: `scripts/tailsplit_*.py`, this file.

Labels: PROVED, IND (float, indicative), OPEN.

**Scripts** (`scripts/`, float, `OMP_NUM_THREADS=1`, each run < 10 min except where noted):

| script | log | content |
|---|---|---|
| `tailsplit_core.py` | — | per-ψ-mode 1-D machinery, same basis as 80/gal (C² quintic-Hermite nodes + (1−s²)³ Jacobi bubbles + wall ψ″(1)); forms a = ‖Δu‖², b2_e = ‖∇u‖²_e = ‖D²ψ‖²_e, b0_e = ‖u‖²_e, b1 = ⟨∇u,∇v⟩; tails B / perp / perpP / hyb / Stokes-T_k |
| `tailsplit_small.py` | `tailsplit_small.log` | two elements [12,20,28], p = 32, M = (300,300), (100,300), (300,100) |
| `tailsplit_layout.py`, `tailsplit_layout_defs.py` | `tailsplit_L71r.log`, `_L71f.log`, `_L71f_fill.log`, `_L80f.log`, `_L80f_fill.log`, `_L80g.log` (baseline, 2 modes), `_L71f_Lt24.log`, `_L71r_Lt24.log` | real layouts, all critical modes m ∈ {M_e, M_e+1} ∪ fill |
| `tailsplit_leak.py`, `tailsplit_diag.py` | `tailsplit_leak_wall.log`, `tailsplit_leak_28.log`, `tailsplit_diag_231.log` | the leakage at target drops and its fix |
| `tailsplit_sigct.py` | `tailsplit_sigct_L71f.log` | σ_ct(k) for B / perp / Stokes-T_k; angle and Poincaré of T_k; Leray-corrected perp |

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | Energy-orthogonal tail T⊥ := {u : ⟨Δu, Δy⟩ = 0 ∀y ∈ J} (or ⟨PΔu, PΔy⟩, 72's pairing) with **ring-variable M_e** | sin²∠(J, T⊥) = 1 **by construction**, for every layout and every M-jump. 62's identity Re⟨Σu,u⟩ = Re⟨Lx,x⟩ (62 R2, "OPEN with teeth" for oblique tails) holds exactly again | PROVED (definition) |
| 2 | Poincaré / Level 2 on T⊥, naive ring layout (71 elements, M_e = ⌈b_e·target_e⌉) | **fails at target drops**: S0 = 4.32, S2 = 1.21 (m = 92, drop at r = 1.5); S0 = 1.90 (m = 219, drop at r = 28). Mechanism: an unclamped T⊥ function of the low-M element leaks into the high-target neighbour | IND |
| 3 | **Drop fix**: at every node where the zone target falls outward, M_low ≥ 0.6·M_high; node rule "max" | all critical modes: **max S2 = 0.939, max S0 = 0.887**, equal to T_B's own values on the same elements (0.939 / 0.887) and ≤ 1. Lt 16 → 24 identical | IND |
| 4 | Recommended layout **L80f**: 80's 28 element nodes, radial p from the zone targets only (80's μ-rule dropped), M_e = ⌈b_e·target_e⌉ + drop fix | sin² = 1, S2 ≤ 0.939, S0 ≤ 0.887; **n = 3.64e5 per harmonic (×0.20 vs 1.82e6)**, Σp = 563. Alternative L71f (71's elements, p = 69 uncertified on [4,28]): n = 4.30e5 (×0.24) | IND |
| 5 | Element-wise variable M with local ("mortar patch") orthogonalisation (hyb) | cures the jump nodes but keeps T_B's μ-angle elsewhere: **sin²_min = 0.32 (L71f), 0.57 (L80f)**. Same Poincaré as T⊥. Dominated by T⊥ | IND |
| 6 | Stokes-orthogonal T_k (91 §3.4) | σ_ct = 0 (≤ 4e-11, exact in exact arithmetic), but T_k is oblique in the energy: **sin² = 0.69 / 0.39 / 0.24 at k = 25 / 130 / 290**. Not recommended | IND |
| 7 | σ_ct(k) (A-pairing ratio, sampled m) | T_B: 0.24 / 1.24 / **2.76** at k = 25 / 130 / 290. **T⊥: 0.061 / 0.32 / 0.70** (ν-part identically 0; the ikΩ⟨∇u,∇y⟩ part remains, ∝ k). Not 0 | IND |
| 8 | Rigorous Poincaré/Level-2 for T⊥ at modes m ≤ 603 | **OPEN.** 61 P2 (element-local bubbles) and 71 T6 (clamped runs) do not transfer. For m > max M_e = 603, T⊥ = everything and 71 T1 applies unchanged. Route and minimal input in §4 | OPEN |

**Headline.** Yes: the global M = 603 is an artefact of the hierarchical complement T_B. With the energy-orthogonal complement, ring-variable M is admissible (sin² = 1, g = 69.8 instead of 94.6), provided M does not drop by more than ×0.6 across a node where the target drops. Per-harmonic n goes from **1.82e6 to 3.64e5**. The price is rigour: the tail Poincaré constants become per-mode constrained eigenvalues (IND here, same values as T_B), with no element-local proof.

## 1. The three alternatives and the model

### 1.1 Model (exact per mode)
All four forms split over ψ-modes m with no cross terms (61 P4), so every quantity below is a per-mode 1-D problem on the true layout. This is not a model reduction. Rich space V = J ⊕ T_B truncated at bubble degree p_e + Lt (Lt = 16; 24 checks). Everything is done in the a-orthonormal coordinates y = Rc (QR of the a-rows), as in 80.

- **S2** := sup_T Σ_e t_e²‖∇u‖²_e / ‖Δu‖², t_e = zone target (175.3 / 36.01 / 17.64 / 6.03). This is 71's G_sym form; S2 ≤ 1 ⇔ the level-2 target is met in 71's weighted-global sense.
- **S0** := sup_T Σ_e t_e⁴‖u‖²_e / ‖Δu‖². This is 71 §2's G_full form (Σ G_f‖u‖_e‖Δu‖_e ≤ (Σ G_f²‖u‖²_e)^{½}‖Δu‖); S0 ≤ 1 ⇔ met.
- A sup over the truncated T⊥ ∩ V is a **lower** bound on the true sup (T⊥ ∩ V ⊂ T⊥). Lt 16 → 24 changes nothing to 3 digits at the binders (L71f m = 159, 495; L71r m = 92, 219).

### 1.2 Tails
- **B** (80): T_B = bubbles > p_e, all functions of mode m on elements with m > M_e, nodal functions outside J (54 rule "max").
- **perp**: T⊥ = a-orthogonal complement of J. J is the same core as for B (same M_e, same node rule), so **the certified core, certinv and x̄ are unchanged**; only the tail changes.
- **hyb** (element-wise M with overlap/mortar): T_B, but every T_B function touching an element adjacent to a jump node is a-orthogonalised against the J functions touching those elements. It is local and exactly ⊥ J at the jumps.
- **Stokes T_k** (91): {u : ν a(u,y) + ikΩ b1(u,y) = 0 ∀y ∈ J}, Ω = 0.438, ν = 2/65.

### 1.3 The Leray pairing (72's −PΔ)
For u = ∇^⊥ψ, Δu = ∇^⊥φ with φ = Δψ. The gradient part of its Helmholtz split is ∇q with q harmonic and ∂_r q = ±(im/r)φ on r = 1, 100. Per mode, **‖PΔu‖² = ‖Δu‖² − m·coth(m ln 100)·|ψ″(1)|²** [PROVED: q = αr^m + βr^{−m} with q′(100) = 0 because φ(100) = 0 (R-100); only the wall ψ″(1) function has φ(1) ≠ 0]. So "orthogonal in 72's pairing" is a rank-one change of a. `perpP` implements it: λ_min(a_P/a) = 0.66, and **S2, S0 and sin² are identical to 3 digits** to perp (log). The construction works in whichever pairing 72 fixes.

## 2. Results

### 2.1 Small model (`tailsplit_small.log`): [12,20,28], p = 32 (targets not met here; this is a mechanism test)

| M | m | B: sin² / S2 / S0 | perp: sin² / S2 / S0 | Λ_e on low-M element: B / perp |
|---|---|---|---|---|
| (300,300) | 101 | 0.79 / 3.42 / 12.0 | 1 / 3.31 / 11.2 | 10.6 / 10.8 |
| (100,300) | 101 | **1.7e-4** / 9.94 / 99.8 | 1 / 8.75 / 77.9 | 5.6 / 6.1 (angular m/b = 5.05) |
| (100,300) | 300 | 7.4e-7 / 1.40 / 1.98 | 1 / 1.33 / 1.79 | 15.7 / 16.4 |
| (300,100) | 101 | 9.1e-4 / 19.5 / 384 | 1 / 19.1 / 371 | 4.0 / 4.0 (m/b = 3.6) |

- The B collapse of 80 is reproduced exactly (1.68e-4).
- T⊥ has sin² = 1 and its Poincaré constants are **never worse than T_B's** here. The unresolved element gets the angular constant ≈ m/b_e, which is exactly what ring-variable M is sized for.

### 2.2 71 ring layout (`tailsplit_L71r.log`; n = 4.22e5)

| m | B sin² | perp S2 / S0 | binder |
|---|---|---|---|
| 0 | 0.93 | 0.928 / 0.876 | [20,28] |
| 92 (= M[1.5,2.5]+1) | 1.2e-4 | **1.210 / 4.317** | [1, 1.5]: Λ₂/t = 0.971, Λ₀/t = 0.696 |
| 219 (= M[28,36]+1) | 1.1e-7 | 0.972 / **1.900** | [20,28]: Λ₀/t = 0.865 |
| 267 | 4.1e-8 | 0.887 / 1.171 | [1,1.5] (secondary: the r = 28 drop) |
| all others | ≤ 1e-4 | ≤ 0.94 / ≤ 0.89 | — |

Maxima: B sin² 1e-8; **perp sin² = 1**, S2 1.21, S0 4.32; hyb sin² ≥ 0.52, same S2/S0 as perp.

### 2.3 Leakage at target drops, and the fix (`tailsplit_leak_*.log`, `tailsplit_diag_231.log`)
- **Mechanism.** For M_low < m ≤ M_high, the low element's T⊥ functions are not clamped at the node (71 T6's clamping is what T_B had). Being ⊥ J forces a J-shaped correction into the high-M neighbour. When that neighbour has the **higher target** (r = 1.5: 175.3 vs 36.0; r = 28: 17.64 vs 6.03), the t_e⁴ weight amplifies it. At same-target jumps (e.g. 158 → 80 at 1.83 in L80f) there is no amplification.
- **Node rule.** "min" (J clamped at the jump) is much worse: S0 = 30.0 at m = 92 and 12.1 at m = 219. Keep 54's "max".
- **Raising M_low:**

| drop | M_low | worst S2 / S0 (sampled m ∈ (M_low, M_high]) | Δn |
|---|---|---|---|
| r = 1.5 | 91 (ring) | 1.21 / 4.32 | — |
| | 140 | 0.84 / 1.02 | +0.6% |
| | 200 | 0.89 / 0.59 (the 1.57 at m = 231 is the r = 28 drop, per diag) | +1.2% |
| r = 28 | 218 (ring) | 0.97 / 1.90 | — |
| | 300 | 0.70 / 0.82 | +1.3% |

- **Rule adopted:** M_low ≥ ⌈0.6·M_high⌉ at every target-drop node (`drop_fix`, frac = 0.6).

### 2.4 Fixed layouts

| layout | elements / Σp | M_e | n = Σp_e(2M_e+1) | min sin² perp | max S2 | max S0 | hyb min sin² |
|---|---|---|---|---|---|---|---|
| 80 §3.4, global M (baseline, `_L80g`, m = 0, 151) | 28 / 1504 | 603 | 1.82e6 | 0.738 (80, B) | 0.65 | 0.46 | — |
| **L71f** (71 elements) | 15 / 599 | 263,158,145,212,353,494,297,266,…,603 | 4.30e5 | **1** | 0.939 | 0.887 | 0.32 |
| **L80f** (80 nodes, target p) | 28 / 563 | 201,230,263,158,80,98,…,494,297,251,…,603 | **3.64e5** | **1** | 0.939 | 0.887 | 0.57 |
| T_B on L71r (reference) | 15 / 599 | ring | 4.22e5 | 1e-8 | 0.939 | 0.887 | — |

- L71f: every m ∈ {M_e, M_e+1} plus 10 fill values. L80f: 21 modes (all zones, both sides of every drop).
- The maxima 0.939 / 0.887 sit at m = 495 on the element just inside r = 28, where Λ_θ = 495/28 = 17.68 ≈ 17.64. That is the target line by construction, and it is identical for T_B.
- L80f's p (9–44) are all ≤ 48. C_P is taken conservatively from the largest tabulated p ≤ p_e. L71f's p = 69 on [4,28] is uncertified (71 T5), so **L80f is preferred**.

### 2.5 Stokes T_k and σ_ct (`tailsplit_sigct_L71f.log`; m ∈ {0,159,300,603})

| k | σ_ct B | σ_ct perp | σ_ct T_k | sin²(J,T_k) | T_k S2 / S0 |
|---|---|---|---|---|---|
| 1 | 0.032 | 0.0024 | 1e-13 | 0.994 | ≤ 0.93 / 0.88 |
| 25 | 0.24 | 0.061 | 2e-12 | 0.64 | ≤ 0.92 / 0.88 |
| 130 | 1.24 | 0.32 | 1e-11 | 0.32 | ≤ 0.89 / 0.87 |
| 290 | 2.76 | 0.70 | 4e-11 | **0.24** | ≤ 0.89 / 0.91 |

σ_ct is the max over the sampled m, as a ratio in the A-pairing (a-norms). The crude 91 bound is 3.39.

## 3. Cost
- Per harmonic: **n = 3.64e5 (L80f) vs 1.82e6 (80): ×0.20.** The radial Σp drops 1504 → 563 because the μ-rule existed only for sin² under T_B. Angular: Σ_e(2M_e+1) is weighted toward the far ring, where M_e ≈ 100·6.03 is unavoidable.
- Under 55 row 6's linear structured-certinv model (nnzLU ≈ 1.22e4·n), memory and time scale ×0.20. This is still above one 60 GB job (n = 1e5 ⇒ 44 GB), so the 55/56 cost rerun remains OPEN, now at n = 3.64e5. Per-element angular blocks shrink as well (smaller M_e), which helps condensation superlinearly (not quantified).
- The T⊥ projector is never assembled in the certified matrix. It enters only through tail constants (§4) and through Y_T = ‖(I−Q)F(x̄)‖ with Q the a-orthogonal projector, which is a per-mode banded solve.

## 4. Level 2 (71) and Poincaré (61) on T⊥: what holds, what is open
- **m > max_e M_e = 603:** J_m = ∅, so T⊥_m = everything. 71 T1 applies verbatim [PROVED].
- **m ≤ 603:** T⊥_m is a codimension-dim J_m constrained subspace of H²₀-type functions. The pieces break down as follows:
  - 61 P2 (element-local bubble Poincaré) and 71 T6 (clamped runs) do **not** apply: 61 P6 already warned J^⊥ ≠ T_B.
  - The needed quantity is exactly S2(m), S0(m) ≤ target, which is a largest-eigenvalue bound for a/B_w on T⊥_m. Values are in §2.4 (IND; Rayleigh–Ritz gives lower bounds on S).
- **Rigorous route (minimal missing input):** a per-mode lower bound on λ₁(a/B_w | T⊥_m), for 604 modes and 2 weights. The tools are:
  - (i) **Interlacing:** T⊥_m ⊂ H_m ⊂ ⊕_e H³(e) (broken), so λ_j(T⊥) ≥ λ_j(broken). The broken problem is element-local, a 61-P1-type fmpq/arb computation with a 4-dim kernel {r^{±m}, r^{2±m}} per element. This supplies Lehmann's gap parameter ρ.
  - (ii) **Lehmann–Goerisch** on T⊥ ∩ V with that ρ. The Goerisch representation of B_w(u,·) as ⟨ŵ, ∇Δψ_·⟩ needs one IBP per element, with node terms from the piecewise weights.
  
  Size: matrices ≈ nc ≤ 2e3 per mode. This is a pod arb job, not a sandbox one. Until it is done, Q (71 T5) on T⊥ is IND.
- **Radial targets:** met, with S2 ≤ 0.94 including the modes ≤ M_e where only the radial bubbles resolve. So the Q budget (0.188) is unchanged relative to T_B-at-targets. S2 = 0.939 corresponds to Q ≈ T_B's.

## 5. Consequences elsewhere (for owners; not edited)

| doc | change if T⊥ is adopted |
|---|---|
| 80 §2.3/§3 | The collapse is specific to T_B, which answers REFEREE 80 caveat (i). The global M = 603 and the μ-rule become unnecessary; the 80 §3.4 layout is replaced by L80f (§2.4) |
| 62 | T = (ΔJ)^⊥ was 62's original setting: lemma (a) / R2 identity exact; viscous Schur factor 1 |
| 75 | g = ‖T‖/sin² = 69.8 (from 94.6), −26%; ε-threshold 0.85/(1+κ_ct gβ) improves accordingly |
| 91 | σ_ct (A-pairing) ≤ 0.70 at k = 290, 0.32 at k = 130, vs T_B 2.76 / 1.24 and the crude 3.39. **The claim "Stokes-orthogonal tail ⇒ σ_ct = 0" holds only for T_k,** which costs sin² 0.24 at k = 290; not worth it. REFEREE-91's L²-vs-Y_S mismatch is untouched: these are A-pairing numbers, and an L²-datum σ_ct is not computed here |
| 71 T5/T6, 61 P6 | T6's clamping is replaced by the §4 per-mode eigenvalue certificate (OPEN) |
| BASIS_SPEC §1–2 | M_e rule revived: M_e = ⌈b_e t_e⌉ with drop fix, node rule max, and wall M_w = 263 (L80f wall elements 201/230/263). Tail = a- (or a_P-)orthogonal complement |
| 80 §1.4 route P / 77 | Unchanged in form. **Risk:** J is ×5 smaller, so Y_T = ‖(I−Q)F(x̄_G)‖ ≤ 9.9e-12 (or 82's 2.6e-12) is more exposed, especially in the far ring at k ≈ 25. Measure it on L80f before adopting |
| 55/56 | Rerun at n = 3.64e5 |

## 6. Status table

| item | status | evidence |
|---|---|---|
| A2-2(a) energy/Stokes(Leray)-orthogonal tail avoids global M | REDUCED | sin² = 1 PROVED; Poincaré/Level-2 IND (S2 ≤ 0.939, S0 ≤ 0.887 on L71f, L80f; Lt-converged); rigorous per-mode certificate OPEN (§4) |
| A2-2(b) element-wise variable M with overlap/mortar (hyb) | CLOSED (negative) | sin²_min 0.32–0.57 (IND); dominated by (a) |
| A2-2(c) M graded by radius + orthogonal complement | REDUCED (= (a) on L80f) | requires drop fix M_low ≥ 0.6 M_high at target drops (IND); n = 3.64e5 |
| Stokes-orthogonal T_k (91 lever) | CLOSED (not recommended) | σ_ct = 0 but sin² 0.24 at k = 290 (IND) |
| σ_ct under T⊥ | REDUCED | ≤ 0.70 (k = 290), A-pairing, sampled m (IND); L²-datum version OPEN (REFEREE 91) |
| Cost | REDUCED | n 1.82e6 → 3.64e5 (×0.20); 55/56 rerun OPEN |
| Leray pairing | CLOSED | rank-one formula PROVED (§1.3); no numerical effect |

## 7. Self-referee (adversarial)
- **R1. "sin² = 1 is trivial; is anything gained?"** Yes. The cost has moved into the tail Poincaré constants, as REFEREE 80 predicted, and those were computed. They come out equal to T_B's after the drop fix, and are not larger. The saving (×5 in n) is real only if §4's certificate succeeds; until then Q on T⊥ is IND.
- **R2. Direction of the numbers.** The S values are sups over T⊥ ∩ V, i.e. lower bounds on the true sups. The concern would be a large-S direction outside V. Lt 16 → 24 changes nothing at the binders, and the high bubbles have tiny B/a, so a hidden direction would need content at very high degree with O(1) weighted L². That is implausible, but it is not excluded, and it is exactly what §4's Lehmann step must rule out.
- **R3. m-sampling.** L71f: every M_e, M_e+1 plus 10 fill values; L80f: 21 modes. The leakage maxima sit at m = M_low+1 in the drop sweeps (monotone in `tailsplit_leak`), and all such m were sampled. Not every m ≤ 603 is checked, and the certificate must be.
- **R4. Targets are zone step functions.** The drop fix's 0.6 is calibrated on the two big drops (1.5, 28). At r = 4 the target drops but M rises (b grows), and it is covered by drop_fix anyway (L80f 145 → 87). A smoother G-profile target would make the fix automatic.
- **R5. A-pairing vs ‖Δu‖.** Everything uses a = ‖Δu‖². The −PΔ version differs by a rank-one wall term (§1.3), which was checked numerically; 80 S6 applies likewise. σ_ct uses a for ‖A·‖.
- **R6. Transport coupling.** κ_ct, λ_tc and the (b)-form of 62 are not recomputed. With ring-variable M, the core projector is still diagonal in m, so 62 §1.2's "commuting part" is unchanged. The non-commuting part uses the same Poincaré constants as before (≈ equal).
- **R7. hyb** (patch orthogonalisation) would keep locality. Its lower sin² is the μ-effect of T_B on non-patch elements, since L80f's p are at target, not at the μ-rule. Combining hyb with 80's μ-rule would restore sin² ≈ 0.74 but reinstate Σp = 1504, which is the thing to be avoided.
- **R8. Not measured here:** Y_T at the smaller J (§5), and x̄ on L80f.

## 8. Proposed ledger line (02 not edited)
> 97 tail split: global M = 603 is an artefact of the hierarchical complement T_B. With T⊥ = energy- (or Leray a_P-, rank-one wall correction PROVED) orthogonal complement of the unchanged core J, ring-variable M has sin² = 1 (PROVED); 62's identity is exact; g = 69.8. Poincaré/Level-2 on T⊥ (IND, lower-bound Ritz, Lt-converged): the naive ring layout leaks at target drops (S0 = 4.3 at m = 92, 1.9 at m = 219). FIX: M_low ≥ 0.6·M_high at drops (node rule max) → S2 ≤ 0.939, S0 ≤ 0.887 (= T_B's values). Layout L80f (80 nodes, p at targets, Σp = 563): n = 3.64e5/harmonic (×0.20 vs 1.82e6). hyb/mortar: sin² ≥ 0.32 only, rejected. Stokes-orth T_k: σ_ct = 0 but sin² = 0.24 at k = 290, rejected. σ_ct(T⊥) ≤ 0.70 (k = 290, A-pairing), not 0. OPEN: per-mode rigorous λ₁(a/B_w | T⊥) (interlacing + Lehmann–Goerisch, pod arb); Y_T on the smaller J; 55/56 at n = 3.64e5.
