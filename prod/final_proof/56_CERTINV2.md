# 56 — certinv2: structured, memory-lean certified inverse bounds (`scripts/certinv2.py`)

2026-09-28. This answers the top risk from REFEREE_LOG "referee of 45–46" (46 verdict 3 REJECTED) and 02 v15: under the 71 GB cap, certinv (38) needs ≈ 530 GB and 150–190 h per harmonic at n ≈ 1.2e6, which is 1.5e4–3.6e4 pod-h.
- Inputs: 38 (certinv), 46, 47, 26 (Fix(S)), 34 (spec_core_se / PcHarmSE).
- **02_LEAF_LEDGER.md was not edited.** No other proof file was edited.
- New files:
  - `scripts/certinv2.py`
  - logs `cert/certinv2_{synth,arb,se,fixs,scale,scale2,refine}.log`
- Labels are PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN, as in 15/46/47.

## 0. Result and status

certinv2 certifies the same quantity as certinv: ‖L*⁻¹‖_w in the weighted row-sum norm, for an exact operator L* enclosed by L ± Lrad. It rests on the same rounding model: round-to-nearest double, γ_k bounds valid for any summation order, nonnegative sums inflated.

How it works:
- It exploits the radial spectral-element structure of the harmonic blocks: element interiors do not couple, and the interfaces form a chain.
- It never forms or stores an n × n object.
- Rigour comes from two componentwise lemmas: a left residual on the element blocks and a right residual on the interface Schur complement. Exact residual identities chain them together.
- The float factorisations are untrusted.
- The Fix(S) reduction is a separate, exact lemma.

What it does not do: at full tightness it still evaluates every row sum, so its flops stay ∝ n²·b (b = interface block). The gain comes from:
- BLAS-3 structure;
- Fix(S) (n/2);
- memory O(n_e² + m b² + b·n_G) instead of O(n·fill);
- skipping exact far-pair products on the 60–97% of rows whose cheap bound already sits below the running maximum.

| # | item | result | label |
|---|---|---|---|
| 1 | Theorem 1 (structured bound): Lemma V (left), Lemma R (right), residual identities, block inverse | §2 | **PROVED** |
| 2 | Lemma F (Fix(S) reduction is norm-exact for S-invariant w) | §3 | **PROVED** (needs L* S-equivariant: 26 §2 continuum PROVED; discrete block equivariant to 3.2e-12 abs on \|B\| ≤ 8.8e3, i.e. rounding) |
| 3 | Implementation = Theorem 1 (every float quantity untrusted; interface rows hash-checked across passes) | `certinv2.py` | prototype; self-refereed §7 |
| 4 | Rigour vs arb (exact ball inverse, n = 204, Péclet 0.6) | bound/exact − 1 = **9.7e-14**; enclosure holds | **COMPUTED-RIGOROUS** |
| 5 | Tightness vs certinv, synthetic chains (n ≤ 1650, Péclet up to 0.9, ±Lrad) | **×1.00000** at every `near` | COMPUTED-RIGOROUS |
| 6 | Tightness vs certinv, **real PcHarmSE blocks** (Fix(S), realified, E = 6, n ≈ 3.5e3), k = 1, 2, w = 1 and random w | **×1.0000–1.0005** | COMPUTED-RIGOROUS |
| 7 | same, k = 0 (‖B₀⁻¹‖ = 4.5e6, ill-conditioned) | **×1.53** (w = 1), ×1.52 (random w); rigorous but loose | COMPUTED-RIGOROUS; tightening OPEN (§7 R3) |
| 8 | Fix(S): reduced block n = 1008 vs full n = 1904 | ‖(B\|Fix)⁻¹‖ = 1.70e4 vs ‖B⁻¹‖ = 4.28e4 (restriction 2.5× smaller); certinv2 on the reduced block ×1.00000 | COMPUTED-RIGOROUS |
| 9 | Memory scaling, synthetic, n = 1.7e3 → 5.6e4 | peak RSS **0.10 → 0.57 GB** (dense certinv would need 52n² B = 165 GB at 5.6e4); time 0.6 → 82 s, 1 core | COMPUTED (measured) |
| 10 | Cost at the realistic energy block (47 sectors, ring-variable n = 7.5e5 → **3.75e5 after Fix(S)**) | **≈ 2.9–4.8 h per harmonic, 25 GB RAM, 23 GB disk** at the given 0.13 TF | INDICATIVE (flop model, unvalidated at pod scale) |
| 11 | Energy-tail campaign K_E = 98 / 156 / 190 | **≈ 3e2–9e2 pod-h** (≈ 12–38 pod-days), against the referee's 1.5e4–3.6e4 | INDICATIVE |
| 12 | Uniform Np = 779 (n = 1.22e6 → 6.1e5) | model minimum 59 GB (> 55): needs the memory trims of §5.3; then ≈ 15–23 h/harm, or 1.5e3–4.4e3 pod-h | INDICATIVE / OPEN |
| 13 | Element-parallel execution; complex arithmetic (≈ ×2); pod-scale validation run | not implemented | OPEN |

## 1. What changes relative to 38

The three items from the 46 referee:
- **(i) memory-lean: DONE.** No |L| or transposes, no n² storage. Q̃ and ρ_W live on disk (`--store`).
- **(ii) certification cheaper than all n² entries: PARTIAL, honestly.**
  - Rigour needs only componentwise *vector* bounds, and the radius terms cost O(n·n_e + m b² + n_G b) with no n² term.
  - The *value* of ‖L⁻¹‖_w is still a max over all rows of exact row sums. On the real blocks, the Green's function barely decays across radial elements (§4.3: the cheap far-pair bound is 1.5–8× loose), so the exact far-pair products are needed. These are n²·2b flops times the refined fraction ρ, where ρ = 0.34 was measured on the 12-element SE block.
  - The triangle-inequality shortcut (`near` pairs exact, the rest via |W||G̃Q|) is kept only as a *filter*.
- **(iii) Fix(S): DONE** (§3). Halving n cuts every cost term by ×4–8.

## 2. The certification theorem

**Setting.** L*, L, Lrad ∈ ℝ^{n×n} with |L* − L| ≤ Lrad, and w > 0. The index set is I₀ ∪ … ∪ I_{E−1} ∪ G, with G = G₀ ∪ … ∪ G_{m−1}. Assume:
- (S1) L*[I_e, I_f] = 0 for e ≠ f;
- (S2) L*[G_i, G_j] = 0 for |i − j| > 1;
- (S3) element e couples only to a set Tb(e) of chain-adjacent interface blocks.

The code asserts (S1)–(S3) on the sparsity of both L and Lrad, so they hold for L*.

Write D_e = L*[I_e, I_e], C_e = L*[I_e, G], R_e = L*[G, I_e], Γ = L*[G, G]. W_e = D_e⁻¹C_e, Q_e = R_e D_e⁻¹, S* = Γ − Σ_e R_e W_e, H = S*⁻¹.

**Lemma V (left residual, componentwise).** Let M, Z be k × k, Ē ≥ |I − ZM| entrywise, u ≥ 0, g > 0 with g ≥ |Z|u, and δ = max_i (Ēg)_i/g_i < 1. Then M is invertible and |M⁻¹|u ≤ g/(1 − δ).

*Proof.* ‖I − ZM‖_g ≤ ‖Ē‖_g = δ < 1 in the g-weighted ∞-norm, so ZM, and hence M, is invertible. M⁻¹ = Z + (I − ZM)M⁻¹ gives y := |M⁻¹|u ≤ |Z|u + Ēy. Therefore ‖y‖_g ≤ 1 + δ‖y‖_g, and y ≤ ‖y‖_g·g ≤ g/(1 − δ). ∎

**Lemma R (right residual).** Let u > 0, F_u ≥ |I − MZ|u, and c = max_i (F_u)_i/u_i < 1. Then M is invertible, and:
- |M⁻¹|u ≤ |Z|u/(1 − c);
- |M⁻¹ − Z|u ≤ |Z|F_u/(1 − c);
- for any matrix X̃ with X := X̃ + Y(M⁻¹ − Z), |Y(M⁻¹ − Z)|u ≤ |Y Z| F_u/(1 − c) whenever Y M⁻¹ − Y Z = (Y M⁻¹)(I − MZ).

*Proof.* ‖I − MZ‖_u ≤ c < 1, so MZ and M are invertible. M⁻¹ = Z + M⁻¹(I − MZ) gives |M⁻¹|u ≤ |Z|u + |M⁻¹|F_u ≤ |Z|u + c|M⁻¹|u. For the difference, r := |M⁻¹ − Z|u = |M⁻¹(I − MZ)|u ≤ |M⁻¹|F_u ≤ |Z|F_u + |M⁻¹ − Z|F_u ≤ |Z|F_u + c·r, using F_u ≤ c·u componentwise and monotonicity. The third bullet is the same argument with Y in front. ∎

**Residual identities** (exact; every float object is arbitrary):
- D⁻¹ − Z = E_D D⁻¹, where E_D = I − Z D*;
- W − W̃ = D⁻¹ρ_W, where ρ_W = C* − D*W̃;
- Q − Q̃ = ρ_Q D⁻¹, where ρ_Q = R* − Q̃D*;
- R*W* − RW̃ = Q*ρ_W + (R* − R)W̃. This keeps the sign structure: no |R||D⁻¹| product. That product made the first prototype fail with δ_S = 7.6 on real blocks.
- H − G̃ = H F_S, where F_S = I − S*G̃.

Each residual is enclosed as |fl(residual)| + 2γ_k|·||·| + (Lrad terms). The enclosures are ρ̄_W, ρ̄_Q, Ē_D, and F_v ≥ |F_S|v.

**Theorem 1.** Suppose:
- Lemma V holds on every D_e with u = w_e, giving y_e ≥ |D_e⁻¹|w_e, and with u = a_e := ρ̄_W w_G, giving yA_e;
- Lemma R holds on S* with u = v := w_G + Σ_f scatter((|Q̃_f| + |ΔQ_f|)w_f), giving x ≥ |H|v and c_F < 1.

Then L* is invertible and |L*⁻¹|w ≤ T componentwise, where:

- **G rows (block i):** T = Σ_f |G̃_i Q̃_f| w_f + |G̃_i|(w_G + dq) + |G̃_i|F_v/(1 − c_F), plus float-product errors.
  - dq := Σ_f scatter(ρ̄_Q y_f) ≥ Σ_f |Q_f − Q̃_f| w_f.
- **Rows I_e:** T = |Z_e + X̃Q̃_e|w_e + Σ_{f≠e} |X̃ Q̃_f|w_f + |X̃|w_G + [Ē_D y_e + |X̃|dq + max(x/w_G)|_{G_e}·yA_e + |X̃|F_v/(1 − c_F)], plus float-product errors.
  - X̃ = W̃_e G̃[G_e, :] is the exact product of floats.
  - In code, |X̃|u ≤ |fl(X̃)|u + 2γ|W̃||G̃|u.
  - Σ_{f≠e} |X̃Q̃_f|w_f is evaluated exactly on every row that could attain the maximum (§4).

Hence ‖L*⁻¹‖_w ≤ max_r T_r/w_r.

*Proof.*
1. Block elimination. D is invertible (Lemma V) and S* is invertible (Lemma R), so L* is invertible. The rows are [δ_ef D_e⁻¹ + W_e H Q_f, −W_e H] and [−H Q_f, H].
2. Split into float parts and perturbations:
   - X := W_e H_{e·} = X̃ + (W − W̃)H_{e·} + W̃(H − G̃)_{e·};
   - Q_f = Q̃_f + ΔQ_f;
   - D⁻¹ = Z + ΔZ.
3. Every perturbation is multiplied by a nonnegative vector bounded by v, or by w_e. The bounds are:
   - |ΔZ|w_e ≤ Ē_D y_e;
   - |ΔQ_f|w_f ≤ ρ̄_Q y_f;
   - |W − W̃||H_{e·}|v ≤ |D⁻¹|ρ̄_W x_{G_e} ≤ max(x/w_G)·yA_e;
   - |W̃(H − G̃)_{e·}|v ≤ |X̃|F_v/(1 − c_F). This is the third bullet of Lemma R with Y = W̃ restricted to rows G_e: W̃(H − G̃)_{e·} = (W̃H_{e·})F_S.
4. For the G rows, |H − G̃|v ≤ |G̃|F_v/(1 − c_F).
5. F_v encloses |I − S̃G̃|v + 2γ|S̃||G̃|v + |(S* − S̃)G̃|v, and |(S* − S̃)G̃|v ≤ Srad·|G̃|v + Σ_e |Q*_e|(ρ̄_W,e |G̃_{e·}|v). The last term is evaluated with the stored ρ̄_W and |Q*| ≤ |Q̃| + ρ̄_Q|D⁻¹|. ∎

Remarks:
- The float factorisation only has to make δ_D < 1 and c_F < 1. Its accuracy governs tightness, never validity.
- The interface rows G̃ must be ONE matrix across passes. Each row block's SHA1 is recorded at first computation and re-checked; the job aborts on mismatch. SuperLU (the default `CERTINV2_ROWS=lu`) is single-threaded and reproducible.

## 3. Fix(S) reduction (Lemma F) [PROVED]

Let P x = s ⊙ x[π] be a signed involutive permutation with P L* P = L*. Fix(P) is parametrised by one representative j per orbit, with x_{π(j)} = s_j x_j; fixed points with s_j = −1 are dropped.

Define L₊[i, c] = L[i, j_c] + s_{j_c} L[i, π(j_c)] for representative rows i. If w is P-invariant, then ‖x‖_w = ‖x_reps‖_w on Fix(P) and L*|Fix in these coordinates is L*₊, so ‖(L*|Fix)⁻¹‖_w = ‖L*₊⁻¹‖_w exactly. The radius is Lrad₊ = Lrad[reps]·|E| + 2u|L₊|.

For the SE blocks (26 §1, 34 PcHarmSE._Qk):
- π maps φ_j ↦ φ_{−j} on each (field, radial node);
- s = −(−1)^k;
- the representatives stay on their radial node, so the element/interface partition passes over unchanged.

This matches 26 §4: the NK proof runs in Fix(S), so only the restriction is needed. It is 2.5× smaller than ‖B⁻¹‖ in the test.

Note: PcHarmSE's Q (entries 1/√2) is ℓ²-orthonormal, not a weighted-∞ isometry. Use `fixs_reduce`, or rescale the weights by √2 on paired coordinates.

## 4. Implementation (`scripts/certinv2.py`)

- **Pass 1 (elements).** Per element:
  - LU and explicit Z;
  - Ē_D, and Lemma V for y_e and yA_e;
  - W̃, Q̃, ρ̄_W, ρ̄_Q, and the Schur pieces into the block-tridiagonal S̃ with an entrywise radius Srad;
  - v and dq.
  - Q̃_e and ρ̄_W,e are stored (memmap with `--store`).
- **Interface.**
  - Sparse LU of S̃ᵀ.
  - One sweep over row blocks with a 3-row window: G̃_i, g_v = |G̃|v, and F_v (right residual, tridiagonal products).
  - Then c_F and x.
- **Pass 2 (rows).**
  - G rows: z[i][f] = |G̃_i Q̃_f|w_f for every f, which is exact at this level.
  - Element rows (element data recomputed):
    - exact diagonal block;
    - exact near pairs;
    - |X̃|[w_G, dq, F_v] in column chunks;
    - cheap far bound |W̃|z;
    - **exact far pairs on every row whose cheap bound exceeds the running maximum.**
  - Rows skipped this way are below the final bound, because the maximum only grows. So the result equals the float-exact max row sum up to the certified radius. `--near` only trades time.
- **Other.**
  - `sebuild` extracts a real PcHarmSE block (Fix(S)-reduced, realified) plus its partition.
  - `model` / `model_best` give the flop and memory model.
- **Debugging history** (kept because it shaped the design; details in §7):
  - v1 with a crude scalar radius gave δ_S = 7.6: FAIL.
  - The Q*ρ_W identity gave δ_S = 5e-5 but a ×16 loose bound from far-pair triangles.
  - Exact G-level z gave ×1.03 at k = 1, then a ×1.59 bound at k = 0.
  - Lemma R with stored ρ_W gives the final numbers.

### 4.3 Sandbox tests (1 core, `OPENBLAS_NUM_THREADS=1`; each ≤ 1 min)

| test | n | result |
|---|---|---|
| `selftest arb`: synthetic chain, arb exact inverse (prec 160) | 204 | exact 0.905580811164; certinv2 is +9.7e-14 above it, at near = 0 and at near = 99 |
| `selftest synth`: 3 chains, Péclet 0.4 / 0.4 / 0.9 | 480 / 1590 / 1650 | ×1.00000 against float-true and against certinv, at near = 0, 1, 2, 99. With Lrad = 1e-10\|L\|: 1.27986143 = certinv |
| `selftest se`, k = 0, w = 1 / random | 3456 | certinv 4.518e6 / 7.083e7; certinv2 ×1.53 / ×1.52 (c_F = 3e-3) |
| `selftest se`, k = 1, w = 1 / random | 3672 | certinv 2.5176e4 / 4.0608e5; certinv2 **×1.0001 / ×1.0005** |
| `selftest se`, k = 2, w = 1 / random | 3456 | certinv 2.9403e4 / 5.5334e5; certinv2 **×1.0000 / ×1.0002** |
| 12-element SE block, k = 1 (`certinv2_refine.log`) | 3024 | ×1.00001 against float-true, for near = 0 / 1 / 3. Rows refined: 720 / 628 / 412 of about 1.8e3 (ρ ≈ 0.34 at near = 1). The cheap far bound alone was 3–8× loose, because the Green's function does not decay across radial elements |
| `selftest fixs` (4 × 6, Np 17, k = 1) | 1904 → 1008 | restriction 1.70e4 ≤ full 4.28e4; certinv2 ×1.00000 |
| equivariance of real B_k (k = 0, 1, 2) | — | max\|PBP − B\| = 3.2e-12 on max\|B\| = 8.8e3, i.e. rounding |
| `selftest scale` + `scale2`: synthetic, n_e = 400, b = 40 | 1.7e3 / 3.5e3 / 7.0e3 / 1.4e4 / 2.8e4 / 5.6e4 | peak RSS 0.10 / 0.11 / 0.14 / 0.20 / 0.31 / 0.57 GB; time 0.6 / 0.8 / 1.9 / 6.0 / 26 / 82 s. Dense certinv: 1.2 / 5.4 / 46 s, then out of memory (52n² B = 10 GB at 1.4e4, 165 GB at 5.6e4). Ratio to certinv ×1.00000 where both ran |

Speed:
- The effective rate on the synthetic runs is about 4–10 GF/core, against a single-core GEMM peak of 12 GF in the sandbox. The flop model is therefore within about ×2 of measured time at small sizes (INDICATIVE).
- **Sandbox BLAS pathology:** with OPENBLAS_NUM_THREADS = 2 on 2 cores, a 240² LU took 0.72 s instead of 0.017 s. The pod's 0.13 TF (≈ 1 GF/core) should be re-measured per thread count before any campaign (§5).

## 5. Cost model and pod commands

### 5.1 Model (`certinv2.py model`; counts follow the code; 0.13 TF; ρ = refined-row fraction)
Radial chain:
- b = 2s (both interface copies, C¹), where s is the real DOF per radial node after Fix(S);
- m = E − 1, n_G = m b, n_e = n/E − b.

Flop terms:
- elements, two passes: 2E(6.7n_e³ + 16n_e²·2b);
- interface: 18m²b³;
- z: 4m b² n;
- rows: E(4n_e b n_G + …);
- refine: ρ·4b n².

RAM ≈ 8(7n_e² + 8m b² + 9b n_G) B. Disk ≈ 32b·n B.

| block (Fix(S), realified) | n | s | best E | n_e | n_G | h/harm (ρ = 0.2 / 0.34 / 1) | RAM | disk |
|---|---|---|---|---|---|---|---|---|
| x̄ floor (N_tot 250, Np 351) | 1.75e5 | 700 | 33 | 3.9e3 | 4.5e4 | 0.5 / 0.6 / 0.8 | 10 GB | 8 GB |
| **47 energy, sectors, ring-variable (the 47 n = 7.5e5)** | 3.75e5 | 954 | 45 | 6.4e3 | 8.4e4 | **2.9 / 3.3 / 4.8** | 25 GB | 23 GB |
| 47 energy, uniform Np 779 (n = 1.22e6) | 6.1e5 | 1552 | 31 | 1.7e4 | 9.3e4 | 14.7 / 16.1 / 22.6 | **59 GB (> 55)** | 61 GB |
| 47 energy q₂ = 0.15 (n = 2.4e6) | 1.2e6 | 2235 | — | — | — | ≥ 74 | ≥ 151 GB | — |

For comparison, the referee's figure for certinv (38) at n = 1.2e6 was 150–190 h and 531 GB.

**Campaign.** Energy tail, K_E = 98 / 156 / 190 harmonics × 2.9–4.8 h ⇒ **≈ 280–470 / 450–750 / 550–910 pod-h** on the ring-variable block. Against the referee's 1.5e4–3.6e4 that is ×30–50. It is ×3–5 more on the uniform-Np block, which also needs the §5.3 memory trims.

**All INDICATIVE, because:**
- (a) the rate is taken as the given 0.13 TF;
- (b) ρ was measured only at E ≤ 12;
- (c) the 47 energy discretisation (H³ bubbles, ψ = ψ′ = ψ″ = 0 at R₁; RC-28 C1) is not built, so s, b and E are taken from 47's table and the current SE layout.

### 5.2 Pod commands
```bash
cd /workspace/fp            # = final_proof/scripts
ulimit -v 60000000          # 60 GB; run ALONE (the 32 OOM came from co-scheduled jobs)
# 0) BLAS rate: pick the thread count that maximises GEMM (the sandbox showed 2 threads << 1 thread on small LU)
for t in 1 8 32 128; do OPENBLAS_NUM_THREADS=$t python3 -c "import numpy as np,time;A=np.random.rand(6000,6000);t0=time.time();A@A;print($t,432/(time.time()-t0),'GF')"; done
export OPENBLAS_NUM_THREADS=<best>
# 1) regression (each < 2 min)
python3 certinv2.py selftest synth && python3 certinv2.py selftest arb && python3 certinv2.py selftest se
# 2) calibration on a real block, certinv2 against certinv (fits both): 15 x 8, Np 49, k = 1
python3 certinv2.py sebuild cal_k1 1 8,8,8,8,8,8,8,8,8,8,8,8,8,8,8 49
python3 certinv2.py cert cal_k1_L.npz --parts cal_k1_P.npz --rad cal_k1_R.npz --near 1 --out cal_k1_c2.json
python3 certinv.py cert cal_k1_L.npz --rad cal_k1_R.npz --fac dense --workers 8 --out cal_k1_c1.json   # compare inv_bound
# 3) production, per harmonic k (after the energy discretisation exists; w = the proof weights, S-invariant):
python3 certinv2.py model --n <n_fix> --s <s>                     # choose E (<= 55 GB)
python3 certinv2.py sebuild blk_k$k $k <Ne list> <Np> <orbit_se.npy> <N,Np,K>
python3 certinv2.py cert blk_k${k}_L.npz --parts blk_k${k}_P.npz --rad <Lrad_k.npz> --w w_k.npy --near 1 \
        --store /workspace/c2store_k$k --out cert2_k$k.json && rm -r /workspace/c2store_k$k
```
Notes:
- `sebuild` writes only the rounding radius of the Fix(S) reduction. The proof's enclosure of the exact block (38 RC-28 1, including the unscaled interface rows) must be added to `--rad`.
- The job is not element-parallel yet. It uses threaded BLAS inside each element and row block (OPEN #13).

### 5.3 Memory trims needed for the uniform-Np block (not implemented)
- Keep one row cache instead of three.
- Stream |G̃| instead of storing it.
- Store Srad in float32 rounded up.
- Drop Grow/Ga copies (compute per column chunk).

Together these take the 9b·n_G + 8m b² terms to about 5 + 6, i.e. 59 → about 42 GB at E = 31.

## 6. What this does not settle
1. The per-harmonic *discretisation* of the energy route (47 D1-b) does not exist. Every size above is 47's table.
2. The enclosure Lrad of the exact block, including the unscaled ∂_ξ interface rows (34 RC 2), is still the proof's job, as in 38.
3. At k = 0, certinv2 is 1.5× loose (the realified B₀ has ‖B₀⁻¹‖ = 4.5e6). certinv (monolithic) is cheap at the calibration size, but not at the target.

## 7. Self-referee (adversarial)

- **R1. Is the far-pair shortcut rigorous?**
  - A row is skipped only if its *upper* bound T_c (with the triangle bound |W̃|z) is ≤ the running best.
  - `best` is a maximum of rigorous upper bounds of other rows, and it never decreases.
  - So max over all rows of the rigorous bounds equals the final best. ✓
- **R2. Non-reproducible floats.**
  - Z_e, W̃, Ē_D and y are recomputed in pass 2. Each pass's quantities are internally consistent: the pass-2 row bound uses only pass-2 element data, plus stored Q̃/ρ̄_W/q/dq from pass 1, which define v and dq. ✓
  - S̃ and Srad are fixed after pass 1.
  - G̃ must be identical wherever it is used, because F_v is a property of the whole matrix. This is enforced by SHA1 per row block. ✓
  - The Lemma-V/R δ and c are computed from the same objects they certify. ✓
- **R3. k = 0 looseness (×1.53).**
  - With c_F = 3e-3, the radius term |X̃|F_v/(1 − c_F) is 60% of the bound.
  - F_v multiplies v = w_G + Σ|Q_f|w_f. That is a triangle inequality *inside* v (|Q| instead of the signed Q in the exact row).
  - Fix (OPEN): compute |F_S Q̃_f|w_f directly. It costs about 4× the z pass, using the tridiagonal S̃ times the per-f products G̃_jQ̃_f already formed.
  - Not needed for k ≥ 1 (×1.0005).
- **R4. Rounding model.**
  - |fl(AB) − AB| ≤ γ_k|A||B| holds for blocked/FMA BLAS. The factor 2γ absorbs the (1+u) factors of evaluating |A||B|.
  - Every nonneg expression is inflated by (1+u)^{depth+6} plus an underflow floor.
  - Divisions such as T/w and g/(1 − δ) are covered by the final up(·, 4).
  - Complex blocks are realified (same norm as certinv). A complex path (×2 faster) would need √2γ_{k+2} and changes the norm (modulus rather than max(\|Re\|, \|Im\|)). OPEN, not claimed.
- **R5. (S1)–(S3) for L*.** Asserted on the patterns of both L and Lrad. An exact operator with coupling outside the pattern of L ∪ Lrad would violate |L* − L| ≤ Lrad, so the assertion suffices. ✓
- **R6. Fix(S).**
  - Lemma F needs *exact* equivariance of L*. That is PROVED for the continuum (26 §2).
  - The discrete float block's deviation (3.2e-12 abs) is rounding, and it must lie inside the proof's Lrad. 26 §2 warns that the *un-dealiased* wake flux breaks discrete equivariance at O(alias); spec_core_se uses the dealiased flux, and t3 gives 1.1e-15. ✓, with the Lrad caveat.
- **R7. Cost model honesty.**
  - The certinv2 flop count is dominated by elements, interface and z at small ρ, and by refinement ∝ n²b at large ρ. It is still ∝ n², not sub-quadratic.
  - The reduction against the referee's 150–190 h comes from:
    - Fix(S), ×4–8;
    - BLAS-3 GEMM instead of CSR×dense;
    - no n·nnz(factor) column sweep;
    - ρ < 1.
  - ρ at E ≈ 45 is unmeasured. The ×30–50 campaign factor holds at ρ ≤ 1 only if the pod BLAS rate is really ≥ 0.13 TF on n_e ≈ 6e3 GEMMs.
  - Pod calibration (§5.2 step 2) is required before the ledger uses these hours.
- **R8. What was measured against what.**
  - "certinv" in the SE rows is 38's rigorous monolithic bound. Its own tightness is 1.000001 against arb (38 §2), so ×1.0005 is against a near-exact value.
  - The arb check is on a synthetic chain only (arb inverse at n ≈ 3.5e3 is too slow for the sandbox).
- **R9. Earlier `certinv_struct.py`** (an interrupted round, referenced as "55_COST_71GB", which does not exist) had scalar-norm products and was ×1.6–1.9 loose on synthetic chains. certinv2 supersedes it. Its logs are left in cert/.

## 8. Proposed ledger line (for 02; not applied)
"56 CERTINV2: structured certified ‖L⁻¹‖_w (element Lemma V + interface right-residual Lemma R + Fix(S) Lemma F: PROVED); never forms n×n; arb-rigorous (+1e-13); tightness against certinv ×1.0000–1.0005 on real PcHarmSE k = 1, 2 blocks, ×1.53 at k = 0 (R3 OPEN); memory 0.57 GB at n = 5.6e4 (dense 165 GB). Model on the 47 energy block (ring-var, Fix(S) n = 3.75e5): ≈ 3–5 h/harm, 25 GB ⇒ energy tail ≈ 3e2–9e2 pod-h (against 1.5e4–3.6e4 for certinv). INDICATIVE until the pod calibration (§5.2 step 2) and the energy discretisation (D1-b) exist. Supersedes the 46 'new certinv required' D-item, except element-parallelism, k = 0 tightening and the uniform-Np memory trims."
