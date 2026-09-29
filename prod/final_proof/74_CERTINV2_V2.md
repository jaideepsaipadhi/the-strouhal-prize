# 74 — certinv2 v2: k = 0 tightening, element-parallel execution, pod benchmark

2026-09-28. This updates 56_CERTINV2 (not edited). It answers 56 §7 R3 (k = 0 looseness ×1.53), 56 item 13 (element-parallel execution) and the 55/56 referee demand to re-measure the "0.13 TF" rate (REFEREE_LOG "referee of 56–57" item 7c; "referee of 55" C1).
- **02_LEAF_LEDGER.md was not edited.** No other proof file was edited.
- Changed: `scripts/certinv2.py` (v1 kept verbatim as `scripts/certinv2_v1.py`).
- New: `scripts/pod_bench.sh`, `scripts/pod_bench_helper.py`, `cert/pod_bench_bundle.b64`.
- Logs: `cert/certinv2v2_{k0,se,synth,arb,fixs,par,split}.log`, `cert/pod_bench_sandbox.log`.
- Labels as in 56: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN.

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | 56 R3 diagnosis ("the triangle inside v = w_G + Σ\|Q_f\|w_f") | **wrong**: the signed vector uF was built and gains nothing (6.915233e6 → 6.915232e6). It is kept, off by default (`CERTINV2_UF=1`) | COMPUTED |
| 2 | Real cause, part 1: a-priori rounding bounds 2γ_n\|A\|\|B\| on the residuals ρ_W, ρ_Q, the Schur product RW̃ and the interface residual I − S̃G̃ | these were 200–800× the actual float residual on the k = 0 elements. Replaced by **Lemma S** (one Ozaki split, exact leading product) | **PROVED** (§1.1); exact-rational test `selftest split` |
| 3 | Real cause, part 2: Lrad propagates through \|Q*\|\|ρ_W\|\|G̃\|v | with the split alone k = 0 is ×1.0031, but ×1.024 / ×1.236 at 10× / 100× the Lrad. Fixed by **Lemma N** (Lrad as an outer Neumann perturbation of the float-L bound), with `rad_mode = both` taking the min of the two rigorous bounds | **PROVED** (§1.2) |
| 4 | SE k = 0 (n = 3456, E = 6), against certinv (38) | **×1.00085** (w = 1), **×1.0027** (random w); was ×1.5305 / ×1.5224 | COMPUTED-RIGOROUS |
| 5 | SE k = 1, 2 | ×1.0000 (w = 1 and random w); was up to ×1.0005 | COMPUTED-RIGOROUS |
| 6 | Lrad sensitivity, k = 0, w = 1 | Lrad × 10 / × 100: **×1.0013 / ×1.0062** (v1 path: ×1.024 / ×1.236) | COMPUTED-RIGOROUS |
| 7 | arb (n = 204) / synth / fixs regressions | +7.9e-14 above exact (was +9.7e-14); ×1.00000; ×1.00000 | COMPUTED-RIGOROUS |
| 8 | Element- and row-block-parallel execution (fork pool, W workers × T BLAS threads, memory-capped W) | bound, c_F, S̃, Srad, v, dq, Fv **bitwise identical** to W = 1 (synth ×2, SE k = 0 with Lrad and `--store`) | implemented; identity COMPUTED |
| 9 | Sandbox speed, W = 2 on 2 cores (n = 1.4e4) | 48 s → 34 s (×1.42). The sandbox is shared with other agents' jobs (load average up to 16 was observed), so timings are noisy | INDICATIVE |
| 10 | Per-worker memory at the 47 energy block (n_e = 6425, g = 3816, n_G = 8.4e4) | **≈ 16 GB/worker** (three interface row blocks dominate). So **W ≤ 2–3 under 60 GB**: parallelism there must come mainly from BLAS threads | model; OPEN (row-streaming) |
| 11 | Cost of v2 | +30% time in the sandbox at SE k = 0 (split GEMMs). Model at n = 3.75e5, E = 45: 3.63 → **4.13 h/harm** at 0.13 TF, RAM 25.3 → 26.3 GB. `rad_mode = both` doubles this when Lrad ≠ 0 (§1.2) | INDICATIVE |
| 12 | `pod_bench.sh` + helper + base64 bundle | dry run in the sandbox end to end (stages 1–3 and summary) | ready; the pod numbers are **OPEN until run** |

## 1. The k = 0 fix

**Diagnosis.** The DEBUG breakdown on the k = 0 element with the largest row shows these terms, split into the main term and the radius terms:
- v1: main 4.38e6; radius |X̃|F_v/(1−c_F) = 2.39e6.
- c_F = 2.96e-3. The float residual |F̃|v/v is only 5e-8.
- Most of c_F came from the Q*ρ_W term.
- Inside ρ̄_W, the a-priori 2γ_n|D||W̃| term was 3.6e-6 to 4.3e-4, against 5e-9 to 5e-7 for the actual residual |C − DW̃| and 1.6e-8 to 1.9e-6 for the Lrad term. That is the γ_n worst case (n_e ≈ 450) multiplied by the large |W̃| of an ill-conditioned element (cond D up to 9e7).

### 1.1 Lemma S (split residual) [PROVED]

**Statement.** Let A ∈ F^{p×k} and X ∈ F^{k×q} be double matrices, with lk = ⌈log₂ k⌉ and a + b = 53 − lk. Take σ_i = the exponent with max_l|A_il| ≤ 2^{σ_i}, and τ_j likewise for the columns of X. Set:
- A₁ = round(A·2^{a−σ_i})·2^{σ_i−a}, and A₂ = A − A₁;
- X₁ = round(X·2^{b−τ_j})·2^{τ_j−b}, and X₂ = X − X₁.

If σ_i + τ_j − a − b ≥ −1020 (normal range), then:
- (i) A₂ and X₂ are computed exactly;
- (ii) fl(A₁X₁) = A₁X₁ exactly, in any summation order, with or without FMA, for any classical (non-Strassen) GEMM;
- (iii) with P₂ = fl(fl(A₁X₂) + fl(A₂X)), aa = fl(B − A₁X₁) and r̃ = fl(aa − P₂), the residual satisfies
  |(B − AX) − r̃| ≤ u(|aa| + |P₂| + |r̃|)(1+4u) + 2γ_{k+2}(ra₁ ⊗ 2^{τ−b−1} + 2^{σ−a−1} ⊗ cx),
  where ra₁ = row sums of |A₁| and cx = column sums of |X|.

**Proof.**
1. (i) A₁ lies on the grid 2^{σ_i−a}, which is coarser than or equal to ulp(A_il). So A₂ is a multiple of ulp(A_il) with |A₂| ≤ 2^{σ_i−a−1}, and it is representable. The same holds for X.
2. (ii) Every product A₁_il·X₁_lj is an integer multiple of 2^{σ_i+τ_j−a−b} of magnitude ≤ 2^{σ_i+τ_j}. Every partial sum of k such products is a multiple of the same quantum with modulus ≤ k·2^{σ_i+τ_j} ≤ 2^{53}·quantum. So it is representable, and every floating operation (and FMA) is exact.
3. (iii) B − AX = (B − A₁X₁) − A₁X₂ − A₂X exactly. The errors are then:
   - |fl(A₁X₂) − A₁X₂| ≤ γ_k|A₁||X₂| ≤ γ_k·ra₁·max|X₂_{·j}| ≤ γ_k·ra₁·2^{τ_j−b−1}, and similarly for A₂X;
   - three further roundings of u·|result| each. The (1+4u) and the doubled γ absorb the second-order terms, as in 56 R4. ∎

The caller then applies `up(·)` as for every other nonnegative bound. If the grid would leave the normal range, or anything is non-finite, the code falls back to the v1 bound (`_resid_classic`).

Where the split is used:
- ρ_W = C − DW̃ and ρ_Q = R − Q̃D (Elem);
- the Schur piece P = fl-split(RW̃) with its radius (Elem);
- the interface residual F̃ = I − S̃_i·G̃, in column chunks of `CERTINV2_CHUNK`, with the error applied to v inside F_v.

`selftest split` checks that the exact rational error is ≤ the bound on six adversarial cases: k up to 1100, dynamic range up to 1e160, zero rows and columns. The worst true/bound ratio is 0.036.
- Typical bound/(2γ_k|A||X|) = 1e-7 to 2e-5.
- The rank-one majorant **loses** against the classical bound once entry magnitudes span more than about 1e30 (×1e9 to ×1e40). This costs tightness only, never validity. It is irrelevant for the SE blocks.

Effect on k = 0 (`cert/certinv2v2_k0.log`):
- c_F 2.96e-3 → **1.76e-5**;
- bound 6.915e6 → 4.5325e6 (×1.0031).

### 1.2 Lemma N (outer Lrad) [PROVED]

**Statement.** Let β ≥ ‖L⁻¹‖_w, certified by Theorem 1 for the float matrix L (Lrad = 0), and ρ ≥ ‖Lrad‖_w = max_i (Lrad·w)_i/w_i. If θ = βρ < 1, then every L* with |L* − L| ≤ Lrad is invertible and ‖L*⁻¹‖_w ≤ β/(1 − θ).

**Proof.** L* = L(I + L⁻¹Δ) with ‖L⁻¹Δ‖_w ≤ ‖L⁻¹‖_w‖|Δ|‖_w ≤ βρ < 1. Neumann series. ∎

The weighted norm is an operator norm on ℓ^∞_w, so submultiplicativity holds.

**Why it wins.** The residual looseness after §1.1 is Lrad-driven: without Lrad the bound is ×1.0008. The v1 path carries Lrad through Dr|W̃| inside ρ_W and then through |Q*|·|G̃|v, with three absolute-value products and no cancellation. Lemma N instead uses the *norm* of L⁻¹, which is ~4.5e6 and not ~1e9.

**When it loses.** It uses the normwise product ‖L⁻¹‖‖Lrad‖, so it loses when w varies strongly. For k = 0 with random w it gives ×1.0206, while the inner v1 path gives ×1.0027.

**Implementation.** `rad_mode = 'both'` (the default) runs both and takes the min; each result is rigorous. `outer` alone falls back to `inner` if θ ≥ ½.

| k = 0, w = 1 | inner (v1 path, with split) | outer (Lemma N) | certinv (38) |
|---|---|---|---|
| Lrad (Fix(S) rounding) | ×1.0031 | **×1.00085** (θ 5.4e-5) | 4.518327e6 |
| Lrad × 10 | ×1.0243 | **×1.0013** | 4.518328e6 |
| Lrad × 100 | ×1.2358 | **×1.0062** | 4.518336e6 |

### 1.3 The uF lemma (56 R3 as designed) [PROVED; no measured gain]

**Statement.** Since H − G̃ = HF_S = G̃F_S + HF_S², every row perturbation is ≤ |Ỹ|uF + c_F/(1−c_F)·|Ỹ|F_v. Here:
- uF ≥ |F_S|w_G + Σ_f|F_S Q*_f|w_f (signed products);
- the second-order term uses |F_S|F_v ≤ c_F·F_v, together with Lemma R applied with u = F_v.

It is implemented (`CERTINV2_UF=1`) and costs about one z pass. Its measured gain is 1e-7 relative, so it is off by default. With UF off the code uses uF := F_v, which equals the v1 radius |Ỹ|F_v/(1−c_F) in exact arithmetic (to 1 ulp in floating point).

### 1.4 Results (`selftest se`, `cert/certinv2v2_se.log`; certinv is 38's rigorous monolithic bound)

| block | w | v1 (56) | **v2** |
|---|---|---|---|
| k = 0, n = 3456 | 1 | ×1.5305 | **×1.0009** |
| k = 0 | random | ×1.5224 | **×1.0027** |
| k = 1, n = 3672 | 1 / random | ×1.0001 / ×1.0005 | **×1.0000 / ×1.0000** |
| k = 2, n = 3456 | 1 / random | ×1.0000 / ×1.0002 | **×1.0000 / ×1.0000** |

## 2. Element-parallel execution

**Phases.** Each phase is a fork `Pool` map (`--workers W`, `--blas T`, `--mem GB`):
1. **pass 1:** one element per task. The parent merges the Schur pieces *in element order*, so S̃, Srad, v and dq are bitwise the v1 objects.
2. **interface sweep:** contiguous chunks of row blocks, one per worker. Each chunk recomputes 2 neighbour rows, and returns F_v, uF, gv and row hashes.
3. **G rows:** chunks of row blocks, returning z and the per-block maxima.
4. **pass 2:** one element per task, with a shared `mp.Value` running best. It is only read before the skip test and only ever increased.

**Rigour of parallel skipping.**
- A row is skipped only if its rigorous cheap bound is ≤ some rigorous row bound already attained. So the max is unchanged (56 R1), whatever the interleaving.
- The row that attains the max is refined in every schedule, or its cheap bound already equals the max.
- **Hence the final bound is identical. Only `rows_refined` depends on the schedule.**

**Interface-row identity.**
- SHA1 hashes from all workers and phases are merged in the parent against the first-seen value. A mismatch raises `Fail`.
- Workers also check against the hashes known at fork time.
- SuperLU is deterministic, and the forked processes share the same factor.

**Memory.**
- `worker_mem_GB(n_e, g, n_G)` = 8·(11n_e² + 4g·n_G + 2n_e·CHUNK + …) B. `--mem` caps W at ⌊budget / per-worker⌋.
- The parent keeps S̃, Srad, the LU and the Q̃/ρ̄_W stores (use `--store` at scale).
- At the 47 energy block the per-worker figure is 15.9 GB, so only 2–3 workers fit under 60 GB. The dominant term is the interface row block g × n_G (2.6 GB, held ×4 as the row, |row| and the cache).
- **Streaming G̃ rows by column chunk in pass 2 (56 §5.3 trim 2) is the lever that would allow W ≈ 8–16 there. OPEN.**

**Verified.**
- `selftest par` (synth E = 8 and 12): W = 1 and W = 2 give identical bounds, 1.3069572747666418 and 1.2297253432699284.
- SE k = 0 with Lrad and `--store`: W = 2 gives 4.5325301360e6, identical.
- `pod_bench_helper cal 1.5e4`: W = 1 and W = 2 give the same bound 3.3685960976792444.

## 3. Pod benchmark (`scripts/pod_bench.sh`)

**Bundle** (sandbox side). The script's header gives the tar+gzip+base64 command (`tar czf - certinv2.py certinv.py pod_bench_helper.py pod_bench.sh | base64 -w0`), and `bash pod_bench.sh bundle` prints it. A current copy is `cert/pod_bench_bundle.b64` (39.8 kB, one line). On the pod:

```bash
mkdir -p /workspace/fp && cd /workspace/fp && base64 -d <<'B64' | tar xzf -
<paste cert/pod_bench_bundle.b64>
B64
nohup bash pod_bench.sh > /dev/null 2>&1 &        # log bench_MMDD_HHMM.log; SUMMARY block at its end
bash pod_bench.sh summary bench_*.log               # re-print the table to paste back
```

**Stages** (skip any with `SKIP=reg,blas,mp,cal`):
1. **regression:** `selftest split / synth / par`, plus `arb` if python-flint is present.
2. **single-process BLAS:** at T = 1, 16, 64, 128 (`THREADS=`), measure sustained GEMM n³, a certinv2-shaped GEMM (n_e × n_e × g) and LU. Each timing runs ≥ 8 s after a warm-up. The best T for the n_e × n_e × g shape becomes `B`.
3. **multi-process BLAS (2b):** P × T = 128×1, 64×2, 16×8, 8×16 concurrent DGEMM 3000³. This gives the aggregate GF/s, which is the rate that matters for W > 1.
4. **calibration:** certinv2 on synthetic SE-like radial chains (4 interior nodes per element, so n_e/b = 4; production is 3.4) at n ≈ 2e4, 5e4, 1e5. `BIG=1` adds 2e5 and 3.75e5; the model tree RSS is 7 / 12 GB plus the L build. Configurations are `CFGS="1xB 16x8 64x2"`, with W capped by the memory model at 0.8·LIMIT. There is also an ill-conditioned run (diag 2.02) at 2e4.

**Reported per calibration run:**
- time for pass 1, interface and pass 2;
- peak **PSS of the whole process tree**, sampled every 0.5 s; the job is killed above `LIMIT`, default 60 GB;
- parent ru_maxrss and the per-worker model;
- the bound, and bound/lower − 1, where "lower" is the exact float row sum of the argmax row of L⁻¹ from one banded sparse solve (skipped above n = 2.5e5);
- c_F and the rows refined;
- **model GF/s** = `model()` flop / time. This number replaces the unverified 0.13 TF in 56 §5.

**Sandbox dry run** (`cert/pod_bench_sandbox.log`, 2 cores, n ≈ 1.9e3 / 5.6e3):
- All stages ran and the summary printed.
- bound/lower − 1 = 2e-12 / 5e-12.
- The kill-guard fired correctly on the 2e4 × 16-worker job at LIMIT = 5 GB.
- Sandbox rates: GEMM 18–20 GF/core, LU 11–12 GF/core, 2 processes × 1 thread 45.8 GF aggregate.

## 4. Cost model changes (`certinv2.py model`; INDICATIVE)
- The split adds 1 GEMM each to ρ_W, ρ_Q and P, and 2 to the interface residual. Elements go 16 → 20·n_e²g; interface residual 6 → 18·m²b³; RAM 7 → 10·n_e².
- **47 energy block (Fix(S) n = 3.75e5, E = 45): 3.63 → 4.13 h/harm, 26.3 GB at 0.13 TF.** It is ×2 with `rad_mode=both` whenever Lrad ≠ 0. `outer` alone is ×1 and suffices when w is near-uniform (§1.2).
- All hour figures stay INDICATIVE until `pod_bench.sh` returns the measured rate. If the rate is ≥ 1 TF (plausible for 128 cores; the sandbox gives 20 GF/core), every hour figure in 55/56 falls by ≥ ×7.

## 5. Self-referee

- **S1. Is Lemma S valid for BLAS?**
  - (ii) needs a classical GEMM (every output a sum of the k products, in any order or blocking, with or without FMA).
  - OpenBLAS, MKL and BLIS do not use Strassen for dgemm. A Strassen-type BLAS would break (ii). This is stated in the docstring.
  - Denormals and FTZ are excluded by the −1020 guard. Overflow and non-finite values fall back to the v1 bound.
  - The exact-rational `selftest split` covers the grid logic. It runs on the pod as stage 1.
- **S2. Does `round()` rounding half-even matter?** No. Any integer rounding works, because only |int| ≤ 2^a and |A₂| ≤ half a grid step are used. np.round gives |A − A₁| ≤ ½·2^{σ−a} ✓.
- **S3. Lemma N and Fix(S).** β is for the float L₊ (the reduced block); Lrad₊ is the reduced radius from `fixs_reduce`. L*₊ is the exact restriction, so Lemma N applies to the pair (L₊, Lrad₊) unchanged ✓. θ must be recomputed with the proof's real Lrad, which is larger than the rounding-only radius here. The measured sensitivity is in §1.2.
- **S4. Parallel identity is empirical for the *printed* bound, but rigour does not depend on it.** Each worker's per-row bound is a rigorous bound built from the same S̃/G̃ (hash-checked). The merge is a max. A different BLAS thread count inside a worker can change element floats (Z, W̃), but pass 1 and pass 2 are already allowed to differ (56 R2 ✓). Only G̃ must be one matrix, and that is enforced.
- **S5. What was not achieved.**
  - (a) The per-worker memory at production size keeps W small (§2). Row streaming is OPEN.
  - (b) `rad_mode=both` doubles the cost. A two-weight certify (column weight Lrad·w, row weight w) would give ‖|L⁻¹|Lrad‖_w directly and make `outer` tight for all w. OPEN.
  - (c) The coupled-core X-norm (57 referee item 3) is still not implemented.
  - (d) Timings in the sandbox are contaminated by other agents' jobs, so the ×1.42 speedup at W = 2 is INDICATIVE.
  - (e) The k = 0 test is the only ill-conditioned *real* block tested (n = 3.5e3, E = 6). The ×1.0009 has not been shown at E ≈ 45.
- **S6. Does the 56 R3 retraction matter?** Yes, for the record. 56's stated mechanism for the k = 0 looseness (the triangle inside v) was incorrect. Its fix, built as designed, is inert; the actual mechanisms were rounding and Lrad (§1). The 57 referee's worry (item 5: k = 0 looseness reappearing in the coupled core) is addressed only insofar as the same two mechanisms would dominate there. Untested.
- **S7. Regression.** Every 56 §4.3 number was re-run under v2: equal or tighter. `CERTINV2_SPLIT=0 CERTINV2_UF=0 --rad-mode inner` reproduces `certinv2_v1.py` to 1 ulp: 6915232.627072868 against 6915232.627072869. The difference comes from evaluating |Ỹ|F_v(1 + c/(1−c)) instead of |Ỹ|F_v/(1−c), which is equal in exact arithmetic.

## 6. Proposed ledger line (for 02; not applied)

"74 CERTINV2 v2: k = 0 tightened ×1.53 → ×1.0009 (w = 1) / ×1.0027 (random w) on the real SE k = 0 block; k ≥ 1 ×1.0000. The mechanism was a-priori γ_n rounding bounds plus inner Lrad propagation, not 56 R3's triangle. Fixes: exact-split residuals (Lemma S) and an outer Neumann Lrad (Lemma N), both PROVED; tested against exact rationals and arb. Element-/row-block-parallel execution gives bitwise-identical bounds. Memory is ≈ 16 GB/worker at the 47 block, so W ≤ 3 there until the rows are streamed. Cost model +14% (4.1 h/harm at 0.13 TF), ×2 under rad_mode=both. The pod rate is still unmeasured: pod_bench.sh is ready. INDICATIVE for hours."
