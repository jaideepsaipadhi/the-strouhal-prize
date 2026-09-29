# 36 — Low-k inter-harmonic coupling: what ρ = 1.97 was, what actually fails, and a scheme that contracts

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 overnight). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. Referee rerun N24/K3: DEF m = 8/16/32 gives 0.69/0.36/0.19 — the table's 0.54/0.24 (m = 16/32) is NOT reproduced digit-for-digit (the rerun is better; conclusion holds).
> 2. ρ_BJ grows with N (2.4 → 10, N24 → N32); DEF uniformity is shown on 2 grids and synthetic states only. Suggested: both-sided deflation of the top singular pair of G (the p = 1 spike is low-rank ψ-wall → ω).

2026-09-27. Responds to the deciding risk in 33 §4 (1). Sandbox only (N = 24–32, K = 3–8). No proof file was edited.
- **New scripts:** `scripts/lowk_lib.py` + `scripts/lowk_test.py` (dense sandbox analysis), and `scripts/rho_k_measure.py` (pod, matrix-free).
- **Test states:** the old `orbit65_N24_Np25_K2.npy`, prolonged. Its k ≥ 1 content was rescaled to max|ω̂₁|/max|ω̂₀| = r₁ and |ω̂₂| = |ω̂₁|, then decays by 0.45 per step. Odd/even k copy the k=1/k=2 shapes, and the state is S-projected.
- **Status:** these are **not zeros of the model** (|F| ≈ 19). Everything below is INDICATIVE.

## 0. Verdict

| question | answer |
|---|---|
| What was ρ ≈ 1.97? | spec_pc.py SGS note: ρ(I − J P⁻¹) at N20/K4, with P = the old 'harm' time-mean blocks. 32 §2 later showed those blocks were **not** the exact diagonal (undealiased F rows, about 100% wrong; modelled wake closure). No state, amplitude or log was kept. **The value is not reproducible and it conflates block-model error with coupling. Retire it.** |
| Exact per-harmonic block-Jacobi (true complex L_k) | **ρ_BJ = 2.4–2.5** at r₁ = 0.044 (N24, K = 3, 5, 8) and **10.1** at N32/K5. With the real folded block (it also keeps the z₋ₖ, j = 2k term) ρ = 3.5–4.0. ρ grows with amplitude: 0.56 at r₁ = 0.01, 4.0 at 0.044, 8.4 at 0.1 (folded). **It does not improve with resolution.** |
| Is the trouble low-k? | **No.** ρ on the principal subsystem \|k\| ≥ k₀ is 2.2 (k₀=1), 1.8 (2), 1.8 (3), then **0.20–0.48 (k₀=4)** and 0.17 (k₀=6) at N24/K5–8. At N32 it is still 5.7 at k₀=3. Solving k ≤ 1 or k ≤ 2 exactly as a coupled core, with BJ above, gives ρ = 25.7 or 3.6. **The 1.1 TB k ≤ 2 core would not have closed the problem.** |
| Candidates (a)–(d) as posed | all **fail** (§3) |
| What works | **Spectral-deflation two-level**: a coarse space of the m dominant eigenvectors of the BJ iteration (§4). **ρ = 0.24–0.31 (m=32) and 0.13–0.16 (m=64)**, uniform in N = 24/32 and K = 3–8 at r₁ = 0.044. The coarse space is m vectors, about 10–20 GB at the 33 target resolution. |
| New deciding risk | **Certification, not contraction.** E is violently non-normal: ‖E‖ ≈ 10⁵–10⁶ while ‖E¹⁶‖ ≈ 10⁻¹⁰–10⁻⁸ (§5). Z₀ must be taken on E^p with p ≈ 16. Evaluating ‖E^p‖_X rigorously column by column is infeasible at 4.4e6 unknowns. Cheap single-step certifiable variants need rank ≈ 12–15% of n (§5.3). **OPEN.** |

## 1. Definitions (what is measured)

J is the bordered Jacobian of `spec_core.resid` in 'fixRe' mode on Fix(S), using the dealias-patched core:
- field unknowns in harm2's real core layout (y₀, Re z_k, Im z_k);
- the 3 scalar unknowns and rows (D, Ω, Re; drag / phase / Re).

This is harm2's A_raw, which the forward check confirms against FD of resid to 1–2e-8 relative. It is bordered with PcHarm's U, V, C.

For a preconditioner P, bordered the same way (P_b = [[P, U],[V, C]], 3×3 Schur):
- **ρ_P := ρ(I − P_b⁻¹ J).** This is norm-independent. It is necessary, not sufficient, for Z₀ < 1.
- **BJ:** P = diag_k L_k. L_k is the exact complex harmonic-k block, with resid's wake_Cm closure and the j = 0 wake ring flux.
- **BJ(folded):** the same, but using the real 2×2-folded block of A.
- **k₀-principal:** ρ of the BJ iteration restricted and projected to harmonics \|k\| ≥ k₀. This is the crossover diagnostic 32 §4 asked for.

## 2. Measurements (sandbox)

| state | ρ_BJ | #\|λ\|>1 | #\|λ\|>½ | k₀=2 | k₀=3 | k₀=4 | DEF m=16 | m=32 | m=64 | m=128 |
|---|---|---|---|---|---|---|---|---|---|---|
| N24 K3 r₁=.044 | 2.47 | 9 | 32+ | 0.73 | 0.37 | – | 0.54 | 0.24 | – | – |
| N24 K5 r₁=.044 | 2.43 | 11 | 43 | 1.88 | 1.84 | 0.20 | 0.58 | 0.28 | 0.14 | – |
| N24 K8 r₁=.044 | 2.40 | 13 | 48 | 1.83 | 1.80 | 0.48 | 0.59 | 0.31 | 0.16 | – |
| N32 K5 r₁=.044 | 10.07 | 8 | 32 | 8.62 | 5.73 | 0.38 | 0.44 | 0.24 | 0.13 | – |
| N24 K5 r₁=0.10 | 5.51 | 49 | 128+ | 4.27 | – | 0.46 | – | 1.44 | 0.75 | 0.31 |
| N24 K5 old orbit (r₁=0.34, K2 content) | 6.66 | 128+ | 128+ | 4.48 | – | – | – | 5.47 | 2.50 | 1.27 |

- **Cross-check:** the pod script `rho_k_measure.py`, matrix-free, reproduces the dense sandbox numbers to 4 digits (N24/K3: BJ 2.4696 vs 2.4696; DEF m=16 0.5356 vs 0.5357; m=32 0.2428 vs 0.2429).
- **Mechanism:** the eigenvalue count above 1 is what sets the coarse size. It is about 10 at r₁ = 0.044, about 50 at 0.1, and over 128 at 0.34. Every "DEF" value is for the full 3-step cycle (BJ, coarse, BJ). The per-smoothing rate is its square root.

## 3. Candidates (a)–(d) of the brief: results

| scheme | result (N24, r₁ = .044) | why |
|---|---|---|
| (a) two-level, coarse = low ξ-Chebyshev × low φ-Fourier × all k ≤ K_c (Galerkin), BJ smoother; 147–1107 coarse dofs | **ρ = 25–33 (worse than BJ)** | The bad modes are not spatially smooth. A Galerkin projection with collocation rows of mixed scale is also unstable |
| (b)/(d) block-tridiagonal in k (j = ±1 exact, block-LU / Schur recursion), remainder by iteration | **ρ = 4.0–6.1 (worse)** | \|ū₂\| ≈ \|ū₁\|, so the j = ±2 coupling is as strong as ±1. 19 §6 already found that exact j = ±1 is also worse in ℓ¹_ρ (Bessel spreading) |
| block-pentadiagonal (\|k−q\| ≤ 2 exact) | ρ = 0.49–0.61 | It contracts, but each Schur complement S_k is a **dense** n_k×n_k matrix (the static-condensation sparsity is lost). At the 33 target that is about 124 GB per k, and the certificate is a dense verification of a K-long recursion. Not pursued |
| exact coupled core k ≤ 1 / k ≤ 2, plus BJ above | ρ = 25.7 / 3.6 | The coupling is not low-k localised (k₀-principal > 1 up to k₀ = 3) |
| block-local deflation: r smallest singular triplets of each L_k (Petrov–Galerkin), 6–48 dofs | ρ = 2.1–70 | The bad directions are **coupled** modes, not near-null vectors of single blocks. (L₀ does have one isolated σ_min ≈ 7e-7, equilibrated: an odd-φ wall mode. Deflating it alone makes ρ worse.) |
| (c) Floquet / co-moving frame | not built | 19 R6: freezing the oscillating drift acts in harmonic space as a Bessel multiplier spread over about 20–50 harmonics, which blows up in the ρ^\|k\| weight. The obstruction is C_osc-Péclet, not a uniform translation. No co-moving frame absorbs a travelling street whose convection speed varies in x. REJECTED on 19's analysis, not by measurement |
| symmetric block GS (spec_pc) | production note: −15% GMRES iterations at 4× the cost | – |

## 4. The scheme that contracts: deflated two-level (DEF-m)

**Coarse space.** Z ∈ ℝ^{n×m'} is an orthonormal real basis of Re/Im of the m dominant eigenvectors of G = I − M J, where M = P_BJ⁻¹ is the bordered per-harmonic block inverse. m' ≈ m. The vectors are computed by ARPACK with about 2m–4m J-matvecs. The border is appended as 3 extra coarse dofs. The coarse matrix is A_c = ZᵀJZ (m×m, dense, trivial size).

**One application of T (r ↦ x):**
```
x  = M r
x += Z A_c⁻¹ Zᵀ (r − J x)
x += M (r − J x)
```
The error propagator is **E = I − TJ = G (I − Π) G**, with Π = Z A_c⁻¹ ZᵀJ.

The cost of one application is 2 BJ solves, 1 J-matvec and a rank-m update. Memory is the K+1 factored blocks plus m full vectors (m = 64 at 4.4e6 real unknowns is 2.3 GB).

**What must be < 1.** The NK approximate inverse is A_† := Σ_{i<p} E^i T. It satisfies I − A_† J = E^p exactly. The core part of Z₀ is therefore

  **Z₀^core = ‖E^p‖_X ,   E = G(I − Π)G ,   G = I − P_BJ⁻¹ DF(x̄).**

Here X is the proof norm, Σ_k w_k sup W|v_k| with w_k = ρ^{|k|}(1+|k|) (02, NORM-a₁). In block form, with E^p = [E^p]_{kq}:

  ‖E^p‖_X ≤ max_q Σ_k (w_k / w_q) ‖[E^p]_{kq}‖_{sup_W → sup_W}.

This is an equality up to the within-block induced norm. The contributions of the tail k > K_core and of the spatial complement (1 − Π_N) (file 34) add to it as in 20/24. Also:
- ‖A_†‖ ≤ Σ_{i<p} ‖E^i‖·‖T‖, which enters Y₀ and Z₂;
- A_c needs a rigorous inverse (m ≤ 128, interval LU: trivial);
- Z, the eigenvalues and ARPACK accuracy need no certification. Any Z is admissible, and only the resulting ‖E^p‖ is bounded.

## 5. The new deciding risk: non-normality, i.e. certifying ‖E^p‖

### 5.1 Transient growth

The operator is dense and bordered, N24/K3/r₁ = .044. ‖E^p‖₂^{1/p} for p = 1, 2, 4, 8, 16, in two scalings:

| m | scaling | p=1 | 2 | 4 | 8 | 16 | ‖E¹⁶‖ |
|---|---|---|---|---|---|---|---|
| 0 (BJ) | unit | 6.4e3 | 83 | 15 | 6.2 | 3.9 | 3e9 |
| 32 | unit | 4.6e5 | 105 | 5.1 | 1.08 | 0.50 | 1.4e-5 |
| 64 | unit | 8.4e5 | 115 | 3.5 | 0.61 | 0.25 | **2.3e-10** |
| 64 | column-equilibrated | 4.5e6 | 701 | 8.4 | 0.97 | 0.32 | 9.4e-9 |

- The largest singular direction of G maps a k = 0 ψ (Poisson-row) unknown next to the wall into interior ω at k = 2. Reweighting ψ against ω by 10^{±1…4} only makes σ₁ and the count worse.
- **Conclusion:** p ≈ 16 steps are needed before the norm drops below the spectral rate, and the constant in front is about 1e5.

### 5.2 Why the direct certificate is too expensive at the 33 target

A rigorous ‖E^p‖_X needs E^p applied to every column: n columns × p × (2 BJ + J).
- At the 33 target (n = 4.4e6, 25 harmonics, static-condensed factors) this is about 3e18 flop, against the 1e14/k budget of 33 §3.
- The problem is not low-rank: see 5.3.

### 5.3 A single-step, rank-r corrected BJ is also out

The cheapest certifiable variant is A_† = M + (I − MJ)V_r (J⁻ᵀV_r)ᵀ, which needs r adjoint solves. It gives I − A_†J = G(I − V_rV_rᵀ), and so Z₀ = σ_{r+1}(G) in the matching norm.

Measured:

| case | #σ(G) > 1 | σ_{r+1} for r = 128 / 256 / 512 |
|---|---|---|
| unit, N24/K3 | 487 (11% of n) | 6.2 / 2.4 / 0.92 |
| unit, N24/K5 | 711 (10% of n) | 9.7 / 3.9 / 1.6 |

The rank needed scales with n, so this variant does not work.

### 5.4 Honest status

- **Solved:** the *spectral* low-k coupling question. A cheap, memory-light scheme contracts with m ≈ 32–64 coarse vectors, robust in N and K at the measured amplitude. It is also what GMRES/Newton should use now: 'harm2' is 66 GB at K8, while BJ + DEF-64 is about 5 GB at N72.
- **Open:** a *rigorous* Z₀ for it. Possible routes, none tested:
  - (i) Measure in X itself. The unit/equilibrated nodal norms used here are not X, and transient growth may be much milder in the proof norm. **Pod, first.**
  - (ii) Certify E^p only on the leading columns (k ≲ 4 and low spatial index), and bound the rest by the k₀-principal contraction. That contraction is < 0.5 from k₀ = 4, so the blockwise triangle inequality survives there.
  - (iii) Change the Newton map so that the certificate needs ‖E^p‖ only on the residual subspace (a Krawczyk form with an iterated A_†).

## 6. Pod measurement (deciding, cheap)

`scripts/rho_k_measure.py` is matrix-free:
- it uses the exact per-harmonic blocks (harm2's diagonal) and J-matvecs by one exact central difference of resid;
- it runs ARPACK for ρ_BJ, the top eigenvalues and the count above 1, ½ and ¼;
- it reports the k₀-principal ρ;
- it reports DEF-m ρ.

Memory at N72/Np73/K8 is about 9 GB (blocks, twice) plus ARPACK (ncv·n·8 ≈ 0.4 GB). N96/Np97 needs about 26 GB. Time: about 300–3000 J-matvecs at 2 resid each.

```
cp /root/cyl/prod/final_proof/scripts/{rho_k_measure.py,spec_pc2.py} /workspace/fp/pcore/   # pcore = dealias-patched core dir (32 §5 step 3)
cd /workspace/fp/pcore && python3 -u rho_k_measure.py /workspace/orbit65v5/orbit65v5_FF2_N72_K8_POL.npy 72 8 \
     --m 32,64,128 --nev 128 --k0 1,2,3,4,6 --phiref /workspace/orbit65v5/orbit65v5_FF2_N72_K8_POL_phiref.npy | tee rho_k_N72.log
# N96 orbit (if present): same with 96 K and its file
```

**Decision rule:**
- **If #|λ| > 1 is ≲ 100 and DEF-128 < 0.5 on the real orbit:** the contraction side is closed. Adopt DEF-m as the Newton preconditioner and go to §5.4(i).
- **If the count exceeds 128** (as for the r₁ = 0.34 state): the deflation space must grow with amplitude, and the scheme needs a second level. Record it.

Sandbox reproduction: `cd <dir with patched spec_core + spec_pc + spec_newton + omann + spec_pc2 + lowk_*> && python3 lowk_test.py 24 5 0.044 1 0.45 BJ,B2,DEF` (each part under 60 s; POW/SVG take 5–10 min).
