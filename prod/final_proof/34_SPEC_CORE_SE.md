# 34 — `spec_core_se.py`: spectral-element radial basis, mild angular map, dealiased flux (S1 of 33)

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 overnight). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. t4 is a time-independent/manufactured state. 'harmse' is time-mean and is expected to stall on the real orbit like 'harm'; pair it with DEF-m (36).
> 2. The interface ∂_ξ rows (§5.3) are unscaled and must be scaled before certinv weights are chosen.

2026-09-27. Code only. No proof file was edited. Scripts are in `scripts/`:
- `spec_core_se.py`: the class `SpecSE`, plus `prolong`, `radial_eval` and the preconditioner `PcHarmSE`;
- `test_spec_core_se.py`: tests t1–t4;
- `se_newton.py`: the pod driver.

## 1. Design

`SpecSE(Ne, Np, K, rb=None, basis='r', amap='const', a0=0.5, Rn=100)` subclasses `spec_core.Spec`.

**Public interface (unchanged from `spec_core.Spec`):**
- `pack`, `unpack`, `nf`, `NT`, `Nx`, `N`, `Np`, `r`, `xi`, `theta`, `kt`, `resid(x, mode, eps, phiref, Retarget)`, `set_wake`, `wake_Cm`, `prod`, `_ringsym`.
- `spec_newton.S_apply`, `S_proj` and `newton` work as they are.

**Radial basis.**
- There are E elements with breakpoints `rb` (in r). The default layout is from 33 (a1): walls at [1, 1.5, 2.5, 4], then equal elements out to 100.
- The degree `Ne` can differ per element. Each element is Chebyshev in r (`basis='r'`, with d_ξ = r d_r) or in ξ (`basis='xi'`).
- Interface nodes are duplicated.
- **C¹ is imposed by interface rows.** At the left copy the row is f_e − f_{e+1}; at the right copy it is ∂_ξf_e − ∂_ξf_{e+1}, using element-local derivatives. The ψ pair replaces the G rows and the ω pair replaces the F rows.
- `S.Dx` is block-diagonal (sparse copy in `S.Dxs`), so the Jacobian is sparse in ξ.

**Angular map.**
- `amap='sine'` is spec_core's a = 1 − δ(ξ) from DCHEB.
- `amap='const'` sets a = a0 (33: mild, a0 ≤ 0.5). a0 = 0 gives uniform θ.
- The outer ring (`omann.Ann`, Λ, DthL, symbol) is built with a(L), as before.

**Equations.**
- `resid` is spec_core's, copied line for line. There are two changes: the interface rows are added, and the ring flux uses the **dealiased** `cv = prod(DthL ψ_L, ω_L)`, which is the spec_core_dealias.patch fix, built in.
- The wall, ring, wake closure (`wake_Cm` plus the flux term), drag row and amplitude/phase rows are unchanged.
- CONJ (phase conjugation) is not supported and raises an error. Production already uses `set_conj(on=False)`.

**`prolong(S1, x1, S2)`** transfers between any pair of `Spec` and `SpecSE` grids.
1. Radial: Chebyshev evaluation element by element.
2. Angular: re-evaluation at the **same physical θ**. It solves φ₁ − a₁ sin φ₁ = θ, so the two grids may use different maps.
3. Time: Fourier resampling.

**`PcHarmSE`** is registered as `spec_newton.PCS['harmse']`.
- **Blocks:** per harmonic k = 0..K, the exact Jacobian at the time-mean coefficients, assembled as a sparse matrix. That includes the 3/2-dealiased φ-multiplication operators, the wall, interface and ring rows, and the linearised wake and flux rows.
- **Parity reduction:** the blocks are Fix(S)-reduced, so each is half size.
- **Factorisation and border:** each block is factored by SuperLU with the COLAMD ordering. The border (D, Om, Re) is handled by a 3×3 Schur complement.
- **What it is not:** it is time-mean like 'harm', not harmonic-coupled like 'harm2'.

## 2. Sandbox tests (`python3 test_spec_core_se.py t1|t2|t3|t4`; each run takes under 60 s)

| test | result |
|---|---|
| t1: E = 1, basis ξ, sine map vs **patched** spec_core `resid` (random states, N16/K2 and N24/K3, modes fixRe/eps, wake on) | **0.0 exactly** (bitwise identical) |
| t1: prolong from old N24 to SE(3×16, const 0.3, Np41) vs the exact field; round trip | 3.2e-9 and 6.2e-9. This is the source grid's truncation error (the field is not band-limited in φ at Np25); E = 1 identity prolong gives 1.9e-12 |
| t2 smooth field, max\|L2 f − r²Δf\|/max: E1-ξ at N 24/48/96 | 4.9e-7 / 1.7e-11 / 2.7e-10 (the last is the rounding floor) |
| t2 smooth field: E15-r, N_tot 135 / 195 / 255 / 375 | 1.2e-3 / 1.1e-5 / 8.8e-8 / 1.7e-9 |
| t2 model street (σ₀ = 1, λ = 9.5, Np 385): E1-ξ-sine at N_tot 97 | 3.9e-1 |
| t2 model street: E15-r-const(0.3), N_tot 135 / 195 / 255 / 375 / 495 | 1.6e-1 / 5.8e-2 / 1.4e-2 / 3.3e-5 / 7.6e-7 (spectral) |
| t3: Fix(S) equivariance \|R(Sx) − S R(x)\|/\|R\| (const 0.4, sine, uniform; 4 elements, K3, wake on) | 1.1e-15 |
| t4: forward check of PcHarmSE at a time-independent state, max_k \|B_k v_k − (Jv)_k\|/\|Jv_k\| | 1e-14 to 2e-14 (**B = J exactly**) |
| t4: \|P⁻¹Jv − v\| on Fix(S) v | 3e-9 (conditioning) |
| t4: Newton on a manufactured zero (4 elements, Np17, K2, periodic state, fixRe, wake on, 'harmse') | GMRES 3/3/6 its; \|R\| 1.6 → 1.6e-4 → 1.1e-8 → 6e-11; \|x − x*\| = 9e-10 |

Notes on t2:
- The E1-r constant-map rows are worse on the smooth field because a single r-polynomial on [1, 100] is poor. **Elements are what make the r-basis work.**
- The street test measures the second-derivative error, which is the strictest of the norms.

**`se_newton.py` smoke test.** The sandbox `orbit65_N24_Np25_K2.npy` goes to SE 7×8, Np25. The prolong, phase, Newton and save steps all run. This checks mechanics only: that file is not a zero of the model (\|R\| = 27 on its own grid).

## 3. `PcHarmSE` cost (measured, K = 0 block, parity)

| elements × degree, Np | block rows | nnz(LU) | time |
|---|---|---|---|
| 15 × 6, Np 33 | 3.5e3 | 7.8e5 | 1.7 s |
| 15 × 8, Np 49 | 6.6e3 | 3.0e6 | 13 s |

The fill is about Np·(Ne+1) per row. Extrapolating:
- **15 × 12, Np 145:** about 0.9 GB per k, a few minutes per k. At K = 8 that is about 8 GB.
- **33 target (15 × 16, Np 351):** about 9 GB per k, which matches 33 §3. SuperLU is single-threaded, so this is roughly 1 h per k. At that size, use static condensation (33 S2).

## 4. Pod commands

```
# copy scripts/{spec_core_se.py,se_newton.py,test_spec_core_se.py,spec_core_patched.py} to /workspace/fp/ (next to
# spec_core.py, spec_pc.py, spec_newton.py, omann.py of the run dir; spec_core may be patched or not -- SpecSE has the fix)
cd /workspace/fp && for t in t1 t3 t4; do python3 test_spec_core_se.py $t; done          # < 1 min each
# prolong the N72/K8 orbit (use the harm2-polished *_POL.npy if it exists) onto SE 15x12, Np145, const map a0=0.3; Newton
cd /workspace/orbit65v5 && nohup python3 -u /workspace/fp/se_newton.py orbit65v5_FF2_N72_K8_POL.npy 72 8 15 12 145 const 0.3 8 \
    > se15x12_Np145.log 2>&1 &
# then the resolution check on a second grid (compare St, drag and the k>=2 fields; 33 S0 decides N_tot, Np):
nohup python3 -u /workspace/fp/se_newton.py orbit65v5_FF2_N72_K8_POL_SE15x12_Np145.npy 72 8 15 16 193 const 0.3 8 ...
```

For the second run, `se_newton` needs a SpecSE→SpecSE start. Either extend the driver, or call `SE.prolong(S_a, x, S_b)` directly; it is supported.

The driver prints the |R| of the prolonged start, then St and drag after every step. It saves `*_SE15x12_Np145.npy` and `*_phiref.npy`.

## 5. Caveats

1. **'harmse' is time-mean.** On the strongly periodic N72 orbit, 'harm' needed hundreds of GMRES iterations (32 §2), and 'harmse' is expected to behave like 'harm'. If GMRES stalls (`linsolve` caps at 360 its), the next step is an SE version of harm2: coupled harmonics on Fix(S). Its per-k blocks and exact coupling terms follow directly from PcHarmSE's operators (Mop, Dxt, Dth). It is **not written yet.**
2. **Demodulation (33 d1) is not implemented.** Nothing in SpecSE blocks adding it.
3. **The interface derivative rows are unscaled** (∂_ξ). Row scaling does not change solutions, but it will matter for the certified-norm bookkeeping (22/23).
