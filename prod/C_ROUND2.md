# C_ROUND2: Group C, round 2 (Sept 25). Tail cutoff, GMRES preconditioner, integration fixes
Re = 50 only (ν = 0.04). Tests were tiny: each under 60 s CPU except where noted, and there were no production runs.
Labels: [PROVED] means the math is complete given its hypotheses. [INDICATIVE] means FD-orbit grid data. [OPEN] means not done.
Code: spec_tail2.py (A), spec_pc.py (B), and edits to spec_core, spec_ops, spec_residual and spec_newton (C). Pre-round-2 copies are in bak_round2/.

## Summary
| item | result |
|---|---|
| A. why M* = 234 | Two causes. (i) The analysis: C1c pays Θ_max² ≈ 4 everywhere. (ii) The data: M* is set at r ≈ 97, θ ≈ 1–2, off the wake. There the FD orbit has q = r²\|S\| ≈ 240, which is grid noise; the physical value is about 1. |
| A. new lemma | Lemma W (weighted high-pass Poincaré) and Lemma Φ′ (φ-dependent strain majorant) are [PROVED]. They replace Θ_max² by the local Θ² where the strain sits. |
| A. M* | FD data: 226, because the noise dominates. Wake-cone model: **51**; C1c's lemma on the same model gives 161 [INDICATIVE]. Rigorous only once q̂ comes from x̄. |
| A. k0 | Not loose inside the energy lemma. k0 = 52 with the FD sups. The 59 comes only from the +10% cushion. Rigorous k0 = ⌊Y0(x̄)/Ω⌋ + 1, expected 52–55. |
| A. new binding item | Q_ξ (radial tail) needs N ≳ 190–280 by energy. This is intrinsic to the far wake at R = 100. **B2 by dense block LU is infeasible at any of these sizes.** |
| B. preconditioner | Cause: FD ∂_φ on the mapped grid, plus FD ∂_ξ, plus a noisy matvec. Fix: spec_pc.PcHarm. **The tiny test reaches rel 5e-9; a toy orbit reaches 1e-6 in 30 its and 1e-10 in 45.** |
| C. integration | One δ (DCHEB), Np = 129, one filename family, C3 pass rule on cell_sup_bound. Two more C2 bugs were found and fixed (complex phiref, steady collapse). |
| smoke | `spec_newton.py smoke` passes, and `spec_newton.py e2e` **PASSES** (all stages, 14.6 s CPU). The physics gates cannot be tested at toy resolution (§D). |

## A. Tail cutoff (spec_tail2.py, 20 s CPU, log spec_tail2.log)

### A.1 Why M* = 234 and k0 ≥ 59
C1c has θ_φ = sup_ξ q̂(ξ)ε²/(ν(1−βε̄)²), with ε = Θ_max/(M+1) and q̂(ξ) ≥ sup_θ r²|S|.
- **Loose estimate 1 (analysis).** The per-slice Poincaré uses Θ_max = 2 − δ twice, once for dθ = Θdφ and once for ψ_θ = ψ_φ/Θ. It uses them at the same point where q is maximal. But the strain lives in the wake, where Θ ≈ δ + φ²/2 ≈ 0.1, so the Θ_max² ≈ 4 is a factor of about 400 in the local constant.
- **Loose estimate 2 (data).** Per-node FD strain q(ξ,θ) = sup_t r²|S| (spec_tail2.fd_nodes):

| r | θ = 0 | 0.05 | 0.11 | 0.26 | 0.82 | 1.83 | π |
|---|---|---|---|---|---|---|---|
| 12.9 | 8.9 | 21.5 | 34.2 | 16.1 | 1.4 | 7.2 | 0.39 |
| 55.7 | 3.5 | 83.8 | 19.0 | 49.5 | 7.1 | 43.9 | 1.4 |
| 100 | 121 | 101 | 154 | 202 | 235 | **243** | 2.5 |

  Off the wake (θ ≈ 0.8–1.8), q should be about C_D/(2π) ≈ 0.1–1. That comes from the potential field plus the Oseen source, whose |S| ~ 1/r². Instead q grows to 243 at r = 100. The 64×32 FD orbit is under-resolved there: 32 θ nodes, a constant map a = 0.75, and a φ-spectrum that is flat at m = 12–15 (C3). The values near the outer DtN ring are noise. **The C1c M* is set exactly at this point (r ≈ 97, θ ≈ 1.3–1.8).** With the new δ, C1c's lemma gives 229.
- **k0.** Y0 = a√(G_s/ν) + G = 1.381·9.23 + 6.82 = 12.75 + 6.82 = 19.57. This gives k0 = ⌊Y0/Ω⌋ + 1 = 52. The value 59 is the same lemma with every sup raised by 10%.
  - Checked sharpenings, all of which fail:
    - Hardy near the wall for the G term gives 18.9‖v‖ > 6.82‖v‖.
    - A Caccioppoli cutoff to localise ‖∇v‖ away from the wall strain costs ‖U‖/ℓ ≈ 1.4, and max|U| = 1.38 sits at r ≈ 1.2 anyway.
    - Time averaging and λ^|k| weights fail (round 7).
  - So k0 is intrinsic to the ∂_t-pairing lemma to within the cushion. The rigorous k0 needs interval sups of a, G_s and G on x̄ with no Re interval (Re = 50 only). Expected 52–55.

### A.2 Lemma W (weighted high-pass Poincaré) [PROVED]
Let ψ ∈ H¹(T) with ψ̂_m = 0 for |m| ≤ M. Let a ≥ 0, c ∈ C¹(T) with c > 0, and define
- c_min = min c;
- s = sup|c′/c|;
- h = sup a/c;
- e_J = Σ_{|j|>J}|ĉ_j|.

Then for every J ≤ M with D_J := (M−J+1)√(1−(e_J/c_min)²) − s > 0,

  ‖aψ‖ ≤ (h/D_J)·‖cψ′‖.

*Proof.* Put u = cψ.
1. T_Jc·ψ has only modes |m| > M−J. So the projection P onto |m| ≤ M−J satisfies Pu = P((c−T_Jc)ψ), which gives ‖Pu‖ ≤ e_J‖ψ‖ ≤ (e_J/c_min)‖u‖.
2. Hence ‖u′‖ ≥ (M−J+1)‖(I−P)u‖ ≥ (M−J+1)(1−(e_J/c_min)²)^{1/2}‖u‖.
3. cψ′ = u′ − (c′/c)u, so ‖cψ′‖ ≥ ‖u′‖ − s‖u‖ ≥ D_J‖u‖.
4. Finally ‖aψ‖ = ‖(a/c)u‖ ≤ h‖u‖. ∎

With a = c constant and J = 0 this is the plain Poincaré inequality (M+1)‖ψ‖ ≤ ‖ψ′‖.

### A.3 Lemma Φ′ (angular tail with a φ-dependent strain majorant) [PROVED modulo B_R, as C1c]
Setup (as in C1c §2):
- Take q̂(ξ,φ) ≥ sup_t r²|S̄| pointwise, and put p = e^{−2ξ}q̂, ℓ = ln q̂, c = (q̂/Θ)^{1/2}.
- The loss term is ∫|S̄||v|²dA ≤ J := ∫p|∇_fψ|².
- Integrating by parts: J = −∫pψΔ_fψ − ∫ψ∇p·∇ψ + B_R.

Per slice (fixed ξ):
- ∫p²w⁻¹ψ²dθ = w‖(q̂Θ^{1/2})ψ‖²_{dφ}.
- ∫pψ_θ²dθ = w‖cψ_φ‖²_{dφ}.
- ∫|∇p|²p⁻¹ψ²dθ = w‖a₂ψ‖², with a₂² = q̂Θ[(ℓ_ξ + c_map ℓ_φ − 2)² + ℓ_φ²/Θ²].

Lemma W then gives:
- K1(ξ) = sup_φ(q̂^{1/2}Θ)/D_J;
- K2(ξ) = sup_φ(Θ²(ℓ_ξ + c_map ℓ_φ − 2)² + ℓ_φ²)^{1/2}/D_J;
- J ≤ sup K1²‖ω‖²/(1 − sup K2)².

**Result: Re⟨Lv,v⟩ ≥ ν(1−θ_φ)‖ω‖² with θ_φ = sup K1²/(ν(1−sup K2)²).** C1c's Lemma Φ is the case q̂ = q̂(ξ), J = 0, where sup_φ(q̂^{1/2}Θ) = q̂^{1/2}Θ_max.

**Rigour chain once x̄ exists:**
- q̂: an interval sup of r²|S(x̄)| on cells, followed by the Lipschitz-cone and Gaussian-smoothing majorant of spec_tail2.envelope. The smoothing adds (λ_ξσ_ξ + λ_φσ_φ)√(2/π), so the result is still ≥ the cone and |ℓ_ξ| ≤ λ_ξ, |ℓ_φ| ≤ λ_φ exactly.
- e_J, s, h: interval evaluations of an analytic weight.

### A.4 Numbers [INDICATIVE]
| strain data | lemma | M* (θ_φ ≤ ½) | binding point |
|---|---|---|---|
| FD grid (C1c) | C1c Φ | 229 (new δ) | r ≈ 97, off the wake |
| FD grid | Φ′ | 226 | same (noise dominates) |
| model: FD for r ≤ 5 and in the wake cone \|θ\| ≤ (2+3√(2νr))/r, q = 2 elsewhere | C1c Φ | 161 | r ≈ 92, in the wake |
| same model | **Φ′** (λ_φ = 3, λ_ξ = 2) | **51** (θ = 0.48, sup K2 = 0.15) | r ≈ 92, in the wake |

- The model keeps the FD wake-cell values, which are themselves noisy and probably high, so it is conservative in the wake.
- The coupling buffer with the new δ: ρ_max = 0.695 (δ_min = 0.0628), so b = 24 gives s(b) ≤ 1e-3. Hence **M_fin = 51 + 24 = 75 per parity** (full-circle Nφ ≈ 151), against C3's 64.

### A.5 Q_ξ (radial tail) is now binding [leading order; OPEN rigorously]
Lemma W transfers to the Legendre complement in ξ: replace e_J by the best degree-J polynomial approximation of c. At leading order it needs λ_ξ ≥ (2 sup q̂/ν)^{1/2}, so N ≳ (L/2)(2 sup q̂/ν)^{1/2}:
- **279** (FD data);
- **188** (model).

Localising in θ does not help, because the per-line constant is set by the wake line. Physically, at r ≈ 100 the wake strain is |S| ~ 1/r, and energy control needs a radial scale below √(ν/2|S|) ≈ 1, while Legendre in ξ = ln r resolves only rL/(2N).

Lever: a radial variable with ds/dξ ∝ λ_needed(ξ), for example √r. This gives N ≈ ½∫(2q̂/ν)^{1/2}dξ ≈ **97** (model), but it changes the radial basis of C1a and C2. [OPEN]

### A.6 B2 (finite core) size and cost
Real unknowns in Fix(S) ≈ 2 fields × (N+1) × (2k0−1) × M_fin. The spatial block is s = 2(N+1)M_fin, with dense block-banded LU (harmonic bandwidth p = 5 complex).

| case | N+1 | M_fin | k0 | unknowns | block s | LU storage ≈ k0(2p+1)s²·16 B | flops ≈ k0·p²·(8/3)s³ |
|---|---|---|---|---|---|---|---|
| C1c (M* = 234, b = 40) | 65 | 274 | 59 | 4.2e6 | 35 620 | 1.3e13 B | 2e17 |
| Φ′ model, N = 64 | 65 | 75 | 52 | 1.0e6 | 9 750 | 8.7e11 B | 3e15 |
| Φ′ model + Q_ξ (N = 188) | 189 | 75 | 52 | 2.9e6 | 28 350 | 7.4e12 B | 8e16 |
| Φ′ + √r radial (N ≈ 97) | 98 | 75 | 52 | 1.5e6 | 14 700 | 2.0e12 B | 1e16 |

**What fails:** none of these fits a laptop, since memory is 0.9–13 TB. Φ′ cuts the C1c case by about 15× in memory and 55× in flops. But B_REDUCTION's "~3·10³ block, hours" assumed a much smaller spatial block. B2 needs a structurally different certificate: for example a Neumann or Schur argument around the harmonic-block inverse of §B, with the harmonic coupling bounded explicitly. Its blocks do not couple harmonics, so storage is k0·s²·16 B instead of k0(2p+1)s²·16 B; that is still about 80 GB at s = 9750. Round 6 warns that this coupling is O(1) at the mean flow, so it is not solved here. [OPEN]

### A.7 Still open in the tail
- B_R: the outer boundary terms.
- q̂ from x̄: an interval sup.
- Q_ξ rigorous: Legendre version of Lemma W, or the radial map.
- The ℬ embedding constant (ASM R4).
- The B2 certificate strategy (A.6).

## B. GMRES preconditioner (spec_pc.py; spec_newton --pc harm, now the default)

### B.1 Diagnosis
Tiny test: N16 Np21 K2, manufactured state, exact J by columns, rhs = −F(x). "harm" means time-mean coefficients with harmonics decoupled.

| preconditioner | GMRES its to 1e-6 (no restart) | eig(A⁻¹J): Re < 0 | \|ev−1\| > ½ | \|ev\| range |
|---|---|---|---|---|
| old spec_core.precond (FD ξ, FD φ) | not reached (1.7e-5 at 200) | 71 | 1278/3573 | 0.17–34 |
| FD ξ + FD φ, exact boundary rows | not reached (7.5e-3) | 92 | 1707 | 0.18–381 |
| exact ξ, FD φ | not reached (2.7e-4) | 70 | 1098 | 0.12–376 |
| FD ξ, **exact Fourier φ** | 121 | 39 | 635 | 0.22–31 |
| exact ξ + φ, time-coupled | 26 | 4 | 95 | 0.20–6.8 |
| **exact ξ + φ, time mean (harm)** | **31** | 4 | 100 | 0.20–6.6 |

- **Cause 1 (main).** Second-order FD in φ on the sine-mapped grid is not spectrally equivalent to the Fourier operator. Θ runs from δ to 2−δ, and advection plus Θ⁻²∂_φ² at high m gives eigenvalues that are negative or spread. Boundary-row stencils, the missing c = a′sinφ/Θ cross terms, and time coupling are all secondary.
- **Cause 2.** FD in ξ degrades with N. At N32 Np41 K3, 3/5/7/9-point FD ξ stalls at 1e-3 to 1e-5 after 300 its, while exact ξ needs 34. The flow is advection-dominated in ξ at large r, and the ψ–ω wall coupling makes it worse.
- **Cause 3 (found while testing the orbit).** The central-difference matvec with a single step t = 1e-4|x|/|v| has a rounding floor of about 2e-10 relative. With gtol = 1e-10 **every** solve ran to the 360-iteration cap. At a toy orbit it also broke the Om/Re directions when t was enlarged.
- Missing bordering rows were **not** a cause. The old code already had exact drag and amplitude rows.

### B.2 Fix (implemented)
- **P = spec_pc.PcHarm.** For each harmonic k = 0..K a complex block B_k is built:
  - it is the exact spectral (Chebyshev ξ, Fourier φ) linearisation about the *time-mean* coefficient fields, with ∂_τ → ikΩ;
  - the wall rows and the outer DtN rows are exact (they are harmonic-diagonal in resid);
  - each block is restricted to its Fix(S) φ-parity subspace, which quarters the memory;
  - it is assembled directly as dense reduced operators, with row and column equilibration before the LU.
- The border (D, Om, Re columns; drag, amplitude and Re rows) is handled by a 3×3 Schur complement, which costs three block solves at set-up.
- The P for 'harm' is built once per Newton call and reused.
- **Matvec:** DF·v = DF_fields·v_f + Σ_s v_s·DF·e_s.
  - The field part is exact for any step, because resid is quadratic in (ψ, ω), so it uses t = 0.1|x|/|v_f|.
  - The three scalar columns use central differences with h = 1e-4·max(1, |x_s|).
  - Accuracy against the exact J: 8.9e-13.
- **GMRES** runs with gtol = 1e-9 and atol = 3e-12·√n, the measured absolute floor.
- Rejected variants: complex64 factors, even equilibrated (its 50–88, stalls at 1e-5), and FD ξ.

### B.3 Tests
| test | result |
|---|---|
| manufactured N16 Np21 K2, fixRe (smoke) | harm: **41 its, rel 5.1e-9**, Newton error 3.3e-6 against a 1e-3 bump. fd: rel 6.7e-3. spec: rel 1.0e-2 |
| manufactured, harm, N16/24/32 | 31/35/34 its to rel < 1e-6 (resolution-independent); fluctuation ×3 gives 48 its |
| **toy periodic orbit** (Re 52.2, \|⟨φ_ref,ω₁⟩\| = 1.08, fixRe) | P⁻¹-spectrum on Fix(S): 35 outliers, min \|ev\| = 0.067 (the slow amplitude/Floquet mode). **30 its to 1e-6, 38 to 1e-8, 45 to 1e-10.** No deflation needed. At Re 50 the orbit is 3.7 above Re_c, not 0.55 as in the toy, so the slow mode (predicted 2σ_r ≈ 0.014) should be easier, not harder |
| cost at N40 Np49 K5 (low res) | build 5.9 s, pc solve 0.05 s, factors 0.39 GB, maxRSS 0.76 GB |

Memory for the factors is **16(K+1)(N+1)²Np² bytes**:

| resolution | factor memory |
|---|---|
| N64 Np129 K8 | **10.1 GB (does not fit this 7 GB box)** |
| N48 | 5.8 GB |
| **N40** | **4.0 GB** (LU ≈ 9 × 5 s) |
| N36 | 3.3 GB |

### B.4 Other C2 bugs found and fixed
1. **phiref prolongation dropped the imaginary part.** cheb_coeffs and fourier_resample are real-only. So the phase row changed under prolongation: |F(x_pad)| was about 0.8 even for identical grids. Real and imaginary parts are now resampled separately.
2. **Steady collapse.** A fixRe solve can converge to the steady state: ω₁ = 0 with Om arbitrary, which is a singular family. Three tiny runs gave three different "orbits". There is now an amplitude guard after stage C (abort if |⟨φ_ref,ω₁⟩| < ¼ of the last ε).
3. **Newton at the rounding floor** could climb, from 1e-9 to 8e-6. A non-decreasing step is now rejected below 1e-7.
4. **The K gate** accepts |F(x_pad)|_∞ < 1e-9 as "nothing to solve". Otherwise it still requires rel < 1e-6 and h < ½.

## C. Integration fixes (done)
1. **One δ.** `spec_core.DCHEB` holds the dyadic Chebyshev-in-s coefficients (×2⁻⁵⁰) of C3's degree-4 fit of 0.25e^{−0.3ξ}. It equals the monomial form to 1.2e-15, lies in [0.06282, 0.249979], and has max deviation 2.1e-5.
   - `spec_core.delta/ddelta` evaluate it, and a′ = −δ′ replaces the old `0.5*d`.
   - `spec_ops.delta_poly` returns its monomial form.
   - `spec_residual.delta_poly` and `Metric` (ND = 4) return DCHEB itself, so the C1a metric is exactly the C2 map.
   - `outer_rows_float` asserts equality instead of monkey-patching.
   - spec_tail and spec_tail2 use it.
   - spec_ops_test, spec_residual_test and spec_newton smoke all pass. The spec_ops_test "F Fix(S) defect 1.6e-1 at K = 2" line is pre-existing: it is the undealiased τ-product in spec_ops.F and was the same before the change.
2. **Np = 129** (odd, M = 64 per parity = C3's 128) in the proposed command.
3. **Filenames:** spec_newton writes spec_orbit_Re50{.npy, _low.npy, _pad.npy, _phiref.npy} and spec_orbit_Re50.json. The json holds N, Np, K, Re, Om, D, the residual, the DCHEB integers and the C3 tail. spec_residual reads spec_orbit_Re50.npy; checked on a tiny output: reader, Fix(S) defect and metric all OK.
   - The withdrawn spec_orbit.py also writes that name. **Do not run it.**
4. **C3 pass rule:** `spec_residual.py` main uses method='cell' (cell_sup_bound). The rule is now "MAX interior Y_om (cell_sup_bound) ≤ 1e-6", not the Wiener sum. The C3 φ-tail diagnostic (Σ_{|m|≥M−7}(1+νm²)|c_m| / max|ω_k|) is printed at stage N and stored in the json.

## D. Smoke tests
- `python3 spec_newton.py smoke`: 8 s, PASS.
  - Equivariance 4e-15.
  - harm rel 5e-9.
  - Prolong identity 1e-13.
- `python3 spec_newton.py e2e`: **PASS, 14.6 s CPU, 0.12 GB.** It runs every stage:
  - H: FD Hopf 32×32, parity 1e-13.
  - S: steady ramp to Re_c, |R| ≤ 5e-11.
  - C: 9 ε-steps with 2–3 Newton its each; fixRe Newton 5e-4 → 2e-6 → 7e-11 with 40/32 GMRES its.
  - P, K, N.
  - Save, json, and the C1a reader.
- The toy target is Re = 52.2, because the toy grid's spectral Re_c ≈ 51.6 > 50. For the same reason a toy run at 50 collapses to steady (bug 2).
- **Not testable at toy size:**
  - The St gate against FD: toy St is 0.092 against 0.1217.
  - A Kantorovich pass across a real resolution jump: 16,21,2 → 20,25,3 gives |F(x_pad)| = 2e2 and h = 3.4e3. The run ABORTs correctly (exit 3), because the toy orbit is under-resolved.
  - The production memory, which is only extrapolated.

## E. What fails / open (for the referee)
1. B2 by dense block LU is infeasible (A.6). The certificate strategy for the finite core must change.
2. Q_ξ needs N ≈ 190–280, or a √r radial basis (A.5).
3. M* = 51 is a model number. The rigorous value needs q̂ from x̄.
4. B_R is still open.
5. The production N64 does not fit in 7 GB with the exact harm preconditioner. The proposal uses N = 40 in ξ, which is unverified. C1a (the continuum residual) is the check; if it fails, the next steps are N48 on a ≥ 12 GB machine or a ξ-coarsened preconditioner.
6. β and L in the Kantorovich gate are still estimates.
