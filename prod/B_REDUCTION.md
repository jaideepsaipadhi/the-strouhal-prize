# Group B — the linear inverse / certified core: mathematical reduction (Sept 26)
Constants: ν = 0.04 (Re = 50, radius 1), Ω ≈ 0.382, ‖U‖∞ = 1.18, G_s = 2.84, orbit harmonic ratios |ω̄_j| = 28.5, 1.25, 0.152, 0.0188, 2.3e-3, 2.7e-4, 3.2e-5.

## B5 (pivoting in the trailing block): DISSOLVED
Rigour never uses the factorization being exact. It uses only the a-posteriori defect ‖I − A·DF‖ ≤ ‖A‖·‖DF − L̃Ũ‖, which is certified by the Higham backward-error bound or by a direct residual. That holds for ANY pivoting strategy: a pivoting choice changes cost and fill-in, never validity. **Rule:** pivot within each harmonic block (to preserve block-banded fill), then certify the defect a posteriori. Nothing to prove.

## B4 (L²-velocity → weighted-sup output): REDUCED to an explicit, k-uniform constant
Fact first (quadrature, seconds): a direct sup-norm perturbation of the heat resolvent FAILS. With ∫|K₀(e^{iπ/4}s)|s ds = 1.739 and ∫|K₁(e^{iπ/4}s)|s ds = 2.390, the advection factor is ‖U‖·2.39/√(νkΩ) = 10.2 (k = 5) and still 3.8 at k = 36, and it only drops below ½ for k ≳ 2000. Advection must be handled by the skew L² energy (Lemma 1), so the conversion is necessary.

**Conversion lemma.** For (ikΩ − L)v = f with kΩ > Y₀:
- ‖v‖₂ ≤ ‖f‖₂/(kΩ − Y₀) and ν‖∇v‖₂² ≤ G‖v‖₂² + ‖f‖₂‖v‖₂ (Lemma 1).
- Local elliptic regularity on unit disks B: νΔv = ikΩ v + U·∇v + (v·∇)Ū − f.
- Hence ‖v‖_{H²(B)} ≤ C_ell ν⁻¹(kΩ‖v‖ + ‖U‖∞‖∇v‖ + ‖∇Ū‖‖v‖ + ‖f‖)_{L²(2B)}.
- Sobolev: H² ⊂ L∞ in 2-D with explicit C_S.
- The weights W vary by a factor ≤ e^{O(1/√r)} on unit disks.

Result:
  sup W²|ω| ≤ C_S C_ell C_W ν⁻¹ · [ kΩ/(kΩ − Y₀) + ‖U‖√(G/ν)/(kΩ − Y₀) + … ] · ‖f‖_Y.
The bracket stays **bounded as k → ∞**: it tends to 1 plus O(k^{−1/2}). So the conversion costs a fixed factor ≈ C·ν⁻¹ = 25·C, not a growing one. Still to supply: the explicit C_S (the 2-D H² → L∞ constant on a unit disk, classical) and C_ell (interior H² estimate), plus the local L²(2B) ← weighted-sup data embedding. These are textbook constants.

## B1 / B2 (core size): the energy threshold is intrinsic; the cost is in the core, and it is feasible
- Y₀ ≈ ‖U‖∞√(G_s/ν) + (stretching) comes from the only non-skew advective pairing. The material-derivative pairing gives the same threshold, because D_t-small modes carry |∇v| ≳ kΩ|v|/U and are then damped only once ν(kΩ/U)² > G_s, i.e. again kΩ ≳ U√(G_s/ν). **So k₀ ≈ 35 at Re = 50 is intrinsic to energy methods**; it is not slack.
- **Corrected Schur closure.** The closure uses ‖P_cut A⁻¹ P_cut‖, the band block of the core inverse at the cut, NOT the global ‖A⁻¹‖ ≈ 100 (which is set by k ≤ 2). "Band-Schur needs ~200 harmonics" used the global value.
  - The honest caveat: exponential-weight (Combes–Thomas) off-diagonal decay is weak here (rate ~1/(‖A⁻¹‖·coupling) ≈ 0.008 per harmonic). So the band block must be READ OFF the certified core, which is cheap once the LU exists, not estimated a priori.
- **Coupling bandwidth.** The orbit coupling through v̄_j decays like 0.12^j. Truncating the certified block-banded operator to bandwidth 5 leaves a remainder ≲ ‖A⁻¹‖·2Σ_{j≥6}|v̄_j|/|ω̄₁|-scaled ≈ 100·2·(3.2e-5+…)/… ≈ 0.01, handled by Neumann.
- **Size (B2).** ~36 harmonics × Fix(S)-halved spatial block (~3·10³) ≈ 1.1·10⁵ unknowns, block-banded with bandwidth 5.
  - Block LU cost ≲ 36·5²·(3·10³)³/3 ≈ 8·10¹² flops dense-block. That is hours on a laptop and much less with sparse spatial blocks.
  - The defect certificate is O(nnz).
  - **Feasible; it is a laptop MORNING_RUNS candidate once x̄ exists.** The risk "computationally infeasible" is downgraded to "hours".

## B3 (low bordered block k = 0, ±1, ±2): one real warning
PHASE_BORDER.md data (old FD orbit, raw variables):
- unbordered σ_min = 1.15e-9, with the next singular value 1.84e-7;
- bordered σ_min = 5.07e-8, which is still BELOW that next value.

The phase direction is removed, but the bordered block has a small singular value of ~5e-8 relative to σ_max ~ 9e3 (cond ~ 1e11 in raw variables).
- Before trusting B3, **diagonally rescale rows and columns to the NK norms.** In raw variables the ψ/ω/border rows differ by orders of magnitude, so σ_min is not yet meaningful.
- If a genuinely small singular value survives the rescaling, it signals a near-degenerate direction, and NK would fail at this orbit. Candidates: the amplitude mode of the Hopf branch, or a discretization artifact of the under-resolved FD orbit.
- **This must be checked first on the spectral orbit (MORNING_RUNS candidate).**

## Net for B
- B5: dissolved.
- B4: a uniform conversion constant ~25·C (textbook constants to insert).
- B1: the closure uses the band block, read off the certificate.
- B2: feasible in hours (a laptop run after x̄).
- B3: the scaled-σ_min check is the one genuine risk left in B.

## Round 2 (Sept 26): further reductions

### B4: closed up to orbit sups; no Sobolev/elliptic textbook constants needed
**2-D Agmon inequality with an explicit constant.** For v on R²,
  ‖v‖_∞ ≤ ½ ‖v‖₂^{1/2}‖Δv‖₂^{1/2}.
Proof: ‖v‖_∞ ≤ (2π)^{−2}∫|v̂| and Cauchy–Schwarz with weight (a + |ξ|⁴); then ∫_{R²}dξ/(a + |ξ|⁴) = π²/(2√a); choose a = ‖Δv‖²/‖v‖². No localization is needed: we work with global L².

**Chain (vorticity form, harmonic k, kΩ > Y₀).**
1. Velocity energy (Lemma 1): ‖v‖₂ ≤ ‖f‖/(kΩ − Y₀). Also ‖ω‖₂ = ‖∇v‖₂ ≤ ν^{−1/2}(G‖v‖² + ‖f‖‖v‖)^{1/2}.
2. Vorticity energy (advection is skew): ν‖∇ω‖² ≤ ‖∇Ω̄‖_∞‖v‖‖ω‖ + ‖curl f‖‖ω‖.
3. Vorticity equation: ν‖Δω‖ ≤ kΩ‖ω‖ + ‖U‖_∞‖∇ω‖ + ‖∇Ω̄‖_∞‖v‖ + ‖curl f‖.
4. Agmon: ‖ω‖_∞ ≤ ½(‖ω‖‖Δω‖)^{1/2}.
5. Weights: apply the chain to W²ω. The commutators involve |∇W|/W ≲ r⁻¹ and |ΔW|/W ≲ r⁻², so they give explicit small corrections.
6. Data: ‖f‖₂ ≤ ‖W^{−4}‖₂·‖f‖_Y = **0.2851**‖f‖_Y, and ‖W²f‖₂ ≤ ‖W^{−2}‖₂·‖f‖_Y = **1.718**‖f‖_Y. Both are exact exterior integrals over r ≥ 1.

**Result.** The X-bound on high harmonics is an explicit algebraic function of (kΩ, Y₀, G, ‖U‖_∞, ‖∇Ω̄‖_∞, ν). It stays bounded as k → ∞; after the ν factors the leading size is ~ν^{−1}. The only remaining inputs are the orbit sups ‖U‖_∞ and ‖∇Ω̄‖_∞ (interval evaluation on x̄).

### B3: the small raw σ_min is predicted to be scaling, not degeneracy; the physics fixes the true scale
For a stable limit cycle, the bordered periodic operator is invertible iff the Floquet multiplier 1 is simple. The nearest other exponent near threshold is the **amplitude-relaxation rate 2σ_r**. Here σ_r = Re ν′·(Re − Re_c) = 1.953e-3·(50 − 46.344) = 7.1e-3, so 2σ_r = **0.0143**, with multiplier e^{−2σ_r T} = 0.79 over one period. That is far from 1.

Predictions:
- (i) After scaling to the NK norms, σ_min ≈ 2σ_r ≈ 0.014. The raw 5e-8 is the ~1e11 row/column scale disparity.
- (ii) **‖A⁻¹‖ ≈ 1/(2σ_r) ≈ 70.** This matches the FD indications 52–100. The large low-block inverse is explained physically: it is the slow amplitude mode, not a defect.
- (iii) Caveat: the linear extrapolation of ν′ from Re_c to Re = 50 is indicative. Landau saturation may shift 2σ_r by O(1) factors, but it cannot make it zero on a stable branch.

**Optional lever:** swap the unknowns (fix the amplitude ε, make Re the unknown). This borders out the amplitude direction and removes the 1/(2σ_r) factor from ‖A⁻¹‖. It would then need a 1-D argument to hit Re = 50 exactly: two NK certificates bracketing Re = 50 plus monotonicity of Re(ε). Not needed, since the NK budget tolerates ‖A⁻¹‖ up to ~2e4.

### B1: closed by construction
‖P_cut A⁻¹ P_cut‖ is a by-product of the B2 factorization (extra solves only on the ≤ 2K boundary harmonics). No separate item.

### B2: unchanged, and the only computation left in B
The cost estimate stands (~1e5 unknowns, bandwidth 5, hours). Its expected output is now PREDICTED: ‖A⁻¹‖ ≈ 70, dominated by the amplitude mode. That gives a sanity check on the certificate when it runs.

## Status of B
- B5: dissolved.
- B4: closed modulo two orbit sups.
- B1: by construction.
- B3: the risk is downgraded to a prediction (σ_min,scaled ≈ 0.014, ‖A⁻¹‖ ≈ 70), to be confirmed by the first scaled check on x̄.
- B2: the one computation (hours, laptop, after x̄).
