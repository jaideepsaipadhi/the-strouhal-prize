# Items 4 and 5 — mathematical attack (Sept 26, Re = 65, nu = 2/65). UNREFEREED draft.

## Item 5 — exterior closure for k != 0: the circulation (m = 0) row is an EXACT LOCAL IDENTITY
Setting. Ring r = R, exterior r > R. Harmonic k != 0 of the vorticity equation, integrated over the exterior,
with omega -> 0 at infinity (true for the time-periodic part: exterior k-harmonic decays along the wake by viscous
spreading + oscillation):
    i k Om * int_ext omega_k dA = F_k,   F_k = oint_{r=R} [ (u . n) omega - nu d_r omega ]_k  R dth         (Kelvin / flux)
(the Poisson-bracket term integrates to the boundary flux; no exterior data appear).
psi ring row, m = 0 Fourier mode in theta: for sources outside the ring the exterior-vorticity part of psi contributes
exactly (1/2pi) int_ext omega_k dA to  d_xi psi_0  (Green's function, m=0 term), and Lam annihilates constants. Hence
    (R1)  d_xi psi_{k,0}(R) = F_k / (2 pi i k Om)       EXACT, and local in ring data (psi, omega, d_r omega on r = R).
Consequences.
- The ledger's "odd-k deficit-coupled DtN + k=1,3 first-moment rows" is REPLACED by (R1): the first moment (circulation)
  needs no exterior model at all. The "circulation flux decays over ~170/k^2" issue disappears: the row does not integrate
  along the wake, the conservation law does it for us.
- Numerically (PHI_RESOLUTION.md) this term moved Re_c by ~10 units — it was the dominant exterior effect.
- Include the diffusive flux -nu d_r omega (local, one Chebyshev row); dropping it was a ~0.1-Re-unit modelling error.
Remaining exterior part for k != 0: the m >= 1 modes,
    C_{k,m} = (1/2pi) int_ext (R/r')^{|m|} e^{-i m th'} omega_k dA'.
The kernel weight (R/r')^{|m|} makes this LOCALISED: in the wake r' ~ x, and |omega_k| is bounded by the exterior far-wake
(group-A OU) machinery. Error lemma (sketch): if the exterior omega_k is modelled by Oseen advection with U = 1 and the true
one differs by delta omega with  |delta omega(x, .)| integrated across the wake <= c_A A x^{-1/2} gamma_R  (deficit A e^{-tau/2}
correction, A = D/sqrt(4 pi nu) ~ 2.30), then
    |delta C_{k,m}| <= (c_A A gamma_R / 2pi) int_R^inf (R/x)^{|m|} x^{-1/2} dx = c_A A gamma_R R^{1/2} / (2pi (|m| - 1/2)),
finite for every m >= 1, summable against the (R/r)^{|m|} decay of the interior response. So the k != 0 closure is:
    exact (R1)  +  m >= 1 Oseen kernel  +  explicitly bounded deficit remainder.
Open: the constant c_A (from the group-A far-wake inverse, Gamma_g-type) and the interior sensitivity to ring m >= 1 data
(already measured small: k != 0 eta ~ 0.05 in the DtN-coupled architecture).
k = 0: F_0 = 0 exactly (steady: no net vorticity flux) and in Fix(S) the steady wake is odd in y, so the m = 0 row is
trivially exact; the k = 0 exterior (m >= 1) IS the group-A far-wake theorem (ledger item 7). No separate k = 0 DtN item.
=> Item 5 reduces to: (a) code (R1) with diffusive flux in resid + preconditioner (now in spec_core.set_wake, convective part
   only — add -nu d_r omega), (b) the constant c_A from group A, (c) interior m >= 1 sensitivity bound.

## Item 4 — B2 coupled certificate without a dense LU
Structure. DF(x-bar) in harmonics: diagonal blocks L_k = i k Om + L_0 (mean flow), couplings E_{k,k-j} = N(x-bar_j, .) with
|x-bar_j| ~ rho^{|j|}, rho ~ 0.27 at Re 65. The j = +-1 coupling is O(1) (why block-diagonal Neumann failed, theta ~ 40-100).
Plan.
(1) A_b = inverse of the BLOCK-BANDED truncation DF_b (couplings |j| <= b, b = 1 or 2), computed by block Schur recursion in
    k (block-tridiagonal / pentadiagonal Thomas). Cost ~ k0 (2b+1) m^3 with m ~ 4.2e3 (N64 x Np65, Fix(S)):
    b = 1: ~1e14 flops ~ 30-60 min on a laptop; memory streamed (one Schur complement at a time; LU factors to disk, ~16 GB).
    No dense 1e6 x 1e6 object is ever formed.
(2) Rigour a posteriori (standard NK split):
       Z1 <= || A_b (DF - DF_b) ||  +  || A_b DF_b - I ||.
    Second term: blockwise defect of the recursion, bounded by Higham gamma_n |L||U| per block (O(nnz), already built for D5).
    First term: couplings |j| > b, of size ~ C_N rho^{b+1}/(1-rho) * sup-norm of x-bar_j. Needs || A_b || small in the
    directions these couplings hit.
(3) The large norm of A is ONE direction (slow amplitude mode, ~1/(2 sigma) ~ 17 at Re 65; phase mode removed by the border).
    Split A_b = A_fast + (rank one) via the left/right slow vectors (bordering). Then
       || A_b (DF - DF_b) || <= || A_fast || * eps_b  +  | < l_slow, (DF - DF_b) r > |-type scalars,
    the scalars being finite inner products computable exactly. With || A_fast || = O(1-5) (to be MEASURED, ledger item 6)
    and eps_b ~ rho^2 C ~ 0.07 C (b = 1) or rho^3 C ~ 0.02 C (b = 2), Z1 < 1 is plausible — this is the quantitative test.
(4) Tail k > k0: unchanged (Lemma-1 L2 resolvent, Schur complement onto the tail, C tiny since x-bar tail tiny).
Why this beats the old B2 estimate (0.9-13 TB): the only coupling treated exactly is the banded one; everything beyond is a
rho-small perturbation, and the only large inverse direction is rank one and handled by an exact scalar.
Open / risks: || A_fast || unknown (item 6); C_N (coupling operator norm in the NK norm, includes derivatives — must use the
parabolic gain ||grad L_k^{-1}|| ~ (nu k Om)^{-1/2} and a Hardy inequality near the wall so that v . grad omega_1 is bounded by
sup(d |grad omega_1|) rather than sup|grad omega_1|); second small singular value (1.84e-7 at Re 50) may be a second slow
direction -> then rank two.

## Referee report (Sept 26)
### Item 5
**(a) R1 is exact: STANDS. But the justification given is the wrong one, and it hides a decay assumption. Use the interior/wall route instead, which needs no exterior information at all.**
- Signs check out:
  - With u = (∂_yψ, −∂_xψ): u_θ = −∂_rψ, so Γ(R) = −2π·d_ξψ_0.
  - The flux into the exterior is F = ∮[(u·n)ω − ν∂_rω]R dθ with n = e_r ✓.
  - u·∇ω = ∇·(uω) because div u = 0 ✓.
  - For k ≠ 0, ikΩΓ = −F gives d_ξψ_0 = F/(2π ikΩ) ✓.
- The draft's route integrates over the EXTERIOR and needs the flux through r = Λ → ∞ to vanish. The stated reason ("decays by viscous spreading + oscillation") is FALSE:
  - spreading preserves ∫ω dy;
  - oscillation is not decay;
  - the only decay of ∫ω_k dy is the s₊ branch, e^{−νk²Ω²x}, the 170/k² length.
  - So this route smuggles in exactly the "circulation flux decays over ~170/k²" statement that it claims to remove.
- **Correct route: the interior.**
  - Integrate the k-th vorticity harmonic over R_int = {1 < r < R}: ikΩ∫_int ω_k = −F_k + ∮_wall ν∂_nω_k ds.
  - Stokes with no-slip gives Γ(R) = ∫_int ω_k.
  - The single-valued pressure gives ∮_wall ν∂_nω ds = ∮_wall ∂_sp ds = 0 (tangential momentum at the wall).
  - Hence R1 holds with **no exterior hypothesis**. Equivalently, R1 ⟺ ∮_wall ∂_nω_k = 0: the classical integral constraint for ψ-ω on a doubly connected domain.
- Recommendation: state it this way. Optionally impose the equivalent wall form (it has no 1/(kΩ) factor and is better conditioned), and check that the two agree to rounding at the discrete level.

**(b) "Replaces the deficit-coupled DtN and the first-moment rows": PATCH.** It replaces the CIRCULATION rows (m = 0 / first moment) only. The deficit coupling of the m ≥ 1 exterior modes is NOT replaced. That is (c), and (c) is where the difficulty now sits.

**(c) m ≥ 1 remainder bound: FAILS as stated.** There are two problems.

1. **The δω ~ x^{−1/2} hypothesis is wrong.** The deficit ΔU ~ A x^{−1/2} changes the local wavenumber. The PHASE error then accumulates, Δφ(x) ≈ kΩ∫ΔU dx ≈ 2kΩA(√x − √R), so it GROWS like √x.
   - At k = 1, Om ≈ 0.42, x = 200: Δφ = O(5-7 rad).
   - Hence |δω| = O(|ω|) (bounded by 2|ω|), not O(x^{−1/2}|ω|).
   - With ∫|ω_k|dy ≲ γ_R e^{−(x−R)/L_k}, where L_k = 1/(νk²Ω²):
     - m ≥ 2: |δC_m| ≤ γ_R R/(π(m−1)). Finite, but O(1) relative, not small.
     - **m = 1:** (1/2π)∫(R/x)·2γ_R dx diverges logarithmically without the e^{−x/L_k} decay. With it, the bound is ≈ (γ_R R/π) ln(L_1/R + 1), about 0.3γ_R R at Re 65. So m=1 needs the certified far-wake decay of the k-harmonic, which is group-A-type input for k ≠ 0 (the OU/s₊ branch). This is a hidden decay assumption, and it is not yet a ledger item.
2. **Structural problem: a modelling remainder is not an NK term.** If the ring row carries an approximate C_m, then x̄ solves a DIFFERENT problem. A bound on δC_m does not enter Y or Z unless the exterior is part of the certified operator.
   - Keep the D3 architecture: the exterior enters through the exact coupling T_R, with η = ‖T_R^{−1}Δ_R‖ < 1.
   - R1 is then the EXACT m = 0 component of that coupling (and removes it from η). The m ≥ 1 part stays inside η, bounded by Group A (k = 0) and by a k ≠ 0 far-wake lemma.
   - The interior sensitivity (R/r)^{|m|} → R^{−m} at the body (about 1e-2 at m=1) is what makes η small. Use it there, not as a residual.

**(d) k = 0 needs no separate DtN item: STANDS.** In Fix(S) the steady wake is odd, so there is no m = 0 content; the wall constraint holds by parity; and the k = 0 exterior is group A (item 7).

### Item 4
**(a) Streamed block-banded Schur, ~1e14 flops: PATCH (the numbers are not self-consistent).**
- The per-block size m ≈ 4.2e3 is right: N64 × Np65 × 2 fields, halved by the parity under Fix(S).
  - m³ = 7.4e10.
  - A complex block is m²·16 B ≈ 0.28 GB.
- The cost formula k0(2b+1)m³ undercounts. A block-banded LU with half-bandwidth b has fill within the band, so each step costs ≈ (2/3 + 2b + 2b²)·m³ complex operations, ×4 in real flops:
  - b = 1: ≈ 4.7 m³ per k, i.e. about 1.4e12 real flops per k;
  - b = 2: ≈ 12.7 m³ per k.
- **k0 is never stated.** 1e14 corresponds to k0 ≈ 70 (b = 1). At that k0, storing the factors is ≈ k0 × (1 + 2b) × 0.28 GB ≈ 60 GB, not 16 GB. 16 GB corresponds to k0 ≈ 20. Pick one and state it.
  - With harmonic ratio 0.27, the harmonics needed for a 1e-7 tail are K ≈ 12, so k0 ≈ 12-24 is likely. Then the cost is ≈ 2-4e13 for b = 1 and 16 GB is honest.
  - With k0 ≈ 20: b = 1 takes about 5-15 min at 50-100 GFLOP/s. OK.

**(b) Z1 split: STANDS as the standard NK split. Two fixes:**
- The off-band sum is two-sided: Σ_{|j|>b} ρ^{|j|} = 2ρ^{b+1}/(1−ρ). At b = 1 that is 0.20, not 0.07; at b = 2, 0.054; at b = 3, 0.015.
- C_N contains a derivative, since u·∇ω̄_j + ū_j·∇ω is an unbounded coupling. Its size is set by ‖∇ω̄_j‖, including the wall layer, which scales like Re^{1/2}, not by ρ^j alone. The parabolic-gain and Hardy route noted in the draft is required, not optional. Measure C_N before any plausibility claim.

**(c) Rank-one slow split: UNPROVEN, and the stated mechanism is wrong.**
- With A_b ≈ A_fast + r l*/μ (μ ≈ 2σ ≈ 0.06-0.07), the slow contribution to ‖A_b E‖ is ‖E* l‖·‖r‖/|μ|.
- ‖E* l‖ is a NORM of a computable vector, not "a finite inner product computable exactly".
- It helps only if ‖E* l‖ ≪ |μ|. No reason is given why the off-band couplings should nearly annihilate the slow left vector. Generically ‖E* l‖ ~ 2ρ^{b+1}C/(1−ρ), which gives no gain over not splitting.
- The second small singular value (1.84e-7 raw at Re 50) could be a second slow direction. Its scaled value at Re 65 must be measured.
- **Cheaper, sure alternative:** raise the bandwidth instead of splitting. With ‖A‖ ≈ 17:
  - b = 3 gives an off-band factor 17 × 0.015 × C ≈ 0.25C;
  - the cost is ≈ (2/3 + 6 + 18)/(2/3 + 2 + 2) ≈ 5.3× the b = 1 cost;
  - memory ×7/3.
  - At k0 ≈ 20: ≈ 1e14 flops, ≈ 40 GB streamed to disk. Feasible.
- Use the rank-one split only if a measured ‖E* l‖/|μ| is small.

| claim | verdict |
|---|---|
| 5a R1 exact | STANDS; re-justify via the interior plus ∮_wall∂_nω = 0 (the exterior route hides a decay assumption) |
| 5b replaces DtN and first-moment rows | PATCH: replaces the circulation rows only |
| 5c m ≥ 1 remainder | FAILS: the phase error makes δω = O(ω); m = 1 needs certified k ≠ 0 wake decay; a remainder must live inside η (T_R), not in Y/Z |
| 5d k = 0 is group A | STANDS |
| 4a cost/memory | PATCH: state k0; cost per k ≈ (2/3 + 2b + 2b²)m³; 16 GB ⟺ k0 ≈ 20 |
| 4b Z1 split | STANDS, with the factor 2 in the off-band sum and a derivative-aware C_N |
| 4c rank-one slow split | UNPROVEN; needs ‖E* l‖ ≪ 2σ measured; the default is b = 3 (≈ 1e14, ≈ 40 GB at k0 ≈ 20) |

New ledger items:
- the k ≠ 0 far-wake decay/phase lemma (feeds η for m = 1);
- measurements: C_N, ‖A_fast‖, ‖E* l_slow‖, and the second scaled singular value at Re 65.

# ROUND 2 (Sept 26) — attack on what the referee left open. UNREFEREED.

## 5-II. k != 0 far-wake decay lemma via ENHANCED DISSIPATION (cures the m=1 log divergence and the 5c phase problem)
Far wake, boundary-layer scaling, tau = ln x, eta = y/sqrt(nu x). Mean flow U = 1 - A e^{-tau/2} G(eta) (group A; A ~ 2.30 at Re65).
Harmonic k of the exterior vorticity, written as f = x-weighted k-component, satisfies (group-A form, now with the oscillation):
    d_tau f = L_OU f - i k Om x (1/U - 1) f + (lower order)  =  L_OU f - i alpha(tau) G(eta) f + O(A^2 e^{0} , nu/x),
    alpha(tau) = k Om A e^{tau/2}  (GROWS like sqrt x: this is exactly the referee's sqrt(x) phase shear, ~5-7 rad at x=200).
Key point: -i alpha G is a LARGE SKEW (imaginary) potential added to the OU (harmonic-oscillator) operator, with G having a
nondegenerate critical point at eta=0. This is the setting of Gallagher-Gallay-Nier, "Spectral asymptotics for large
skew-symmetric perturbations of the harmonic oscillator", CMP 292 (2009): the spectral gap grows like |alpha|^{1/2}.
Quantitative semigroup form: pseudospectral bound Psi(alpha) >= c0 |alpha|^{1/2} (Li-Wei-Zhang-type) + Wei's explicit
Gearhart-Pruss lemma ||e^{-tH}|| <= e^{pi/2 - Psi t} (Wei, "Diffusion and mixing in fluid flow via the resolvent estimate",
Sci. China Math 2021). Since alpha(tau) increases, freezing on unit tau-intervals only helps (monotone gap). Result:
    ||f(tau)||  <=  e^{pi/2 (#intervals)} exp( - c0 sqrt(k Om A) * int e^{tau/4} dtau )  ~  exp( - 4 c0 sqrt(k Om A) (x^{1/4} - R^{1/4}) )
i.e. STRETCHED-EXPONENTIAL decay of the exterior k != 0 vorticity along the wake (versus no decay of int omega dy without the
shear). Heuristic cross-check (WKB): phase shear d_eta phi = 2 k Om A sqrt(x) G'(eta) gives damping rate (1/x)(d_eta phi)^2,
localising to |eta| <~ x^{-1/2} near the axis => int omega dy ~ x^{-1/2} at least. Either way:
 * every m >= 1 exterior kernel int (R/x)^{|m|} gamma_k(x) dx converges (m = 1 included) -> 5c's log divergence is GONE;
 * the m >= 1 exterior stays inside the exact coupling T_R (referee's requirement) with an exterior operator that is
   strongly damped for k != 0 — consistent with the measured DtN-coupled eta ~ 0.05 for k != 0.
Caveat to close: explicit c0 for G = Gaussian deficit profile (the literature gives c0 for model potentials; ours needs a
hypocoercive/multiplier computation at the critical point: G(eta) ~ G(0) - |G''(0)| eta^2/2, G''(0) = -1/(2 sqrt(4 pi)) if
G = e^{-eta^2/4}/sqrt(4 pi)). c0 enters only as a rate; ANY c0 > 0 kills the log divergence. The frozen-coefficient
error (d_tau alpha / alpha = 1/2, bounded) is handled by the interval length choice. Constants: explicit, arb-able.
## 5-III. m = 0 row: implement the WALL form (referee): nu oint_wall d_n omega ds = 0 for k != 0 (equivalently R1), exact.

## 4-II. Coupling constant C_N and bandwidth, quantitatively (Re 65)
Off-band factor (two-sided): 2 rho^{b+1}/(1-rho), rho ~ 0.27: b=1 0.20, b=2 0.054, b=3 0.0146, b=4 0.0039.
Z1_off <= ||A_b|| * off_b * C_N. With ||A_b|| ~ 17 (amplitude mode, sigma ~ 0.03): b=3 -> 0.25 C_N, b=4 -> 0.067 C_N.
C_N estimate (sup-type NK norms, parabolic gain of the k-th block, heat-kernel constant):
   advection-of-perturbation part:  |u_j| * ||grad L_k^{-1}|| <= |u_1| sqrt(pi/(4 nu k Om)) ~ 0.42 * 8.1 / sqrt(k) = 3.4/sqrt(k)
   (|u_1| ~ 0.185 at Re50 x amplitude ratio sqrt((65-46.4)/(50-46.4)) = 2.27);
   perturbation-velocity-on-grad(omega_j) part: needs the wall Hardy step (|u'| <= d |grad u'|) and a log-Lipschitz
   Biot-Savart bound in sup norms (|grad u'| not bounded by sup|omega'|) -> use the X-norm's W^2|grad omega| row (ledger D1/G_k).
=> C_N ~ 3-5 (k=1 dominates) => b = 3 is borderline (Z1_off ~ 0.75-1.25), b = 4 safe (~0.2-0.35).
Cost at b=4, k0 ~ 20, m ~ 4.2e3: per k ~ (2/3 + 2b + 2b^2) m^3 = 40.7 m^3 complex -> ~6e14 real flops total (hours on a laptop,
~10 min on 256 cores); streaming window b^2 blocks ~ 4.5 GB RAM, factors to disk ~ 50 GB.
Sharper alternative that keeps b small: weight the harmonic couplings by the ACTUAL |x-bar_j| (measured after item 1) — rho
at the orbit may be below 0.27.

## Referee report on ROUND 2 (Sept 26)
### 5-II. Enhanced-dissipation decay lemma
**Mechanism: SOUND. The derivation, as written, has a gap in each of its three steps.**

**(i) Reduction to OU − iα(τ)G: PATCH (one term is not lower order).**
- The skew term is derived correctly:
  - x(1/U − 1)·ikΩ ≈ ikΩA·x^{1/2}G, so α = kΩA·e^{τ/2} ✓;
  - the 1/U factor on the diffusion and the mean transverse velocity V∂_y are O(Ae^{−τ/2}) and decay, so they are genuinely lower order ✓.
- **Missing: the flapping (base-vorticity) coupling −v'·∂_yΩ_b.** It is linear in f, NONLOCAL (v' comes from Biot-Savart), and not small.
  - The wake is thin compared with the wavelength (√(νx) ≈ 1.8 against 2π/(kΩ) ≈ 15 at x = 100). So v' is nearly uniform across the wake and set by the first moments of f: the term is ≈ −∂_yΩ_b·⟨ℓ, f⟩, an approximately **rank-one/rank-two** operator.
  - Its scaled size is ~ kΩA·ν^{−1/2}·x^{−1/2}·(order 1), against the claimed gap Ψ ~ c0·(kΩA)^{1/2}·x^{1/4}. It is not dominated until x ~ 1e3-1e5 (depending on c0), i.e. NOT on the range that matters for the m=1 kernel near R.
  - This is the same physics as the Ω_b·u'_n flux term flagged in the Full-kernel report.
  - Fix: keep it as an explicit finite-rank perturbation and handle it by Duhamel/Volterra against the decaying propagator. It is harmless only if (rank-one norm) × ∫(propagator) < 1, which must be checked with numbers. Physically it is sub-critical, because kΩ ≈ 0.42 is well above the local wake band ~ A/(√ν·x).

**(ii) Citations and hypotheses: PATCH.**
- The Gaussian G is a plausible fit for the GGN setting: smooth, bounded, one nondegenerate critical point at 0, flat at infinity where OU confinement dominates. GGN's own motivation was the Oseen-vortex profile, which is of this bounded type.
- But GGN (CMP 2009) gives SPECTRAL asymptotics. For this non-normal operator, a spectral bound does not bound the semigroup. What is needed is the pseudospectral bound Ψ(H) = inf_λ inf_{‖f‖=1} ‖(H − iλ)f‖ ≥ c0|α|^{1/2}. That is a different theorem, and it does not follow from GGN.
  - For a multiplicative skew potential it is plausible: the rate is (α|G''(0)|)^{1/2} at the critical point and (α|G'|)^{2/3} elsewhere, so the minimum is at 0.
  - It must be PROVED directly for our G (multiplier/Heisenberg argument, explicit c0), not cited.
- Wei's Gearhart-Prüss (Sci China Math 2021): ‖e^{−tH}‖ ≤ e^{π/2 − tΨ} for m-accretive H ✓. That applies here: −L_OU is self-adjoint and ≥ 0 in L²(e^{η²/4}), and iαG is skew.
- The zero mode of OU (the Gaussian itself) is damped only because G is non-constant on its support ✓.

**(iii) Frozen-coefficient argument: FAILS as stated.**
- "Freezing on unit τ-intervals only helps, monotone gap" is not a theorem for non-normal propagators.
- On an interval the Duhamel error is ∫‖(α(τ) − α_j)G‖ ~ α_j·Δτ/2. That is LARGE (α ≫ 1), so the frozen propagator is not close to the true one.
- In addition, the e^{π/2} loss per interval compounds to (x/R)^{π/2}.
- **Rigorous route, with no freezing: an exact gauge.** Put f = e^{−iΦ(τ,η)} g with Φ = G(η)∫^τ α = 2kΩA(√x − √R)G(η). Then
      ∂_τ g = L_OU g − (∂_ηΦ)² g + i(2∂_ηΦ∂_η g + ∂_η²Φ g) + (η/2)i∂_ηΦ g …
  - The real damping −(∂_ηΦ)² = −4k²Ω²A²(√x − √R)²G'² is exact. It is exactly the WKB "cross-check", now as an identity.
  - Near η = 0, where G' vanishes, combine it with OU confinement through a time-dependent hypocoercive energy (the Coti Zelati-Delgadino-Elgindi / Bedrossian type, which handle time-dependent shears). This gives d/dτ E ≤ −c·(k²Ω²A²x)^{1/3 to 1/2}·E with explicit constants, and no Gearhart-Prüss loss.
- **Note on what the m=1 kernel actually needs:** only ∫_R^∞ γ_k(x)/x dx < ∞. Any certified decay beating 1/ln x suffices. Stretched-exponential decay is more than enough; do not spend effort sharpening c0.

**5-II verdict:** the direction stands (the enhanced-dissipation mechanism is real and cures the log divergence). The proof is NOT yet valid. Needed:
1. include the flapping term as a finite-rank perturbation, with a Volterra bound;
2. prove the pseudospectral bound directly (not via GGN) or, better, use the gauge plus hypocoercive energy with a time-dependent α;
3. drop the freezing argument.

### 5-III. m=0 wall form: STANDS
Impose ∮_wall ∂_nω_k ds = 0 for k ≠ 0. Keep R1 as a check: both must agree to rounding.

### 4-II. Bandwidth and C_N
- **Off-band factors: STAND** (2ρ^{b+1}/(1−ρ) = 0.20, 0.054, 0.0146, 0.0039 ✓). ‖A_b‖ ≈ 1/(2σ) ≈ 17 ✓, for the slow direction only.
- **C_N ≈ 3-5: UNSUPPORTED.**
  - The advective part uses the WHOLE-SPACE heat kernel: ∫e^{−kΩt}‖∇e^{νtΔ}‖ dt = 1/√(νkΩ) ≈ 8.8 (the draft's 7.8 differs only by a 0.886 constant).
  - That ignores (a) the mean flow: commuting ∇ past U·∇ produces ‖∇U‖ = O(1-10) near the body and the wake shear layers, which erodes the parabolic gain; and (b) the wall, where the no-slip vorticity problem is not the heat semigroup.
  - The second part (u'·∇ω̄_j, the wall Hardy step plus log-Lipschitz Biot-Savart) is NOT ESTIMATED AT ALL. It carries ‖∇ω̄_j‖, including the wall layer, which grows like Re^{1/2}.
  - Also, the amplitude ratio √((65−46.4)/(50−46.4)) = 2.27 is weakly nonlinear extrapolation; use the measured |ū_1| from the continued orbit.
- **"b = 4 safe": UNSUPPORTED.** The product bound ‖A_b‖·off_b·C_N multiplies worst cases: ‖A_b|| = 17 lives in ONE direction, while C_N's worst case is at the wall.
  - Better, and rigorous: compute Z1_off = ‖A_b(DF − DF_b)‖ DIRECTLY. The off-band part DF − DF_b is a finite sum over j ≤ K (x̄ has finitely many harmonics), so A_b·E is computable blockwise with the same streamed factors, at about 1 extra solve per off-band column block.
  - This replaces both C_N and the rank-one question with one computed number, and it tells you the smallest b that works.
- **Cost at b = 4, k0 = 20, m = 4.2e3:**

  | quantity | draft | referee |
  |---|---|---|
  | flops | 6e14 | (2/3 + 8 + 32)·m³ complex ×4 real ×20 ≈ **2.4e14**, so the draft's 6e14 is conservative by ~2.5× |
  | RAM | 4.5 GB | the band-LU working set is ≈ (b+1)² = 25 blocks × 0.28 GB ≈ **7 GB** (up to about 10 GB with the right-hand-side blocks) |
  | disk | 50 GB | factors (2b+1)·k0·0.28 GB ≈ **50 GB** ✓ |

- The RIGOROUS version (ball arithmetic on the defect ‖A_b DF_b − I‖, a posteriori) costs about 3-10× the float factorisation. Budget ~1e15 flops end to end (hours on a workstation). Feasible.

| claim | verdict |
|---|---|
| 5-II reduction to OU + iαG | PATCH: the flapping term −v'∂_yΩ_b is nonlocal and not lower order; treat it as a finite-rank perturbation |
| 5-II GGN / pseudospectral / Wei | PATCH: GGN is spectral only; Ψ ≥ c0|α|^{1/2} must be proved directly; Wei's lemma applies |
| 5-II frozen coefficients | FAILS: replace with the exact gauge f = e^{−iΦ}g plus a time-dependent hypocoercive energy |
| 5-II conclusion (m=1 log divergence cured) | direction STANDS, conditional on the above; any decay beating 1/ln x suffices |
| 5-III wall form | STANDS |
| 4-II off-band factors | STAND |
| 4-II C_N ≈ 3-5 and "b = 4 safe" | UNSUPPORTED: compute ‖A_b(DF − DF_b)‖ directly instead |
| 4-II cost | flops 2.4e14 (draft 6e14 conservative); RAM ≈ 7-10 GB (not 4.5); disk 50 GB ✓; rigorous ×3-10 |

# ROUND 3 (Sept 26) — rest of 4 + 5. UNREFEREED.
## 5-III.a Why the gauge energy estimate is marginal (confirms referee) — exact computation.
f_tau = L f - i alpha G f, L = d_ee + (eta/2) d_e + 1/2 (self-adjoint in w = e^{eta^2/4}, <Lg,g> = -||g_e||^2 + ||g||^2/2).
Gauge f = e^{-i beta G} g, beta' = alpha:  g_tau = L g - 2 i beta G' g_e - i beta (G'' + eta G'/2) g - beta^2 G'^2 g.
d/dtau||g||^2 = -2||g_e||^2 + ||g||^2 - 2 beta^2 ||G'g||^2 + 4 beta Im<G' g_e, g>.  Cauchy-Schwarz on the last term costs
exactly 2||g_e||^2 + 2 beta^2 ||G'g||^2 for ANY split (partial gauge gamma*beta changes nothing: scale-invariant) => marginal.
So damping cannot come from a plain energy identity; it needs a hypocoercive functional (mixing term Re<i G' g, g_e>).
But note: the gauge is unitary, and WITHOUT gauge d/dtau||f||^2 = -2||f_e||^2 + ||f||^2 <= 0 (skew term energy-neutral)
=> ||f(tau)|| <= ||f(tau0)||: the exterior k != 0 vorticity is at least BOUNDED in the group-A norm (free, rigorous).
## 5-III.b Hypocoercive decay lemma (Bedrossian-Coti Zelati type, adapted to OU + growing alpha).
Functional  Phi = ||f||^2 + a ||f_e||^2 + 2 b Re<i G' f, f_e> + c ||G' f||^2,  a = a0 alpha^{-1/2}, b = b0 alpha^{-1},
c = c0 alpha^{-3/2}  (BCZ scalings; b^2 < a c for coercivity).  Standard computation gives
    dPhi/dtau <= -kappa alpha^{1/2} (||f_e||^2 + alpha^{1/2}... ) + (alpha'/alpha)-terms,
with the spectral input: on |eta| <= eta0, |G'(eta)| >= c1 |eta| (nondegenerate critical point, G''(0) = -G(0)/2); on |eta| >= eta0
the OU weight (Hermite gap) controls f. alpha'/alpha = 1/2 is bounded, so the time-dependence costs O(1) and is absorbed once
kappa alpha^{1/2} >= 1, i.e. beyond x* with k Om A x*^{1/2} = alpha* (explicit). Conclusion (to be written line by line):
    ||f(x)|| <= C exp(-kappa' (x^{1/4} - x*^{1/4})) ||f(x*)||,   x >= x*;   ||f|| <= ||f(R)|| for R <= x <= x*   (5-III.a).
=> cross-wake integral gamma_k(x) decays stretched-exponentially => int_R^inf (R/x) gamma_k dx < inf: m = 1 log divergence gone.
Explicit constants: a0, b0, c0, kappa from BCZ Prop. (their shear case u'' != 0 at critical point) with the OU zero-order term;
eta0, c1 from the Gaussian: G'(eta) = -(eta/2) G(eta) => |G'| >= (G(eta0)/2)|eta| on |eta| <= eta0. Remaining work: the full
functional derivative with our L (OU drift term eta/2 d_e generates extra commutators [eta d_e, G'] = eta G'', bounded).
## 5-III.c Flapping term closes by Gronwall — no domination by the gap needed.
P f = -v'[f] d_y Omega_b ~ V[f](x) * A x^{-1/2} G'(eta) / sqrt(nu x)-profile, rank one (v' uniform across the thin wake), with
|V[f]| <= C_BS ||f||. In tau: ||P|| <= c_P x^{-1/2}, c_P ~ k Om A nu^{-1/2} (referee's size) ~ 5.1 at k=1, Re65.
Duhamel + Gronwall with the (non-expansive, 5-III.a) propagator: growth factor exp(int ||P|| dtau) = exp(int c_P x^{-3/2} dx)
= exp(2 c_P / sqrt(R)) ~ e^{1.02} = 2.8 at R = 100 (k=1), smaller for larger R. So the flapping term only inflates constants;
it does not need to be dominated by the enhanced-dissipation gap. (Same bound composes with 5-III.b: decay rate unchanged,
prefactor x 2.8.)
## 4-III. Item 4 is now purely computational (needs x-bar): algorithm for Z1_off = ||A_b (DF - DF_b)||.
(DF - DF_b) = sum_{|j| > b} N(x-bar_j, .) (finite: x-bar has harmonics <= K). For each column block-row k: apply the streamed
block-banded solve A_b to the finitely many coupling blocks N(x-bar_j) mapped from k-j; norm by max row sum in the NK norm
(sup-type) with ball arithmetic. Cost ~ (#off-band j) x same as one recursion pass. Output: smallest b with Z1 < 1 - Z1_defect.

## Referee report on ROUND 3 (Sept 26)
**5-III.a (the plain energy estimate is marginal; ‖f‖ is non-increasing without the gauge): STANDS, with one lower-order caveat.**
- With w = e^{η²/4} and w' = (η/2)w, the drift cancels against the weight: ⟨g'' + (η/2)g', g⟩_w = −‖g'‖²_w. Hence ⟨Lg, g⟩_w = −‖g'‖²_w + ½‖g‖²_w ✓, and it is ≤ 0 because spec(L) = {0, −½, −1, …}, with equality only for the Gaussian. So the zero-order +½ is exactly absorbed ✓.
- iαG with G real is skew in L²(w) ✓. So d/dτ‖f‖² = 2⟨Lf, f⟩ ≤ 0 ✓.
- The gauge-marginality computation is correct: Cauchy-Schwarz on 4β Im⟨G'g', g⟩ uses up exactly the two dissipative terms ✓.
- **Caveat:** the full operator is not exactly L − iαG.
  - The (1/U) factor on the diffusion and the mean V∂_y term give O(Ae^{−τ/2})·(‖f'‖‖f‖ + ‖f‖²) corrections.
  - These are integrable in τ, so the statement is ‖f(τ)‖ ≤ e^{C_1 A/√R}‖f(τ0)‖, not "non-increasing". This is harmless, but put the constant in.
- Boundedness in L²(w) controls γ_k = ∫|ω|dy through ∫w^{−1} = 2√π, i.e. γ_k ≤ 1.88‖f‖_w. That gives boundedness, not decay.

**5-III.b (BCZ-type time-dependent hypocoercivity): PLAN SOUND, not yet a proof.**
- The α'/α absorption is valid, and it helps. With a = a0·α^{−1/2}, b = b0·α^{−1}, c = c0·α^{−3/2} and α'/α = ½:
  - a' = −a/4 and c' = −3c/4 carry the dissipative sign;
  - b' = −b/2 hits the indefinite mixing term and costs ≤ (b/2)(ε‖f'‖² + ε^{−1}‖G'f‖²). That is O(α^{−1}) relative to the −2bα‖G'f‖² gain, so it is absorbed for α ≥ α* ✓.
- Weighted-space commutators:
  - [∂, L] = ½∂ gives +a‖f'‖², absorbed by the O(1) −2‖f'‖² since a ≪ 1 ✓;
  - ηG'' is bounded ✓;
  - ∂'s adjoint in L²(w) is −∂ − η/2, which generates η/2-weighted terms: ηG' = −(η²/2)G is bounded ✓.
  - None of these is dangerous. They must all be written out.
- **What carries over from BCZ (Bedrossian-Coti Zelati, ARMA 2017) and what does not:**
  - The FUNCTIONAL and its scalings carry over (the shear u(y) ↔ G(η), the Fourier mode k/ν ↔ α; nondegenerate critical point, order n0 = 1, rate α^{1/2}).
  - Their SPECTRAL-GAP step does not. It assumes the critical points of u are finite in number and of finite order on T, or on R with u' nondegenerate at infinity. Our G is FLAT at infinity (G' ~ −(η/2)e^{−η²/4}). Replace that step with a three-region inequality:
    - (i) |η| ≤ η0: |G'| ≥ (G(η0)/2)|η| (correct as stated), giving rate α^{1/2};
    - (ii) η0 ≤ |η| ≤ η1: |G'| ≥ c2 > 0, giving rate (c2α)^{2/3};
    - (iii) |η| ≥ η1: the OU confinement. The ground-state transform gives −L ≥ η²/16 − ½ − (the Gaussian direction), i.e. a rate ≥ η1²/16 − ½ with an O(1) coefficient that does not rely on the small a.
    - At η1 ≈ 4, c2 ≈ G'(4) ≈ 0.04. That makes α* large; tune η0 and η1 explicitly.
  - Check the exact BCZ statement you import. I cannot verify their proposition numbering offline. Cite by content (the hypocoercive functional for ∂_t + iku(y) − ν∂_y²), not by number.

**5-III.c (flapping closes by Gronwall with ‖P‖ ≤ c_P·x^{−1/2}): FAILS as stated. I also retract my own Round-2 size estimate.**
- **Scaling.** Write ω' = (νx)^{−1/2} f e^{−ikΩx}, so that ∫ω' dy = ∫f dη = γ. With ∂_yΩ_b = A·x^{−1/2}(νx)^{−1}·G'', the term x·v'·∂_yΩ_b becomes **A·ν^{−1/2}·v'·G''** in the f-equation. The coefficient is CONSTANT in τ, not ~x^{−1/2}. (My Round-2 "kΩA·ν^{−1/2}x^{−1/2}" was heuristic, and its x^{−1/2} is wrong.)
  - A·ν^{−1/2} ≈ 2.30/0.175 ≈ 13.
- **Biot-Savart.** For a thin sheet of strength γ(x)e^{−ikΩx}, the induced normal velocity on the sheet is v' = ½·H_x[γe^{−ikΩx}] (the Kelvin-Helmholtz result), with |v'| ≈ |γ|/2 for slowly varying γ.
  - So |V| ≤ ½|∫f dη| + (dipole terms) ≤ ½(2√π)^{1/2}‖f‖_w ≈ 0.94‖f‖_w LOCALLY. C_BS ≈ 1 is plausible for the local part.
  - BUT H_x is nonlocal in x, including DOWNSTREAM x' > x. V[f](τ) is not a function of f(τ). A τ-local Gronwall (marching in x) is therefore not applicable. The coupling is elliptic in x.
- **Consequence:** ∫‖P‖dτ diverges, so the factor exp(2c_P/√R) ≈ 2.8 is unsupported.
- **The structure that may save it:**
  - P f ∝ (∫f)·G'' and ∫G'' dη = 0, so P conserves circulation. The monopole γ evolves only through the skew term (∂_τγ = −iα∫G f, since ∫Lf = 0).
  - The system is therefore a two-level triangular loop: γ → P → the zero-mean part → iα∫G(·) → γ.
  - Close it as a FIXED POINT in an x-weighted space of γ(x). The Hilbert transform is bounded on L²(x^s dx) for −1 < s < 1 (A_2 power weights). The loop gain is roughly (13 × ‖G''‖ × 0.94) × α × ∫e^{−κα^{1/2}τ}dτ ~ O(α^{1/2}/κ). That is NOT obviously < 1.
  - Physically, the forced far wake at kΩ = 0.42, above the local unstable band ~ A/(√ν·x), should be stable. Proving it needs the elliptic loop, not Gronwall.
- **Verdict:** the rank-one-in-y structure STANDS; the bound FAILS. Redo it as an x-nonlocal fixed point, or keep the m = 1 exterior inside T_R and let the certified η absorb it numerically (the D3 route). The latter is probably cheaper.

**4-III (the Z1_off algorithm): STANDS, with a cost correction and one gap.**
- The algorithm is correct: DF − DF_b is a finite sum over b < |j| ≤ K. Apply the streamed A_b to the coupling blocks and take row sums in the NK sup-norm with balls ✓.
- **Cost:** each off-band j means applying A_b to m right-hand sides per k, i.e. ≈ (2b+1)·2m³ complex per k.
  - At b = 4, K = 12, k0 = 20: there are 2(K − b) = 16 values of j, so ≈ 16 × 20 × 9 × 2 × 4 × 7.4e10 ≈ 1.7e15 real flops, ×3-10 in balls. About 1e16: DAYS on a workstation, not "one recursion pass".
  - **Cheaper and still rigorous:** compute only j = ±(b+1) exactly. Bound |j| ≥ b+2 by ‖A_b‖_computed × Σ_{|j|≥b+2}‖N(x̄_j)‖ (with the ρ^{b+2} factor ≈ 0.001 at b = 4). That is 2 passes, ≈ 2e14.
- **Gap:** the spatial truncation tail. The off-band couplings also act on the unresolved radial/angular modes, so A_b's action on the complement of the discretisation must be bounded by the Lemma-1 tail estimate and ADDED to Z1_off. State it.

| claim | verdict |
|---|---|
| 5-III.a ‖f‖ non-increasing in L²(w) (+½ included) | STANDS, up to an integrable O(Ae^{−τ/2}) correction factor e^{C_1A/√R} |
| 5-III.b BCZ hypocoercivity with time-dependent coefficients | plan SOUND; α'/α absorption valid; BCZ's spectral step must be replaced by a three-region inequality using the OU confinement (G is flat at infinity); constants not yet derived |
| 5-III.c flapping by Gronwall | FAILS: the coefficient is A·ν^{−1/2} ≈ 13 (constant, not x^{−1/2}; my Round-2 estimate retracted), and Biot-Savart is x-nonlocal (Hilbert transform, includes downstream). Rank-one and circulation-conserving structure stands; needs an x-weighted fixed point, or keep m = 1 in T_R |
| C_BS ≈ 1 in the group-A norm | plausible for the local part (≈ 0.94); nonlocal x-part not bounded by ‖f(τ)‖ |
| 4-III Z1_off algorithm | STANDS; cost ≈ 1e16 in balls if every j is exact, so compute j = ±(b+1) exactly and bound the rest (≈ 2e14); add the spatial-truncation tail |

# ROUND 4 (Sept 26) — other angles to cut computation; round-3 reductions kept. UNREFEREED.
## 5-IV. Streamwise diffusion gives REAL exponential damping for k != 0 (hypocoercivity becomes optional)
The group-A far-wake operator dropped nu d_xx (boundary-layer approximation). For the k-th time harmonic riding on e^{-i k Om x/U},
nu d_xx contributes -nu (k Om)^2 (1 + O(A x^{-1/2})) f: a REAL, sign-definite damping, uniform across the wake. In tau:
    d_tau f = L f - i alpha G f - nu k^2 Om^2 e^{tau} f + (lower order) + P f.
Without P: d/dtau ||f||^2 <= -2 nu k^2 Om^2 x ||f||^2  =>  ||f(x)|| <= e^{-nu k^2 Om^2 (x - R)} ||f(R)|| (times the bounded
lower-order factor e^{C1 A/sqrt R}). Decay length L_k = 1/(nu k^2 Om^2) ~ 215/k^2 radii at Re 65 (the ledger's "170/k^2" at Re 50).
=> int_R^inf (R/x)^{|m|} gamma_k dx <= gamma_k(R) * L_k: every m >= 1 kernel converges, m = 1 included. No enhanced-dissipation
lemma is needed for convergence; 5-III.b is kept only as a sharpening. (The OU/skew parts are energy-non-increasing, 5-III.a.)
## 5-IV.b The only remaining obstruction is the flapping loop P, and it reduces to a 1-D LOCAL STABILITY question.
Self-similarity: the far wake has constant local Reynolds number Re_w = deficit x width / nu ~ A/sqrt(nu) ~ 13 (Re 65) and the
only varying parameter is kappa*delta(x) = k Om sqrt(nu x) (wave number x wake width), which INCREASES with x
(kappa delta(R=100) ~ 0.39*1.75 = 0.69 at k=1, ~1.4 at k=2). Gaussian-wake Orr-Sommerfeld instability lives at kappa*delta = O(0.3-1)
and shuts off above a cutoff. Target lemma: for kappa*delta >= kappa*delta(R) and Re_w = 13, the local (Orr-Sommerfeld /
Rayleigh-with-viscosity) operator for the Gaussian deficit has no spatially growing mode, with an explicit resolvent bound.
That is a ONE-PARAMETER family of 1-D ODE eigenproblems (seconds each; interval-ODE certifiable), replacing both the
hypocoercive estimate and the flapping-loop gain. Knob: if R = 100 sits in the unstable band at k=1, move R0 outward
(kappa*delta ~ sqrt(R)) — group A already prefers R0 = 200 (kappa*delta ~ 0.98 at k=1).
Caveat: parallel-flow (local) stability -> global bound needs the slowly-varying (WKB) justification; the self-similar
variables make d(kappa delta)/d tau = kappa delta / 2 = O(1) — not small; needs care (adiabatic error term explicit).

## 4-IV. Time-domain (Floquet) angle: certify with an m x m object instead of a (k0 m) x (k0 m) one
The coupled harmonic system is the periodic linear problem d_t v = J(t) v (J = linearisation about x-bar(t)). DF is invertible on the
phase-complement iff the monodromy M = Phi(T,0) has no eigenvalue 1 there. Fix(S) gives the S-twisted HALF-period map:
M = (S Phi(T/2,0))^2, so only half a period is integrated. Objects: Phi(T/2,0) dense m x m (m ~ 4.2e3, 0.14 GB real),
computed by implicit time stepping of m columns: ~ Ns (2/3 + 2) m^3 ~ 50 * 2e11 ~ 1e13 flops (minutes), REAL arithmetic.
Inverse of DF in the space-time norm: (DF^{-1} f)(t) = Phi(t,0)(I - M)^{-1} int_0^T Phi(T,s) f ds + int_0^t Phi(t,s) f ds
=> ||DF^{-1}|| <= sup_{t,s}||Phi(t,s)|| * (T ||(I - M)^{-1}|| + T), all from the computed propagators (+ rigorous time-step
defect via a-posteriori bound with the computed sup||Phi||: bootstrapped, standard validated time-stepping — Nakao/Takayasu style).
Gains vs harmonic block-banded route: no harmonic truncation k0, no Z1_off (the 1e15-1e16 item), no bandwidth question;
dimension m, not k0*m. Costs/risks: (i) rigorous time-step defect for a stiff 4e3-dim linear system; (ii) translating the
space-time sup/weighted norm of Route B into the propagator norms (sup_t of spatial NK norm is natural); (iii) spatial tail
(k-independent Lemma-1 part) unchanged.
## 4-IV.b Correction to the round-2/3 cost basis: the coupled core is not k0 ~ 20.
Neumann beyond the core needs the k-th block to dominate the u_1-advection coupling: |u_1| ||grad L_k^{-1}|| ~ |u_1| sqrt(pi/(4 nu k Om))
<= 1/2  =>  k0 >~ pi |u_1|^2 / (nu Om) ~ 3.14*0.176/(0.031*0.39) ~ 46 (ledger measured 52-55). All harmonic-route costs scale
linearly in k0: x ~2.5 over the k0 = 20 figures. This strengthens the case for 4-IV (which has no k0).

## Referee report on ROUND 4 (Sept 26)
**5-IV (streamwise diffusion gives real damping, L_k ≈ 215/k²): STANDS for the P-free equation. It does NOT remove the need to handle P.**
- **Sign and size.** ν∂_xx acting on e^{−ikΩx}f gives −νk²Ω²f, which is −νk²Ω²·x·f in τ: real and negative ✓. This is the s₊ branch I cited in the Round-1 report (Re part of (U − √(U² + 4iνkΩ))/(2ν) ≈ −νk²Ω²/U³).
  - L_k = U³/(νk²Ω²). With the Re-65 Om still unmeasured: 185/k² (Om = 0.42) to 215/k² (Om = 0.39).
  - "Dropping ν∂_xx was the only reason decay seemed absent": yes, for the P-free equation.
- **The reduction has one more cross term than written, and it is harmless.**
  - ν∂_xx also produces 2ν(−ikΩ)∂_x f = −2iνkΩ(∂_τ − (η/2)∂_η)f, i.e. (1 + 2iνkΩ)∂_τ f on the left.
  - Dividing through rotates the right-hand side by (1 − 2iνkΩ)/(1 + 4ν²k²Ω²):
    - iL (with L self-adjoint) is skew ✓;
    - −iαG becomes −iαG − 2νkΩαG, an EXTRA damping, since G ≥ 0 ✓;
    - iνkΩ·η∂_η is not skew in L²(w). Its real part is bounded by νkΩ‖ηf‖‖f'‖ ≈ 0.013‖ηf‖‖f'‖, absorbed by −2‖f'‖² and the OU confinement ✓.
  - Write these out.
- **Consequence for the kernels.** ∫(R/x)e^{−(x−R)/L_k}dx ≈ R·e^{R/L}E1(R/L) ≈ 1.1R at k=1, R=100. Every m ≥ 1 kernel converges ✓. But L_k ≫ R, so the damping is weak where it matters.
- **The catch.** P has a CONSTANT coefficient A·ν^{−1/2} ≈ 13 (Round-3 report), while the damping is x/L_k ≈ 0.5 at x = 100. P dominates until x ≈ 13·L_1 ≈ 2800. "Without P" is therefore the entire question. The kernels converge only once P is controlled, which is 5-IV.b.

**5-IV.b (the flapping loop reduces to local Orr-Sommerfeld stability): SOUND DIRECTION. One correction to the parameter count, and the adiabatic caveat is real.**
- Local OS is the right reduction. It contains P exactly: the finite-κδ Biot-Savart (∂_η² − κ²δ²)ψ̂ = ω̂ replaces the thin-sheet Hilbert transform. It contains the OU/skew part and the ν∂_xx damping. Within the parallel-flow approximation it removes the x-nonlocality flagged in Round 3 ✓.
- **Numbers:**
  - Re_w = A/√ν = 2.30/0.1755 ≈ 13.1 ✓;
  - κδ = kΩ√(νx) with δ = √(νx) and Om = 0.39: 0.68 (k=1, x=100), 1.37 (k=2), 0.97 (k=1, x=200) ✓.
  - For comparison with the literature, which uses the half-width b_{1/2} = 2√(ln 2)·δ ≈ 1.67δ: κb ≈ 1.14 (k=1, R=100) and 1.62 (k=1, R=200).
  - Re_w ≈ 13 is above the sinuous critical Re of jet/wake profiles (order a few), so an unstable band exists. Whether κb ≈ 1.1 is above its low-Re cutoff must be COMPUTED; do not assume it.
- **The parameter count is not "κδ alone".** For the SPATIAL problem at a fixed real frequency, the Doppler ratio matters: the profile is U = 1 − εG with ε = Ax^{−1/2}, and the scaled frequency is ω̂ ≈ κδ/ε. Along the wake, ε·κδ = A·kΩ·√ν is CONSTANT. So it is still a one-parameter family, but it is the CURVE (κδ, ε = A kΩ√ν/κδ) at fixed Re_w, not a fixed profile scanned in κδ.
  - Temporal stability at real κ (where the Galilean shift removes the 1) is a sufficient-type proxy only via Gaster. Certify the spatial problem on that curve.
- **Adiabatic caveat, sharpened.**
  - The PHASE is slowly varying: wavelength/x ≈ 15/100 per unit x-scale ✓.
  - But the local growth or decay accumulated per e-fold of x is ~ 13·σ̂ (in deficit units, because the rate is (A/√ν)σ̂/x). That is O(1).
  - So "locally stable implies globally bounded" needs a quantitative adiabatic/WKB theorem: a uniform resolvent bound on the curve plus a commutator bound on d/dτ of the local projections. Non-parallel corrections are O(1/(κx)) ≈ 2.5% at R=100 in phase, but not in amplitude.
  - This is doable, but it is the real work item, not a caveat.
- The option to move R0 outward (R0 = 200, κδ ≈ 0.97) is sensible if the curve crosses the unstable band at R = 100.

**4-IV (the Floquet / time-domain route, "an m×m object"): NOT a drop-in replacement. Several blocking risks. Keep it as a DIAGNOSTIC.**
1. **Exterior closure has memory.** The ring rows are k-DEPENDENT (Oseen symbol and ring_m with s = ikΩ, the DtN/T_R). In the time domain they become a history convolution, so the state is not the m interior values. M is m×m only after auxiliary memory states are added (a rational approximation of the kernel, whose error then needs certifying) or the exterior is included.
2. **The essential spectrum touches 1.** PHASE_BORDER2 established that on the true exterior the k=0 Oseen operator is not Fredholm on L², so e^{TΣ} ∋ 1 lies in the essential spectrum of M, and (I − M)^{−1} does not exist in L². The harmonic route handles this with the weighted k=0 treatment (Galdi). The time domain mixes all k, so the same weighted structure must be rebuilt for propagators. That is not free.
3. **Norm mismatch.** Y, Z2 and all of group A live in harmonic-weighted norms. A sup_t propagator bound needs a re-derived Y/Z2 in a space-time norm.
4. **Non-normality.** ‖DF^{−1}‖ ≤ sup‖Φ‖·T(‖(I − M_⊥)^{−1}‖ + 1). With T ≈ 16 and μ_2 ≈ e^{−2σT} ≈ 0.4, that is ≈ 42·sup‖Φ‖. The wake is strongly non-normal (κ ≈ 700 measured on the k=1 mode), so sup‖Φ‖ can be 1e2-1e3: ‖DF^{−1}‖ ~ 1e4-1e5, far worse than the resolvent-based harmonic bound (≈ 17 in the slow direction).
5. **Dimension.** Fix(S) halves harmonics, not the spatial grid. In the time domain the state is 2·N·Np ≈ 8.3e3, not 4.2e3. Dense Φ(T/2): 0.55 GB. Cost per step ≈ (2/3 + 2)(8.3e3)³ ≈ 1.5e12.
6. **Time steps.** Ns = 50 over T/2 ≈ 8 (dt ≈ 0.16) is far too coarse for a validated stiff integration to ~1e-8. Expect Ns ~ 1e3 (high-order SDIRK), i.e. ≈ 1.5e15, plus the validated defect (Nakao-type wrapping for an 8e3-dimensional stiff system). The claimed 1e13 is about 100× low.
- Verdict: UNSOUND as a certification route in its current form. It IS useful as a cheap non-rigorous diagnostic: the Floquet multipliers of the discrete problem give ‖A_fast‖, whether a second slow direction exists (item 6), and a Re-65 σ. Use it that way.

**4-IV.b (k0 ≈ 46-55, not 20): STANDS as an estimate.**
- The algebra is right: |u_1|√(π/(4νkΩ)) ≤ ½ ⟹ k ≥ π|u_1|²/(νΩ) ≈ 46, consistent with the ledger's 52-55.
- It rests on the whole-space gain I flagged in Round 2 (no ∇U, no wall). Treat 46 as a lower estimate; the measured 55 is the safer planning figure.
- **Rescaled costs at k0 = 55, b = 4:**

  | item | cost |
  |---|---|
  | factorisation (float) | ≈ 6.6e14 |
  | Z1_off, exact j = ±5 only | ≈ 5e14 |
  | ball arithmetic | ×3-10, so ≈ 3e15-1e16 total: days on a workstation, still feasible |
  | disk | factors ≈ 9 × 55 × 0.28 GB ≈ **140 GB** |
  | RAM | unchanged, ≈ 7-10 GB |

- Better lever: the sectorial tail bound 1/(kΩ − C_U) (the B3 note) may certify a smaller k0 than the heat-kernel criterion. Measure C_U on x̄.

| claim | verdict |
|---|---|
| 5-IV real damping −νk²Ω²x, L_k ≈ 185-215/k² | STANDS for the P-free equation (sign ✓; an extra cross term is harmless and adds damping) |
| 5-IV "hypocoercivity unnecessary, all kernels converge" | only without P; P ≈ 13 dominates until x ≈ 2800, so 5-IV.b is required |
| 5-IV.b reduction to local OS | SOUND direction (contains P exactly, removes the x-nonlocality) |
| 5-IV.b one parameter κδ | PATCH: it is the curve (κδ, ε) with ε·κδ = A kΩ√ν (Doppler matters for the spatial problem); κδ values ✓ (κb ≈ 1.14 in half-width units) |
| 5-IV.b adiabatic caveat | real work item: O(1) accumulated local growth per e-fold of x; needs a uniform resolvent plus a commutator bound |
| 4-IV Floquet m×m route | UNSOUND as certification: exterior memory, 1 ∈ σ_ess(M), norm mismatch, non-normality, dimension 8.3e3, cost ~100× low; useful as a diagnostic (multipliers, ‖A_fast‖, second slow direction) |
| 4-IV.b k0 ≈ 46-55 | STANDS as an estimate; plan with 55: ≈ 1e15 float, 3e15-1e16 in balls, 140 GB disk |
