# Phase conjugation — removing the wake wave from the unknowns (by hand, UNREFEREED)
Goal: the Re=50 orbit solve at the pilot's own size (N≈40, Np=49, K=5) instead of N≈123 (log map) / 84 (hybrid map).

## The substitution
Phase Φ(x,y) = Ω·s(x)·χ(y), s(x) = smoothed (x - x_s)_+ (x_s ≈ 5, downstream only), χ even, χ = 1 on |y| ≤ y1, 0 on |y| ≥ y2.
Retarded-time fields: ω(x,y,τ) = Ŵ(x,y,τ - Φ), ψ(x,y,τ) = Ψ̂(x,y,τ - Φ)  (τ = Ωt).
Per harmonic: ω_k = e^{-ikΦ}Ŵ_k. Φ is k-independent and linear in k in the exponent ⇒ pointwise products close:
(ω_j ψ_{k-j}) ↦ e^{-ikΦ}(Ŵ_jΨ̂_{k-j}). The dealiased convolution in τ is UNCHANGED.
## Conjugated operators (exact)
∇ → ∇ - ∇Φ ∂_τ ;  Δ → Δ_Φ := Δ - 2∇Φ·∇∂_τ - (ΔΦ)∂_τ + |∇Φ|²∂_τ².
Poisson:   Δ_Φ Ψ̂ = -Ŵ.
Vorticity: ν Δ_Φ Ŵ - (∇⊥Ψ̂ - ∇⊥Φ ∂_τΨ̂)·(∇Ŵ - ∇Φ ∂_τŴ) - Ω∂_τŴ = 0.
All new coefficients (∇Φ, ΔΦ, |∇Φ|²) are explicit, smooth, O(Ω).
## Why the wave disappears
In the wake ∇Φ = Ω e_x, so the advective term contributes +Ω u_x ∂_τŴ, which cancels -Ω∂_τŴ to -Ω(1 - u_x)∂_τŴ.
The wave's phase e^{-ikΩx} is absorbed; the residual phase speed defect is (1 - u_x) = ε(x)·G ≤ 0.2 ⇒ residual
wavelength 2π/(kΩ(1-u_x)) ≥ 16.5/0.2/k ≈ 80/k.
Consistency check: ν|∇Φ|²∂_τ² = -νk²Ω² per harmonic = the Oseen streamwise decay rate (report 21), now an explicit
damping coefficient instead of something the grid must resolve.
## Resolution after conjugation
n_required with λ_x = 80/k: k=1 → 62·14/80 ≈ 11; k=2 → 123·14/80 ≈ 22. The radial N is then set by the wall
boundary layer and the steady base flow (N ≈ 40 already adequate: stage-S steady state and drag converged there).
Angular: unchanged (the conjugation is along x; Φ varies in y only through χ, where fields are small).
## Cutoff zone (the only cost)
Where 0 < χ < 1 (y1 < |y| < y2): ω_k is Gaussian-small (wake half-width √(4νx) ≤ 4 at x = 100; y1 = 12 ⇒ e^{-9}),
but the sheet-induced potential ψ_k ~ e^{-kΩ|y|} (decay length 2.6/k) is not, and keeps a partial phase
e^{-ikΩx(1-χ)}. Its size × residual wavenumber ≤ kΩ(1-χ)e^{-kΩ y1}: for y1 = 12, k=1: 0.38·e^{-4.6} = 4e-3; this sets a
MILD angular requirement in the band y1..y2 (wavelength 16.5 over amplitude 1e-2). Options: y1 = 20 (e^{-7.6}), or
subtract the explicit Oseenlet F_k𝔈_k first (its off-wake part is the smooth dipole, no wave).
## Boundary rows
Ring at Rn: in the wake sector the ring rows see Ŵ; the DtN multiplies e^{-ikΦ} back (Φ is known on the ring) — the
resummed row (Fix A) is applied to ω_k = e^{-ikΦ}Ŵ_k: a diagonal phase on the ring, exact.
Wall: Φ = 0 near the body (x_s = 5 > cylinder) ⇒ wall rows unchanged.
## Net
Unknowns, K, Np unchanged; N stays ≈ 40; no continuation from Re_c; no eigen-sweep; no radial remap; no DCHEB refit.
The hybrid-map "correction" is superseded.

## Referee report 27 (adversarial; math + code reading only)

### (I) Fix A in spec_core.py (diffed against spec_core.py.bak_item0)
- **Branch: STANDS.** root = sqrt(z² + m²) with Re ≥ 0 enforced, so for large m root ≈ |m| and z − root ≈ −|m|: a decaying ring response. The low-m expansion gives j2(z − root) ≈ −j2 m²/(2z) = cc·(−m²), matching the old cc·D2thL. The row sign (− ring_m) is consistent.
- **j2: STANDS**, with a note. j2 = 2z·cc recovers j2 exactly. Multiplying the WHOLE resummed series by j2 = 1 − 1/z is an O(1/z) choice. The Debye next-order m-dependence (−z²/(2(z² + m²)) versus the −1/2 in q2) differs by ≤ m²/(2z²) ≈ 0.05 at m = 390, z = 1250. Acceptable.
- **_zlast threading: STANDS in resid and the Jacobian.** symbol() sets _zlast immediately before ring_m() in the resid loop. In the Jacobian, the tuple (symbol(...), self._zlast) evaluates left to right, and _zlast is restored per k.
  - **PATCH:** spec_pc.py (l.89-92 and l.176-178) still uses the OLD cc·D2thL. The preconditioner no longer matches the Jacobian on the high ring modes. GMRES may slow, though this is not a correctness bug. Update both sites to S.ring_m(cc), called right after S.symbol.
  - The stateful _zlast is fragile: pass z explicitly (ring_m(cc, z)).
- **Conditioning of the eig: PATCH (fine at Np = 49, unverified at production).**
  - DthL = diag(1/g)·Dphi (omann l.85) is the chain-rule φ-derivative, not a θ-Fourier operator. So D2thL is NON-NORMAL. Its top eigenvalues are local wavenumbers² in the clustered wake zone (up to ≈ 390²); only the low modes equal −m² (hence the 1.7e-6 agreement). This is exactly the operator on which candidate A acts, so the fix targets the right object.
  - Recon 8e-11 at Np = 49 means κ(V) is about 1e5.
  - At Np = 129 with 16:1 clustering, κ(V) may grow by orders of magnitude.
  - The code clips −ev.real and silently discards imaginary parts or positive real parts.
  - ADD assertions: max|Im ev| small, max ev.real ≤ tol, and resum_err below a threshold, all at the production Np. Alternatively build ring_m from a Schur/Padé square root (scipy.linalg.sqrtm of z²I − D2thL, principal branch). That avoids V^{-1} entirely.
- **spec_residual: CONSISTENT.** outer_rows_float calls spec_core.Spec.resid, so it uses the new row automatically. These rows are non-rigorous anyway. The rigorous interior bound (cell_sup_bound) does not involve the ring row.
- **Effect caveat:** Fix A changes only the grid-scale ring modes. It is decisive only if the T-A test (Np-sensitivity, report 26) shows candidate A is active.

### (II) PHASE_CONJ.md
- **Conjugated operators: STANDS.** (∇ − ∇Φ∂τ)·(∇ − ∇Φ∂τ) = Δ − 2∇Φ·∇∂τ − ΔΦ∂τ + |∇Φ|²∂τ² ✓. Ω∂τ is unchanged by the τ-shift. The advective term uses the conjugated velocity ∇⊥Ψ̂ − ∇⊥Φ∂τΨ̂ ✓.
- **Products close: STANDS.** e^{−i(k−j)Φ}e^{−ijΦ} = e^{−ikΦ}. The shift commutes with the τ-convolution, so the dealiasing is unchanged.
- **Cancellation to Ω(1 − u_x)∂τ: STANDS algebraically.** −u·∇ω gives +Ω u_x ∂τŴ in the wake core (∇Φ = Ω e_x).
  - PATCH (physics): the wave's phase is e^{−ikΩx/U_c} with U_c ≈ 0.85 (the dispersion-set convective speed, not the local u_x). With Φ = Ωs the residual phase is kΩ(1/U_c − 1), i.e. a wavelength ≈ 2π/(0.38·0.176k) ≈ **94/k** (consistent with "≈ 80/k").
  - Taking Φ = Ω s(x)/U_c cancels it further; the remainder is then set by dispersion and by the variation of the deficit.
- **ν|∇Φ|²∂τ² = −νk²Ω²:** consistent with the Oseen decay rate. ✓
- **Resolution: STANDS (plausible).** At λ = 94/k, k = 1 needs N ≈ 10, and k ≥ 2 lives only to r ≲ 3·170/k². N ≈ 40 is set by the wall layer and the base flow.
- **Cutoff-band cost: PATCH (UNDERESTIMATED).**
  - In the band y1 < |y| < y2, Φ_y = Ω s(x) χ'(y) with s ≈ x − 5, up to 95 at the ring. So Φ_y ≈ 36/(y2 − y1), e.g. **≈ 4.5 for a band of width 8**.
  - The unknown Ψ̂ = e^{+ikΦ}ψ therefore carries a y-oscillation of wavenumber kΦ_y ≈ 4.5k (wavelength ≈ 1.4/k), with amplitude |ψ_k| ≈ e^{−kΩ y1} (≈ 1e-2 at y1 = 12).
  - This must be resolved to the RESIDUAL target (Y ~ 1e-7, reports 24-26), not to 4e-3. At r ≈ 100 the band sits at θ ≈ 0.12-0.2, where the φ-grid is coarse. Resolving a 1.4/k y-wavelength there needs a local angular wavenumber of ≈ 225/k.
  - Options:
    - (a) y1 ≳ ln(1e-7·...)/(kΩ) ≈ **42** at k = 1, so that the band amplitude is below the target;
    - (b) subtract F_k𝔈_k first (report 21-22) so the potential part is a smooth dipole;
    - (c) a WIDE band (χ' small, e.g. χ as a function of θ over [0.15, 0.6]), which lowers Φ_y by a factor 3-5 at the price of extending the modulated region.
  - Quantify before adopting.
- **Ring and wall rows: STANDS.**
  - Ring: the physical ω_k = e^{−ikΦ}Ŵ_k with Φ explicit, so the resummed row and the global Lam act on the physical fields (a diagonal phase on the ring nodes). ✓
  - Wall: Φ ≡ 0 for x < x_s = 5. ✓
  - Check that s is C^∞ at x_s. The smoothing length enters ΔΦ.
- **Does the rigorous Y survive? STANDS in norm; PATCH in implementation.**
  - |e^{−ikΦ}| = 1 and the Ŵ-weights are multiplication operators that commute with the phase. So value-weighted rows (the Ŷ ω-rows, ψ-rows, DtN rows) satisfy |F_phys| = |F_conj| pointwise: **Y is invariant.**
  - But the physical x̄ = e^{−ikΦ}Ŵ is NOT representable in the original Chebyshev/Fourier basis. So spec_residual (C1a, cell_sup_bound) must be re-implemented for the CONJUGATED operator, with interval enclosures of Φ, ∇Φ, ΔΦ and |∇Φ|². That is explicit and smooth, but a real code change and a re-validation (MMS).
  - The X-norm DERIVATIVE rows (Ŵ²|∇ω|, G_k) are not invariant: |∇ω_k| ≤ |∇Ŵ_k| + k|∇Φ||Ŵ_k|. This gives a factor ≤ 1 + k|∇Φ|/Ŵ: modest in the core (0.38k/Ŵ), larger in the band (4.5k/Ŵ(R0) ≈ 0.3k). This enters b and the G_k rows. Keep the band gradient small (option c).
- **Cost vs the hybrid map.**
  - PcHarm memory is 16(K+1)(N+1)²Np² bytes. The hybrid map at N ≈ 84 (Np 129, K 8) needs ≈ **17 GB**, which does not fit the 7 GB box. Phase conjugation at N ≈ 40 needs ≈ 4 GB (measured peak 5.6 GB).
  - Phase conjugation is preferable ON THE MACHINE, provided the band is resolved (possibly raising Np, which costs ∝ Np²).
  - The main extra cost is the rigorous C1a rewrite for the conjugated operator, plus MMS re-validation.
- **Prerequisite:** confirm first that E3 (the far-wake wave) is the cause (the T-E3 test, report 26). If A is the cause, phase conjugation fixes nothing.

| item | verdict |
|---|---|
| Fix A branch / j2 | STANDS |
| _zlast threading | STANDS (resid, Jacobian); PATCH: spec_pc old row; pass z explicitly |
| eig conditioning | PATCH (assert at Np = 129 or use sqrtm) |
| spec_residual consistency | STANDS (it uses resid) |
| conjugated operators / products | STANDS |
| cancellation | STANDS (use Φ = Ωs/U_c; residual λ ≈ 94/k) |
| residual wavelength / N ≈ 40 | STANDS (plausible) |
| cutoff-band cost | PATCH (underestimated: Φ_y ≈ 4.5, needs y1 ≳ 42/k, the F_k𝔈_k subtraction, or a wide band) |
| ring / wall rows | STANDS |
| Y invariance | STANDS (values); PATCH: rewrite C1a for the conjugated operator; derivative X-rows distorted by 1 + k|∇Φ|/Ŵ |
| cost vs hybrid | phase conjugation preferable (4 GB vs 17 GB), conditional on the band and on E3 being the cause |

## Patches applied after report 27
- ring_m now uses scipy sqrtm (no V^{-1}), asserts ||R²-A||/||A|| < 1e-8; verified at Np = 49 and 129 (low-mode agreement 1.4e-6).
- spec_pc.py (both the sparse and dense ring rows) now uses S.ring_m — preconditioner = Jacobian again. Backup spec_pc.py.bak_item0.
- Unused eig code removed from spec_core.
## Conjugation design patches (from report 27, not yet coded)
- Use Φ = Ω s(x)χ(y)/U_c with U_c ≈ 0.85 (cancels more of the wave).
- Band: take y1 = 42/k-safe, i.e. y1 ≈ 45 for all k (k-independent Φ) OR subtract F_k𝔈_k first; wide band (y2 - y1 ≈ 30) keeps χ' small.
- s(x) C^∞.
- Coding cost: resid, Jacobian, spec_pc blocks, and the rigorous C1a residual (interval enclosures of Φ, ∇Φ, ΔΦ) + MMS revalidation.

## File 1 CODED: spec_core.py (backup spec_core.py.bak_conj)
- Spec.set_conj(Om0=0.38, Uc=0.85, xs=5, w=15, y1=45, y2=75): Phi = (Om0/Uc) g(x) chi(y), g = (x-xs)S((x-xs)/w),
  chi = 1 - S((|y|-y1)/(y2-y1)), S the C^inf e^{-1/u} step. Phi FROZEN (Om0 fixed, not the unknown Om): exact change of
  variables for any smooth Phi; the residual wave is only (Om - Om0)/Uc.
- Dxh = Dxt - Phi_xi d_tau, Dthh = Dth - Phi_th d_tau (Phi_xi = x Phi_x + y Phi_y, Phi_th = -y Phi_x + x Phi_y);
  resid uses them everywhere; products, d_tau, dealiasing unchanged.
- Ring rows: data mapped to PHYSICAL harmonics (x e^{-ik PhiL}), old rows (Lam, resummed omega row) applied, rows mapped
  back (x e^{+ik PhiL}). Wall: Phi == 0 exactly (asserted). Drag/amplitude rows untouched (wall, Phi = 0).
- Tests (seconds): Phi = 0 reproduces the old residual to 2.5e-11 (G) / 1.3e-14 (F), scalars exact.
  Consistency R_hat = conj(R_phys) with Phi != 0 (Om0 = 0.02, smooth physical test field): discrepancy CONVERGES with
  resolution and ramp width: (N,Np,w) = (24,33,5) 1.4e-2 | (48,65,5) 5.9e-3 | (24,33,15) 1.7e-3 | (48,65,15) 2.7e-4 (G);
  F 1e-4 -> 7.5e-6. So: consistent; the discrepancy is discretisation of the Phi profile (steep ramp), hence w = 15 default.
- Not yet: spec_pc (preconditioner still unconjugated -> GMRES slower, not wrong), C1a rigorous residual, spec_core.precond.

## Referee report 28 (adversarial; code reading + math only; conjugation File 1)
Diff read: spec_core.py vs spec_core.py.bak_conj (set_conj, _S, _dS, Dxh, Dthh, _ringphase, resid changes). Also spec_core l.77-90 (theta, Th, thL), l.261-262 (amplitude row), spec_newton's use of precond/PcHarm.

**set_conj: STANDS.**
- theta = phi[None,:] − A(ξ) sin φ is the 2-D (Nx, Np) physical angle with the ξ-dependent map (l.79), so X = r cos θ and Y = r sin θ are correct node by node. PhiL = Phi[−1] ✓.
- Φ_ξ = ∂ξ|θ Φ = r∂r Φ = X Φ_X + Y Φ_Y ✓. Φ_θ = −Y Φ_X + X Φ_Y ✓. These are derivatives at fixed θ, matching Dxt = ∂ξ|θ and Dth = ∂θ.
- _S = f(u)/(f(u) + f(1−u)) with f = e^{−1/u}, a C^∞ step; a + b > 0 always. _dS = (f'(u) b + a f'(1−u))/(a+b)², with f' = e^{−1/v}/v² ✓.
- g, g' and χ, χ' = −sign(Y) S'/(y2−y1) ✓.
- Φ ≡ 0 at the wall: X <= 1 < xs = 5, so S(u <= 0) = 0 exactly (np.where), and the assert == 0 is legitimate. Φ ≡ 0 on the whole region X <= 5.
- Parameters: the band y1 = 45, y2 = 75 meets report 27's y1 ≳ 42/k. The band amplitude e^{−kΩ y1} ≈ 4e-8 at k = 1. The band is wide (30), so Φ_Y <= A·95·max S'/30 ≈ 2.8 (max S' ≈ 2), i.e. a y-wavelength ≈ 2.2/k at amplitude < 1e-7. That is acceptable against the target.

**Dxh / Dthh and the exact conjugated Laplacian: STANDS.**
- Φ is time-independent, so it commutes with dtau. Hence Dxh∘Dxh = ∂ξ² − 2Φ_ξ ∂ξ∂τ − (∂ξΦ_ξ)∂τ + Φ_ξ²∂τ², exactly (and likewise for θ). The composition G = Dxh(Dxh ψ) + Dthh(Dthh ψ) + E2 ω IS the exact conjugated operator; no separate ΔΦ is needed.
- The multiplication by Φ_ξ is pointwise collocation (a smooth known coefficient). That is consistent with the rest of the scheme.

**Ring-row mapping: STANDS.**
- ω(τ) = Ŵ(τ − Φ) gives ω_k = e^{−ikΦ}Ŵ_k, with the numpy fft index q ↔ kt[q] ✓.
- phys(Dxh f)_k = e^{−ikΦ}(Dxt − ikΦ_ξ) f̂_k = Dxt(phys f)_k ✓.
- Lam and ring_m act on the physical harmonics. The steady fs contributes NT·fs to the unnormalised fft at harmonic 0 (phase 1) ✓.
- Mapping back by e^{+ikΦL} is a unimodular per-harmonic factor, so the rows are equivalent and their norms are invariant. kt is symmetric for odd NT, so the output is real.

**Wall / drag / amplitude rows: wall and drag STAND; amplitude PATCH.**
- Wall and drag: Φ, Φ_ξ, Φ_θ ≡ 0 near r = 1, so Dxh = Dxt there and they are unchanged ✓.
- **Amplitude/phase row:** w1 = fft(om)[1] over the WHOLE grid, paired with phiref (the physical FD mode). With conjugation this pairs phiref with Ŵ_1 = e^{+iΦ}ω_1. The functional changes meaning downstream (x > 5), where phiref oscillates and Ŵ does not; the overlap comes mainly from x < 5.
  - It is still a valid normalisation if nonzero, but ε's meaning changes and the "amplitude guard" threshold should be re-checked.
  - Cleaner: pair with the conjugated reference, phiref_hat = e^{+iΦ}phiref (i.e. vdot(phiref, e^{−iΦ}w1)), which restores the physical functional exactly.

**Consistency tests: PATCH (necessary, not sufficient).**
- Φ = 0 reproducing the old residual (2.5e-11 / 1.3e-14): good.
- The Φ ≠ 0 test used Om0 = 0.02 (A = 0.024, ΦL ≈ 2 rad) and a SMOOTH PHYSICAL field. In the conjugated frame that field is e^{+ikΦ}·smooth, which is mildly oscillatory at this tiny phase.
  - The convergence (w = 15: 1.7e-3 -> 2.7e-4, i.e. ×6 per doubling) shows consistency, but it is pre-asymptotic and at a phase about 20x smaller than production (ΦL ≈ 42 rad at Om0 = 0.38).
  - It does NOT test the production regime, where the physical field is wave-like and the conjugated field is smooth.
- Decisive check: at Om0 = 0.38, take Ŵ SMOOTH and physical ω = e^{−ikΦ}Ŵ (evaluated analytically, not on the grid). Compare the conjugated residual on Ŵ with the analytic physical residual, pointwise at the nodes. It should be spectrally small at N ≈ 40. Also check that set_conj(on=True) with Om0 = 0.38 does not degrade the steady (k=0) residual: it cannot, since k = 0 has no phase, but assert it.

**Jacobian-free GMRES: STANDS.**
- resid stays quadratic in (ψ, ω) because Φ is frozen, so the "field part exact for any step" central-difference matvec remains exact. The scalar columns (D, Om, Re) are by central difference, fine.
- The assembled analytic operators (spec_core.precond, the FD pc) were NOT conjugated. They are used only as preconditioners (spec_newton l.181, 428), so they are valid, not wrong.

**spec_pc (PcHarm) unconjugated: PATCH (valid but possibly MUCH weaker).**
- The true operator is (approximately) C^{−1} L C with C = diag(e^{−ikΦ}). The unconjugated time-mean blocks differ from it by the ∓ikΦ_ξ, ikΦ_θ first-order terms (|Φ_ξ| ≈ 0.45 r in the wake, i.e. O(10-45) at r = 20-100). That is NOT a small perturbation, so the preconditioned spectrum will not cluster (cf. C_ROUND2 §B.1, where FD-φ mismatches stalled GMRES).
- A similarity wrapper C^{−1}P C is not good either, since P then differentiates oscillatory nodal data that N = 40 cannot resolve.
- **Fix (cheap):** in PcHarm, per harmonic k, replace the ξ-derivative block by Dx_k = Dxt − ik diag(Φ_ξ) and the θ-derivative by Dth − ik diag(Φ_θ). The blocks are already k-diagonal, so this is an exact per-k modification. Required before any production run; otherwise the GMRES cap (360) will likely be hit.

**Freezing Om0: STANDS.**
- The exact change of variables holds for any frozen smooth Φ. The residual wave has wavenumber |Om − Om0|/U_c (≈ 0.002 at Re = 50 with Om0 = 0.38 vs 0.382), which is negligible.
- During continuation from Re_c (Om ≈ 0.357) it is 0.027, a wavelength ≈ 230 > Rn: resolved.
- Freezing is also REQUIRED for the quadratic-exact matvec. A Φ depending on the unknown Om would break it.
- The U_c = 0.85 mismatch (the local phase speed varies with x) leaves the ≈ 94/k residual wavelength of report 27. Fine.

| item | verdict |
|---|---|
| set_conj formulas / S, dS / Φ = 0 at wall | STANDS |
| Dxh, Dthh / exact conjugated Laplacian | STANDS |
| ring-row mapping (phases, NT·fs, kt, map back) | STANDS |
| wall, drag rows | STANDS |
| amplitude/phase row | PATCH (pair with e^{−iΦ}; re-check the guard) |
| consistency tests | PATCH (tiny Om0, smooth-physical direction; add the production-regime test with smooth Ŵ) |
| JF-GMRES | STANDS (quadratic exactness preserved) |
| spec_pc unconjugated | PATCH (valid but likely stalls; add −ikΦ_ξ, −ikΦ_θ to the per-k blocks) |
| Om0 freeze | STANDS |

## Report-28 patches + File 2 CODED
- Amplitude row: w1 -> w1·e^{-iPhi} (physical k=1 harmonic) when CONJ.
- Production-regime test (Om0 = 0.38, smooth retarded-time field Ŵ, physical ω = e^{-ikΦ}Ŵ; F rows vs the N=160/Np=147
  hat residual at shared nodes): hat residual 8.1e-2 at (40,49), 1.7e-2 at (80,147); PHYSICAL residual of the same field
  6.3 at (40,49), 0.62 at (80,147). => the conjugated formulation is ~80x more accurate at the pilot size; residual error
  is the test envelope (it has |x| kinks: max(X,0)), not the wave.
- spec_pc.py lean path (backup spec_pc.py.bak_conj): per-k blocks with Dx -> Dx - ik Phi_xi (even, p->p),
  Dth -> Dth - ik Phi_th (odd, p<->-p), L2/Fps/Fom rebuilt per k; ring rows conjugated E^{-1}(rs ring)E, E^{-1}Lam E;
  non-lean path raises NotImplementedError under CONJ. Parity preserved (Phi even in phi).
- GMRES test (N24/Np33/K2, Fix(S) state, FD matvec, rtol 1e-8, floor ~1e-4 = FD matvec noise):
  unconj J + unconj PC 85 its | conj J + conj PC 117 its | conj J + UNconj PC 303 its (stalls at 1.5e-2).

## Referee report 29 (adversarial; code reading + math; File 2 + report-28 patches)
Read: the spec_pc.py diff vs .bak_conj (the _lean path), spec_core.resid l.261-263 (amplitude), and the "Report-28 patches + File 2 CODED" section.

**Parity bookkeeping: STANDS.**
- Φ = A g(X) χ(|Y|) is even in θ, and θ(−φ) = −θ(φ), so Φ is even in φ.
- Hence Φ_ξ = r∂rΦ is even: diag(Φ_ξ) maps parity p -> p, so ev(PX) is right.
- Φ_θ is odd: diag(Φ_θ) flips parity, so PTpm = Qm^T diag(PT) Qp (p -> −p) and PTmp = Qp^T diag(PT) Qm are right. They mirror Dt_pm and Dt_mp (d_φ flips).
- The phase e^{−ikΦ} (Φ even) preserves the Fix(S) parity sg_k = −(−1)^k.

**Per-k L2 / Fps / Fom rebuild: STANDS.**
- Dx_k = Dx − ik PXe, Dtpm_k = Dtpm − ik PTpm, Dtmp_k = Dtmp − ik PTmp, and L2 = Dx_k Dx_k + Dtmp_k Dtpm_k. This is the per-harmonic image of Dxh∘Dxh + Dthh∘Dthh (Φ is τ-independent, so ∂τ -> ik exactly).
- Fps and Fom use the conjugated Dx_k and Dtpm_k. Wall row Dx[w0]: Φ = 0 there ✓.
- **k = 0: unchanged** (every Φ term carries k), so it is identical to the unconjugated block (only rebuilt instead of reused).

**Ring rows: STANDS (sign by sign).**
- resid maps to physical with ringphase(·, −1), i.e. ×e^{−ikΦL}, applies Lam / rs·ring, and maps back with ×e^{+ikΦL}.
- PC: ph = e^{−ikΦL}, and Lk = diag(conj ph) Lam diag(ph) = diag(e^{+ikΦL}) Lam diag(e^{−ikΦL}). The same holds for ringk. MATCHES.
- The ψ_ξ and ω_ξ ring terms, B[wN,:m] = Dx_k[wN] and (Pn^T rs Pn) Dx_k[wN], are consistent: e^{+ik}·e^{−ik}·Dxh = Dxh, and rs is diagonal, so it commutes with the phase. Lam and the phase preserve parity.

**Time-mean coefficients pt, px, ot, ox (unconjugated): STANDS.**
- The time-mean of a conjugated derivative is mean(Dxt f − Φ_ξ ∂τ f) = Dxt(mean f) − Φ_ξ·mean(∂τ f) = Dxt(mean f), because mean(∂τ f) = 0 exactly (a periodic mean).
- The k = 0 component is phase-free, so the mean coefficients are identical in both frames. VALID.
- The "harm" approximation (dropping the harmonic coupling of the coefficients) is as before.

**Amplitude patch: STANDS.** w1 (the k = 1 harmonic of the conjugated field) × e^{−iΦ} = the physical ω_1 (k = 1: e^{−ikΦ}). Paired with the physical phiref: correct sign.
- NOTE: the 3×3 border in PcHarm and spec_core.precond (l.366) still use the unconjugated amplitude functional. This is a preconditioner-only mismatch (valid), but conjugate it for consistency: co = conj(phiref)·e^{+iΦ}.

**Tests: PATCH (interpretation).**
- **Production-regime test (hat 8.1e-2 vs physical 6.3 at (40,49), i.e. 80x):** it convincingly shows the RELATIVE benefit. But 8e-2 (and 1.7e-2 at (80,147)) is dominated by the test envelope's |x|-kink (max(X, 0)), so it says nothing about spectral accuracy.
  - Redo it with a C^∞ envelope (e.g. the same S-step). Expected: geometric decay of the hat residual with (N, Np) and a plateau of the physical residual. Only then is the "N ≈ 40 suffices" claim tested.
- **GMRES counts (85 / 117 / 303):** consistent with report 28 (the unconjugated PC stalls at 1.5e-2, so the patch was necessary). The conjugated PC costs +38% iterations against the unconjugated problem, which is acceptable.
  - Caveat: a toy size (N24/Np33/K2) and an FD-matvec floor (1e-4) below the stated rtol 1e-8, so it is unclear where the counts were read. Re-measure with the quadratic-exact matvec (spec_newton's, t = 0.1|x|/|v|) to rel 1e-9.

**Memory/cost: PATCH.**
- Before, per parity: Dx, L2, Fps, Fom (4 dense reals, reused for all k). Now, per parity: Dx, Dtpm, Dtmp, PXe, PTpm, PTmp, odox, evot, evpt, odpx (10 dense reals), plus a per-k complex rebuild of L2, Fps and Fom: 3 matmuls of size m = Nx·mn.
- At production (N40, Np129): m = 41 × 65 = 2665, and each dense real is 57 MB. So 10 × 2 parities ≈ **1.1 GB** of extra storage.
- The per-k matmuls cost ≈ 3 × 2665³ ≈ 5.7e10 flops per k, i.e. ≈ 5e11 total (K = 8): minutes. Fine.
- But the peak memory measured before was **5.62 GB** (report 9) on the 7 GB box. +1.1 GB brings it to ≈ **6.7 GB, which is too tight**.
- Fix:
  - store PXe, odox, evot, evpt and odpx as SPARSE diagonal-type operators. They are diag-in-node reductions Q^T diag(·) Q, and are banded in the reduced basis, so they need not be dense.
  - Form PTpm and PTmp on the fly.
  - Delete the per-parity dense data once the last k of that parity is factored.
  - Then the peak is ≈ the previous plus 0.3 GB.

### File 3 (spec_residual.py, the C1a rigorous residual): exact change list
1. **Operator.** Replace the interior rows by the conjugated ones, symbolically expanded:
   - Dxh∘Dxh = Dxt² − 2Φ_ξ Dxt∂τ − (Dxt Φ_ξ)∂τ + Φ_ξ²∂τ², and the same with θ.
   - The needed coefficient functions are Φ_ξ, Φ_θ, **Dxt Φ_ξ, Dth Φ_θ** (second derivatives of Φ), Φ_ξ², Φ_θ².
   - The advection uses the four conjugated first derivatives.
   - The ∂τ terms are exact on the Fourier-in-τ representation (ik).
2. **Enclosures of Φ and its derivatives on cells.**
   - Φ = A g(X) χ(Y), with X = r cos θ(ξ,φ) and Y = r sin θ(ξ,φ) through the certified DCHEB map. Needs S, S', S'', S''' (for g'' and χ'') as INTERVAL functions.
   - The e^{−1/u} step must be handled rigorously:
     - exact 0 for u <= 0;
     - for small u > 0, a lower bound 0 and an upper bound e^{−1/u_hi} (no underflow trouble);
     - monotone pieces, and closed-form maxima of S' and S'' (or a Taylor model per cell).
   - Also enclose A = Om0/Uc as exact rationals (Om0 and Uc are fixed constants).
3. **Products coefficient × series in cell_sup_bound.** Φ-coefficients are C^∞ but not analytic (e^{−1/u} is Gevrey-2). Their Chebyshev/Fourier coefficients decay only like e^{−c√n}, so do NOT expand them globally.
   - Use CELL-WISE interval enclosures: sup over the cell of |coefficient| × (a cell enclosure of the spectral factor).
   - The branch-and-bound refinement must include the Φ-ramp regions (xs < X < xs + w, and the y-band); expect more cells there.
4. **Wiener sums.** Any global Wiener-sum shortcut must carry sup|Φ_ξ| (≈ 0.45 r ≤ 45 at the ring) and sup|Φ_θ| (≤ A·95·S'_max/Δy ≈ 3, times r). These inflate the bounds. Prefer cell bounds; keep Wiener only for the Φ = 0 region (X <= xs).
5. **Ring phase.** The ring/outer rows are FLOAT in C1a (non-rigorous) today. If made rigorous later, they need interval e^{∓ikΦL} at ring nodes (a node-based interval complex exponential). Otherwise, apply the same phase mapping in the float path via spec_core.resid; already consistent.
6. **Amplitude/drag rows.**
   - Drag: prove Φ ≡ 0 on r <= 5 (trivial: X <= r <= 5 = xs), so it is unchanged.
   - Amplitude: interval e^{−iΦ} on the phiref pairing (float today, so consistent via resid).
7. **Norms.** The value-weighted Ŷ rows are invariant (|e^{−ikΦ}| = 1, and the weights commute), so report Y from the conjugated residual directly. Document that Y_conj = Y_phys pointwise.
8. **Symmetry / metric checks.** Assert that Φ is even in φ (the Fix(S) defect check still holds), and that the conjugation uses the SAME δ-map (DCHEB) as Metric.
9. **MMS revalidation (required):**
   - (a) Φ = 0 regression: bitwise or 1e-14 equality with the current C1a.
   - (b) At Om0 = 0.38: a manufactured smooth Ŵ (C^∞ envelope), with the exact conjugated residual computed symbolically including all Φ terms. Require the rigorous upper bound >= the true sup and a tightness ratio < 2.
   - (c) A wave-like physical field (ω = e^{−ikΦ}Ŵ): show that the bound is small, i.e. no amplification by the Φ-coefficients.
   - (d) The timing: cell counts in the ramp and band regions.

| item | verdict |
|---|---|
| parity bookkeeping | STANDS |
| per-k L2/Fps/Fom; k = 0 unchanged | STANDS |
| ring conjugation vs resid | STANDS |
| unconjugated time-mean coefficients | STANDS (mean ∂τ = 0) |
| amplitude patch | STANDS (conjugate the PC border too) |
| production-regime test | PATCH (kinked envelope; redo C^∞) |
| GMRES counts | STANDS indicatively (re-measure with the exact matvec) |
| memory/cost | PATCH (+1.1 GB -> 6.7 GB peak; store sparse, free per parity) |
| File 3 list | as above (9 items) |

## Report-29 patches (applied)
- spec_pc lean path: diagonal-type reduced operators kept SPARSE, conjugation terms densified transiently per k,
  each parity's data freed after its last k (removes the ~1.1 GB increment). Regression: same GMRES count (117).
- PcHarm amplitude border row now pairs phiref with e^{-iPhi} (consistent with resid).
- *** Phi made ANALYTIC *** (the C^inf e^{-1/u} step is Gevrey, not analytic: its global Chebyshev/Fourier
  derivatives polluted the whole grid at the 1e-2 level, even at the wall). New Phi = (Om0/Uc) g(x) chi(y),
  g = ((x-xs)+sqrt((x-xs)^2+w^2))/2, w=5; chi = (1 - tanh((y^2-ym^2)/(2 ym bw)))/2, ym=65, bw=8.
  Phi(wall) ≈ 0.25 ≠ 0 — allowed: wall rows use conjugated derivatives; drag row is a time mean (k=0, phase-free);
  amplitude row uses e^{-iPhi}. Wall assertion removed.
- Production-regime accuracy (C^inf envelope, F rows, self-convergence vs N160/Np147):
  (40,49): hat 4.0e-4 vs physical 8.4 | (80,147): hat 1.2e-10 vs physical 1.9e-6.  => N≈40 is adequate for the wave.

## Phi as a shared POLYNOMIAL DEFINITION + File 3 CODED (spec_residual.py; backups *.bak_conj, spec_core.py.bak_conj2)
- Why: C1a computes HF/HG EXACTLY in dyadic polynomial arithmetic; a non-polynomial Phi would break exactness.
  Any smooth Phi is an exact change of variables, so Phi is now DEFINED as a polynomial:
  spec_core.phi_coeffs(): Chebyshev-in-s (deg < PHI_J = 24) x cosine-in-phi (|m| ≤ PHI_M = 12), float (dyadic)
  coefficients from a least-squares fit of phi_target (hyperbolic-softplus ramp x tanh(y²) band, ym=65, bw=20) on the
  DCHEB-mapped geometry; evenness enforced exactly.
- spec_core.set_conj evaluates Phi on the grid exactly and gets Phi_xi = Dxt Phi, Phi_th = Dth Phi by spectral
  differentiation — EXACT because deg Phi ≤ grid (asserted: N ≥ 23, Np ≥ 25).
- Fidelity: wake-axis |Phi - A g| ≤ 1.7 rad over r ≤ 100 (residual wavenumber ≤ 0.026, wavelength ≥ 240); off-wake
  |Phi| on the ring ≤ 1.3; in the band (y ≈ 55–85) partial phase where the k≥1 potential is ≤ e^{-21}.
  Degree choice: M = 20 gave collocation aliasing 1.1e-2 at (40,49); M = 12 gives 6.8e-4.
- spec_residual: conj_ops(PhiC) -> D_s = d_s - Phi_s d_tau, D_p = d_phi - Phi_phi d_tau (exact DA products);
  exact_residual(..., PhiC) uses D_s, D_p in P2, P0, J_s (chain-rule identities hold verbatim: D_s, D_p commute and
  obey Leibniz). wall_rows(..., PhiC) uses D_s. residual_bound(..., PhiC) threads it; outer_rows_float sets conj.
  PhiC=None reproduces the old code path exactly (identity of code paths).
- Cross-validation, C1a-exact vs spec_core-collocation (F rows, grid interior, K=1):
  (24,25): conj off 1.4e-2 | conj on 4.6e-2 ;  (40,49): conj off 7.5e-4 | conj on 1.0e-3.
  Both converge; the difference is spec_core's collocation aliasing (same order with and without conjugation).
  Exact conj residual cost at (24,25,K=1): 5 s; HF grows by deg Phi (J+23, M+12).
- Norm: |e^{-ikPhi}| = 1 and weights are phase-free => Y from the conjugated residual equals Y of the physical residual
  for value-weighted rows (report 27/29).

## Referee report 30 (adversarial; code reading + math; "Report-29 patches" + "Phi as POLYNOMIAL + File 3")
Diffs read: spec_core.py vs .bak_conj2 (phi_target, phi_coeffs, set_conj) and spec_residual.py vs .bak_conj (conj_ops, exact_residual, wall_rows, residual_bound, outer_rows_float). The spec_pc changes are taken from the section text (sparse storage, border e^{−iΦ}).

**(1) P2 / P0 / J_s under D_s, D_p: STANDS.**
- ω(s,φ,τ) = Ŵ(s,φ,τ − Φ(s,φ)) gives ∂s -> D_s = ∂s − Φ_s∂τ and ∂φ -> D_p = ∂φ − Φ_φ∂τ, in ANY coordinates. That includes C1a's (s,φ), where the metric coefficients m_ss, m_sp, m_pp2, m_p2, m_pp0, m_p0 are τ-independent multipliers and stay untouched.
- [D_s, D_p] = (∂φΦ_s − ∂sΦ_φ)∂τ = 0 (equal mixed partials of the polynomial Φ).
- Each D is a derivation, so Leibniz holds. ∂τ is exact on the τ-Fourier arrays, and mul(Φ_s, dtau f) is an exact DA product (dyadic Φ).
- So the chain-rule identities hold verbatim, including the mixed m_sp D_p(D_s f) term and J_s = D_pψ D_sω − D_sψ D_pω. PhiC = None gives the identical old path.

**(2) Wall rows with Φ(wall) ≈ 0.25 ≠ 0: STANDS.**
- ψ(τ) = Ψ̂(τ − Φ): ψ|wall = 0 ⇔ Ψ̂|wall = 0.
- ψ_ξ|wall = (2/L)(D_sΨ̂)(τ − Φ), so the conjugated wall row D_sψ = 0 ⇔ the physical ψ_ξ = 0. Both spec_core (psx = Dxh psi) and C1a (conj_ops in wall_rows) do this. ✓
- Drag: a periodic time-mean is shift-invariant at each wall point, so mean_τ(ω_phys) = mean_τ(Ŵ), and mean(D_s-derivative) = ∂s(mean Ŵ). The drag row evaluated on conjugated fields with conjugated derivatives equals the physical one. ✓
- No other wall rows are affected.

**(3) Φ_ξ = Dxt Φ exact; consistent with C1a: STANDS.**
- Φ is a polynomial of s-degree ≤ 23 ≤ N and φ-degree ≤ 12 ≤ (Np−1)/2 (asserted). So the Chebyshev and Fourier collocation derivatives are exact at the nodes, and c∂φΦ is an exact nodal product.
- Dxh f = (2/L)(∂s f − Φ_s∂τ f) + c(∂φ f − Φ_φ∂τ f) = (2/L) D_s f + c D_p f. This is the SAME conjugation as C1a's (Φ is a scalar field).
- The s-convention is identical: sv = 2ξ/L − 1 in both (s = −1 at the wall; phi_coeffs uses ξ = L(sv+1)/2). The Fourier index m = −M..M is laid out as (J, 2M+1) in both.
- Residual risk: DA's internal φ-index ordering (centred vs fft). The cross-validation (4) would show an O(1-40) discrepancy if it were wrong (the Φ-terms are large), so it is empirically consistent.

**(4) Cross-validation 1.0e-3 (conj) vs 7.5e-4 (baseline) at (40,49): STANDS as evidence.** The conjugation terms Φ_s∂τ carry |∇Φ| of O(10-40) times the field. Any error in them would dominate at the O(1-10) level. Agreement at the baseline aliasing level, converging from (24,25), is strong (not rigorous) evidence of correctness of the exact-DA conjugated operator.

**(5) Φ fidelity and the band: STANDS.**
- |Φ − Ag| ≤ 1.7 rad on the wake axis: the phase error matters only through its GRADIENT (≤ 0.026, i.e. a residual wavelength ≥ 240 > Rn). ✓
- Off-wake ring wiggle ≤ 1.3 rad over a scale of ~20 gives |∇Φ| of about 0.07: mild. ✓
- Band ym = 65, bw = 20: Φ_y ≈ A·95/(2·20) ≈ 1.1 (a y-wavelength ≈ 5.7/k), at amplitude e^{−kΩ·55} ≈ e^{−21}: negligible. ✓
- A φ-degree of 12 resolves θ-scales ~0.26 at θ ≈ 0.7 (unclustered zone). That is marginal but consistent with the quoted fit.
- The analytic Φ ≠ 0 upstream (softplus tail ≈ 0.06): harmless.

**(6) Remaining rigour gaps: PATCH (listed).**
- (a) Outer DtN/ring rows: FLOAT (spec_core.resid with set_conj). Status unchanged; they are still the non-rigorous part of Y.
- (b) Amplitude (and phase) rows: FLOAT. Fine: they are scalar equations and the NK treats them numerically, but they must be flagged.
- (c) cell_sup_bound cost:
  - HF degree grows by the Φ products. The Laplacian composition contains Φ_s², Φ_φ² and Φ_sΦ_φ, i.e. up to +2 × (23, 12) = +(46, 24). At (40,49) the coefficient array grows ×≈ (86/40)(73/49) ≈ 3.2, and the B&B cost grows about 3x (plus more cells where the bounds loosen).
  - Estimate: C1a 15-90 min instead of 5-30. Memory scales the same way: check it stays < 4 GB at K = 5.
- (d) The ψ-ring circulation defect B (report 25) is shared with FD and still unaddressed. It is a modelling error of the outer rows at odd k, not a Y-computation error.

**(7) Ready for a morning run? NOT as specified (N40/Np49/K5 → C1a). A staged run is proposed below.**
- **Accuracy vs the Y target.** The production-regime test shows a conjugated self-convergence error of **4.0e-4 at (40,49)** (1.2e-10 at (80,147)). The rigorous target from reports 24/26 is **Y ≲ 3.2e-7 (1 − Z1)²(1 − η), about 1e-7**.
  - At (40,49) C1a would certify Y ≈ 4e-4 (or 1e-3 per (4)): a valid bound, but useless for NK.
  - Interpolating the observed geometric rate (×3.3e6 from (40,49) to (80,147)), Y ≈ 1e-7 needs roughly **N ≈ 62, Np ≈ 105**.
  - PcHarm memory relative to the measured N40/Np129/K8 peak (5.62 GB): (65·105)²/(41·129)² ≈ 1.67 and K5/K8 = 6/9, so ≈ **6.2 GB peak. Tight on 7 GB.** Must be measured by a build-only dry run first.
- **Root cause still unconfirmed.** Neither the T-A nor the T-E3 test (report 26) was run. The conjugation fixes E3, and the ring-row resummation (Fix A) addresses A, but no run has shown that the conjugated spectral operator reproduces Re_c ≈ 46.3.
- **PROPOSED staged morning run** (each stage gated; referee approval only for Stage 1 until its script exists and passes smoke):
  - **Stage 1 (decisive, ≈ 10-20 min):** spectral steady state at Re = 46.344 and 50 (K = 0) at (N,Np) ∈ {(40,49), (64,105)}. Then the k = 1 linear eigenvalue (shift-invert near 0.38i) with conj ON and OFF.
    - PASS: with conj ON, the leading k = 1 growth rate crosses 0 within |Re_c − 46.344| < 0.5, and it agrees between the two resolutions to < 0.2; Om_c ≈ 0.357 ± 0.005.
    - FAIL: stop; the "31" cause is not fixed.
    - NEEDS CODE: a small driver using spec_pc blocks (per-k linear operator with conjugation), about 50 lines, with an MMS smoke test.
  - **Stage 2 (only if Stage 1 passes):** a PcHarm build-only dry run at (64,105,5): measure maxRSS; must be < 6.5 GB.
  - **Stage 3:** orbit Newton at Re = 50 (fixRe) seeded from the FD Re = 50 orbit.
    - The FD orbit files are interpolated by I_loc onto the spectral grid and CONJUGATED (Ŵ_k = e^{+ikΦ}ω_k).
    - No continuation; (N,Np,K) = (64,105,5).
    - PASS: |R|_inf < 1e-10, GMRES rel < 1e-9, St within 1e-3 of FD.
  - **Stage 4:** C1a (PhiC) on the output. PASS: MAX interior Y_om <= 1e-7, with upper/lower < 2.
- Until Stage 1 exists as a script with a smoke PASS, the run is **NOT APPROVED**.

| item | verdict |
|---|---|
| (1) P2/P0/J_s under D_s, D_p | STANDS |
| (2) wall + drag rows with Φ(wall) ≠ 0 | STANDS |
| (3) Φ_ξ exact / C1a consistency / s convention | STANDS (DA index layout empirically confirmed) |
| (4) cross-validation | STANDS (strong evidence) |
| (5) Φ fidelity / band | STANDS |
| (6) rigour gaps | PATCH (float outer/amplitude rows; C1a cost ×3; defect B open) |
| (7) morning run | NOT READY: (40,49) gives ≈ 4e-4 >> 1e-7; the Re_c fix is unconfirmed. Staged plan above; Stage 1 must be coded and smoked first |

## "Seconds" attempt — what was built and measured (Sept 25)
### C1a-fast (rigorous ball / l1 versions of the conjugated C1a)
- spec_residual_ball.py: entrywise balls, products via Arb (python-flint arb_poly) on the Kronecker/Laurent layout.
  Containment vs exact C1a: violation ratio <= 0.01 (PASS). Speed: SLOWER than exact (9.8 s vs 5.5 s at 24/25/K1).
- spec_residual_fft.py: per-k l1 radii; products = compensated direct convolution (ORO Sum2) when one factor is
  small (metric, Phi), Arb for field x field; d_s only on exact inputs (conjugated 2nd derivatives expanded).
  (A float-FFT product with Higham's a-priori bound was tried first: rigorous but radii 1.8e-4 — useless.)
  Containment PASS (viol 6e-4 F, 8e-3 G). Radius contribution to weighted Y_om: 2.7e-7 at k=±1 (> the 1e-7 target).
  Speed at (40,49,K3): 39.8 s vs EXACT 26.6 s.  => NO SPEED GAIN; exact C1a stays the production path.
### fast_pipeline.py (stages rec / pc / orbit / c1a / smoke)
- Stage 1 k1 matrix by exact central differences column by column + shift-invert eigs with frozen-symbol iteration.
- Stage 3 seeds from orbit_Re50_64x48_R100_K3.npy via Transfer.from_fd, conjugates (hat_k = e^{ikPhi} phys_k),
  phiref = even part of physical om_1; PC rebuilt each of the first 4 steps.
- SMOKE (N24/Np25/K2, all stages run end to end in ~110 s): steady ramp 10/20/30 converged (|R| ~ 1e-10);
  k=1 eigenvalue at Re=30: lam = -0.0192 + 0.3451i (stable at 30 — the old spectral pilot had Re_c = 31);
  PC build 0.4 s; Stage 3 from the FD seed (|R| = 534) does NOT converge at toy size (GMRES at 367-its cap,
  rel 1e-5 .. 0.9; |R| oscillates 3–200) — expected if no orbit exists at toy resolution (toy spectral Re_c > 50
  in the N16 record), but undiagnosed; Stage 4 runs (exact conj residual 9 s, bound 32 s).

## Referee report 31 (adversarial; code reading + math only, nothing run)
Read: spec_residual_fft.py (WA, add, dphi, dtau, ds, _laurent, _kconv, _direct, _arb_center, mul, FMetric, _derivs, _phi_parts), spec_residual_ball._kron_real, and all of fast_pipeline.py.

### (1) spec_residual_fft.py rigour: STANDS (with notes)
- **Per-k l1 radii.**
  - add: |fl(a ± b) − (a ± b)| <= u(|Re| + |Im|) per entry; the charge 2U(|sa||a| + |sb||b|) is conservative, and sa ∈ {±1, ±2, 4} scalings are exact.
  - dphi: M·w (|m| <= M) ✓. dtau: |k|·w per k ✓.
  - mul: ||fg||_{l1} <= ||f||_{l1}||g||_{l1} for Chebyshev × Fourier, applied per k, gives W_a*w_b + w_a*W_b + w_a*w_b (convolved in k) ✓.
- **Laurent fold:** L = 2·(Laurent coefficients), X = La*Lb = 4·(product). c_j = (X_j + X_{−j})/4 for j >= 1 and c_0 = X_0/4. This is exact algebra; the fold does not increase l1, and /4 is exact. ✓
- **_direct (ORO Sum2):**
  - Per output entry there are at most P = nnz(S_) terms, so using γ_P (>= γ_{P−1}) is conservative.
  - Each term pr = sr·Br − si·Bi has error <= γ_2(|sr Br| + |si Bi|), so |p − sb| <= √2γ_2|s||b| ✓.
  - Sum2 per real part: |res − Σp| <= u|Σp| + γ_{P−1}²Σ|p|. With |p| <= (1 + √2γ_2)|s||b|, the coefficient γ_P²(1 + √2γ_2) + √2γ_2, doubled for re + im, is ✓.
  - The per-k aggregation Σ_{j,m}Σ|s||b| = conv_k(Sk, Bk) ✓. The final fl(hi + lo) is covered by the +2U|out| term ✓.
  - TwoSum (Knuth) is error-free under IEEE round-to-nearest; no FMA/fast-math is assumed. Note this in the doc.
- **_arb_center:**
  - The 3-multiplication complex product (P1 = ReRe, P2 = ImIm, P3 = (Re+Im)(Re+Im)). The float sums Re+Im carry an input radius of 2U|·| ✓.
  - The output radii are r1 + r2 (re) plus r3 + r1 + r2 (im), plus 3U(|P1| + |P2| + |P3|) for the three float subtractions (≈ γ_1 + γ_2, covered with the (1 + 1e-12) factor) ✓.
  - _kron_real: Kronecker packing uses the FULL output strides (Sn, Sm), so there is no index overlap ✓. mid -> float adds U|mid| ✓. rad -> float ×(1 + 4U) guards against float(mag) rounding ✓.
- **Expanded conjugated second derivatives: VERIFIED.**
  - D_sD_s f = f_ss − 2Φ_s f_sτ − Φ_ss f_τ + Φ_s² f_ττ.
  - D_pD_s f = f_ps − Φ_s f_pτ − Φ_p f_sτ − Φ_ps f_τ + Φ_pΦ_s f_ττ.
  - D_pD_p similarly.
  - This expansion is needed precisely because ds is only allowed on exact inputs: an l1 error ball is not differentiable in s (the Chebyshev derivative is unbounded on l1). So ds acts only on ψ, ω and Φ (exact), while dphi and dtau act on balls (bounded by M and |k|). CORRECT design.
- **ds on exact input:** integer D (entries < 2^53, the product _dmat(J−1)@D is exact). The einsum rounding is <= γ_J Σ|D||a| per part, and the 2γ_J charge on re + im is ✓. The output is correctly marked non-exact.
- **scalar mul:** |sv|w_f + w_s W_f + w_s w_f + rounding ✓.
- **DA -> WA:** conversion rounding <= u per part, radius 2U(|re| + |im|) ✓.
- Containment PASS (violation <= 8e-3) is consistent with this.

### (2) spec_residual_ball.py: STANDS
- Entrywise balls with Arb products via Kronecker-packed arb_poly are correct: the packing index uses the output strides.
- P3 radius: the float (Re + Im) inputs carry 2U|·| radii. ✓
- It is slower (9.8 s vs 5.5 s), as reported.

### (3) Keep exact C1a for production: STANDS. But a faster rigorous route WAS missed.
- The profile is in your own smoke: Stage 4 took "exact conj residual 9 s, **bound 32 s**". At production the **cell_sup_bound branch-and-bound dominates**, not the product arithmetic. The "seconds" effort optimised the cheaper part.
- Faster rigorous options:
  - (a) Vectorise cell_sup_bound: evaluate all cells of a level at once with batched Chebyshev-Clenshaw/Fourier in numpy, plus rigorous per-cell Lipschitz (derivative-l1) enclosures instead of per-cell Taylor-p recursion.
  - (b) A global a-priori split: sup over cells <= (sup of the float centre on a fine grid) + (max(derivative l1) × half-spacing) + (the centre's l1 radius). One fine-grid evaluation by FFT (a rigorous FFT error bound is not needed; it is only a lower-bound estimate plus a Lipschitz correction). Refine only cells near the max.
  - (c) Keep the exact DA residual; the radius issue (2.7e-7 in the fft route) then disappears.
- Also: the fft-route radius 2.7e-7 at k = ±1 is dominated by l1 bookkeeping of the large Φ-products (|Φ_s| ≈ 45 × fields). Double-double centres (Sum2 already half-done) would cut it by about 1e-8, if that route is ever needed.

### (4) fast_pipeline.py
**Stage 1: STANDS in math; PATCH for production size.**
- **k1_matrix exactness:** the base is steady and Φ is τ-independent, so the linearisation commutes with τ-shifts. Harmonics decouple (no J_{1,−1}) and J_11 is C-linear. The perturbation 2cos τ·e_q has harmonic-1 coefficient 1, fft[1]/NT extracts it, and the central difference is exact (resid is quadratic). ✓
- **Mass/+iOm correction:** F contains −Om∂τω, i.e. −iOm on interior ω rows at harmonic 1. Adding +iOm·Mdiag gives the operator without the time derivative, and λ M v = A' v with M = I on interior ω rows (0 on the ψ, wall and ring algebraic rows) is the correct generalised eigenproblem. ✓
- **Ring rows / conjugation:** the symbol(Re, i·Om) and the conjugation ∂τ -> i are FROZEN at the current Om, and the frozen-symbol iteration Om <- Im λ makes them consistent at convergence. At the crossing (Re λ = 0, Im λ = Om) it is exact, so the Re_c interpolation of the growth-rate zero is legitimate. Away from the crossing Re λ is approximate, which is harmless for root-finding. ✓
- **eigs:** op = (A − σM)^{−1}M gives μ = 1/(λ − σ) and λ = σ + 1/μ ✓. Singular M is fine (infinite eigenvalues map to μ = 0).
- **PATCH (parity):** A contains both φ-parities. The Hopf mode has sg_1 = +1 (harmonic 1 even in φ). Picking "Im > 0.05, closest to σ" could return an odd-parity (varicose) mode. Print the parity of the selected eigenvector, or restrict to the Fix(S) harmonic-1 subspace (as PcHarm does).
- **BLOCKING at (64,105):** dense A of size 2·Nx·Np = 13650: A is 3.0 GB, (A − σM) plus the LU is another ~6 GB, which OOMs on the 7 GB box. At (40,49) the size is 4018, i.e. 0.26 GB: fine. Fix: assemble per parity (m = Nx·mn ≈ 65 × 53 = 3445 per parity, so 6890 complex ≈ 0.76 GB) or use sparse shift-invert.
- **Re_c interpolation:** a quadratic in (44, 46, 48) with the root nearest 46.344 is fine. Om_c is interpolated ✓. The steady ramp at K = 0 needs no conjugation (k = 0 is phase-free) ✓.
- **Missing:** a conj-OFF comparison from the command line (needed to show the fix matters). Add an argument.

**Stage 3: STANDS in construction; UNPROVEN in convergence.**
- The seed via Transfer.from_fd gives physical fields. The conjugation hat_k = e^{+ikΦ}phys_k is the correct direction (phys_k = e^{−ikΦ}hat_k).
- phiref = the even part of the PHYSICAL ω_1 of the seed, normalised to ⟨phiref, w1⟩ = 1. It pairs with the resid amplitude row w1·e^{−iΦ} (physical), so the gauge is consistent at the seed.
- The PC is rebuilt at each of the first 4 steps. ✓
- **No globalisation:** Newton from |R| = 534 without a line search or damping. spec_newton rejects non-decreasing steps only below 1e-7.

**Stage 4: STANDS.** The call passes PhiC = S.PhiC, mode 'Re', and the (N,Np,K) grid of the Stage-3 output.

### (5) Smoke Stage-3 non-convergence: NOT yet explained. Three candidates:
- (i) no orbit exists at the toy resolution (the toy spectral Re_c could be > 50);
- (ii) GMRES failure: the cap of 367 its with rel up to 0.9. Newton directions are garbage whenever rel ≳ 0.1, whatever the orbit's existence. Far from the solution, the time-mean-coefficient PC is poor, because the seed has O(1) fluctuations and rough interpolated fields;
- (iii) no damping from a rough seed. I_loc cubic interpolation of an under-resolved FD field has C¹ kinks, which spectral differentiation amplifies; hence |R| = 534.

**Cheapest diagnostics (seconds each):**
- (a) One k1_eig at toy size (24,25) at Re = 50. If Re λ < 0, no orbit exists at the toy grid, which explains (i).
- (b) Print |R| of the seed split into interior-ω, interior-ψ, wall, ring and scalar rows. If the interior dominates, it is seed roughness (iii).
- (c) Rerun Stage 3 at toy size with a backtracking line search (halve the step until |R| decreases), and log the GMRES rel per step.
- Before any production Stage 3, require at least one toy/medium case that converges from a spectral seed (for example the toy's own orbit at Re slightly above ITS Re_c, if (a) shows one).

### (6) Is Stage 1 approvable?
- **(40,49): APPROVABLE** (the math is correct; memory ≈ 0.3-0.8 GB; runtime ≈ 5-10 min: a steady ramp of ~2 min plus 3 Re × up to 3 frozen-symbol iterations × one dense k1 build of 4018 columns at K = 1). With the parity print added, or accepting the risk.
  - Command:
    cd /root/cyl/prod && timeout 1800 nice python3 -u fast_pipeline.py rec 40 49 > fast_rec_40_49.log 2>&1; echo exit=$? >> fast_rec_40_49.log
  - PASS: exit = 0, and the "STAGE 1 RESULT" line has |Re_c − 46.344| < 0.5 and |Om_c − 0.357| < 0.005.
  - FAIL: any other outcome. In particular Re_c < 40 means the "31" cause survives the conjugation plus Fix A, so stop the Re = 50 pipeline.
  - INFORMATIVE only: no downstream claim uses its number.
- **(64,105): BLOCKED** by the dense-A memory (≈ 9 GB). Needs the per-parity or sparse assembly. Rerun smoke after the change.
- A referee-approved entry for MORNING_RUNS.md is given above (the (40,49) command); the coordinator may copy it there.

| item | verdict |
|---|---|
| (1) fft rigour (l1, ORO Sum2, _arb_center, D-expansions, ds rule, scalar mul, DA->WA) | STANDS |
| (2) ball rigour | STANDS |
| (3) keep exact C1a | STANDS; missed route: vectorise/Lipschitz-ise cell_sup_bound (it is the dominant cost) |
| (4) Stage 1 math | STANDS; PATCH: parity selection; conj-OFF switch; BLOCKING dense memory at (64,105) |
| (4) Stage 3 construction | STANDS; PATCH: add a line search |
| (4) Stage 4 call | STANDS |
| (5) smoke Stage-3 failure | UNEXPLAINED; three candidates; cheapest diagnostics (a)-(c) |
| (6) Stage 1 approval | (40,49) APPROVED as an informative run; (64,105) BLOCKED |
