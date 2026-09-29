# Normal-form seed for x̄ (by hand, for referee 34)
Goal: replace the FD-interpolated seed (residual 534, rough Poisson rows) with a spectral, O(ε³)-accurate seed built
from the Hopf normal form, using only operators we already have (all conjugation-aware, dealiased).

## Setup (retarded-time frame, Fix(S), grid (N, Np, K))
F(x; Re, Ω) = spec_core.resid (field rows), x = time samples. The base X0(Re) is steady (k=0).
Blocks at the base, from spec_pc.PcHarm(..., keep_raw, dealias=True): these are EXACT Jacobian blocks of resid about a
steady base (verified to 1e-13 at k=1):
  J_k(λ) = A_k − λ M_k   (k = 0, 1, 2; M_k = interior-F-row mass; ring symbol frozen at λ = ikΩ)
Quadratic part: resid is exactly quadratic in the fields, so
  Q(a, b) := ½[F(X0+a+b) + F(X0−a−b) − F(X0+a−b) − F(X0−a+b)]/2 is the exact symmetric bilinear form (polarisation;
  no truncation). The τ-samples carry the harmonics; project Q's output onto harmonic k by FFT.

## Order by order (ε = amplitude, x = X0 + ε x1 + ε² x2 + ε³ x3; Re = Re_c + ε² μ2; Ω = Ω_c + ε² ω2)
O(ε):   J_1(iΩ_c) q = 0,  x1 = q e^{iτ} + c.c.   [the k=1 eigenvector at Re_c: Stage-1 block, seconds]
        adjoint p: J_1(iΩ_c)^H p = 0; normalise <p, M_1 q> = 1.
O(ε²):  x2 = A00 + (A20 e^{2iτ} + c.c.)
        A_0 A00 = −2 Q(q, q̄)|_{k=0}        (k=0 block, steady Jacobian — one sparse/dense solve)
        J_2(2iΩ_c) A20 = −Q(q, q)|_{k=2}    (k=2 block at λ = 2iΩ_c — one solve; conjugation terms carry k=2)
O(ε³) solvability (Fredholm, projection on p):
        ℓ := <p, 2Q(q̄, A20) + 2Q(q, A00)>|_{k=1}
        μ2 σ' + i ω2' ... ⇒ μ2 = −Re(ℓ)/σ',  ω2 = Im(ℓ) − μ2·Im(dλ/dRe)
        σ' = Re(dλ/dRe) from the Stage-1 eigenvalues (44, 46, 48 already bracket).
Amplitude at Re = 50:  ε50² = (50 − Re_c)/μ2   (supercritical ⇔ μ2 > 0 ⇔ Re ℓ < 0).
Seed:  x̄0 = X0(Re_c) + ε50(q e^{iτ} + c.c.) + ε50²(A00 + A20 e^{2iτ} + c.c.) + ε50² μ2 ∂_Re X0,
       Ω = Ω_c + ε50² ω2.   Error O(ε50³) in the fields, O(ε50⁴) in (Re, Ω).
Cost (40,49): 1 steady at Re_c (reuse Stage-1 states, secant), 1 eigen + 1 adjoint (k=1 block, ~6 s each),
       2 linear solves (k=0 and k=2 blocks), ~6 polarisation resid calls. Total: under a minute after the steady state.

## Validity gate (decides direct Newton vs a short ε-continuation)
Size check with the FD orbit at Re=50: |ω1|/|ω0| ≈ 1.25/28.5 = 0.044 per harmonic, ratio ~0.12 per harmonic,
so ε50 ~ 0.04–0.1 in base-flow units ⇒ relative seed error ε³ ~ 1e-4 – 1e-3.
The Newton basin measured earlier is ~2e-3 relative. So:
  GATE: if ε50·|q|/|X0| ≤ 0.06, run Newton directly at fixRe from x̄0 (expected 2–4 steps);
        otherwise run 2–3 ε-continuation steps (mode 'eps': ε fixed, Re unknown) from ε = ε50/3, each seeded from the
        normal form at that ε, then one fixRe solve.
Caveat carried from Landau arc (§66): the normal form's REACH can be short (earlier estimate dRe ≲ 0.05 on a different,
wrong-branch operator). The gate measures it directly instead of trusting that estimate.

## Why this fixes Stage 3
- The seed lives on the spectral grid (no FD interpolation), so its Poisson rows are consistent: residual O(ε³).
- It uses the SAME dealiased operator Newton solves, so if Re_c(dealiased) > 50 on a grid, μ2 < 0 or ε50² < 0 is
  flagged immediately (the orbit does not exist there) — no silent divergence.
Prerequisite: the dealiased k=1 Re_c at (40,49) and (64,105) (report 32's item 5b) — the seed is built at that Re_c.

## Referee report 34 (adversarial; math + code reading only)

### (1) Order-by-order equations for THIS discretisation
- **Quadratic structure: STANDS at fixed (Re, Om, D).**
  - F = ν(Dxh² + Dthh²)ω/E2 − adv/E2 − Om∂τω: ν = 2/Re is a fixed coefficient, and adv is the only quadratic term.
  - The Poisson rows, the wall rows and the ring rows (with a symbol fixed by (Re, Om, k)) are linear. fs = Rn(sinθ + Λ sinθ) + Rn s_src(Re) D is affine.
  - The drag and amplitude rows are affine.
  - So F(X0 + h) = F0 + J h + B(h,h) EXACTLY, with B symmetric and field-only.
- **Polarisation normalisation: FAILS (a factor 2).**
  - With a quadratic F: F(X0+a+b) + F(X0−a−b) − F(X0+a−b) − F(X0−a+b) = 2[B(a+b,a+b) − B(a−b,a−b)] = **8 B(a,b)**. So ½[…]/2 = 2B(a,b) = D²F(a,b).
  - The O(ε²) equations as written (A_0 A00 = −2Q(q,q̄), J_2 A20 = −Q(q,q), ℓ = ⟨p, 2Q(q̄,A20) + 2Q(q,A00)⟩) are the standard ones with **Q ≡ B**.
  - Fix: define Q(a,b) := [·]/8. Simpler and exactly equivalent: evaluate the real x1 = 2Re(q e^{iτ}) and use F(X0 + x1) + F(X0 − x1) − 2F0 = 2B(x1,x1). Its FFT harmonic 0 is 2·2B(q,q̄) and harmonic 2 is 2·B(q,q). Use the same trick for the O(ε³) mixed terms (x1, x2) at harmonic 1.
- **k-projection: STANDS.** It needs K >= 2 on the grid for x2 (and harmonic-1 output from k1 × k2 products). The dealiased τ-product is exact for |k| <= K outputs. The grid K = 5 is fine.
- **Ring rows / frozen symbol: STANDS for the O(ε²) blocks, PATCH at O(ε³).**
  - For a time-periodic solution λ = ikOm exactly, so J_2(2iΩ_c) with the symbol at 2iΩ_c is exact at O(ε²) (the Ω shift is O(ε²), so it acts at O(ε⁴)). ✓
  - At O(ε³), however, J_1 depends on Om through BOTH −iOm M_1 AND the ring symbol μ(λ = iOm) (nonlinear in Om). The ω2 coefficient is therefore ⟨p, (∂_Om J_1) q⟩ = −i⟨p, M q⟩ + ⟨p, (∂_Om ring rows) q⟩, not just −i.
  - Include the ring term (a finite difference of the k=1 block in Om, cheap), or show it is negligible (p's weight on the ring rows).
- **Drag scalar D: PATCH.** D is an unknown, and it enters the ψ ring row (via s_src·D) and the drag row. The O(ε²) k=0 solve must use the BORDERED k=0 system (fields + D, with the drag row). Otherwise A00 violates the drag and ring rows at O(ε²).
  - The steady k=0 Jacobian at Re_c is invertible (the Hopf eigenvalue is at k = 1), so the bordered solve is fine.
- **Amplitude/phase gauge: PATCH (state it).**
  - Fix the phase of q so that ⟨phiref, q_phys⟩ > 0 is real.
  - Set Newton's phiref := normalised PHYSICAL q (i.e. e^{−iΦ}q̂ on the grid), NOT the FD mode.
  - Then the seed satisfies the amplitude row ⟨phiref, w1 e^{−iΦ}⟩ = ε exactly at O(ε) and the phase row identically. Newton's 'eps' mode at ε = ε50 is consistent.

### (2) μ2, ω2 and ∂_Re X0
- **Solvability:** with ȧ = λ(Re)a + c|a|²a and c = ⟨p, 2B(q,A00) + 2B(q̄,A20)⟩ (quadratic F, so no cubic term), ⟨p, M q⟩ = 1:
  - μ2 = −Re(c)/σ' with σ' = Re(dλ/dRe): STANDS.
  - **ω2 = Im(c) + μ2 Im(dλ/dRe)**, a PLUS sign. The file's "Im(ℓ) − μ2 Im(dλ/dRe)" is a **sign error: FAILS**.
  - With the Om-dependence of the ring symbol, divide by the true ∂_Om coefficient from (1).
  - dλ/dRe from the Stage-1 eigenvalues (44/46/48) is fine: it contains the base change, ν and the ring.
- **∂_Re X0: needed, but better REPLACED.** ΔRe = 50 − Re_c ≈ 3 is not infinitesimal. The linear base shift leaves an O(ΔRe²) ≈ 9|∂²_Re X0| base error, comparable to or larger than ε³.
  - Use the EXACT steady base X0(50) (one more steady solve, already cheap) as the k=0 part.
  - If ∂_Re X0 is kept: A_0 ∂_Re X0 = −∂_Re F(X0), with ∂_Re F = −(2/Re²)Δω/E2 + the ring-symbol Re-derivative + the s_src'(Re)·D term. That is one bordered k=0 solve.

### (3) Conjugation: STANDS.
The blocks J_k carry −ikΦ_ξ and −ikΦ_θ (k = 1, 2). Q is evaluated through the conjugated resid, and the harmonic projection is phase-consistent (the products preserve the retarded frame). Everything is in the same frame.

### (4) Validity gate and basin: PATCH.
- The FD amplitude ratios (|ω1|/|ω0| ≈ 0.044, |ω2|/|ω1| ≈ 0.12) are consistent with ε ≈ 0.1 at 6% above onset.
- The Stuart-Landau truncation is known to track the cylinder's lift amplitude well up to about 10-20% above onset, so the O(ε³) seed is plausible.
- But the error constant C in C·ε³ is unknown. "1e-4 to 1e-3" is an estimate, and the "2e-3 basin" was measured on a toy manufactured case with a different PC.
- Replace the predicted gate by a MEASURED one:
  - compute |R(x̄0)|;
  - take one Newton step with the conjugated PcHarm;
  - accept the direct route iff |R| contracts by >= 10x with GMRES rel < 1e-6;
  - otherwise use the ε-continuation fallback (as proposed).

### (5) Prerequisite (the dealiased Re_c first): STANDS.
If the dealiased Re_c(40,49) > 50, then no orbit exists on (40,49) in the scheme Newton solves.
- (i) Use (64,105), IF its dealiased Re_c < 50 AND the pointwise/dealiased agreement is < 0.2. Newton at (64,105,K=5) must first pass the Stage-2 memory dry run (≈ 6.2 GB).
- (ii) If both grids give > 50 (while the physics gives ≈ 46.7), that is a DISCRETISATION defect. Raise Np only (φ-aliasing is the suspect; memory ∝ Np²) before touching N.
- Do NOT switch the solved scheme to pointwise products: C1a evaluates exact continuum products, so the dealiased scheme is the consistent one.

### (6) Approvable once coded: YES, as a short run (< 2 min at (40,49) after the steady state), after these smoke tests pass at toy size where an orbit exists (e.g. the toy at its own Re_c + 1):
- (a) Exact quadratic structure: ||F(X0+h) − F0 − Jh − B(h,h)|| <= 1e-12·||F|| for random h (B by the corrected /8 polarisation, J by the block). Symmetry B(a,b) = B(b,a).
- (b) Eigen/adjoint residuals ||J_1 q||, ||J_1^H p|| <= 1e-10, with ⟨p, M q⟩ = 1.
- (c) **Seed-residual scaling:** |R(x̄0(ε))| ∝ ε³ over ε ∈ {0.01, 0.02, 0.04} (a slope of 3 ± 0.2). This is decisive for the whole construction, including the factor-2 and sign fixes.
- (d) Normal form vs direct: two small-amplitude 'eps'-mode Newton orbits at ε1, ε2 give Re(ε) and Om(ε). Their slopes must match μ2 and ω2 within 5%. This checks the ω2 SIGN and the ring ∂_Om term.
- Then at production:
  - (40,49) only if the dealiased Re_c < 50;
  - PASS = the measured gate is met and fixRe Newton converges (|R| < 1e-10) within 6 steps;
  - FAIL = run the ε-continuation fallback, reported separately.

| item | verdict |
|---|---|
| (1) quadratic structure | STANDS |
| (1) polarisation /2 | FAILS (factor 2; use /8 or the x1-trick) |
| (1) k-projection | STANDS |
| (1) frozen ring symbol | STANDS at O(ε²); PATCH at O(ε³) (∂_Om ring term) |
| (1) D row | PATCH (bordered k=0 solve) |
| (1) gauge | PATCH (phiref := physical q) |
| (2) μ2 | STANDS |
| (2) ω2 | FAILS (sign: + μ2 Im λ') |
| (2) ∂_Re X0 | replace by the exact X0(50) (ΔRe ≈ 3) |
| (3) conjugation | STANDS |
| (4) gate | PATCH (measure it; the basin number is not transferable) |
| (5) prerequisite | STANDS; fallback plan above |
| (6) approval | YES once coded and smoke tests (a)-(d) pass |
