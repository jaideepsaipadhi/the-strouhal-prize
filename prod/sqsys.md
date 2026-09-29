# sqsys — the square Re-fixed NK map with one real phase row

Code: `sqsys.py` (class `SqSys`, method `F`). It wraps `orbit.resid` and does not modify it. Check: `python3 sqsys.py` (about 3 s).

## 1. The map
Fix Re = 50 (so nu = 2/Re and the DtN symbols at lam_e = ikΩ depend only on Ω). The real unknown is

x = ( ψ̃_0, ω_0 ∈ R^n ;  Re ψ_k, Im ψ_k, Re ω_k, Im ω_k ∈ R^n for k=1..K ;  D ; Ω ),  with ψ̃_0 = ψ_0 − r sin θ,

so dim x = 2n + 4nK + 2 =: N. Here n = Nr·Nt and θ is the mapped angle a.T.

F(x) ∈ R^N is made of:
- (a) Re of the k=0 field rows (2n);
- (b) Re and Im of the k≥1 field rows (4nK);
- (c) the D-row D − drag(ω_0);
- (d) the phase row p(x) = Im⟨φ, ω_1⟩ (⟨a,b⟩ = a^*b).

The rows are evaluated as `orbit.resid(a, X(x), ·, φ)`, where X(x) puts ψ_0 = ψ̃_0 + r sin θ back and appends Re = 50. The complex amplitude row ⟨φ,ω_1⟩ − ε of `orbit.resid` is dropped: its real part, which fixed Re, has no job once Re is fixed. Its imaginary part is kept as (d). Size: 2n+4nK+2 equations for 2n+4nK+2 unknowns, so the map is **square**. For 64×32, K=3 this gives N = 28674.

## 2. Well-posedness (proved for the discrete map)
**(i) Real structure.** Suppose the input is real at k=0 and the ladder is conjugate-completed (ω_{−k} = conj ω_k, as `resid` builds it). Then the k=0 field rows are real. The linear part at k=0 has real coefficients: lam_e = 0, and Lam, s_src, Dth, D2th, q2, rs are real. The convolution Σ_j u_j·∇ω_{−j} pairs term j with its complex conjugate, term −j. So dropping Im of the k=0 rows loses no equation. This was checked on x̄: max |Im k=0 rows| = 0.0 exactly.

**(ii) The shift is exact.** x ↦ X(x) is affine with identity linear part. So F(x) = resid(X(x)), DF(x) = D resid(X(x))·J with J a constant coordinate injection, and D²F = D² resid. The residual value, Y0, Z0, Z2 and ‖A‖ are all invariant under the shift. The only change is the unknown's size: ψ̃_0 has no O(r) growth, so the X-norm of the unknown is finite as R → ∞. The free-stream term stays as the inhomogeneous boundary datum fs in the outer ψ row, and nothing is double-counted because F literally evaluates the old rows.

**(iii) Smoothness.** F is quadratic in the field unknowns and affine in D. Ω enters in two places:
- the term −ikΩω_k, which is bilinear;
- the outer-row DtN symbols at lam_e = ikΩ, through μ_k = sqrt(λ² + 2iλkΩ) with λ = 1/(2ν) > 0.

For Ω > 0 and k ≥ 1, λ² + 2iλkΩ lies in the open right half-plane (real part λ² > 0). The principal root is therefore real-analytic in Ω there, with Re μ_k ≥ λ. So F is real-analytic on {Ω > 0}, and DF and D²F are locally Lipschitz, which is what NK needs.

**(iv) The symmetry is removed.** Let T_s: ω_k ↦ e^{iks}ω_k, ψ_k ↦ e^{iks}ψ_k, with (D,Ω) fixed. Each harmonic row of `resid` is equivariant: row_k ↦ e^{iks} row_k, because the convolution indices add. The D-row depends only on ω_0, so it is invariant. So the field and D rows G (N−1 of them) vanish on the whole circle T_s x̄. Differentiating in s gives G'(x̄)τ = 0 with τ = (ik ψ_k, ik ω_k; 0; 0). Along the circle p(T_s x̄) = Im(e^{is}c), where c = ⟨φ, ω̄_1⟩. It has exactly two zeros in [0, 2π): s = −arg c and s = −arg c + π. Its derivative there is ±|c|, and p'(x̄)τ = Re⟨φ, ω̄_1⟩ = |c| ≠ 0 at the chosen one. At x̄ we have c = 1.10046 (real to 2e−17). So the phase row selects an isolated representative. The other representative is at distance ≥ 2‖ω̄_1‖ from the first, and any NK uniqueness radius must stay below that.

**(v) Nondegeneracy theorem.** DF(x̄) = [G'(x̄); p'(x̄)] is invertible **iff** dim ker G'(x̄) = 1.

Proof. G'(x̄) has N−1 rows and N columns, and τ ∈ ker G'(x̄).
- (⇐) If ker G' = span τ, then G' has rank N−1. If DF v = 0, then v = cτ, and p'τ ≠ 0 forces c = 0. So DF is injective, hence invertible.
- (⇒) If dim ker G' ≥ 2, then ker G' ∩ ker p' ≠ {0}, so DF is singular. ∎

Splitting the Ω column, dim ker G' = 1 is equivalent to two conditions: ker D_{(U,D)}G = span τ_U (geometric simplicity of the Floquet multiplier 1), and ∂_Ω G ∉ range D_{(U,D)}G. The second condition is the algebraic simplicity ⟨w*, Mτ⟩ ≠ 0 of PHASE_BORDER.md, since ∂_Ω G = −(ikω_k) = −Mτ_U. So the square map is well posed. It is square, smooth, and free of the continuous symmetry. Its Jacobian at a solution is invertible exactly under the standard hyperbolicity hypothesis of Floquet multiplier 1 being algebraically simple, and it needs no condition on Re-transversality. That transversality was the price of the old amplitude row.

The same argument carries over to the continuous problem once G'(x̄) is Fredholm of index 1 on the (U,D,Ω) space. Index 0 in U at fixed Ω is asserted in PHASE_BORDER/GALDI_B, not proved here.

## 3. Check (the one allowed computation, 3 s)
At the saved orbit `orbit_Re50_64x32_R100_K3.npy` with φ = `orbit_Re50_phi_64x32_R100.npy`:
- round trip x ↔ X is exact;
- the phase row is −2.1e−17;
- ‖F(x̄)‖_∞ = 52.238, equal to the old max|r| = 52.238;
- ‖F(x̄)‖_2 = 151.405, equal to the old value;
- ‖F‖_2² − ‖r_old‖_2² = 0.0, where the old amplitude row is 0 at ε = Re⟨φ,ω̄_1⟩ = 1.1004560.

This is **consistent** with the known |F| = 52 on this orbit (NIGHT_LOG, phase-border). The square map introduces no new defect, and the large residual is inherited from the orbit or grid, not caused by the reformulation.

## 4. Status
- Verified [P]: squareness, the real-structure reduction, shift invariance, analyticity in Ω, symmetry removal, and the invertibility iff dim ker G' = 1.
- Checked numerically (floating point): the residual identity on x̄ and Im k=0 = 0.
- Open:
  - DF(x̄) invertibility is not certified: no σ_min(DF) and no ‖A‖.
  - x̄ is not a near-zero of F (|F| = 52), so a Newton re-solve of the square system on an adequate grid must come before any Y0.
  - Row and column scaling of the phase row against the operator is unset.
  - The continuous Fredholm index is not proved.
