# 697 — Interface factorization of Ψ: the per-column cost drops ~11×; what is left is one column-independent loop operator on the boundary-table space

## Structure
The exterior acts on the disc only through the boundary tables τ = (Q_m(t), A₀(t)), n = 0…NST (row A data, m=0 edge):
dim ≈ 165 × 64 complex + 165. Write
- Ψ₀: the disc period map with τ ≡ 0 (exterior frozen): one disc run, no flush;
- G_T: τ ↦ y(T) and G_tr: τ ↦ the disc drive trajectory (zD, multipoles), both from zero data: one disc run each;
- F̃: a disc drive trajectory ↦ the tables of the strip's periodic response to it: a strip-only flush with a fixed drive
  (~5 strip periods, ~9 s, no disc).
Then, exactly (linear, superposition over the disc trajectory):
  **Ψ = Ψ₀ + G_T (I − L)⁻¹ F̃ Γ₀,  L = F̃ G_tr (table space → table space),**
where Γ₀ x is the drive of the τ = 0 run from x (recorded during the Ψ₀ run).
Per column: 1 disc run + 1 strip flush ≈ 35 s, against 12 coupled periods ≈ 400 s (696). **~11×.**
(I − L)⁻¹ is the same for every column. couple_abc's sweeps converge at ~0.15 per sweep (696's reference log),
which is L's effective spectral radius.

## Measured: G_T is numerically low-rank (rankG.py)
Gaussian sketch, 64 iid tables (white in time, all m), zero initial data, y(T) in coefficient norm:
σ_k/σ₀ at k = 1…64: 1, 0.94, 0.89, … 0.30 (k=30), 0.11 (k=46), 0.045 (k=55), 0.018 (k=64): steady decay, no plateau.
White-in-time samples overweight the time-rough part that the disc smooths, so the physical feedback tables have
lower effective rank than this. Extrapolated rank at 1e-6: a few hundred.

## Cost with this factorization
- Columns: 2.2e4 × 35 s ≈ 210 CPU-h; with R3 (×3.7) ≈ 57 CPU-h; disc batching (×2) ≈ 30 CPU-h.
- Loop resolvent: (I − L)⁻¹ needs L on the range of F̃, effectively the top few hundred directions of G_tr:
  ~300 × 35 s ≈ 3 CPU-h.
**≈ 1–1.5 days on this machine** (was ~2 weeks in 696).

## The one new mathematical item: a deterministic tail bound for G (rank truncation)
A rigorous b cannot rest on a randomized rank estimate. Needed: ‖G − G_r‖ ≤ τ_r explicitly. Mechanism to prove:
boundary data in mode m enters the disc as the potential ψ ∝ (r/R)^m (decays within R/m of the wall), plus the
vorticity created on the outflow arc, which leaves through the strip-owned annulus. Data at time t ≪ T is damped by the
disc's own decay before T. So high m and early t both cost exponentially, and τ_r comes from (r/R)^m on the
NK norm's weight plus the disc's damping over [t, T]. Because the NK margin is ~14×, the bound can be crude: it is only
multiplied by ‖(I − L)⁻¹‖ ≲ 1.2.
Next: that lemma (G-tail), then the batched column driver (disc run + recorded drive + C strip flush).
