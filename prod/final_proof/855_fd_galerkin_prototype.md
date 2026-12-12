# 855 — Prototype of the θ-FD per-k preconditioner (854) at k = 5: memory measured, and the operator is wider than assumed

scripts/gal/fdpc.py, fddbg.py.

## What was built
- The k = 5 block of J₀ in θ-collocation: exact radial element basis (22 elements, p = 10), periodic centred finite differences for ∂_θ, base products pointwise.
- Size: N = 62,481 complex, nnz 6.0e6.
- SuperLU (COLAMD, and NATURAL on the θ-major band): **OOM** both times under the 6.3 GB cgroup.
- PARDISO (nested dissection; real 2×2 embedding, 125k real): factor 31 s, **peak RSS 4.25 GB for one k**.

## Correctness check, which exposed the real structure
The surrogate didn't match the exact block (relative difference 1.0). fddbg.py reproduces gal's k-block exactly (7e-17) only with gal's own test fields:
  (Aφ)_r = i m ζ[φ]/r + ∂_r π,  (Aφ)_θ = −ζ[φ]′ + i m π/r,
with ζ[φ] = −(φ″ + φ′/r − m²φ/r²) and the pressure harmonics π = p_a (r/R)^|m| + p_b r^−|m|. So the tests are the **Stokes images** of the basis, not the basis velocities. The Galerkin system pairs the vorticity of the residual with ζ of the test, so it is sixth order overall. In θ:
- the test side adds another D₁·D₂ (bandwidth 4 → about 7 in θ);
- the pressure-harmonic rows (columns 0–3 and 61–66: wall, zone edge, outer trace) are nonlocal in θ, since (r/R)^|m| is not a local operator.

## Consequences
1. Even the *incomplete* surrogate (test side without D₂, no pressure parts) costs 4.25 GB per k under nested dissection. The full one has about twice the θ-bandwidth, so it costs more. **A θ-FD Galerkin surrogate does not fit this box even for a single k at a time with headroom.** On all k it is about 50+ GB.
2. 854's 0.1 GB estimate assumed a *strong-form* low-order surrogate (scalar FD on a 177-point radial grid). That still holds in principle, but it needs a rows ↔ grid map through the Stokes-paired tests (a sixth-order pairing with nonlocal pressure harmonics). That map is not spectrally safe without proof, so it is a research item, not an engineering step.
3. Summary of the per-k options for keeping the wake mean flow's m-coupling:

| option | per k | all k | status |
|---|---|---|---|
| spectral m-band B = 40 | 7.2 GB | 79 GB | straightforward, big machine |
| θ-FD Galerkin (this note, full) | ≳ 6–8 GB under ND | ≳ 70 GB | big machine, no advantage over spectral |
| strong-form low-order + Stokes-pairing map | ~0.1–0.2 GB (est.) | ~2 GB | needs an equivalence argument and a new map |

## Where this leaves Z₁
- **On this box:** only the strong-form route remains. Its correctness (spectral equivalence of the sixth-order paired system to a low-order strong form, including the pressure harmonics) is unproved.
- **On a ≥ 128 GB machine:** the spectral m-band B = 40 PC is a parameter change of the existing gal_pc code (bm = 40 at f32), and 852 says it removes the dominant defect.

That is the shortest path to a measured Z₁.
