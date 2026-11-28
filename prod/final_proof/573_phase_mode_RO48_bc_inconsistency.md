# 573 — Phase-mode test at RO=48 (the R48M176 orbit). The defect appears at once and is independent of H and MM. The perturbation BC is not the linearization of the orbit's BC.

v = ∂_t x̄(0) is built from R48M176 (phasemode.py). Its projection residual is 1e-14. The test runs on c48P (NST=164, full period) and c48Ph (half period, compared with ∂_t x̄(T/2)).

| run | defect r<10 / 20 / 30 / 40 / 48 | Rayleigh μ (r<20) |
|---|---|---|
| full period, old (integ6c) | 0.107 / 0.052 / 0.038 / 0.042 / 0.098 | 0.980 |
| full period, circ | 0.396 / 0.198 / 0.136 / 0.157 / 0.210 | 0.989 |
| full period, dtn | blows up (v has ω≠0 at RO from t=0) | |
| full period, old + strip coupling (couple_per.py, Picard 2 sweeps, converged 4e-3) | 0.157 / 0.078 / 0.055 / 0.053 / 0.104 | 0.980 |
| T/2, old, H=0.1 | 0.057 / 0.031 / 0.025 / 0.035 / 0.096 | 0.996 |
| T/2, old, **H=0.05, NTG 768** | identical to 3 digits | |
| t=0.5, old, MM=160 | 0.037 / 0.023 / 0.022 / 0.038 / 0.117 | |
| t=0.5, old, **MM=176 (= orbit M)** | identical | |
| t=2.0, old | 0.047 / 0.028 / 0.029 / 0.049 / 0.149 | |

- **Not time-stepping and not m truncation.** The orbit itself is accurate: its strong residual is 5e-5 against |ω_t| ~ 1.7 (y048M_exp.log). Yet the defect is **3.7% near the body already at t = 0.5**. No convective signal from the cut can reach r<10 that fast, so the coupling is elliptic and instantaneous (the ψ-Mass inversion).
- 571's RO=60 ordering (circ ≪ old near the body) is reversed here. The closure ranking is case-dependent, and neither closure is consistent.
- Coupling the strip (565-style, with the strip initialised to the phase mode's exterior part ∂_t ω_W) does not help. In it, the disc Γ(RO)=0.725 is balanced by strip −0.671 plus overlap 0.083. So the free-circulation disc plus the strip conserve total circulation, but the near-body defect stays.

## Diagnosis: the orbit's outer BC is a frequency-dependent Oseen DtN, and the perturbation solver uses a different one
The orbit is a solution of gal's system. At R it imposes `gal_bc.boundary_rows`: per time harmonic k and mode m, closure rows A, B from the **Oseen exterior DtN at frequency kΩ** (cl.rows(kk, Om, Tk, D)). These include the drag term, plus the frozen W exterior-defect correction gA, gB.

The exact linearization of the orbit's equations is therefore the disc with an Oseen-exterior DtN that is **nonlocal in time** (a convolution kernel per m). The gA, gB terms are constant data and drop out. None of the perturbation closures (wall, natural, Kelvin, Laplace DtN) is this operator. So v is not an exact eigenvector of any of them, and the mismatch at R propagates elliptically to the body at once.

## Consequence and spec
The consistent period map is **disc + linear Oseen exterior**: ζ_t + ∂_x ζ = νΔζ outside R, with U=(1,0), no base vorticity, and velocity from the BS of the total vorticity. This is exactly the linearization of what gal imposes, so the phase mode becomes exact up to orbit residual and discretization.

Two ways to implement it:
- (a) time-domain Oseen DtN per m by convolution, with kernels from the inverse Laplace transform of gal's dtnk tables (gal already builds dtnk_326 per k, so the frequency data exist);
- (b) an explicit exterior Oseen vorticity grid coupled through the overlap.

(a) reuses gal's own closure code, so the linearization is consistent by construction.

Acceptance test: the phase-mode defect ≲ 1e-3 on r<20 over one period.
