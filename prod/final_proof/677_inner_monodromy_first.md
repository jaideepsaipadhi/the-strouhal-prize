# 677 — Dense inner monodromy Ψ_in (r ≤ 12, |m| ≤ 48, nj = 41, N = 3,977): first spectrum

mono_setup.py: mass M = (B₁ − B₀)/(iΩ) (k-dependence confined to the 147 trace rows, verified); A_q = gal_jac.block
(k-independent off the trace rows, verified, ‖A_q‖ falls 4e5 → 1e3 from q = 1 to 2). Trace rows: gal_bc's
free-Oseen DtN frozen at the k = 1 frequency, imposed as algebraic constraints (implicit at each step).
mono_step.py: Crank–Nicolson on the interior, 128 steps per period, all 3,977 columns. ~65 s/step, ~2.3 h, chunked.

Floquet multipliers (top by modulus; full dense eig):
| μ | |μ| | |1 − μ| | identification |
|---|---|---|---|
| 1.0379 + 0.0019i | 1.038 | 0.038 | phase mode (exact value 1) |
| 0.9048 − 0.0026i | 0.905 | 0.095 | ? (real; cf. the 0.93 complement tail, 666) |
| 0.8280 − 0.1755i | 0.846 | 0.246 | slow pair (period map: 0.86–0.88 ± 0.16–0.20i) |
| 0.8432 + 0.0389i | 0.844 | 0.16 | |
| ring of ~10 values with |μ| ≈ 0.82–0.85, all phases | | 0.3–1.0 | suspicious (below) |

## Reading
- **Validation.** The phase mode comes out at 1.038, so the model has a 3.8% consistency defect. The slow mode at
  0.828 − 0.176i matches the full-domain period map to within a few %. The inner-disc linearization with the
  r = 12 closure reproduces the shedding's Floquet structure, which supports the reduction (674/676).
- **The 0.905 real multiplier** is the weakly damped near-body direction suspected in 666 (|μ| ≈ 0.93 there). It
  must go into the deflated set. It is now explicitly identified.
- **The ring at |μ| ≈ 0.83 with all phases** is unphysical: transport leaves r ≤ 12 in < 1 period. It is the
  signature of the frozen k = 1 DtN applied to all harmonics: wrong impedance for k ≠ 1 partially REFLECTS outgoing
  vorticity at r = 12. That is a closure artefact, and the Lemma G gluing must replace it.
- The phase-mode defect (3.8%) has the same source plus the 1.4e-3 refit and the O(h²) CN error.

## Status of b on the inner block
min |1 − μ| = 0.038 is the phase mode. After bordering, the next is 0.095 (the 0.905 mode), then 0.16–0.25.
Not yet a certificate:
(i) the closure must be the frequency-correct one: a time-domain convolution, or the Lemma-G coupling to the
    outer blocks;
(ii) norms must be physical (Gram), currently coefficient ℓ²;
(iii) CN time error a-posteriori;
(iv) bordering for the phase mode.
Each is bounded work on a 4e3-dim linear object. None needs the 40 GB harmonic-balance assembly.
