# 695 — Implementation step 1: batched C strip stepper (port of strip.py), verified to machine precision

scripts/a412/cstrip/stripc.c: linear perturbation-vorticity stepper on the wake strip, a line-by-line port of
strip.py's non-conservative rhs:
- transport by the time-periodic base, with harmonics U_k, V_k reconstructed at each stage;
- 4th-order central differences in the interior, 2nd order next to the edges;
- 4th/2nd-order Laplacian;
- production −u·∇ω̄(t), with u from the padded-FFT Biot–Savart (same kernel as strip.py);
- inflow and lateral ω fixed, upwind outflow;
- a hold mask (for the disc-slaved nodes);
- RK4. It loops over NV vectors (the batch) and links against the system libfftw3 (no headers on this machine:
  declarations inlined, as integ9c does).
Verification (cstrip/test.py): stripbase.make(36…60, |y| ≤ 6, h = 0.25, K = 2), random localized initial ζ, 10 RK4
steps from t = 0.3: **relative difference C vs Python 3.5e-15.**
Not yet included: the conservative flux form (rhs_cons) and the external velocity u_ext from the disc. Those come
with the coupling.
Next: step 2, the per-step disc–strip coupling. integ9c is a single-vector SDC integrator; it will be turned into a
library step function (state in/out per time step) so the coupled loop can run in one C driver without Picard
sweeps or subprocess calls.
