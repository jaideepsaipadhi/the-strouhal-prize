# Re=65 orbit run — morning report (Sept 26)

Status: NOT completed. The cloud container was reclaimed twice overnight (04:13 run lost with no output;
06:16 relaunch lost after ~80 s of logged work, container up 0 min at 07:47). Background jobs do not keep
this sandbox alive, so multi-hour runs here are not reliable.

Only data point: first Newton iterate at Re=50 on N64/Np65/K8 from the FD K3 seed: |R|_inf = 1.36e3
(large; seed transfer from 64x48 FD grid + new exterior closure). No convergence information yet.

To run on the laptop (resumable per Re step; saves orbit65_N64_Np65_K8.npy after each step):
    cd <prod folder>
    python3 -u orbit65.py 64 65 8 50,53,56,59,62,65 | tee o65_prod.log
Needs spec_core.py, spec_pc.py, spec_newton.py (all modified Sept 26: set_wake / wake_closure / WAKE_DEFAULT),
omann.py, orbit_Re50_64x48_R100_K3.npy. Memory ~3-5 GB.
If Re=50 does not converge in the first 5 steps, try N=48 first (python3 -u orbit65.py 48 65 8 50) and prolong.
