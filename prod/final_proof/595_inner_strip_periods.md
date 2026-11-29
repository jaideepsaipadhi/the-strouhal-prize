# 595 — Inner strip-only periods (NPER=5) make Ψ converge: |dQ| 6.8e-4 after 5 sweeps, phase-mode defect 2.2%

In each sweep, after the disc run, the strip and conveyor history are run NPER times over the same disc trajectory before Q, A0 and the Kelvin series are updated.

Phase-mode test (MM=64, exterior starts empty, NPER=5):
- |dQ|/|Q| per sweep: 1.0, 0.15, 5.2e-2, 7.2e-3, 6.8e-4;
- |dA0| per sweep: 2.5e-2, 2.8e-2, 5.7e-3, 2.8e-3, 1.6e-3;
- strip circulation reaches −1.202 by sweep 2.

Defect 0.022 / 0.018 / 0.017 / 0.035 / 0.041 on r<10/20/30/40/48, Rayleigh μ = 1.0127. Without the inner periods it was 3.3% after 8 sweeps, still drifting (593).

Cost: ~210 s per sweep, so ~18 min per Ψ with 5 sweeps. Disc-only Arnoldi on Ψ (12 vectors, NIT=4, NPER=5) is running.
