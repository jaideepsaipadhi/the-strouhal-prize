# PPL 010 near-zone — how to run this on the rented box

## 0. Setup (once)
```
cd /workspace
tar xzf ppl010_prod.tar.gz            # creates prod/
pip install numpy scipy python-flint
export OMP_NUM_THREADS=1              # IMPORTANT: we parallelise over harmonics, not inside BLAS
nproc                                 # expect 128
```

## 1. Smoke test (2 min) — confirms the build is intact on this machine
```
cd /workspace/prod
python3 test_grid.py && python3 test_ang.py && python3 test_adv.py && python3 test_jac.py
```
Expect: Laplacian errors ~1e-11, angular ~1e-13, advection ~1e-13,
and the Jacobian-vs-finite-difference table starting at ~4e-14. If any of these are large, STOP — the numerics
are wrong on this machine and nothing downstream is meaningful.

## 2. Stage A — steady solution at production resolution (~20-60 min, 1 core)
```
cd /workspace/prod
nohup python3 run_steady.py 50 11 24 59 60 > steadyP.log 2>&1 &
tail -f steadyP.log
```
Produces `steadyP_50_11_24_59.npz`. |om|max should grow smoothly with Re (0.59, 1.16, 1.65, 2.48, 3.19 at
Re = 2, 10, 20, 40, 60 on the coarse grid).

### EXPECTED: |F| plateaus around 1e-11, NOT 1e-12. Do not chase it.
The scaled equations carry e^{2 xi} = R_n^2 = 2500, so with |om| ~ 3 the individual residual terms are O(1e4) and
double precision floors |F|_inf at ~1e4 * 1e-16 ~ 1e-12; in practice ~1.5e-11. Confirmed not to be the linear solve:
adding three steps of iterative refinement to the equilibrated LU changed nothing. The Newton line search will start
taking alpha = 0.0625 steps once it hits this floor -- that is the floor, not a bug, and it is the point to stop.
This is FINE for the certificate: the certified Y is evaluated in arb (interval arithmetic), not in double, and
Theorem N's window runs from r_- ~ 2Y to r_+ ~ 4.7e-7, so Y ~ 1e-11 sits well inside it.
If a lower floor is ever wanted, the lever is the scaling (drop the e^{2 xi} row factor and accept a denser angular
operator), not more Newton iterations.

## 3. Sanity check on the steady solution before going further
```
python3 -c "
import numpy as np,sys; sys.path.insert(0,'.')
from grid import Grid; from glue import d_trace
d=np.load('steadyP_50_11_24_59.npz'); g=Grid(Rn=50.,E=11,J=24,Nphi=4*59+2,a=0.35)
print('drag functional D =', d_trace(g,59,d['psi']))
print('compare with a1 = 43 (far zone) and D_paper = C_D R = 42 (intermediate, I6)')"
```
This is the I12 drag-loop check. The steady drag will NOT equal the periodic-orbit drag, but it should be the
same order (tens), not off by a factor of R_n.

## What comes after (needs the orbit, not yet scripted)
 - Stage B: leading eigenvalue pair of the steady Jacobian -> Hopf frequency Omega and eigenvector
 - Stage C: seed the K-harmonic orbit from that eigenvector, Newton with GMRES + rank-1 deflated Neumann
 - Stage D: interval-arithmetic residual / Jacobian / D0, then Y, Z1, Z2

## Notes on this machine
 - The GPU is not used: the cost is sparse LU, which is CPU-only here.
 - 128 cores pay off at Stage C, where the 17 harmonic blocks factor independently (one process each).
 - Keep OMP_NUM_THREADS=1 and parallelise with separate processes; nested BLAS threading slows splu here.
