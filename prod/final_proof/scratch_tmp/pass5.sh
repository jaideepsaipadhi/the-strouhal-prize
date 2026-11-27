cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/gal
GAL_BC_G=/tmp/gstar5.npz GAL_PC_BLOCKTRI=1 GAL_PC_TRUST_MMAP=1 GAL_RE=50 GAL_R=100 GAL_BC_M0=DTN GAL_WAKELIFT=/tmp/lift12p_z9_m128.npz GAL_ETA_FLOOR=3e-2 GAL_PC_DTYPE=f32 GAL_PC_MMAP=/tmp/pcmm MALLOC_ARENA_MAX=2 python3 -u gal_newton.py --seed /tmp/Ls4/orbit.npz --size '6,10,128,10,G8:2:24:3:48:4,Z8.0:96' --out /tmp/Ls5/orbit.npz --maxit 6 --tol 4e-6 --memcap 7.4 --gmres-restart 150 --dtn-anchor 0.383 --threads 1 > /tmp/Ls5/newton.log 2>&1
cd ../a412; python3 -u /tmp/ws5.py > /tmp/Ws4/run.log 2>&1
