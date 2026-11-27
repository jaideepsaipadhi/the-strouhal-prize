n=$1; G=$2; ORB=$3; S='6,10,128,10,G8:2:24:3:48:4,Z8:96'; mkdir -p /tmp/R60_$n; rm -f /tmp/R60_$n/DONE
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/gal; rm -rf /tmp/pcmm/*
GAL_BC_G=$G GAL_PC_BLOCKTRI=1 GAL_PC_TRUST_MMAP=1 GAL_RE=50 GAL_R=60 GAL_BC_M0=DTN GAL_ETA_FLOOR=3e-2 GAL_PC_DTYPE=f32 GAL_PC_MMAP=/tmp/pcmm MALLOC_ARENA_MAX=2 python3 -u gal_newton.py --seed $ORB --size "$S" --out /tmp/R60_$n/orbit.npz --maxit 8 --tol 4e-6 --memcap 7.4 --gmres-restart 150 --dtn-anchor 0.383 --threads 1 > /tmp/R60_$n/newton.log 2>&1
echo done > /tmp/R60_$n/DONE
