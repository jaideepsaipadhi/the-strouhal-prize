# usage: pass60.sh n orb_in warm_in
n=$1; ORB=$2; WARM=$3; S='6,10,128,10,G8:2:24:3:48:4,Z8:96'
mkdir -p /tmp/W60_$n /tmp/R60_$n
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a412
HMODE=c RHS=45,52,60 HD=1 python3 /tmp/w60.py /tmp/W60_$n $ORB $WARM $WARM prep,w,post > /tmp/W60_$n/run.log 2>&1
cp /tmp/W60_$n/w.npz /tmp/W60_w$n.npz
cd ../gal; rm -rf /tmp/pcmm/*
GAL_BC_G=/tmp/W60_$n/g.npz GAL_PC_BLOCKTRI=1 GAL_PC_TRUST_MMAP=1 GAL_RE=50 GAL_R=60 GAL_BC_M0=DTN GAL_ETA_FLOOR=3e-2 GAL_PC_DTYPE=f32 GAL_PC_MMAP=/tmp/pcmm MALLOC_ARENA_MAX=2 python3 -u gal_newton.py --seed $ORB --size "$S" --out /tmp/R60_$n/orbit.npz --maxit 8 --tol 4e-6 --memcap 7.4 --gmres-restart 150 --dtn-anchor 0.383 --threads 1 > /tmp/R60_$n/newton.log 2>&1
echo done > /tmp/R60_$n/DONE
