. /tmp/env903.sh; unset PCLEAN; export RMAX=1e7 PD=5 NQ=6 ORB=/tmp/w908/orbit_p9.npz BASE=p9 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
export BF32=1 MODES=f5 FCUT=3000,10000 NOBASE=1 CERT=/tmp/w909/cl_h.npz KB=8 NT=24 NOCHECK=1 FIL=3e-5; W=/tmp/w909; A=$W/vA.npz,$W/vL.npz,$W/vG.npz,$W/vF.npz,$W/vD.npz,$W/vX0.npz
FIXK=700 CORR=$A OUTC=$W/vY.npz R0=1 RM=1e7 HMAX=60:.5,150:.7,450:1.1,1500:1.5,1e9:1e9 GEO=.05 GROW=1.06 python3 gsolve.py 0,0 44 .8 1 > $W/vY.log 2>&1
export CR=$A,$W/vY.npz EDG=1,10,20,30,48,100,150,200,300,400,500,600,700,800
NTH=2 STRONG=1 KTT=3 bash $W/r2.sh r14s
echo DONE > $W/cert17.done
