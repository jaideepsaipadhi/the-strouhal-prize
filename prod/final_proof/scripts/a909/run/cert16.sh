. /tmp/env903.sh; unset PCLEAN; export RMAX=1e7 PD=5 NQ=6 ORB=/tmp/w908/orbit_p9.npz BASE=p9 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
export BF32=1 MODES=f5 FCUT=3000,10000 NOBASE=1 CERT=/tmp/w909/cl_h.npz KB=8 NT=28 NOCHECK=1 FIL=3e-5; W=/tmp/w909
# harmonics 0-5 coupled once more (coarser mesh): removes what is left of the coupling between the groups 0-2, 3-5, 6-8.  This correction is small and smooth
SPG=560,690,.17 KEND1=700 FIXK=700 GEO=.05 GROW=1.09 CORR=$W/vA.npz,$W/vL.npz,$W/vG.npz,$W/vF.npz,$W/vD.npz OUTC=$W/vX.npz R0=1 RM=1e7 HMAX=160:.9,700:1.8,1e9:1e9 python3 gsolve.py 5 40 1.4 1 > $W/vX.log 2>&1
export CR=$W/vA.npz,$W/vL.npz,$W/vG.npz,$W/vF.npz,$W/vD.npz,$W/vX.npz EDG=1,10,20,30,48,100,150,200,300,400,500,600,700,800
NTH=2 STRONG=1 KTT=7 bash $W/r2.sh r13s
echo DONE > $W/cert16.done
