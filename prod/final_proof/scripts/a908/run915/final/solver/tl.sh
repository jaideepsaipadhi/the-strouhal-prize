# responses of the harmonics 3-5 to explicit dipole and quadrupole tails of the harmonics 3, 4, 5 (matrix as in df2.sh: the orbit has no such tails)
echo 250 > /proc/self/oom_score_adj
. /tmp/w915/c9.sh
export WAKE=$W/ws28.npz DMPF=1e99 MF=$W/mA0.npz,$W/mF0.npz
DUMPX=$W/XU45.npz NOLAST=1 NREF=1 FSAVE=$W/keepF/F RSAVE= CF= cF iter $W/none.npz > $W/tl45.log 2>&1
echo tails $(date)
