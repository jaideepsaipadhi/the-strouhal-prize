. /tmp/w915/c9.sh
export DUMPX=/tmp/w915/dumpA.npz MF=$W/mA.npz,$W/mF.npz NREF=${NR_:-3} FSAVE=/tmp/w915/keep/A
CF=$W/xF1.npz,$W/xD1.npz,$W/xE1.npz cA iter $W/xAd.npz > $W/xAd.log 2>&1
echo done > $W/p16.done
