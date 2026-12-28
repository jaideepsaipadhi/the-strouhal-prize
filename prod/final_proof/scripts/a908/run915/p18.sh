. /tmp/w915/c9.sh
export RCF2=6e9,6e10 DMPF=1e99 MF=$W/mA.npz,$W/mF.npz NREF=${NR_:-3} FSAVE=/tmp/w915/keep/A
CF=$W/xA5.npz,$W/xF1.npz,$W/xD1.npz,$W/xE1.npz cA iter $W/xA6.npz > $W/xA6.log 2>&1
echo done > $W/p18.done
