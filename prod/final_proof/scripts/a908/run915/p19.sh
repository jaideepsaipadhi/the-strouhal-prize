. /tmp/w915/c9.sh
while [ ! -f /tmp/w915/p18.done ] || pgrep -f "cert9.py iter 2 52" > /dev/null; do sleep 5; done
export RCF2=6e9,6e10 DMPF=1e99 MF=$W/mA.npz,$W/mF.npz NREF=2 FSAVE= RSAVE=
CF=$W/xA6.npz,$W/xF1.npz,$W/xD1.npz,$W/xE1.npz cF iter $W/xF2.npz > $W/xF2.log 2>&1
CF=$W/xA6.npz,$W/xF2.npz,$W/xD1.npz,$W/xE1.npz cD iter $W/xD2.npz > $W/xD2.log 2>&1
CF=$W/xA6.npz,$W/xF2.npz,$W/xD2.npz,$W/xE1.npz cE iter $W/xE2.npz > $W/xE2.log 2>&1
echo done > $W/p19.done
