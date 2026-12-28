while [ ! -f /tmp/w915/p9.done ]; do sleep 2; done
. /tmp/w915/c9.sh
export MF=$W/mA.npz,$W/mF.npz
CF=$W/xA1.npz,$W/xF1.npz,$W/xD1.npz,$W/xE1.npz cA pass $W/xA2.npz > $W/xA2.log 2>&1
echo done > $W/p10.done
