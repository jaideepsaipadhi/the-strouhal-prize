. /tmp/w915/c9.sh
SRC=/tmp/w908/gmodes_f5.npz cA mode $W/mA.npz > $W/mA.log 2>&1
SRC=/tmp/w908/gmodes_f5.npz cF mode $W/mF.npz > $W/mF.log 2>&1
SRC=$O7 cF init $W/xF0.npz > $W/xF0.log 2>&1
SRC=$O7 cD init $W/xD0.npz > $W/xD0.log 2>&1
export MF=$W/mA.npz,$W/mF.npz
CF=$W/xF0.npz,$W/xD0.npz cA pass $W/xA1.npz > $W/xA1.log 2>&1
CF=$W/xA1.npz,$W/xF0.npz,$W/xD0.npz cF pass $W/xF1.npz > $W/xF1.log 2>&1; rm -f $W/xF0.npz
CF=$W/xA1.npz,$W/xF1.npz,$W/xD0.npz cD pass $W/xD1.npz > $W/xD1.log 2>&1; rm -f $W/xD0.npz
CF=$W/xA1.npz,$W/xF1.npz,$W/xD1.npz cE pass $W/xE1.npz > $W/xE1.log 2>&1
echo done > $W/p9.done
