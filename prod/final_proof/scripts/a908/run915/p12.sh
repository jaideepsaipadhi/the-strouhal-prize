. /tmp/w915/c9.sh
export MF=$W/mA.npz,$W/mF.npz
CF=$W/xF1.npz,$W/xD1.npz,$W/xE1.npz cA pass $W/xA1.npz > $W/xA1.log 2>&1
python3 filterx.py $W/xA1.npz $W/xA1f.npz 800 1500 8 > $W/filt.txt 2>&1
export CERT=$W/xA1f.npz,$W/xF1.npz,$W/xD1.npz,$W/xE1.npz T=2; . /tmp/w915/envr.sh; rm -f /tmp/w915/R3* /tmp/w915/tanS_[0-9]*_10.npz
RMAX=3.2e6 NB=1 NP=1 GEOC=/tmp/w915/geoC.npz python3 rigc.py 0,1,2 0 /tmp/w915/R3 > /tmp/w915/R3a.txt 2>&1
echo done > $X/p12.done
. /tmp/w915/c9.sh
export MF=$W/mA.npz,$W/mF.npz
CF=$W/xA1f.npz,$W/xD1.npz,$W/xE1.npz cF pass $W/xF2.npz > $W/xF2.log 2>&1
echo done > $W/p12b.done
