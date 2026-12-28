. /tmp/w915/c9.sh
export MF=$W/mA.npz,$W/mF.npz
CF=$W/xF1.npz,$W/xD1.npz,$W/xE1.npz cA pass $W/xA1.npz > $W/xA1.log 2>&1
echo done > $W/p11.done
export CERT=$W/xA1.npz,$W/xF1.npz,$W/xD1.npz,$W/xE1.npz T=2; . /tmp/w915/envr.sh; rm -f /tmp/w915/R2*
RMAX=3.2e6 NB=1 NP=2 GEOC=/tmp/w915/geoC.npz python3 rigc.py 0,1,2,3,4,5,6,7,8,9,10,11 0 /tmp/w915/R2 > /tmp/w915/R2a.txt 2>&1
echo done > /tmp/w915/p11b.done
