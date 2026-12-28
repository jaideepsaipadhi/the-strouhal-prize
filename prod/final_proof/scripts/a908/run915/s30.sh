while [ ! -f /tmp/w915/p10.done ]; do sleep 2; done
export CERT=/tmp/w915/xA2.npz,/tmp/w915/xF1.npz,/tmp/w915/xD1.npz,/tmp/w915/xE1.npz T=2; . /tmp/w915/envr.sh
RMAX=3.2e6 NB=1 NP=2 GEOC=/tmp/w915/geoC.npz python3 rigc.py 0,1,2,3,4,5,6,7,8,9,10,11 0 /tmp/w915/R1 > /tmp/w915/R1a.txt 2>&1
echo done > /tmp/w915/s30.done
