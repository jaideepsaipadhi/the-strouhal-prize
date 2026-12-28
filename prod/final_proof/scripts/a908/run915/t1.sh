export CERT=/tmp/w915/xA1.npz,/tmp/w915/xF1.npz,/tmp/w915/xD0.npz T=1; . /tmp/w915/envr.sh
RMAX=3.2e6 NB=1 NP=1 GEOC=/tmp/w915/geoC.npz python3 rigc.py 0 0 /tmp/w915/r0t > /tmp/w915/r0t.txt 2>&1
