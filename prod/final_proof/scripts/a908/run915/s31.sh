# test after the pass: filter, bounds of the solutions 0,1,3 for the harmonics 0-2
while ! grep -q ALLDONE /tmp/w915/xA1.log; do sleep 2; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908; python3 filterx.py /tmp/w915/xA1.npz /tmp/w915/xA1f.npz 800 1500 8 > /tmp/w915/filt.txt 2>&1
export CERT=/tmp/w915/xA1f.npz,/tmp/w915/xF1.npz,/tmp/w915/xD1.npz,/tmp/w915/xE1.npz T=1; . /tmp/w915/envr.sh; rm -f /tmp/w915/R3*
RMAX=3.2e6 NB=1 NP=1 GEOC=/tmp/w915/geoC.npz python3 rigc.py 0,1,2 0,1,3 /tmp/w915/R3 > /tmp/w915/R3a.txt 2>&1
echo done > /tmp/w915/s31.done
