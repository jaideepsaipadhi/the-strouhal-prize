KB_=8; export KB_; T=1 . /tmp/w915/envr.sh; T=1 . /tmp/w915/envA.sh; export RESL=1 ETA=.3 FUN=$MODEG GEOC=/tmp/w915/geoC.npz RA=100 RB=109
export LOAD=/tmp/w916/s0.npz RIG=1
v() { mkdir -p /tmp/w916/t2; rm -f /tmp/w916/t2/*; python3 cell3.py cells 3 1 /tmp/w916/t2 0/1 | grep "|R|" | cut -c1-330; SAVE=/tmp/w916/c3_1.npz python3 cell3.py run 3 1 /tmp/w916/t2 >/dev/null; python3 /tmp/w916/dd.py | grep "rig-\|differ\|float3-c"; }
echo "new KF"; KGP=2e-4,2e-4 PRM=.02 v
