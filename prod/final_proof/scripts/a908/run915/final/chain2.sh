# certificates of the final solutions tA,tF,tD,tE,tZ : harmonics 1-11 (12 nodes), then harmonic 0 (14 nodes), then the norms (first pass)
while pgrep -f "rigc.py 1,2,3" > /dev/null; do sleep 3; done
KL=1,2,3,4,5,6,7,8,9,10,11 NP_=2 TT=2 bash /tmp/w917/n/rall5.sh 0-30 /tmp/w917/n/L2; echo "L2 done $(date)"
cp /tmp/w917/n/tan28_absorbed_104.npz /tmp/w917/n/tan28m_absorbed_104.npz
MM_=14 GEO_=/tmp/w915/geoR14d.npz TC=/tmp/w917/n/tan28m KL=0 NP_=0 TT=2 bash /tmp/w917/n/rall5.sh 0-34 /tmp/w917/n/L0; echo "L0 done $(date)"
