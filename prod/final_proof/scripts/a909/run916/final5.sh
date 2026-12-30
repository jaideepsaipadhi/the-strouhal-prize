sed 's#^if \[ $p = run.*#python3 cell3.py final 3 1 $D "173:0.7,1.05:0.3" > $D/final.log 2>\&1#' /tmp/w915/cells.sh > /tmp/w916/final.sh
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; KBE=2e-2 BETA=beta916.npz LOAD=/tmp/w916/S5.npz bash /tmp/w916/final.sh 5 a run /tmp/w916/A5
