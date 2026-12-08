for i in 1 2 3 4 5 6; do sed "s#/tmp/w_v1.npy#/tmp/w_v$i.npy#; s#/tmp/rv1.npy#/tmp/rv$i.npy#" rv1.py > rvi.py; python rvi.py 2>&1 | grep "v1.r" | sed "s/^/v$i: /" >> /tmp/rvall.log; done
for i in 2 6; do sed "s#/tmp/w_v1.npy#/tmp/w_v$i.npy#; s#/tmp/v1raw.npy#/tmp/v${i}raw.npy#; s#/tmp/z2save.npy#/tmp/z2save_v$i.npy#" z2v1.py > z2vi_$i.py; python -u z2vi_$i.py > /tmp/z2v$i.log 2>&1; done
