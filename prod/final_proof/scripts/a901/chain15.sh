post(){ mkdir -p /tmp/cplP_$1; cp /tmp/cplB_$1/orb.npz /tmp/cplP_$1/; cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; ( . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 KW=3 T=1 ND=$2 NE=$3; ln -sf /tmp/cplB_$1/w.npz /tmp/cplP_$1/w.npz; bash cplrun_post.sh /tmp/cplP_$1/orb.npz /tmp/cplP_$1 /tmp/cplR4/w.npz > /tmp/cplP_$1/log 2>&1 ); }
while [ ! -f /tmp/chain14.done ]; do sleep 5; done
post b20 20 40; post b22 22 44; post b16 16 32; echo done > /tmp/chain15.done
