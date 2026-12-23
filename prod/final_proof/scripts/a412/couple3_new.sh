#!/bin/bash
# 477: three-stage couple (prep in one process, W alone, post in a fresh process).  usage: couple3.sh ORB SIZE OUT WPREV
A=$(dirname $(readlink -f $0)); set -e
STAGE=prep python3 $A/couple.py "$@"
python3 -c "import json,os,subprocess,sys; e=json.load(open('$3/wenv.json')); f=open('$3/w.log','w'); sys.exit(subprocess.run([sys.executable,'-u','$A/w_s3.py'],env=e,stdout=f,stderr=subprocess.STDOUT).returncode)"
STAGE=post python3 $A/couple.py "$@"
