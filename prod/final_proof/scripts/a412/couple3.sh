#!/bin/bash
# 477: three-stage couple (prep in one process, W alone, post in a fresh process).  usage: couple3.sh ORB SIZE OUT WPREV
A=$(dirname $(readlink -f $0)); set -e
STAGE=prep python3 $A/couple.py "$@"
python3 -c "import json,os,subprocess,sys; e=json.load(open('$3/wenv.json')); r=subprocess.run([sys.executable,'$A/w_s3.py'],env=e,capture_output=True,text=True); print('\n'.join(l for l in r.stdout.splitlines() if l.startswith(('outer','PROBE','deficit','LU')))[-3000:]); print(r.stderr[-2000:] if r.returncode else ''); sys.exit(r.returncode)"
STAGE=post python3 $A/couple.py "$@"
