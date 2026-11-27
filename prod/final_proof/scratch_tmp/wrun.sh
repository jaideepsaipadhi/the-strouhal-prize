cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a412
python3 -c "
import json,os,sys; w=json.load(open(sys.argv[1])); w.update({k:v for k,v in (a.split('=',1) for a in sys.argv[2:])})
os.execvpe(sys.executable,[sys.executable,'-u','w_s3.py'],w)" "$@"
