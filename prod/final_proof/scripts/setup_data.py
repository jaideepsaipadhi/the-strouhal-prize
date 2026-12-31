"""Puts the data and the run scripts of the proof for Re = 50 into the places below /tmp where the programs look for them (these paths are written in the programs).
   usage:  python3 setup_data.py            unpack everything that the final computations use (1.9 GB)
           python3 setup_data.py --all      also the older solutions and strips of run 915
           python3 setup_data.py --check    compare only, write nothing
   LAYOUT.txt lists every file: SHA-256 and size after unpacking, place below /tmp, place in the repository.  Files that are already there with the right contents are left alone.
   A file that is there with other contents is not overwritten; it is reported and the program ends with an error.
   The programs name the repository as /home/claude/the-strouhal-prize.  If nothing is there, a link to this copy is made."""
import sys,os,hashlib,tarfile,lzma,collections
HOME='/home/claude/the-strouhal-prize';here=os.path.dirname(os.path.abspath(__file__));base=os.path.dirname(here);top=os.path.dirname(os.path.dirname(base));CHECK='--check' in sys.argv;OLD=() if '--all' in sys.argv else ('data/re50/run915/x','data/re50/run915/cells_')
def digest(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<22),b''): h.update(b)
    return h.hexdigest()
if not os.path.exists(HOME):
    if CHECK: print('missing:',HOME)
    else: os.makedirs(os.path.dirname(HOME),exist_ok=True);os.symlink(top,HOME);print('link',HOME,'->',top)
elif not os.path.samefile(HOME,top): sys.exit('%s is another copy of the repository. The programs would use that copy. Please run this program there, or move that copy away.'%HOME)
for d in ('w908','w909','w912/c','w913/c','w914','w915','w916/A1','w916/A2','w916/A3','w916/A4','w916/A5','w917/n','w917/cache','w917/far5','w917/small','w919','w920','w921','w922','w923'):
    if not CHECK: os.makedirs('/tmp/'+d,exist_ok=True)
jobs=collections.OrderedDict();n=collections.Counter();bad=[]
for l in open(here+'/LAYOUT.txt'):
    if l[0]=='#': continue
    h,s,t,src=l.split()
    if src.startswith(OLD) and OLD: n['older data, left out']+=1;continue
    if os.path.exists(t):
        if os.path.getsize(t)==int(s) and digest(t)==h: n['already there']+=1
        else: bad.append(t)
        continue
    if CHECK: n['missing']+=1;continue
    a,_,m=src.partition('!');jobs.setdefault(a,{}).setdefault(m,[]).append((h,int(s),t))
def put(b,L):
    for h,s,t in L:
        if len(b)!=s or hashlib.sha256(b).hexdigest()!=h: sys.exit('wrong contents in the repository for '+t)
        os.makedirs(os.path.dirname(t),exist_ok=True)
        with open(t+'.part','wb') as f: f.write(b)
        os.replace(t+'.part',t);n['written']+=1
for a,M in jobs.items():
    p=os.path.join(base,a);a[:5]=='data/' and print('   ',a,flush=True)
    if '' in M: b=open(p,'rb').read();put(lzma.decompress(b) if a.endswith('.xz') else b,M[''])
    else:
        with tarfile.open(p) as t:
            for q in t:
                k=q.name[2:] if q.name.startswith('./') else q.name
                if q.isfile() and k in M: put(t.extractfile(q).read(),M.pop(k))
        if M: sys.exit('not in %s: %s'%(a,', '.join(M)))
print(' , '.join('%s: %d files'%q for q in n.items()))
if bad: print('OTHER CONTENTS (not touched):',*bad,sep='\n   ');sys.exit(1)
