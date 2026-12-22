import os,sys,time,glob,io,traceback,contextlib; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,redT,h1gram
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];import json as _js;_m=_js.loads(str(np.load('/tmp/R48M176d/orbit.npz',allow_pickle=True)['meta']));assert abs(gc.NU-2/_m['Re'])<1e-12,('Re mismatch',gc.NU,_m['Re'])
c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=print);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];y0=R.red(gc.pack_x(c0,Om_,S))
import pickle,dluw
PK=os.environ.get('PCDUMP','/tmp/gam/pcdump.pkl')
if os.path.exists(PK):
    st=pickle.load(open(PK,'rb'));R.__dict__.update(st)
    import scipy.sparse as _sp;_n=R.n;_nm=2*R.M+1;rows,cols,vals=[],[],[];off=0
    for j,Wj in enumerate(R.W):
        mi,ci=np.nonzero(np.abs(Wj)>0);rows.append(mi*_n+j);cols.append(off+ci);vals.append(Wj[mi,ci]);off+=Wj.shape[1]
    R.Wm=_sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(_nm*_n,off))
    print('PC loaded from dump',flush=True)
    import gc as _gcm;_seen=set();_cnt=[0];os.makedirs('/tmp/gam/mm',exist_ok=True)
    def _walk(o,d=0):                       # 889: re-park large arrays as memmaps (pickle loads them into RAM)
        if id(o) in _seen or d>6: return
        _seen.add(id(o))
        if isinstance(o,(list,tuple)):
            for x_ in o: _walk(x_,d+1)
            return
        if isinstance(o,dict): it=o.items()
        elif hasattr(o,'__dict__'): it=o.__dict__.items()
        else: return
        for a,b in list(it):
            if isinstance(b,np.ndarray) and not isinstance(b,np.memmap) and b.nbytes>3e7:
                fn='/tmp/gam/mm/a%d.npy'%_cnt[0];_cnt[0]+=1
                if not os.path.exists(fn): np.save(fn,b)
                nb=np.load(fn,mmap_mode='r')
                if isinstance(o,dict): o[a]=nb
                else: setattr(o,a,nb)
            else: _walk(b,d+1)
    _walk(st);del st;_gcm.collect()
    try:
        import ctypes;ctypes.CDLL('libc.so.6').malloc_trim(0)
    except Exception: pass
else:
    R.build_pc(y0)
    for i,sv in enumerate(R.split):
        if sv is None: continue
        l1=sv[0]
        if hasattr(l1,'f') and hasattr(l1.f[0],'filename'):
            sv=list(sv);sv[0]=dluw.DLUw(l1.A,l1.f[0].filename,l1.f[1],l1.L.dtype);R.split[i]=tuple(sv)
    keep={k_:R.__dict__[k_] for k_ in ('split','lu','ii','oo') if k_ in R.__dict__}
    try: pickle.dump(keep,open(PK,'wb'),protocol=5);print('PC dumped',os.path.getsize(PK)/1e9,'GB',flush=True)
    except Exception as e:
        print('dump failed',e,flush=True)
        if os.path.exists(PK): os.remove(PK)
yv=R.red(x);HG=h1gram.H1Gram(R)
print('READY',flush=True)
os.makedirs('/tmp/gam/cmd',exist_ok=True)
while True:
    for f in sorted(glob.glob('/tmp/gam/cmd/*.py')):
        out=f[:-3]+'.out';os.rename(f,f+'.run')
        with open(out,'w') as fo, contextlib.redirect_stdout(fo):
            try: exec(open(f+'.run').read(),globals())
            except Exception: traceback.print_exc(file=fo)
            print('DONE',flush=True)
    time.sleep(5)
