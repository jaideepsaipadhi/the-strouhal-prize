"""889: split merged per-k row pickles (prows0/12/34_p*.pkl, values {k:(ri,ro)}) into prowsk_<k>_p<P>.pkl."""
import pickle,glob,re
for f in sorted(glob.glob('/tmp/gam/probe/prows*_p*.pkl')):
    if 'prowsk' in f: continue
    P=re.search(r'_p(\d+)\.pkl',f).group(1);res=pickle.load(open(f,'rb'))
    d0=next(iter(res['i'].values()))
    ks=list(d0.keys()) if isinstance(d0,dict) else [0]
    for k in ks:
        out={t:{'i':{},'o':{}} for t in ()}
        sub={typ:{t:({k:v[k]} if isinstance(v,dict) else {0:v}) for t,v in res[typ].items()} for typ in ('i','o')}
        pickle.dump(sub,open('/tmp/gam/probe/prowsk_%d_p%s.pkl'%(k,P),'wb'),protocol=5);print(f,k)
