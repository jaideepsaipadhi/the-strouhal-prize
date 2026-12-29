import numpy as np,glob,os,zipfile
from numpy.lib import format as F
fs=sorted(glob.glob('/tmp/w917/n/geoR_?????.npz'));rk=np.load('/tmp/w915/rkM5.npy');kn=np.log(rk);kn=kn[:int(np.argmin(abs(rk-2.1e11)))+1];q=np.load('/tmp/w914/ws27.npz')['q'];NE=len(kn)-1
with zipfile.ZipFile('/tmp/w915/geoR.npz','w',zipfile.ZIP_STORED,allowZip64=True) as z:
    def put(k,a):
        with z.open(k+'.npy','w',force_zip64=True) as f: F.write_array(f,np.asanyarray(a))
    put('kn',kn);put('m',np.array(10));put('q',q)
    for k in ('RT','EA','EL','SA','CA','MR','MA','S2','C2','XT','RHO','MX','MP'):
        n=0;sh=None
        for f in fs: v=np.load(f)[k];n+=len(v);sh=v.shape;dt=v.dtype
        assert n==NE,(k,n,NE)
        with z.open(k+'.npy','w',force_zip64=True) as h:
            F.write_array_header_1_0(h,dict(descr=F.dtype_to_descr(np.dtype(dt)),fortran_order=False,shape=(n,)+sh[1:]))
            for f in fs: h.write(np.ascontiguousarray(np.load(f)[k]).tobytes())
g=np.load('/tmp/w915/geoR.npz');o=np.load('/tmp/w915/geoM5.npz');n=len(o['kn'])-1;print({k:float(abs(g[k][:n]-o[k]).max()) for k in ('kn','RT','EA','MR','S2','XT','RHO')},{k:float(abs(g[k][:n]/np.where(o[k]==0,1,o[k])-1)[o[k]!=0].max()) for k in ('MA','MX')})
