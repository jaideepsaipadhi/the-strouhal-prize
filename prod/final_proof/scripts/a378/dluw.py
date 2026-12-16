import numpy as np,scipy.linalg as _sl,os
from types import SimpleNamespace as _NS
class DLUw:
    def __init__(s_,A,fn,piv,dt): s_.A=A;s_.fn=fn;s_.piv=piv;s_.L=s_.U=_NS(dtype=dt,nnz=A.shape[0]**2//4);s_._f=None
    def __getstate__(s_): d=dict(s_.__dict__);d['_f']=None;return d
    def solve(s_,r,trans='N'):
        if s_._f is None: s_._f=(np.load(s_.fn,mmap_mode='r'),s_.piv)
        t_={'N':0,'T':1,'H':2}[trans];A=s_.A
        M_=(lambda q:A@q) if t_==0 else ((lambda q:(A.T@q.conj()).conj()) if t_==2 else (lambda q:A.T@q))
        g=lambda q:_sl.lu_solve(s_._f,q.astype(np.complex64),trans=t_,check_finite=False).astype(complex)
        r=np.asarray(r,complex);x=g(r)
        for _ in range(int(os.environ.get('RED_A11_REFINE','2'))): x=x+g(r-M_(x))
        return x
