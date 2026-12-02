import numpy as np, ctypes as C, os
P=C.POINTER(C.c_double)
class LDisc:
  def __init__(s,f,env):
    for k,v in env.items(): os.environ[k]=v
    s.L=C.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libdisc.so'))
    s.L.disc_init.argtypes=[C.c_char_p]; s.L.disc_run.argtypes=[P,P,C.c_long,P,C.c_long,P,P]
    assert s.L.disc_init(f.encode())==0
    h=np.fromfile(f,np.int64,10); s.nb,s.NM,s.NST=h[0],h[2]+1,h[7]; s.ny=s.nb*s.NM
  def run(s,y0,Q=None,G=None):   # y0 (nb,NM) complex; Q (NAB,NM) complex; G (NGB,) complex. returns list of NST states
    yr=np.ascontiguousarray(y0.real.ravel()); yi=np.ascontiguousarray(y0.imag.ravel()); d=np.zeros(s.NST*2*s.ny)
    q=None if Q is None else np.ascontiguousarray(np.c_[Q.real.ravel(),Q.imag.ravel()].ravel()); g=None if G is None else np.ascontiguousarray(np.c_[G.real,G.imag].ravel())
    p=lambda a: None if a is None else a.ctypes.data_as(P)
    s.L.disc_run(p(yr),p(yi),0 if Q is None else Q.shape[0],p(q),0 if G is None else len(G),p(g),p(d))
    A=d.reshape(s.NST,2,s.nb,s.NM); return [a[0]+1j*a[1] for a in A]
def _step_api(s):
  L=s.L; L.disc_tables.argtypes=[C.c_long,C.c_long]; L.disc_setq.argtypes=[C.c_long,P]; L.disc_setg.argtypes=[C.c_long,C.c_double,C.c_double]
  L.disc_begin.argtypes=[P,P]; L.disc_set.argtypes=[P,P]; L.disc_get.argtypes=[P]; L.disc_step.argtypes=[C.c_long]
  s._buf=np.zeros(2*s.ny)
  s.tables=lambda nab,ngb: L.disc_tables(nab,ngb)
  def setq(j,q): a=np.ascontiguousarray(np.c_[q.real,q.imag].ravel()); L.disc_setq(j,a.ctypes.data_as(P))
  s.setq=setq; s.setg=lambda j,g: L.disc_setg(j,float(np.real(g)),float(np.imag(g)))
  def begin(y): r=np.ascontiguousarray(y.real.ravel()); i=np.ascontiguousarray(y.imag.ravel()); L.disc_begin(r.ctypes.data_as(P),i.ctypes.data_as(P))
  def set_(y): r=np.ascontiguousarray(y.real.ravel()); i=np.ascontiguousarray(y.imag.ravel()); L.disc_set(r.ctypes.data_as(P),i.ctypes.data_as(P))
  def get(): L.disc_get(s._buf.ctypes.data_as(P)); return (s._buf[:s.ny]+1j*s._buf[s.ny:]).reshape(s.nb,s.NM)
  s.begin=begin; s.set=set_; s.get=get; s.step=lambda st: L.disc_step(st)
LDisc._step_api=_step_api
def _imex_api(s):
  s.L.disc_step_imex.argtypes=[C.c_long]; s.step_imex=lambda st: s.L.disc_step_imex(st)
LDisc._imex_api=_imex_api
def _bdf_api(s):
  s.L.disc_step_bdf2.argtypes=[C.c_long]; s.step_bdf2=lambda st: s.L.disc_step_bdf2(st)
LDisc._bdf_api=_bdf_api
def _bdfk_api(s):
  s.L.disc_step_bdf2k.argtypes=[C.c_long,C.c_int]; s.step_bdf2k=lambda st,k: s.L.disc_step_bdf2k(st,k)
LDisc._bdfk_api=_bdfk_api
