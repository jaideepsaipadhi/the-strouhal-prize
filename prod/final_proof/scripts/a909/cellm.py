"""917: the form M of mform.py on the cells of cell3.py (guaranteed lower bounds, no functionals: every pivot must be positive).
 usage: cellm.py cells s hfac DIR p/P  |  cellm.py run s hfac DIR  |  cellm.py final s hfac DIR "t1:w1,t2:w2"      environment as for cell3.py with ETA=.7 DEL=.8 (see mform.py), KS, TAILK=0, CHI=0,0 ; WTAB = output of w917.py (constants of the cells)"""
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,form,formerr,tailk,cell2,mform
assert abs(form.ETA-float(os.environ.get('ETAX','.7')))+abs(form.DEL-.8)<1e-12 and form.CHI[1]==0 and cell2.TAILK==0
cell2.cform=mform.cform;formerr.form_err=mform.form_err;formerr.form_val=mform.form_val
tailk.tail=lambda M,KM,r,dG=0.,dz=0.:(np.zeros((form.KB,len(r))),np.zeros((form.KB,len(r))),np.ones(len(r)))
def xfm(ev_,Wm,rb):
    """size of the negative coefficient of |phi|^2 in M where eps varies (only used for the choice of the penalty)"""
    c=mform.CELL;c['g']=(1.,1.);W=mform.wmax();g=ev_[1]**2+ev_[2]**2;return max(2*((mform.KS*Wm+W[0]+W[1]+np.max(c['wt']))*g).max()+3*W[2]*(np.asarray(ev_[0])**2).max(),.7*W[1]*rb*rb,1e-30)                                     # (last: b = - d_x psi is nearly phi, so |phi|^2 has to pay for Wbb b^2)
src=open(HERE+'/cell3.py').read();old="xf=.5*max(ev_[3].max(),0)+KPSI*(Wm**2*(ev_[1]**2+ev_[2]**2)).max()/max(th_,1e-30)";assert src.count(old)==1
old2="fa=np.einsum('fcij,i,j->fc',ac,g1_**p_f,g2_**p_f)*wt";assert src.count(old2)==1
old3="tp=1e-3*cap/(g0*hm)";assert src.count(old3)==1
def wcc():
    """the penalty of psi must be larger than the weight of chi^2"""
    mform.CELL['g']=(1.,1.);return 4*mform.wmax()[2]
old4="cf=ev_[0].min()*(1-DEL)/(gf*hm);Tf=min(3*xf+.02*cf,.25*cf) if abs(np.array(ev_[1:])).max()>0 else 0.";assert src.count(old4)==1
old6="max(np.sqrt(sm*cap),1.3*sm,.25*cap)";assert src.count(old6)==1
TFX,TFM,TSQ,TMN=[float(v) for v in os.environ.get('PENM','3,.02,1,.25').split(',')]                    # penalties: small ones lose less on fields that vary slowly
a_,b_=src.replace(old4,"cf=mform.CELL['pf']*ev_[0].min()*(1-DEL)/(gf*hm);Tf=min(TFX*xf+TFM*cf,.25*cf)").replace(old,"xf=xfm(ev_,Wm,rb)").replace(old3,"tp=max(1e-3*cap/(g0*hm),wcc())").replace(old6,"max(np.sqrt(sm*cap)*TSQ,1.3*sm,TMN*cap)").replace(old2,"mform.CELL.update(g=(g1_,g2_),ch=1. if g2_==1. else float(np.cosh(h2/2*lb[1]*.5*(R_-1/R_))));"+old2).split("if __name__=='__main__':",1);exec(compile(a_,'cell3.py','exec'))
Cells3.tailmax=lambda s,cf,box,x0,h1:(None,np.ones(1))
CDIR=os.environ.get('CACHE')                                                              # the polynomials of the flow and their errors do not depend on the weights: kept on disk for several runs with the same cells
if CDIR:
    import hashlib;os.makedirs(CDIR,exist_ok=True);_base=base
    def _kept(tag,args,f):
        n='%s/%s_%s.npy'%(CDIR,tag,hashlib.md5(b''.join(np.ascontiguousarray(np.asarray(a,float)).tobytes() for a in args)).hexdigest()[:20])
        if os.path.exists(n): return np.load(n,allow_pickle=True)
        v=f();np.save(n+'.tmp.npy',v);os.replace(n+'.tmp.npy',n);return v
    def base(r,th): return _kept('b',(r,th),lambda:_base(r,th))
    _init=Cells3.__init__
    def init(s,sd):
        _init(s,sd)
        for nm in ('FE','FE0'):
            if hasattr(s,nm): f=getattr(s,nm);setattr(s,nm,(lambda f,nm:lambda x0,x1,th,c:tuple(_kept(nm,(x0,x1,th,c.real,c.imag),lambda:np.stack([np.asarray(v,float) for v in f(x0,x1,th,c)]))))(f,nm))
    Cells3.__init__=init
_T=np.load(os.environ['WTAB']);_t=_T['t'];_P=_T['P'];key=lambda r,t:'%.8g %.8g'%(r,round(t,10)+0.);TAB={key(q[0],q[2]):i for i,q in enumerate(_t)};RW=float(_t[:,0].max())              # t: ra, rb, th0, th1, pf, wt (k = 1..5) ; P: coefficients of the weights
_low=Cells3.low
def low(s,m_,H,rr,tt,b,wh):
    i=TAB.get(key(*wh))
    if i is None: assert wh[0]>RW*(1+1e-9),'no data for the cell %s'%(wh,);mform.CELL.update(P=np.zeros((4,1,1)),wt=np.zeros(6),pf=1.)
    else: ra,rb,t0,t1,pf=_t[i,:5];mform.CELL.update(P=_P[i],box=(np.log(ra),np.log(rb/ra),t0,t1-t0),wt=np.r_[0.,_t[i,5:10]] if _t.shape[1]>=10 else np.zeros(6),pf=float(pf),g=(1.,1.),ch=1.)
    return _low(s,m_,H,rr,tt,b,wh)
Cells3.low=low
if os.environ.get('NSLOT0'):                                                              # only to look at a run that fails: the negative directions are moved to slots and counted
    _setup=setup
    def setup(*a): r=_setup(*a);r[2].nslot=int(os.environ['NSLOT0']);r[2].nf=r[2].nfun+r[2].nslot;return r
    _as=assemble3
    def assemble3(CE,ra,th,LI,LO,cells): return _as(CE,ra,th,LI,LO,[F.pad(((0,CE.nf),(0,CE.nf))) for F in cells])
if sys.argv[1]=='final':
    from tail9 import corner;import tail17
    sd,hf=int(sys.argv[2]),float(sys.argv[3]);rk,thg,CE=setup(sd,E_('RA',1),E_('RB',48),hf);q=np.load(os.environ['LOAD']);S=DD(q['S'],q['Sl']);g=q['th'];R=float(q['r']);N=len(S);m=sd+1;nc=len(g)-1;assert N==2*m*nc+nc+1 and int(q['H'])==1 and int(q['nB'])==0;P=tail17.bound(os.environ['WAKE9'],R);P=(np.diag([.2*(1-1.001/mform.XY)-1e-4,1-form.ETA-.001] if mform.XY else [.17,.27] if float(os.environ.get('KS','0'))>0 else [.199,1-form.ETA-.001]),)+tuple(P[1:4])                                  # r > R: the reserve .2 b^2 + .3 a^2 and no weights ; with XY the term  (.2/XY) E psi_xy^2 <= (.2/XY)(1.0003 b + .0002 a)^2 is subtracted (E <= .16573 r^.8) ; with the strain (KS = .028) what is left of the reserve by a920/strainfar.py.   (corrected on Dec 30, 920 section 6)
    for a in sys.argv[5].split(','): t,w=[float(v) for v in a.split(':')];n=int(abs(g*(np.sqrt(R) if t>3.2 else 1)-t).argmin());c=w*corner(R,g[n],P);i=np.array([2*m*nc+n]);S[i,i]=S[i,i]+c;log('tail term %.3g psi^2 at theta = %.4g'%(c,g[n]))
    ok=np.where(np.diag(S.h)!=0)[0]
    try: schur(S[np.ix_(ok,ok)],len(ok),None);log('R = %.6g: M IS POSITIVE'%R)
    except RuntimeError as e: log('R = %.6g: M IS NOT PROVED TO BE POSITIVE: %s'%(R,e))
else: exec(compile("if __name__=='__main__':"+b_,'cell3.py','exec'))
